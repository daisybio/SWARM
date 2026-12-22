import { Component, EventEmitter, Input, OnChanges, OnDestroy, Output, SimpleChanges } from '@angular/core';
import { CommonModule } from '@angular/common';
import { HttpClient, HttpParams } from '@angular/common/http';
import { forkJoin, Observable, Subscription } from 'rxjs';
import * as d3 from 'd3';
import { MatButtonModule } from '@angular/material/button';
import { MatButtonToggleModule } from '@angular/material/button-toggle';
import { MatCheckboxModule } from '@angular/material/checkbox';
import { MatFormField, MatLabel } from '@angular/material/form-field';
import { MatOption, MatSelect } from '@angular/material/select';
import { MatIconModule } from '@angular/material/icon';
import { MatTooltipModule } from '@angular/material/tooltip';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import { describeApiError } from '../api-error';
import { groupingLabel } from '../grouping-labels';
import { CustomRowAction, FilterableTableComponent } from '../filterable-table/filterable-table.component';
import { Dataset, DatasetService } from '../datasets.service';
import { globalCategoryColors } from '../categorical-palette';
import { ContrastZPlotComponent, ZRow } from './contrast-z-plot.component';
import { ContrastDistPlotComponent, DistPanel } from './contrast-dist-plot.component';

interface ContrastGrouping { column: string; levels: { name: string; n: number }[]; }
interface ContrastLayer { category: string; label: string; n_features: number; description?: string; }
interface ContrastOptions {
  groupings: ContrastGrouping[];
  layers: ContrastLayer[];
  composition_table: string | null;
  depth_columns: string[];
  max_spots: number;
}
interface ContrastRow {
  id: string; name: string; symbol: string;
  category: string | null; obsm_key: string | null; column: string | null; obs_col: string | null;
  mean1: number; mean2: number; auc: number; r: number; z: number; p: number; q: number;
}
interface ContrastResult {
  group_col: string; group1: string; group2: string; n1: number; n2: number;
  category: string; label: string; n_surrogates: number; p_resolution: number;
  adjustment: { composition_applied: boolean; composition_table: string | null; depth_applied: boolean; depth_columns: string[]; n_covariates: number };
  dropped: string[];
  features: ContrastRow[];
}
interface SectionStat { r: number; z: number; p: number; q: number; auc: number; mean1: number; mean2: number; }
interface CrossFeature {
  id: string; name: string; symbol: string;
  category: string | null; obsm_key: string | null; column: string | null; obs_col: string | null;
  direction: number; n_sections: number; n_same: number; n_strong: number; median_z: number; median_r: number;
  module_genes: { identical: boolean; min_jaccard: number } | null;
  sections: (SectionStat | null)[];
}
interface CrossSectionInfo {
  label: string; dataset_id: string; group_col: string; group1: string; group2: string; n1: number; n2: number;
  n_surrogates: number; p_resolution: number; adjustment: ContrastResult['adjustment']; dropped: string[];
}
interface CrossResult {
  category: string; label: string; z_strong: number; n_common: number; n_layer: number[];
  sections: CrossSectionInfo[]; features: CrossFeature[];
}
/** One section of the Across sections mode: a dataset with its own grouping and group labels. */
interface SectionChoice {
  datasetId: string; alias: string;
  options: ContrastOptions | null; loading: boolean; error: string;
  groupCol: string; group1: string; group2: string;
}

/** What a Show button hands to the map owner: enough to colour the map by that feature. */
export interface ContrastFeatureRef {
  id: string; name: string; symbol: string; category: string;
  obsm_key?: string | null; column?: string | null; obs_col?: string | null;
}

/**
 * Group Contrast: the DGEA tab contrasts genes between two spot groups; this panel contrasts any scored layer
 * (pathways, TF activities, ligand-receptor scores, ...) between two groups, e.g. two pathologist-annotated stroma
 * classes, optionally adjusted for sequencing depth and cell-type composition, with a spatial-null p-value
 * (backend/group_contrast.py). Positive partial r / AUC > 0.5: higher in group 1.
 */
/** GET group_contrast_values: raw values of some features in the two groups (rounded to 4 significant digits). */
interface ContrastValues {
  group_col: string; group1: string; group2: string; n1: number; n2: number;
  features: { feature_id: string; name: string; group1: (number | null)[]; group2: (number | null)[] }[];
  missing: string[];
}

@Component({
  selector: 'app-group-contrast-panel',
  standalone: true,
  imports: [CommonModule, FilterableTableComponent, ContrastZPlotComponent, ContrastDistPlotComponent, MatButtonModule, MatButtonToggleModule, MatCheckboxModule, MatFormField, MatLabel, MatOption, MatSelect,
    MatIconModule, MatTooltipModule, MatProgressSpinnerModule],
  templateUrl: './group-contrast-panel.component.html',
  styleUrls: ['./group-contrast-panel.component.scss'],
})
export class GroupContrastPanelComponent implements OnChanges, OnDestroy {
  constructor(private http: HttpClient, private datasetService: DatasetService) {
    this.datasetsSub = this.datasetService.availableDatasets$.subscribe(ds => {
      this.allDatasets = ds ?? [];
      const ids = new Set(this.allDatasets.map(d => d.id));
      if (this.sections.some(sec => !ids.has(sec.datasetId))) {
        this.sections = this.sections.filter(sec => ids.has(sec.datasetId));
        this.crossResult = null;
      }
    });
  }

  @Input() datasetId: string | undefined;
  @Input() isCompare = false;
  /** The map's current colour property (selectedView / selectedCompareView): a Show button is only "on" while the map still shows it. */
  @Input() mapView = '';

  /** The "Group by" column: the parent colours the map by it (like the Differential Motif Activity tab does). */
  @Output() groupingSelected = new EventEmitter<string>();
  /** The pre-selected default grouping (new dataset), for the parent to apply while this tab is the active one. */
  @Output() defaultGroupingReady = new EventEmitter<string>();
  /** A Show button: that feature goes on the map; null = switched off again, back to colouring by the grouping. */
  @Output() showRequest = new EventEmitter<ContrastFeatureRef | null>();

  options: ContrastOptions | null = null;
  isLoadingOptions = false;
  optionsError = '';

  groupCol = '';
  group1 = '';
  group2 = '';
  category = '';
  adjustDepth = false;
  adjustComposition = false;

  result: ContrastResult | null = null;
  isRunning = false;
  runError = '';
  shown: ContrastFeatureRef | null = null;
  tableData: { [col: string]: { [name: string]: number } } = {};
  private rowByName = new Map<string, ContrastRow>();

  readonly columnInfoOverrides: { [col: string]: string } = {
    'Mean group 1': 'Mean score in group 1 (raw values, not adjusted).',
    'Mean group 2': 'Mean score in group 2 (raw values, not adjusted).',
    'AUC': 'Probability that a random spot of group 1 scores higher than one of group 2 (0.5 = no difference). Raw, not adjusted for the covariates.',
    'Partial r': 'Partial rank correlation of the group indicator with the feature given the chosen covariates; positive = higher in group 1.',
    'p (spatial null)': 'Two-sided empirical p from Moran spectral surrogates, which keep the feature\'s spatial autocorrelation. Spots are not independent replicates, so this is not a plain rank-sum p.',
    'q (BH)': 'Benjamini-Hochberg false discovery rate within this layer.',
  };

  readonly customActions: CustomRowAction[] = [{
    id: 'show',
    header: 'Map',
    info: 'Colour the map by this feature. Click again to switch it off and colour by the grouping.',
    valueOf: row => this.rowByName.get(String(row?.index))?.id ?? '',
    tooltip: (row, _v, active) => active
      ? `${row?.index}: shown on the map. Click to switch off and colour by the grouping again.`
      : `Colour the map by ${row?.index}.`,
  }, {
    id: 'plot',
    header: 'Distribution',
    info: 'Plot the values of this feature in the two groups.',
    valueOf: row => this.rowByName.get(String(row?.index))?.id ?? '',
    tooltip: row => `Plot ${row?.index} in the two groups.`,
    labels: ['Plot', 'Plot'],
  }];

  /** `shown`, but only while the map still shows it (picking another colour property elsewhere switches the button off). */
  get activeShown(): { id: string; value: string } | null {
    if (!this.shown || this.mapView !== this.viewOf(this.shown)) return null;
    return { id: 'show', value: this.shown.id };
  }

  private viewOf(f: ContrastFeatureRef): string {
    if (f.category === 'pathway') return 'pathway_activity';
    if (f.category === 'gene_expression') return 'gene_expression';
    if (f.category === 'obs_metadata') return f.obs_col || f.column || '';
    return 'spatial_feature';
  }

  onCustomAction(ev: { id: string; value: string; active: boolean }): void {
    if (ev.id === 'plot') { this.plotFeature(ev.value); return; }
    const row = this.result?.features.find(f => f.id === ev.value);
    if (!row) return;
    if (!ev.active) {
      this.shown = null;
      this.showRequest.emit(null);
      return;
    }
    this.shown = { id: row.id, name: row.name, symbol: row.symbol, category: row.category ?? '', obsm_key: row.obsm_key, column: row.column, obs_col: row.obs_col };
    this.showRequest.emit(this.shown);
  }

  private optionsSub?: Subscription;
  private runSub?: Subscription;

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['datasetId'] && this.datasetId) this.loadOptions();
  }

  ngOnDestroy(): void {
    this.optionsSub?.unsubscribe();
    this.runSub?.unsubscribe();
    this.datasetsSub?.unsubscribe();
    this.crossSub?.unsubscribe();
    this.distSub?.unsubscribe();
    this.sectionSubs.forEach(sub => sub.unsubscribe());
  }

  get depthAvailable(): boolean { return (this.options?.depth_columns?.length ?? 0) > 0; }
  get compositionAvailable(): boolean { return !!this.options?.composition_table; }
  get currentGrouping(): ContrastGrouping | undefined { return this.options?.groupings.find(g => g.column === this.groupCol); }
  get levels(): { name: string; n: number }[] { return this.currentGrouping?.levels ?? []; }
  /** Hover text of the Layer select: what the chosen layer is and how its q is corrected. */
  get layerDescription(): string { return this.options?.layers.find(l => l.category === this.category)?.description ?? ''; }
  get canRun(): boolean { return !!(this.groupCol && this.group1 && this.group2 && this.group1 !== this.group2 && this.category) && !this.isRunning; }
  label(col: string): string { return groupingLabel(col); }

  private loadOptions(): void {
    this.optionsSub?.unsubscribe();
    this.runSub?.unsubscribe();
    this.result = null;
    this.runError = '';
    this.optionsError = '';
    this.isLoadingOptions = true;
    this.optionsSub = this.http.get<ContrastOptions>(
      `/api/datasets/${encodeURIComponent(this.datasetId!)}/group_contrast_options`, { withCredentials: true }
    ).subscribe({
      next: o => {
        this.options = o;
        this.isLoadingOptions = false;
        const g = o.groupings.find(x => x.column === 'pathologist_annotation') ?? o.groupings[0];
        this.groupCol = g?.column ?? '';
        this.shown = null;
        this.resetGroups();
        // deferred: emitting inside change detection would change the parent's bindings mid-check
        if (this.groupCol) {
          const col = this.groupCol;
          Promise.resolve().then(() => this.defaultGroupingReady.emit(col));
        }
        this.category = (o.layers.find(l => l.category === 'pathway') ?? o.layers[0])?.category ?? '';
        this.adjustDepth = false;
        this.adjustComposition = false;
      },
      error: err => {
        this.isLoadingOptions = false;
        this.options = null;
        this.optionsError = describeApiError(err, 'Could not load the contrast options for this dataset.');
      },
    });
  }

  private resetGroups(): void {
    const lv = this.levels;
    this.group1 = lv[0]?.name ?? '';
    this.group2 = lv[1]?.name ?? '';
  }

  onGroupColChange(col: string): void {
    this.groupCol = col;
    this.resetGroups();
    this.result = null;
    this.shown = null; // picking a grouping colours the map by it
    if (col) this.groupingSelected.emit(col);
  }
  onGroup1Change(v: string): void { this.group1 = v; if (v === this.group2) this.group2 = this.levels.find(l => l.name !== v)?.name ?? ''; this.result = null; }
  onGroup2Change(v: string): void { this.group2 = v; if (v === this.group1) this.group1 = this.levels.find(l => l.name !== v)?.name ?? ''; this.result = null; }
  swapGroups(): void { [this.group1, this.group2] = [this.group2, this.group1]; if (this.result) this.run(); }

  run(): void {
    if (!this.canRun || !this.datasetId) return;
    this.runSub?.unsubscribe();
    this.isRunning = true;
    this.runError = '';
    let params = new HttpParams()
      .set('group_col', this.groupCol).set('group1', this.group1).set('group2', this.group2).set('category', this.category);
    if (this.adjustDepth) params = params.set('adjust_depth', 'true');
    if (this.adjustComposition) params = params.set('adjust_composition', 'true');
    this.runSub = this.http.get<ContrastResult>(
      `/api/datasets/${encodeURIComponent(this.datasetId)}/group_contrast`, { params, withCredentials: true }
    ).subscribe({
      next: res => { this.result = res; this.buildTable(res); this.onNewResult(); this.isRunning = false; },
      error: err => {
        this.isRunning = false;
        this.result = null;
        this.runError = describeApiError(err, 'The contrast could not be computed.');
      },
    });
  }

  private buildTable(res: ContrastResult): void {
    this.rowByName = new Map(res.features.map(f => [f.name, f]));
    const col = (fn: (f: ContrastRow) => number) => Object.fromEntries(res.features.map(f => [f.name, fn(f)]));
    // rows arrive sorted by q; the table keeps that order until the user sorts a column
    this.tableData = {
      'Mean group 1': col(f => f.mean1), 'Mean group 2': col(f => f.mean2), 'AUC': col(f => f.auc),
      'Partial r': col(f => f.r), 'p (spatial null)': col(f => f.p), 'q (BH)': col(f => f.q),
    };
  }

  get adjustmentNote(): string {
    const a = this.result?.adjustment;
    if (!a) return '';
    const parts: string[] = [];
    if (a.composition_applied) parts.push(`cell-type composition (${a.composition_table})`);
    if (a.depth_applied) parts.push(`sequencing depth (${a.depth_columns.join(', ')})`);
    return parts.length ? `Adjusted for ${parts.join(' and ')} — ${a.n_covariates} covariates + intercept.` : 'Not adjusted for any covariate.';
  }

  pFmt(v: number): string {
    if (v < 0.001) return v.toExponential(1);
    return v.toFixed(3);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Across sections: the same contrast in several sections (datasets), each with its own grouping and group labels,
  // lined up by feature (backend group_contrast.compute_cross_section_contrast). Sections are the replicates.
  // ---------------------------------------------------------------------------------------------------------------
  mode: 'single' | 'sections' = 'single';
  allDatasets: Dataset[] = [];
  sections: SectionChoice[] = [];
  crossCategory = '';
  crossAdjustDepth = false;
  crossAdjustComposition = false;
  crossResult: CrossResult | null = null;
  crossRunning = false;
  crossError = '';
  private datasetsSub?: Subscription;
  private crossSub?: Subscription;
  private sectionSubs = new Map<string, Subscription>();

  readonly crossInfo = 'Runs this contrast in each chosen section (dataset) against its own spatial null and lines the '
    + 'results up by feature. Pathologists often name the same class differently in each section, so pick group 1 and '
    + 'group 2 per section. Sections are the replicates: spots of one section share the patient and the slide, so no '
    + 'p-value is pooled over sections. Choose one view per section (measured or Tangram-mapped, not both).';

  setMode(mode: 'single' | 'sections'): void {
    this.mode = mode;
    this.onNewResult();
    if (mode === 'sections' && !this.sections.length && this.datasetId) this.setSections([this.datasetId]);
  }

  get sectionIds(): string[] { return this.sections.map(sec => sec.datasetId); }

  /** The chosen datasets: kept ones keep their choices, new ones load their groupings; this map's dataset goes first. */
  setSections(ids: string[]): void {
    const order = [...ids].sort((a, b) => (a === this.datasetId ? -1 : b === this.datasetId ? 1 : 0));
    const old = new Map(this.sections.map(sec => [sec.datasetId, sec]));
    this.sections = order.map(id => old.get(id) ?? this.newSection(id));
    for (const [id, sub] of this.sectionSubs) {
      if (!ids.includes(id)) { sub.unsubscribe(); this.sectionSubs.delete(id); }
    }
    this.crossResult = null;
    this.crossError = '';
    this.pickCrossCategory();
  }

  private newSection(id: string): SectionChoice {
    const sec: SectionChoice = {
      datasetId: id, alias: this.allDatasets.find(d => d.id === id)?.alias ?? id,
      options: null, loading: true, error: '', groupCol: '', group1: '', group2: '',
    };
    if (id === this.datasetId && this.options) {
      this.fillSection(sec, this.options);
      return sec;
    }
    this.sectionSubs.set(id, this.http.get<ContrastOptions>(
      `/api/datasets/${encodeURIComponent(id)}/group_contrast_options`, { withCredentials: true }
    ).subscribe({
      next: o => { this.fillSection(sec, o); this.pickCrossCategory(); },
      error: err => { sec.loading = false; sec.error = describeApiError(err, 'Could not load the groupings of this dataset.'); },
    }));
    return sec;
  }

  /** Pre-fill a section from this map's choice: the same grouping and the same group names where they exist. */
  private fillSection(sec: SectionChoice, o: ContrastOptions): void {
    sec.options = o;
    sec.loading = false;
    const g = o.groupings.find(x => x.column === this.groupCol) ?? o.groupings.find(x => x.column === 'pathologist_annotation') ?? o.groupings[0];
    sec.groupCol = g?.column ?? '';
    const names = new Set((g?.levels ?? []).map(l => l.name));
    sec.group1 = names.has(this.group1) ? this.group1 : '';
    sec.group2 = names.has(this.group2) ? this.group2 : '';
  }

  sectionLevels(sec: SectionChoice): { name: string; n: number }[] {
    return sec.options?.groupings.find(g => g.column === sec.groupCol)?.levels ?? [];
  }

  onSectionGroupCol(sec: SectionChoice, col: string): void {
    sec.groupCol = col;
    sec.group1 = '';
    sec.group2 = '';
    this.crossResult = null;
    if (sec.datasetId === this.datasetId && col) this.groupingSelected.emit(col);
  }
  onSectionGroup(sec: SectionChoice, which: 1 | 2, v: string): void {
    if (which === 1) { sec.group1 = v; if (v === sec.group2) sec.group2 = ''; }
    else { sec.group2 = v; if (v === sec.group1) sec.group1 = ''; }
    this.crossResult = null;
  }
  swapCross(): void {
    for (const sec of this.sections) [sec.group1, sec.group2] = [sec.group2, sec.group1];
    if (this.crossResult) this.runCross();
  }

  /** Layers every chosen section has (by category). */
  get crossLayers(): ContrastLayer[] {
    const loaded = this.sections.filter(sec => sec.options);
    if (!loaded.length || loaded.length < this.sections.length) return [];
    const [first, ...rest] = loaded.map(sec => sec.options!.layers);
    return first.filter(l => rest.every(ls => ls.some(x => x.category === l.category)));
  }
  private pickCrossCategory(): void {
    const layers = this.crossLayers;
    if (!layers.some(l => l.category === this.crossCategory)) {
      this.crossCategory = (layers.find(l => l.category === this.category) ?? layers.find(l => l.category === 'pathway') ?? layers[0])?.category ?? '';
    }
  }
  get crossLayerDescription(): string { return this.crossLayers.find(l => l.category === this.crossCategory)?.description ?? ''; }
  get crossDepthAvailable(): boolean { return this.sections.length > 0 && this.sections.every(sec => (sec.options?.depth_columns?.length ?? 0) > 0); }
  get crossCompositionAvailable(): boolean { return this.sections.length > 0 && this.sections.every(sec => !!sec.options?.composition_table); }
  get sectionsReady(): boolean {
    return this.sections.every(sec => sec.options && sec.groupCol && sec.group1 && sec.group2 && sec.group1 !== sec.group2);
  }
  get canRunCross(): boolean { return this.sections.length >= 2 && this.sectionsReady && !!this.crossCategory && !this.crossRunning; }
  get crossBlocker(): string {
    if (this.sections.length < 2) return this.allDatasets.length < 2
      ? 'Load at least two datasets in this session to compare sections.'
      : 'Choose at least two sections.';
    if (!this.sectionsReady) return 'Pick group 1 and group 2 in every section.';
    if (!this.crossCategory) return 'The chosen sections share no layer.';
    return '';
  }

  runCross(): void {
    if (!this.canRunCross) return;
    this.crossSub?.unsubscribe();
    this.crossRunning = true;
    this.crossError = '';
    const body = {
      category: this.crossCategory,
      adjust_depth: this.crossAdjustDepth && this.crossDepthAvailable,
      adjust_composition: this.crossAdjustComposition && this.crossCompositionAvailable,
      sections: this.sections.map(sec => ({ dataset_id: sec.datasetId, group_col: sec.groupCol, group1: sec.group1, group2: sec.group2 })),
    };
    this.crossSub = this.http.post<CrossResult>('/api/group_contrast_sections', body, { withCredentials: true }).subscribe({
      next: res => { this.crossResult = res; this.buildCrossTable(res); this.onNewResult(); this.crossRunning = false; },
      error: err => {
        this.crossRunning = false;
        this.crossResult = null;
        this.crossError = describeApiError(err, 'The contrast could not be computed.');
      },
    });
  }

  /** The feature as the layer names it (the id without its layer prefix); the full name is in the hover text. */
  shortName(f: CrossFeature): string { return f.id.includes('::') ? f.id.split('::').slice(1).join('::') : f.name; }

  // The result goes into the shared table (app-table): one column per section (its z), then the agreement counts.
  crossTableData: { [col: string]: { [name: string]: number } } = {};
  crossCountColumns: string[] = [];
  crossColumnInfo: { [col: string]: string } = {};
  private crossByName = new Map<string, CrossFeature>();
  /** Table column of each section, in result order (section labels made unique). */
  private crossSectionCols: string[] = [];

  private buildCrossTable(res: CrossResult): void {
    // headers without a suffix every section shares, e.g. " (Visium)", so the columns stay narrow
    const tails = res.sections.map(sec => / \([^()]*\)$/.exec(sec.label)?.[0] ?? '');
    const tail = tails.every(x => x && x === tails[0]) ? tails[0] : '';
    const used = new Set<string>();
    this.crossSectionCols = res.sections.map(sec => {
      const name = tail ? sec.label.slice(0, -tail.length) : sec.label;
      let col = name, k = 2;
      while (used.has(col)) col = `${name} (${k++})`;
      used.add(col);
      return col;
    });
    this.crossByName = new Map(res.features.map(f => [this.shortName(f), f]));
    const n = res.sections.length;
    const data: { [col: string]: { [name: string]: number } } = {};
    const info: { [col: string]: string } = {};
    this.crossSectionCols.forEach((col, i) => {
      const sec = res.sections[i];
      data[col] = Object.fromEntries(res.features.map(f => [this.shortName(f), f.sections[i]?.z ?? NaN]));
      info[col] = `z in ${sec.label}: ${sec.group1} (${sec.n1}) vs ${sec.group2} (${sec.n2}). Partial rank correlation `
        + `against this section's own spatial null; negative = lower in group 1. Hover a value for r, p, q and the AUC.`;
    });
    const sameCol = `Same sign (of ${n})`, strongCol = `|z| > ${res.z_strong} (of ${n})`;
    data[sameCol] = Object.fromEntries(res.features.map(f => [this.shortName(f), f.n_same]));
    info[sameCol] = `Sections whose z has the sign of the median z.`;
    data[strongCol] = Object.fromEntries(res.features.map(f => [this.shortName(f), f.n_strong]));
    info[strongCol] = `Sections with the same sign and |z| > ${res.z_strong}.`;
    this.crossCountColumns = [sameCol, strongCol];
    if (res.features.some(f => f.module_genes)) {
      data['Gene overlap'] = Object.fromEntries(res.features.map(f => [this.shortName(f), f.module_genes?.min_jaccard ?? NaN]));
      info['Gene overlap'] = 'Smallest Jaccard overlap of the module\'s genes between two sections (1 = the same genes in '
        + 'every section). Modules are built per dataset, so below 1 the sections test different gene sets under one name.';
    }
    this.crossTableData = data;
    this.crossColumnInfo = info;
  }

  /** Shared-table hook: a section's z is tinted by its sign once |z| passes the threshold. */
  readonly crossCellClass = (col: string, row: any): string => {
    const i = this.crossSectionCols.indexOf(col);
    if (i < 0) return '';
    const z = Number(row?.[col]);
    if (!Number.isFinite(z)) return 'cell-muted';
    return Math.abs(z) > (this.crossResult?.z_strong ?? 1.96) ? (z < 0 ? 'cell-neg' : 'cell-pos') : '';
  };

  readonly crossCellTooltip = (col: string, row: any): string => {
    const i = this.crossSectionCols.indexOf(col);
    const f = this.crossByName.get(String(row?.index));
    const sec = this.crossResult?.sections[i];
    if (i < 0 || !f || !sec) return '';
    const st = f.sections[i];
    if (!st) return `${sec.label}: not tested (constant there, or explained by the covariates).`;
    return `${sec.label}: partial r ${st.r.toFixed(3)}, z ${st.z.toFixed(2)}, p ${this.pFmt(st.p)}, q ${this.pFmt(st.q)}, `
      + `AUC ${st.auc.toFixed(2)} (unadjusted). Mean ${sec.group1} ${st.mean1.toPrecision(3)}, ${sec.group2} ${st.mean2.toPrecision(3)}.`;
  };

  get crossNote(): string {
    const r = this.crossResult;
    if (!r) return '';
    const n = r.sections.length;
    const signP = Math.min(1, 2 * Math.pow(0.5, n));
    const a = r.sections[0].adjustment;
    const adj = [a.composition_applied ? 'cell-type composition' : '', a.depth_applied ? 'sequencing depth' : ''].filter(Boolean);
    return `${r.n_common} features shared by all sections` + (r.category === 'gene_expression' ? ' (of each section\'s most variable genes)' : '')
      + `. Cells: z of the partial rank correlation against each section's own spatial null`
      + (adj.length ? `, adjusted for ${adj.join(' and ')}` : ', not adjusted')
      + `; blue = lower in group 1, red = higher, tinted when |z| > ${r.z_strong}. Sections are the replicates: `
      + `${n} of ${n} in the same direction is p = ${signP.toPrecision(2)} in a two-sided sign test, so no pooled p-value is given.`;
  }

  /** The Map button needs the feature on this map's dataset, which is one of the sections. */
  get crossShowable(): boolean { return !!this.crossResult?.sections.some(sec => sec.dataset_id === this.datasetId); }

  readonly crossActions: CustomRowAction[] = [{
    id: 'show',
    header: 'Map',
    info: 'Colour this map by the feature (this map\'s dataset must be one of the sections). Click again to colour by the grouping.',
    valueOf: row => this.crossShowable ? (this.crossByName.get(String(row?.index))?.id ?? '') : '',
    tooltip: (row, v, active) => !v
      ? 'This map\'s dataset is not one of the sections.'
      : active ? `${row?.index}: shown on the map. Click to switch off and colour by the grouping again.` : `Colour the map by ${row?.index}.`,
  }, {
    id: 'plot',
    header: 'Distribution',
    info: 'Plot the values of this feature in the two groups of every section.',
    valueOf: row => this.crossByName.get(String(row?.index))?.id ?? '',
    tooltip: row => `Plot ${row?.index} in the two groups of every section.`,
    labels: ['Plot', 'Plot'],
  }];

  onCrossAction(ev: { id: string; value: string; active: boolean }): void {
    if (ev.id === 'plot') { this.plotFeature(ev.value); return; }
    const f = this.crossResult?.features.find(x => x.id === ev.value);
    if (!f) return;
    if (!ev.active) {
      this.shown = null;
      this.showRequest.emit(null);
      return;
    }
    this.shown = { id: f.id, name: f.name, symbol: f.symbol, category: f.category ?? '', obsm_key: f.obsm_key, column: f.column, obs_col: f.obs_col };
    this.showRequest.emit(this.shown);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Plots: the result as a table, as a z dot plot of the whole layer, or as the distributions of one feature.
  // ---------------------------------------------------------------------------------------------------------------
  /** The map's colour of each category of a grouping column (the host's categoryColorMap), for the map's own dataset. */
  @Input() categoryColors?: (col: string) => Record<string, string> | null;

  resultView: 'table' | 'z' | 'dist' = 'table';
  distFeatureId = '';
  distPanels: DistPanel[] = [];
  distLoading = false;
  distError = '';
  private distLoadedFor = '';
  private distSub?: Subscription;
  /** Single section: one panel per feature, in the table's order, DIST_PAGE at a time; null = not in the dataset. */
  readonly DIST_PAGE = 24;
  distLimit = 24;
  /** Single section: the feature a z-plot row or a Plot button asked for (outlined and scrolled to). */
  distHighlight = '';
  private singleValues = new Map<string, DistPanel | null>();

  /** A new result (or the other mode's result): the distribution starts at its first feature again. */
  private onNewResult(): void {
    const ids = this.featureOptions.map(o => o.id);
    if (!ids.includes(this.distFeatureId)) this.distFeatureId = ids[0] ?? '';
    this.distLoadedFor = '';
    this.distPanels = [];
    this.distError = '';
    this.singleValues.clear();
    this.distLimit = this.DIST_PAGE;
    this.distHighlight = '';
    if (this.resultView === 'dist') this.loadDist();
  }

  setView(v: 'table' | 'z' | 'dist'): void {
    this.resultView = v;
    if (v === 'dist') this.loadDist();
  }

  /** A Plot button or a click in the z plot: that feature's distribution. */
  plotFeature(id: string): void {
    this.distFeatureId = id;
    if (this.mode === 'single') this.distHighlight = id;
    this.setView('dist');
  }

  onDistFeature(id: string): void {
    this.distFeatureId = id;
    this.loadDist();
  }

  private idLabel(id: string, name: string): string { return id.includes('::') ? id.split('::').slice(1).join('::') : name; }

  /**
   * The current mode's result as feature options and z rows, in the table's order. Built once per result: a getter that
   * returned new arrays on every change-detection pass re-created the plot rows (clicks fell between them) and put the
   * feature select into an endless re-render.
   */
  private plotCacheKey: unknown[] = [];
  private plotFeatures: { id: string; label: string }[] = [];
  private plotRows: ZRow[] = [];

  get featureOptions(): { id: string; label: string }[] { this.refreshPlotCache(); return this.plotFeatures; }
  get zRows(): ZRow[] { this.refreshPlotCache(); return this.plotRows; }

  private refreshPlotCache(): void {
    const key = [this.mode, this.result, this.crossResult];
    if (key.every((k, i) => k === this.plotCacheKey[i])) return;
    this.plotCacheKey = key;
    const feats = this.mode === 'single' ? this.result?.features : this.crossResult?.features;
    this.plotFeatures = (feats ?? []).map(f => ({ id: f.id, label: this.idLabel(f.id, f.name) }));
    this.plotRows = this.buildZRows();
  }

  readonly trackOption = (_: number, o: { id: string }): string => o.id;

  private zFmt(z: number): string { return (z > 0 ? '+' : z < 0 ? '−' : '') + Math.abs(z).toFixed(2); }
  /** r with a real minus sign (plots only; the table keeps its own number format). */
  private rFmt(r: number): string { return (r < 0 ? '−' : '') + Math.abs(r).toFixed(3); }

  private buildZRows(): ZRow[] {
    if (this.mode === 'single') {
      return (this.result?.features ?? []).map(f => ({
        id: f.id, label: this.idLabel(f.id, f.name), fullName: f.name,
        dots: [{
          z: f.z, filled: f.q < 0.05, tipValue: `z ${this.zFmt(f.z)}`,
          tipLines: [f.name, `partial r ${this.rFmt(f.r)} · p ${this.pFmt(f.p)} · q ${this.pFmt(f.q)}`, `AUC ${f.auc.toFixed(2)} (unadjusted)`],
        }],
      }));
    }
    const res = this.crossResult;
    if (!res) return [];
    return res.features.map(f => ({
      id: f.id, label: this.shortName(f), fullName: f.name, median: f.median_z,
      dots: f.sections.flatMap((st, i) => st ? [{
        z: st.z, filled: true, tipValue: `z ${this.zFmt(st.z)}`,
        tipLines: [`${res.sections[i].label}: ${res.sections[i].group1} vs ${res.sections[i].group2}`,
          `partial r ${this.rFmt(st.r)} · p ${this.pFmt(st.p)} · q ${this.pFmt(st.q)}`],
      }] : []),
    }));
  }

  /** Colour of a group: the map's colour on the map's own dataset, else the same label-based palette the map uses. */
  private groupColor(datasetId: string, col: string, level: string): string {
    if (datasetId === this.datasetId && this.categoryColors) {
      try {
        const own = this.categoryColors(col)?.[level];
        if (own) return own;
      } catch { /* the map has not loaded this column */ }
    }
    const opts = datasetId === this.datasetId ? this.options : this.sections.find(s => s.datasetId === datasetId)?.options;
    const levels = opts?.groupings.find(g => g.column === col)?.levels.map(l => l.name) ?? [level];
    if (!levels.includes(level)) levels.push(level);
    return globalCategoryColors(levels, d3.schemeSet2)[levels.indexOf(level)] ?? '#94a3b8';
  }

  private getValues(datasetId: string, col: string, g1: string, g2: string, ids: string[]): Observable<ContrastValues> {
    let params = new HttpParams().set('group_col', col).set('group1', g1).set('group2', g2);
    for (const id of ids) params = params.append('feature_id', id);
    return this.http.get<ContrastValues>(`/api/datasets/${encodeURIComponent(datasetId)}/group_contrast_values`, { params, withCredentials: true });
  }

  private distGroups(datasetId: string, col: string, groups: [string, (number | null)[]][]): DistPanel['groups'] {
    return groups.map(([name, vals]) => ({
      name, values: vals.filter((x): x is number => x != null), color: this.groupColor(datasetId, col, name),
    }));
  }

  private loadDist(): void {
    if (this.mode === 'single') { this.loadSingleDist(); return; }
    // Across sections: the chosen feature, one panel per section.
    const fid = this.distFeatureId;
    const key = `${this.mode}|${fid}`;
    if (!fid || key === this.distLoadedFor) return;
    const res = this.crossResult, f = res?.features.find(x => x.id === fid);
    if (!res || !f) return;
    this.subscribeDist(forkJoin(res.sections.map(sec => this.getValues(sec.dataset_id, sec.group_col, sec.group1, sec.group2, [fid]))), vs => vs.map((v, i) => {
      const st = f.sections[i], sec = res.sections[i], vals = v.features[0];
      return {
        title: sec.label,
        subtitle: st ? `z ${this.zFmt(st.z)} · partial r ${this.rFmt(st.r)}` : 'not tested in this section',
        groups: this.distGroups(sec.dataset_id, v.group_col, [[v.group1, vals?.group1 ?? []], [v.group2, vals?.group2 ?? []]]),
      };
    }), key);
  }

  /** One section: the first distLimit features (enough pages to reach distHighlight), fetched 48 per request. */
  private loadSingleDist(): void {
    const res = this.result, id = this.datasetId;
    if (!res || !id) return;
    const at = res.features.findIndex(f => f.id === this.distHighlight);
    if (at >= this.distLimit) this.distLimit = Math.ceil((at + 1) / this.DIST_PAGE) * this.DIST_PAGE;
    const want = res.features.slice(0, this.distLimit);
    const panels = () => want.map(f => this.singleValues.get(f.id)).filter((p): p is DistPanel => !!p);
    const todo = want.filter(f => !this.singleValues.has(f.id)).map(f => f.id);
    if (!todo.length) { this.distPanels = panels(); return; }
    const chunks: string[][] = [];
    for (let k = 0; k < todo.length; k += 48) chunks.push(todo.slice(k, k + 48));
    const byId = new Map(res.features.map(f => [f.id, f]));
    this.subscribeDist(forkJoin(chunks.map(c => this.getValues(id, res.group_col, res.group1, res.group2, c))), vs => {
      for (const v of vs) {
        for (const fv of v.features) {
          const f = byId.get(fv.feature_id);
          if (!f) continue;
          this.singleValues.set(f.id, {
            id: f.id, title: this.idLabel(f.id, f.name), titleTip: f.name,
            subtitle: `z ${this.zFmt(f.z)} · q ${this.pFmt(f.q)}`,
            groups: this.distGroups(id, v.group_col, [[v.group1, fv.group1], [v.group2, fv.group2]]),
          });
        }
        for (const m of v.missing) this.singleValues.set(m, null);
      }
      return panels();
    }, 'single');
  }

  moreDist(): void {
    this.distLimit += this.DIST_PAGE;
    this.loadSingleDist();
  }

  get distMore(): number { return Math.min(this.DIST_PAGE, (this.result?.features.length ?? 0) - this.distLimit); }

  private subscribeDist<T>(request: Observable<T>, toPanels: (v: T) => DistPanel[], key: string): void {
    this.distSub?.unsubscribe();
    this.distLoading = true;
    this.distError = '';
    this.distSub = request.subscribe({
      next: v => { this.distPanels = toPanels(v); this.distLoadedFor = key; this.distLoading = false; },
      error: err => {
        this.distLoading = false;
        this.distPanels = [];
        this.distError = describeApiError(err, 'Could not load the values of this feature.');
      },
    });
  }
}
