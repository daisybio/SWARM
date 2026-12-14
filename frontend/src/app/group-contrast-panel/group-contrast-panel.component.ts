import { Component, EventEmitter, Input, OnChanges, OnDestroy, Output, SimpleChanges } from '@angular/core';
import { CommonModule } from '@angular/common';
import { HttpClient, HttpParams } from '@angular/common/http';
import { Subscription } from 'rxjs';
import { MatButtonModule } from '@angular/material/button';
import { MatCheckboxModule } from '@angular/material/checkbox';
import { MatFormField, MatLabel } from '@angular/material/form-field';
import { MatOption, MatSelect } from '@angular/material/select';
import { MatIconModule } from '@angular/material/icon';
import { MatTooltipModule } from '@angular/material/tooltip';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import { describeApiError } from '../api-error';
import { groupingLabel } from '../grouping-labels';
import { CustomRowAction, FilterableTableComponent } from '../filterable-table/filterable-table.component';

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
@Component({
  selector: 'app-group-contrast-panel',
  standalone: true,
  imports: [CommonModule, FilterableTableComponent, MatButtonModule, MatCheckboxModule, MatFormField, MatLabel, MatOption, MatSelect,
    MatIconModule, MatTooltipModule, MatProgressSpinnerModule],
  templateUrl: './group-contrast-panel.component.html',
  styleUrls: ['./group-contrast-panel.component.scss'],
})
export class GroupContrastPanelComponent implements OnChanges, OnDestroy {
  constructor(private http: HttpClient) {}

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
      next: res => { this.result = res; this.buildTable(res); this.isRunning = false; },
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
}
