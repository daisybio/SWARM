import { Component, EventEmitter, Input, OnChanges, OnDestroy, Output, SimpleChanges } from '@angular/core';
import { CommonModule } from '@angular/common';
import { HttpClient, HttpParams } from '@angular/common/http';
import { forkJoin, Subject, Subscription } from 'rxjs';
import { debounceTime } from 'rxjs/operators';
import { MatAutocompleteModule } from '@angular/material/autocomplete';
import { MatButtonModule } from '@angular/material/button';
import { MatButtonToggleModule } from '@angular/material/button-toggle';
import { MatCheckboxModule } from '@angular/material/checkbox';
import { MatFormField, MatLabel } from '@angular/material/form-field';
import { MatInputModule } from '@angular/material/input';
import { MatOption, MatSelect } from '@angular/material/select';
import { MatIconModule } from '@angular/material/icon';
import { MatTooltipModule } from '@angular/material/tooltip';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import { describeApiError } from '../api-error';
import { groupingLabel } from '../grouping-labels';
import { CustomRowAction, FilterableTableComponent } from '../filterable-table/filterable-table.component';
import { ContrastFeatureRef } from '../group-contrast-panel/group-contrast-panel.component';
import { EffectRow, GradientEffectPlotComponent } from './gradient-effect-plot.component';
import { GradientProfilePlotComponent, ProfileBin, ProfilePanel } from './gradient-profile-plot.component';
import { GradientRegionMapComponent, RegionMap } from './gradient-region-map.component';

interface Grouping { column: string; levels: { name: string; n: number }[]; }
interface Layer { category: string; label: string; n_features: number; description?: string; }
/** One statistical approach, described by the backend (spatial_gradient.GradientMethod.info). */
interface GradientMethod {
  id: string; label: string; description: string; caveat: string;
  draws: { label: string; default: number; options: number[] } | null;
  effect_label: string; effect_info: string; interval_label: string; p_info: string;
  columns: { key: string; label: string; info: string }[];
}
interface GradientOptions {
  groupings: Grouping[]; layers: Layer[]; composition_table: string | null; depth_columns: string[];
  methods: GradientMethod[]; default_method: string; n_bins: number; has_coordinates: boolean; st_stage?: string | null;
  /** Attribute columns holding only 0 and 1: their spots with value 1 are the region, without a "highest %". */
  zero_one_columns: (FeatureHit & { n: number })[];
}
interface GradientRow {
  id: string; name: string; symbol: string;
  category: string | null; obsm_key: string | null; column: string | null; obs_col: string | null;
  near: number | null; far: number | null; effect: number | null; lo: number | null; hi: number | null;
  p: number | null; q: number | null; extra: { [key: string]: number | null };
}
interface RegionSummary { label: string; source: string; n_region: number; tested_label: string; n_tested: number; max_distance: number; }
interface GradientResult {
  region: RegionSummary; category: string; label: string; method: GradientMethod; n_draws: number; p_resolution: number | null;
  /** Bins actually used (tied distances stay together, so there can be fewer than options.n_bins), and the distance
   *  range of the nearest and the farthest bin. */
  n_bins?: number; near_range?: (number | null)[]; far_range?: (number | null)[];
  adjustment: { composition_applied: boolean; composition_table: string | null; depth_applied: boolean; depth_columns: string[]; n_covariates: number };
  notes: string[]; dropped: string[]; features: GradientRow[];
}
interface ProfileResponse {
  bins: ProfileBin[]; band_label: string; missing: string[];
  features: { feature_id: string; name: string; overall: number; mean: number[]; lo: number[] | null; hi: number[] | null }[];
}
interface FeatureHit { id: string; name: string; label: string; category?: string; }

type ResultView = 'table' | 'effect' | 'profile' | 'region';

/**
 * Spatial Gradient: how every feature of one layer changes with the distance to a reference region (annotated classes, the
 * top spots of a score, or the spots with value 1 in a 0/1 column). The statistics live in backend/spatial_gradient.py, and the backend also describes them: the
 * Method select, the table columns, the axis labels, the intervals and the caveats are drawn from `options.methods` and
 * `result.method`. A new method there appears here without a change in this component.
 */
@Component({
  selector: 'app-spatial-gradient-panel',
  standalone: true,
  imports: [CommonModule, FilterableTableComponent, GradientEffectPlotComponent, GradientProfilePlotComponent, GradientRegionMapComponent,
    MatAutocompleteModule, MatButtonModule, MatButtonToggleModule, MatCheckboxModule, MatFormField, MatLabel, MatInputModule, MatOption,
    MatSelect, MatIconModule, MatTooltipModule, MatProgressSpinnerModule],
  templateUrl: './spatial-gradient-panel.component.html',
  styleUrls: ['./spatial-gradient-panel.component.scss'],
})
export class SpatialGradientPanelComponent implements OnChanges, OnDestroy {
  constructor(private http: HttpClient) {
    this.searchSub = this.scoreQuery$.pipe(debounceTime(250)).subscribe(q => this.searchScores(q));
  }

  @Input() datasetId: string | undefined;
  @Input() isCompare = false;
  /** The map's current colour property: a Show button is only "on" while the map still shows it. */
  @Input() mapView = '';

  /** The grouping column of the region: the parent colours the map by it. */
  @Output() groupingSelected = new EventEmitter<string>();
  /** The pre-selected default grouping (new dataset), for the parent to apply while this tab is the active one. */
  @Output() defaultGroupingReady = new EventEmitter<string>();
  /** A Show button: that feature goes on the map; null = back to colouring by the grouping. */
  @Output() showRequest = new EventEmitter<ContrastFeatureRef | null>();

  options: GradientOptions | null = null;
  isLoadingOptions = false;
  optionsError = '';

  regionType: 'classes' | 'score' = 'classes';
  groupCol = '';
  regionLevels: string[] = [];
  scoreFeature: FeatureHit | null = null;
  /** Text of the search field: what is typed, or the name of the picked feature. */
  scoreText = '';
  scoreHits: FeatureHit[] = [];
  /** scoreHits grouped by layer, in the order of the layers. */
  scoreGroups: { label: string; hits: FeatureHit[] }[] = [];
  scoreError = '';
  regionTop = 10;
  readonly TOP_OPTIONS = [5, 10, 20];
  /** 'outside' | 'all' | 'level:<class>' */
  tested = 'outside';
  category = '';
  adjustDepth = false;
  adjustComposition = false;
  methodId = '';
  draws: number | null = null;

  result: GradientResult | null = null;
  isRunning = false;
  runError = '';
  resultView: ResultView = 'table';
  tableData: { [col: string]: { [name: string]: number } } = {};
  columnInfo: { [col: string]: string } = {};
  effectRows: EffectRow[] = [];
  shown: ContrastFeatureRef | null = null;
  private rowByName = new Map<string, GradientRow>();

  private optionsSub?: Subscription;
  private runSub?: Subscription;
  private profileSub?: Subscription;
  private regionSub?: Subscription;
  private hitsSub?: Subscription;
  private searchSub: Subscription;
  private readonly scoreQuery$ = new Subject<string>();

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['datasetId'] && this.datasetId) this.loadOptions();
  }

  ngOnDestroy(): void {
    for (const s of [this.optionsSub, this.runSub, this.profileSub, this.regionSub, this.hitsSub, this.searchSub]) s?.unsubscribe();
  }

  private url(route: string): string { return `/api/datasets/${encodeURIComponent(this.datasetId!)}/${route}`; }

  // --------------------------------------------------------------------------------------------------- choices
  get levels(): { name: string; n: number }[] { return this.options?.groupings.find(g => g.column === this.groupCol)?.levels ?? []; }
  /** Classes that can be tested: those of the grouping that are not part of the region. */
  get testableLevels(): { name: string; n: number }[] {
    return this.regionType === 'classes' ? this.levels.filter(l => !this.regionLevels.includes(l.name)) : this.levels;
  }
  get layerDescription(): string { return this.options?.layers.find(l => l.category === this.category)?.description ?? ''; }
  get method(): GradientMethod | undefined { return this.options?.methods.find(m => m.id === this.methodId); }
  get depthAvailable(): boolean { return (this.options?.depth_columns?.length ?? 0) > 0; }
  get compositionAvailable(): boolean { return !!this.options?.composition_table; }
  get regionReady(): boolean { return this.regionType === 'classes' ? this.regionLevels.length > 0 : !!this.scoreFeature; }
  /** n of the 0/1 column with this id; undefined for a score. */
  zeroOneN(id: string | undefined): number | undefined { return this.options?.zero_one_columns.find(c => c.id === id)?.n; }
  get canRun(): boolean { return this.regionReady && !!this.category && !!this.methodId && !this.isRunning; }
  label(col: string): string { return groupingLabel(col); }

  private loadOptions(): void {
    this.optionsSub?.unsubscribe();
    this.options = null;
    this.optionsError = '';
    this.isLoadingOptions = true;
    this.clearResult();
    this.optionsSub = this.http.get<GradientOptions>(this.url('spatial_gradient_options'), { withCredentials: true }).subscribe({
      next: o => {
        this.options = o;
        this.isLoadingOptions = false;
        const g = o.groupings.find(x => x.column === 'pathologist_annotation') ?? o.groupings[0];
        this.groupCol = g?.column ?? '';
        this.regionType = g ? 'classes' : 'score';
        this.regionLevels = [];      // a deliberate choice: the largest class is rarely a sensible region
        this.scoreFeature = null;
        this.scoreText = '';
        this.setHits(o.zero_one_columns);
        this.tested = 'outside';
        this.category = (o.layers.find(l => l.category === 'pathway') ?? o.layers[0])?.category ?? '';
        this.adjustDepth = false;
        this.adjustComposition = false;
        this.setMethod(o.default_method);
        this.shown = null;
        // deferred: emitting inside change detection would change the parent's bindings mid-check
        if (this.groupCol) {
          const col = this.groupCol;
          Promise.resolve().then(() => this.defaultGroupingReady.emit(col));
        }
      },
      error: err => {
        this.isLoadingOptions = false;
        this.optionsError = describeApiError(err, 'Could not load the options for this dataset.');
      },
    });
  }

  setMethod(id: string): void {
    this.methodId = id;
    this.draws = this.method?.draws?.default ?? null;
    this.clearResult();
  }

  setRegionType(t: 'classes' | 'score'): void {
    this.regionType = t;
    this.dropTestedOverlap();
    this.clearResult();
  }

  onGroupColChange(col: string): void {
    this.groupCol = col;
    this.regionLevels = [];
    this.tested = this.tested.startsWith('level:') ? 'outside' : this.tested;
    this.clearResult();
    this.shown = null;
    if (col) this.groupingSelected.emit(col);
  }

  onRegionLevels(v: string[]): void {
    this.regionLevels = v;
    this.dropTestedOverlap();
    this.clearResult();
  }

  /** Value of the "Spots to test" select. With a score or 0/1 region there is no Group by field: the select lists the
   *  classes of every grouping, so its value also names the grouping. */
  get testedValue(): string {
    if (this.regionType !== 'score' || !this.tested.startsWith('level:')) return this.tested;
    return this.scoreTestedValue(this.groupCol, this.tested.slice('level:'.length));
  }
  scoreTestedValue(col: string, cls: string): string { return `level:${col}${this.SEP}${cls}`; }
  private readonly SEP = '\u0001';

  onTestedChange(v: string): void {
    const at = v.indexOf(this.SEP);
    if (at < 0) {
      this.tested = v;
    } else {
      const col = v.slice('level:'.length, at);
      this.tested = 'level:' + v.slice(at + 1);
      if (col !== this.groupCol) {
        this.groupCol = col;
        this.regionLevels = [];
        this.groupingSelected.emit(col);
      }
    }
    this.clearResult();
  }

  private dropTestedOverlap(): void {
    if (this.tested.startsWith('level:') && !this.testableLevels.some(l => `level:${l.name}` === this.tested)) this.tested = 'outside';
  }

  onScoreInput(q: string): void {
    this.scoreText = q;
    this.scoreFeature = null;
    this.clearResult();
    this.scoreQuery$.next(q.trim());
  }

  private searchScores(q: string): void {
    this.hitsSub?.unsubscribe();
    this.scoreError = '';
    this.setHits(q ? [] : this.options?.zero_one_columns ?? []);   // nothing typed: suggest the ready-made regions
    if (!q || !this.datasetId) return;
    // The search covers every numeric table, also p-value and significance tables. Only the score layers of this tab
    // (and the 0/1 columns) make a sensible region, so ask for more hits and keep those.
    const params = new HttpParams().set('q', q).set('limit', '200');
    this.hitsSub = this.http.get<{ features: FeatureHit[] }>(this.url('correlation_features'), { params, withCredentials: true }).subscribe({
      next: res => {
        const ok = new Set([...(this.options?.layers ?? []).map(l => l.category), 'obs_metadata']);
        const zeroOne = new Set((this.options?.zero_one_columns ?? []).map(c => c.id));
        this.setHits(res.features.filter(f => zeroOne.has(f.id) || (f.category !== undefined && ok.has(f.category))).slice(0, 40));
        if (!this.scoreHits.length) this.scoreError = `No score matches "${q}".`;
      },
      error: err => { this.scoreError = describeApiError(err, 'The search failed.'); },
    });
  }

  private setHits(hits: FeatureHit[]): void {
    this.scoreHits = hits;
    const zeroOne = new Set((this.options?.zero_one_columns ?? []).map(c => c.id));
    const order = (this.options?.layers ?? []).map(l => l.label);
    const groups = new Map<string, FeatureHit[]>();
    for (const h of hits) {
      const label = zeroOne.has(h.id) ? '0/1 columns' : h.label || 'Other';
      groups.set(label, [...(groups.get(label) ?? []), h]);
    }
    const rank = (l: string) => l === '0/1 columns' ? -1 : order.indexOf(l) < 0 ? order.length : order.indexOf(l);
    this.scoreGroups = [...groups.entries()].sort((a, b) => rank(a[0]) - rank(b[0])).map(([label, hits]) => ({ label, hits }));
  }
  /** The name without the layer prefix ("Pathway: Hypoxia" → "Hypoxia"): the group heading already says the layer. */
  hitShort(h: FeatureHit): string { const i = h.name.indexOf(': '); return i > 0 ? h.name.slice(i + 2) : h.name; }

  onScorePicked(hit: FeatureHit): void {
    this.scoreFeature = hit;
    this.scoreText = hit.name;
    this.clearResult();
  }
  readonly hitName = (hit: FeatureHit | string | null): string => typeof hit === 'string' ? hit : hit?.name ?? '';

  private regionParams(): HttpParams {
    let p = new HttpParams().set('tested', this.tested.startsWith('level:') ? 'levels' : this.tested);
    if (this.groupCol) p = p.set('group_col', this.groupCol);
    if (this.tested.startsWith('level:')) p = p.append('tested_level', this.tested.slice('level:'.length));
    if (this.regionType === 'score') return p.set('region_feature', this.scoreFeature!.id).set('region_top', this.regionTop);
    for (const l of this.regionLevels) p = p.append('region_level', l);
    return p;
  }
  private methodParams(p: HttpParams): HttpParams {
    p = p.set('method', this.methodId);
    return this.draws ? p.set('draws', this.draws) : p;
  }

  // --------------------------------------------------------------------------------------------------- run
  clearResult(): void {
    this.runSub?.unsubscribe();
    this.profileSub?.unsubscribe();
    this.regionSub?.unsubscribe();
    this.isRunning = false;
    this.result = null;
    this.runError = '';
    this.profiles.clear();
    this.profilePanels = [];
    this.profileLoading = false;
    this.profileError = '';
    this.profileLimit = this.PAGE;
    this.highlightId = '';
    this.regionMap = null;
    this.regionError = '';
    this.regionLoading = false;
    this.disagree = 0;
  }

  run(): void {
    if (!this.canRun || !this.datasetId) return;
    this.clearResult();
    this.isRunning = true;
    let params = this.methodParams(this.regionParams()).set('category', this.category);
    if (this.adjustDepth) params = params.set('adjust_depth', 'true');
    if (this.adjustComposition) params = params.set('adjust_composition', 'true');
    this.runSub = this.http.get<GradientResult>(this.url('spatial_gradient'), { params, withCredentials: true }).subscribe({
      next: res => {
        this.isRunning = false;
        this.result = res;
        this.buildViews(res);
        this.setView(this.resultView);
      },
      error: err => {
        this.isRunning = false;
        this.runError = describeApiError(err, 'The gradient could not be computed.');
      },
    });
  }

  private buildViews(res: GradientResult): void {
    const m = res.method;
    this.rowByName = new Map(res.features.map(f => [f.name, f]));
    const col = (fn: (f: GradientRow) => number | null) => Object.fromEntries(res.features.map(f => [f.name, fn(f) ?? NaN]));
    const near = this.NEAR, far = this.FAR;
    const data: typeof this.tableData = { [near]: col(f => f.near), [far]: col(f => f.far), [m.effect_label]: col(f => f.effect) };
    const bins = res.n_bins ?? this.options?.n_bins ?? 6;
    const adjusted = res.adjustment.n_covariates > 0;
    const rawNote = adjusted ? ` Not adjusted for the covariates, unlike ${m.effect_label}, so the two can point in different directions.` : '';
    const range = (r?: (number | null)[]) => r && r[0] != null && r[1] != null ? ` (${r[0]} to ${r[1]} spot pitches)` : '';
    this.columnInfo = {
      [near]: `Mean of the raw values in the nearest of ${bins} distance bins${range(res.near_range)}.${rawNote}`,
      [far]: `Mean of the raw values in the farthest of ${bins} distance bins${range(res.far_range)}.${rawNote}`,
      [m.effect_label]: m.effect_info,
      'p': m.p_info,
      'q (BH)': 'Benjamini-Hochberg false discovery rate within this layer.',
    };
    for (const c of m.columns) {
      data[c.label] = col(f => f.extra[c.key]);
      this.columnInfo[c.label] = c.info;
    }
    data['p'] = col(f => f.p);
    data['q (BH)'] = col(f => f.q);
    this.tableData = data;
    // With covariates, count the features whose raw near/far difference points against the adjusted r.
    this.disagree = adjusted ? res.features.filter(f => f.effect !== null && f.near !== null && f.far !== null
      && Math.abs(f.effect) >= 0.05 && Math.sign(f.far - f.near) !== 0 && Math.sign(f.far - f.near) !== Math.sign(f.effect)).length : 0;
    this.effectRows = res.features.filter(f => f.effect !== null).map(f => ({
      id: f.id, label: this.shortName(f), fullName: f.name, effect: f.effect!, lo: f.lo, hi: f.hi, filled: f.q !== null && f.q < 0.05,
      tipLines: [`${m.effect_label} ${this.signed(f.effect!)} · p ${this.pFmt(f.p)} · q ${this.pFmt(f.q)}`,
        ...(f.lo !== null && f.hi !== null ? [`${m.interval_label}: ${this.signed(f.lo)} to ${this.signed(f.hi)}`] : [])],
    }));
  }

  readonly NEAR = 'Raw mean near';
  readonly FAR = 'Raw mean far';
  /** Features whose raw near/far direction contradicts the covariate-adjusted effect (0 without covariates). */
  disagree = 0;

  private shortName(f: { id: string; name: string }): string { return f.id.includes('::') ? f.id.split('::').slice(1).join('::') : f.name; }
  private signed(v: number): string { return (v < 0 ? '−' : '') + Math.abs(v).toFixed(2); }
  pFmt(v: number | null): string { return v === null ? 'n/a' : v < 0.001 ? v.toExponential(1) : v.toFixed(3); }

  get adjustmentNote(): string {
    const a = this.result?.adjustment;
    if (!a) return '';
    const parts = [a.composition_applied ? `cell-type composition (${a.composition_table})` : '', a.depth_applied ? `sequencing depth (${a.depth_columns.join(', ')})` : ''].filter(Boolean);
    return parts.length ? `Adjusted for ${parts.join(' and ')}.` : 'Not adjusted for any covariate.';
  }
  get drawsNote(): string {
    const r = this.result;
    return r?.n_draws && r.method.draws ? `${r.method.draws.label}: ${r.n_draws} (smallest possible p ${this.pFmt(r.p_resolution)}).` : '';
  }

  // --------------------------------------------------------------------------------------------------- views
  setView(v: ResultView): void {
    this.resultView = v;
    if (v === 'profile') this.loadProfiles();
    if (v === 'region') this.loadRegion();
  }

  readonly PAGE = 12;
  profileLimit = 12;
  profilePanels: ProfilePanel[] = [];
  profileBins: ProfileBin[] = [];
  bandLabel = '';
  profileLoading = false;
  profileError = '';
  highlightId = '';
  /** Loaded panels by feature id; null = the dataset has no such feature. */
  private profiles = new Map<string, ProfilePanel | null>();

  get profileMore(): number { return Math.min(this.PAGE, (this.result?.features.length ?? 0) - this.profileLimit); }

  plotFeature(id: string): void {
    this.highlightId = id;
    this.setView('profile');
  }

  moreProfiles(): void {
    this.profileLimit += this.PAGE;
    this.loadProfiles();
  }

  /** The first profileLimit features in the table's order (enough pages to reach the highlighted one). */
  private loadProfiles(): void {
    const res = this.result;
    if (!res) return;
    const at = res.features.findIndex(f => f.id === this.highlightId);
    if (at >= this.profileLimit) this.profileLimit = Math.ceil((at + 1) / this.PAGE) * this.PAGE;
    const want = res.features.slice(0, this.profileLimit);
    const show = () => { this.profilePanels = want.map(f => this.profiles.get(f.id)).filter((p): p is ProfilePanel => !!p); };
    const todo = want.filter(f => !this.profiles.has(f.id)).map(f => f.id);
    this.profileSub?.unsubscribe();
    if (!todo.length) { this.profileLoading = false; show(); return; }
    const chunks: string[][] = [];
    for (let k = 0; k < todo.length; k += 48) chunks.push(todo.slice(k, k + 48));
    const base = this.methodParams(this.regionParams());
    const byId = new Map(res.features.map(f => [f.id, f]));
    this.profileLoading = true;
    this.profileError = '';
    this.profileSub = forkJoin(chunks.map(ids => this.http.get<ProfileResponse>(this.url('spatial_gradient_profiles'),
      { params: ids.reduce((p, id) => p.append('feature_id', id), base), withCredentials: true }))).subscribe({
      next: answers => {
        for (const a of answers) {
          this.profileBins = a.bins;
          this.bandLabel = a.band_label;
          for (const p of a.features) {
            const f = byId.get(p.feature_id)!;
            this.profiles.set(f.id, {
              id: f.id, title: this.shortName(f), titleTip: f.name, overall: p.overall, mean: p.mean, lo: p.lo, hi: p.hi,
              subtitle: `${f.effect === null ? '' : `${res.method.effect_label} ${this.signed(f.effect)} · `}q ${this.pFmt(f.q)}`,
            });
          }
          for (const id of a.missing) this.profiles.set(id, null);
        }
        this.profileLoading = false;
        show();
      },
      error: err => {
        this.profileLoading = false;
        this.profileError = describeApiError(err, 'Could not load the distance profiles.');
      },
    });
  }

  regionMap: RegionMap | null = null;
  regionError = '';
  regionLoading = false;

  private loadRegion(): void {
    if (this.regionMap || !this.regionReady) return;
    this.regionSub?.unsubscribe();
    this.regionError = '';
    this.regionLoading = true;
    this.regionSub = this.http.get<RegionMap>(this.url('spatial_gradient_region'), { params: this.regionParams(), withCredentials: true }).subscribe({
      next: m => { this.regionMap = m; this.regionLoading = false; },
      error: err => { this.regionLoading = false; this.regionError = describeApiError(err, 'Could not load the region.'); },
    });
  }

  // --------------------------------------------------------------------------------------------------- map buttons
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
    header: 'Profile',
    info: 'Plot this feature against the distance to the region.',
    valueOf: row => this.rowByName.get(String(row?.index))?.id ?? '',
    tooltip: row => `Plot ${row?.index} against the distance.`,
    labels: ['Plot', 'Plot'],
  }];

  /** `shown`, but only while the map still shows it (another colour property picked elsewhere switches the button off). */
  get activeShown(): { id: string; value: string } | null {
    if (!this.shown) return null;
    const f = this.shown;
    const view = f.category === 'pathway' ? 'pathway_activity' : f.category === 'gene_expression' ? 'gene_expression'
      : f.category === 'obs_metadata' ? f.obs_col || f.column || '' : 'spatial_feature';
    return this.mapView === view ? { id: 'show', value: f.id } : null;
  }

  onCustomAction(ev: { id: string; value: string; active: boolean }): void {
    if (ev.id === 'plot') { this.plotFeature(ev.value); return; }
    const row = this.result?.features.find(f => f.id === ev.value);
    if (!row) return;
    this.shown = ev.active
      ? { id: row.id, name: row.name, symbol: row.symbol, category: row.category ?? '', obsm_key: row.obsm_key, column: row.column, obs_col: row.obs_col }
      : null;
    this.showRequest.emit(this.shown);
  }
}
