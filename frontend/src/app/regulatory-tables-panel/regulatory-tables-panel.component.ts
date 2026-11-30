import { Component, EventEmitter, Input, OnChanges, Output, SimpleChanges } from '@angular/core';
import { HttpClient } from '@angular/common/http';
import { CommonModule } from '@angular/common';
import { FilterableTableComponent } from '../filterable-table/filterable-table.component';
import { CellFeature } from '../hexagon-view/cell-feature.types';

export type RegulatoryTablesPanelKind =
  | 'ligand_receptor'
  | 'cell_comp_tf_activity'
  | 'tf_activity'
  | 'pathway_activity';

type TableData = { [col: string]: { [index: string]: string | number } } | string[];

/** Per-feature spatial autocorrelation from GET /api/autocorrelation/{dataset}/{name}. */
type AutocorrStats = { [feature: string]: { [stat: string]: number | null } };

/** Extra table columns -> keys in AutocorrStats entries. */
const AUTOCORR_COLUMNS: [string, string][] = [
  ["Moran's I", 'moranI'],
  ["Moran's I padj", 'moranI_padj'],
  ["Geary's C", 'gearyC'],
  ["Geary's C padj", 'gearyC_padj'],
];

interface RegulatoryTableConfig {
  /** Key into the `meta`/`metaCompare` blob holding this table's rows. */
  metaKey: string;
  actionColumns: string[];
  emptyMessage: string;
  heading: string;
  /** Key into `selectedItemMap` for the "current selection" readout, and the `view` string
   * forwarded on `itemSelected` — independent of `metaKey` and `updateColumn` (e.g. the TF
   * Activity table reads from meta['tf_names'] but reports/selects under view 'tf_activity'). */
  view: string;
  /** What the table's row index actually identifies — passed to <app-table>'s indexColumnLabel
   * instead of the generic "Index". */
  indexLabel: string;
  /** Score table whose Moran's I / Geary's C are added as columns (rows = its features). */
  autocorrName?: string;
}

interface RegulatoryTablesPanelConfig {
  /** feature-property key FilterableTableComponent.fetchAndUpdate writes fetched scores under;
   * must match the selectedView/selectedCompareView string the color-by renderer reads. */
  updateColumn: string;
  primary: RegulatoryTableConfig;
  /** Only 'ligand_receptor' has a second table (NMF factors), toggled against the primary one. */
  secondary?: RegulatoryTableConfig;
  /** Static "Score: ..." text. Omitted for 'ligand_receptor', whose score line is dynamic
   * (driven by showGlobalScores) and built separately. */
  scoreLabel?: string;
  /** Whether the compare instance's heading gets " Comparison" appended — true for tf_activity/
   * pathway_activity, false for ligand_receptor/cell_comp_tf_activity, matching the original
   * markup's (inconsistent, but faithfully preserved) main/compare heading text. */
  appendComparisonSuffix: boolean;
}

const CONFIG: Record<RegulatoryTablesPanelKind, RegulatoryTablesPanelConfig> = {
  ligand_receptor: {
    updateColumn: 'ligand_receptor_relationships',
    primary: {
      metaKey: 'ligand_receptor_global_scores',
      actionColumns: ['ligand_receptor_cosine_similarity', 'ligand_receptor_p_value', 'ligand_receptor_category'],
      emptyMessage: 'No ligand-receptor global scores loaded',
      heading: 'Ligand–Receptor Global Scores',
      view: 'ligand_receptor_global_scores',
      indexLabel: 'Ligand–Receptor Pair',
      autocorrName: 'ligand_receptor_cosine_similarity',
    },
    secondary: {
      metaKey: 'nmf_factors',
      actionColumns: ['ligand_receptor_NMF_factors'],
      emptyMessage: 'No ligand-receptor NMF factors loaded',
      heading: 'Ligand-Receptor NMF Scores',
      view: 'ligand_receptor_NMF_factors',
      indexLabel: 'NMF Factor',
      autocorrName: 'ligand_receptor_NMF_factors',
    },
    appendComparisonSuffix: false,
  },
  cell_comp_tf_activity: {
    updateColumn: 'cell_comp_tf_activity_similarity',
    primary: {
      metaKey: 'cell_comp_tf_activity_global_scores',
      actionColumns: ['cell_comp_tf_activity_cosine_similarity', 'cell_comp_tf_activity_category'],
      emptyMessage: 'No cell composition TF activity scores loaded',
      heading: 'Cell Composition TF Activity Global Scores',
      view: 'cell_comp_tf_activity_global_scores',
      indexLabel: 'TF',
      autocorrName: 'cell_comp_tf_activity_cosine_similarity',
    },
    scoreLabel: 'Cell composition TF activity similarity',
    appendComparisonSuffix: false,
  },
  tf_activity: {
    updateColumn: 'tf_activity',
    primary: {
      metaKey: 'tf_names',
      actionColumns: ['tf_activity_score_ulm', 'tf_activity_padj_ulm'],
      emptyMessage: 'No TF activity scores loaded',
      heading: 'TF Activity',
      view: 'tf_activity',
      indexLabel: 'TF',
      autocorrName: 'tf_activity_score_ulm',
    },
    scoreLabel: 'TF activity (ULM)',
    appendComparisonSuffix: true,
  },
  pathway_activity: {
    // NB: the original compare-side markup bound updateColumn to the typo 'pathwayActivity'
    // instead of 'pathway_activity' — see class doc below. Fixed here since this constant is
    // now shared by both instances.
    updateColumn: 'pathway_activity',
    primary: {
      metaKey: 'pathway_names',
      actionColumns: ['pathway_activity_score_mlm', 'pathway_activity_padj_mlm'],
      emptyMessage: 'No pathway activity scores loaded',
      heading: 'Pathway Activity',
      view: 'pathway_activity',
      indexLabel: 'Pathway',
      autocorrName: 'pathway_activity_score_mlm',
    },
    scoreLabel: 'Pathway activity (MLM)',
    appendComparisonSuffix: true,
  },
};

/**
 * Renders one of the four structurally-similar "regulatory scores" sidebar tabs — Ligand-Receptor
 * Relationships, Cell Composition TF Activity, TF Activity, and Pathway Activity — for one side
 * (main or compare). Extracted from HexagonPlotComponent, which used to hand-duplicate each tab's
 * markup verbatim for main vs. compare.
 *
 * A single `kind`-driven component was chosen over four separate ones: three of the four kinds
 * (cell_comp_tf_activity, tf_activity, pathway_activity) are byte-for-byte the same shape — one
 * "current selection" readout plus one `<app-table>` — differing only in which meta key/action
 * columns/updateColumn/copy they use. Only 'ligand_receptor' adds a second table (NMF factors)
 * behind a toggle. Centralizing the per-kind strings in one CONFIG map (rather than four templates
 * each repeating them) is also what surfaces the bugs below as a single fix instead of four.
 *
 * Bugs found in the original markup and fixed here (flagged per refactor convention, not silently):
 * 1. Functional bug: "Compare - Pathway Activity"'s `<app-table>` bound
 *    `[updateColumn]="'pathwayActivity'"` (camelCase) while every other instance — including the
 *    main-side Pathway Activity tab — used `'pathway_activity'`. FilterableTableComponent writes
 *    fetched scores to `feature.properties[updateColumn]`, and color-by rendering reads
 *    `feature.properties['pathway_activity']` (matching `selectedCompareView`), so selecting a
 *    pathway on the compare side wrote the score under a property the map never looks at,
 *    silently breaking compare-side pathway activity coloring. Fixed by using one shared
 *    `updateColumn` constant per kind.
 * 2. Cosmetic bug: every compare-side `<app-table>` across all four tabs omitted `[emptyMessage]`
 *    (present on every main-side instance), so an empty compare table showed a blank string
 *    instead of the explanatory message. Fixed by driving `emptyMessage` from the same per-kind
 *    config regardless of `isCompare`.
 *
 * Preserved as-is (not bugs, just pre-existing quirks kept faithfully):
 * - `showGlobalScores` (kind 'ligand_receptor' only) is a single boolean owned by
 *   HexagonPlotComponent, bound identically into both the main and compare instance — there was
 *   never a separate per-side toggle, so toggling either instance's button already flips both.
 *   Kept as an @Input()/@Output() pair rather than local state so that behavior is unchanged.
 * - Only tf_activity/pathway_activity append " Comparison" to the compare-side heading; the
 *   ligand_receptor and cell_comp_tf_activity headings are identical on both sides.
 * - The ligand_receptor "Selected Index"/"Selected index" readout label capitalization genuinely
 *   differs between the original main (capital I) and compare (lowercase i) markup; reproduced
 *   verbatim via `selectedIndexLabel` rather than normalized, since it has no functional effect.
 * - The ligand_receptor readout pipes each selected item through `json` before falling back with
 *   `||` (so a selection renders quoted, e.g. `"Slc2a1"`); the other three tabs don't. Preserved
 *   verbatim rather than unified, since changing it would change rendered text.
 */
import { MatIconModule } from '@angular/material/icon';
import { MatButtonModule } from '@angular/material/button';
import { MatButtonToggleModule } from '@angular/material/button-toggle';
import { MatTooltipModule } from '@angular/material/tooltip';
import { InfoService } from '../info.service';
import { SessionService } from '../session.service';

@Component({
  selector: 'app-regulatory-tables-panel',
  standalone: true,
  imports: [CommonModule, FilterableTableComponent, MatIconModule, MatButtonModule, MatButtonToggleModule, MatTooltipModule],
  templateUrl: './regulatory-tables-panel.component.html',
  styleUrls: ['./regulatory-tables-panel.component.scss'],
})
export class RegulatoryTablesPanelComponent implements OnChanges {
  constructor(
    public infoService: InfoService,
    private http: HttpClient,
    private sessionService: SessionService,
  ) {}

  /** Table data with the autocorrelation columns merged in. Kept as fields (not getters) so
   * <app-table> only rebuilds when the data really changes. */
  primaryTableData: TableData = [];
  secondaryTableData: TableData = [];
  /** Autocorrelation per score table name, for the current datasetId. */
  private autocorr: { [name: string]: AutocorrStats } = {};

  @Input({ required: true }) kind!: RegulatoryTablesPanelKind;
  @Input() isCompare = false;

  /** Raw `meta`/`metaCompare` blob; which key(s) are read from it is derived from `kind`. */
  @Input() meta: { [key: string]: any } = {};
  /** Raw `selectedItemByView`/`selectedItemByViewCompare` map, for the "current selection" readout. */
  @Input() selectedItemMap: { [view: string]: string | null } = {};
  /** Row each map view actually shows (incl. the default row painted before any table click); fallback for the readout. */
  @Input() shownItemMap: { [view: string]: string | null } = {};
  /** Row last clicked in this panel's tables, per map view: the readout follows it even if the parent's maps lag. */
  private clickedItem: { [view: string]: string } = {};
  @Input() features: CellFeature[] = [];
  @Input() datasetId?: string;

  @Input() showGlobalScores = true;
  @Output() showGlobalScoresChange = new EventEmitter<boolean>();

  /**
   * Emits in place of the original's per-call-site `onItemSelected($event, view[, true])`. The
   * parent is expected to call its own onItemSelected(event.event, event.view, isCompare) —
   * that also triggers fetchAndUpdate/color updates — not just record the selection itself.
   */
  @Output() itemSelected = new EventEmitter<{ event: { gene: string; action: string }; view: string }>();
  @Output() tableLoadingChange = new EventEmitter<{ loading: boolean; isCompare: boolean }>();
  /** Relayed from `<app-table>`; the parent binds updateHexColors() (main) / repaintBothViews()
   * (compare) at the two call sites, matching the original's pre-existing main/compare asymmetry. */
  @Output() featuresUpdated = new EventEmitter<void>();

  private get activeConfig(): RegulatoryTablesPanelConfig {
    return CONFIG[this.kind];
  }

  get hasSecondaryTable(): boolean {
    return !!this.activeConfig.secondary;
  }

  get selectionLabel(): string {
    return this.isCompare ? 'Comparison selection' : 'Current selection';
  }

  get selectedIndexLabel(): string {
    return this.kind === 'ligand_receptor' && !this.isCompare ? 'Selected Index' : 'Selected index';
  }

  get scoreLine(): string {
    return this.kind === 'ligand_receptor'
      ? (this.showGlobalScores ? 'Global scores' : 'NMF factors')
      : this.activeConfig.scoreLabel ?? '';
  }

  get updateColumn(): string {
    return this.activeConfig.updateColumn;
  }

  get primaryData(): TableData {
    return this.meta[this.activeConfig.primary.metaKey] ?? [];
  }

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['datasetId']) {
      this.clickedItem = {};
      this.autocorr = {};
    }
    if (changes['datasetId'] || changes['kind']) {
      this.fetchAutocorrelation();
    }
    // Only when the table inputs change: a new `shownItemMap` after every row click must not rebuild the
    // tables (the table would jump back to page 1 and drop its filters / sort).
    if (changes['datasetId'] || changes['kind'] || changes['meta'] || changes['isCompare']) {
      this.rebuildTables();
    }
  }

  /** Fetch Moran's I / Geary's C for the score tables shown by this panel (missing ones are skipped). */
  private fetchAutocorrelation(): void {
    const datasetId = this.datasetId;
    if (!datasetId || !this.kind) return;
    const names = [this.activeConfig.primary.autocorrName, this.activeConfig.secondary?.autocorrName]
      .filter((name): name is string => !!name && !(name in this.autocorr));
    for (const name of names) {
      this.http
        .get<{ features: AutocorrStats }>(
          `${this.sessionService.apiUrl}/api/autocorrelation/${encodeURIComponent(datasetId)}/${encodeURIComponent(name)}`,
          { withCredentials: true },
        )
        .subscribe({
          next: (res) => {
            if (datasetId !== this.datasetId) return;
            this.autocorr[name] = res?.features ?? {};
            this.rebuildTables();
          },
          error: () => {
            this.autocorr[name] = {};
          },
        });
    }
  }

  private rebuildTables(): void {
    if (!this.kind) return;
    const config = this.activeConfig;
    this.primaryTableData = this.withAutocorrelation(this.primaryData, config.primary.autocorrName);
    this.secondaryTableData = config.secondary
      ? this.withAutocorrelation(this.secondaryData, config.secondary.autocorrName)
      : [];
  }

  /** Add Moran's I / Geary's C columns (+ adjusted p-values) to a table's rows. */
  private withAutocorrelation(data: TableData, name?: string): TableData {
    const stats = name ? this.autocorr[name] : undefined;
    if (!stats || Object.keys(stats).length === 0 || !data) return data;

    const isList = Array.isArray(data);
    const table: { [col: string]: { [index: string]: any } } = isList ? {} : { ...(data as any) };
    const index = isList
      ? (data as string[]).map(String)
      : Object.keys(Object.values(table)[0] ?? {});
    if (index.length === 0) return data;

    for (const [column, key] of AUTOCORR_COLUMNS) {
      const values: { [index: string]: any } = {};
      let found = false;
      for (const idx of index) {
        const value = stats[idx]?.[key];
        // keep every row index (also without a value), the table derives its rows from the first column
        values[idx] = value ?? null;
        found = found || value != null;
      }
      if (found) table[column] = values;
    }
    return Object.keys(table).length ? table : data;
  }

  get primaryActionColumns(): string[] {
    return this.activeConfig.primary.actionColumns;
  }

  get primaryEmptyMessage(): string {
    return this.activeConfig.primary.emptyMessage;
  }

  get primaryHeading(): string {
    return this.headingFor(this.activeConfig.primary);
  }

  get primaryIndexLabel(): string {
    return this.activeConfig.primary.indexLabel;
  }

  get primarySelectedItem(): string | null {
    return this.unquoted(this.selectedItemMap[this.activeConfig.primary.view] ?? this.clickedItem[this.activeConfig.primary.view] ?? this.shownItemMap[this.activeConfig.primary.view]);
  }

  get secondaryData(): TableData {
    const secondary = this.activeConfig.secondary;
    return (secondary ? this.meta[secondary.metaKey] : undefined) ?? [];
  }

  get secondaryActionColumns(): string[] {
    return this.activeConfig.secondary?.actionColumns ?? [];
  }

  get secondaryEmptyMessage(): string {
    return this.activeConfig.secondary?.emptyMessage ?? '';
  }

  get secondaryHeading(): string {
    const secondary = this.activeConfig.secondary;
    return secondary ? this.headingFor(secondary) : '';
  }

  get secondaryIndexLabel(): string {
    return this.activeConfig.secondary?.indexLabel ?? 'Index';
  }

  get secondarySelectedItem(): string | null {
    const secondary = this.activeConfig.secondary;
    return secondary ? this.unquoted(this.selectedItemMap[secondary.view] ?? this.clickedItem[secondary.view] ?? this.shownItemMap[secondary.view]) : null;
  }

  /** Index values can arrive wrapped in quotes (e.g. "COL3A1^ITGA10_ITGB1"); show them bare. */
  private unquoted(v: string | null | undefined): string | null {
    return typeof v === 'string' ? v.replace(/^["']+|["']+$/g, '') : (v ?? null);
  }

  private headingFor(table: RegulatoryTableConfig): string {
    return this.isCompare && this.activeConfig.appendComparisonSuffix
      ? `${table.heading} Comparison`
      : table.heading;
  }

  onPrimarySelected(event: { gene: string; action: string }): void {
    this.clickedItem[this.activeConfig.primary.view] = String(event.gene);
    this.itemSelected.emit({ event, view: this.activeConfig.primary.view });
  }

  onSecondarySelected(event: { gene: string; action: string }): void {
    const secondary = this.activeConfig.secondary;
    if (secondary) this.clickedItem[secondary.view] = String(event.gene);
    if (secondary) this.itemSelected.emit({ event, view: secondary.view });
  }
}
