import { NetworkBadgeComponent, RegulatoryNetworkInfo } from '../network-badge/network-badge.component';
import { Component, EventEmitter, Input, OnChanges, Output, SimpleChanges } from '@angular/core';
import { HttpClient } from '@angular/common/http';
import { CommonModule } from '@angular/common';
import { FilterableTableComponent } from '../filterable-table/filterable-table.component';
import { CellFeature } from '../hexagon-view/cell-feature.types';

export type RegulatoryTablesPanelKind =
  | 'ligand_receptor'
  | 'ligand_receptor_programs'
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
  /** InfoService score key of the heading's help button. */
  infoKey: string;
}

interface RegulatoryTablesPanelConfig {
  /** feature-property key FilterableTableComponent.fetchAndUpdate writes fetched scores under;
   * must match the selectedView/selectedCompareView string the color-by renderer reads. */
  updateColumn: string;
  primary: RegulatoryTableConfig;
  /** "Score: ..." text of the selection box. */
  scoreLabel: string;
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
      infoKey: 'ligand_receptor',
    },
    scoreLabel: 'Ligand–receptor global scores (LIANA+)',
    appendComparisonSuffix: false,
  },
  // Communication programs: NMF factors of the ligand–receptor scores; they colour the same map view.
  ligand_receptor_programs: {
    updateColumn: 'ligand_receptor_relationships',
    primary: {
      metaKey: 'nmf_factors',
      actionColumns: ['ligand_receptor_NMF_factors'],
      emptyMessage: 'No ligand–receptor programs loaded',
      heading: 'Ligand–Receptor Programs (NMF Factors)',
      view: 'ligand_receptor_NMF_factors',
      indexLabel: 'Program (NMF factor)',
      autocorrName: 'ligand_receptor_NMF_factors',
      infoKey: 'nmf_factors',
    },
    scoreLabel: 'Ligand–receptor program (LIANA+ NMF factor)',
    appendComparisonSuffix: false,
  },
  cell_comp_tf_activity: {
    updateColumn: 'cell_comp_tf_activity_similarity',
    primary: {
      metaKey: 'cell_comp_tf_activity_global_scores',
      actionColumns: ['cell_comp_tf_activity_cosine_similarity', 'cell_comp_tf_activity_category'],
      emptyMessage: 'No TF activity by cell type scores loaded',
      heading: 'Cell Type–TF Activity Similarity over All Spots',
      view: 'cell_comp_tf_activity_global_scores',
      indexLabel: 'Cell type ↔ TF',
      autocorrName: 'cell_comp_tf_activity_cosine_similarity',
      infoKey: 'cell_comp_tf_activity',
    },
    scoreLabel: 'Cell type–TF activity similarity (LIANA+)',
    appendComparisonSuffix: false,
  },
  tf_activity: {
    updateColumn: 'tf_activity',
    primary: {
      metaKey: 'tf_names',
      actionColumns: ['tf_activity_score_ulm', 'tf_activity_padj_ulm'],
      emptyMessage: 'No TF activity scores loaded',
      heading: 'TF Activity per TF (decoupleR ULM)',
      view: 'tf_activity',
      indexLabel: 'TF',
      autocorrName: 'tf_activity_score_ulm',
      infoKey: 'tf_activity_ulm',
    },
    scoreLabel: 'TF activity (decoupleR ULM)',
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
      infoKey: 'pathway_activity_mlm',
    },
    scoreLabel: 'Pathway activity (MLM)',
    appendComparisonSuffix: true,
  },
};

/**
 * Renders one of the structurally-similar "regulatory scores" tables — Ligand–Receptor Pairs,
 * Ligand–Receptor Programs, TF Activity by Cell Type, TF Activity (ULM) and Pathway Activity — for one side
 * (main or compare). Extracted from HexagonPlotComponent, which used to hand-duplicate each tab's
 * markup verbatim for main vs. compare.
 *
 * A single `kind`-driven component was chosen over separate ones: every kind is the same shape — one
 * "current selection" readout plus one `<app-table>` — differing only in which meta key/action
 * columns/updateColumn/copy they use. (The ligand–receptor NMF factors used to be a second table
 * behind a Global Scores / NMF Factors toggle; they are now their own kind and tab, 'ligand_receptor_programs'.)
 * Centralizing the per-kind strings in one CONFIG map (rather than four templates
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
 * - Only tf_activity/pathway_activity append " Comparison" to the compare-side heading; the
 *   ligand_receptor and cell_comp_tf_activity headings are identical on both sides.
 */
import { MatIconModule } from '@angular/material/icon';
import { MatButtonModule } from '@angular/material/button';
import { MatTooltipModule } from '@angular/material/tooltip';
import { InfoService } from '../info.service';
import { SessionService } from '../session.service';

@Component({
  selector: 'app-regulatory-tables-panel',
  standalone: true,
  imports: [CommonModule, FilterableTableComponent, NetworkBadgeComponent, MatIconModule, MatButtonModule, MatTooltipModule],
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

  /** Network badge in the row below the selection box (TF activity tables; not ligand–receptor) */
  @Input() showNetworkBadge = false;
  /** false hides the "Current selection" box (a panel nested in another panel that already shows one). */
  @Input() showSelectionBox = true;
  /** The table whose selection the box reports, when the map shows another panel's view (TF Activity
   * reports TF activity by cell type while that nested table colours the map). Defaults to `kind`. */
  @Input() selectionKind: RegulatoryTablesPanelKind | null = null;
  @Input() networkInfo: RegulatoryNetworkInfo | null = null;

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

  get selectionLabel(): string {
    return this.isCompare ? 'Comparison selection' : 'Current selection';
  }

  get scoreLine(): string {
    return CONFIG[this.selectionKind ?? this.kind].scoreLabel;
  }

  get primaryInfoKey(): string {
    return this.activeConfig.primary.infoKey;
  }

  /** The item the selection box names: of `selectionKind`'s table when set, else this table's. */
  get boxSelectedItem(): string | null {
    if (!this.selectionKind || this.selectionKind === this.kind) return this.primarySelectedItem;
    const view = CONFIG[this.selectionKind].primary.view;
    return this.unquoted(this.selectedItemMap[view] ?? this.shownItemMap[view]);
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
    const names = [this.activeConfig.primary.autocorrName]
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

}
