import { Component, EventEmitter, Input, OnChanges, Output, SimpleChanges } from '@angular/core';
import { CommonModule } from '@angular/common';
import { MatFormFieldModule } from '@angular/material/form-field';
import { MatSelectModule } from '@angular/material/select';
import { CustomRowAction, FilterableTableComponent } from '../filterable-table/filterable-table.component';
import { GROUPING_LABELS, groupingLabel } from '../grouping-labels';

type TableData = { [col: string]: { [index: string]: string | number } } | string[];

/** One selectable grouping: the spot column the comparisons were computed on and its tables. */
interface DmaGrouping {
  col: string;
  label: string;
  comparisons: { key: string; title: string; table: TableData }[];
}

/** Columns that may prefix a comparison key (`<column>_<group>_vs_rest`); `annotation_coarse` is the
 * pipeline's default grouping (the Tangram mapping label stored under that column name). */
const KNOWN_GROUPING_COLS = [...Object.keys(GROUPING_LABELS), 'annotation_coarse', 'cell_type'];
/** Shown first / selected by default when present: the grouping the tool offered before this selector. */
const DEFAULT_GROUPING_ORDER = ['tangram_ct', 'annotation_coarse', 'cell_type'];

/**
 * Renders the "Differential Motif Activity" sidebar tab for one side (main or compare) — one
 * heading + read-only `<app-table>` per comparison group. Extracted from HexagonPlotComponent,
 * which used to hand-duplicate this markup verbatim for main vs. compare.
 *
 * Kept as its own component rather than folded into ChromvarCorrelationPanelComponent: despite
 * both tabs living under the ChromVar/motif umbrella, their shapes share nothing — this one has
 * no toggle state and iterates a dynamic, unbounded set of comparisons (`| keyvalue`) instead of
 * two fixed named tables, and its `<app-table>` doesn't bind `features`/`updateColumn`/
 * `datasetId`/`isCompare` or any output at all (no `actionColumns`, so nothing on these tables is
 * ever actionable) — identically on both main and compare, so this is a pre-existing read-only
 * display, not a copy-paste omission. Preserved verbatim.
 *
 * The original's `asTableData()` cast helper on HexagonPlotComponent (needed only because
 * `meta`/`metaCompare` are untyped `{ [key: string]: any }` blobs) is unnecessary here since
 * `topMotifs` is typed directly.
 */
@Component({
  selector: 'app-differential-motif-activity-panel',
  standalone: true,
  imports: [CommonModule, MatFormFieldModule, MatSelectModule, FilterableTableComponent],
  templateUrl: './differential-motif-activity-panel.component.html',
  styleUrls: ['./differential-motif-activity-panel.component.scss'],
})
export class DifferentialMotifActivityPanelComponent implements OnChanges {
  /** `meta['diff_motif_activity_top_motifs']` / `metaCompare['diff_motif_activity_top_motifs']`.
   * Keys are `<grouping column>_<group>_vs_rest`; the grouping is derived from the key prefix, so no
   * extra API field is needed. Keys without a known column prefix are listed under their own entry. */
  @Input() topMotifs: { [comparisonKey: string]: TableData } | null | undefined = null;
  /** Motif id (JASPAR, e.g. MA0081.3) -> TF and JASPAR family / class, from the ChromVAR table of the same dataset
   * (`meta['chromvar_moranI']`). The diff-motif tables only carry the motif id; these columns are added next to it. */
  @Input() motifInfo: { [motifId: string]: { TF?: string; JASPAR_family?: string; JASPAR_class?: string } } | null | undefined = null;

  /** Emits the grouping column when the user picks one, so the map can be coloured by it. */
  @Output() groupingSelected = new EventEmitter<string>();

  /** Emits the default grouping when it (re)appears from new data (first load, dataset switch), so the parent can colour the map by
   * it while this tab is the active one. Not emitted for a user pick (that is `groupingSelected`). */
  @Output() defaultGroupingReady = new EventEmitter<string>();

  /** Emits what the user put on the map from a table row: a motif (ChromVAR score) or a TF (its gene expression); `kind: null` =
   * the button was clicked again, so the parent goes back to colouring by the grouping. */
  @Output() showRequest = new EventEmitter<{ kind: 'motif' | 'tf' | null; value: string }>();

  /** The map's current colour property of this side: a Show button only counts as "on map" while the map really shows it. */
  @Input() mapView = '';

  /** Table-specific hover texts: the global ones are written for other tables (p_val_adj says Benjamini-Hochberg). */
  readonly columnInfoOverrides: { [col: string]: string } = {
    p_val: 'Nominal p-value of a Wilcoxon rank-sum test (Seurat FindMarkers) of this group against all other labelled spots, on the spot-level ChromVAR deviation scores. CAVEAT: the test treats every spot as an independent replicate, but neighbouring spots are spatially autocorrelated and the scores are projected from cells onto spots (Tangram), so the p-value is far too optimistic. Use it only to rank motifs, together with avg_diff; do not report it as evidence.',
    p_val_adj: 'p-value adjusted by Bonferroni over all tested motifs (Seurat FindMarkers default). Same CAVEAT as p_val: spots are not independent (spatial autocorrelation, cell-to-spot mapping), so even adjusted values are overconfident. Rank by avg_diff, do not use it as evidence.',
    avg_diff: 'Mean ChromVAR deviation score of the group minus the mean of all other labelled spots (effect size; positive = more accessible motif sites in the group). Prefer this over the p-values.',
    pct_1: 'Fraction of spots in the group with a non-zero score for this motif.',
    pct_2: 'Fraction of the other labelled spots with a non-zero score for this motif.',
    motif: 'JASPAR motif id (MA...). The version after the dot is the JASPAR matrix version.',
  };

  /** Which Show button is on (per side); null = none, the map is coloured by the grouping. */
  shown: { id: 'motif' | 'tf'; value: string } | null = null;

  /** `shown`, but only while the map still shows it (switching the colour property elsewhere switches the buttons off). */
  get activeShown(): { id: string; value: string } | null {
    if (!this.shown) return null;
    const expected = this.shown.id === 'motif' ? 'chromvar_total_sum' : 'gene_expression';
    return this.mapView === expected ? this.shown : null;
  }

  private static firstGene(tf: unknown): string {
    return String(tf ?? '').split(/::|[,;/\s]+/).map(t => t.trim()).find(t => t && t !== 'nan') ?? '';
  }

  readonly customActions: CustomRowAction[] = [
    {
      id: 'motif',
      header: 'Motif score',
      info: 'Show this motif on the map: the ChromVAR deviation score (accessibility of the motif\'s binding sites relative to background), mass-normalised per spot. Click again to switch it off and colour by the grouping.',
      valueOf: row => String(row?.motif ?? row?.motif_id ?? '').trim(),
      tooltip: (row, v, active) => active
        ? `${v}: ChromVAR score on the map. Click to switch off and colour by the grouping again.`
        : `Colour the map by the ChromVAR motif score of ${v}${row?.TF ? ` (${row.TF})` : ''}. Accessibility of the motif sites, not TF expression.`,
    },
    {
      id: 'tf',
      header: 'TF expression',
      info: 'Show the gene expression of the TF(s) listed in the TF column on the map. This is not the TF\'s activity: a motif is bound by a TF family, and ChromVAR measures accessibility of its sites, which can differ from expression. Click again to switch off and colour by the grouping.',
      valueOf: row => DifferentialMotifActivityPanelComponent.firstGene(row?.TF),
      tooltip: (row, v, active) => {
        if (!v) return 'No TF is annotated for this motif, so there is no gene to show.';
        const all = String(row?.TF ?? '');
        const extra = all.trim() !== v ? ` (motif TF column: ${all}; the first gene is shown)` : '';
        return active
          ? `${v}: gene expression on the map. Click to switch off and colour by the grouping again.${extra}`
          : `Colour the map by the gene expression of ${v}${extra}. Expression, not motif activity.`;
      },
    },
  ];

  onCustomAction(ev: { id: string; value: string; active: boolean }): void {
    const id = ev.id as 'motif' | 'tf';
    if (ev.active) {
      this.shown = { id, value: ev.value };
      this.showRequest.emit({ kind: id, value: ev.value });
    } else {
      this.shown = null;
      this.showRequest.emit({ kind: null, value: '' });
    }
  }

  groupings: DmaGrouping[] = [];
  selectedGrouping = '';

  onGroupingChange(col: string): void {
    this.selectedGrouping = col;
    this.shown = null; // picking a grouping colours the map by it
    if (col) this.groupingSelected.emit(col);
  }

  ngOnChanges(changes: SimpleChanges): void {
    if (!changes['topMotifs'] && !changes['motifInfo']) return;
    if (changes['topMotifs']) this.shown = null;
    const byCol = new Map<string, DmaGrouping>();
    for (const [key, table] of Object.entries(this.topMotifs ?? {})) {
      // longest matching column wins (leiden_niche_3_vs_rest -> leiden_niche, not leiden)
      const col = KNOWN_GROUPING_COLS
        .filter(c => key.startsWith(c + '_'))
        .sort((a, b) => b.length - a.length)[0] ?? '';
      let g = byCol.get(col);
      if (!g) {
        g = { col, label: col ? groupingLabel(col) : 'Comparisons', comparisons: [] };
        byCol.set(col, g);
      }
      const group = col ? key.slice(col.length + 1) : key;
      g.comparisons.push({ key, title: col ? group.replace(/_vs_rest$/, ' vs rest') : key, table: this.withMotifInfo(table) });
    }
    const rank = (c: string) => {
      const i = DEFAULT_GROUPING_ORDER.indexOf(c);
      return i < 0 ? DEFAULT_GROUPING_ORDER.length : i;
    };
    // stable sort: default grouping first, the others keep the order of the data
    this.groupings = [...byCol.values()].sort((a, b) => rank(a.col) - rank(b.col));
    // natural order inside a grouping (cluster 2 before cluster 10), not 0, 10, 11, 1, 2 ...
    for (const g of this.groupings) {
      g.comparisons.sort((a, b) => a.title.localeCompare(b.title, undefined, { numeric: true, sensitivity: 'base' }));
    }
    if (!this.groupings.some(g => g.col === this.selectedGrouping)) {
      this.selectedGrouping = this.groupings[0]?.col ?? '';
      // deferred: emitting inside change detection would change the parent's bindings mid-check
      if (this.selectedGrouping) {
        const col = this.selectedGrouping;
        Promise.resolve().then(() => this.defaultGroupingReady.emit(col));
      }
    }
  }

  /** TF / JASPAR family / JASPAR class right after the motif id column (`motif`, or `motif_id` in older tables). The table's own
   * values (written by the pipeline / patch script) win; only empty or missing cells are filled from the ChromVAR table of the
   * same dataset, so a ChromVAR table without JASPAR can no longer blank out the table's own columns. */
  private withMotifInfo(table: TableData): TableData {
    if (Array.isArray(table)) return table;
    const idCol = table['motif'] ? 'motif' : (table['motif_id'] ? 'motif_id' : '');
    if (!idCol) return table;
    const info = this.motifInfo || {};
    const cols = ['TF', 'JASPAR_family', 'JASPAR_class'] as const;
    const blank = (v: unknown) => v === undefined || v === null || String(v).trim() === '' || String(v) === 'nan';
    const extra: { [col: string]: { [index: string]: string | number } } = { TF: {}, JASPAR_family: {}, JASPAR_class: {} };
    let any = false;
    for (const row of Object.keys(table[idCol])) {
      const m = info[String(table[idCol][row])];
      for (const c of cols) {
        const own = table[c]?.[row];
        const v = !blank(own) ? own : (m?.[c] ?? '');
        extra[c][row] = v;
        if (!blank(v)) any = true;
      }
    }
    if (!any && !cols.some(c => table[c])) return table;
    const out: { [col: string]: { [index: string]: string | number } } = {};
    for (const [col, values] of Object.entries(table)) {
      if ((cols as readonly string[]).includes(col)) continue;
      out[col] = values;
      if (col === idCol) Object.assign(out, extra);
    }
    return out;
  }

  get currentGrouping(): DmaGrouping | undefined {
    return this.groupings.find(g => g.col === this.selectedGrouping);
  }
}
