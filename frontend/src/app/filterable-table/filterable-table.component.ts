import { compareMissingLast, isMissingValue } from '../attribute-filters';
import { Component, OnInit, Input, Output, EventEmitter, OnChanges, SimpleChanges, ElementRef, Inject, Optional } from '@angular/core';
import { FormsModule } from '@angular/forms';
import { CommonModule } from '@angular/common';
import { SessionService } from '../session.service';
import { HttpClient } from '@angular/common/http';
import { TranslatePipe } from '../translate.pipe';

import { MatIconModule } from '@angular/material/icon';
import { MatButtonModule } from '@angular/material/button';
import { MatTooltipModule } from '@angular/material/tooltip';
import { MatDialog } from '@angular/material/dialog';
import { ProgenyGenesDialogComponent } from '../progeny-genes-dialog/progeny-genes-dialog.component';
import { InfoService } from '../info.service';
import { GeneSymbolService, readCanonicalHeader } from '../gene-symbol.service';
import { applyCellValues, BarcodeValueMap, CELL_VALUE_SINK, CellValueSink } from '../cell-values';

/** An extra per-row toggle button column supplied by the parent (e.g. the Differential Motif Activity tab's
 * "Show motif" / "Show TF expression"). The parent keeps the state: `customActive` says which button is on. */
export interface CustomRowAction {
  id: string;
  /** Column header text and its hover info. */
  header: string;
  info: string;
  /** Value the button acts on for a row (e.g. the motif id, or the TF gene); '' disables the button for the row. */
  valueOf: (row: any) => string;
  /** Hover text of a row's button. */
  tooltip: (row: any, value: string, active: boolean) => string;
  /** Button text when off and when on; default 'Show' / 'On map'. */
  labels?: [string, string];
}

@Component({
  selector: 'app-table',
  templateUrl: './filterable-table.component.html',
  styleUrls: ['./filterable-table.component.scss'],
  standalone: true,
  imports: [FormsModule, CommonModule, TranslatePipe, MatIconModule, MatButtonModule, MatTooltipModule],
})
export class FilterableTableComponent implements OnInit, OnChanges {
  /**
   * If data is an object, treat as {col: {index: value}}
   * If data is a string array, treat as index column
   */
  @Input() data!:
    | { [col: string]: { [index: string]: string | number } }
    | string[];
  @Input() actionColumns: string[] = [];
  @Input() features!: any;
  @Input() updateColumn!: string;
  @Input() datasetId?: string;
  @Input() isLoading: boolean = false;
  @Input() emptyMessage: string = '';
  @Input() isCompare: boolean = false;
  /** Hides the auto-generated "Index" column/filter — for tables where the row index is a
   * meaningless post-merge row number rather than a searchable identifier (e.g. the ChromVAR
   * correlation tables, which already expose TF/motif_id as their own filterable columns). */
  @Input() showIndexColumn: boolean = true;
  /** Header text for the index column — defaults to the generic "Index" but should be set to
   * whatever the row index actually identifies for a given table (e.g. "Gene", "TF"). */
  @Input() indexColumnLabel: string = 'Index';
  /**
   * Filter/sort state, as plain objects rather than primitives specifically so two tables that
   * want to stay in sync (e.g. the ChromVAR Moran's I / Geary's C toggle, which swaps which
   * table is in the DOM via *ngIf rather than keeping both alive) can be handed the *same*
   * object reference from their parent — mutations from either table are then visible to both,
   * with no @Output()/two-way-binding plumbing needed. Tables that don't bind these get their
   * own private, independent object per the field initializer below (unchanged default behavior).
   */
  @Input() filters: { [col: string]: string } = {};
  @Input() sortState: { column: string | null; asc: boolean } = { column: null, asc: true };
  /** False for tables sharing state across a data swap that's really "the same rows, viewed
   * differently" (see above) — everyone else keeps the default (reset filters/sort whenever a
   * genuinely new dataset arrives). */
  @Input() resetStateOnDataChange: boolean = true;
  /** Drop rows whose every column is missing (NaN/null/empty) -- e.g. genes with zero expression in
   * every cell, whose Moran's I / Geary's C etc. are all NaN and carry no information. */
  @Input() hideEmptyRows: boolean = false;
  /** Pathway tables: clicking the index (pathway name) opens the PROGENy gene-list modal. */
  @Input() progenyIndexClick: boolean = false;
  /** Hover texts that replace the global column info for this table (e.g. the DMA p-value caveat). */
  @Input() columnInfoOverrides: { [col: string]: string } = {};
  /** Extra toggle-button columns driven by the parent (see CustomRowAction). */
  @Input() customActions: CustomRowAction[] = [];
  /** Which custom button is currently on (action id + the value it acts on), or null. */
  @Input() customActive: { id: string; value: string } | null = null;
  /** A custom button was clicked; `active` = the new state (false = it was clicked again to switch it off). */
  @Output() customAction = new EventEmitter<{ id: string; value: string; active: boolean }>();
  /** Optional per-cell look and hover text of the data columns (e.g. Group Contrast tints a z-score by its sign). The
   * class names a parent can return are defined in this component's stylesheet: cell-neg, cell-pos, cell-muted. */
  @Input() cellClass?: (col: string, row: any) => string;
  @Input() cellTooltip?: (col: string, row: any) => string;
  /** Columns of whole counts, shown without decimals (e.g. "3" rather than "3.000"). */
  @Input() countColumns: string[] = [];

  cellText(col: string, value: any): string {
    return this.countColumns.includes(col) && typeof value === 'number' && Number.isInteger(value)
      ? String(value) : this.displayNumeric(value);
  }

  isCustomActive(a: CustomRowAction, row: any): boolean {
    const v = a.valueOf(row);
    return !!v && !!this.customActive && this.customActive.id === a.id && this.customActive.value === v;
  }

  onCustomAction(a: CustomRowAction, row: any): void {
    const value = a.valueOf(row);
    if (!value) return;
    this.customAction.emit({ id: a.id, value, active: !this.isCustomActive(a, row) });
  }

  /** Column header hover: table-specific override first, then the global column info. */
  columnInfo(col: string): string {
    return this.columnInfoOverrides[col] ?? this.columnInfoOverrides[col.toLowerCase()] ?? '';
  }

  /** How many rows hideEmptyRows removed (shown as a note under the table). */
  hiddenEmptyRowCount = 0;
  @Output() featuresUpdated = new EventEmitter<void>();
  @Output() geneSelected = new EventEmitter<{ gene: string; action: string }>();
  @Output() geneSelectedCompare = new EventEmitter<{ gene: string; action: string }>();
  @Output() loadingChange = new EventEmitter<{ loading: boolean; isCompare: boolean }>();
  /** A Show of this table reached the map: the column and the row id(s) it shows (ChromVAR: comma-separated motifs when summed). */
  @Output() itemShown = new EventEmitter<{ column: string; index: string }>();
  constructor(
    private http: HttpClient,
    private sessionService: SessionService,
    private el: ElementRef,
    public infoService: InfoService,
    private geneSymbols: GeneSymbolService,
    private dialog: MatDialog,
    /** The map owner (HexagonPlotComponent), when this table lives inside it: fetched values go
     * through it so they reach every cell of the side, not just the bound (drawn) subset. */
    @Optional() @Inject(CELL_VALUE_SINK) private cellValueSink: CellValueSink | null,
  ) { }

  /** Writes a fetched per-cell feature (or, with null, "missing" everywhere) into this side's
   * cells -- via the map owner when there is one, else into the bound `features`. */
  private writeCellValues(data: BarcodeValueMap | null): void {
    if (!this.updateColumn) return;
    if (this.cellValueSink) {
      this.cellValueSink.applyFetchedValues(this.isCompare, this.updateColumn, data);
    } else if (Array.isArray(this.features)) {
      applyCellValues(this.features, this.updateColumn, data);
    }
  }

  columns: string[] = [];
  rows: any[] = [];
  availableActionColumns: string[] = [];
  private readonly virtualActionColumns = new Set<string>([
    'gene_expression',
    'chromvar_spot_scores',
    'tf_activity_score_ulm',
    'tf_activity_padj_ulm',
    'pathway_activity_score_mlm',
    'pathway_activity_padj_mlm',
    'cell_comp_tf_activity_cosine_similarity',
    'cell_comp_tf_activity_category',
    'ligand_receptor_cosine_similarity',
    'ligand_receptor_p_value',
    'ligand_receptor_category',
    'ligand_receptor_NMF_factors',
    'ligand_receptor_cosine_similarity',
    'ligand_receptor_p_value',
    'ligand_receptor_category'
  ]);

  // Pagination
  pageSize = 6; // number of rows per page
  currentPage = 1;

  ngOnInit() {
    this.prepareTable();
  }

  ngOnChanges(changes: SimpleChanges) {
    // Rebuild table whenever the provided data or features change
    if (changes['data'] || changes['features']) {
      this.currentPage = 1;
      if (this.resetStateOnDataChange) {
        this.sortState.column = null;
        this.sortState.asc = true;
        this.filters = {};
      }
      this.prepareTable();
    }
  }

  prepareTable() {
    if (!this.data) {
      this.columns = [];
      this.rows = [];
      return;
    }
    else if (Array.isArray(this.data)) {
      this.columns = [];
      this.rows = this.data.map((val) => ({
        index: val,
      }));
    } else {
      const tableData = this.data as {
        [col: string]: { [index: string]: string | number };
      };

      this.columns = Object.keys(tableData);
      const indexes = Object.keys(tableData[this.columns[0]] || {});

      this.rows = indexes.map((idx) => {
        const row: any = { index: idx };
        this.columns.forEach((col) => {
          row[col] = tableData[col][idx];
        });
        return row;
      });
    }

    this.hiddenEmptyRowCount = 0;
    if (this.hideEmptyRows && this.columns.length > 0) {
      // A gene with zero expression everywhere has no Moran's I / Geary's C, yet still carries
      // non-missing p-value / variance columns: judge by the score column (I / C) when the table has one.
      const scoreColumns = this.columns.filter((col) => col === 'I' || col === 'C');
      const judged = scoreColumns.length ? scoreColumns : this.columns;
      const kept = this.rows.filter((row) => judged.some((col) => !isMissingValue(row[col])));
      this.hiddenEmptyRowCount = this.rows.length - kept.length;
      this.rows = kept;
    }

    // Filter action columns to only show those that are available in the data
    this.filterAvailableActionColumns();
  }

  filterAvailableActionColumns() {
    if (!this.data || (Array.isArray(this.data) && this.data.length === 0)) {
      this.availableActionColumns = [];
      return;
    }

    if ('motif_id' in this.data) {
      this.availableActionColumns = this.actionColumns;
    } else if (!Array.isArray(this.data)) {
      const tableData = this.data as {
        [col: string]: { [index: string]: string | number };
      };
      const matchingColumns = this.actionColumns.filter(
        (col) => col in tableData
      );
      const virtualColumns = this.actionColumns.filter(
        (col) => this.virtualActionColumns.has(col)
      );

      // Show only actually available columns, plus known virtual actions.
      this.availableActionColumns = Array.from(
        new Set([...matchingColumns, ...virtualColumns])
      );
    } else {
      this.availableActionColumns = this.actionColumns;
    }


    // Check if action columns exist in the actual data
    // if (!Array.isArray(this.data)) {
    //   const tableData = this.data as {
    //     [col: string]: { [index: string]: string | number };
    //   };
    //   this.availableActionColumns = this.actionColumns.filter(
    //     (col) => col in tableData
    //   );
    // } else {
    //   this.availableActionColumns = this.actionColumns;
    // }


    if (Array.isArray(this.data)) {
      this.availableActionColumns = this.actionColumns;
      return;
    }

    const tableData = this.data as {
      [col: string]: { [index: string]: string | number };
    };

    this.availableActionColumns = this.actionColumns.filter((col) => {
      if (col === 'show_on_plot') return true;
      if (col === 'gene_expression') return true;
      if (col === 'chromvar_spot_scores') return true;
      if (this.virtualActionColumns.has(col)) return true;  // ADD THIS LINE

      return col in tableData;
    });
  }

  /**
   * Whether `col` should get a text-filter input. Checks every row, not just the first — a
   * column that's a string everywhere except a null/undefined value in row 0 (e.g. an
   * unannotated first entry) would otherwise silently lose its search box for all rows.
   */
  isSearchableColumn(col: string): boolean {
    return this.rows.some((row) => typeof row[col] === 'string');
  }

  hasData(): boolean {
    return this.rows && this.rows.length > 0;
  }

  displayColumnName(col: string): string {
    // display only: 'genie3' key suffix shown as method-neutral 'TF-GRN'
    return col.replace(/_/g, ' ').replace(/\bgenie3\b/gi, 'TF-GRN');
  }

  truncateMiddle(text: string, front = 4, back = 7): string {
    // Render long ensembl IDs as ENSG...78531.1
    if (!text.startsWith('ENS')) return text;
    return text.slice(0, front) + '…' + text.slice(text.length - back);
  }

  /**
   * Label for the row-index column.
   *
   * SPONGE keys every table it produces by Ensembl id, so this resolves ids to gene symbols
   * before falling back to the elided `ENSG…78531.1` form for the ones the dataset has no
   * symbol for. Non-gene indexes (motif ids, cluster names) are untouched — see
   * GeneSymbolService.
   */
  openProgenyGenes(pathway: string): void {
    this.dialog.open(ProgenyGenesDialogComponent, { width: '560px', maxHeight: '90vh', data: { pathway } });
  }

  displayIndex(value: any): string {
    if (typeof value !== 'string') return value;
    // canonicalCase: one casing for gene names some tables store lower-case (`lamp5`), when the
    // symbol map or an earlier lookup tells us the dataset's own spelling (never invented).
    return this.geneSymbols.symbolFor(value) ?? this.geneSymbols.canonicalCase(value) ?? this.truncateMiddle(value);
  }

  /**
   * The raw identifier, shown on hover. Both halves of a translated label stay reachable: the
   * symbol is what's readable, the id is what the underlying data is keyed by.
   */
  indexTitle(value: any): string {
    if (typeof value !== 'string') return String(value ?? '');
    const symbol = this.geneSymbols.symbolFor(value) ?? this.geneSymbols.canonicalCase(value);
    return symbol ? `${symbol} — ${value}` : value;
  }

  displayNumeric(value: any): string {
    if (typeof value === 'number') {
      if (Number.isNaN(value)) {
        return 'N/A';
      }
      if (value === 0) {
        return '0.0';
      }

      // Use scientific notation for very small or very large numbers
      if (Math.abs(value) < 0.001 || Math.abs(value) >= 1e5) {
        const exp = value.toExponential(2); // e.g., "2.34e-5"
        const [mantissa, exponent] = exp.split('e');
        const expNum = parseInt(exponent, 10);

        // Map digits and minus sign to Unicode superscripts
        const superscripts: Record<string, string> = {
          '-': '⁻',
          '0': '⁰',
          '1': '¹',
          '2': '²',
          '3': '³',
          '4': '⁴',
          '5': '⁵',
          '6': '⁶',
          '7': '⁷',
          '8': '⁸',
          '9': '⁹',
        };

        const expStr = expNum
          .toString()
          .split('')
          .map((ch) => superscripts[ch] ?? ch)
          .join('');

        return `${mantissa} × 10${expStr}`;
      }

      // Otherwise, fixed 3 decimals
      return value.toFixed(3);
    }
    return value;
  }

  get filteredRows() {
    let result = [...this.rows];

    // filtering (strings only)
    for (const col of ['index', ...this.columns]) {
      if (this.filters[col]) {
        // The index column is filtered on what the user can actually see as well as on the raw
        // value: typing "TP53" has to find a row rendered as TP53 even though it is stored (and
        // still matchable) as ENSG00000141510. Case-insensitive throughout (`LAMP5` finds `lamp5`).
        const matchesQuery =
          col === 'index'
            ? (row: any) => this.geneSymbols.matches(row[col], this.filters[col])
            : (row: any) =>
              typeof row[col] === 'string' &&
              row[col].toLowerCase().includes(this.filters[col].trim().toLowerCase());
        result = result.filter(matchesQuery);
      }
    }

    // sorting
    if (this.sortState.column) {
      const sortKey = this.sortState.column;
      const asc = this.sortState.asc;
      result.sort((a, b) => compareMissingLast(a[sortKey], b[sortKey], asc));
    }

    return result;
  }

  // Return only rows for current page
  get pagedRows() {
    const start = (this.currentPage - 1) * this.pageSize;
    return this.filteredRows.slice(start, start + this.pageSize);
  }

  get totalPages() {
    return Math.ceil(this.filteredRows.length / this.pageSize) || 1;
  }

  setPage(page: number) {
    if (page >= 1 && page <= this.totalPages) {
      this.currentPage = page;
    }
  }

  toggleSort(col: string) {
    if (this.sortState.column === col) {
      this.sortState.asc = !this.sortState.asc;
    } else {
      this.sortState.column = col;
      this.sortState.asc = true;
    }
  }

  setSort(col: string, ascending: boolean) {
    this.sortState.column = col;
    this.sortState.asc = ascending;
  }

  // async fetchAndUpdate(columnName: string, index: string) {
  //   let isGeneExpression = columnName === 'gene_expression';
  //   let request = isGeneExpression
  //     ? `${this.sessionService.apiUrl}/X/${index}`
  //     : `${this.sessionService.apiUrl}/obsm/${columnName}/${index}`;
  //   this.sessionService
  //     .callWithSession(() => this.http.get(request, { withCredentials: true }))
  //     .subscribe({
  //       next: (res) => {
  //         const data = res as { [barcode: string]: any };

  //         if (this.features) {
  //           for (const feature of this.features) {
  //             const barcode = feature.properties?.barcode;
  //             if (barcode && data[barcode] !== undefined) {
  //               feature.properties[this.updateColumn] = data[barcode];
  //             }
  //           }
  //         }
  //         if (isGeneExpression) {
  //           console.log(`[Backend] Loaded adata[:, ${index}].X`);
  //         } else {
  //           console.log(`[Backend] Loaded adata.obsm[${columnName}][${index}]`);
  //         }

  //         this.featuresUpdated.emit();
  //       },
  //       error: (err) => {
  //         if (isGeneExpression) {
  //           console.error(`[Backend] Failed to load adata[:, ${index}].X`, err);
  //         } else {
  //           console.error(
  //             `[Backend] Failed to load adata.obsm[${columnName}][${index}]`,
  //             err,
  //           );
  //         }
  //       },
  //     });
  // }

  private fetchSeq = 0;

  async fetchAndUpdate(columnName: string, index: string) {
    const isGeneExpression = columnName === 'gene_expression';
    const isChromvar = columnName === 'chromvar_spot_scores';

    const safeIndex = encodeURIComponent(index);
    const datasetQuery = this.datasetId ? `?dataset_id=${encodeURIComponent(this.datasetId)}` : '';

    const request = isGeneExpression
      ? `${this.sessionService.apiUrl}/X/${safeIndex}${datasetQuery}`
      : isChromvar
        ? `${this.sessionService.apiUrl}/obsm/chromvar_spot_scores/${safeIndex}${datasetQuery}`
        : `${this.sessionService.apiUrl}/obsm/${encodeURIComponent(columnName)}/${safeIndex}${datasetQuery}`;

    this.loadingChange.emit({ loading: true, isCompare: this.isCompare });
    // Only the latest "Show" of this table may write: an earlier, slower response must not
    // overwrite the feature the user picked after it.
    const seq = ++this.fetchSeq;

    this.sessionService
      .callWithSession(() => this.http.get(request, { withCredentials: true, observe: 'response' }))
      .subscribe({
        next: (response) => {
          if (seq !== this.fetchSeq) {
            this.loadingChange.emit({ loading: false, isCompare: this.isCompare });
            return;
          }
          const data = (response.body ?? {}) as { [barcode: string]: any };
          // The backend resolves gene names case-insensitively and says which one it used.
          this.geneSymbols.noteCanonical(index, readCanonicalHeader(response.headers));

          this.writeCellValues(data);
          this.itemShown.emit({ column: columnName, index });

          if (isGeneExpression) {
            console.log(`[Backend] Loaded adata[:, ${index}].X`);
          } else if (isChromvar) {
            console.log(`[Backend] Loaded ChromVAR score for motif '${index}'`);
          } else {
            console.log(`[Backend] Loaded adata.obsm[${columnName}][${index}]`);
          }

          this.loadingChange.emit({ loading: false, isCompare: this.isCompare });
          this.featuresUpdated.emit();
        },
        error: (err) => {
          if (seq === this.fetchSeq && this.features) {
            // Failed fetch: show the feature as missing everywhere rather than the previous one.
            this.writeCellValues(null);
            this.featuresUpdated.emit();
          }

          this.loadingChange.emit({ loading: false, isCompare: this.isCompare });

          if (isGeneExpression) {
            console.error(`[Backend] Failed to load adata[:, ${index}].X`, err);
          } else if (isChromvar) {
            console.error(`[Backend] Failed to load ChromVAR score for motif '${index}'`, err);
          } else {
            console.error(`[Backend] Failed to load adata.obsm[${columnName}][${index}]`, err);
          }
        },
      });
  }

  /**
   * Retrieve the computed CSS variable value for --ftable-min-width
   */
  getComputedMinWidth(): string {
    const computedStyle = getComputedStyle(this.el.nativeElement);
    const minWidth = computedStyle.getPropertyValue('--ftable-min-width').trim();
    return minWidth || '0';
  }


  // --- ChromVAR sum state ---
  private chromvarBaseMotif: string | null = null;
  private sumMotifs = new Set<string>();

  private getMotifId(row: any): string {
    return String(row?.motif_id ?? row?.['motif_id']);
  }

  isSumSelected(row: any): boolean {
    const id = this.getMotifId(row);
    return this.sumMotifs.has(id);
  }

  toggleSumMotif(row: any, checked: boolean): void {
    const id = this.getMotifId(row);
    if (!id) return;

    if (checked) this.sumMotifs.add(id);
    else this.sumMotifs.delete(id);

    // If user already clicked "Show" for a base motif, update the displayed score immediately
    this.updateChromvarCombinedIfReady();
  }

  /** The table row + column last sent to the map by this table: its header and button say "on map", so it is
   * clear which of the action columns the colours show. */
  shownOnMap: { action: string; index: string } | null = null;

  isShown(action: string, row: any): boolean {
    return !!this.shownOnMap && this.shownOnMap.action === action && this.shownOnMap.index === String(row.index);
  }

  /** Hover text of an action column header (what the values on the map mean). */
  /** Action columns that have a data column of the same name are drawn inside that column. */
  isMergedAction(col: string): boolean {
    return col !== 'show_on_plot' && col !== 'chromvar_spot_scores' && this.availableActionColumns.includes(col);
  }

  separateActions(): string[] {
    return this.availableActionColumns.filter((a) => !(this.columns.includes(a) && this.isMergedAction(a)));
  }

  actionInfo(action: string): string {
    const scoreKey: { [action: string]: string } = {
      ligand_receptor_cosine_similarity: 'cosine_similarity',
      ligand_receptor_p_value: 'lr_p_value',
      ligand_receptor_category: 'lr_category',
      ligand_receptor_NMF_factors: 'nmf_factors',
      cell_comp_tf_activity_score_ulm: 'tf_activity_ulm',
      cell_comp_tf_activity_cosine_similarity: 'cell_comp_tf_activity',
    };
    const lead = action === 'show_on_plot' ? 'Colour the map by this gene.' : 'Colour the map by this column for the selected row.';
    const info = this.infoService.getScoreInfo(scoreKey[action] ?? action) || this.infoService.getColumnInfo(action) || '';
    return info ? `${lead} ${info}` : lead;
  }

  async onShowAction(action: string, row: any): Promise<void> {
    const geneName = String(row.index);
    this.shownOnMap = { action, index: geneName };

    // DGEA-only UI action:
    // do NOT call backend here, let the parent convert it to gene_expression
    if (action === 'show_on_plot') {
      if (this.isCompare) {
        this.geneSelectedCompare.emit({ gene: geneName, action });
      } else {
        this.geneSelected.emit({ gene: geneName, action });
      }
      return;
    }

    if (action === 'chromvar_spot_scores') {
      this.chromvarBaseMotif = this.getMotifId(row);
      this.updateChromvarCombinedIfReady(true);

      if (this.isCompare) {
        this.geneSelectedCompare.emit({ gene: geneName, action });
      } else {
        this.geneSelected.emit({ gene: geneName, action });
      }
      return;
    }

    if (this.isCompare) {
      this.geneSelectedCompare.emit({ gene: geneName, action });
    } else {
      this.geneSelected.emit({ gene: geneName, action });
    }

    this.fetchAndUpdate(action, geneName);
  }

  private updateChromvarCombinedIfReady(force = false): void {
    if (!this.chromvarBaseMotif) {
      // Nothing to show yet until user clicks "Show"
      return;
    }

    // combined list = base motif + all checked motifs
    const motifs = new Set<string>([this.chromvarBaseMotif, ...this.sumMotifs]);

    // If you want "Show" to always hit backend even with no boxes ticked, keep force=true
    if (!force && motifs.size === 0) return;

    const index = Array.from(motifs).join(','); // backend will split and sum
    void this.fetchAndUpdate('chromvar_spot_scores', index);
  }

  /** Max motifs ticked at once by "Select all filtered", so the map is not summed over hundreds by accident. */
  readonly maxSelectAll = 200;

  get hasChromvarAction(): boolean {
    return this.separateActions().includes('chromvar_spot_scores');
  }

  /** Motif ids of all rows passing the current filter (all pages). */
  private get filteredMotifIds(): string[] {
    return this.filteredRows.map((r) => this.getMotifId(r)).filter((id) => !!id && id !== 'undefined');
  }

  get filteredMotifCount(): number {
    return this.filteredMotifIds.length;
  }

  /** Tick every filtered row (up to maxSelectAll), keep ticked ones, update the map once. */
  selectAllFiltered(): void {
    const ids = this.filteredMotifIds.slice(0, this.maxSelectAll);
    let changed = false;
    for (const id of ids) {
      if (!this.sumMotifs.has(id)) {
        this.sumMotifs.add(id);
        changed = true;
      }
    }
    if (changed) this.refreshChromvarSum();
  }

  /** Filtered motifs that are not ticked yet. */
  private get filteredUnticked(): string[] {
    return this.filteredMotifIds.filter((id) => !this.sumMotifs.has(id));
  }

  /** Number of motifs "Invert selection" would tick, when above maxSelectAll (else 0). */
  get invertOverCap(): number {
    const n = this.filteredUnticked.length;
    return n > this.maxSelectAll ? n : 0;
  }

  get invertTooltip(): string {
    const n = this.invertOverCap;
    const base = 'Tick the unticked and untick the ticked motifs among the filtered rows';
    return n ? `${base}. ${n} would be ticked; only the first ${this.maxSelectAll} are. Narrow the filter.` : base;
  }

  /** Among filtered rows (all pages) flip ticked/unticked; other rows keep their state. Map updated once. */
  invertFilteredSelection(): void {
    const ids = this.filteredMotifIds;
    if (!ids.length) return;
    const toTick = ids.filter((id) => !this.sumMotifs.has(id)).slice(0, this.maxSelectAll);
    for (const id of ids) this.sumMotifs.delete(id);
    for (const id of toTick) this.sumMotifs.add(id);
    this.refreshChromvarSum();
  }

  clearSumSelection(): void {
    if (!this.sumMotifs.size) return;
    this.sumMotifs.clear();
    this.refreshChromvarSum();
  }

  /** One backend call after a bulk change: base + ticked if a base motif is shown, else the ticked ones alone. */
  private refreshChromvarSum(): void {
    if (this.chromvarBaseMotif) this.updateChromvarCombinedIfReady();
    else this.showSumChromvar();
  }

  get selectAllTooltip(): string {
    const n = this.filteredMotifCount;
    return n > this.maxSelectAll
      ? `${n} motifs match; only the first ${this.maxSelectAll} are ticked. Narrow the filter.`
      : 'Tick all motifs matching the filter (all pages) and show their sum';
  }

  get selectedSumCount(): number {
    return this.sumMotifs.size;
  }

  showSumChromvar(): void {
    const motifs = Array.from(this.sumMotifs);
    if (!motifs.length) return;

    //  sum-only (ignores base motif)
    void this.fetchAndUpdate('chromvar_spot_scores', motifs.join(','));

  }


}
