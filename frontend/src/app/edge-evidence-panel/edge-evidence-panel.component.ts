import { Component, EventEmitter, Input, OnChanges, Output, SimpleChanges } from '@angular/core';
import { CommonModule } from '@angular/common';
import { FormsModule } from '@angular/forms';
import { HttpClient } from '@angular/common/http';
import { MatAutocompleteModule } from '@angular/material/autocomplete';
import { MatButtonModule } from '@angular/material/button';
import { MatFormFieldModule } from '@angular/material/form-field';
import { MatIconModule } from '@angular/material/icon';
import { MatInputModule } from '@angular/material/input';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import { MatSelectModule } from '@angular/material/select';
import { MatTooltipModule } from '@angular/material/tooltip';
import { CustomRowAction, FilterableTableComponent } from '../filterable-table/filterable-table.component';
import { NetworkBadgeComponent, RegulatoryNetworkInfo } from '../network-badge/network-badge.component';
import { SessionService } from '../session.service';
import { InfoService } from '../info.service';

/** One TF -> target edge as /api/edge_evidence returns it (backend/edge_evidence.py). */
interface EdgeRow {
  target: string;
  in_rna_network?: boolean | null;
  rna_weight?: number | null;
  rna_rank?: number | null;
  in_evaluation?: boolean;
  grade?: string | null;
  prior?: boolean | null;
  de_novo?: boolean | null;
  regulation?: string | null;
  linked_peaks_promoter?: number | null;
  linked_peaks_distal?: number | null;
  passing_peaks_promoter?: number | null;
  passing_peaks_distal?: number | null;
  motif?: string | null;
  n_motifs?: number | null;
  proximal_motif_count?: number | null;
  distal_motif_count?: number | null;
  promoter_motif_count?: number | null;
  in_promoter?: boolean | null;
  log2fc_proximal?: number | null;
  padj_proximal?: number | null;
  log2fc_distal?: number | null;
  padj_distal?: number | null;
  footprint_score?: number | null;
  footprint_bg_mean?: number | null;
  footprint_padj?: number | null;
  footprints_used?: boolean | null;
  target_in_data?: boolean;
  pearson_r?: number | null;
  bivariate_morans_i?: number | null;
}

interface RunOption { run: string; context: string; go_id: string; edges: number; grades: { [g: string]: number } }
interface TfLayer { layer: number; label: string; network_family?: string; values: { [k: string]: any } }

interface EdgeEvidenceResponse {
  tf: string;
  rna_network_available: boolean;
  tf_in_rna_network: boolean;
  tf_in_data: boolean;
  has_atac: boolean;
  runs: RunOption[];
  run: string | null;
  atac_edges: number;
  tf_motifs: string[];
  tf_layers: TfLayer[];
  rows: EdgeRow[];
}

interface TfOption { tf: string; rna_targets: number; evaluated_edges: number }

/** Column header -> hover text (also the header text itself; app-table shows the key). */
const COLUMN_INFO: { [col: string]: string } = {
  'Grade': 'GRN evaluation grade (ATAC, layers 5 to 9): green = motif in a linked peak with footprint support, yellow = de novo motif, footprint neither supports nor contradicts it, red = motif in a linked peak but no footprint, blue = the TF has a motif but none in the linked peaks, gray = no motif known for the TF.',
  'Network weight': 'Weight of the TF -> target edge in the RNA network the TF activity scores used (layer 2, co-expression).',
  'Rank': 'Rank of the target among all targets of the TF in the RNA network (1 = strongest).',
  'Pearson r': 'Correlation of TF and target expression over all spots of this sample (layer 4).',
  "Bivariate Moran's I": "Spatial co-expression of TF and target: the TF in a spot against the target in its neighbours (layer 4; same weights as the Spatial Correlation tab).",
  'Prior or de novo': 'prior = the edge is in the prior GRN of the GRN evaluation (layer 1); de novo = not in the prior, proposed from motifs (layer 11).',
  'Regulation': 'Where the deciding motif lies: proximal = in a promoter-linked peak, distal = in a distal linked peak.',
  'Linked peaks': 'Peaks linked to the target gene within +-150 kb, promoter and distal (layer 5).',
  'Passing peaks': 'Linked peaks that pass the peak filters, promoter and distal (layer 6).',
  'Motif': 'Motif that decides the grade (best grade, then deepest footprint) and how many motifs of the TF were tested.',
  'Motif count': 'Occurrences of the motif in proximal and distal linked peaks (layer 7).',
  'In promoter': 'Motif occurs in the promoter of the target, with or without a peak (layer 10).',
  'Enrichment padj': 'Adjusted p of the motif enrichment against background peaks, for the regulation type of the edge (layer 8).',
  'Footprint score': 'Local footprint score of the motif in the cluster (lower = deeper footprint; background mean in the hover) (layer 9).',
  'Footprint padj': 'Adjusted p of the footprint against background sites (layer 9).',
};

const GRADE_ORDER: { [g: string]: number } = { green: 0, yellow: 1, red: 2, blue: 3, black: 4, gray: 5 };

/**
 * Regulatory Activity (RNA) > Edge Evidence: every evidence layer for the edges of one TF.
 * RNA layers come from the network the TF activity used and the spots of this sample; ATAC columns
 * only appear when the dataset has a GRN evaluation (edge_evidence.csv of swarm_nextflow).
 */
@Component({
  selector: 'app-edge-evidence-panel',
  standalone: true,
  imports: [
    CommonModule, FormsModule, MatAutocompleteModule, MatButtonModule, MatFormFieldModule, MatIconModule, MatInputModule,
    MatProgressSpinnerModule, MatSelectModule, MatTooltipModule, FilterableTableComponent, NetworkBadgeComponent,
  ],
  templateUrl: './edge-evidence-panel.component.html',
  styleUrls: ['./edge-evidence-panel.component.scss'],
})
export class EdgeEvidencePanelComponent implements OnChanges {
  @Input() datasetId?: string;
  @Input() isCompare = false;
  @Input() features: any;
  /** TF to start with (the TF selected in TF Activity), if the user has not picked one here. */
  @Input() initialTf: string | null = null;
  @Input() networkInfo: RegulatoryNetworkInfo | null = null;
  /** Network of the ULM scores (CollecTRI when the samplesheet gave no GRN): named on the ULM chip when it differs. */
  @Input() ulmNetworkInfo: RegulatoryNetworkInfo | null = null;
  /** Colour the map by a target's expression (null: the button was clicked again). */
  @Output() showTarget = new EventEmitter<string | null>();

  tfOptions: TfOption[] = [];
  hasAtac = false;
  tfQuery = '';
  tf: string | null = null;
  run: string | null = null;
  response: EdgeEvidenceResponse | null = null;
  loading = false;
  error = '';
  tableData: { [col: string]: { [target: string]: any } } = {};
  shownTarget: { id: string; value: string } | null = null;
  private requestToken = 0;
  private userPickedTf = false;

  readonly customActions: CustomRowAction[] = [{
    id: 'target_expression',
    header: 'Target on map',
    info: "Colour the map by the target gene's expression",
    valueOf: (row: any) => (this.rowByTarget[row.index]?.target_in_data ? row.index : ''),
    tooltip: (_row: any, value: string, active: boolean) => (active ? 'Shown on the map' : `Show ${value} expression on the map`),
  }];
  private rowByTarget: { [target: string]: EdgeRow } = {};

  constructor(private http: HttpClient, private sessionService: SessionService, public infoService: InfoService) {}

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['datasetId']) {
      this.tfOptions = [];
      this.response = null;
      this.tf = null;
      this.run = null;
      this.userPickedTf = false;
      this.loadTfOptions();
    } else if (changes['initialTf'] && !this.userPickedTf && this.initialTf && this.initialTf !== this.tf) {
      this.selectTf(this.initialTf, false);
    }
  }

  get filteredTfs(): TfOption[] {
    const q = this.tfQuery.trim().toUpperCase();
    const list = q ? this.tfOptions.filter((o) => o.tf.toUpperCase().includes(q)) : this.tfOptions;
    return list.slice(0, 80);
  }

  get selectedRun(): RunOption | undefined {
    return this.response?.runs.find((r) => r.run === this.run);
  }

  runLabel(r: RunOption): string {
    const context = r.context.split('__').slice(1).join(' ') || r.context;
    const grades = Object.entries(r.grades).sort((a, b) => (GRADE_ORDER[a[0]] ?? 9) - (GRADE_ORDER[b[0]] ?? 9))
      .map(([g, n]) => `${n} ${g}`).join(', ');
    return `${context}, ${r.go_id} (${r.edges} ${r.edges === 1 ? 'edge' : 'edges'}: ${grades})`;
  }

  private loadTfOptions(): void {
    const datasetId = this.datasetId;
    if (!datasetId) return;
    this.http.get<{ has_atac: boolean; tfs: TfOption[] }>(
      `${this.sessionService.apiUrl}/api/edge_evidence/${encodeURIComponent(datasetId)}/tfs`, { withCredentials: true },
    ).subscribe({
      next: (res) => {
        if (datasetId !== this.datasetId) return;
        this.tfOptions = res?.tfs ?? [];
        this.hasAtac = !!res?.has_atac;
        const start = this.pickStartTf();
        if (start) this.selectTf(start, false);
      },
      error: () => { this.error = 'Could not load the TF list.'; },
    });
  }

  /** The TF selected in TF Activity if it has edges here, else the TF with the most evaluated edges, else the first. */
  private pickStartTf(): string | null {
    const known = (tf: string | null) => !!tf && this.tfOptions.some((o) => o.tf.toUpperCase() === tf.toUpperCase());
    if (known(this.initialTf)) return this.initialTf;
    const evaluated = [...this.tfOptions].sort((a, b) => b.evaluated_edges - a.evaluated_edges)[0];
    if (evaluated && evaluated.evaluated_edges > 0) return evaluated.tf;
    return this.tfOptions[0]?.tf ?? null;
  }

  onTfPicked(tf: string): void {
    this.userPickedTf = true;
    this.selectTf(tf, true);
  }

  selectTf(tf: string, byUser: boolean): void {
    const match = this.tfOptions.find((o) => o.tf.toUpperCase() === tf.toUpperCase());
    this.tf = match ? match.tf : tf;
    this.tfQuery = this.tf;
    this.run = null;
    if (byUser) this.userPickedTf = true;
    this.load();
  }

  onRunChange(run: string): void {
    this.run = run;
    this.load();
  }

  private load(): void {
    const datasetId = this.datasetId;
    if (!datasetId || !this.tf) return;
    const token = ++this.requestToken;
    this.loading = true;
    this.error = '';
    let url = `${this.sessionService.apiUrl}/api/edge_evidence/${encodeURIComponent(datasetId)}?tf=${encodeURIComponent(this.tf)}`;
    if (this.run) url += `&run=${encodeURIComponent(this.run)}`;
    this.http.get<EdgeEvidenceResponse>(url, { withCredentials: true }).subscribe({
      next: (res) => {
        if (token !== this.requestToken) return;
        this.loading = false;
        this.response = res;
        this.run = res.run;
        this.buildTable(res);
      },
      error: () => {
        if (token !== this.requestToken) return;
        this.loading = false;
        this.response = null;
        this.tableData = {};
        this.error = `Could not load the edges of ${this.tf}.`;
      },
    });
  }

  /** ATAC columns only when the dataset has a GRN evaluation run with edges of this TF. */
  get showAtac(): boolean {
    return !!this.response?.run && (this.response?.atac_edges ?? 0) > 0;
  }

  private buildTable(res: EdgeEvidenceResponse): void {
    const table: { [col: string]: { [target: string]: any } } = {};
    const put = (col: string, target: string, value: any) => {
      (table[col] ??= {})[target] = value ?? '';
    };
    const pair = (a?: number | null, b?: number | null) => (a == null && b == null ? '' : `${a ?? 0}, ${b ?? 0}`);
    const yesNo = (v?: boolean | null) => (v == null ? '' : v ? 'yes' : 'no');
    this.rowByTarget = {};
    const atac = !!res.run && res.atac_edges > 0;
    for (const r of res.rows) {
      const t = r.target;
      this.rowByTarget[t] = r;
      if (atac) put('Grade', t, r.grade ?? (r.in_evaluation ? '' : 'not evaluated'));
      put('Network weight', t, r.rna_weight);
      put('Rank', t, r.rna_rank);
      put('Pearson r', t, r.pearson_r);
      put("Bivariate Moran's I", t, r.bivariate_morans_i);
      if (atac) {
        put('Prior or de novo', t, r.in_evaluation ? (r.prior ? 'prior' : r.de_novo ? 'de novo' : '') : '');
        put('Regulation', t, r.regulation === 'proximal' ? 'promoter' : r.regulation ?? '');
        put('Linked peaks', t, pair(r.linked_peaks_promoter, r.linked_peaks_distal));
        put('Passing peaks', t, pair(r.passing_peaks_promoter, r.passing_peaks_distal));
        put('Motif', t, r.motif ? (r.n_motifs && r.n_motifs > 1 ? `${r.motif} (of ${r.n_motifs})` : r.motif) : '');
        put('Motif count', t, r.motif ? pair(r.proximal_motif_count, r.distal_motif_count) : '');
        put('In promoter', t, r.motif ? yesNo(r.in_promoter) : '');
        put('Enrichment padj', t, r.regulation === 'proximal' ? r.padj_proximal : r.regulation === 'distal' ? r.padj_distal : null);
        put('Footprint score', t, r.footprint_score);
        put('Footprint padj', t, r.footprint_padj);
      }
    }
    this.tableData = table;
  }

  readonly columnInfo = COLUMN_INFO;
  readonly countColumns = ['Rank'];

  cellClass = (col: string, row: any): string => {
    if (col === 'Grade') return row[col] === 'not evaluated' ? 'cell-muted' : row[col] ? `grade grade-${row[col]}` : '';
    if (row[col] === '' || row[col] == null) return 'cell-muted';
    return '';
  };

  cellTooltip = (col: string, row: any): string => {
    const r = this.rowByTarget[row.index];
    if (!r) return '';
    if (col === 'Footprint score' && r.footprint_bg_mean != null) return `Background mean ${r.footprint_bg_mean.toFixed(3)}`;
    if (col === 'Enrichment padj' && r.regulation) {
      const fc = r.regulation === 'proximal' ? r.log2fc_proximal : r.log2fc_distal;
      return fc != null ? `log2 fold change ${fc.toFixed(2)}` : '';
    }
    if (col === 'Network weight' && r.in_rna_network === false) return 'Not in the RNA network';
    if (col === 'Pearson r' && r.target_in_data === false) return 'Target not measured in this sample';
    return '';
  };

  onCustomAction(ev: { id: string; value: string; active: boolean }): void {
    this.shownTarget = ev.active ? { id: ev.id, value: ev.value } : null;
    this.showTarget.emit(ev.active ? ev.value : null);
  }

  layerLabel(l: TfLayer): string {
    const ulm = this.ulmNetworkInfo?.name;
    if (l.network_family === 'tf_ulm' && ulm && ulm !== this.networkInfo?.name) return l.label.replace(/\)$/, `, ${ulm})`);
    return l.label;
  }

  /** TF-level layers as short text: "mean 0.67, 85% of spots, Moran's I 0.09". */
  layerText(l: TfLayer): string {
    const v = l.values || {};
    const num = (x: any, d = 2) => (typeof x === 'number' ? x.toFixed(d) : String(x ?? ''));
    const parts: string[] = [];
    if (v['motif']) parts.push(`motif ${v['motif']}`);
    if (v['comparison']) parts.push(String(v['comparison']).replace(/_/g, ' '));
    if (v['mean'] != null) parts.push(`mean ${num(v['mean'])}`);
    if (v['pct_spots'] != null) parts.push(`${num(v['pct_spots'], 0)}% of spots`);
    if (v['avg_diff'] != null) parts.push(`difference ${num(v['avg_diff'])}`);
    if (v['padj'] != null) parts.push(`padj ${Number(v['padj']).toExponential(1)}`);
    if (v['morans_i'] != null) parts.push(`Moran's I ${num(v['morans_i'])}`);
    if (Array.isArray(v['plots'])) parts.push(`${v['plots'].length} footprint plot${v['plots'].length === 1 ? '' : 's'} in Footprints`);
    return parts.join(', ');
  }

  get gradeSummary(): string {
    const r = this.selectedRun;
    if (!r) return '';
    return Object.entries(r.grades).sort((a, b) => (GRADE_ORDER[a[0]] ?? 9) - (GRADE_ORDER[b[0]] ?? 9))
      .map(([g, n]) => `${n} ${g}`).join(', ');
  }

  get emptyMessage(): string {
    if (this.loading) return 'Loading…';
    if (!this.response) return this.error || 'Pick a TF.';
    if (!this.response.rna_network_available && !this.response.has_atac) return 'This dataset has no TF network to list edges from.';
    return `No edges of ${this.response.tf} in this dataset.`;
  }
}
