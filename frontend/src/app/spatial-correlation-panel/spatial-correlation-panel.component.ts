import { Component, ElementRef, EventEmitter, Input, OnChanges, OnDestroy, Output, SimpleChanges, ViewChild } from '@angular/core';
import { CommonModule } from '@angular/common';
import { FormsModule } from '@angular/forms';
import { HttpClient, HttpParams } from '@angular/common/http';
import { Subscription } from 'rxjs';
import { MatButtonModule } from '@angular/material/button';
import { MatButtonToggleModule } from '@angular/material/button-toggle';
import { MatIconModule } from '@angular/material/icon';
import { MatTooltipModule } from '@angular/material/tooltip';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import * as Plotly from 'plotly.js-dist-min';
import * as d3 from 'd3';
import { extendedPalette, LEIDEN_CLUSTER_PALETTE } from '../categorical-palette';
import { describeApiError } from '../api-error';

export interface SpatialFeature {
  id: string;
  name: string;
  category: string;
  symbol?: string;
  /** Human-readable category ("TF-GRN VIPER", "ChromVAR motif", ...). */
  label?: string;
  /** For features stored in an obsm table: the table and the column inside it. */
  obsm_key?: string;
  column?: string;
}

/** One row of the category overview the matrix endpoint returns. */
export interface CategorySummary {
  category: string;
  label: string;
  n_total: number;
  n_shown: number;
  default: boolean;
}

/** A feature found by the search box. */
export interface FeatureHit {
  id: string;
  name: string;
  category: string;
  label: string;
}

export interface PairScatterData {
  feature_a: SpatialFeature;
  feature_b: SpatialFeature;
  stats: {
    pearson_r: number;
    pearson_p: number;
    spearman_rho: number;
    r_squared: number;
    slope: number;
    intercept: number;
    bivariate_moran_i: number;
    is_dependent: boolean;
    dependency_reason: string;
    total_cells: number;
  };
  points: { cell_id: string; x: number; y: number; cluster: string }[];
}

@Component({
  selector: 'app-spatial-correlation-panel',
  standalone: true,
  imports: [
    CommonModule,
    FormsModule,
    MatButtonModule,
    MatButtonToggleModule,
    MatIconModule,
    MatTooltipModule,
    MatProgressSpinnerModule,
  ],
  templateUrl: './spatial-correlation-panel.component.html',
  styleUrls: ['./spatial-correlation-panel.component.scss'],
})
export class SpatialCorrelationPanelComponent implements OnDestroy, OnChanges {
  @Input() isCompare = false;
  @Input() datasetId?: string;
  /** Whether the app's global split-view compare mode is currently on (not to be confused with
   * `isCompare`, which just says whether THIS panel instance is the compare-side one). Compare mode
   * already shows two real maps side by side, each with its own property, so bivariately recoloring
   * either one would throw that comparison away -- the "2D Bivariate Map Color" button is therefore
   * only offered outside compare mode, where it recolors the single real map. */
  @Input() compareModeActive = false;

  @Output() syncCompareRequested = new EventEmitter<{ featA: SpatialFeature; featB: SpatialFeature }>();
  @Output() applyBivariateColorRequested = new EventEmitter<{ featA: SpatialFeature; featB: SpatialFeature; enabled?: boolean }>();
  @Output() cellSelected = new EventEmitter<string>();

  /** Whether the real map is currently bivariately colored. Owned by the parent (it also turns off
   * when the user colors by something else), so the button label can't go stale. */
  @Input() isBivariateActive = false;

  @ViewChild('heatmapContainer', { static: false }) heatmapContainer?: ElementRef<HTMLDivElement>;
  @ViewChild('scatterplotContainer', { static: false }) scatterplotContainer?: ElementRef<HTMLDivElement>;

  metricMode: 'pearson' | 'moran' = 'pearson';
  isLoadingMatrix = false;
  matrixData: any = null;
  matrixError = '';
  features: SpatialFeature[] = [];

  // Which features are in the heatmap: the dataset's feature categories (the backend shows the most
  // variable `perCategory` of each), plus whatever the user added through the search box.
  categories: CategorySummary[] = [];
  /** Categories the user switched on (true) or off (false); the others keep the backend default. */
  categoryOverride: { [category: string]: boolean } = {};
  perCategory = 25;
  readonly perCategoryOptions = [10, 25, 50, 100];
  readonly maxAddedFeatures = 60;

  featureSearchQuery = '';
  featureSuggestions: FeatureHit[] = [];
  addedFeatures: FeatureHit[] = [];
  isSearchingFeatures = false;
  featureSearchError = '';

  /** "i|j" -> reason, for the dependent pairs the backend reports. */
  private dependentPairs = new Map<string, string>();

  private matrixSubscription?: Subscription;
  private featureSearchSubscription?: Subscription;
  private matrixRequestId = 0;
  private featureSearchRequestId = 0;

  selectedPairIndices: { i: number; j: number } | null = null;
  selectedFeatureA: SpatialFeature | null = null;
  selectedFeatureB: SpatialFeature | null = null;

  isLoadingScatter = false;
  pairScatterData: PairScatterData | null = null;
  scatterError = '';

  constructor(private http: HttpClient) { }

  /** Search every feature of the dataset (genes, TF scores, motifs, pathways, cell types, ...). */
  searchFeatures(): void {
    const query = this.featureSearchQuery.trim();

    this.featureSearchSubscription?.unsubscribe();
    const requestId = ++this.featureSearchRequestId;

    this.featureSuggestions = [];
    this.featureSearchError = '';

    if (!this.datasetId || !query) {
      this.isSearchingFeatures = false;
      return;
    }

    const datasetId = this.datasetId;
    this.isSearchingFeatures = true;

    const params = new HttpParams().set('q', query).set('limit', '30');

    this.featureSearchSubscription = this.http.get<{ features: FeatureHit[]; total: number }>(
      `/api/datasets/${encodeURIComponent(datasetId)}/correlation_features`,
      { params, withCredentials: true }
    ).subscribe({
      next: res => {
        if (requestId !== this.featureSearchRequestId || datasetId !== this.datasetId) return;
        this.featureSuggestions = res.features.filter(f => !this.isAdded(f.id));
        if (!this.featureSuggestions.length) this.featureSearchError = `No feature matches "${query}".`;
        this.isSearchingFeatures = false;
      },
      error: err => {
        if (requestId !== this.featureSearchRequestId) return;
        console.error('Feature search failed:', err);
        this.featureSearchError = 'Feature search failed.';
        this.isSearchingFeatures = false;
      }
    });
  }

  isAdded(id: string): boolean {
    return this.addedFeatures.some(f => f.id === id) || this.features.some(f => f.id === id);
  }

  addFeature(hit: FeatureHit): void {
    if (this.isLoadingMatrix || this.isAdded(hit.id) || this.addedFeatures.length >= this.maxAddedFeatures) {
      return;
    }
    this.addedFeatures = [...this.addedFeatures, hit];
    this.featureSuggestions = this.featureSuggestions.filter(f => f.id !== hit.id);
    this.loadCorrelationMatrix();
  }

  removeFeature(hit: FeatureHit): void {
    if (this.isLoadingMatrix) return;
    this.addedFeatures = this.addedFeatures.filter(f => f.id !== hit.id);
    this.loadCorrelationMatrix();
  }

  /** Whether a category is part of the heatmap: the user's choice, else the backend default. */
  isCategoryOn(row: CategorySummary): boolean {
    return this.categoryOverride[row.category] ?? row.default;
  }

  toggleCategory(row: CategorySummary): void {
    if (this.isLoadingMatrix) return;
    this.categoryOverride = { ...this.categoryOverride, [row.category]: !this.isCategoryOn(row) };
    this.loadCorrelationMatrix();
  }

  /** Switch every category on or off at once ("Select all" / "Unselect all"). */
  setAllCategories(on: boolean): void {
    if (this.isLoadingMatrix || !this.categories.length) return;
    const override: { [category: string]: boolean } = {};
    for (const row of this.categories) override[row.category] = on;
    this.categoryOverride = override;
    this.loadCorrelationMatrix();
  }

  get anyCategoryOn(): boolean {
    return this.categories.some(row => this.isCategoryOn(row));
  }

  get allCategoriesOn(): boolean {
    return this.categories.length > 0 && this.categories.every(row => this.isCategoryOn(row));
  }

  onPerCategoryChange(value: number): void {
    this.perCategory = Number(value);
    this.loadCorrelationMatrix();
  }

  ngOnDestroy(): void {
    this.matrixSubscription?.unsubscribe();
    this.featureSearchSubscription?.unsubscribe();
  }


  ngOnChanges(changes: SimpleChanges): void {
    if (changes['datasetId']) {
      this.addedFeatures = [];
      this.categories = [];
      this.categoryOverride = {};
      this.featureSearchQuery = '';
      this.featureSuggestions = [];
      this.featureSearchError = '';

      this.featureSearchSubscription?.unsubscribe();
      this.featureSearchRequestId++;
      this.isSearchingFeatures = false;

      this.loadCorrelationMatrix();
    }
  }

  loadCorrelationMatrix(): void {
    this.matrixSubscription?.unsubscribe();
    const requestId = ++this.matrixRequestId;

    this.matrixData = null;
    this.features = [];
    this.selectedPairIndices = null;
    this.selectedFeatureA = null;
    this.selectedFeatureB = null;
    this.pairScatterData = null;
    this.matrixError = '';

    if (!this.datasetId) {
      this.isLoadingMatrix = false;
      return;
    }

    this.isLoadingMatrix = true;
    const datasetId = this.datasetId;

    let params = new HttpParams().set('per_category', String(this.perCategory));

    for (const hit of this.addedFeatures) {
      params = params.append('features', hit.id);
    }
    // Only send an explicit category list once the user changed one; otherwise the backend default.
    if (Object.keys(this.categoryOverride).length) {
      let any = false;
      for (const row of this.categories) {
        if (this.isCategoryOn(row)) {
          params = params.append('categories', row.category);
          any = true;
        }
      }
      // Everything unselected: an empty list would mean "defaults" to the backend, so say "none" explicitly.
      if (!any) params = params.append('categories', '__none__');
    }

    this.matrixSubscription = this.http.get<any>(
      `/api/datasets/${encodeURIComponent(datasetId)}/spatial_correlation_matrix`,
      { params, withCredentials: true }
    ).subscribe({
      next: res => {
        if (requestId !== this.matrixRequestId ||
          datasetId !== this.datasetId) return;

        this.matrixData = res;
        this.features = res.features || [];
        this.categories = res.categories || [];
        this.perCategory = res.per_category ?? this.perCategory;
        this.dependentPairs = new Map(
          (res.circularity_pairs || []).map((p: [number, number, string]) => [`${p[0]}|${p[1]}`, p[2]] as [string, string])
        );
        this.isLoadingMatrix = false;

        setTimeout(() => {
          if (requestId === this.matrixRequestId) {
            this.renderHeatmap();
          }
        }, 50);
      },
      error: err => {
        if (requestId !== this.matrixRequestId) return;

        console.error('Failed to load spatial correlation matrix:', err);

        this.matrixError = describeApiError(err, "Can't compute the correlation matrix for this dataset");

        this.isLoadingMatrix = false;
      }
    });
  }

  onMetricChange(mode: 'pearson' | 'moran'): void {
    this.metricMode = mode;
    this.renderHeatmap();
  }

  renderHeatmap(): void {
    if (!this.heatmapContainer || !this.matrixData || !this.features.length) return;
    const container = this.heatmapContainer.nativeElement;

    const n = this.features.length;
    if (n === 0) {
      Plotly.purge(container);
      return;
    }

    const names = this.features.map(f => f.name);
    const matrix = this.metricMode === 'pearson' ? this.matrixData.pearson_matrix : this.matrixData.moran_matrix;
    const metricName = this.metricMode === 'pearson' ? 'Pearson r' : "Bivariate Moran's I";
    const indices = names.map((_, i) => i);

    // Hover: feature names come from customdata (axes are numeric, so duplicate names cannot merge);
    // detected dependencies add a warning (never asserts independence: the check is a heuristic).
    const hoverData: string[][] = indices.map(i =>
      indices.map(j =>
        `<b>${names[i]}</b> vs <b>${names[j]}</b>` +
        (this.dependentPairs.has(`${i}|${j}`) ? `<br>Warning: <i>${this.dependentPairs.get(`${i}|${j}`)}</i>` : '')
      )
    );

    const data: Partial<Plotly.PlotData>[] = [
      {
        type: 'heatmap',
        x: indices,
        y: indices,
        z: matrix,
        customdata: hoverData as any,
        hovertemplate: `%{customdata}<br>${metricName}: <b>%{z:.3f}</b><extra></extra>`,
        colorscale: 'RdBu',
        reversescale: true,
        zmin: -1,
        zmax: 1,
        colorbar: {
          title: { text: this.metricMode === 'pearson' ? 'Pearson r' : "Moran's I" },
          thickness: 14,
          len: 0.8
        }
      }
    ];

    // Few features: every name on the axes. Many: category bands instead (names are in the hover and
    // the pair title), otherwise the labels alone would need thousands of pixels.
    const showNames = n <= 70;
    const maxNameLen = Math.max(...names.map(f => f.length), 10);
    const lMargin = showNames ? Math.max(120, Math.min(220, maxNameLen * 7)) : 210;
    const bMargin = showNames ? Math.max(100, Math.min(200, maxNameLen * 6)) : 40;
    const side = n <= 40
      ? n * Math.min(32, Math.max(22, Math.floor(500 / n)))
      : Math.min(900, Math.max(520, n * 4));

    // Contiguous runs of one category: separator lines, and (many features) a label per run.
    const shapes: Partial<Plotly.Shape>[] = [];
    const annotations: Partial<Plotly.Annotations>[] = [];
    let runStart = 0;
    for (let i = 1; i <= n; i++) {
      if (i < n && this.features[i].category === this.features[runStart].category) continue;
      const label = this.features[runStart].label || this.features[runStart].category;
      if (i < n) {
        const edge = i - 0.5;
        const line = { color: 'rgba(30,41,59,0.55)', width: 1 };
        shapes.push({ type: 'line', xref: 'x', yref: 'paper', x0: edge, x1: edge, y0: 0, y1: 1, line });
        shapes.push({ type: 'line', xref: 'paper', yref: 'y', x0: 0, x1: 1, y0: edge, y1: edge, line });
      }
      if (!showNames) {
        annotations.push({
          xref: 'paper', yref: 'y', x: -0.012, y: (runStart + i - 1) / 2, xanchor: 'right', yanchor: 'middle',
          text: `${label} (${i - runStart})`, showarrow: false, font: { size: 10, color: '#1e293b' },
        });
      }
      runStart = i;
    }

    const layout: Partial<Plotly.Layout> = {
      width: side + lMargin + 80,
      height: side + bMargin + 50,
      margin: { t: 40, l: lMargin, r: 30, b: bMargin },
      shapes,
      annotations,
      xaxis: {
        tickangle: -45,
        automargin: showNames,
        tickmode: 'array',
        tickvals: showNames ? indices : [],
        ticktext: showNames ? names : [],
        showticklabels: showNames,
        range: [-0.5, n - 0.5],
        constrain: 'domain'
      },
      yaxis: {
        automargin: showNames,
        tickmode: 'array',
        tickvals: showNames ? indices : [],
        ticktext: showNames ? names : [],
        showticklabels: showNames,
        range: [n - 0.5, -0.5],
        scaleanchor: 'x',
        scaleratio: 1,
        constrain: 'domain'
      }
    };

    Plotly.purge(container);
    Plotly.newPlot(container, data, layout, {
      responsive: true,
      displayModeBar: false
    }).then(() => {
      (container as any).on('plotly_click', (eventData: any) => {
        if (eventData && eventData.points && eventData.points.length > 0) {
          const pt = eventData.points[0];
          const colIdx = Math.round(Number(pt.x));
          const rowIdx = Math.round(Number(pt.y));
          if (rowIdx >= 0 && colIdx >= 0 && rowIdx < n && colIdx < n) {
            this.selectCell(rowIdx, colIdx);
          }
        }
      });
    });
  }

  selectCell(i: number, j: number): void {
    this.selectedPairIndices = { i, j };
    this.selectedFeatureA = this.features[i];
    this.selectedFeatureB = this.features[j];
    this.loadScatterData(this.features[i].id, this.features[j].id);
  }

  loadScatterData(featIdA: string, featIdB: string): void {
    if (!this.datasetId) return;
    this.isLoadingScatter = true;
    this.pairScatterData = null;
    this.scatterError = '';

    const url = `/api/datasets/${encodeURIComponent(this.datasetId)}/spatial_correlation_pair?feature_id_a=${encodeURIComponent(featIdA)}&feature_id_b=${encodeURIComponent(featIdB)}`;

    this.http.get<PairScatterData>(url, { withCredentials: true }).subscribe({
      next: (res) => {
        this.pairScatterData = res;
        this.isLoadingScatter = false;
        setTimeout(() => this.renderScatterplot(), 50);
        // A new pair while bivariate coloring is on: recolor the map for the new pair.
        if (this.isBivariateActive && !this.compareModeActive && this.selectedFeatureA && this.selectedFeatureB) {
          this.applyBivariateColorRequested.emit({
            featA: this.selectedFeatureA, featB: this.selectedFeatureB, enabled: true,
          });
        }
      },
      error: (err) => {
        console.error('Failed to load scatter data:', err);
        // The backend's structured reason when it sent one; 5xx and unrecognised errors keep the
        // generic text, since their detail can be a raw exception message (see api-error.ts).
        this.scatterError = describeApiError(err, "Can't correlate the selected pair");
        this.isLoadingScatter = false;
      }
    });
  }

  renderScatterplot(): void {
    if (!this.scatterplotContainer || !this.pairScatterData) return;
    const scatterData = this.pairScatterData;
    const container = this.scatterplotContainer.nativeElement;

    const data = scatterData.points;
    if (!data || data.length === 0) {
      Plotly.purge(container);
      return;
    }

    const xVals = data.map(d => d.x);
    const yVals = data.map(d => d.y);
    const cellIds = data.map(d => d.cell_id);

    const hoverText = data.map(d =>
      `Cell: <b>${d.cell_id}</b><br>` +
      `Cluster: <b>${d.cluster}</b><br>` +
      `${scatterData.feature_a.name}: <b>${d.x.toFixed(3)}</b><br>` +
      `${scatterData.feature_b.name}: <b>${d.y.toFixed(3)}</b><br>` +
      `<i>Click to highlight on map</i>`
    );

    // Same palette as the map's Leiden view (LEIDEN_CLUSTER_PALETTE, extended without repeats), so
    // cluster N has the same color here as on the map.
    const clusterNums = data.map(d => parseInt(d.cluster, 10));
    const maxCluster = clusterNums.reduce((m, c) => (!isNaN(c) && c > m ? c : m), 0);
    const colorPalette = extendedPalette(LEIDEN_CLUSTER_PALETTE, maxCluster + 1);
    const markerColors = clusterNums.map(cNum => (!isNaN(cNum) && cNum >= 0 ? colorPalette[cNum] : '#1976d2'));

    const traces: Partial<Plotly.PlotData>[] = [
      {
        type: 'scatter',
        mode: 'markers',
        x: xVals,
        y: yVals,
        text: hoverText,
        hoverinfo: 'text',
        customdata: cellIds as any,
        marker: {
          size: 6,
          color: markerColors,
          opacity: 0.65
        },
        name: 'Cells'
      }
    ];

    // Linear Regression Trendline
    const { slope, intercept } = scatterData.stats;
    if (slope !== 0 || intercept !== 0) {
      const minX = Math.min(...xVals);
      const maxX = Math.max(...xVals);
      traces.push({
        type: 'scatter',
        mode: 'lines',
        x: [minX, maxX],
        y: [slope * minX + intercept, slope * maxX + intercept],
        line: { color: '#e53935', width: 2, dash: 'dash' },
        name: 'OLS Trend',
        hoverinfo: 'none'
      });
    }

    // Long obs names (e.g. "Obs: Histopath Overlap Infiltrating Tumor Grey Matter") as axis titles
    // pushed the plot out of its box: shorten them (full name on hover over the points) and size
    // to the container width.
    const shortTitle = (name: string): string => (name.length > 38 ? name.slice(0, 37) + '…' : name);
    const layout: Partial<Plotly.Layout> = {
      autosize: true,
      margin: { t: 20, l: 60, r: 20, b: 60 },
      height: 320,
      xaxis: {
        title: { text: shortTitle(scatterData.feature_a.name), font: { size: 11 }, standoff: 8 },
        automargin: true
      },
      yaxis: {
        title: { text: shortTitle(scatterData.feature_b.name), font: { size: 11 }, standoff: 8 },
        automargin: true
      },
      showlegend: false,
      hovermode: 'closest'
    };

    Plotly.purge(container);
    Plotly.newPlot(container, traces, layout, {
      responsive: true,
      displayModeBar: false
    }).then(() => {
      (container as any).on('plotly_click', (eventData: any) => {
        if (eventData && eventData.points && eventData.points.length > 0) {
          const pt = eventData.points[0];
          const cellId = pt.customdata;
          if (cellId) {
            this.cellSelected.emit(cellId);
          }
        }
      });
    });
  }

  onSyncCompare(): void {
    if (this.selectedFeatureA && this.selectedFeatureB) {
      this.syncCompareRequested.emit({
        featA: this.selectedFeatureA,
        featB: this.selectedFeatureB
      });
    }
  }

  /** Outside compare mode only (see compareModeActive doc) -- recolors the real map directly via
   * the parent's onApplyBivariateColor. */
  toggleBivariateMap(): void {
    if (this.selectedFeatureA && this.selectedFeatureB) {
      this.applyBivariateColorRequested.emit({
        featA: this.selectedFeatureA,
        featB: this.selectedFeatureB,
        enabled: !this.isBivariateActive,
      });
    }
  }
}
