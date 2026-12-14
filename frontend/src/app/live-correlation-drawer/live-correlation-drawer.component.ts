import {
  Component,
  Input,
  Output,
  EventEmitter,
  OnChanges,
  SimpleChanges,
  ViewChild,
  ElementRef,
  OnDestroy
} from '@angular/core';
import { CommonModule } from '@angular/common';
import { HttpClient } from '@angular/common/http';
import { MatIconModule } from '@angular/material/icon';
import { MatButtonModule } from '@angular/material/button';
import { MatButtonToggleModule } from '@angular/material/button-toggle';
import { MatCheckboxModule } from '@angular/material/checkbox';
import { MatTooltipModule } from '@angular/material/tooltip';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import * as Plotly from 'plotly.js-dist-min';
import * as d3 from 'd3';
import { extendedPalette, LEIDEN_CLUSTER_PALETTE } from '../categorical-palette';
import { apiErrorDetail, describeApiError, isExplanatoryApiError } from '../api-error';
import { CellFeature } from '../hexagon-view/cell-feature.types';

export interface SpatialFeatureRef {
  id: string;
  name: string;
}

@Component({
  selector: 'app-live-correlation-drawer',
  standalone: true,
  imports: [
    CommonModule,
    MatIconModule,
    MatButtonModule,
    MatButtonToggleModule,
    MatCheckboxModule,
    MatTooltipModule,
    MatProgressSpinnerModule
  ],
  templateUrl: './live-correlation-drawer.component.html',
  styleUrls: ['./live-correlation-drawer.component.scss']
})
export class LiveCorrelationDrawerComponent implements OnChanges, OnDestroy {
  @Input() datasetId: string | undefined;
  /** The compare map's dataset, when featureB comes from a different dataset than featureA
   * (e.g. main vs. compare showing separate datasets rather than two properties of one).
   * Defaults to `datasetId` when not set, matching the same-dataset case. */
  @Input() datasetIdCompare: string | undefined;
  @Input() featureA: SpatialFeatureRef | null = null;
  @Input() featureB: SpatialFeatureRef | null = null;
  @Input() isVisible: boolean = false;
  /** Reference geometry (main dataset's hexagons) for the bivariate mini-map -- this drawer
   * doesn't have its own map, it colors the SAME hexagon shapes the real main map uses, just with
   * a 2D blend of featureA/featureB instead of one property. Not wired to cell-click/tab-jump
   * interactions (unlike the real maps) -- kept independent/static for now. */
  @Input() features: CellFeature[] = [];

  @Output() cellSelected = new EventEmitter<string>();
  /** Scatterplot point under the mouse (cell id), or null when the mouse leaves it: the parent previews the cell's frame on the map. */
  @Output() cellHovered = new EventEmitter<string | null>();
  @Output() drawerClosed = new EventEmitter<void>();
  /** True while the main map is currently coloured with this drawer's bivariate blend. */
  @Input() isOnMainMap: boolean = false;
  /** "Show on main map": recolour the main map with this pair's bivariate blend (res = the
   * already-loaded spatial_correlation_pair response, so no refetch, cross-dataset pairs included). */
  @Output() showOnMainMapRequested = new EventEmitter<{ featA: SpatialFeatureRef; featB: SpatialFeatureRef; enabled: boolean; res?: any }>();

  public toggleShowOnMainMap(): void {
    if (!this.featureA || !this.featureB) return;
    const enabled = !this.isOnMainMap;
    this.showOnMainMapRequested.emit({
      featA: { id: this.featureA.id, name: this.nameA },
      featB: { id: this.featureB.id, name: this.nameB },
      enabled,
      res: enabled ? this.scatterData : undefined
    });
  }

  @ViewChild('drawerScatterContainer') scatterContainer!: ElementRef<HTMLDivElement>;
  @ViewChild('bivariateMapContainer') bivariateMapContainer?: ElementRef<HTMLDivElement>;
  @ViewChild('bivariateLegendCanvas') bivariateLegendCanvas?: ElementRef<HTMLCanvasElement>;

  /** Which statistic is shown first and highlighted (both are always shown). */
  public metricMode: 'pearson' | 'moran' = 'pearson';
  /** Regress the cell-type composition out of both features first (partial correlation); the
   * composition table of the main dataset is used. */
  public adjustComposition: boolean = false;
  /** Whether the dataset has a composition table to adjust for; null until the first answer. */
  public compositionAvailable: boolean | null = null;
  /** Regress the sequencing depth (n_counts / n_genes) out of both features first; combines with
   * the composition adjustment into one design. */
  public adjustDepth: boolean = false;
  /** Whether the dataset carries a depth column; null until the first answer. */
  public depthAvailable: boolean | null = null;

  public get isAdjusted(): boolean {
    return !!(this.scatterData?.stats?.composition_adjusted || this.scatterData?.stats?.depth_adjusted);
  }

  /** The depth columns the backend adjusted for, for the stats note. */
  public get depthColumnList(): string {
    return (this.scatterData?.stats?.depth_columns ?? []).join(', ');
  }

  public onAdjustChange(checked: boolean): void {
    if (checked === this.adjustComposition) return;
    this.adjustComposition = checked;
    this.loadCorrelationData();
  }

  public onAdjustDepthChange(checked: boolean): void {
    if (checked === this.adjustDepth) return;
    this.adjustDepth = checked;
    this.loadCorrelationData();
  }

  public isCollapsed: boolean = false;
  public isLoading: boolean = false;
  public scatterData: any = null;
  public errorMsg: string = '';
  /** True when errorMsg explains why there is no result (constant feature, too few cells, ...)
   * rather than reporting a failed request; shown with an info icon instead of an error icon. */
  public errorIsInfo: boolean = false;

  private currentFetchSub: any = null;

  constructor(private http: HttpClient) {}

  /** Display names for the pair. The backend's `canonical_name` (genes: the dataset's
   * var['symbol'] casing) wins over the name the caller passed in, which is whatever the user
   * typed/clicked (e.g. "lamp5" vs "Lamp5"). */
  public get nameA(): string {
    return this.sameFeatureAcrossDatasets ? this.datasetLabelA! : this.displayName(this.featureA, this.scatterData?.feature_a);
  }

  public get nameB(): string {
    return this.sameFeatureAcrossDatasets ? this.datasetLabelB! : this.displayName(this.featureB, this.scatterData?.feature_b);
  }

  /** Dataset names (alias), used as axis labels when both axes are the same feature (e.g. one pathway in two datasets). */
  @Input() datasetLabelA: string | undefined;
  @Input() datasetLabelB: string | undefined;

  /** Same feature on both axes, from two differently named datasets: the feature name would read twice, so the axes
   * (legend, badges, scatter titles) carry the dataset names instead. */
  private get sameFeatureAcrossDatasets(): boolean {
    if (!this.datasetLabelA || !this.datasetLabelB || this.datasetLabelA === this.datasetLabelB) return false;
    const a = this.displayName(this.featureA, this.scatterData?.feature_a);
    const b = this.displayName(this.featureB, this.scatterData?.feature_b);
    return !!a && a === b;
  }

  private displayName(ref: SpatialFeatureRef | null, fromBackend: any): string {
    const name = ref?.name ?? '';
    const canonical = typeof fromBackend?.canonical_name === 'string' ? fromBackend.canonical_name : '';
    if (!canonical || this.isLoading) return name;
    if (fromBackend?.category === 'gene_expression') {
      const prefix = name.includes(': ') ? name.split(': ')[0] : 'Gene';
      return `${prefix}: ${canonical}`;
    }
    return name;
  }

  public onClose(): void {
    this.drawerClosed.emit();
  }

  ngOnChanges(changes: SimpleChanges): void {
    const prevA = changes['featureA']?.previousValue?.id;
    const currA = changes['featureA']?.currentValue?.id;
    const prevB = changes['featureB']?.previousValue?.id;
    const currB = changes['featureB']?.currentValue?.id;
    const prevDs = changes['datasetId']?.previousValue;
    const currDs = changes['datasetId']?.currentValue;
    const prevDsB = changes['datasetIdCompare']?.previousValue;
    const currDsB = changes['datasetIdCompare']?.currentValue;

    const featAChanged = prevA !== currA && !!currA;
    const featBChanged = prevB !== currB && !!currB;
    const datasetChanged = (prevDs !== currDs && !!currDs) || prevDsB !== currDsB;
    const visChanged = changes['isVisible'] && changes['isVisible'].currentValue && !changes['isVisible'].previousValue;

    if (this.isVisible && (featAChanged || featBChanged || datasetChanged || visChanged)) {
      this.loadCorrelationData();
    }
  }

  private scatterResizeObserver?: ResizeObserver;

  ngOnDestroy(): void {
    this.scatterResizeObserver?.disconnect();
    if (this.scatterContainer?.nativeElement) {
      Plotly.purge(this.scatterContainer.nativeElement);
    }
  }

  public toggleCollapse(): void {
    this.isCollapsed = !this.isCollapsed;
    if (!this.isCollapsed && this.scatterData) {
      setTimeout(() => this.renderScatterplot(), 50);
      setTimeout(() => this.renderBivariateVisuals(), 50);
    }
  }

  public loadCorrelationData(): void {
    if (!this.datasetId || !this.featureA?.id || !this.featureB?.id) {
      return;
    }

    this.isLoading = true;
    this.errorMsg = '';
    this.errorIsInfo = false;

    let url = `/api/datasets/${encodeURIComponent(this.datasetId)}/spatial_correlation_pair?feature_id_a=${encodeURIComponent(this.featureA.id)}&feature_id_b=${encodeURIComponent(this.featureB.id)}`;
    if (this.datasetIdCompare && this.datasetIdCompare !== this.datasetId) {
      url += `&dataset_id_b=${encodeURIComponent(this.datasetIdCompare)}`;
    }
    if (this.adjustComposition) url += '&adjust_composition=true';
    if (this.adjustDepth) url += '&adjust_depth=true';

    if (this.currentFetchSub) {
      this.currentFetchSub.unsubscribe();
    }

    this.currentFetchSub = this.http.get<any>(url, { withCredentials: true }).subscribe({
      next: (res) => {
        this.isLoading = false;
        this.scatterData = res;
        this.compositionAvailable = !!res?.stats?.composition_table;
        this.depthAvailable = !!res?.stats?.depth_available;
        // Pair changed while shown on the main map: keep the main map in step with the drawer.
        if (this.isOnMainMap && this.featureA && this.featureB) {
          this.showOnMainMapRequested.emit({
            featA: { id: this.featureA.id, name: this.nameA },
            featB: { id: this.featureB.id, name: this.nameB },
            enabled: true, res
          });
        }
        if (!this.isCollapsed) {
          setTimeout(() => this.renderScatterplot(), 50);
        }
        setTimeout(() => this.renderBivariateVisuals(), 50);
      },
      error: (err) => {
        this.isLoading = false;
        // Drop the previous pair's result so its plots/stats don't stay up under the error.
        this.scatterData = null;
        // The backend's structured reason (gene not found, constant feature, too few cells, ...)
        // when it sent one; 5xx and unrecognised errors keep the generic text, since their detail
        // can be a raw exception message (see api-error.ts).
        this.errorMsg = describeApiError(err, "Can't correlate the selected pair");
        // e.g. 422 feature_constant: the request was fine, the pair just has no correlation.
        this.errorIsInfo = isExplanatoryApiError(err);
        if (apiErrorDetail(err)?.['code'] === 'no_composition') {
          this.compositionAvailable = false;
          this.adjustComposition = false;
        }
        if (apiErrorDetail(err)?.['code'] === 'no_depth') {
          this.depthAvailable = false;
          this.adjustDepth = false;
        }
        console.error('Failed to load drawer scatter data:', err);
      }
    });
  }

  private renderScatterplot(): void {
    if (!this.scatterContainer?.nativeElement || !this.scatterData) return;

    const container = this.scatterContainer.nativeElement;
    const points = this.scatterData.points || [];
    const stats = this.scatterData.stats || {};

    const xVals = points.map((p: any) => p.x);
    const yVals = points.map((p: any) => p.y);
    const cellIds = points.map((p: any) => p.cell_id);
    const clusters = points.map((p: any) => p.cluster);

    // `cluster` is a label (leiden id or cell_type name, both stringified by the backend), not a
    // number -- passing it straight into `color` with a continuous `colorscale` (as before) only
    // works by accident for numeric-looking leiden ids, and silently falls back to a single flat
    // color for cell_type labels like "B cell", since those aren't valid CSS color names either.
    // Map each distinct cluster to its own color from a qualitative palette instead.
    const distinctClusters = Array.from(new Set<string>(clusters));
    // Same palette as the map's Leiden view; sorted (numeric-aware) so cluster N gets the same color
    // as on the map regardless of the order the points arrive in.
    distinctClusters.sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
    const clusterColorScale = d3.scaleOrdinal<string>(extendedPalette(LEIDEN_CLUSTER_PALETTE, distinctClusters.length))
      .domain(distinctClusters);
    const pointColors = clusters.map((c: string) => clusterColorScale(c));

    const hoverTexts = points.map(
      (p: any) =>
        `<b>Cell:</b> ${p.cell_id}<br>` +
        `<b>${this.nameA}:</b> ${typeof p.x === 'number' ? p.x.toFixed(3) : p.x}<br>` +
        `<b>${this.nameB}:</b> ${typeof p.y === 'number' ? p.y.toFixed(3) : p.y}<br>` +
        `<b>Cluster:</b> ${p.cluster}`
    );

    const data: Partial<Plotly.PlotData>[] = [
      {
        type: 'scatter',
        mode: 'markers',
        x: xVals,
        y: yVals,
        text: hoverTexts,
        customdata: cellIds,
        hoverinfo: 'text',
        marker: {
          size: 4,
          color: pointColors,
          opacity: 0.45
        },
        name: 'Cells'
      }
    ];

    if (points.length > 1 && stats.slope !== undefined && stats.intercept !== undefined) {
      const minX = Math.min(...xVals);
      const maxX = Math.max(...xVals);
      data.push({
        type: 'scatter',
        mode: 'lines',
        x: [minX, maxX],
        y: [minX * stats.slope + stats.intercept, maxX * stats.slope + stats.intercept],
        line: { color: '#ef4444', width: 2, dash: 'dot' },
        name: 'OLS Trend'
      });
    }

    const layout: Partial<Plotly.Layout> = {
      margin: { t: 15, l: 45, r: 15, b: 35 },
      height: 220,
      showlegend: false,
      xaxis: {
        title: { text: (this.nameA || 'Map 1 (Left)') + (stats.composition_adjusted ? ' (residual)' : ''), font: { size: 10 } },
        automargin: true,
        tickfont: { size: 9 }
      },
      yaxis: {
        title: { text: (this.nameB || 'Map 2 (Right)') + (stats.composition_adjusted ? ' (residual)' : ''), font: { size: 10 } },
        automargin: true,
        tickfont: { size: 9 }
      }
    };

    Plotly.purge(container);
    // The plot is sized from its box at draw time, which is before the drawer has finished opening
    // (the box is wider then) and does not change with window resizes that only narrow the drawer:
    // redraw to the box whenever it changes size, so the plot never overflows (and gets clipped).
    this.scatterResizeObserver?.disconnect();
    if (typeof ResizeObserver !== 'undefined') {
      this.scatterResizeObserver = new ResizeObserver(() => {
        if (container.offsetWidth > 0) Plotly.Plots.resize(container);
      });
      this.scatterResizeObserver.observe(container);
    }
    Plotly.newPlot(container, data, layout, {
      responsive: true,
      displayModeBar: false
    }).then(() => {
      (container as any).on('plotly_hover', (eventData: any) => {
        const cd = eventData?.points?.[0]?.customdata;
        if (cd !== undefined && cd !== null && cd !== '') this.cellHovered.emit(String(cd));
      });
      (container as any).on('plotly_unhover', () => this.cellHovered.emit(null));
      (container as any).on('plotly_click', (eventData: any) => {
        if (eventData && eventData.points && eventData.points.length > 0) {
          const pt = eventData.points[0];
          if (pt.customdata) {
            this.cellSelected.emit(String(pt.customdata));
          }
        }
      });
    });
  }

  /** The one place the featureA(u)/featureB(v) -> color blend is defined -- both the mini-map and
   * the legend canvas call this, so the legend is guaranteed to actually match what the map shows
   * instead of being a separately hand-picked gradient that can drift out of sync with it (the
   * previous static CSS gradient swatch was a blue->magenta look that didn't match this formula's
   * actual corners at all: (0,0)=green, (1,1)=white, (0,1)=red, (1,0)=blue). u and v are each
   * featureA/featureB normalized to [0,1]; green marks how close the two are to each other. */
  private bivariateColor(u: number, v: number): string {
    const r = Math.round(255 * v);
    const g = Math.round(255 * Math.max(0, 1 - Math.abs(u - v)));
    const b = Math.round(255 * u);
    return `rgb(${r},${g},${b})`;
  }

  private renderBivariateVisuals(): void {
    this.renderBivariateMap();
    this.renderBivariateLegend();
  }

  /** Renders the hexagon geometry from `features` (the main map's own shapes -- this drawer has
   * no map of its own) colored by a 2D blend of featureA (x) / featureB (y) instead of a single
   * property. Uses `bivariate_coords`, which the same /spatial_correlation_pair fetch behind the
   * scatterplot already returns for every cell (not just the <=2000-point scatter sample), so this
   * needs no separate network request. Static/non-interactive for now -- no click-to-select, no
   * tab-jump wiring, matching the real maps' interactions. */
  private renderBivariateMap(): void {
    const container = this.bivariateMapContainer?.nativeElement;
    const coords = this.scatterData?.bivariate_coords;
    if (!container || !coords?.cell_ids?.length || !this.features?.length) return;

    const pointsMap = new Map<string, { x: number; y: number }>();
    for (let i = 0; i < coords.cell_ids.length; i++) {
      pointsMap.set(String(coords.cell_ids[i]), { x: coords.x[i], y: coords.y[i] });
    }
    const allX: number[] = coords.x;
    const allY: number[] = coords.y;
    // d3.extent, not Math.min(...all): spreading every cell as call arguments throws on big datasets.
    const [minX, maxX] = d3.extent(allX) as [number, number];
    const [minY, maxY] = d3.extent(allY) as [number, number];

    const width = container.clientWidth || 300;
    const padding = 8;
    // Height follows the tissue's own aspect ratio (clamped) instead of a fixed square, so a wide
    // or narrow section fills the box rather than sitting small in a lot of white.
    const collection = { type: 'FeatureCollection', features: this.features } as any;
    const [[bx0, by0], [bx1, by1]] = d3.geoPath(d3.geoIdentity()).bounds(collection);
    const aspect = bx1 > bx0 ? (by1 - by0) / (bx1 - bx0) : 1;
    const height = Math.round(width * Math.min(1, Math.max(0.55, aspect)));

    d3.select(container).selectAll('svg').remove();
    const svg = d3.select(container)
      .append('svg')
      .attr('width', width)
      .attr('height', height)
      .attr('viewBox', `0 0 ${width} ${height}`);

    const projection = d3.geoIdentity().fitExtent(
      [[padding, padding], [width - padding, height - padding]],
      collection,
    );
    const pathGenerator = d3.geoPath<CellFeature>().projection(projection);

    svg.selectAll('path')
      .data(this.features, (d: any) => d.properties.barcode)
      .join('path')
      .attr('d', (d) => pathGenerator(d) || '')
      .attr('fill', (d) => {
        const cellId = String(d.properties?.barcode ?? d.id ?? '');
        const pt = pointsMap.get(cellId);
        if (!pt) return '#ccc';
        const u = maxX > minX ? (pt.x - minX) / (maxX - minX) : 0.5;
        const v = maxY > minY ? (pt.y - minY) / (maxY - minY) : 0.5;
        return this.bivariateColor(u, v);
      })
      .style('stroke', 'none')
      .style('opacity', 0.9);
  }

  /** Draws the actual 2D blend as a pixel grid (bivariateColor isn't a simple 2-stop gradient --
   * the green channel depends on |u-v|, so no CSS linear-gradient can represent it correctly) so
   * the legend always matches renderBivariateMap exactly, corner for corner. */
  private renderBivariateLegend(): void {
    const canvas = this.bivariateLegendCanvas?.nativeElement;
    if (!canvas) return;
    const size = 64;
    canvas.width = size;
    canvas.height = size;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const image = ctx.createImageData(size, size);
    for (let row = 0; row < size; row++) {
      // Canvas y grows downward; v (featureB) should read bottom-to-top like the axis label does.
      const v = 1 - row / (size - 1);
      for (let col = 0; col < size; col++) {
        const u = col / (size - 1);
        const [r, g, b] = this.bivariateColor(u, v)
          .replace(/^rgb\(|\)$/g, '')
          .split(',')
          .map(Number);
        const idx = (row * size + col) * 4;
        image.data[idx] = r;
        image.data[idx + 1] = g;
        image.data[idx + 2] = b;
        image.data[idx + 3] = 255;
      }
    }
    ctx.putImageData(image, 0, 0);
  }
}

