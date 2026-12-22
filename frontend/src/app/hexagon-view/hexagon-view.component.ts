import { ChangeDetectorRef, Component, ElementRef, EventEmitter, Input, NgZone, OnChanges, OnDestroy, Output, SimpleChanges, ViewChild } from '@angular/core';
import { CommonModule } from '@angular/common';
import { FormsModule } from '@angular/forms';
import { Observable } from 'rxjs';
import * as d3 from 'd3';
import { MatButtonModule } from '@angular/material/button';
import { MatIconModule } from '@angular/material/icon';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import { MatFormField, MatHint, MatLabel, MatSuffix } from '@angular/material/form-field';
import { MatOptgroup, MatOption } from '@angular/material/autocomplete';
import { MatSelect } from '@angular/material/select';
import { MatTooltipModule } from '@angular/material/tooltip';
import { DragDropModule } from '@angular/cdk/drag-drop';
import { TranslatePipe } from '../translate.pipe';
import { Dataset } from '../datasets.service';
import { CellFeature } from './cell-feature.types';
import { BinColorer, HEAT_BIN_SCREEN_R, HEAT_MIN_CELLS_PER_BIN, HeatBin, computeHeatBins, heatBinPath } from './heatmap-bins';
import { BoundaryEdge, BoundaryLoop, DrawnShape, SpotLayout, SpotLayoutKind, SpotShape, drawnShape, distToLatticeUnion, distToSegment, latticeBoundaryEdges, latticeBoundaryLoops, loopRingPath, makeSpotPathGenerator, measureSpotLayout, outlineGeometry, spotCenter, typicalSpotDiameter } from './spot-geometry';
import { padjToNegLog10 } from '../padj-transform';
import { MapSize, MapSizeService } from './map-size.service';
import { Subscription } from 'rxjs';

export interface HexHoverInfo {
  barcode: string;
  propertyName: string;
  value: string;
  cluster?: string | number;
  /** Heatmap bin under the pointer: how many cells it aggregates, and e.g. the majority share. */
  binCells?: number;
  binDetail?: string;
}

export interface LegendCategoryItem {
  label: string;
  color: string;
}

export interface MapLegendInfo {
  title: string;
  type: 'continuous' | 'categorical' | 'bivariate';
  minText?: string;
  maxText?: string;
  gradientStops?: string;
  items?: LegendCategoryItem[];
  bivariateInfo?: {
    labelA: string;
    labelB: string;
    colorA: string;
    colorB: string;
  };
}

export interface HexagonRenderContext {
  features: CellFeature[];
  isXenium: boolean;
  fullFeatures: CellFeature[];
  selectedView: string;
  legendType: 'categorical' | 'continuous';
  /**
   * Pre-existing behavior being preserved, not introduced here: categorical/ordinal fills always
   * use the *main* view's color scale, even when rendering the compare instance — only the
   * continuous scale is correctly per-instance. Pass the main view's colorScale for both
   * instances to match current app behavior exactly; flagged to the user as a latent bug worth
   * a follow-up fix, not fixed silently as part of this structural extraction.
   */
  colorScale: d3.ScaleOrdinal<string, string>;
  continuousColorScale: (t: number) => string;
  leidenClusterAnnotations: Record<string, any> | undefined;
  leidenCentralityProps: string[];
  /**
   * Compare mode's "same scale" option: the other map's (full) features. When set, this map uses
   * the smaller of the two fitted scales, so one data unit (micron) is the same on-screen size in
   * both maps and two sections can be compared by size and shape; each map is still centered on
   * its own section. Null/absent: fit this map's own extent (the default).
   */
  sharedScaleFeatures?: CellFeature[] | null;
  /** Circles (real spot/cell size) or the layout's tile: hexagons (hexagonal lattice), rectangles (square / rectangular
   * grid) or a binned heatmap (single cells); see spot-geometry.ts. */
  spotShape: SpotShape;
  /** Data units per micron (Xenium / MERFISH type): the geojson coordinates are the original um coordinates times this
   * (meta.coordinate_scale; 0.5 for the pipeline's geojson). Used for the scale bar and for cell-area circle radii. */
  coordScale?: number;
}

/**
 * Owns one side (main or compare) of the hexagon map: the D3 SVG/rendering, cluster-outline
 * highlighting, and (main-view only) the Xenium performance downsampling + magnifier detail
 * window. Extracted from HexagonPlotComponent, which used to hand-duplicate all of this for
 * main vs. compare via `compare ? x : y` ternaries throughout.
 *
 * Render-time data (features, color scales, selected view, etc.) is passed as explicit method
 * parameters rather than read from @Input()-bound fields, because the parent calls these methods
 * imperatively via @ViewChild right after mutating its own state, in the same synchronous tick —
 * before Angular's own change-detection pass would have refreshed an @Input() binding.
 */
@Component({
  selector: 'app-hexagon-view',
  standalone: true,
  imports: [
    CommonModule, FormsModule, MatButtonModule, MatIconModule, MatProgressSpinnerModule,
    MatFormField, MatHint, MatLabel, MatSuffix, MatOptgroup, MatOption, MatSelect, MatTooltipModule, DragDropModule, TranslatePipe,
  ],
  templateUrl: './hexagon-view.component.html',
  styleUrls: ['./hexagon-view.component.scss'],
})
export class HexagonViewComponent implements OnChanges, OnDestroy {
  @Input() isCompare = false;
  /** This instance's own currently-selected cell, for the mouseLeave highlight-suppression check. */
  @Input() selectedCell: CellFeature | null = null;
  @Input() selectedView = '';
  /** Map is coloured by -log10(padj): the hover tooltip shows that transform, not the raw padj. */
  @Input() padjTransform = false;
  @Input() legendInfo: MapLegendInfo | null = null;
  public isLegendCollapsed = false;
  /**
   * True once the user has dragged the legend's native resize corner. The categorical list has a
   * default `max-height` so a 65-category legend does not cover the map on first render, but that
   * cap also clamps the scroll viewport — so resizing the panel taller used to leave the list
   * clipped at its default height with blank space below. This flag adds `.user-resized`, which
   * drops the cap.
   *
   * CSS alone cannot express this: a stylesheet `max-height` always clamps an inline `height`, and
   * the inline height is exactly what `resize: both` writes. So we detect that written height.
   */
  public isLegendUserResized = false;
  private legendResizeObserver?: ResizeObserver;

  /**
   * Setter rather than a plain @ViewChild because the legend sits behind `*ngIf="legendInfo"`, so
   * the element is created and destroyed as views change and a one-shot AfterViewInit read would
   * miss it.
   */
  @ViewChild('legendOverlay')
  set legendOverlay(ref: ElementRef<HTMLElement> | undefined) {
    this.legendResizeObserver?.disconnect();
    this.legendResizeObserver = undefined;
    const el = ref?.nativeElement;
    if (!el || typeof ResizeObserver === 'undefined') {
      return;
    }
    // Any inline height on this element can only have come from the native resize handle —
    // nothing in the template or this class sets one, and `.collapsed`'s `height: auto` is a
    // stylesheet rule, not an inline style.
    this.legendResizeObserver = new ResizeObserver(() => {
      if (!this.isLegendUserResized && el.style.height) {
        this.isLegendUserResized = true;
      }
    });
    this.legendResizeObserver.observe(el);
  }
  /** The outline legend is resizable like the colour legend (same rule: an inline height can only come from the resize handle). */
  public isOutlineLegendUserResized = false;
  private outlineLegendResizeObserver?: ResizeObserver;

  @ViewChild('outlineLegendOverlay')
  set outlineLegendOverlay(ref: ElementRef<HTMLElement> | undefined) {
    this.outlineLegendResizeObserver?.disconnect();
    this.outlineLegendResizeObserver = undefined;
    const el = ref?.nativeElement;
    if (!el) {
      this.isOutlineLegendUserResized = false;
      return;
    }
    // Start in the top right corner, but anchored by its LEFT edge: the native resize handle is at the bottom right, so with a
    // right-anchored box dragging the handle would move the left edge instead of the right one.
    requestAnimationFrame(() => {
      const w = (el.offsetParent as HTMLElement | null)?.clientWidth ?? 0;
      if (w > 0 && !el.style.left) {
        el.style.left = `${Math.max(14, w - el.offsetWidth - 14)}px`;
        el.style.right = 'auto';
      }
    });
    if (typeof ResizeObserver === 'undefined') return;
    this.outlineLegendResizeObserver = new ResizeObserver(() => {
      if (!this.isOutlineLegendUserResized && el.style.height) {
        this.isOutlineLegendUserResized = true;
      }
    });
    this.outlineLegendResizeObserver.observe(el);
  }
  /** The active cluster value for whichever categorical property is currently colored-by — a
   * Leiden cluster id, or any other categorical property's raw value. */
  public activeClusterValue: string | number | null = null;
  public hoveredHexInfo: HexHoverInfo | null = null;
  public hoverTooltipPos = { x: 0, y: 0 };
  /**
   * Whether the currently-active view should drive cluster-highlight behavior (click/hover
   * outlining a whole group of same-valued cells) — true for 'leiden' and any other categorical
   * property. Kept in sync two ways: via ngOnChanges (Angular-CD-driven, both @Input()s update
   * together so it's timing-safe there) and via setCurrentView's second param (the imperative
   * @ViewChild path, called ahead of Angular's own change detection — see the class doc above
   * for why render-time state is passed explicitly rather than read from @Input() in that path).
   */
  private isActiveViewCategorical = false;

  public toggleLegendCollapse(event?: MouseEvent): void {
    if (event) {
      event.stopPropagation();
    }
    this.isLegendCollapsed = !this.isLegendCollapsed;
  }

  // ======= Toolbar (color-by / dataset selectors) =======
  @Input() isInitializing = false;
  @Input() isLoadingMap = false;
  @Input() compareMode = false;
  @Input() currentDataSetSupportsCompare = true;
  @Input() isLiveDrawerOpen = false;
  @Input() groupedProperties: { key: string; value: string[] }[] | null = null;
  @Input() selectedDataset: Dataset | null = null;
  @Input() builtinDatasets$!: Observable<Dataset[]>;
  @Input() uploadedDatasets$!: Observable<Dataset[]>;
  @Input() tangramDatasets$!: Observable<Dataset[]>;
  /** Bound once in the parent (`propertyAvailable.bind(this)`) and shared by both instances;
   * each instance supplies its own isCompare when calling it — see isPropertyAvailable below. */
  @Input() propertyAvailableFn!: (prop: string, isCompare: boolean) => boolean;
  /** Categorical properties offered by the "Outline by" selector. */
  @Input() outlineProperties: string[] = [];
  /** Category -> colour of a property (the colours the map uses for it), for the outlines. */
  @Input() outlineColorsFn: ((prop: string) => Record<string, string>) | null = null;

  @Output() selectedViewChange = new EventEmitter<string>();
  @Output() colorByChanged = new EventEmitter<void>();
  @Output() selectedDatasetChange = new EventEmitter<Dataset | null>();
  @Output() datasetChanged = new EventEmitter<Dataset | null>();
  @Output() tangramDatasetSelected = new EventEmitter<Dataset>();
  @Output() viewTutorialClicked = new EventEmitter<void>();
  @Output() datasetTutorialClicked = new EventEmitter<void>();
  @Output() compareModeToggled = new EventEmitter<void>();
  @Output() liveDrawerToggled = new EventEmitter<void>();

  public isPropertyAvailable(prop: string): boolean {
    return this.propertyAvailableFn(prop, this.isCompare);
  }

  @Output() cellClicked = new EventEmitter<{ event: MouseEvent; cell: CellFeature }>();
  @Output() clusterClicked = new EventEmitter<{ cell: CellFeature; clusterId: number }>();
  /** Emits the raw category value (matching the legend item's label) when a categorical legend
   * entry is clicked, so the parent can select a representative cell as if it had been clicked
   * directly on the map. */
  @Output() legendCategoryClicked = new EventEmitter<string>();

  @ViewChild('hexbinContainer', { static: true }) private hexbinContainerRef!: ElementRef<HTMLDivElement>;

  /** Behind *ngIf="legendInfo.type === 'bivariate'", so this is undefined until that becomes
   * true -- renderBivariateLegendCanvas() below is always called after a setTimeout(0) to give
   * Angular a tick to create it first. */
  @ViewChild('bivariateLegendCanvas') private bivariateLegendCanvasRef?: ElementRef<HTMLCanvasElement>;

  /** Public: read by the parent's updateHexColors/getViewVariablesToUpdate via @ViewChild until
   * those are migrated too (they're deeply tied to cross-cutting concerns staying in the parent
   * for now — see the refactor plan). */
  public svg!: d3.Selection<SVGSVGElement, any, any, any>;
  public g!: d3.Selection<SVGGElement, any, any, any>;
  public baseLayer!: d3.Selection<SVGGElement, null, any, any>;
  public detailLayer!: d3.Selection<SVGGElement, null, any, any>;
  /**
   * Magnified cells, inside detailLayer. The magnifier transform goes on this inner group, not on
   * detailLayer: a clip-path is resolved in the user space of the element it is set on, so with
   * the transform on detailLayer the clip rectangle was scaled/shifted along with the cells --
   * cells spilled outside the frame and the white backdrop covered the whole map.
   */
  private detailContent!: d3.Selection<SVGGElement, null, any, any>;
  public currentPathGenerator: ((d: CellFeature) => string) | null = null;
  /** Layout of the rendered dataset (null before the first render); the parent labels the shape toggle by it. */
  public layoutKind: SpotLayoutKind | null = null;
  private currentLayout: SpotLayout | null = null;
  private currentDrawnShape: DrawnShape = 'circle';
  /** Binned heatmap (single-cell maps, tile option): a sibling of the zoomed group, above the cells, same transform. */
  private heatLayer?: d3.Selection<SVGGElement, any, any, any>;
  /** True while the bins are on screen (false: zoomed in to the cells, or heatmap off). */
  public heatmapActive = false;
  private binColorer: BinColorer | null = null;
  private heatTimer: ReturnType<typeof setTimeout> | null = null;

  // ======= Outline by (group outlines) =======
  /** Outlines of the unselected categories: below the spots, so their fills and frames are drawn over it. */
  private outlineRoot?: d3.Selection<SVGGElement, number, any, any>;
  /** The selected category's thicker outline: above the spots (it reaches over them), with copies of their frames on top. */
  private outlineTop?: d3.Selection<SVGGElement, number, any, any>;
  /** Property whose categories are outlined ('' = none). */
  public outlineBy = '';
  /** outlineProperties without the ontology-id twins of a label column (cell_type_ontology_term_id next to cell_type). */
  public outlineOptions: string[] = [];
  /** Why nothing is drawn for the chosen property (shown under the selector), '' when fine. */
  public outlineWarning = '';
  private static readonly MAX_OUTLINE_CATEGORIES = 60;
  private static readonly EMPTY_CATEGORY = /^(|nan|none|null|undefined)$/i;

  /** Category whose outline is selected (drawn bolder, reaching inward), null = none. */
  public selectedOutline: string | null = null;
  /** Second legend: the colour of each outlined category (shown while "Outline by" draws lines). */
  public outlineLegend: { items: { label: string; color: string }[] } | null = null;
  public isOutlineLegendCollapsed = false;
  /** What the pointer tests against, set by drawOutlines(): projected spot centres per category and the ring geometry. */
  private outlineHit: {
    groups: Map<string, [number, number][]>;
    pitchPx: number; latticeAngle: number;
    /** Ring thickness of an unselected category and how far the selected ring reaches into the group, in map units, both inward
     * from the cell boundary: the geometric values (half the white space between spots, 0.3 pitch) or, zoomed out, more (see renderOutlineRings). */
    gap: number; reachIn: number;
    /** The geometric values, and the largest sensible thickness (0.45 pitch). */
    baseGap: number; baseReach: number; maxReach: number;
    /** Boundary segments per category (to measure depth for points inside a group), and the colours and property to draw them with. */
    edges: Map<string, BoundaryEdge[]>;
    /** Closed boundary loops per category, and the ring paths currently drawn for them (their `d` is updated while zooming). */
    loops: Map<string, BoundaryLoop[]>;
    ringEls: Map<string, d3.Selection<SVGPathElement, unknown, any, any>[]>;
    colors: Record<string, string>; prop: string;
    /** Whether the rings are currently wider than the white space, i.e. drawn above the spots. */
    overSpots: boolean;
  } | null = null;
  /** Narrowest an outline is drawn, in screen px: zoomed out it keeps this width (like the spot frames, which also keep their
   * pixel width), zoomed in it grows with the map up to its geometric width. */
  private static readonly OUTLINE_MIN_PX = 2.2;

  /** Category whose outline line is under the pointer (drawn thicker, with a tooltip), null = none. */
  public hoveredOutline: string | null = null;
  public hoveredOutlineInfo: { value: string } | null = null;

  public onOutlineByChange(prop: string): void {
    this.outlineBy = prop || '';
    this.selectedOutline = null;
    this.hoveredOutline = null;
    this.hoveredOutlineInfo = null;
    this.drawOutlines();
  }

  /**
   * Outlines every group (category) of `outlineBy` with a ring along the boundary of the union of its lattice cells (one ring
   * per connected part and per hole). The lattice cell boundary is the middle of the white space between two spots, so an
   * unselected ring fills the group's own (inner) half of that space (from the boundary in to where the group's own spots
   * begin, outlineGeometry().gap). The selected category's ring (selectedOutline) keeps that inner edge and grows OUTWARD, over
   * the neighbouring white space, to a total width of outlineGeometry().reachIn. Stacking is the same at every zoom: spots,
   * then all rings (the selected / hovered one last), then copies of the spot frames on top. Rings are plain polygons (loopRingPath): no seams between cells.
   * Needs a regular hexagonal spot lattice (Visium-type); other layouts get a note instead.
   */
  public drawOutlines(): void {
    const root = this.outlineRoot;
    const top = this.outlineTop;
    this.outlineHit = null;
    this.outlineLegend = null;
    this.cdr.markForCheck();
    if (!root || !top) return;
    root.selectAll('*').remove();
    top.selectAll('*').remove();
    this.outlineWarning = '';
    const ctx = this.lastRenderCtx;
    const proj = this.currentProjection;
    const prop = this.outlineBy;
    if (!prop || !ctx || !proj) return;
    if (ctx.isXenium) { this.outlineWarning = 'Outlines are not available for single-cell imaging maps.'; return; }
    const layout = measureSpotLayout(ctx.features, ctx.coordScale ?? 1);
    if (layout.kind !== 'hex-lattice') { this.outlineWarning = 'Outlines need a regular hexagonal spot lattice (Visium-type data).'; return; }

    const groups = new Map<string, CellFeature[]>();
    for (const f of ctx.features) {
      const v = (f.properties as any)?.[prop];
      if (v === undefined || v === null) continue;
      const key = String(v);
      if (HexagonViewComponent.EMPTY_CATEGORY.test(key.trim())) continue;
      let arr = groups.get(key);
      if (!arr) groups.set(key, (arr = []));
      arr.push(f);
    }
    if (groups.size > HexagonViewComponent.MAX_OUTLINE_CATEGORIES) {
      this.outlineWarning = `"${prop}" has ${groups.size} categories; outlines are drawn for at most ${HexagonViewComponent.MAX_OUTLINE_CATEGORIES}.`;
      return;
    }
    if (this.selectedOutline !== null && !groups.has(this.selectedOutline)) this.selectedOutline = null;
    if (this.hoveredOutline !== null && !groups.has(this.hoveredOutline)) { this.hoveredOutline = null; this.hoveredOutlineInfo = null; }

    const k = proj.scale();
    const project = (p: [number, number]) => proj(p) as [number, number] | null;
    const { gap, reachIn } = outlineGeometry(drawnShape(ctx.spotShape, layout.kind), layout, k);
    const pitchPx = layout.pitch * k;
    const colors = this.outlineColorsFn?.(prop) ?? {};

    const hitGroups = new Map<string, [number, number][]>();
    const edgesByCat = new Map<string, BoundaryEdge[]>();
    const loopsByCat = new Map<string, BoundaryLoop[]>();
    for (const [cat, cells] of groups) {
      const cs: [number, number][] = [];
      for (const c of cells) {
        const ctr = spotCenter(c);
        const p = ctr ? project(ctr) : null;
        if (p) cs.push(p);
      }
      hitGroups.set(cat, cs);
      const edges = latticeBoundaryEdges(cs, pitchPx, layout.latticeAngle);
      edgesByCat.set(cat, edges);
      loopsByCat.set(cat, latticeBoundaryLoops(edges, pitchPx));
    }
    this.outlineHit = {
      groups: hitGroups, pitchPx, latticeAngle: layout.latticeAngle, gap, reachIn,
      baseGap: gap, baseReach: reachIn, maxReach: 0.45 * pitchPx, edges: edgesByCat, loops: loopsByCat, ringEls: new Map(), colors, prop, overSpots: false,
    };
    const order = Object.keys(colors).filter((c) => groups.has(c));
    for (const c of groups.keys()) if (!order.includes(c)) order.push(c);
    this.outlineLegend = { items: order.map((label) => ({ label, color: colors[label] ?? '#222' })) };
    this.cdr.markForCheck();
    this.renderOutlineRings();
  }

  /** Screen px per map unit at the current zoom (the viewBox scale times the zoom factor). */
  private outlinePxPerUnit(): number {
    const ctm = this.svg?.node()?.getScreenCTM();
    return (ctm ? ctm.a : 1) * this.currentTransform.k;
  }

  /**
   * Draws the rings from the cached boundaries (outlineHit). Widths: the geometric ones (half the white space between spots;
   * 0.3 pitch for the selected ring), but never narrower than OUTLINE_MIN_PX on screen -- when zoomed out the lines keep their
   * pixel width like the spot frames do. All rings are drawn above the spots with copies of the spot frames on top, whatever the
   * zoom, so zooming never changes the stacking order (a ring wider than the white space covers the edge of its own spots).
   */
  private renderOutlineRings(): void {
    const root = this.outlineRoot;
    const top = this.outlineTop;
    const hit = this.outlineHit;
    if (!root || !top || !hit) return;
    root.selectAll('*').remove();
    top.selectAll('*').remove();
    const minUnits = HexagonViewComponent.OUTLINE_MIN_PX / Math.max(this.outlinePxPerUnit(), 1e-6);
    const gap = Math.min(Math.max(hit.baseGap, minUnits), hit.maxReach);
    const reachIn = Math.min(Math.max(hit.baseReach, 2.2 * gap), hit.maxReach);
    const overSpots = gap > hit.baseGap * 1.001;
    // Where two groups meet, their rings share the cell boundary. Spot centres are rounded, so the two boundaries differ by a
    // fraction of a pixel and anti-aliasing leaves a hairline of background between the rings: let every ring reach a hair
    // across the boundary (0.4% of a pitch, the size of the rounding, plus a quarter of a screen pixel) so they overlap instead.
    const overlap = 0.004 * hit.pitchPx + 0.25 / Math.max(this.outlinePxPerUnit(), 1e-6);
    hit.gap = gap; hit.reachIn = reachIn; hit.overSpots = overSpots;

    hit.ringEls = new Map();
    // Paint order inside a layer: ordinary rings first, then the hovered one, the selected one last, so a selected outline
    // always lies on top of every other (when zoomed out all rings share the upper layer and the data order would decide).
    const rank = (c: string): number => (c === this.selectedOutline ? 2 : c === this.hoveredOutline ? 1 : 0);
    const ordered = [...hit.loops].sort((a, b) => rank(a[0]) - rank(b[0]));
    for (const [cat, loops] of ordered) {
      const selected = cat === this.selectedOutline;
      const layer = top.append('g')
        .attr('class', selected ? 'outline-category selected' : 'outline-category').attr('data-category', cat);
      const colour = hit.colors[cat] ?? '#222';
      const [out, inn] = this.outlineOffsets(cat, gap, reachIn, overlap);
      hit.ringEls.set(cat, loops.map((loop) => layer.append('path').attr('d', loopRingPath(loop, out, inn))
        .attr('fill', colour).attr('fill-rule', 'evenodd').attr('stroke', 'none') as d3.Selection<SVGPathElement, unknown, any, any>));
    }
    this.refreshOutlineFrames();
  }

  private outlineFramesPending = false;
  /**
   * A ring that covers part of its own spots (selected / hovered rings, or all rings when wider than the white space) lies above
   * them, so copies of the spots' frames are laid over it. The copies are snapshots: they are rebuilt whenever a spot frame
   * changes (cluster / cell selection, hover, preview), once per animation frame.
   */
  private refreshOutlineFrames(): void {
    const hit = this.outlineHit;
    if (!hit || !this.outlineTop || this.outlineFramesPending) return;
    this.outlineFramesPending = true;
    requestAnimationFrame(() => {
      this.outlineFramesPending = false;
      const h = this.outlineHit;
      const top = this.outlineTop;
      if (!h || !top) return;
      top.selectAll('g.outline-frames').remove();
      const emphCats = new Set<string>();
      h.edges.forEach((_e, c) => emphCats.add(c)); // all outlines: the stacking is the same at every zoom
      if (this.selectedOutline !== null) emphCats.add(this.selectedOutline);
      if (this.hoveredOutline !== null) emphCats.add(this.hoveredOutline);
      const prop = h.prop;
      if (!emphCats.size || !this.g) return;
      const frames = top.append('g').attr('class', 'outline-frames');
      this.g.selectAll<SVGPathElement, CellFeature>('path').each(function (d) {
        if (!d || !emphCats.has(String((d.properties as any)?.[prop]))) return;
        const stroke = this.getAttribute('stroke');
        if (!stroke || stroke === 'none' || stroke === 'transparent') return;
        frames.append('path').attr('d', this.getAttribute('d')).attr('fill', 'none').attr('stroke', stroke)
          .attr('stroke-width', this.getAttribute('stroke-width')).attr('vector-effect', 'non-scaling-stroke');
      });
    });
  }

  /** Ring thickness of a category: the selected one is widest, a hovered one about twice an ordinary one. */
  private outlineDepth(cat: string, gap: number, reachIn: number): number {
    if (cat === this.selectedOutline) return reachIn;
    if (cat === this.hoveredOutline) return Math.min(reachIn, 2.2 * gap);
    return gap;
  }

  /** [outward, inward] offsets from the group's boundary: the inner edge is always the ordinary ring's (`gap` inside the
   * boundary); a selected / hovered ring is thicker by growing outward, plus the hair of overlap with the neighbouring ring. */
  private outlineOffsets(cat: string, gap: number, reachIn: number, overlap: number): [number, number] {
    return [Math.max(this.outlineDepth(cat, gap, reachIn) - gap, 0) + overlap, gap];
  }

  private outlineZoomPending = false;
  /**
   * While zooming: keep the rings' width on screen in step with the zoom (they keep OUTLINE_MIN_PX when zoomed out, like the spot
   * frames that have a fixed pixel width). Done on every zoom frame by rewriting the ring paths from the cached loops; only when
   * the rings change sides of the spots (below <-> above) are they rebuilt.
   */
  private scheduleOutlineRefresh(): void {
    if (!this.outlineHit || this.outlineZoomPending) return;
    this.outlineZoomPending = true;
    requestAnimationFrame(() => {
      this.outlineZoomPending = false;
      const hit = this.outlineHit;
      if (!hit) return;
      const px = Math.max(this.outlinePxPerUnit(), 1e-6);
      const gap = Math.min(Math.max(hit.baseGap, HexagonViewComponent.OUTLINE_MIN_PX / px), hit.maxReach);
      const reachIn = Math.min(Math.max(hit.baseReach, 2.2 * gap), hit.maxReach);
      const overlap = 0.004 * hit.pitchPx + 0.25 / px;
      hit.gap = gap; hit.reachIn = reachIn;
      for (const [cat, loops] of hit.loops) {
        const [out, inn] = this.outlineOffsets(cat, gap, reachIn, overlap);
        hit.ringEls.get(cat)?.forEach((el, i) => el.attr('d', loopRingPath(loops[i], out, inn)));
      }
    });
  }

  /** Category whose outline line lies under the pointer, or null. Only the line (plus a couple of px of slack) counts. */
  private outlineCategoryAt(event: MouseEvent): string | null {
    const hit = this.outlineHit;
    const svgNode = this.svg?.node();
    if (!hit || !svgNode || !this.outlineBy) return null;
    const [sx, sy] = d3.pointer(event, svgNode);
    const [x, y] = this.currentTransform.invert([sx, sy]);
    // Slack of half a screen pixel around the visible line. The line is never allowed to claim the middle of a spot (more than
    // 60% of the way in from the group's boundary to the spot's centre): at low zoom the line (min. 2.2 px) plus any slack
    // would otherwise cover a whole 6 px spot, and a click on the spot would select the outline instead of the cell / cluster.
    const tol = 0.5 / this.currentTransform.k;
    const maxDepth = 0.3 * hit.pitchPx;
    let best: string | null = null;
    let bestScore = Infinity;
    for (const [cat, centres] of hit.groups) {
      // The ring lies from `gap` inside the boundary outward to (reachIn - gap) beyond it when selected, else to the boundary.
      const outExt = cat === this.selectedOutline ? Math.min(Math.max(hit.reachIn - hit.gap, 0), maxDepth) : 0;
      const dist = distToLatticeUnion(x, y, centres, hit.pitchPx, hit.latticeAngle, tol + outExt);
      if (dist === Infinity) continue;
      let signed = dist; // distance outward from the group's boundary; negative inside it
      if (dist === 0) {
        let depth = Infinity;
        for (const e of hit.edges.get(cat) ?? []) depth = Math.min(depth, distToSegment(x, y, e[0], e[1], e[2], e[3]));
        signed = -depth;
      }
      const inLimit = Math.min(hit.gap + tol, maxDepth);
      const outLimit = outExt + tol;
      const score: number | null = signed >= -inLimit && signed <= outLimit ? Math.abs(signed - (outLimit - inLimit) / 2) : null;
      if (score !== null && score < bestScore) { bestScore = score; best = cat; }
    }
    return best;
  }

  /** Capture-phase click on the map: a click on an outline line selects it (second click deselects) and does not
   * reach the spot underneath; a click on the empty map clears the selection; a click on a spot keeps it. */
  /** True when the event's target is a spot (hexagon / circle) of the map. */
  private isSpotTarget(event: MouseEvent): boolean {
    const t = event.target as (Element & { __data__?: { properties?: unknown } }) | null;
    return !!t && t.tagName?.toLowerCase() === 'path' && !!t.__data__?.properties;
  }

  private onOutlineClick(event: MouseEvent): void {
    if (!this.outlineBy) return;
    const cat = this.outlineCategoryAt(event);
    if (cat !== null) {
      event.stopPropagation();
      this.selectedOutline = this.selectedOutline === cat ? null : cat;
      this.renderOutlineRings();
      this.cdr.detectChanges(); // the legend marks the selected entry
    } else if (this.selectedOutline !== null && !this.isSpotTarget(event)) {
      // A click on the empty map clears the selection; a click on a spot (selecting a cell / cluster) leaves it alone.
      this.selectedOutline = null;
      this.renderOutlineRings();
      this.cdr.detectChanges();
    }
  }

  private outlineHoverPending = false;
  private onOutlineMove(event: MouseEvent): void {
    if (!this.outlineBy || this.outlineHoverPending) return;
    this.outlineHoverPending = true;
    requestAnimationFrame(() => {
      this.outlineHoverPending = false;
      this.setOutlineHover(this.outlineCategoryAt(event), event);
    });
  }

  /** Hover state of the outline under the pointer: pointer cursor, thicker line, tooltip with its category. */
  /** A click on an entry of the outline legend selects that outline (a second click deselects), like clicking its line on the map. */
  public onOutlineLegendClick(label: string): void {
    this.selectedOutline = this.selectedOutline === label ? null : label;
    this.renderOutlineRings();
  }

  /** Pointer over an entry of the outline legend thickens that outline on the map (no tooltip). */
  public onOutlineLegendHover(label: string | null): void {
    if (label === this.hoveredOutline) return;
    this.hoveredOutline = label;
    this.hoveredOutlineInfo = null;
    this.renderOutlineRings();
  }

  private setOutlineHover(cat: string | null, event: MouseEvent | null): void {
    if (cat !== null) this.svg?.style('cursor', 'pointer'); else this.svg?.style('cursor', null);
    if (cat !== this.hoveredOutline) {
      this.hoveredOutline = cat;
      this.hoveredOutlineInfo = cat === null ? null : { value: cat };
      this.renderOutlineRings();
    }
    if (cat !== null && event) this.updateTooltipPos(event);
    this.cdr.detectChanges();
  }

  private currentTransform = d3.zoomIdentity;

  /**
   * Outline widths are screen px (vector-effect: non-scaling-stroke, so zooming doesn't fatten
   * them) scaled down for small spots: a 1.4 px black outline on a 1.6 px Xenium dot painted the
   * whole overview black. 1 for spots >= 8 px at the fitted view; magnifier cells always use 1.
   */
  private strokeScale = 1;

  /** White halo around the selected cell's black frame: in categorical views every cluster member also has a
   * black outline, and a 3px black ring on a small spot read as just another outline. */
  private static readonly SELECTED_HALO = 'drop-shadow(0 0 1px #fff) drop-shadow(0 0 1.5px #fff)';

  private strokeWidth(node: Element, px: number): string {
    const f = node.closest('g.detail-layer') ? 1 : this.strokeScale;
    return `${Math.round(px * f * 100) / 100}px`;
  }

  /**
   * Min/max zoom scale for the map.
   *
   * The floor was previously 1, which is the *initial fitted* scale — so there was nothing below
   * the starting view to reach and zoom-out was silently impossible, while zoom-in worked. 0.35
   * gives roughly a third-size overview, enough to pull back and see a whole section in context.
   *
   * Safe to go below 1 here: the only clipped layer, `.detail-layer` (`url(#detail-clip)`), is a
   * child of the <svg> rather than of the zoomed <g>, so it is a fixed inset and is unaffected by
   * this transform.
   */
  private static readonly ZOOM_SCALE_EXTENT: [number, number] = [0.35, 40];

  // ======= Xenium detail-window state =======
  /** Per instance: clip-path ids are document-global, and with two maps on the page a shared id
   * made the compare map's magnifier clip to the main map's window. */
  private get detailClipId(): string {
    return this.isCompare ? 'detail-clip-compare' : 'detail-clip';
  }
  /** Projection of the last render, for mapping the magnifier window back to data coordinates. */
  private currentProjection: d3.GeoIdentityTransform | null = null;
  /** Planar bounds per feature array (arrays are replaced, never mutated, on a new dataset). */
  private static readonly boundsCache = new WeakMap<CellFeature[], [[number, number], [number, number]]>();
  /** Magnifier window size in map (viewBox) units; 80 was ~37 px on screen, too small to use; 200 was still small for dense Xenium sections. */
  private readonly detailSize = 300;
  private detailVisible = false;
  private detailScreenPos: { x: number; y: number } | null = null;
  private keydownHandler: ((event: KeyboardEvent) => void) | null = null;
  private lastRenderCtx: HexagonRenderContext | null = null;

  /** True for a single-cell imaging map (Xenium / MERFISH type): shows the zoom-window hint. */
  public get isImagingMap(): boolean { return !!this.lastRenderCtx?.isXenium; }
  public readonly imagingMapHint =
    'Double click for zoom window (right-click or Esc closes it). ' +
    'Scale sampling: to keep the map fast, at most ~5,000 cells are drawn, a random sample of the cells in view. ' +
    'Zoomed out you see a thin sample, zooming in adds cells until all cells in view are drawn; the zoom window draws all cells inside it. ' +
    'Tables, correlations and statistics always use all cells.';

  /**
   * The parent's current value -> color mapping (set by its updateHexColors() on every recolor).
   * Used for cells this component draws on its own after that recolor -- the Xenium magnifier's
   * cells -- so they get the same normalized continuous scale / categorical palette as the base
   * layer rather than the render-time snapshot in lastRenderCtx.
   */
  private fillAccessor: ((d: CellFeature) => string) | null = null;

  public setFillAccessor(fn: (d: CellFeature) => string): void {
    this.fillAccessor = fn;
  }

  /** Per-cell colors of the 2D bivariate overlay (selectedView 'bivariate_overlay'). Kept here so
   * every redraw of this view (zoom/shape toggle/selection/magnifier) reuses it -- the overlay used
   * to be painted onto the existing paths once, and any redraw turned the cells grey because that
   * pseudo-view has no property to read. null = not active. */
  private bivariateFill: ((d: CellFeature) => string) | null = null;

  public setBivariateFill(fn: ((d: CellFeature) => string) | null): void {
    this.bivariateFill = fn;
    if (this.heatmapActive) this.scheduleHeatmap();
  }

  /**
   * All D3 listeners (zoom, hover, click) are registered outside Angular's zone. Inside it, every
   * wheel/mousemove on the map triggered an app-wide change-detection pass, which is what made
   * panning/zooming and hovering sluggish on large datasets. Handlers that change this
   * component's own template state (the hover tooltip) call cdr.detectChanges() for a local
   * check; the click handler re-enters the zone since it drives the rest of the app.
   */
  constructor(private zone: NgZone, private cdr: ChangeDetectorRef, private mapSizeService: MapSizeService) {
    this.mapSizeSub = this.mapSizeService.size$.subscribe(s => {
      this.mapSize = s;
      this.cdr.markForCheck();
    });
  }

  // ---- Adjustable map frame --------------------------------------------------------------------------------
  /** Width and height of the map frame in px; shared with the other map (main <-> compare) through MapSizeService. */
  public mapSize: MapSize = { w: MapSizeService.DEFAULT, h: MapSizeService.DEFAULT };
  public isMapResizing = false;
  private mapSizeSub?: Subscription;
  private mapResizeStart: { x: number; y: number; size: MapSize } | null = null;

  get isMapSizeCustom(): boolean { return this.mapSize.w !== MapSizeService.DEFAULT || this.mapSize.h !== MapSizeService.DEFAULT; }

  onMapGripDown(ev: PointerEvent): void {
    ev.preventDefault();
    ev.stopPropagation();
    (ev.target as HTMLElement).setPointerCapture?.(ev.pointerId);
    this.mapResizeStart = { x: ev.clientX, y: ev.clientY, size: this.mapSize };
    this.isMapResizing = true;
  }

  onMapGripMove(ev: PointerEvent): void {
    if (!this.mapResizeStart) return;
    // Single map: width and height follow the drag freely; with Shift held the frame keeps its proportions (scaled by
    // the average of the two drags). With both maps shown their height is fixed by the window (half each), so only the
    // width can change: follow the horizontal drag.
    const { size } = this.mapResizeStart;
    const dx = ev.clientX - this.mapResizeStart.x;
    const dy = ev.clientY - this.mapResizeStart.y;
    if (this.compareMode) {
      this.mapSizeService.set({ w: size.w + dx, h: size.h });
    } else if (ev.shiftKey) {
      const f = 1 + ((dx / size.w) + (dy / size.h)) / 2;
      this.mapSizeService.set({ w: size.w * f, h: size.h * f });
    } else {
      this.mapSizeService.set({ w: size.w + dx, h: size.h + dy });
    }
  }

  onMapGripUp(ev: PointerEvent): void {
    (ev.target as HTMLElement).releasePointerCapture?.(ev.pointerId);
    this.mapResizeStart = null;
    this.isMapResizing = false;
  }

  /** Keyboard access: Left/Right change the width, Up/Down the height, by 40 px; Home restores the default. */
  onMapGripKey(ev: KeyboardEvent): void {
    const dw = ev.key === 'ArrowRight' ? 40 : ev.key === 'ArrowLeft' ? -40 : 0;
    const dh = this.compareMode ? 0 : ev.key === 'ArrowDown' ? 40 : ev.key === 'ArrowUp' ? -40 : 0;
    if (dw || dh) { ev.preventDefault(); this.mapSizeService.set({ w: this.mapSize.w + dw, h: this.mapSize.h + dh }); }
    else if (ev.key === 'Home') { ev.preventDefault(); this.mapSizeService.reset(); }
  }

  resetMapSize(): void { this.mapSizeService.reset(); }

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['selectedView'] || changes['legendInfo']) {
      this.isActiveViewCategorical = this.legendInfo?.type === 'categorical';
      if (changes['selectedView'] && !this.isActiveViewCategorical) {
        this.activeClusterValue = null;
      }
    }
    if (changes['legendInfo'] && this.legendInfo?.type === 'bivariate') {
      // The <canvas> sits behind *ngIf="legendInfo.type === 'bivariate'" (see template), so on
      // the transition into this type it doesn't exist yet this tick -- give Angular one to
      // create it before rendering into it.
      setTimeout(() => this.renderBivariateLegendCanvas(), 0);
    }
    if (changes['selectedCell'] || changes['selectedView']) {
      const barcode = this.selectedCell?.properties?.barcode;
      if (barcode !== this.lastSelectedBarcode) this.framesHidden = false;
      this.lastSelectedBarcode = barcode;
      this.updateSelectionHighlight();
    }
    if (changes['selectedDataset'] && !changes['selectedDataset'].firstChange) {
      this.outlineBy = '';
      this.selectedOutline = null;
      this.hoveredOutline = null;
      this.hoveredOutlineInfo = null;
      this.outlineWarning = '';
    }
    if (changes['outlineProperties']) {
      this.outlineOptions = this.outlineProperties.filter((p) => !/_ontology_term_id$/.test(p));
    }
    if (changes['outlineProperties'] && this.outlineBy && !this.outlineOptions.includes(this.outlineBy)) {
      this.onOutlineByChange('');
    }
  }

  /** The main (non-compare) map; the Download menu uses it to export every cell instead of the on-screen sample. */
  public static mainInstance: HexagonViewComponent | null = null;

  /**
   * Export helper (Download menu, SVG/PNG): in a CLONE of this map's <svg>, replaces the downsampled Xenium
   * overview (about 5,000 cells) and the magnifier cells by ALL cells of the dataset, built straight from the
   * geometry/colour of the full feature list (no per-cell DOM nodes, one string per chunk). Non-Xenium maps
   * already draw every cell, so the clone is left untouched. Returns the number of cells written.
   */
  public fillCloneWithAllCells(clone: SVGSVGElement): number {
    const ctx = this.lastRenderCtx;
    const pathGenerator = this.currentPathGenerator;
    if (!ctx?.isXenium || !pathGenerator || !ctx.fullFeatures?.length) return 0;
    const base = clone.querySelector('g.base-layer');
    if (!base) return 0;
    clone.querySelectorAll('g.detail-layer path').forEach((n) => n.remove());
    const fillAccessor = this.fillAccessor;
    const fillOf = (d: CellFeature): string => {
      if (this.bivariateFill && ctx.selectedView === 'bivariate_overlay') return this.bivariateFill(d);
      if (fillAccessor) return fillAccessor(d);
      const value = ctx.leidenCentralityProps.includes(ctx.selectedView)
        ? ctx.leidenClusterAnnotations?.[String(d.properties.leiden)]?.centrality?.[ctx.selectedView]
        : d.properties?.[ctx.selectedView];
      if (ctx.legendType === 'categorical') return ctx.colorScale(String(value));
      const num = this.toNumber(value);
      return Number.isFinite(num) ? ctx.continuousColorScale(num) : '#ccc';
    };
    // Same highlight rule as updateSelectionHighlight(): selected cell 3px, cluster members 1.4px (black).
    const currentView = this.selectedView || ctx.selectedView || '';
    const activeCluster = this.isActiveViewCategorical && !this.framesHidden ? this.activeClusterValue : null;
    const selectedBarcode = this.framesHidden ? undefined : this.selectedCell?.properties?.barcode;
    const sw3 = `${Math.round(3 * this.strokeScale * 100) / 100}px`;
    const sw1 = `${Math.round(1.4 * this.strokeScale * 100) / 100}px`;
    const esc = (v: string) => v.replace(/&/g, '&amp;').replace(/"/g, '&quot;').replace(/</g, '&lt;');
    const parts: string[] = [];
    let chunk = '';
    let n = 0;
    for (const f of ctx.fullFeatures) {
      const d = pathGenerator(f);
      if (!d) continue;
      let stroke = 'transparent'; let sw = '1px'; let op = 0.8;
      if (selectedBarcode !== undefined && f.properties?.barcode === selectedBarcode) { stroke = '#000'; sw = sw3; op = 0.85; }
      else if (activeCluster !== null && this.isSameCluster(f.properties?.[currentView], activeCluster)) { stroke = '#000'; sw = sw1; }
      chunk += `<path d="${d}" fill="${esc(String(fillOf(f)))}" stroke="${stroke}" stroke-width="${sw}" vector-effect="non-scaling-stroke" style="opacity:${op}"/>`;
      n++;
      if (n % 5000 === 0) { parts.push(chunk); chunk = ''; }
    }
    parts.push(chunk);
    base.innerHTML = parts.join('');
    return n;
  }

  ngOnDestroy(): void {
    if (HexagonViewComponent.mainInstance === this) HexagonViewComponent.mainInstance = null;
    if (this.heatTimer) clearTimeout(this.heatTimer);
    if (this.keydownHandler) {
      window.removeEventListener('keydown', this.keydownHandler);
    }
    this.legendResizeObserver?.disconnect();
    this.outlineLegendResizeObserver?.disconnect();
    this.scaleBarObserver?.disconnect();
    this.frameObserver?.disconnect();
    if (this.frameRaf !== null) cancelAnimationFrame(this.frameRaf);
    this.mapSizeSub?.unsubscribe();
  }

  /** Removes any existing SVG in this instance's container before a fresh createHexagonPlot(). */
  public clearSvg(): void {
    d3.select(this.hexbinContainerRef.nativeElement).selectAll('svg').remove();
  }

  /** Same formula as live-correlation-drawer.component.ts's/spatial-correlation-panel's own
   * bivariateColor -- kept in sync by hand since each has its own render pipeline (matching this
   * codebase's existing pattern). u/v are featureA/featureB each normalized to [0,1]; green marks
   * how close they are to each other. Corners: (0,0)=green, (1,1)=white, (0,1)=red, (1,0)=blue. */
  private bivariateColor(u: number, v: number): [number, number, number] {
    const r = Math.round(255 * v);
    const g = Math.round(255 * Math.max(0, 1 - Math.abs(u - v)));
    const b = Math.round(255 * u);
    return [r, g, b];
  }

  /** Draws the same pixel-accurate 2D blend the Live Correlation drawer and Spatial Correlation
   * panel use for their own bivariate legends (this legend previously used a hand-picked CSS
   * linear-gradient that neither matched their exact corner colors nor the real bivariateColor
   * formula -- three different-looking "bivariate legends" for the same underlying blend). */
  private renderBivariateLegendCanvas(): void {
    const canvas = this.bivariateLegendCanvasRef?.nativeElement;
    if (!canvas) return;
    const size = 64;
    canvas.width = size;
    canvas.height = size;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const image = ctx.createImageData(size, size);
    for (let row = 0; row < size; row++) {
      const v = 1 - row / (size - 1);
      for (let col = 0; col < size; col++) {
        const u = col / (size - 1);
        const [r, g, b] = this.bivariateColor(u, v);
        const idx = (row * size + col) * 4;
        image.data[idx] = r;
        image.data[idx + 1] = g;
        image.data[idx + 2] = b;
        image.data[idx + 3] = 255;
      }
    }
    ctx.putImageData(image, 0, 0);
  }

  // ---- Map viewBox: follows the frame's shape ---------------------------------------------------------------
  /**
   * The map is drawn in a 1000 x 1000 coordinate system (the projection fits the tissue into it). The <svg>'s viewBox is
   * not fixed to that square: it is the tissue's box (contentBox) widened or heightened to the shape of the frame, so a
   * frame of any width : height ratio is filled without stretching (the tissue keeps its real proportions; spots stay
   * round / regular) and without blank letterbox bands. With a shared scale (compare mode, "same scale") the content box
   * is the whole square, so both maps keep the same units per pixel.
   */
  private contentBox: [number, number, number, number] = [0, 0, 1000, 1000];   // x0, y0, x1, y1
  /** Current viewBox: x, y, width, height. */
  private viewBox: [number, number, number, number] = [0, 0, 1000, 1000];
  private zoomBehavior: d3.ZoomBehavior<SVGSVGElement, unknown> | null = null;
  private frameObserver: ResizeObserver | null = null;
  private frameRaf: number | null = null;

  private observeFrame(): void {
    if (this.frameObserver || typeof ResizeObserver === 'undefined' || !this.hexbinContainerRef?.nativeElement) return;
    this.frameObserver = new ResizeObserver(() => {
      if (this.frameRaf !== null) return;
      this.frameRaf = requestAnimationFrame(() => { this.frameRaf = null; this.updateViewBox(); });
    });
    this.frameObserver.observe(this.hexbinContainerRef.nativeElement);
  }

  /** Sets the viewBox to the content box in the frame's current shape (see contentBox). Cheap: nothing is re-projected. */
  private updateViewBox(): void {
    const node = this.svg?.node();
    if (!node) return;
    const W = node.clientWidth;
    const H = node.clientHeight;
    const [x0, y0, x1, y1] = this.contentBox;
    let vw = x1 - x0;
    let vh = y1 - y0;
    if (W > 0 && H > 0 && vw > 0 && vh > 0) {
      const r = W / H;
      if (vw / vh < r) vw = vh * r; else vh = vw / r;
    }
    const vb: [number, number, number, number] = [(x0 + x1) / 2 - vw / 2, (y0 + y1) / 2 - vh / 2, vw, vh];
    if (vb.every((v, i) => Math.abs(v - this.viewBox[i]) < 1e-6) && node.getAttribute('viewBox')) return;
    this.viewBox = vb;
    this.svg.attr('viewBox', vb.join(' '));
    this.zoomBehavior?.extent([[vb[0], vb[1]], [vb[0] + vb[2], vb[1] + vb[3]]]);
    this.updateScaleBar();
    this.scheduleOutlineRefresh();
    this.scheduleViewportCells();
    this.scheduleHeatmap();
  }

  /** Top-left and bottom-right corners of the visible map in (unzoomed) map units. */
  private visibleCorners(): [[number, number], [number, number]] {
    const t = this.currentTransform;
    const [x, y, w, h] = this.viewBox;
    return [t.invert([x, y]) as [number, number], t.invert([x + w, y + h]) as [number, number]];
  }

  public createHexagonPlot(): void {
    // Outside the zone: see the constructor doc.
    this.zone.runOutsideAngular(() => {
      const width = 1000;
      const height = 1000;

      const container = d3.select(this.hexbinContainerRef.nativeElement);
      const svgSel = container
        .selectAll('svg')
        .data([0])
        .join('svg')
        .attr('viewBox', this.viewBox.join(' '))
        .attr('preserveAspectRatio', 'xMidYMid meet')
        .style('background-color', 'white')
        .style('width', '100%')
        .style('height', '100%')
        .style('overflow', 'hidden')
        .on('mouseleave', () => this.clearUnselectedHoverBorders());

      const gSel = svgSel
        .selectAll<SVGGElement, number>('g.root-group')
        .data([0])
        .join('g')
        .attr('class', 'root-group');

      this.svg = svgSel as unknown as d3.Selection<SVGSVGElement, any, any, any>;
      this.g = gSel as any;
      // Group outlines: siblings of the zoomed group (not children: the render joins every path under it to the cell data),
      // carrying the same transform and never intercepting the pointer. `outline-root` (unselected categories) lies below the
      // spots, `outline-top` (the selected category) above them and below the magnifier.
      this.outlineRoot = svgSel
        .selectAll<SVGGElement, number>('g.outline-root')
        .data([0])
        .join((enter) => enter.insert('g', 'g.root-group'))
        .attr('class', 'outline-root')
        .style('pointer-events', 'none') as any;
      this.outlineTop = svgSel
        .selectAll<SVGGElement, number>('g.outline-top')
        .data([0])
        .join('g')
        .attr('class', 'outline-top')
        .style('pointer-events', 'none') as any;
      this.heatLayer = svgSel
        .selectAll<SVGGElement, number>('g.heatmap-layer')
        .data([0])
        .join((enter) => enter.insert('g', 'g.outline-top'))
        .attr('class', 'heatmap-layer') as any;
      // Selecting an outline: click on its line (capture phase, so the spot below never sees that click) and a pointer cursor over it.
      (svgSel as any)
        .on('click.outline', (event: MouseEvent) => this.onOutlineClick(event), true)
        .on('mousemove.outline', (event: MouseEvent) => this.onOutlineMove(event))
        .on('mouseleave.outline', () => { if (this.hoveredOutline !== null) this.setOutlineHover(null, null); });

      // Xenium layers (downsampled base layer + magnifier detail layer) on both sides: the
      // compare map of a Xenium/MERFISH dataset gets the same magnifier as the main map.
      this.baseLayer = this.g.selectAll<SVGGElement, unknown>('g.base-layer')
        .data([null])
        .join('g')
        .attr('class', 'base-layer');

      this.detailLayer = this.svg.selectAll<SVGGElement, unknown>('g.detail-layer')
        .data([null])
        .join('g')
        .attr('class', 'detail-layer')
        .attr('clip-path', `url(#${this.detailClipId})`);
      this.detailContent = this.detailLayer.selectAll<SVGGElement, unknown>('g.detail-content')
        .data([null])
        .join('g')
        .attr('class', 'detail-content');

      const zoomBehavior = d3
        .zoom<SVGSVGElement, unknown>()
        .scaleExtent(HexagonViewComponent.ZOOM_SCALE_EXTENT)
        .extent([
          [this.viewBox[0], this.viewBox[1]],
          [this.viewBox[0] + this.viewBox[2], this.viewBox[1] + this.viewBox[3]],
        ])
        .filter((event) => {
          // Standard D3 zoom filter: allow wheel and primary mouse button drags
          return (!event.ctrlKey || event.type === 'wheel') && !event.button;
        })
        .on('zoom', (event) => {
          this.g.attr('transform', event.transform.toString());
          this.outlineRoot?.attr('transform', event.transform.toString());
          this.outlineTop?.attr('transform', event.transform.toString());
          this.heatLayer?.attr('transform', event.transform.toString());
          this.scheduleOutlineRefresh();
          this.currentTransform = event.transform;
          this.updateScaleBar();
        })
        // Xenium overview: after the camera rests, redraw about MAX_OVERVIEW_CELLS cells of what is in view.
        .on('end', () => { this.scheduleViewportCells(); this.scheduleHeatmap(); });

      (svgSel as any).call(zoomBehavior);
      this.zoomBehavior = zoomBehavior;
      // createHexagonPlot() reuses the existing <svg> via .join() rather than always creating a
      // fresh one (see clearSvg()'s doc comment, which this method's own comment promises but
      // doesn't itself guarantee) -- without this, any prior zoom/pan (D3's internal state lives
      // on the DOM node) silently carries over to whatever dataset/view is rendered next, so a
      // freshly-fitted projection for the new dataset gets viewed through a stale camera position.
      (svgSel as any).call(zoomBehavior.transform, d3.zoomIdentity);
      this.currentTransform = d3.zoomIdentity;
      this.updateScaleBar();
      this.observeFrame();
      this.updateViewBox();
    });
  }

  /**
   * Scale ruler (Xenium only: its data units are microns). A fixed inset in the <svg> (not in the zoomed
   * group) whose length follows the current zoom: a round number of microns (1/2/5 x 10^n) that is about
   * 200 units long, labelled with its size.
   */
  private updateScaleBar(): void {
    if (!this.svg) return;
    const ctx = this.lastRenderCtx;
    const proj = this.currentProjection as any;
    // data units per micron: Xenium/MERFISH from the dataset meta; a Visium-type hexagonal lattice from the 100 um spot pitch
    let unitsPerMicron: number | null = null;
    if (ctx && proj) {
      if (ctx.isXenium) unitsPerMicron = ctx.coordScale ?? 1;
      else if (ctx.features?.length) {
        const layout = measureSpotLayout(ctx.features, ctx.coordScale ?? 1);
        if (layout.kind === 'hex-lattice' && layout.pitch > 0) unitsPerMicron = layout.pitch / 100;
      }
    }
    this.svg.selectAll('g.scale-bar').remove();   // older builds drew the ruler inside the <svg>
    if (!unitsPerMicron) { this.scaleBarState = null; this.renderScaleBar(); return; }
    const pxPerMicron = proj.scale() * this.currentTransform.k * unitsPerMicron;
    if (!(pxPerMicron > 0)) return;
    const raw = 200 / pxPerMicron;
    const pow = Math.pow(10, Math.floor(Math.log10(raw)));
    const m = raw / pow;
    const micron = (m >= 5 ? 5 : m >= 2 ? 2 : 1) * pow;
    this.scaleBarState = { len: micron * pxPerMicron, label: micron >= 1000 ? `${micron / 1000} mm` : `${micron} µm` };
    this.renderScaleBar();
  }

  /** Ruler state: bar length in map (viewBox) units and its label; null = no ruler for this dataset. */
  private scaleBarState: { len: number; label: string } | null = null;
  private scaleBarObserved: Element | null = null;
  private scaleBarObserver: ResizeObserver | null = null;

  /**
   * Draws the ruler as an HTML overlay anchored to the bottom-left corner of the map card (not inside the
   * <svg>): its position then stays in the visible part of the map whatever the browser zoom, window size or
   * aspect ratio of the map box, and its text keeps a fixed size. The bar length converts map units to screen
   * pixels with the size the <svg> is really rendered at (a ResizeObserver redraws it when that changes,
   * e.g. when the browser page is zoomed).
   */
  private renderScaleBar(): void {
    const wrapper = this.hexbinContainerRef?.nativeElement?.parentElement as HTMLElement | null | undefined;
    if (!wrapper) return;
    let box = wrapper.querySelector<HTMLElement>(':scope > .scale-bar-overlay');
    const svgNode = this.svg?.node() as Element | null | undefined;
    if (!this.scaleBarState || !svgNode) { box?.remove(); return; }
    if (!box) {
      box = document.createElement('div');
      box.className = 'scale-bar-overlay';
      box.setAttribute('style', 'position:absolute;left:14px;bottom:12px;z-index:3;pointer-events:none;font:600 12px sans-serif;color:#222;' +
        'background:rgba(255,255,255,0.8);padding:2px 6px;border-radius:4px;');
      box.innerHTML = '<div class="scale-bar-label"></div><div class="scale-bar-line" style="height:4px;background:#222;margin-top:2px;"></div>';
      wrapper.appendChild(box);
    }
    if (this.scaleBarObserved !== svgNode && typeof ResizeObserver !== 'undefined') {
      this.scaleBarObserver?.disconnect();
      this.scaleBarObserver = new ResizeObserver(() => this.renderScaleBar());
      this.scaleBarObserver.observe(svgNode);
      this.scaleBarObserved = svgNode;
    }
    const rect = svgNode.getBoundingClientRect();
    const pxPerUnit = Math.min(rect.width / this.viewBox[2], rect.height / this.viewBox[3]);   // preserveAspectRatio meet
    (box.querySelector('.scale-bar-label') as HTMLElement).textContent = this.scaleBarState.label;
    (box.querySelector('.scale-bar-line') as HTMLElement).style.width = `${Math.max(2, this.scaleBarState.len * pxPerUnit)}px`;
  }

  /** Cells drawn in the Xenium overview at any zoom level (every cell once the view holds fewer). */
  private static readonly MAX_OVERVIEW_CELLS = 5000;
  private viewportTimer: ReturnType<typeof setTimeout> | null = null;
  /** fullFeatures in a fixed random order: the first n cells of the view in this order are a uniform sample, and zooming in only adds cells. */
  private shuffledFor: CellFeature[] | null = null;
  private shuffled: CellFeature[] = [];

  private scheduleViewportCells(): void {
    if (this.viewportTimer) clearTimeout(this.viewportTimer);
    this.viewportTimer = setTimeout(() => this.refreshViewportCells(), 120);
  }

  /** Redraws the overview with up to MAX_OVERVIEW_CELLS random cells of the current view (+10% margin): far out a thin sample, zoomed in all cells. */
  private refreshViewportCells(): void {
    const ctx = this.lastRenderCtx;
    const projection = this.currentProjection;
    if (!ctx?.isXenium || !projection || !this.baseLayer || !ctx.fullFeatures?.length) return;
    if (this.heatmapActive) return; // the bins cover the cells; they are drawn once one zooms in past the bins
    if (this.shuffledFor !== ctx.fullFeatures) {
      const arr = ctx.fullFeatures.slice();
      let seed = 12345;                                          // deterministic Fisher-Yates (same sample every session)
      const rnd = () => ((seed = (seed * 1664525 + 1013904223) >>> 0) / 4294967296);
      for (let i = arr.length - 1; i > 0; i--) { const j = Math.floor(rnd() * (i + 1)); [arr[i], arr[j]] = [arr[j], arr[i]]; }
      this.shuffled = arr; this.shuffledFor = ctx.fullFeatures;
    }
    const [a, b] = this.visibleCorners();
    const pa = projection.invert!(a); const pb = projection.invert!(b);
    if (!pa || !pb) return;
    const mx = Math.abs(pb[0] - pa[0]) * 0.1; const my = Math.abs(pb[1] - pa[1]) * 0.1;
    const minX = Math.min(pa[0], pb[0]) - mx; const maxX = Math.max(pa[0], pb[0]) + mx;
    const minY = Math.min(pa[1], pb[1]) - my; const maxY = Math.max(pa[1], pb[1]) + my;
    const out: CellFeature[] = [];
    for (const f of this.shuffled) {
      const c = (f.properties as any).__centroidData;
      if (!c || c.length < 2) continue;
      if (c[0] >= minX && c[0] <= maxX && c[1] >= minY && c[1] <= maxY) {
        out.push(f);
        if (out.length >= HexagonViewComponent.MAX_OVERVIEW_CELLS) break;
      }
    }
    this.zone.runOutsideAngular(() => this.drawBaseCells(out));
  }

  /** The Xenium overview cells (shared by the first render and the viewport redraws). */
  private drawBaseCells(features: CellFeature[]): void {
    const ctx = this.lastRenderCtx; const pathGenerator = this.currentPathGenerator;
    if (!ctx || !pathGenerator) return;
    const fillAccessor = this.fillAccessor;
    this.baseLayer
      .style('cursor', 'pointer')
      .style('pointer-events', null)
      .selectAll<SVGPathElement, CellFeature>('path')
      .data(features, (d: any) => d.properties.barcode)
      .join('path')
      .attr('d', (d: CellFeature) => pathGenerator(d) || '')
      .attr('fill', (d: CellFeature) => {
        if (this.bivariateFill && ctx.selectedView === 'bivariate_overlay') return this.bivariateFill(d);
        if (fillAccessor) return fillAccessor(d);
        const value = ctx.leidenCentralityProps.includes(ctx.selectedView)
          ? ctx.leidenClusterAnnotations?.[String(d.properties.leiden)]?.centrality?.[ctx.selectedView]
          : d.properties?.[ctx.selectedView];
        if (ctx.legendType === 'categorical') return ctx.colorScale(String(value));
        const num = this.toNumber(value);
        return Number.isFinite(num) ? ctx.continuousColorScale(num) : '#ccc';
      })
      .property('__hlState', null)
      .attr('vector-effect', 'non-scaling-stroke')
      .style('opacity', 0.8)
      .on('mouseover', (event, d) => this.mouseOver(event, d))
      .on('mousemove', (event) => this.mouseMove(event))
      .on('mouseleave', (event, d) => this.mouseLeave(event, d))
      .on('click', (event, d) => this.zone.run(() => this.onSpotClick(event, d)));
    this.updateSelectionHighlight();
  }

  // ======= Binned heatmap (single-cell maps) =======

  /** The parent's cell -> bin aggregation for the current colouring (set with every recolor). */
  public setBinColorer(c: BinColorer | null): void {
    this.binColorer = c;
    this.refreshHeatmap();
  }

  private scheduleHeatmap(): void {
    if (this.currentDrawnShape !== 'heatmap') return;
    if (this.heatTimer) clearTimeout(this.heatTimer);
    this.heatTimer = setTimeout(() => this.refreshHeatmap(), 80);
  }

  /** Bin circumradius in data units at the current zoom, or null when bins would hold too few cells (show the cells). */
  private heatBinRadius(): number | null {
    const proj = this.currentProjection;
    const layout = this.currentLayout;
    if (!proj || !layout) return null;
    const r = HEAT_BIN_SCREEN_R / (proj.scale() * this.currentTransform.k);
    // Area per cell from the local density rule (7 cells within the 6th-neighbour distance).
    const areaPerCell = (Math.PI * layout.d6 * layout.d6) / 7;
    const cellsPerBin = (1.5 * Math.sqrt(3) * r * r) / areaPerCell;
    return cellsPerBin >= HEAT_MIN_CELLS_PER_BIN ? r : null;
  }

  /** Redraws the bins for the current zoom (only those in view), or hands over to the cells when zoomed in far enough. */
  private refreshHeatmap(): void {
    if (this.heatTimer) { clearTimeout(this.heatTimer); this.heatTimer = null; }
    const ctx = this.lastRenderCtx;
    const proj = this.currentProjection;
    const layer = this.heatLayer;
    if (!layer || !this.g) return;
    const r = this.currentDrawnShape === 'heatmap' ? this.heatBinRadius() : null;
    const wasActive = this.heatmapActive;
    this.heatmapActive = r !== null;
    this.cdr.markForCheck();
    if (!ctx || !proj || r === null) {
      layer.selectAll('*').remove();
      this.g.style('visibility', null);
      // Zoomed in past the bins: the Xenium overview skipped the cells while the bins covered them, draw them now.
      if (wasActive && ctx?.isXenium) this.refreshViewportCells();
      return;
    }
    this.g.style('visibility', 'hidden');
    const features = ctx.isXenium ? ctx.fullFeatures : ctx.features;
    const colorer: BinColorer = this.binColorer
      ?? { kind: 'color', color: (d) => (this.fillAccessor ? this.fillAccessor(d) : '#ccc') };
    const activeColorer: BinColorer = ctx.selectedView === 'bivariate_overlay' && this.bivariateFill
      ? { kind: 'color', color: this.bivariateFill }
      : colorer;
    // Bins in view (+ one bin margin), in data coordinates.
    const [va, vb] = this.visibleCorners();
    const a = proj.invert!(va);
    const b = proj.invert!(vb);
    const view = a && b ? {
      minX: Math.min(a[0], b[0]) - 2 * r, maxX: Math.max(a[0], b[0]) + 2 * r,
      minY: Math.min(a[1], b[1]) - 2 * r, maxY: Math.max(a[1], b[1]) + 2 * r,
    } : null;
    const bins = computeHeatBins(features, r, activeColorer, view);
    const k = proj.scale();
    this.zone.runOutsideAngular(() => {
      layer.selectAll<SVGPathElement, HeatBin>('path')
        .data(bins)
        .join('path')
        .attr('d', (d) => {
          const p = proj([d.x, d.y]) as [number, number] | null;
          // Slightly larger than the tiling size so neighbouring bins leave no hairline seams.
          return p ? heatBinPath(p[0], p[1], r * k * 1.01) : '';
        })
        .attr('fill', (d) => d.fill)
        .style('cursor', 'default')
        .on('mouseover', (event: MouseEvent, d: HeatBin) => this.binOver(event, d))
        .on('mousemove', (event: MouseEvent) => this.mouseMove(event))
        .on('mouseleave', () => { this.hoveredHexInfo = null; this.cdr.detectChanges(); });
    });
  }

  private binOver(event: MouseEvent, d: HeatBin): void {
    this.hoveredHexInfo = {
      barcode: '',
      propertyName: this.legendInfo?.title || this.selectedView || 'Value',
      value: d.label,
      binCells: d.n,
      binDetail: d.detail,
    };
    this.updateTooltipPos(event);
    this.cdr.detectChanges();
  }

  public renderHexagons(ctx: HexagonRenderContext): void {
    this.lastRenderCtx = ctx;
    const width = 1000;
    const height = 1000;
    const padding = 20;

    const ownFeatures = ctx.isXenium ? ctx.fullFeatures : ctx.features;
    const projection = ctx.sharedScaleFeatures?.length
      ? HexagonViewComponent.sharedScaleProjection(ownFeatures, ctx.sharedScaleFeatures, width, height, padding)
      : d3.geoIdentity().fitExtent(
        [[padding, padding], [width - padding, height - padding]],
        {
          type: 'FeatureCollection',
          features: ownFeatures,
        },
      );

    if (!this.isCompare) HexagonViewComponent.mainInstance = this;
    this.currentProjection = projection;
    // The tissue's box in map units (plus the padding), which the viewBox fits to the frame's shape. With a shared scale
    // the whole square, so both maps show the same units per pixel (both frames have the same size).
    if (ctx.sharedScaleFeatures?.length || !ownFeatures?.length) {
      this.contentBox = [0, 0, width, height];
    } else {
      const bb = HexagonViewComponent.planarBounds(ownFeatures);
      const p0 = projection(bb[0]) as [number, number] | null;
      const p1 = projection(bb[1]) as [number, number] | null;
      this.contentBox = p0 && p1 && [...p0, ...p1].every(Number.isFinite)
        ? [Math.min(p0[0], p1[0]) - padding, Math.min(p0[1], p1[1]) - padding,
           Math.max(p0[0], p1[0]) + padding, Math.max(p0[1], p1[1]) + padding]
        : [0, 0, width, height];
    }
    this.updateViewBox();
    this.updateScaleBar();
    // Spot geometry is rebuilt from centers + the measured spacing of the FULL dataset (the
    // Xenium base layer is downsampled, its spacing would be meaningless).
    const layout = measureSpotLayout(ownFeatures, ctx.coordScale ?? 1);
    const shape = drawnShape(ctx.spotShape, layout.kind);
    this.currentLayout = layout;
    this.currentDrawnShape = shape;
    this.layoutKind = layout.kind;
    this.currentPathGenerator = makeSpotPathGenerator(
      shape, layout, (p) => projection(p) as [number, number] | null, projection.scale(),
    );
    const pathGenerator = this.currentPathGenerator;
    const spotPx = typicalSpotDiameter(shape, layout) * projection.scale();
    this.strokeScale = Math.min(1, Math.max(0.3, spotPx / 8));

    if (ctx.isXenium) {
      // Centroids in data coordinates (projection-independent, so computed once per cell even
      // when the projection changes, e.g. with the compare "same scale" toggle). The magnifier
      // maps its window back into data coordinates to pick the cells inside it.
      const planar = d3.geoPath();
      ctx.fullFeatures.forEach((f) => {
        if (!(f.properties as any).__centroidData) {
          (f.properties as any).__centroidData = planar.centroid(f as any);
        }
      });
    }

    const getFill = (d: CellFeature): string => {
      if (ctx.selectedView === 'bivariate_overlay' && this.bivariateFill) return this.bivariateFill(d);
      // The parent's current value -> color mapping (normalized, as updateHexColors applies it) beats the raw
      // ctx scale below: re-rendering (circles/hexagons toggle) with the raw scale painted gene expression /
      // score maps with un-normalized values (wrong, saturated colors) until the next recolor or zoom.
      if (this.fillAccessor && ctx.selectedView !== 'bivariate_overlay') return this.fillAccessor(d);
      const value = ctx.leidenCentralityProps.includes(ctx.selectedView)
        ? ctx.leidenClusterAnnotations?.[String(d.properties.leiden)]?.centrality?.[ctx.selectedView]
        : d.properties?.[ctx.selectedView];
      if (ctx.legendType === 'categorical') {
        return ctx.colorScale(String(value));
      }
      const num = this.toNumber(value);
      return Number.isFinite(num) ? ctx.continuousColorScale(num) : '#ccc';
    };

    // Heatmap: decide first whether the bins are shown at this zoom, so the Xenium viewport sampler below skips the cells
    // the bins cover.
    this.heatmapActive = shape === 'heatmap' && this.heatBinRadius() !== null;

    this.zone.runOutsideAngular(() => {
    // This <svg> is reused across datasets: drop paths the other render mode left behind (plain
    // maps draw straight into the root group, Xenium maps into the base layer), or switching
    // between a Xenium and a non-Xenium dataset leaves stale, non-interactive cells on screen.
    if (ctx.isXenium) {
      this.g.selectChildren('path').remove();
    } else {
      this.baseLayer?.selectAll('path').remove();
      this.detailLayer?.selectAll('path').remove();
      this.svg?.select('#detail-frame').style('display', 'none');
      this.detailVisible = false;
      this.detailScreenPos = null;
    }
    if (ctx.isXenium) {
      // The overview (downsampled) cells are clickable too: before, the base layer had
      // pointer-events: none, so a Xenium cell could only be selected inside the magnifier.
      this.g.style('cursor', null).style('pointer-events', null);
      this.baseLayer
        .style('cursor', 'pointer')
        .style('pointer-events', null)
        .selectAll<SVGPathElement, CellFeature>('path')
        .data(ctx.features, (d: any) => d.properties.barcode)
        .join('path')
        .attr('d', (d: CellFeature) => pathGenerator(d) || '')
        .attr('fill', getFill)
        // Styles are rewritten here, so drop updateSelectionHighlight()'s per-path state cache.
        .property('__hlState', null)
        .attr('vector-effect', 'non-scaling-stroke')
        .style('opacity', 0.8)
        .on('mouseover', (event, d) => this.mouseOver(event, d))
        .on('mousemove', (event) => this.mouseMove(event))
        .on('mouseleave', (event, d) => this.mouseLeave(event, d))
        .on('click', (event, d) => this.zone.run(() => this.onSpotClick(event, d)));
    } else {
      this.g
        .style('cursor', 'pointer')
        .style('pointer-events', null)
        .selectAll<SVGPathElement, CellFeature>('path')
        .data(ctx.features, (d: any) => d.properties.barcode)
        .join('path')
        .attr('d', (d: CellFeature) => pathGenerator(d) || '')
        .attr('fill', getFill)
        // Styles are rewritten here, so drop updateSelectionHighlight()'s per-path state cache.
        .property('__hlState', null)
        .attr('vector-effect', 'non-scaling-stroke')
        .style('opacity', 0.8)
        .on('mouseover', (event, d) => this.mouseOver(event, d))
        .on('mousemove', (event) => this.mouseMove(event))
        .on('mouseleave', (event, d) => this.mouseLeave(event, d))
        .on('click', (event, d) => this.zone.run(() => this.onSpotClick(event, d)));
    }
    });
    this.drawOutlines();
    // Xenium: the loop above just drew ctx.features (the parent's fixed overview subset) at whatever zoom the
    // camera is at, e.g. after the circles/hexagons toggle, which re-renders but keeps the camera. That is a
    // different sample and size than the viewport sample a zoom produces, and it stayed until the next zoom
    // 'end'. Apply the same viewport sampler right away, so the toggle ends in the same state a zoom would.
    if (ctx.isXenium) {
      if (this.viewportTimer) { clearTimeout(this.viewportTimer); this.viewportTimer = null; }
      this.refreshViewportCells();
    }
    this.refreshHeatmap();
    // Note: initDetailWindow/hideDetailWindow/bindDetailWindowInteractions are NOT called here —
    // the original calls them from loadAndRenderData, before renderHexagons, as part of Xenium
    // setup. The parent redirects that same call sequence to this instance's public methods.
  }

  /**
   * Identity projection (no reflection, like geoIdentity().fitExtent) whose scale fits whichever of
   * `own` / `other` needs the smaller scale, centered on `own`'s extent.
   */
  private static sharedScaleProjection(
    own: CellFeature[], other: CellFeature[], width: number, height: number, padding: number,
  ): d3.GeoIdentityTransform {
    const fitScale = (b: [[number, number], [number, number]]): number => {
      const dx = b[1][0] - b[0][0];
      const dy = b[1][1] - b[0][1];
      const kx = dx > 0 ? (width - 2 * padding) / dx : Infinity;
      const ky = dy > 0 ? (height - 2 * padding) / dy : Infinity;
      const k = Math.min(kx, ky);
      return Number.isFinite(k) ? k : 1;
    };
    const ownBounds = HexagonViewComponent.planarBounds(own);
    const k = Math.min(fitScale(ownBounds), fitScale(HexagonViewComponent.planarBounds(other)));
    const cx = (ownBounds[0][0] + ownBounds[1][0]) / 2;
    const cy = (ownBounds[0][1] + ownBounds[1][1]) / 2;
    return d3.geoIdentity().scale(k).translate([width / 2 - k * cx, height / 2 - k * cy]);
  }

  public static planarBounds(features: CellFeature[]): [[number, number], [number, number]] {
    let b = HexagonViewComponent.boundsCache.get(features);
    if (!b) {
      b = d3.geoPath().bounds({ type: 'FeatureCollection', features } as any) as [[number, number], [number, number]];
      HexagonViewComponent.boundsCache.set(features, b);
    }
    return b;
  }

  /**
   * True while the selection frames (the selected cell's thick frame and the selected cluster's thin one) are switched off by
   * clicking the already selected cell / cluster again. Only the frames go: the selection itself, and everything that shows it
   * (tables, panels), is untouched. Clicking the same cell / cluster again brings the frames back; selecting anything else
   * does too.
   */
  private framesHidden = false;
  private lastSelectedBarcode: unknown = undefined;

  /** A click on a spot: on the already selected cell it only toggles the frames, anything else selects as usual. */
  private onSpotClick(event: MouseEvent, d: CellFeature): void {
    const selected = this.selectedCell?.properties?.barcode;
    if (selected !== undefined && d.properties?.barcode === selected) {
      this.framesHidden = !this.framesHidden;
      this.updateSelectionHighlight();
      return;
    }
    this.framesHidden = false;
    this.cellClicked.emit({ event, cell: d });
  }

  /** A click on a legend entry: on the already selected cluster it only toggles the frames, otherwise it selects as usual. */
  public onLegendItemClick(label: string): void {
    if (this.isActiveViewCategorical && this.activeClusterValue !== null && this.isSameCluster(label, this.activeClusterValue)) {
      this.framesHidden = !this.framesHidden;
      this.updateSelectionHighlight();
      return;
    }
    this.framesHidden = false;
    this.legendCategoryClicked.emit(label);
  }

  public extendCluster(selectedCluster: string | number, _features?: CellFeature[]): void {
    if (!this.isSameCluster(selectedCluster, this.activeClusterValue)) this.framesHidden = false;
    this.activeClusterValue = selectedCluster;
    this.updateSelectionHighlight();
  }

  public resetClusterExtension(_features?: CellFeature[]): void {
    this.activeClusterValue = null;
    this.updateSelectionHighlight();
  }

  /**
   * isCategorical: the parent computes this (isActiveCategorical) and passes it explicitly
   * rather than this method reading @Input() legendInfo — called imperatively via @ViewChild
   * ahead of Angular's own change detection, so legendInfo could still hold the previous view's
   * stale value at this point (see the class doc above).
   */
  public setCurrentView(view: string, isCategorical: boolean): void {
    this.selectedView = view;
    if (this.lastRenderCtx) {
      this.lastRenderCtx.selectedView = view;
    }
    this.isActiveViewCategorical = isCategorical;
    if (!isCategorical) {
      this.activeClusterValue = null;
    }
    this.updateSelectionHighlight();
  }

  private isSameCluster(a: unknown, b: unknown): boolean {
    if (a === undefined || a === null || b === undefined || b === null) return false;
    return String(a).trim() === String(b).trim() || Number(a) === Number(b);
  }

  /**
   * Reapplies highlight borders consistently:
   * - Selected cell: thick black border (3px)
   * - Cluster members (categorical view ONLY): thin black border (1.4px)
   * - Other cells: transparent border
   * Highlighting is purely border-based without dimming cell colors.
   */
  public updateSelectionHighlight(): void {
    if (!this.g) return;
    const currentView = this.selectedView || this.lastRenderCtx?.selectedView || '';
    const activeCluster = this.isActiveViewCategorical && !this.framesHidden ? this.activeClusterValue : null;

    const selectedBarcode = this.framesHidden ? undefined : this.selectedCell?.properties?.barcode;
    const paths = this.detailLayer
      ? d3.selectAll<SVGPathElement, CellFeature>([
        ...this.g.selectAll<SVGPathElement, CellFeature>('path').nodes(),
        ...this.detailLayer.selectAll<SVGPathElement, CellFeature>('path').nodes(),
      ])
      : this.g.selectAll<SVGPathElement, CellFeature>('path');
    paths
      .each((d: CellFeature, i, nodes) => {
        if (!d || !d.properties) return;
        const isSelectedCell = selectedBarcode !== undefined && d.properties.barcode === selectedBarcode;
        const isClusterMember = activeCluster !== null && this.isSameCluster(d.properties[currentView], activeCluster);
        const state = isSelectedCell ? 2 : (isClusterMember ? 1 : 0);
        // Only touch the DOM for paths whose highlight actually changes: this runs over every
        // path on each recolor / selection / mouse-leave, and rewriting three attributes on
        // thousands of unchanged paths each time was a measurable part of the map's lag.
        const node = nodes[i] as SVGPathElement & { __hlState?: number };
        if (node.__hlState === state) return;
        node.__hlState = state;
        const el = d3.select(node);

        if (state === 2) {
          // Paint the selected cell last: its 3px frame is centred on the edge, so every neighbour that is
          // drawn after it (and its own outline in cluster-highlighted views) covered the outer half and the
          // frame vanished among the cluster outlines.
          el.interrupt()
            .raise()
            .attr('stroke', '#000')
            .attr('stroke-width', this.strokeWidth(node, 3))
            .style('opacity', 0.8)
            .style('filter', HexagonViewComponent.SELECTED_HALO);
        } else if (state === 1) {
          el.interrupt()
            .attr('stroke', '#000')
            .attr('stroke-width', this.strokeWidth(node, 1.4))
            .style('opacity', 0.8)
            .style('filter', null);
        } else {
          el.interrupt()
            .attr('stroke', 'transparent')
            .attr('stroke-width', '1px')
            .style('opacity', 0.8)
            .style('filter', null);
        }
      });
    this.refreshOutlineFrames();
  }

  private previewedNode: (SVGPathElement & { __hlState?: number }) | null = null;

  /**
   * Draws the selection frame on one cell WITHOUT selecting it -- used when the user hovers a point in a
   * correlation scatterplot, so the matching cell is visible on the map before it is clicked.
   * `cellId` matches the datum's id / cell_id / id / barcode (the ids the scatterplots carry); null removes
   * the preview. The cell is restored through the normal highlight path, so a selected cell or a cluster
   * outline underneath comes back correctly.
   */
  public previewCell(cellId: string | null): void {
    if (!this.g) return;
    const prev = this.previewedNode;
    if (prev) {
      this.previewedNode = null;
      prev.__hlState = -1;                    // force updateSelectionHighlight() to rewrite it
      if (cellId === null) { this.updateSelectionHighlight(); return; }
    }
    if (cellId === null) return;
    const wanted = String(cellId);
    const paths = this.detailLayer
      ? [...this.g.selectAll<SVGPathElement, CellFeature>('path').nodes(),
         ...this.detailLayer.selectAll<SVGPathElement, CellFeature>('path').nodes()]
      : this.g.selectAll<SVGPathElement, CellFeature>('path').nodes();
    const node = paths.find(n => {
      const d = (n as any).__data__ as CellFeature | undefined;
      const p: any = d?.properties;
      return !!d && (String((d as any).id) === wanted || String(p?.['cell_id']) === wanted
        || String(p?.['id']) === wanted || String(p?.barcode) === wanted);
    }) as (SVGPathElement & { __hlState?: number }) | undefined;
    if (!node) { if (prev) this.updateSelectionHighlight(); return; }
    this.previewedNode = node;
    node.__hlState = -1;                      // hover styling diverges from the cached state
    d3.select(node).interrupt().raise()
      .attr('stroke', '#000')
      .attr('stroke-width', this.strokeWidth(node, 3))
      .style('filter', HexagonViewComponent.SELECTED_HALO);   // opacity/fill untouched: the cell colour must not change
    if (prev) this.updateSelectionHighlight();
    this.refreshOutlineFrames();
  }

  /** Clears any hover outlines that might linger if the mouse exited the canvas rapidly. */
  public clearUnselectedHoverBorders(): void {
    this.updateSelectionHighlight();
  }

  private toNumber(v: unknown): number {
    if (typeof v === 'number') return v;
    if (typeof v === 'string') {
      const n = parseFloat(v);
      return Number.isFinite(n) ? n : NaN;
    }
    return NaN;
  }

  private formatHoverValue(v: unknown): string {
    if (v === null || v === undefined || v === '') return 'N/A';
    if (typeof v === 'number') {
      return Number.isInteger(v) ? String(v) : v.toFixed(3);
    }
    const str = String(v).trim();
    const num = parseFloat(str);
    if (!isNaN(num) && str === String(num)) {
      return Number.isInteger(num) ? String(num) : num.toFixed(3);
    }
    return str;
  }

  private updateTooltipPos(event: MouseEvent): void {
    if (!this.hexbinContainerRef?.nativeElement) return;
    const rect = this.hexbinContainerRef.nativeElement.getBoundingClientRect();
    this.hoverTooltipPos = {
      x: event.clientX - rect.left,
      y: event.clientY - rect.top - 12,
    };
  }

  private mouseOver(event: MouseEvent, d: CellFeature): void {
    const targetEl = (event.currentTarget || event.target) as SVGElement;
    if (!targetEl) return;
    const el = d3.select(targetEl);
    el.interrupt();
    // Hover styling diverges from the cached highlight state -- force the next
    // updateSelectionHighlight() to rewrite this path.
    (targetEl as { __hlState?: number }).__hlState = -1;

    const currentView = this.selectedView || this.lastRenderCtx?.selectedView || '';
    const activeCluster = this.isActiveViewCategorical && !this.framesHidden ? this.activeClusterValue : null;

    const isSelectedCell = !this.framesHidden && !!this.selectedCell && d.properties?.barcode === this.selectedCell.properties?.barcode;
    const isClusterMember = activeCluster !== null && this.isSameCluster(d.properties?.[currentView], activeCluster);

    const strokeWidth = this.strokeWidth(targetEl, isSelectedCell ? 3 : (isClusterMember ? 2 : 1.2));

    // Only the outline changes on hover; the cell's fill/opacity stays as it is.
    el.attr('stroke', '#000')
      .attr('stroke-width', strokeWidth);

    let rawValue = this.lastRenderCtx?.leidenCentralityProps.includes(this.selectedView)
      ? this.lastRenderCtx.leidenClusterAnnotations?.[String(d.properties?.leiden)]?.centrality?.[this.selectedView]
      : d.properties?.[this.selectedView];
    if (this.padjTransform) rawValue = padjToNegLog10(rawValue);

    const propLabel = this.legendInfo?.title || this.selectedView || 'Value';

    this.hoveredHexInfo = {
      barcode: d.properties?.barcode || '',
      propertyName: propLabel,
      value: this.formatHoverValue(rawValue),
      cluster: this.isActiveViewCategorical ? (d.properties?.[currentView] as string | number | undefined) : undefined,
    };

    this.updateTooltipPos(event);
    this.cdr.detectChanges();
    this.refreshOutlineFrames();
  }

  private mouseMove(event: MouseEvent): void {
    if (this.hoveredHexInfo) {
      this.updateTooltipPos(event);
      this.cdr.detectChanges();
    }
  }

  private mouseLeave(event: MouseEvent, d: CellFeature): void {
    this.hoveredHexInfo = null;
    this.cdr.detectChanges();
    const targetEl = (event.currentTarget || event.target) as SVGElement;
    if (!targetEl) return;
    const el = d3.select(targetEl);
    el.interrupt();

    const currentView = this.selectedView || this.lastRenderCtx?.selectedView || '';
    const activeCluster = this.isActiveViewCategorical && !this.framesHidden ? this.activeClusterValue : null;

    const isSelectedCell = !this.framesHidden && !!this.selectedCell && d.properties?.barcode === this.selectedCell.properties?.barcode;
    const isClusterMember = activeCluster !== null && this.isSameCluster(d.properties?.[currentView], activeCluster);

    (targetEl as { __hlState?: number }).__hlState = isSelectedCell ? 2 : (isClusterMember ? 1 : 0);

    if (isSelectedCell) {
      el.attr('stroke', '#000')
        .attr('stroke-width', this.strokeWidth(targetEl, 3))
        .style('opacity', 0.8)
        .style('filter', HexagonViewComponent.SELECTED_HALO);
    } else if (isClusterMember) {
      el.attr('stroke', '#000')
        .attr('stroke-width', this.strokeWidth(targetEl, 1.4))
        .style('opacity', 0.8)
        .style('filter', null);
    } else {
      el.attr('stroke', 'transparent')
        .attr('stroke-width', '1px')
        .style('opacity', 0.8)
        .style('filter', null);
    }
    this.refreshOutlineFrames();
  }

  // ======= Xenium detail window (main view only) =======

  public initDetailWindow(): void {
    this.svg.select('#detail-frame').remove();

    const defs = this.svg.select('defs').empty()
      ? this.svg.append('defs')
      : this.svg.select('defs');

    defs.select(`#${this.detailClipId}`).remove();

    defs.append('clipPath')
      .attr('id', this.detailClipId)
      .append('rect')
      .attr('id', 'detail-window')
      .attr('x', 30)
      .attr('y', 30)
      .attr('width', this.detailSize)
      .attr('height', this.detailSize);

    this.detailLayer.selectAll('.detail-bg').remove();

    // Backdrop in screen space, below the magnified cells.
    this.detailLayer
      .insert('rect', ':first-child')
      .attr('class', 'detail-bg')
      .attr('x', -10000)
      .attr('y', -10000)
      .attr('width', 20000)
      .attr('height', 20000)
      .attr('fill', '#ffffff')
      .attr('pointer-events', 'none');

    this.svg.append('rect')
      .attr('id', 'detail-frame')
      .attr('x', 30)
      .attr('y', 30)
      .attr('width', this.detailSize)
      .attr('height', this.detailSize)
      .attr('fill', 'none')
      .attr('stroke', '#111')
      .attr('stroke-width', 1)
      .style('pointer-events', 'none');
  }

  public bindDetailWindowInteractions(): void {
    if (!this.svg) return;

    this.svg.on('click.detail', null);
    this.svg.on('dblclick.detail', null);
    this.svg.on('contextmenu.detail', null);
    // d3.zoom zooms in on dblclick; on a magnifier map that fought the magnifier's own dblclick.
    this.svg.on('dblclick.zoom', null);

    this.zone.runOutsideAngular(() => {
      this.svg.on('dblclick.detail', (event: MouseEvent) => {
        event.preventDefault();
        event.stopPropagation();
        const [mx, my] = d3.pointer(event, this.svg.node());
        this.setDetailWindow(mx, my);
      });

      // A single click outside the magnifier closes it (clicks inside keep it open; the click still reaches the map).
      this.svg.on('click.detail', (event: MouseEvent) => {
        if (!this.detailVisible || !this.detailScreenPos) return;
        const [mx, my] = d3.pointer(event, this.svg.node());
        const half = this.detailSize / 2;
        if (Math.abs(mx - this.detailScreenPos.x) > half || Math.abs(my - this.detailScreenPos.y) > half) this.clearDetailWindow();
      });

      this.svg.on('contextmenu.detail', (event: MouseEvent) => {
        event.preventDefault();
        event.stopPropagation();
        this.clearDetailWindow();
      });
    });

    if (this.keydownHandler) {
      window.removeEventListener('keydown', this.keydownHandler);
    }
    this.keydownHandler = (event: KeyboardEvent) => {
      if (event.key === 'Escape') {
        this.clearDetailWindow();
      }
    };
    window.addEventListener('keydown', this.keydownHandler);
  }

  private setDetailWindow(screenX: number, screenY: number): void {
    // The dblclick binding outlives a switch to a non-Xenium dataset on the same <svg>.
    if (!this.lastRenderCtx?.isXenium) return;
    this.detailVisible = true;
    this.detailScreenPos = { x: screenX, y: screenY };
    this.showDetailWindowAt(screenX, screenY);
    this.updateDetailAtScreenPos(screenX, screenY);
  }

  private clearDetailWindow(): void {
    this.detailVisible = false;
    this.detailScreenPos = null;
    this.hideDetailWindow();
    this.detailLayer.selectAll('path').remove();
  }

  /**
   * Re-shows the magnifier detail window at its last screen position, if it was visible —
   * called by the parent's updateHexColors() after a recolor, matching the original's inline
   * `if (containerName === '#hexbin' && this.isXenium && this.detailVisible && this.detailScreenPos)`
   * guard. Kept as one method (rather than exposing detailVisible/detailScreenPos publicly) so
   * this instance's detail-window state stays encapsulated.
   */
  public refreshDetailWindowIfVisible(): void {
    if (!this.lastRenderCtx?.isXenium || !this.detailVisible || !this.detailScreenPos) return;
    this.showDetailWindowAt(this.detailScreenPos.x, this.detailScreenPos.y);
    this.updateDetailAtScreenPos(this.detailScreenPos.x, this.detailScreenPos.y);
  }

  public hideDetailWindow(): void {
    this.svg.select('#detail-window').style('display', 'none');
    this.svg.select('#detail-frame').style('display', 'none');
    this.detailLayer.style('display', 'none');
  }

  private showDetailWindowAt(screenX: number, screenY: number): void {
    this.svg.select('#detail-window')
      .attr('x', screenX - this.detailSize / 2)
      .attr('y', screenY - this.detailSize / 2)
      .style('display', null);

    this.svg.select('#detail-frame')
      .attr('x', screenX - this.detailSize / 2)
      .attr('y', screenY - this.detailSize / 2)
      .style('display', null);

    this.detailLayer.style('display', null);
  }

  private updateDetailAtScreenPos(screenX: number, screenY: number): void {
    const ctx = this.lastRenderCtx;
    if (!ctx?.isXenium || !this.currentPathGenerator) return;

    const half = this.detailSize / 2;

    const x0s = screenX - half;
    const x1s = screenX + half;
    const y0s = screenY - half;
    const y1s = screenY + half;

    const [x0d, y0d] = this.currentTransform.invert([x0s, y0s]);
    const [x1d, y1d] = this.currentTransform.invert([x1s, y1s]);

    const centerX = (x0d + x1d) / 2;
    const centerY = (y0d + y1d) / 2;

    // Magnification relative to the current map zoom. The detail layer is a child of the <svg>
    // (not of the zoomed <g>), so it maps projected coordinates straight to screen: center the
    // window's projected center on the click point, scaled by zoom * localScale. (Previously the
    // translate used zoom-inverted coordinates, which only lined up at zoom 1.)
    // 2x the current view, at least 6x the fitted view (zoom * 6 showed 3 cells at zoom 5).
    const k = Math.max(6, 2 * this.currentTransform.k);
    const localScale = k / this.currentTransform.k;

    this.detailContent.attr(
      'transform',
      `translate(${screenX},${screenY}) scale(${k}) translate(${-centerX},${-centerY})`,
    );

    // The window in data coordinates (centroids are stored unprojected, see renderHexagons).
    const projection = this.currentProjection;
    if (!projection) return;
    // Visible region = the window shrunk by localScale around its center (+ a cell of margin).
    const hx = ((x1d - x0d) / 2) / localScale * 1.3;
    const hy = ((y1d - y0d) / 2) / localScale * 1.3;
    const p0 = projection.invert([centerX - hx, centerY - hy]);
    const p1 = projection.invert([centerX + hx, centerY + hy]);
    if (!p0 || !p1) return;
    const minX = Math.min(p0[0], p1[0]);
    const maxX = Math.max(p0[0], p1[0]);
    const minY = Math.min(p0[1], p1[1]);
    const maxY = Math.max(p0[1], p1[1]);

    const subset = ctx.fullFeatures.filter((f) => {
      const c = (f.properties as any).__centroidData;
      if (!c || c.length < 2) return false;
      const [x, y] = c as [number, number];
      return x >= minX && x <= maxX && y >= minY && y <= maxY;
    });

    const pathGenerator = this.currentPathGenerator;
    const fillAccessor = this.fillAccessor;
    this.zone.runOutsideAngular(() => this.detailContent
      .style('cursor', 'pointer')
      .selectAll<SVGPathElement, CellFeature>('path')
      .data(subset)
      .join('path')
      .attr('d', (d: CellFeature) => pathGenerator(d) || '')
      .attr('fill', (d: CellFeature) => {
        if (fillAccessor) return fillAccessor(d);
        const value = ctx.leidenCentralityProps.includes(ctx.selectedView)
          ? ctx.leidenClusterAnnotations?.[String(d.properties.leiden)]?.centrality?.[ctx.selectedView]
          : d.properties?.[ctx.selectedView];
        if (ctx.legendType === 'categorical') {
          return ctx.colorScale(String(value));
        }
        const num = this.toNumber(value);
        return Number.isFinite(num) ? ctx.continuousColorScale(num) : '#ccc';
      })
      .attr('stroke', 'transparent')
      .attr('stroke-width', 1)
      // Outlines stay screen-sized instead of being magnified with the cells.
      .attr('vector-effect', 'non-scaling-stroke')
      .property('__hlState', null)
      .style('opacity', 1)
      .on('mouseover', (event, d) => this.mouseOver(event, d))
      .on('mousemove', (event) => this.mouseMove(event))
      .on('mouseleave', (event, d) => this.mouseLeave(event, d))
      .on('click', (event, d) => this.zone.run(() => this.onSpotClick(event, d))));
    // Selected cell / cluster outlines also inside the magnifier.
    this.updateSelectionHighlight();
  }
}
