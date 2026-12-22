import { Component, OnInit, OnDestroy, AfterViewInit, ViewChild, ViewChildren, QueryList, ElementRef, ChangeDetectorRef } from '@angular/core';
import { CommonModule } from '@angular/common';
import { FormsModule } from '@angular/forms';
import { HttpClient } from '@angular/common/http';
import { Data, Router } from '@angular/router';
import { firstValueFrom, map, Observable, Subject, Subscription, takeUntil } from 'rxjs';

// Visualizations
import * as d3 from 'd3';
import { FilterableTableComponent } from '../filterable-table/filterable-table.component';
import Shepherd from 'shepherd.js';

// Services
import { DatasetService } from '../datasets.service';
import { Dataset } from '../datasets.service';
import { SessionService } from '../session.service';
import { GeoDataService } from '../geo-data.service';
import { TranslationService } from '../translation.service';
import { PathsService } from '../paths.service';
import { DEFAULT_PATHS } from '../constants';
import { InfoService } from '../info.service';
import { GeneSymbolService, matchGeneName, readCanonicalHeader } from '../gene-symbol.service';
import { HexagonRenderContext, HexagonViewComponent, MapLegendInfo } from '../hexagon-view/hexagon-view.component';
import { CellInfoPanelComponent } from '../cell-info-panel/cell-info-panel.component';
import { ClusterInfoPanelComponent } from '../cluster-info-panel/cluster-info-panel.component';
import { CoOccurrencePanelComponent } from '../co-occurrence-panel/co-occurrence-panel.component';
import { RegulatoryTablesPanelComponent } from '../regulatory-tables-panel/regulatory-tables-panel.component';
import { ChromvarCorrelationPanelComponent } from '../chromvar-correlation-panel/chromvar-correlation-panel.component';
import { DifferentialMotifActivityPanelComponent } from '../differential-motif-activity-panel/differential-motif-activity-panel.component';
import { FootprintPanelComponent } from '../footprint-panel/footprint-panel.component';
import { DgeaPanelComponent } from '../dgea-panel/dgea-panel.component';
import { ContrastFeatureRef, GroupContrastPanelComponent } from '../group-contrast-panel/group-contrast-panel.component';
import { SpatialGradientPanelComponent } from '../spatial-gradient-panel/spatial-gradient-panel.component';
import { RegulatoryScoresPanelComponent } from '../regulatory-scores-panel/regulatory-scores-panel.component';
import { GrnEvaluationPanelComponent } from '../grn-evaluation-panel/grn-evaluation-panel.component';
// Deactivated for now (tab shows 'This feature will come.'): import { GrnEvaluationOnDemandPanelComponent } from '../grn-evaluation-on-demand-panel/grn-evaluation-on-demand-panel.component';
import { FurtherAttributesPanelComponent } from '../further-attributes-panel/further-attributes-panel.component';
import { SpatialCorrelationPanelComponent } from '../spatial-correlation-panel/spatial-correlation-panel.component';
import { LiveCorrelationDrawerComponent } from '../live-correlation-drawer/live-correlation-drawer.component';
import { CellFeature } from '../hexagon-view/cell-feature.types';
import { SpotShape } from '../hexagon-view/spot-geometry';
import { BinColorer } from '../hexagon-view/heatmap-bins';
import { isSpatialOrIdentifierKey, isUninformativeAttribute } from '../attribute-filters';
import { categoricalScale, ensurePaletteCovers, extendedPalette, globalCategoryColors, LEIDEN_CLUSTER_PALETTE } from '../categorical-palette';
import { PADJ_NEGLOG_CLIP, isPadjColumn, padjToNegLog10, pValueLegendLabel } from '../padj-transform';

// Material
import { MatButtonModule } from '@angular/material/button';
import { MatButtonToggleModule } from '@angular/material/button-toggle';
import { MatIconModule } from '@angular/material/icon';
import { MatTooltipModule } from '@angular/material/tooltip';
import { MatDialogModule } from '@angular/material/dialog';
import { MatProgressSpinnerModule } from '@angular/material/progress-spinner';
import { MatFormField } from '@angular/material/form-field';
import { MatOption } from '@angular/material/autocomplete';
import { MatLabel } from '@angular/material/form-field';
import { MatSelect } from '@angular/material/select';
import { TranslatePipe } from '../translate.pipe';
import { MatExpansionModule } from '@angular/material/expansion';
import { MatTableModule } from '@angular/material/table';
import { MatDividerModule } from '@angular/material/divider';
import { MatTabsModule } from '@angular/material/tabs';
import { MatTabChangeEvent, MatTabGroup, MatTab } from '@angular/material/tabs';
import { DomSanitizer, SafeResourceUrl } from '@angular/platform-browser';
import { MatInputModule } from '@angular/material/input';
import { MatCheckboxModule } from '@angular/material/checkbox';
import { NetworkBadgeComponent, RegulatoryNetworkFamily, RegulatoryNetworkInfo, regulatoryNetworkInfo } from '../network-badge/network-badge.component';
import { EdgeEvidencePanelComponent } from '../edge-evidence-panel/edge-evidence-panel.component';
import { groupingLabel } from '../grouping-labels';

const EMPTY_DGEA_LEVELS: string[] = [];
const EMPTY_DGEA_COMPARISONS: { [key: string]: any } = {};
const EMPTY_TABLE_DATA: TableData = {};
/** Stable empty list for a bound getter: a fresh [] on every change-detection pass changes the child's input each time. */
const EMPTY_CLUSTER_VALUES: (string | number)[] = [];
/** Per-spot columns that hold a cell type, in order of preference (first one the dataset has wins). */
const CELL_TYPE_PROPERTIES = ['cell_type', 'tangram_ct', 'c2l_top_coarse'];
/** Property names that denote a clustering / label: integer codes in such a column are categories. */
const CATEGORICAL_NAME_HINT = /(leiden|louvain|cluster|niche|domain|annotation|label|cell_?type)/i;

export { LEIDEN_CLUSTER_PALETTE };

/** The two-level tab grouping: each entry is one outer category tab, `tabs` lists the actual
 * (inner) tab labels it contains, in display order. Order here must match the template's outer
 * <mat-tab> order on both the main and compare sides -- jumpToTabByLabel/jumpToTab below use this
 * to find which category index a real tab label lives in, then which position within that
 * category's own inner mat-tab-group (see innerTabGroupsMain/innerTabGroupsCompare). */
const TAB_CATEGORIES: { category: string; tabs: string[] }[] = [
  { category: 'Cell & Cluster', tabs: ['Cell Information', 'Cluster Information', 'Further Attributes'] },
  { category: 'Gene & Pathway Activity', tabs: ['Gene Expression', 'Pathway Activity', 'DGEA', 'Group Contrast', 'Spatial Gradient'] },
  { category: 'Regulatory Activity (RNA)', tabs: ['TF Activity', 'Edge Evidence', 'ceRNA Module Activity'] },
  {
    category: 'ATAC / Multiome',
    // 'GRN Evaluation - On Demand' is hidden for now (see the template).
    tabs: ['Motif Activity', 'Footprints', 'GRN Evaluation'],
  },
  { category: 'Cell–Cell Communication', tabs: ['Ligand–Receptor Pairs', 'Ligand–Receptor Programs'] },
  { category: 'Spatial Correlation', tabs: ['Spatial Correlation'] },
];

@Component({
  selector: 'app-hexagon-plot',
  imports: [CommonModule, FormsModule, FilterableTableComponent, HexagonViewComponent, CellInfoPanelComponent, ClusterInfoPanelComponent, CoOccurrencePanelComponent, RegulatoryTablesPanelComponent, ChromvarCorrelationPanelComponent, DifferentialMotifActivityPanelComponent, FootprintPanelComponent, DgeaPanelComponent, GroupContrastPanelComponent, SpatialGradientPanelComponent, RegulatoryScoresPanelComponent, GrnEvaluationPanelComponent, FurtherAttributesPanelComponent, SpatialCorrelationPanelComponent, LiveCorrelationDrawerComponent, EdgeEvidencePanelComponent, MatButtonModule, MatButtonToggleModule, MatIconModule, MatTooltipModule, MatDialogModule, MatProgressSpinnerModule, MatFormField, MatLabel, MatOption, MatSelect, TranslatePipe, MatExpansionModule, MatTableModule, MatDividerModule, MatTabsModule, MatInputModule, MatCheckboxModule],
  standalone: true,
  templateUrl: './hexagon-plot.component.html',
  styleUrls: ['./hexagon-plot.component.scss'],
})
export class HexagonPlotComponent implements OnInit, OnDestroy, AfterViewInit {
  @ViewChild('mainTabGroup', { static: false }) tabGroup?: MatTabGroup;
  @ViewChild('dmaPanelMain') dmaPanelMain?: DifferentialMotifActivityPanelComponent;
  @ViewChild('dmaPanelCompare') dmaPanelCompare?: DifferentialMotifActivityPanelComponent;
  @ViewChild('contrastPanelMain') contrastPanelMain?: GroupContrastPanelComponent;
  @ViewChild('contrastPanelCompare') contrastPanelCompare?: GroupContrastPanelComponent;
  @ViewChild('gradientPanelMain') gradientPanelMain?: SpatialGradientPanelComponent;
  @ViewChild('gradientPanelCompare') gradientPanelCompare?: SpatialGradientPanelComponent;
  @ViewChild('compareTabGroup', { static: false }) tabGroupCompare?: MatTabGroup;
  /** One inner mat-tab-group per outer category tab (see TAB_CATEGORIES) -- '#innerTabGroupMain'
   * is reused on all 6 of the main side's category tabs, so this QueryList's order matches
   * TAB_CATEGORIES' order (Angular populates ViewChildren in template document order). Needed
   * because jumpToTabByLabel/jumpToTab now have to select the right category on the outer group
   * AND the right tab within that category's own inner group -- outerGroup._tabs alone (the old,
   * single-level lookup) only sees the 6 category tabs now, not the real tab labels inside them. */
  @ViewChildren('innerTabGroupMain') innerTabGroupsMain?: QueryList<MatTabGroup>;
  @ViewChildren('innerTabGroupCompare') innerTabGroupsCompare?: QueryList<MatTabGroup>;
  @ViewChild('cellInfoTab', { static: false, read: MatTab }) cellInfoTab?: MatTab;
  @ViewChild('clusterInfoTab', { static: false, read: MatTab }) clusterInfoTab?: MatTab;
  @ViewChild('cellInfoTabCompare', { static: false, read: MatTab }) cellInfoTabCompare?: MatTab;
  @ViewChild('clusterInfoTabCompare', { static: false, read: MatTab }) clusterInfoTabCompare?: MatTab;
  @ViewChild('mainDgeaPanel') mainDgeaPanel?: DgeaPanelComponent;
  @ViewChild('compareDgeaPanel') compareDgeaPanel?: DgeaPanelComponent;
  @ViewChild('mainView') mainView?: HexagonViewComponent;
  @ViewChild('compareView') compareView?: HexagonViewComponent;
  @ViewChild('mainClusterInfo') mainClusterInfo?: ClusterInfoPanelComponent;
  @ViewChild('compareClusterInfo') compareClusterInfo?: ClusterInfoPanelComponent;
  private _resizeHandler: any = null;
  // Removed manual subscription tracker - all subscriptions use takeUntil now
  footprintPlotUrls: SafeResourceUrl[] = [];
  footprintPlotUrlsCompare: SafeResourceUrl[] = [];
  onDemandFootprintUrls: SafeResourceUrl[] = [];
  onDemandFootprintUrlsCompare: SafeResourceUrl[] = [];
  availableMotifs: string[] = [];
  availableMotifsCompare: string[] = [];
  availableCellTypes: string[] = [];
  availableCellTypesCompare: string[] = [];
  footprintMotifs: string[] = [];
  footprintMotifsCompare: string[] = [];
  motifSearchQuery: string = '';
  motifSearchQueryCompare: string = '';
  footprintClusterBy: string = 'cell_type';
  footPrintClusterByCompare: string = 'cell_type';
  isComputingFootprint: boolean = false;
  isComputingFootprintCompare: boolean = false;
  footprintComputeError: string = '';
  footprintComputeErrorCompare: string = '';

  builtinDatasets$: Observable<Dataset[]>;
  uploadedDatasets$: Observable<Dataset[]>;
  tangram_Datasets$: Observable<Dataset[]>;
  selectedDataset: Dataset | null = null;
  selectedDatasetCompare: Dataset | null = null;
  /** Stable bound reference passed to both HexagonViewComponent instances as
   * [propertyAvailableFn], since passing `this.propertyAvailable` directly would lose its
   * `this` binding once invoked from the child. */
  public propertyAvailableBound = (prop: string, isCompare: boolean): boolean =>
    this.propertyAvailable(prop, isCompare);
  /** Same reasoning as propertyAvailableBound, one per side since GrnEvaluationPanelComponent/
   * GrnEvaluationOnDemandPanelComponent's getImageUrl @Input() takes only imageName, not compare. */
  /**
   * The one place that decides the colour of every category of a categorical property: the map's fill, its legend, the Cluster
   * panel's list and the "Outline by" lines all use it, so a category has the same colour everywhere. `values` are the raw
   * values of ALL cells for that property (a cell without a value counts as a category too, as "null"/"nan": it is on the map,
   * and leaving it out changed which colours the other categories get). The colormap stored with the data (meta.category_colors)
   * wins; the rest come from the label-based palette (Leiden ids: index-based).
   */
  private categoricalColors(values: unknown[], prop: string, compare: boolean): { domain: string[]; colors: string[] } {
    const domain = this.sortCategoriesMeaningfully([...new Set(values.map((v) => String(v)))]);
    const basePalette = prop === 'leiden' ? LEIDEN_CLUSTER_PALETTE : d3.schemeSet2;
    const own = ((compare ? this.metaCompare : this.meta) as any)?.['category_colors']?.[prop] as Record<string, string> | undefined;
    const generated = prop === 'leiden'
      ? extendedPalette(basePalette, Math.max(256, domain.length))
      : globalCategoryColors(domain, basePalette);
    return { domain, colors: domain.map((c, i) => own?.[c] ?? generated[i]) };
  }

  /** The Group Contrast panels colour their groups like the map (distribution plot). */
  readonly contrastColorsMain = (col: string): Record<string, string> => this.categoryColorMap(col, false);
  readonly contrastColorsCompare = (col: string): Record<string, string> => this.categoryColorMap(col, true);

  /** Category -> colour of a categorical property, exactly as the map colours it: what the "Outline by" selector draws its lines in. */
  public categoryColorMap(prop: string, compare: boolean): Record<string, string> {
    const { domain, colors } = this.categoricalColors(
      this.allMapCells(compare).map((f) => this.extractViewValue(f, prop, compare)), prop, compare);
    const out: Record<string, string> = {};
    domain.forEach((c, i) => { out[c] = colors[i]; });
    return out;
  }
  public outlineColorsBound = (prop: string): Record<string, string> => this.categoryColorMap(prop, false);
  public outlineColorsBoundCompare = (prop: string): Record<string, string> => this.categoryColorMap(prop, true);
  public grnImageUrlBound = (imageName: string): string => this.getGrnImageUrl(imageName, false);
  public grnImageUrlBoundCompare = (imageName: string): string => this.getGrnImageUrl(imageName, true);

  compareMode: boolean = false;
  isLiveDrawerOpen: boolean = false;

  public toggleLiveDrawer(): void {
    const opening = !this.isLiveDrawerOpen;
    this.isLiveDrawerOpen = opening;
    if (!opening && this.bivariateFromDrawer && this.selectedView === 'bivariate_overlay') this.restoreMainFromBivariate();
    this.bivariateFromDrawer = false;
    if (opening) {
      // getActiveFeatureId() prefers lastActiveFeatureMain/Compare over deriving from the
      // current selectedView/selectedCompareView -- a pin from an earlier "Compare on Spatial
      // Map"/bivariate action (applySpatialCompareSync, which sets isLiveDrawerOpen directly, not
      // through this method) can otherwise persist indefinitely and resurface here on a later,
      // unrelated "Show Correlation" click, showing a stale gene/feature instead of whatever the
      // Color/Compare hexagons by dropdowns are actually set to right now.
      this.lastActiveFeatureMain = null;
      this.lastActiveFeatureCompare = null;
    }
  }

  // Track component destruction to avoid setting state on an unmounted component
  private destroy$ = new Subject<void>();

  constructor(
    private router: Router,
    private http: HttpClient,
    private sessionService: SessionService,
    private geoDataService: GeoDataService,
    private translationService: TranslationService,
    private datasetService: DatasetService,
    private pathsService: PathsService,
    private sanitizer: DomSanitizer,
    public infoService: InfoService,
    private geneSymbolService: GeneSymbolService,
    private cdr: ChangeDetectorRef,
  ) {

    // Setup dataset observables
    this.builtinDatasets$ = this.datasetService.availableDatasets$.pipe(
      map(datasets => datasets.filter(d => d.type === 'builtin'))
    );
    this.uploadedDatasets$ = this.datasetService.availableDatasets$.pipe(
      map(datasets => datasets.filter(d => d.type === 'uploaded'))
    );
    this.tangram_Datasets$ = this.datasetService.availableDatasets$.pipe(
      map(datasets => datasets.filter(d =>
        d.type === 'uploaded' &&
        Boolean(d.tangram_adata_path) &&
        d.tangram_adata_path !== d.adata_path
      ))
    );

  }


  // Define to use Math functions in the html template
  public Math = Math;

  // GeoJson
  public dataPath = DEFAULT_PATHS.hexagonPath;
  public compareDataPath = DEFAULT_PATHS.hexagonPath;
  public dataSetTitle =
    this.dataPath.split('/').pop()?.replace('.geojson', '') || 'Hexagon Plot';

  // svg/g/g_compare/svg_compare/g_paths(*)/baseLayer/detailLayer/currentTransform/
  // currentPathGenerator/detailSize/detailVisible/detailScreenPos/keydownHandler all moved into
  // HexagonViewComponent (accessed here via the mainView/compareView @ViewChild refs where the
  // parent still needs them — see getViewVariablesToUpdate/updateHexColors).

  // ======= Xenium performance state (still parent-owned: computed in loadAndRenderData,
  // read by both the parent's updateHexColors and passed to HexagonViewComponent.renderHexagons) =======
  private fullFeatures: CellFeature[] = [];
  private isXenium = false;
  /** Compare-side counterparts: all cells of the compare dataset (compareFeatures is the
   * downsampled subset drawn on its base layer) and whether it is drawn downsampled + magnifier. */
  private fullCompareFeatures: CellFeature[] = [];
  private isXeniumCompare = false;
  /**
   * Compare mode extent handling. false (default): each map fits its own section, which is what
   * two different sections need to be readable at all. true ("Same scale" button): both maps use
   * the same microns-per-pixel, each centered on its own section, so section size/shape and cell
   * density can be compared directly.
   */
  public compareSameScale = false;

  /** Spot shape on both maps (see hexagon-view/spot-geometry.ts); remembered per browser. */
  public spotShape: SpotShape = HexagonPlotComponent.loadSpotShape();

  private static loadSpotShape(): SpotShape {
    try {
      return localStorage.getItem('swarm.spotShape') === 'circle' ? 'circle' : 'tile';
    } catch {
      return 'tile';
    }
  }


  public selectedCell: CellFeature | null = null;
  public selectedCellCompare: CellFeature | null = null;
  /** The active "cluster" value for whichever categorical property is currently colored-by —
   * a Leiden cluster id (number) when selectedView === 'leiden', or any other categorical
   * property's raw value (e.g. a cell_type string) otherwise. */
  public selectedCluster: string | number | null = null;
  public selectedClusterCompare: string | number | null = null;

  public selectedView = 'regulatory_scores';
  public selectedCompareView: string = 'regulatory_scores';

  /** selectedView as it was just before onApplyBivariateColor overwrote it with the synthetic
   * 'bivariate_overlay' value, so toggling bivariate coloring back off can restore the real
   * property instead of leaving selectedView (and therefore the legend renderLegend builds from
   * it) stuck on 'bivariate_overlay'. */
  private preBivariateSelectedView: string | null = null;

  /** One-shot guard covering onColorbyPropertyChange's own jumpToTabByLabel call when it was asked
   * to preserveFeaturePin: switching the *outer* category tab (see TAB_CATEGORIES) fires
   * onCategoryTabChange, which re-invokes onTabChange/onTabColorChange for the newly-revealed
   * inner tab's already-active tab -- and THAT nested call goes through this same function again,
   * with its own default preserveFeaturePin=false, immediately wiping the pin the outer call was
   * specifically asked to keep (e.g. applySpatialCompareSync's two protected calls). Armed right
   * before the jump that can trigger this cascade and disarmed on the next macrotask -- long enough
   * to cover both a same-tick and a next-microtask (selectedTabChange) emission, short enough to
   * never bleed into a later, genuinely unrelated user tab click. */
  private tabJumpPreservesFeaturePin = false;

  public selectedItemByView: { [view: string]: string | null } = {};
  public selectedItemByViewCompare: { [view: string]: string | null } = {};

  /** Last obsm column loaded into each view's map property (e.g. tf_activity -> 'tf_activity_padj_ulm').
   * Score and padj columns share one property, so this is how the map knows a view holds padj. */
  private loadedColumnByView: { [view: string]: string } = {};
  private loadedColumnByViewCompare: { [view: string]: string } = {};
  /** The table row (gene, TF, motif, pathway, ligand-receptor pair, ...) last painted into each view's map
   * property: the legend names it, so it is clear which row the colours show. */
  private loadedItemByView: { [view: string]: string } = {};
  private loadedItemByViewCompare: { [view: string]: string } = {};

  /** True when the map is currently coloured by an adjusted p-value column (shown as -log10). */
  public isPadjView(compare: boolean = false, view?: string): boolean {
    const v = view ?? (compare ? this.selectedCompareView : this.selectedView);
    const col = (compare ? this.loadedColumnByViewCompare : this.loadedColumnByView)[v];
    return isPadjColumn(col);
  }

  public regulatoryScoreDisplayMode: 'raw' | 'moranI' | 'gearyC' = 'raw';
  public regulatoryScoreDisplayModeCompare: 'raw' | 'moranI' | 'gearyC' = 'raw';

  public selectedGeneSetGenie3: string | null = null;
  public selectedGeneSetGenie3Compare: string | null = null;
  public selectedGeneSetSpongeCompare: string | null = null;
  public selectedGeneSetSponge: string | null = null;
  public selectedRegulatoryScore: string | null = null;
  public selectedRegulatoryScoreCompare: string | null = null;
  public selectedGeneExpressionMain: string | null = null;
  public selectedGeneExpressionCompare: string | null = null;
  private lastActiveFeatureMain: { id: string; name: string } | null = null;
  private lastActiveFeatureCompare: { id: string; name: string } | null = null;
  private regulatoryObsmKeysMain: string[] = [];
  private regulatoryObsmKeysCompare: string[] = [];

  // Data sources for the two tables
  public genie3RawData: TableData = {};
  public spongeRawData: TableData = {};
  public genie3RawDataCompare: TableData = {};
  public spongeRawDataCompare: TableData = {};

  // Column lists for the two tables
  public genie3Elements: string[] = [];
  public spongeElements: string[] = [];
  public genie3ElementsCompare: string[] = [];
  public spongeElementsCompare: string[] = [];

  private previousGeneSetGenie3: string | null = null;
  private previousGeneSetSponge: string | null = null;
  private previousGeneSetGenie3Compare: string | null = null;
  private previousGeneSetSpongeCompare: string | null = null;
  private requestTokens: { [key: string]: number } = {};

  private geneDomainToken: number = 0;
  private geneDomainCache = new Map<string, { min: number; max: number; expiresAt: number }>();
  private geneDomainCacheTtlMs: number = 10 * 60 * 1000;
  private sharedGeneExpressionDomain: { min: number; max: number } | null = null;
  private sharedGeneExpressionContextKey: string | null = null;
  public dgeaReady: boolean = false;
  public dgeaReadyCompare: boolean = false;

  public selectedInterval: number = 0;
  public selectedIntervalCompare: number = 0;

  public features: CellFeature[] = [];
  public compareFeatures: CellFeature[] = [];

  public meta: { [key: string]: any } = {};
  public metaCompare: { [key: string]: any } = {};

  // Selected groups for the DGEA comparison (bound to the dropdowns)
  public selectedDgeaObsCol: string = 'cell_type';
  public selectedDgeaObsColCompare: string = 'cell_type';
  public selectedDgeaGroup1: string | null = null;
  public selectedDgeaGroup1Compare: string | null = null;
  public selectedDgeaGroup2: string | null = null;
  public selectedDgeaGroup2Compare: string | null = null;
  public dgeaVsAll: boolean = false;
  public dgeaVsAllCompare: boolean = false;


  public clusterCells: CellFeature[] = [];
  /** Which column the cluster panel's cell type distribution was computed from ('' = none). */
  public clusterCellTypeProperty = '';
  /** Column the user picked in the Cluster panel's distribution dropdown ('' = the dataset's cell-type column). */
  private clusterDistributionChoice = '';
  private compareClusterDistributionChoice = '';
  public compareClusterCellTypeProperty = '';
  public clusterCellsCompare: CellFeature[] = [];
  public clusterCellTypes: {
    type: string;
    count: number;
    percentage: string;
  }[] = [];
  public clusterCellTypesCompare: {
    type: string;
    count: number;
    percentage: string;
  }[] = [];
  public clusterCentralityAvg: {
    degree_centrality: number;
    average_clustering: number;
    closeness_centrality: number;
  } = {
      degree_centrality: 0,
      average_clustering: 0,
      closeness_centrality: 0,
    };
  public clusterCentralityAvgCompare: {
    degree_centrality: number;
    average_clustering: number;
    closeness_centrality: number;
  } = {
      degree_centrality: 0,
      average_clustering: 0,
      closeness_centrality: 0,
    };


  public compareClusterCells: CellFeature[] = [];
  public compareClusterCellTypes: {
    type: string;
    count: number;
    percentage: string;
  }[] = [];
  public compareClusterCentralityAvg: {
    degree_centrality: number;
    average_clustering: number;
    closeness_centrality: number;
  } = {
      degree_centrality: 0,
      average_clustering: 0,
      closeness_centrality: 0,
    };


  // GRN network and genesets

  public genie3Network: genie3RegGraphConnection[] = [];
  public spongeNetwork: spongeRegGraphConnection[] = [];

  public genie3NetworkCompare: genie3RegGraphConnection[] = [];
  public spongeNetworkCompare: spongeRegGraphConnection[] = [];

  public geneSetsGenie3: { [regulator: string]: string[] } = {};
  public geneSetsSponge: { [regulator: string]: string[] } = {};

  public genie3Width: number = 600;
  public genie3WidthCompare: number = 600;
  public spongeWidth: number = 600;
  public spongeWidthCompare: number = 600;

  // Slider params
  public genie3WeightCutoff: number = 0.5;
  public spongePValueCutoff: number = 0.05;
  public genie3MinEdges: number = 25;
  public spongeMinEdges: number = 25;
  public genie3SliderData: { step: number; min_border: number; max_border: number; default_value: number } | null = null;
  public spongeSliderData: { step: number; min_border: number; max_border: number; default_value: number } | null = null;

  public genie3WeightCutoffCompare: number = 0.5;
  public spongePValueCutoffCompare: number = 0.05;
  public genie3MinEdgesCompare: number = 25;
  public spongeMinEdgesCompare: number = 25;
  public spongeSliderDataCompare: { step: number; min_border: number; max_border: number; default_value: number } | null = null;
  public genie3SliderDataCompare: { step: number; min_border: number; max_border: number; default_value: number } | null = null;


  // Loading screen trackers
  public isLoadingHexagons: boolean = true;
  public isLoadingCompare: boolean = false;
  private mainMapLoadingCount: number = 0;
  private compareMapLoadingCount: number = 0;
  public isLoadingSponge: boolean = false;
  public isLoadingGenie3: boolean = false;
  public isLoadingGenie3Compare: boolean = false;
  public isLoadingSpongeCompare: boolean = false;

  public isLoadingRegulatoryScores: boolean = false; // Track regulatory scores fetches during init
  public isLoadingRegulatoryScoresCompare: boolean = false; // Track regulatory scores fetches during init for compare view
  public isAppInitializing: boolean = true; // Only for initial app load

  public setMapLoading(loading: boolean, compare: boolean = false): void {
    if (compare) {
      if (loading) {
        this.compareMapLoadingCount++;
      } else {
        this.compareMapLoadingCount = Math.max(0, this.compareMapLoadingCount - 1);
      }
      this.isLoadingCompare = this.compareMapLoadingCount > 0;
    } else {
      if (loading) {
        this.mainMapLoadingCount++;
      } else {
        this.mainMapLoadingCount = Math.max(0, this.mainMapLoadingCount - 1);
      }
      this.isLoadingHexagons = this.mainMapLoadingCount > 0;
    }
  }

  public onTableLoadingChange(event: { loading: boolean; isCompare: boolean }): void {
    this.setMapLoading(event.loading, event.isCompare);
  }

  // Returns true if initial map loading is in progress (ONLY for first time)
  public get isInitializing(): boolean {
    return this.isAppInitializing && this.isLoadingHexagons;
  }

  // Co-occurrence table
  public coOccurrenceData: number[] = [];
  public coOccurrenceThreshold: number = 0.5;
  public maxInterval: number = 49;
  public clusterCount: number = 10;
  // Leiden cluster ids available for this dataset, for the cluster-select dropdown.
  public availableClusterIds: number[] = [];

  // Compare Co-occurrence table
  public compareCoOccurrenceData: number[] = [];
  public compareCoOccurrenceThreshold: number = 0.5;
  public maxIntervalCompare: number = 49;
  public clusterCountCompare: number = 10;
  public availableClusterIdsCompare: number[] = [];

  public currentDataSetSupportsCompare: boolean = true;

  public colorableProperties: string[] = [
    'cell_type',
    'leiden',
    'degree_centrality',
    'average_clustering',
    'closeness_centrality',
  ];

  public colorablePropertiesCompare: string[] = [
    'cell_type',
    'leiden',
    'degree_centrality',
    'average_clustering',
    'closeness_centrality',
  ];

  public geneSetsGenie3Compare: { [regulator: string]: string[] } = {};
  public geneSetsSpongeCompare: { [regulator: string]: string[] } = {};

  // keep track of which properties actually have any data available; used to
  // disable/grey‑out menu items and tabs instead of hiding them abruptly.
  public propertyAvailability: { [prop: string]: boolean } = {};
  public propertyAvailabilityCompare: { [prop: string]: boolean } = {};

  public leidenCentralityProps = [
    'degree_centrality',
    'average_clustering',
    'closeness_centrality',
  ];

  public groupedProperties: { key: string; value: string[] }[] | null = null;
  public groupedPropertiesCompare: { key: string; value: string[] }[] | null = null;

  public ligandReceptorScores: {
    [col: string]: { [index: string]: string | number };
  } | null = null;
  public compareShowGlobalLigandReceptorScores: boolean = true;
  public showMoranI: boolean = true;
  public compareShowMoranI: boolean = true;
  /** Shared by reference with both the Moran's I and Geary's C <app-table>s in the Gene
   * Expression tab (see ChromvarCorrelationPanelComponent for the same pattern) so filtering/
   * sorting survives the showMoranI toggle instead of resetting when the table is swapped. */
  public geneExpressionSharedFilters: { [col: string]: string } = {};
  public geneExpressionSharedSortState: { column: string | null; asc: boolean } = { column: null, asc: true };
  public geneExpressionSharedFiltersCompare: { [col: string]: string } = {};
  public geneExpressionSharedSortStateCompare: { column: string | null; asc: boolean } = { column: null, asc: true };
  // Categorical scale for cell_type and other non-leiden categorical properties.
  // All four ordinal scales start with their original palette (Set2 / LEIDEN_CLUSTER_PALETTE) and
  // continue with generated, mutually distinct colors instead of wrapping around -- see
  // categorical-palette.ts.
  public colorScale = categoricalScale(d3.schemeSet2);
  public leidenColorScale = categoricalScale(LEIDEN_CLUSTER_PALETTE);
  public continuousColorScale = d3.scaleSequential(d3.interpolateYlOrRd).clamp(true);
  // Separate scales for the compare view to avoid cross-contamination
  public colorScaleCompare = categoricalScale(d3.schemeSet2);
  public leidenColorScaleCompare = categoricalScale(LEIDEN_CLUSTER_PALETTE);
  // Yellow continuous color palette
  public continuousColorScaleCompare = d3.scaleSequential(d3.interpolateYlOrRd).clamp(true);
  public currentLegendDomain: any[] = [];
  public currentLegendType: 'continuous' | 'categorical' = 'categorical';
  public mainLegendInfo: MapLegendInfo | null = null;

  // Comparison

  public currentCompareLegendType: 'continuous' | 'categorical' = 'categorical';
  public currentLegendDomainCompare: any[] = [];
  public compareLegendInfo: MapLegendInfo | null = null;

  public tfGraphLoading: boolean = false;
  public tfGraphLoadingCompare: boolean = false;
  public selectedGrnView: 'peak_stats' | 'motif_stats' | 'tf_graph' = 'tf_graph';
  public selectedGrnViewCompare: 'peak_stats' | 'motif_stats' | 'tf_graph' = 'tf_graph';

  private tfGraph: tfGraphData | null = null;
  private tfGraphCompare: tfGraphData | null = null;

  // On-demand GRN evaluation
  public onDemandGrnParams = {
    obsKey: 'cell_type',
    cluster: '0',
    name: 'GRN_Evaluation',
    geneSet: '',
    usePriorGrn: false,
  };
  public onDemandGrnParamsCompare = {
    obsKey: 'cell_type',
    cluster: '0',
    name: 'GRN_Evaluation',
    geneSet: '',
    usePriorGrn: false,
  };
  public isComputingOnDemandGrn = false;
  public isComputingOnDemandGrnCompare = false;
  public onDemandGrnError = '';
  public onDemandGrnErrorCompare = '';

  public onDemandOutputPath: string | null = null;
  public onDemandOutputPathCompare: string | null = null;

  // Main View - GRN Evaluation Results
  public onDemandGrnRuns: string[] = [];
  public selectedOnDemandRun: string | null = null;
  public grnGraphFilter: 'prior' | 'extended' | 'full' = 'full';
  public grnGraphData: any = null;
  public grnGraphDataPrior: any = null;
  public grnGraphDataExtended: any = null;
  public grnGraphDataFull: any = null;
  public grnPlots: { [directory: string]: string[] } = {};
  public grnPeakStats: any = null;
  public grnMotifStats: any = null;

  public isLoadingGrnGraph: boolean = false;
  public isLoadingGrnGraphPrior: boolean = false;
  public isLoadingGrnGraphExtended: boolean = false;
  public isLoadingGrnGraphFull: boolean = false;
  public isLoadingGrnRuns: boolean = false;
  public isLoadingGrnPlots: boolean = false;
  public isLoadingGrnStats: boolean = false;
  public grnTabError: string | null = null;

  // Compare View - GRN Evaluation Results (separate properties for independence)
  public onDemandGrnRunsCompare: string[] = [];
  public selectedOnDemandRunCompare: string | null = null;
  public grnGraphFilterCompare: 'prior' | 'extended' | 'full' = 'full';
  public grnGraphDataCompare: any = null;
  public grnGraphDataPriorCompare: any = null;
  public grnGraphDataExtendedCompare: any = null;
  public grnGraphDataFullCompare: any = null;
  public grnPlotsCompare: { [directory: string]: string[] } = {};
  public grnPeakStatsCompare: any = null;
  public grnMotifStatsCompare: any = null;

  public isLoadingGrnRunsCompare: boolean = false;
  public isLoadingGrnGraphCompare: boolean = false;
  public isLoadingGrnGraphPriorCompare: boolean = false;
  public isLoadingGrnGraphExtendedCompare: boolean = false;
  public isLoadingGrnGraphFullCompare: boolean = false;
  public isLoadingGrnPlotsCompare: boolean = false;
  public isLoadingGrnStatsCompare: boolean = false;
  public grnTabErrorCompare: string | null = null;


  public repaintBothViews(): void {
    this.updateHexColors();
    if (this.compareMode) {
      this.updateHexColors('#hexbin-compare');
    }
  }


  ngOnInit(): void {
    // The regulatory network graphs are drawn imperatively with d3, so they keep whatever
    // labels were resolvable at draw time. The symbol map is fetched asynchronously when a
    // dataset is selected and can land after a graph has already been drawn from Ensembl ids
    // — redraw when it does, or the graph stays unreadable until the next interaction.
    this.geneSymbolService.changed$
      .pipe(takeUntil(this.destroy$))
      .subscribe(() => {
        try {
          this.resortGeneSetElements();
          this.redrawRegulatoryGraphs();
        } catch (err) {
          console.warn('[GeneSymbols] relabel pass failed; leaving current labels in place', err);
        }
      });

    // Initialize with default builtin dataset if no dataset is selected
    this.datasetService.availableDatasets$
      .pipe(
        takeUntil(this.destroy$)
      )
      .subscribe(datasets => {
        console.log('Available datasets:', datasets);
        // Auto-select a dataset if none is selected: the first built-in one, else the first upload
        // (with the dataset registry on, a session may hold only its own uploads)
        if (datasets.length > 0 && !this.selectedDataset) {
          const firstDataset = datasets.find(d => d.type === 'builtin') ?? datasets[0];
          this.selectedDataset = firstDataset;
          this.datasetService.selectDataset(firstDataset);
        } else if (datasets.length === 0 && !this.selectedDataset && this.datasetService.datasetsLoaded) {
          // This session has no dataset yet (dataset registry on): end the startup spinner, whose
          // overlay covers the whole page, the Load datasets dialog and button included. The first
          // dataset loaded later shows it again while its map loads.
          this.isLoadingHexagons = false;
        }
      });

    // --- MAIN DATASET LISTENER ---
    this.datasetService.selectedDataset$
      .pipe(takeUntil(this.destroy$))
      .subscribe(dataset => {
        this.selectedDataset = dataset;
        if (dataset) {
          const dsType = dataset?.dataset_type?.toLowerCase();
          this.dataPath = dataset.geojson_path || '';
          this.features = [];
          this.meta = {};
          this.updatePathsFromDataset(dataset, false);
          // Note: updatePathsFromDataset triggers the pathsService listener,
          // which handles the actual D3 loading for the main view.
        } else {
          this.pathsService.updatePaths({ adataPath: undefined }, false);
          this.dataPath = '';
        }
      });

    // --- COMPARE DATASET LISTENER ---
    this.datasetService.selectedDatasetCompare$
      .pipe(takeUntil(this.destroy$))
      .subscribe(dataset => {
        this.selectedDatasetCompare = dataset;
        if (dataset && this.compareMode) {
          // Prepare the state
          this.compareDataPath = dataset.geojson_path || '';
          this.compareFeatures = [];
          this.metaCompare = {};
          this.regulatoryObsmKeysCompare = [];

          this.updatePathsFromDataset(dataset, true);
          // Trigger the reload
          this.reloadComparisonView();

        } else if (!dataset && this.compareMode) {
          this.pathsService.updatePaths({ adataPath: undefined }, true);
          this.compareDataPath = '';
          d3.select('#hexbin-compare').selectAll('svg').remove();
        }
      });

    this.isLoadingHexagons = true;
    // Subscribe to path changes with proper cleanup
    this.pathsService.paths$
      .pipe(takeUntil(this.destroy$))
      .subscribe(paths => {
        if (!paths || (!paths.hexagonPath && !paths.adataPath)) return;

        const hexagonPath = paths.hexagonPath || DEFAULT_PATHS.hexagonPath;

        if (hexagonPath) {
          this.isLoadingHexagons = true; // 1. Turn on spinner
          this.dataPath = hexagonPath;

          d3.select('#hexbin').selectAll('svg').remove();
          this.footprintPlotUrls = [];
          this.onDemandFootprintUrls = [];
          this.availableMotifs = [];
          this.availableCellTypes = [];
          this.footprintMotifs = [];
          this.motifSearchQuery = '';
          this.footprintComputeError = '';

          // 2. Yield to browser to paint spinner, then do the heavy lifting
          setTimeout(() => {
            this.mainView?.createHexagonPlot();
            this.loadAndRenderData(this.dataPath);
            this.renderFootprintPlots(this.selectedDataset);
          }, 50);
        } else {
          console.warn('✗ No hexagon path available');
        }
      });
  }

  ngOnDestroy(): void {

    this.destroy$.next();
    this.destroy$.complete();

    // Remove resize listener if added
    try {
      if (this._resizeHandler) window.removeEventListener('resize', this._resizeHandler as any);
    } catch (e) { }
    // keydownHandler cleanup now happens in HexagonViewComponent's own ngOnDestroy.
  }

  ngAfterViewInit(): void {
    this._resizeHandler = () => this.updateTabPagination();
    window.addEventListener('resize', this._resizeHandler);
  }

  onDatasetSelected(dataset: Dataset | null, isCompare: boolean = false): void {
    // The legend names the table row on the map: a row of the old dataset must not stay on the new one.
    if (isCompare) {
      this.loadedItemByViewCompare = {};
    } else {
      this.loadedItemByView = {};
    }
    if (isCompare) {
      // Just emit to the service. The listener in ngOnInit will catch it.
      this.datasetService.selectDatasetCompare(dataset);
    } else {
      // Just emit to the service.
      this.datasetService.selectDataset(dataset);
    }
  }

  // Looked up by id (stable regardless of which component renders the div) rather than
  // @ViewChild, since these containers now live inside RegulatoryScoresPanelComponent's own
  // template — a parent's @ViewChild cannot reach into a child component's template.
  private updateGraphWidths(compare: boolean = false): void {
    const genie3El = document.getElementById(compare ? 'aucell_graph_genie3_compare' : 'aucell_graph_genie3');
    const spongeEl = document.getElementById(compare ? 'aucell_graph_sponge_compare' : 'aucell_graph_sponge');

    if (genie3El) {
      if (compare) this.genie3WidthCompare = genie3El.clientWidth || 600;
      else this.genie3Width = genie3El.clientWidth || 600;
    }
    if (spongeEl) {
      if (compare) this.spongeWidthCompare = spongeEl.clientWidth || 600;
      else this.spongeWidth = spongeEl.clientWidth || 600;
    }
  }

  public onRegulatoryGraphsPanelOpened(compare: boolean = false): void {
    // Wait for lazy expansion-panel content to be attached to the DOM.
    setTimeout(() => {
      this.updateGraphWidths(compare);

      if (compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3) {
        this.updateSubgraphGenie3(compare);
      }

      if (compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge) {
        this.updateSubgraphSponge(compare);
      }
    }, 0);
  }

  // Handle tangram dataset selection - use tangram_adata_path if available
  onDatasetTangramSelected(dataset: Dataset | null, isCompare: boolean = false): void {
    if (!dataset || !dataset.tangram_adata_path) return;

    // Create a modified dataset with tangram path
    const tangramDataset: Dataset = {
      ...dataset,
      adata_path: dataset.tangram_adata_path
    };

    if (isCompare) {
      this.selectedDatasetCompare = tangramDataset;
      this.datasetService.selectDatasetCompare(tangramDataset);
      this.updatePathsFromDataset(tangramDataset, true);
      this.reloadComparisonView();
    } else {
      this.selectedDataset = tangramDataset;
      this.datasetService.selectDataset(tangramDataset);
      this.updatePathsFromDataset(tangramDataset, false);
      this.reloadHexagons();
    }

    this.refreshSharedGeneExpressionDomain();
  }

  reloadHexagons(): void {
    if (this.dataPath) {
      this.isLoadingHexagons = true;
      // Clear existing hexagons
      d3.select('#hexbin').selectAll('svg').remove();
      // Load and render new data
      this.mainView?.createHexagonPlot();
      this.loadAndRenderData(this.dataPath);
    }
  }

  reloadComparisonView(): void {
    if (this.selectedDatasetCompare && this.compareMode) {
      this.isLoadingCompare = true;
      // Clear existing compare hexagons
      d3.select('#hexbin-compare').selectAll('svg').remove();

      // Yield to the browser's paint cycle so the spinner appears
      setTimeout(() => {
        this.loadAndRenderData(this.compareDataPath, true);
      }, 50);
    }
  }

  private updatePathsFromDataset(dataset: Dataset, isCompare: boolean = false): void {
    this.pathsService.updatePaths({
      adataPath: dataset.adata_path,
      genieFiltPath: dataset.genie_network_path,
      spongeFiltPath: dataset.sponge_network_path,
      hexagonPath: dataset.geojson_path,
    }, isCompare);
  }

  // Track Tab pagination state to change to view accordingly
  private updateTabPagination(): void {
    try {
      if (this.tabGroup && (this.tabGroup as any)._header && typeof (this.tabGroup as any)._header.updatePagination === 'function') {
        (this.tabGroup as any)._header.updatePagination();
      } else if (this.tabGroup && typeof (this.tabGroup as any)._updatePagination === 'function') {
        (this.tabGroup as any)._updatePagination();
      }
    } catch (e) {
      // ignore
    }
  }

  public activeTabLabel = 'Cell Information';
  public activeTabLabelCompare = 'Cell Information';

  public isClusterInfoTabActive(compare: boolean = false): boolean {
    const label = compare ? this.activeTabLabelCompare : this.activeTabLabel;
    return label === 'Cluster Information';
  }

  public syncClusterHighlight(compare: boolean = false): void {
    const isComp = compare;
    const targetView = isComp ? this.compareView : this.mainView;

    if (this.isActiveCategorical(isComp)) {
      let clusterId = isComp ? this.selectedClusterCompare : this.selectedCluster;
      if (clusterId === null) {
        this.autoSelectDefaultCluster(isComp);
        clusterId = isComp ? this.selectedClusterCompare : this.selectedCluster;
      }
      if (clusterId !== null) {
        targetView?.extendCluster(clusterId);
      }
    } else {
      targetView?.resetClusterExtension();
    }
  }

  public getTabLabelForProperty(property: string, compare: boolean = false): string {
    const prop = (property || '').toLowerCase();

    if (prop === 'leiden') {
      return 'Cluster Information';
    }
    if (prop === 'cell_type') {
      return 'Cell Information';
    }
    if (prop.endsWith('_sponge')) {
      return 'ceRNA Module Activity';
    }
    if (prop.endsWith('_genie3')) {
      return 'TF Activity';
    }
    if (prop === 'regulatory_scores' || prop.includes('regulatory_score')) {
      return this.selectedRegulatoryNetwork(compare) === 'sponge' ? 'ceRNA Module Activity' : 'TF Activity';
    }
    if (prop === 'co_occurrence' || this.leidenCentralityProps.includes(prop)) {
      return 'Cluster Information';
    }
    if (prop === 'gene_expression') {
      return 'Gene Expression';
    }
    if (prop.includes('cell_comp_tf_activity')) {
      // A section of the TF Activity tab since 2026-12-20
      return 'TF Activity';
    }
    if (prop.includes('ligand_receptor') || prop.startsWith('liana')) {
      // Pairs and Programs (NMF factors) colour the same map view: stay on Programs while it is open
      // (the map shows a program, or the Programs tab is the open one)
      const active = compare ? this.activeTabLabelCompare : this.activeTabLabel;
      return prop.toLowerCase().includes('nmf') || this.ligandReceptorMapShowsProgram(compare) || active === 'Ligand–Receptor Programs'
        ? 'Ligand–Receptor Programs' : 'Ligand–Receptor Pairs';
    }
    if (prop === 'tf_activity') {
      return 'TF Activity';
    }
    if (prop === 'pathway_activity') {
      return 'Pathway Activity';
    }
    if (prop === 'dgea') {
      return 'DGEA';
    }
    if (prop.includes('chromvar') || prop.includes('moran') || prop.includes('geary') || prop.includes('diff_motif')) {
      return 'Motif Activity';
    }
    if (prop.includes('footprint')) {
      return 'Footprints';
    }
    if (prop.includes('grn')) {
      return 'GRN Evaluation';
    }
    return 'Further Attributes';
  }

  /** Whether the map's ligand–receptor view shows a communication program (an NMF factor) rather than a pair:
   * both tabs of Cell–Cell Communication colour the same view, ligand_receptor_relationships. */
  private ligandReceptorMapShowsProgram(compare: boolean = false): boolean {
    const shown = this.shownItemForView('ligand_receptor_relationships', compare)?.replace(/^["']+|["']+$/g, '');
    if (!shown) return false;
    const factors = (compare ? this.metaCompare : this.meta)?.['nmf_factors'];
    const names: string[] = Array.isArray(factors) ? factors.map(String)
      : factors && typeof factors === 'object' ? Object.keys(factors) : [];
    return names.includes(shown);
  }

  // ---- Regulatory Activity (RNA): TF Activity method switch, ceRNA tab, network badge ----

  /** Method last chosen on the TF Activity switch, per side; null = default (enrichment if present). */
  private tfMethodPreference: { main: 'enrichment' | 'ulm' | null; compare: 'enrichment' | 'ulm' | null } = { main: null, compare: null };

  /** Network of the selected regulatory score: 'sponge' for a *_sponge score, else 'genie3'. */
  public selectedRegulatoryNetwork(compare: boolean = false): 'genie3' | 'sponge' {
    const score = compare ? this.selectedRegulatoryScoreCompare : this.selectedRegulatoryScore;
    return score?.endsWith('_sponge') ? 'sponge' : 'genie3';
  }

  public hasTfEnrichment(compare: boolean = false): boolean {
    return this.propertyAvailable('regulatory_scores', compare) && this.getRegulatoryActionColumns('genie3', compare).length > 0;
  }

  public hasCernaScores(compare: boolean = false): boolean {
    return this.propertyAvailable('regulatory_scores', compare) && this.getRegulatoryActionColumns('sponge', compare).length > 0;
  }

  /** Whether the enrichment-score panel of `network` (TF Activity or ceRNA Module Activity tab) is rendered. */
  public isRegulatoryNetworkShown(network: 'genie3' | 'sponge', compare: boolean = false): boolean {
    const view = compare ? this.selectedCompareView : this.selectedView;
    return view === 'regulatory_scores' && this.selectedRegulatoryNetwork(compare) === network;
  }

  /** The TF Activity tab's panel is shown: the map shows an enrichment score, ULM or TF activity by cell type. */
  public isTfActivityShown(compare: boolean = false): boolean {
    const view = compare ? this.selectedCompareView : this.selectedView;
    return this.isRegulatoryNetworkShown('genie3', compare) || view === 'tf_activity' || view === 'cell_comp_tf_activity_similarity';
  }

  /** The TF Activity panel's "Current selection" when the map shows ULM or TF activity by cell type (else null). */
  public tfSelectionOverride(compare: boolean = false): { score: string; indexLabel: string; item: string | null } | null {
    const view = compare ? this.selectedCompareView : this.selectedView;
    const selected = compare ? this.selectedItemByViewCompare : this.selectedItemByView;
    const loaded = compare ? this.loadedItemByViewCompare : this.loadedItemByView;
    const bare = (v: string | null | undefined) => (typeof v === 'string' ? v.replace(/^["']+|["']+$/g, '') : null);
    if (view === 'tf_activity') {
      const item = bare(this.getShownItemMap(compare)['tf_activity']);
      return this.memo(`tfSel:${compare}`, [view, item], () => ({ score: 'TF activity (decoupleR ULM)', indexLabel: 'TF', item }));
    }
    if (view === 'cell_comp_tf_activity_similarity') {
      const item = bare(selected['cell_comp_tf_activity_global_scores'] ?? loaded['cell_comp_tf_activity_similarity']);
      return this.memo(`tfSel:${compare}`, [view, item], () => ({ score: 'Cell type–TF activity similarity (LIANA+)', indexLabel: 'Cell type ↔ TF', item }));
    }
    return null;
  }

  /** meta['regulatory_networks'][family] for the network badge; null = not recorded. */
  public regulatoryNetwork(family: RegulatoryNetworkFamily, compare: boolean = false): RegulatoryNetworkInfo | null {
    return regulatoryNetworkInfo(compare ? this.metaCompare : this.meta, family);
  }

  /** The method the TF Activity tab shows now: follows the map's view, else the last choice. */
  public tfMethod(compare: boolean = false): 'enrichment' | 'ulm' {
    const view = compare ? this.selectedCompareView : this.selectedView;
    if (view === 'tf_activity' || view === 'cell_comp_tf_activity_similarity') return 'ulm';
    if (view === 'regulatory_scores' && this.selectedRegulatoryNetwork(compare) === 'genie3') return 'enrichment';
    return this.preferredTfMethod(compare);
  }

  /** Method to open the TF Activity tab with: the last choice if its data exists, else whichever exists. */
  public preferredTfMethod(compare: boolean = false): 'enrichment' | 'ulm' {
    const hasEnrichment = this.hasTfEnrichment(compare);
    const hasUlm = this.propertyAvailable('tf_activity', compare);
    const preferred = this.tfMethodPreference[compare ? 'compare' : 'main'] ?? 'enrichment';
    if (preferred === 'ulm') return hasUlm || !hasEnrichment ? 'ulm' : 'enrichment';
    return hasEnrichment || !hasUlm ? 'enrichment' : 'ulm';
  }

  public onTfMethodChange(method: 'enrichment' | 'ulm', compare: boolean = false): void {
    this.tfMethodPreference[compare ? 'compare' : 'main'] = method;
    if (method === 'ulm') {
      this.onTabColorChange('tf_activity', compare);
    } else {
      this.showRegulatoryNetwork('genie3', compare);
    }
  }

  /** Colour the map by an enrichment score of `network`: keeps the selected score if it already
   * belongs to that network, else takes the network's first score (same method where possible). */
  private showRegulatoryNetwork(network: 'genie3' | 'sponge', compare: boolean): void {
    const meta = compare ? this.metaCompare : this.meta;
    const names: string[] = Array.isArray(meta?.['grn_score_names']) ? meta['grn_score_names'] : [];
    const current = compare ? this.selectedRegulatoryScoreCompare : this.selectedRegulatoryScore;
    let changed = false;
    if (!current?.endsWith(`_${network}`)) {
      const sameMethod = current ? `${current.replace(/_(genie3|sponge)$/, '')}_${network}` : null;
      const next = (sameMethod && names.includes(sameMethod)) ? sameMethod : names.find((n) => n.endsWith(`_${network}`)) ?? null;
      if (next) {
        if (compare) {
          this.selectedRegulatoryScoreCompare = next;
        } else {
          this.selectedRegulatoryScore = next;
        }
        changed = true;
      }
    }
    const view = compare ? this.selectedCompareView : this.selectedView;
    if (view === 'regulatory_scores' && changed) {
      // Same view, other network: onTabColorChange would only repaint the old score.
      this.onColorbyPropertyChange(compare, true);
    } else {
      this.onTabColorChange('regulatory_scores', compare);
    }
  }

  public hasFurtherAttributes(compare: boolean = false): boolean {
    const f = compare ? this.compareFeatures : this.features;
    return Array.isArray(f) && f.length > 0;
  }

  /** Whether a whole modality/category has no precomputed data for this dataset at all, rather
   * than each of its tabs individually being disabled with no explanation -- shown as an info
   * banner above that category's inner tab-group (see the template). Only defined for categories
   * where "this modality just wasn't run for this dataset" is a real, expected situation (e.g. an
   * RNA-only dataset has no ATAC data); the others (Cell & Cluster, Spatial Correlation) are always
   * meaningful regardless of dataset, so they're not checked here. GRN Evaluation - On Demand is
   * deliberately excluded from the ATAC/Multiome check -- it computes a fresh evaluation rather
   * than requiring precomputed ATAC data, so its own availability doesn't answer "does this
   * dataset have ATAC data", which is what this banner is actually telling the user. */
  public isCategoryDataMissing(category: string, compare: boolean = false): boolean {
    switch (category) {
      case 'Gene & Pathway Activity':
        return !this.propertyAvailable('gene_expression', compare)
          && !this.propertyAvailable('pathway_activity', compare)
          && !this.hasDgeaData(compare);
      case 'Regulatory Activity (RNA)':
        return !this.propertyAvailable('regulatory_scores', compare)
          && !this.propertyAvailable('tf_activity', compare)
          && !this.propertyAvailable('cell_comp_tf_activity_similarity', compare);
      case 'ATAC / Multiome': {
        const m = compare ? this.metaCompare : this.meta;
        const footprintUrls = compare ? this.footprintPlotUrlsCompare : this.footprintPlotUrls;
        const motifs = compare ? this.availableMotifsCompare : this.availableMotifs;
        return !this.propertyAvailable('chromvar_total_sum', compare)
          && !m?.['diff_motif_activity_top_motifs']
          && (footprintUrls?.length ?? 0) === 0
          && (motifs?.length ?? 0) === 0
          && !m?.['peak_stats'];
      }
      case 'Cell–Cell Communication':
        return !this.propertyAvailable('ligand_receptor_relationships', compare);
      default:
        return false;
    }
  }

  public onFurtherAttributeSelected(attribute: string, compare: boolean = false): void {
    if (compare) {
      this.selectedCompareView = attribute;
    } else {
      this.selectedView = attribute;
    }
    this.onColorbyPropertyChange(compare);
  }

  /**
   * Global choke point for suppressing tab-jumps. Both jump primitives (jumpToTabByLabel,
   * jumpToTab) check this flag before moving the sidebar, so any control that lives inside a tab
   * and triggers a property/color change that would otherwise re-derive and jump to a (possibly
   * different) tab can wrap its call in withoutTabJump(...) — no need to thread a skipTabJump
   * parameter through every intermediate method between the trigger and the jump call, which is
   * what onColorbyPropertyChange's own skipTabJump had to do. Add future "stay on this tab"
   * exceptions here rather than growing more one-off boolean parameters.
   */
  private suppressTabJump = false;

  private withoutTabJump(fn: () => void): void {
    const previous = this.suppressTabJump;
    this.suppressTabJump = true;
    try {
      fn();
    } finally {
      this.suppressTabJump = previous;
    }
  }

  /** Handles the "Cluster by" dropdown atop the Cluster Information tab: the user is already
   * explicitly on this tab, so switching the active cluster property must never jump away from
   * it (unlike picking a property from the main "Color hexagons by" dropdown). */
  public onClusterPropertySelected(attribute: string, compare: boolean = false): void {
    this.withoutTabJump(() => {
      this.onFurtherAttributeSelected(attribute, compare);
      this.selectClusterForActiveProperty(compare);
    });
  }

  /** "Group by" of the Differential Motif Activity tab: colours the map by that grouping (same as the
   * "Color hexagons by" selector) and stays on the tab. Groupings without a spot column are ignored. */
  public onDmaGroupingSelected(col: string, compare: boolean = false): void {
    const prop = col === 'annotation_coarse' && !this.propertyAvailable(col, compare) ? this.cellTypeView(compare) : col;
    if (!prop || !this.propertyAvailable(prop, compare)) return;
    this.withoutTabJump(() => this.onFurtherAttributeSelected(prop, compare));
  }

  /** A Show button of the Differential Motif Activity table: the motif's ChromVAR score or the TF's gene expression goes on
   * the map (staying on the tab); `kind: null` (button clicked again) goes back to colouring by the grouping. */
  public onDmaShow(ev: { kind: 'motif' | 'tf' | null; value: string }, compare: boolean = false): void {
    if (!ev.kind) {
      this.applyDmaGroupingOnEnter(compare);
      return;
    }
    const isMotif = ev.kind === 'motif';
    const view = isMotif ? 'chromvar_total_sum' : 'gene_expression';
    if (!this.propertyAvailable(view, compare)) return;
    this.withoutTabJump(() => {
      if (compare) this.selectedCompareView = view; else this.selectedView = view;
      this.onColorbyPropertyChange(compare, /* skipTabJump */ true);
      if (isMotif) {
        this.fetchAndUpdate('chromvar_spot_scores', ev.value, compare, view);
      } else {
        this.onGeneExpressionSelected({ gene: ev.value, action: 'gene_expression' }, compare);
        this.fetchAndUpdate('gene_expression', ev.value, compare);
      }
    });
  }

  /** "Group by" of the Group Contrast and Spatial Gradient tabs: colours the map by that grouping and stays on the tab. */
  public onContrastGroupingSelected(col: string, compare: boolean = false): void {
    if (!col || !this.propertyAvailable(col, compare)) return;
    this.withoutTabJump(() => this.onFurtherAttributeSelected(col, compare));
  }

  /** The panel's pre-selected default grouping colours the map, but only while the panel's own tab is the active one. */
  public onContrastDefaultGrouping(col: string, compare: boolean = false, tab: string = 'Group Contrast'): void {
    const label = compare ? this.activeTabLabelCompare : this.activeTabLabel;
    if (label === tab) this.onContrastGroupingSelected(col, compare);
  }

  private applyContrastGroupingOnEnter(compare: boolean): void {
    const gradient = (compare ? this.activeTabLabelCompare : this.activeTabLabel) === 'Spatial Gradient';
    const panel = gradient ? (compare ? this.gradientPanelCompare : this.gradientPanelMain)
      : (compare ? this.contrastPanelCompare : this.contrastPanelMain);
    if (panel?.groupCol) this.onContrastGroupingSelected(panel.groupCol, compare);
  }

  /** A Show button of the Group Contrast or Spatial Gradient table: the feature goes on the map (staying on the tab); null (button clicked
   * again) goes back to colouring by the grouping. Same routes as a Spatial Correlation pick, without opening the drawer. */
  public onContrastShow(feat: ContrastFeatureRef | null, compare: boolean = false): void {
    if (!feat) {
      this.applyContrastGroupingOnEnter(compare);
      return;
    }
    const item = String(feat.id ?? '').split('::').slice(1).join('::');
    const setView = (v: string) => { if (compare) this.selectedCompareView = v; else this.selectedView = v; };
    this.withoutTabJump(() => {
      if (feat.category === 'pathway' && item) {
        if (!this.propertyAvailable('pathway_activity', compare)) return;
        setView('pathway_activity');
        this.onColorbyPropertyChange(compare, /* skipTabJump */ true);
        (compare ? this.selectedItemByViewCompare : this.selectedItemByView)['pathway_activity'] = item;
        this.fetchAndUpdate('pathway_activity_score_mlm', item, compare, 'pathway_activity');
      } else if (feat.category === 'gene_expression' && feat.column) {
        if (!this.propertyAvailable('gene_expression', compare)) return;
        setView('gene_expression');
        this.onColorbyPropertyChange(compare, /* skipTabJump */ true);
        this.onGeneExpressionSelected({ gene: feat.column, action: 'gene_expression' }, compare);
        this.fetchAndUpdate('gene_expression', feat.column, compare);
      } else if (feat.category === 'obs_metadata') {
        const prop = this.mapSpatialFeatureToViewProp({ category: feat.category, id: feat.id, name: feat.name });
        if (this.propertyAvailable(prop, compare)) this.onFurtherAttributeSelected(prop, compare);
      } else if (feat.obsm_key && feat.column) {
        this.fetchAndUpdate(feat.obsm_key, feat.column, compare, 'spatial_feature');
      }
    });
  }

  /** The DMA panel's pre-selected default grouping (new data) colours the map, but only while its section of the
   * Motif Activity tab is the open one. */
  public onDmaDefaultGrouping(col: string, compare: boolean = false): void {
    const label = compare ? this.activeTabLabelCompare : this.activeTabLabel;
    if (label === 'Motif Activity' && this.motifSection(compare) === 'group') this.onDmaGroupingSelected(col, compare);
  }

  // ---- Motif Activity tab (ATAC): "All Spots: Summary" (chromVAR Moran's I / Geary's C) and "By Group" (DMA) ----

  /** Section last opened on the Motif Activity tab, per side; null = default. */
  private motifSectionChoice: { main: 'summary' | 'group' | null; compare: 'summary' | 'group' | null } = { main: null, compare: null };

  /** The open section of the Motif Activity tab: the last one opened if its data exists, else whichever exists. */
  public motifSection(compare: boolean = false): 'summary' | 'group' {
    const hasSummary = this.propertyAvailable('chromvar_total_sum', compare);
    const hasGroup = !!(compare ? this.metaCompare : this.meta)?.['diff_motif_activity_top_motifs'];
    const chosen = this.motifSectionChoice[compare ? 'compare' : 'main'] ?? 'summary';
    if (chosen === 'group') return hasGroup || !hasSummary ? 'group' : 'summary';
    return hasSummary || !hasGroup ? 'summary' : 'group';
  }

  /** A section header of the Motif Activity tab was opened: the map follows it (motif activity for the summary,
   * the "Group by" grouping for By Group), like switching between the two former tabs did. */
  public onMotifSectionOpened(section: 'summary' | 'group', compare: boolean = false): void {
    if (this.motifSection(compare) === section) return; // the initial [expanded] binding, or already open
    this.motifSectionChoice[compare ? 'compare' : 'main'] = section;
    const label = compare ? this.activeTabLabelCompare : this.activeTabLabel;
    if (label !== 'Motif Activity') return;
    if (section === 'group') this.applyDmaGroupingOnEnter(compare);
    else this.onTabColorChange('chromvar_total_sum', compare);
  }

  /** A Show (or a sum of ticked motifs) of the Motif Activity summary tables reached the map: remember it for the box. */
  public onChromvarMotifShown(motifs: string, compare: boolean = false): void {
    (compare ? this.loadedItemByViewCompare : this.loadedItemByView)['chromvar_total_sum'] = motifs;
  }

  /** Selection box of the Motif Activity tab: the motif on the map, or the grouping while By Group colours it. */
  public motifSelection(compare: boolean = false): { score: string; indexLabel: string; item: string | null } {
    const view = compare ? this.selectedCompareView : this.selectedView;
    if (view === 'chromvar_total_sum') {
      const motif = this.shownItemForView('chromvar_total_sum', compare);
      const n = motif ? motif.split(',').length : 0;
      const tf = motif && n === 1 ? this.motifInfo(compare)?.[motif]?.TF : undefined;
      const item = !motif ? null : n > 1 ? `sum of ${n} motifs` : tf ? `${motif} (${tf})` : motif;
      return this.memo(`motifSel:${compare}`, [view, item], () => ({ score: 'ChromVAR motif activity', indexLabel: 'Motif', item }));
    }
    const grouping = this.motifSection(compare) === 'group' ? view : null;
    return this.memo(`motifSel:${compare}`, [view, grouping], () => ({
      score: grouping ? 'Differential motif activity' : 'ChromVAR motif activity',
      indexLabel: grouping ? 'Map coloured by' : 'Motif',
      item: grouping ? groupingLabel(grouping) : null,
    }));
  }

  /** On entering the DMA tab: apply the grouping shown in its 'Group by' select. The panel is created lazily on first
   * activation (its own default emit then covers that case); on later visits it already exists. */
  private applyDmaGroupingOnEnter(compare: boolean): void {
    const panel = compare ? this.dmaPanelCompare : this.dmaPanelMain;
    if (panel?.selectedGrouping) this.onDmaGroupingSelected(panel.selectedGrouping, compare);
  }

  /** After switching the active clustering property, re-derives which cluster is selected: the
   * currently selected cell's value under the new property (keeps map/tab in sync with the
   * selection the user already made), or the same default-cluster logic used on initial load if
   * no cell is selected. */
  private selectClusterForActiveProperty(compare: boolean = false): void {
    const view = compare ? this.selectedCompareView : this.selectedView;
    const selectedCell = compare ? this.selectedCellCompare : this.selectedCell;
    const cellValue = selectedCell?.properties?.[view] as string | number | undefined;
    if (cellValue !== undefined && cellValue !== null && cellValue !== '') {
      this.selectCluster(cellValue, compare);
    } else {
      this.autoSelectDefaultCluster(compare);
    }
  }

  public jumpToTabByLabel(tabLabel: string, compare: boolean = false): void {
    if (this.suppressTabJump) return;
    this.selectNestedTabByLabel(tabLabel, compare);
  }

  /**
   * Fires when an outer category tab is clicked (see TAB_CATEGORIES). MatTabGroup only emits
   * (selectedTabChange) on an actual index change, so the category's own inner mat-tab-group --
   * whose default/currently-selected tab is being revealed, not "selected" from Angular's point
   * of view -- never gets a selectedTabChange of its own the first time a category is visited.
   * That event is what onTabChange relies on to set selectedView/selectedCompareView (and, from
   * there, colorby state and the *ngIf gates several tab panels render behind), so without this
   * the freshly-revealed tab renders blank until some *other* inner-tab click happens to fire a
   * real change event. Manually resolve the inner group's active tab and re-run the same
   * onTabChange dispatch for it whenever the outer category changes.
   */
  public onCategoryTabChange(event: MatTabChangeEvent, compare: boolean = false): void {
    const invokeForActiveInnerTab = (): boolean => {
      const innerGroups = (compare ? this.innerTabGroupsCompare : this.innerTabGroupsMain)?.toArray() ?? [];
      const innerGroup = innerGroups[event.index];
      if (!innerGroup) return false;
      const tabs: MatTab[] = (innerGroup as any)._tabs?.toArray?.() ?? [];
      const activeTab = tabs[innerGroup.selectedIndex ?? 0];
      if (!activeTab) return false;
      // A category opened on a tab without data (Material keeps a disabled first tab selected): open the first
      // tab that has data instead; that index change fires the group's own selectedTabChange -> onTabChange.
      if (activeTab.disabled) {
        const firstEnabled = tabs.findIndex((t) => !t.disabled);
        if (firstEnabled !== -1) {
          innerGroup.selectedIndex = firstEnabled;
          return true;
        }
      }
      this.onTabChange({ index: innerGroup.selectedIndex ?? 0, tab: activeTab } as MatTabChangeEvent, compare);
      return true;
    };
    if (!invokeForActiveInnerTab()) {
      setTimeout(invokeForActiveInnerTab, 0);
    }
  }

  /**
   * Selects `tab`, resolved via its own textLabel rather than a hardcoded index — the Cell/Cluster
   * Information tabs are added/removed with *ngIf, which shifts every other tab's numeric index
   * whenever they appear or disappear. `group` is only used to tell which side (main/compare)
   * this is, since the actual navigation goes through selectNestedTabByLabel now.
   */
  private jumpToTab(group: MatTabGroup | undefined, tab: MatTab | undefined): void {
    if (this.suppressTabJump) return;
    if (!tab?.textLabel) return;
    this.selectNestedTabByLabel(tab.textLabel, group === this.tabGroupCompare);
  }

  /**
   * Two-level tab selection: tabs are grouped under category tabs on an outer mat-tab-group (see
   * TAB_CATEGORIES), with the real tab for `tabLabel` living inside that category's own inner
   * mat-tab-group (innerTabGroupsMain/innerTabGroupsCompare, in TAB_CATEGORIES order -- Angular
   * populates ViewChildren in template document order, which matches). Finds which category
   * contains tabLabel, switches the outer group to it, then switches that category's inner group
   * to the actual tab. Retried via setTimeout: switching the outer group can reveal an inner
   * mat-tab-group whose own _tabs QueryList isn't populated yet in the same tick.
   */
  private selectNestedTabByLabel(tabLabel: string, compare: boolean): void {
    const outerGroup = compare ? this.tabGroupCompare : this.tabGroup;
    if (!outerGroup) return;
    // The tab-change events this selection causes (also the retried ones) are the code's, not the
    // user's: onTabChange must not let them change the map colouring (see isProgrammaticTabChange).
    this.programmaticTabJumpUntil = Date.now() + 600;

    const categoryIndex = TAB_CATEGORIES.findIndex(cat =>
      cat.tabs.some(t => t.trim().toLowerCase() === tabLabel.trim().toLowerCase())
    );
    if (categoryIndex === -1) return;

    outerGroup.selectedIndex = categoryIndex;

    const selectInner = () => {
      const innerGroups = (compare ? this.innerTabGroupsCompare : this.innerTabGroupsMain)?.toArray() ?? [];
      const innerGroup = innerGroups[categoryIndex];
      if (!innerGroup) return;
      const tabs: MatTab[] = (innerGroup as any)._tabs?.toArray?.() ?? [];
      const targetTab = tabs.find(t => t.textLabel?.trim().toLowerCase() === tabLabel.trim().toLowerCase());
      if (!targetTab) return;
      const index = tabs.indexOf(targetTab);
      if (index === -1) return;
      innerGroup.selectedIndex = index;
      if (compare) {
        this.activeTabLabelCompare = targetTab.textLabel;
        this.syncClusterHighlight(true);
      } else {
        this.activeTabLabel = targetTab.textLabel;
        this.syncClusterHighlight(false);
      }
    };
    selectInner();
    setTimeout(selectInner, 0);
  }

  private nextRequestToken(graphType: string): number {
    if (!this.requestTokens[graphType]) this.requestTokens[graphType] = 0;
    return ++this.requestTokens[graphType];
  }

  public openInfoPage(fragmentId?: string): void {
    // Simply navigate via router - no full page reload
    // This preserves the component state for when user returns
    this.router.navigate(['/info'], fragmentId ? { fragment: fragmentId } : {});
  }

  /**
   * Called only from onTabChange's tabMap dispatch, i.e. only when the user just clicked a
   * sidebar tab — the map's color-by is updated to match, but the tab itself must not move
   * again as a side effect (see onColorbyPropertyChange's skipTabJump doc).
   */
  /**
   * The cell-type property to color by: `cell_type`, or for datasets without one (pipeline results
   * carry the mapped cell types as `tangram_ct`) the closest available. Coloring by a missing
   * property ends up coloring every spot by its barcode.
   */
  private cellTypeView(compare: boolean = false): string {
    return ['cell_type', 'tangram_ct', 'leiden'].find((prop) => this.propertyAvailable(prop, compare)) ?? 'cell_type';
  }

  public onTabColorChange(newView: string, compare: boolean = false): void {
    if (newView === 'cell_type') {
      newView = this.cellTypeView(compare);
    }
    if (newView === 'chromvar_total_sum' && !this.propertyAvailable(newView, compare)) {
      // ATAC tab of a dataset without chromVAR (its sub-tabs are disabled): keep the current coloring
      return;
    }
    if (compare) {
      if (this.selectedCompareView !== newView) {
        this.selectedCompareView = newView;
        this.onColorbyPropertyChange(true, true);
      } else {
        this.updateHexColors('#hexbin-compare');
      }
    } else {
      if (this.selectedView !== newView) {
        this.selectedView = newView;
        this.onColorbyPropertyChange(false, true);
      } else {
        this.updateHexColors();
      }
    }
  }

  public onTabChange(event: MatTabChangeEvent, compare: boolean = false): void {
    let newView: string | null = null;
    const tabLabel = event.tab.textLabel?.trim();

    if (compare) {
      this.activeTabLabelCompare = tabLabel;
    } else {
      this.activeTabLabel = tabLabel;
    }
    this.syncClusterHighlight(compare);
    const programmatic = this.isProgrammaticTabChange;

    // Motif Activity: the map follows the open section (motif activity, or the By Group grouping)
    if (tabLabel === 'Motif Activity') {
      if (programmatic) return;
      if (this.motifSection(compare) === 'group') this.applyDmaGroupingOnEnter(compare);
      else this.onTabColorChange('chromvar_total_sum', compare);
      return;
    }

    // Edge Evidence: a table only; the map keeps its colouring until a target is put on it
    if (tabLabel === 'Edge Evidence') return;

    if (tabLabel === 'Group Contrast' || tabLabel === 'Spatial Gradient') {
      if (!programmatic) this.applyContrastGroupingOnEnter(compare);
      return;
    }

    if (tabLabel === 'Cluster Information') {
      // Reached by a jump of the code with a continuous colouring (e.g. a spatial-correlation feature
      // on the map): leave the colouring alone, there is no cluster grouping to show.
      if (programmatic && !this.isActiveCategorical(compare)) return;
      if (compare) {
        // Only fall back to Leiden if nothing categorical is already selected — don't clobber
        // the user's own choice of a different categorical property.
        if (!this.isActiveCategorical(true)) {
          this.selectedCompareView = 'leiden';
          this.onColorbyPropertyChange(true);
        }
        // Re-derive the selected cluster from the selected cell whenever one exists (e.g. this
        // tab was just jumped to from a cell click — see displayCellDetails) rather than only
        // on a null cluster, otherwise a stale cluster from before the cell was selected lingers
        // until the user manually touches the "Cluster by" dropdown.
        if (this.selectedCellCompare || this.selectedClusterCompare === null) {
          this.selectClusterForActiveProperty(true);
        }
        const cluster = this.selectedClusterCompare;
        if (cluster !== null) {
          this.compareView?.extendCluster(cluster);
          if (this.selectedCompareView === 'leiden') {
            setTimeout(() => this.compareClusterInfo?.renderNhoodHeatmap(
              cluster,
              this.metaCompare?.['leiden_cluster_annotations'],
            ), 300);
          }
        }
      } else {
        if (!this.isActiveCategorical(false)) {
          this.selectedView = 'leiden';
          this.onColorbyPropertyChange(false);
        }
        if (this.selectedCell || this.selectedCluster === null) {
          this.selectClusterForActiveProperty(false);
        }
        const cluster = this.selectedCluster;
        if (cluster !== null) {
          this.mainView?.extendCluster(cluster);
          if (this.selectedView === 'leiden') {
            setTimeout(() => this.mainClusterInfo?.renderNhoodHeatmap(
              cluster,
              this.meta?.['leiden_cluster_annotations'],
            ), 300);
          }
        }
      }
      return;
    }

    if (tabLabel === 'DGEA') {
      // Analysis tab: the map keeps the colouring the user chose (it used to be forced to gene expression).
      if (compare) {
        this.dgeaReadyCompare = !!this.metaCompare?.['dgea']?.[this.selectedDgeaObsColCompare];
        if (this.dgeaReadyCompare) {
          this.initDgeaSelection(true);
          setTimeout(() => this.renderDgeaHeatmap(true), 100);
        }
      } else {
        this.dgeaReady = !!this.meta?.['dgea']?.[this.selectedDgeaObsCol];
        if (this.dgeaReady) {
          this.initDgeaSelection(false);
          setTimeout(() => this.renderDgeaHeatmap(false), 100);
        }
      }
    }

    if (tabLabel === 'GRN Evaluation') {
      if (compare) {
        this.selectedGrnViewCompare = 'tf_graph';
        const probPropertyCompare = Object.keys(this.propertyAvailabilityCompare).find((prop: string) =>
          prop.toLowerCase().includes('prob') && this.propertyAvailabilityCompare[prop]
        );
        if (!programmatic) this.selectedCompareView = probPropertyCompare || this.cellTypeView(true);

        setTimeout(() => {
          if (!programmatic) this.onColorbyPropertyChange(true, true);
          this.loadTfGraph(true);
          this.loadPrecomputedGrnGraph(true);
          this.loadPrecomputedGrnPlots(true);
        }, 100);
      } else {
        this.selectedGrnView = 'tf_graph';
        const probProperty = Object.keys(this.propertyAvailability).find((prop: string) =>
          prop.toLowerCase().includes('prob') && this.propertyAvailability[prop]
        );
        if (!programmatic) this.selectedView = probProperty || this.cellTypeView(false);

        setTimeout(() => {
          if (!programmatic) this.onColorbyPropertyChange(false, true);
          this.loadTfGraph(false);
          this.loadPrecomputedGrnGraph(false);
          this.loadPrecomputedGrnPlots(false);
        }, 300);
      }
      return;
    }

    if (compare && tabLabel === 'GRN Evaluation - On Demand') {
      const probPropertyCompare = Object.keys(this.propertyAvailabilityCompare).find((prop: string) =>
        prop.toLowerCase().includes('prob') && this.propertyAvailabilityCompare[prop]
      );
      if (!programmatic) {
        this.selectedCompareView = probPropertyCompare || this.cellTypeView(true);
        setTimeout(() => this.onColorbyPropertyChange(true, true), 100);
      }
      return;
    }

    // TF Activity shows one of two views (enrichment scores or ULM), ceRNA Module Activity the
    // regulatory_scores view with a SPONGE score: both also pick the score's network.
    if (tabLabel === 'TF Activity' || tabLabel === 'ceRNA Module Activity') {
      if (programmatic) return;
      if (tabLabel === 'ceRNA Module Activity') {
        this.showRegulatoryNetwork('sponge', compare);
      } else if (this.preferredTfMethod(compare) === 'ulm') {
        this.onTabColorChange('tf_activity', compare);
      } else {
        this.showRegulatoryNetwork('genie3', compare);
      }
      return;
    }

    // Map tab labels to view keys
    const tabMap: { [label: string]: string } = {
      'Cell Information': 'cell_type',
      'Gene Expression': 'gene_expression',
      'Pathway Activity': 'pathway_activity',
      'Ligand–Receptor Pairs': 'ligand_receptor_relationships',
      'Ligand–Receptor Programs': 'ligand_receptor_relationships',
    };
    // Footprints and DGEA are analysis tabs: they leave the map colouring alone (Motif Activity is handled above).

    newView = tabMap[tabLabel] || null;

    console.log('[Tab Change]', compare ? '[Compare]' : '[Main]', 'newView=', newView, programmatic ? '(by code: colouring kept)' : '');

    if (newView && !programmatic) {
      this.onTabColorChange(newView, compare);
    }
  }

  /**
   * Handle GRN view selection change
   */
  public onGrnViewChange(view: 'peak_stats' | 'motif_stats' | 'tf_graph', compare: boolean = false): void {
    if (view === 'tf_graph') {
      // Load the TF graph when tf_graph view is selected
      setTimeout(() => this.loadTfGraph(compare), 100);
    }
  }

  /**
   * Check if regulatory scores data is available
   */
  private hasRegulatoryScoresData(isCompare = false): boolean {
    const meta = isCompare ? this.metaCompare : this.meta;
    if (!meta || Object.keys(meta).length === 0) return false;

    const hasGenie3 = meta['global_regulatory_scores_genie3'] &&
      Object.keys(meta['global_regulatory_scores_genie3']).length > 0;
    const hasSponge = meta['global_regulatory_scores_sponge'] &&
      Object.keys(meta['global_regulatory_scores_sponge']).length > 0;

    const hasRegulatoryObsm = (
      isCompare ? this.regulatoryObsmKeysCompare : this.regulatoryObsmKeysMain
    ).length > 0;

    return (hasGenie3 || hasSponge) && hasRegulatoryObsm;
  }

  private hasGeneExpressionData(isCompare = false): boolean {
    const meta = isCompare ? this.metaCompare : this.meta;
    if (!meta || Object.keys(meta).length === 0) return false;

    const hasMoranI = meta['moranI'] && Object.keys(meta['moranI']).length > 0;
    const hasGearyC = meta['gearyC'] && Object.keys(meta['gearyC']).length > 0;

    return (hasMoranI || hasGearyC);
  }

  private async fetchRegulatoryObsmKeys(datasetId?: string): Promise<string[]> {
    const query = datasetId ? `?dataset_id=${encodeURIComponent(datasetId)}` : '';
    try {
      const res = await firstValueFrom(
        this.sessionService.callWithSession(() =>
          this.http.get<{ regulatory_obsm_keys?: string[] }>(
            `${this.sessionService.apiUrl}/api/obsm_tables${query}`,
            { withCredentials: true },
          )
        )
      );
      return Array.isArray(res?.regulatory_obsm_keys) ? res.regulatory_obsm_keys : [];
    } catch (e) {
      console.warn('[Regulatory availability] Could not fetch obsm keys', e);
      return [];
    }
  }

  /**
   * Returns true if any data exists for the given property/column.  This is used
   * by the template to disable tabs and dropdown options when information
   * hasn't been computed or loaded yet.
   */
  public propertyAvailable(prop: string, isCompare = false): boolean {
    if (prop === 'gene_expression') return this.hasGeneExpressionData(isCompare)
    if (prop === 'regulatory_scores') return this.hasRegulatoryScoresData(isCompare);
    if (prop === 'co_occurrence') return this.hasCoOccurrenceData(isCompare);


    const map = isCompare ? this.propertyAvailabilityCompare : this.propertyAvailability;

    if (map && prop in map) {
      return map[prop];
    }

    return false;
  }

  private hasCoOccurrenceData(isCompare = false): boolean {
    const meta = isCompare ? this.metaCompare : this.meta;

    if (!meta || Object.keys(meta).length === 0 || !meta['leiden_cluster_annotations']) return false;

    const annotations = meta['leiden_cluster_annotations'];

    // Check if at least one cluster has a valid 2D co_occurrence array
    return Object.values(annotations).some((ann: any) =>
      ann &&
      Array.isArray(ann.co_occurrence) &&
      ann.co_occurrence.length > 0 &&
      Array.isArray(ann.co_occurrence[0]) // verify it's a 2D array
    );
  }

  public onCompareMode(): void {
    this.compareMode = !this.compareMode;
    if (this.bivariateFromDrawer && this.selectedView === 'bivariate_overlay') this.restoreMainFromBivariate();
    this.bivariateFromDrawer = false;

    if (this.compareMode) {
      // Reset here (not just the class-field default) so a drawer left open from a previous
      // compare session doesn't reappear the next time compare mode is turned on via this plain
      // toggle button -- onSyncSpatialCompare (the Spatial Correlation "Compare" action) sets this
      // true itself right after, for the one flow where auto-opening it is actually wanted.
      this.isLiveDrawerOpen = false;
      this.isLoadingCompare = true;
      this.regulatoryObsmKeysCompare = [...this.regulatoryObsmKeysMain];

      // Emit the main dataset to the compare stream.
      // This will automatically trigger the listener in ngOnInit!
      if (this.selectedDataset) {
        this.datasetService.selectDatasetCompare(this.selectedDataset);
      }
      this.refreshSharedGeneExpressionDomain();

    } else {
      // svg_compare/g_compare no longer live here (moved into HexagonViewComponent) — the
      // manual DOM-clearing + field-nulling this used to do is now handled automatically by
      // Angular destroying the *ngIf="compareMode"-gated <app-hexagon-view> instance itself.
      try {
        this.currentLegendDomainCompare = [];
        this.currentCompareLegendType = 'categorical';
        this.compareLegendInfo = null;
        if (this.colorScaleCompare && typeof this.colorScaleCompare.domain === 'function') {
          this.colorScaleCompare.domain([] as any);
        }
        if (this.leidenColorScaleCompare && typeof this.leidenColorScaleCompare.domain === 'function') {
          this.leidenColorScaleCompare.domain([] as any);
        }
        if (this.continuousColorScaleCompare && typeof this.continuousColorScaleCompare.domain === 'function') {
          this.continuousColorScaleCompare.domain([0, 1]);
        }
      } catch (e) { }

      // Clear the service state
      this.compareMapLoadingCount = 0;
      this.isLoadingCompare = false;
      this.datasetService.selectDatasetCompare(null);
      this.refreshSharedGeneExpressionDomain();

      this.fullCompareFeatures = [];
      this.isXeniumCompare = false;
      // "Same scale" only applies while comparing: give the main map its own extent back.
      if (this.compareSameScale) {
        this.rerenderMapGeometry(false);
      }
    }
  }

  // Selected groups for the DGEA comparison (bound to the dropdowns)
  getSelectedDgeaHeatmap(compare: boolean = false): any | null {
    const cmp = this.getSelectedDgeaComparison(compare);
    if (!cmp || cmp['skipped']) return null;
    return cmp['heatmap_context'] ?? null;
  }

  /**
   * Memoizes a getter that is bound to a child @Input() in the template. Such a getter runs on every
   * change-detection pass; returning a new array/object each time makes Angular see a changed input
   * on every pass, re-running the child's ngOnChanges (-> microtask loops, rebuilt tables, reset
   * paging/filters). Recomputes only when one of `deps` changed (by identity).
   */
  private readonly memoCache = new Map<string, { deps: readonly unknown[]; value: unknown }>();
  private memo<T>(key: string, deps: readonly unknown[], compute: () => T): T {
    const hit = this.memoCache.get(key);
    if (hit && hit.deps.length === deps.length && hit.deps.every((d, i) => d === deps[i])) {
      return hit.value as T;
    }
    const value = compute();
    this.memoCache.set(key, { deps, value });
    return value;
  }

  // Returns all available cell type levels for the dropdown selectors.
  // Must return a STABLE empty array: a new [] per call changes the [levels] input of <app-dgea-panel>
  // on every change-detection pass, whose ngOnChanges then queues a microtask -> endless tick loop
  // that freezes the page (XHR callbacks never run) while no dataset is loaded.
  getDgeaLevels(compare: boolean = false): string[] {
    const meta = compare ? this.metaCompare : this.meta;
    const obsCol = compare ? this.selectedDgeaObsColCompare : this.selectedDgeaObsCol;
    return meta?.['dgea']?.[obsCol]?.['levels'] ?? EMPTY_DGEA_LEVELS;
  }

  // Returns the map of all DGEA comparisons
  getDgeaComparisonMap(compare: boolean = false): { [key: string]: any } {
    const meta = compare ? this.metaCompare : this.meta;
    const obsCol = compare ? this.selectedDgeaObsColCompare : this.selectedDgeaObsCol;
    return meta?.['dgea']?.[obsCol]?.['comparisons'] ?? EMPTY_DGEA_COMPARISONS;
  }

  // Re-render the DGEA heatmap when the user changes the group selections
  public onDgeaSelectionChange(compare: boolean = false): void {
    setTimeout(() => this.renderDgeaHeatmap(compare), 0);
  }

  getDgeaObsCols(compare: boolean = false): string[] {
    const meta = compare ? this.metaCompare : this.meta;
    const dgea = meta?.['dgea'];
    return this.memo(`dgeaObsCols:${compare}`, [dgea], () => Object.keys(dgea ?? {}));
  }

  public onDgeaObsColChange(compare: boolean = false): void {
    compare ? this.selectedDgeaGroup1Compare = null : this.selectedDgeaGroup1 = null;
    compare ? this.selectedDgeaGroup2Compare = null : this.selectedDgeaGroup2 = null;
    compare ? this.dgeaVsAllCompare = false : this.dgeaVsAll = false;
    const obsCol = compare ? this.selectedDgeaObsColCompare : this.selectedDgeaObsCol;
    compare
      ? this.dgeaReadyCompare = !!this.metaCompare?.['dgea']?.[obsCol]
      : this.dgeaReady = !!this.meta?.['dgea']?.[obsCol];
    this.initDgeaSelection(compare);
    setTimeout(() => this.renderDgeaHeatmap(compare), 0);
  }

  getDgeaObsColLabel(col: string): string {
    if (col === 'cell_type') return 'Cell type';
    if (col === 'leiden') return 'Leiden';
    return col;
  }

  public hasDgeaData(compare: boolean = false): boolean {
    const meta = compare ? this.metaCompare : this.meta;
    return !!meta?.['dgea'] && Object.keys(meta['dgea']).length > 0;
  }


  private getLeidenClusterAnnotation(clusterId: number | null | undefined, compare: boolean = false): any | null {
    if (clusterId === null || clusterId === undefined) return null;
    const meta = compare ? this.metaCompare : this.meta;
    return meta?.['leiden_cluster_annotations']?.[String(clusterId)] ?? null;
  }

  // Create comparison ID matching the backend JSON format
  private makeComparisonId(group1: string, group2: string): string {
    const safe = (x: string) => x.replace(/[^A-Za-z0-9]+/g, '_');
    return `${safe(group1)}__vs__${safe(group2)}`;
  }

  public shownGeneOnPlot: string | null = null;
  public shownGeneOnPlotCompare: string | null = null;

  public onDgeaGeneSelected(event: { gene: string; action: string; }, compare: boolean): void {
    if (event.action === 'show_on_plot') {
      this.showDgeaGeneOnMainPlot(event.gene, compare);
    }
  }

  /** Edge Evidence: colour the map by a target gene's expression and stay on the tab (null: switched off, map unchanged). */
  public onEdgeEvidenceShowTarget(gene: string | null, compare: boolean): void {
    if (!gene || !this.propertyAvailable('gene_expression', compare)) return;
    this.withoutTabJump(() => {
      if (compare) this.selectedCompareView = 'gene_expression'; else this.selectedView = 'gene_expression';
      this.onColorbyPropertyChange(compare, /* skipTabJump */ true);
      this.onGeneExpressionSelected({ gene, action: 'gene_expression' }, compare);
      this.fetchAndUpdate('gene_expression', gene, compare);
    });
  }

  public showDgeaGeneOnMainPlot(gene: string, compare: boolean): void {
    compare ? this.shownGeneOnPlotCompare = gene : this.shownGeneOnPlot = gene;
    compare ? this.selectedCompareView = 'gene_expression' : this.selectedView = 'gene_expression';
    this.onColorbyPropertyChange(compare);
    this.fetchAndUpdate('gene_expression', gene, compare);
  }


  // Delegates to the DgeaPanelComponent instance for this side, imperatively, matching the
  // ClusterInfoPanelComponent/renderNhoodHeatmap pattern (called right after mutating DGEA
  // selection state, in the same tick change detection hasn't refreshed @Input()s yet).
  private renderDgeaHeatmap(compare: boolean = false): void {
    const panel = compare ? this.compareDgeaPanel : this.mainDgeaPanel;
    const obsCol = compare ? this.selectedDgeaObsColCompare : this.selectedDgeaObsCol;
    panel?.renderDgeaHeatmap(this.getSelectedDgeaHeatmap(compare), this.getDgeaObsColLabel(obsCol));
  }

  public onDgeaVsAllChange(compare: boolean = false): void {
    this.initDgeaSelection(compare);
    setTimeout(() => this.renderDgeaHeatmap(compare), 0);
  }

  // Returns all available cell type levels for the dropdown selectors
  getSelectedDgeaComparison(compare: boolean = false): any | null {
    const selectedGroup1 = compare ? this.selectedDgeaGroup1Compare : this.selectedDgeaGroup1;
    if (!selectedGroup1) return null;

    const comps = this.getDgeaComparisonMap(compare);

    if (compare ? this.dgeaVsAllCompare : this.dgeaVsAll) {
      const vsAllId = this.makeComparisonId(selectedGroup1, 'all');
      return comps[vsAllId] ?? null;
    }

    const selectedGroup2 = compare ? this.selectedDgeaGroup2Compare : this.selectedDgeaGroup2;
    if (!selectedGroup2) return null;
    if (selectedGroup1 === selectedGroup2) return null;

    const directId = this.makeComparisonId(selectedGroup1, selectedGroup2);
    if (comps[directId]) {
      return comps[directId];
    }

    const reverseId = this.makeComparisonId(selectedGroup2, selectedGroup1);
    const reverseCmp = comps[reverseId];
    if (!reverseCmp) return null;

    return this.flipDgeaComparison(reverseCmp, compare);
  }

  private flipDgeaComparison(cmp: any, compare: boolean = false): any {
    const flippedTable: any = {};

    if (cmp?.table) {
      for (const col of Object.keys(cmp.table)) {
        if (col === 'avg_log2FC' || col === 'avg_logFC') {
          flippedTable[col] = {};
          for (const gene of Object.keys(cmp.table[col])) {
            const val = Number(cmp.table[col][gene]);
            flippedTable[col][gene] = Number.isFinite(val) ? -val : cmp.table[col][gene];
          }
        } else if (col === 'pct1') {
          flippedTable['pct1'] = cmp.table['pct2'] ? { ...cmp.table['pct2'] } : {};
        } else if (col === 'pct2') {
          flippedTable['pct2'] = cmp.table['pct1'] ? { ...cmp.table['pct1'] } : {};
        } else {
          flippedTable[col] = { ...cmp.table[col] };
        }
      }
    }

    const flippedHeatmap = cmp?.heatmap_context
      ? {
        ...cmp.heatmap_context,
        groups: Array.isArray(cmp.heatmap_context.groups)
          ? [
            compare ? this.selectedDgeaGroup1Compare : this.selectedDgeaGroup1,
            compare ? this.selectedDgeaGroup2Compare : this.selectedDgeaGroup2,
            ...cmp.heatmap_context.groups.filter(
              (g: string) => {
                const group1 = compare ? this.selectedDgeaGroup1Compare : this.selectedDgeaGroup1;
                const group2 = compare ? this.selectedDgeaGroup2Compare : this.selectedDgeaGroup2;
                return g !== group1 && g !== group2;
              }
            )
          ]
          : cmp.heatmap_context.groups
      }
      : null;

    return {
      ...cmp,
      group1: compare ? this.selectedDgeaGroup1Compare : this.selectedDgeaGroup1,
      group2: compare ? this.selectedDgeaGroup2Compare : this.selectedDgeaGroup2,
      n1: cmp.n2,
      n2: cmp.n1,
      name: `${compare ? this.selectedDgeaGroup1Compare : this.selectedDgeaGroup1} vs ${compare ? this.selectedDgeaGroup2Compare : this.selectedDgeaGroup2}`,
      table: flippedTable,
      heatmap_context: flippedHeatmap
    };
  }

  // Initialize default selections for the DGEA comparison dropdowns
  initDgeaSelection(compare: boolean): void {
    const levels = this.getDgeaLevels(compare);
    if (!levels.length) return;

    const group1 = compare ? this.selectedDgeaGroup1Compare : this.selectedDgeaGroup1;
    if (!group1) {
      compare ? this.selectedDgeaGroup1Compare = levels[0] : this.selectedDgeaGroup1 = levels[0];
    }

    if (compare ? this.dgeaVsAllCompare : this.dgeaVsAll) {
      compare ? this.selectedDgeaGroup2Compare = null : this.selectedDgeaGroup2 = null;
      return;
    }

    const group2 = compare ? this.selectedDgeaGroup2Compare : this.selectedDgeaGroup2;
    if (!group2) {
      const resolvedGroup1 = compare ? this.selectedDgeaGroup1Compare : this.selectedDgeaGroup1;
      const firstDifferent = levels.find(x => x !== resolvedGroup1);
      compare ? this.selectedDgeaGroup2Compare = firstDifferent ?? null : this.selectedDgeaGroup2 = firstDifferent ?? null;
    }
  }


  private loadAndRenderData(dataPath: string, compare: boolean = false): void {
    this.setMapLoading(true, compare);

    const tokenType = compare ? 'hexagons_compare' : 'hexagons_main';
    const token = this.nextRequestToken(tokenType);

    // Load GeoJSON data - prepend base URL if it starts with /api/
    const fullUrl = dataPath.startsWith('/api/')
      ? `${this.sessionService.apiUrl}${dataPath}`
      : dataPath;

    console.log('[DEBUG] Loading GeoJSON from:', fullUrl, 'compare=', compare);

    // Use fetch instead of d3.json to handle credentials properly.
    // Default cache mode on purpose (no 'no-store'): the geojson route now sends
    // `Cache-Control: private, no-cache` with an ETag / Last-Modified, so the browser keeps its
    // copy but always revalidates -- a regenerated hexagons.geojson changes the ETag and is
    // fetched anew, an unchanged one is a cheap 304 instead of a full re-download.
    fetch(fullUrl, { credentials: 'include' })
      .then(response => {
        if (!response.ok) {
          throw new Error(`HTTP Error: ${response.status} ${response.statusText}`);
        }
        return response.json();
      })
      .then(async (data: GeoJsonData) => {
        if (token !== this.requestTokens[tokenType]) {
          console.warn(`[Race condition prevented] Ignoring stale GeoJSON fetch for ${dataPath}`);
          this.setMapLoading(false, compare);
          this.checkInitializationComplete(compare);
          return;
        }
        console.log('Data loaded from:', fullUrl, data);

        if (!data) {
          throw new Error('Failed to load GeoJSON data');
        }

        // Backend serializes `leiden` as a string (GeoJSON property values round-trip as
        // strings); normalize to number in place so every `properties.leiden === clusterId`
        // comparison downstream (selectCluster, displayClusterDetails, extendCluster, ...)
        // works consistently regardless of whether the caller passes a string or number.
        for (const feature of data.features) {
          const leiden = feature.properties?.leiden;
          if (leiden !== undefined && leiden !== null) {
            feature.properties.leiden = Number(leiden);
          }
        }

        compare ? this.geoDataService.setCompareData(data) : this.geoDataService.setData(data);

        const datasetId = compare ? this.selectedDatasetCompare?.id : this.selectedDataset?.id;
        if (compare) {
          this.regulatoryObsmKeysCompare = await this.fetchRegulatoryObsmKeys(datasetId);
        } else {
          this.regulatoryObsmKeysMain = await this.fetchRegulatoryObsmKeys(datasetId);
        }

        console.log('[Regulatory availability] main obsm keys:', this.regulatoryObsmKeysMain);

        // Infer properties for coloring dropdown
        if (compare) {
          this.compareView?.createHexagonPlot();
          // Xenium-size datasets are drawn downsampled in compare too (same rule as the main map),
          // with the same magnifier (double-click; right-click / Esc closes) on all cells.
          this.fullCompareFeatures = data.features;
          this.isXeniumCompare = data.meta?.['data_type'] === 'xenium' || data.features.length > 50000;
          this.compareFeatures = this.downsampleForDisplay(data.features, this.isXeniumCompare);
          if (this.isXeniumCompare && this.compareView?.svg) {
            (this.compareView.svg as any).on('dblclick.zoom', null);
            this.compareView.initDetailWindow();
            this.compareView.hideDetailWindow();
            this.compareView.bindDetailWindowInteractions();
          }
          // Early preview using whatever pathGenerator/settings a previous render already set up
          // (no-op on the very first-ever compare render, since compareView.currentPathGenerator
          // is only set by renderHexagons — this mirrors the original guard exactly). Superseded
          // moments later by the unified renderHexagons() call below regardless.
          // (Skipped for Xenium-type data: those cells belong in the base layer, not the root group.)
          if (!this.isXeniumCompare && this.compareView?.g && this.compareView?.currentPathGenerator) {
            const pathGenerator = this.compareView.currentPathGenerator;
            this.compareView.g
              .style('cursor', 'pointer')
              .style('pointer-events', null)
              .selectAll<SVGPathElement, CellFeature>('path')
              .data(this.compareFeatures, (d: any) => d.properties.barcode)
              .join('path')
              .attr('d', (d: CellFeature) => pathGenerator(d) || '')
              .attr('fill', (d: CellFeature) => {
                const value = this.leidenCentralityProps.includes(this.selectedCompareView)
                  ? this.getLeidenClusterAnnotation(d.properties.leiden, true)?.centrality?.[this.selectedCompareView]
                  : d.properties?.[this.selectedCompareView];
                if (this.currentCompareLegendType === 'categorical') {
                  return this.colorScaleCompare(String(value));
                } else {
                  const num = this.toNumber(value);
                  return Number.isFinite(num)
                    ? this.continuousColorScaleCompare(num)
                    : '#ccc';
                }
              })
              .style('opacity', 0.8);
            // No mouseover/mouseleave/click handlers bound here deliberately — this is a
            // throwaway early preview immediately superseded by the unified renderHexagons()
            // call a few lines below, which (re)binds proper interactivity on the same path
            // elements. Attaching handlers here just to have them overwritten moments later
            // would add complexity for a window too brief for a user to interact with.
          }

        } else {
          this.features = data.features;
        }

        // New dataset (and, below, new meta that the leiden-centrality views read from):
        // drop the memoized per-cell scans.
        this.featureDataVersion++;

        // The selections of the previous dataset must not leak into this one (a co-occurrence interval 48 from a
        // dataset with 49 intervals, DGEA groups or a cluster named after the old dataset's cell types).
        if (compare) {
          this.selectedIntervalCompare = 0;
          this.selectedDgeaGroup1Compare = null;
          this.selectedDgeaGroup2Compare = null;
          this.dgeaVsAllCompare = false;
          this.selectedClusterCompare = null;
          this.compareClusterCells = [];
          this.compareClusterCellTypes = [];
          this.selectedCellCompare = null;
        } else {
          this.selectedInterval = 0;
          this.selectedDgeaGroup1 = null;
          this.selectedDgeaGroup2 = null;
          this.dgeaVsAll = false;
          this.selectedCluster = null;
          this.clusterCells = [];
          this.clusterCellTypes = [];
          this.selectedCell = null;
        }

        if (data.meta) {
          // save all features for potential downsampling in Xenium datasets
          if (!compare) {
            this.fullFeatures = data.features;

            this.isXenium =
              (data.meta && data.meta["data_type"] === "xenium") ||
              data.features.length > 50000;
            if (this.mainView?.svg) {
              if (this.isXenium) {
                (this.mainView.svg as any).on('dblclick.zoom', null);
              }
            }
            // set base
            if (this.isXenium) {
              const target = 5000;
              const step = Math.ceil(this.fullFeatures.length / target);
              this.features = this.fullFeatures.filter((_, i) => i % step === 0);

              // window only for xenium
              if (this.isXenium) {
                this.mainView?.initDetailWindow();
                this.mainView?.hideDetailWindow();
                this.mainView?.bindDetailWindowInteractions();
              }

            } else {
              this.features = this.fullFeatures;
            }
          }



          if (compare) {
            this.metaCompare = data.meta;
            console.log('Compare meta loaded:', this.metaCompare, data.meta);
            const availableObsColsCompare = this.getDgeaObsCols(true);
            if (availableObsColsCompare.length && !availableObsColsCompare.includes(this.selectedDgeaObsColCompare)) {
              this.selectedDgeaObsColCompare = availableObsColsCompare[0];
            }
            this.dgeaReadyCompare = !!this.metaCompare?.['dgea']?.[this.selectedDgeaObsColCompare];
            if (this.dgeaReadyCompare) {
              this.initDgeaSelection(true);
            }

          } else {
            this.meta = data.meta;
            const availableObsCols = this.getDgeaObsCols();
            if (availableObsCols.length && !availableObsCols.includes(this.selectedDgeaObsCol)) {
              this.selectedDgeaObsCol = availableObsCols[0];
            }
            this.dgeaReady = !!this.meta?.['dgea']?.[this.selectedDgeaObsCol];
            if (this.dgeaReady) {
              this.initDgeaSelection(false);
            }
          }




          const leidenClusterAnnotations = compare ? this.metaCompare?.['leiden_cluster_annotations'] : this.meta?.['leiden_cluster_annotations'];
          if (leidenClusterAnnotations && typeof leidenClusterAnnotations === 'object') {
            const clusterIds = Object.keys(leidenClusterAnnotations).map(Number).sort((a, b) => a - b);
            if (compare) {
              this.clusterCountCompare = clusterIds.length;
              this.availableClusterIdsCompare = clusterIds;
            } else {
              this.clusterCount = clusterIds.length;
              this.availableClusterIds = clusterIds;
            }
          }

          const interval = compare ? this.metaCompare?.['interval'] : this.meta?.['interval'];
          if (Array.isArray(interval) && interval.length > 0) {
            if (compare) {
              this.maxIntervalCompare = interval.length - 1;
            } else {
              this.maxInterval = interval.length - 1;
            }
          }

          this.selectedRegulatoryScore =
            compare ? this.metaCompare['grn_score_names']?.[0] : this.meta['grn_score_names']?.[0] || null;
          if (compare) {
            this.currentCompareLegendType = this.isContinuousScale(this.selectedCompareView, this.compareFeatures, true) ? 'continuous' : 'categorical';
            this.geneSetsGenie3Compare = this.metaCompare['genie_genesets'] || {};
            this.geneSetsSpongeCompare = this.metaCompare['sponge_genesets'] || {};
          } else {
            this.currentLegendType = this.isContinuousScale(this.selectedView, this.features, false) ? 'continuous' : 'categorical';
            this.geneSetsGenie3 = this.meta['genie_genesets'] || {};
            this.geneSetsSponge = this.meta['sponge_genesets'] || {};
          }
          // Populate dropdown options from gene set keys
          this.genie3Elements = this.sortedByGeneLabel(Object.keys(this.geneSetsGenie3));
          this.spongeElements = this.sortedByGeneLabel(Object.keys(this.geneSetsSponge));
          // Bug fixed here: this used to always assign to the main (non-Compare) fields even when
          // compare===true, so selectedGeneSetGenie3Compare/selectedGeneSetSpongeCompare were never
          // set (stayed null) -- the compare panel showed "None" while main showed a real default,
          // and getActiveFeatureId(true) then fell back to a bogus `obs::regulatory_scores` id
          // (the view name itself, not a real feature) for the Live Correlation drawer.
          if (compare) {
            this.selectedGeneSetGenie3Compare =
              Object.keys(this.metaCompare['genie_genesets'] || {})[0] || null;
            this.selectedGeneSetSpongeCompare =
              Object.keys(this.metaCompare['sponge_genesets'] || {})[0] || null;
          } else {
            this.selectedGeneSetGenie3 =
              Object.keys(this.meta['genie_genesets'] || {})[0] || null;
            this.selectedGeneSetSponge =
              Object.keys(this.meta['sponge_genesets'] || {})[0] || null;
          }

          if (compare) {
            this.isLoadingGenie3Compare = !!this.selectedGeneSetGenie3Compare;
            this.isLoadingSpongeCompare = !!this.selectedGeneSetSpongeCompare;
            this.previousGeneSetGenie3Compare = null;
            this.previousGeneSetSpongeCompare = null;
            this.selectedRegulatoryScoreCompare = this.metaCompare['grn_score_names']?.[0] || null;
          } else {
            this.isLoadingGenie3 = !!this.selectedGeneSetGenie3;
            this.isLoadingSponge = !!this.selectedGeneSetSponge;
            this.previousGeneSetGenie3 = null;
            this.previousGeneSetSponge = null;
            this.selectedRegulatoryScore = this.meta['grn_score_names']?.[0] || null;
          }
          // Trigger initial graph visualization
          setTimeout(() => {
            this.onGeneSetChange(compare);
          }, 100);

        }
        const featuresForProps = compare ? this.compareFeatures : this.features;
        const firstProps = featuresForProps?.[0]?.properties || {};


        // start with whatever is available on the first feature, but also make
        // sure that the set contains the "known" columns we care about so that
        // they are present (albeit disabled) until the corresponding data
        // arrives.  This mirrors the behaviour you wanted for regulatory scores
        // without hardcoding a single property.
        // 'spatial_feature': any obsm feature picked in the Spatial Correlation tab that has no view of its
        // own (VIPER / ssGSEA / GSVA / ULM TF scores, Tangram cell types, ligand-receptor scores, ...).
        const scoreKeys = ['leiden', 'regulatory_scores', 'gene_expression', 'spatial_feature'];
        const lianaKeys = [
          'ligand_receptor_relationships',
          'cell_comp_tf_activity_similarity',
          'tf_activity',
          'pathway_activity',
        ];

        // Only real attributes: no coordinates / identifiers (array_col, barcode, ...) and nothing constant or
        // unique per spot (sample, in_tissue, ...), the same rule the Further Attributes table uses.
        const allKeys = new Set<string>(
          Object.keys(firstProps).filter((k) => {
            const val = firstProps[k];
            return (typeof val === 'string' || typeof val === 'number')
              && !isSpatialOrIdentifierKey(k)
              && !isUninformativeAttribute(k, featuresForProps);
          })
        );
        scoreKeys.forEach((k) => allKeys.add(k));
        lianaKeys.forEach((k) => allKeys.add(k));

        // Leiden centrality metrics (degree/closeness centrality, average clustering) are
        // intentionally excluded from the "Color hexagons by" dropdown — they're only reachable
        // by clicking the corresponding metric in the Cluster Information tab (see
        // ClusterInfoPanelComponent.metricSelected / onFurtherAttributeSelected), since they only
        // make sense in the context of an already-selected cluster.
        this.leidenCentralityProps.forEach((k) => allKeys.delete(k));
        compare ? this.colorablePropertiesCompare = Array.from(allKeys) : this.colorableProperties = Array.from(allKeys);
        console.log('Initial colourable properties (including potential ones):',
          compare ? this.colorablePropertiesCompare : this.colorableProperties);

        // Alphabetical order
        compare ? this.colorablePropertiesCompare.sort((a, b) => a.localeCompare(b)) : this.colorableProperties.sort((a, b) => a.localeCompare(b));

        // Group similar properties together
        const chromvarKeys = ['chromvar_total_sum'];
        const currentProps = compare ? this.colorablePropertiesCompare : this.colorableProperties;
        const currentgroupedProperties = [
          { key: 'Scores', value: currentProps.filter((p) => scoreKeys.includes(p)) },
          { key: 'Local similarity (LIANA+)', value: currentProps.filter((p) => lianaKeys.includes(p)) },
          { key: 'ChromVAR', value: currentProps.filter((p) => chromvarKeys.includes(p)) },
          {
            key: 'Further Attributes', value: currentProps.filter(
              (p) => !scoreKeys.includes(p) && !lianaKeys.includes(p) && !chromvarKeys.includes(p)
            )
          },
        ];

        compare ? this.groupedPropertiesCompare = currentgroupedProperties : this.groupedProperties = currentgroupedProperties;


        // compute availability for everything we've decided to show
        const candidates = new Set(compare ? this.colorablePropertiesCompare : this.colorableProperties);

        const targetAvailabilityMap: { [prop: string]: boolean } = {};

        candidates.forEach((prop) => {
          if (prop === 'regulatory_scores') {
            targetAvailabilityMap[prop] = this.hasRegulatoryScoresData(compare);
          } else if (prop === 'gene_expression') {
            targetAvailabilityMap[prop] = this.hasGeneExpressionData(compare);
          }
          else if (prop === 'co_occurrence') {
            targetAvailabilityMap[prop] = this.hasCoOccurrenceData(compare);

          } else if (this.leidenCentralityProps.includes(prop)) {
            targetAvailabilityMap[prop] = (compare ? this.compareFeatures : this.features).some((f) => {
              // FIX: Added 'compare' argument to getLeidenClusterAnnotation
              const val = this.getLeidenClusterAnnotation(f.properties.leiden, compare)?.centrality?.[prop];
              return val !== undefined && val !== null && val !== '';
            });
          } else {
            targetAvailabilityMap[prop] = (compare ? this.compareFeatures : this.features).some((f) => {
              const val = f.properties ? f.properties[prop] : undefined;
              return val !== undefined && val !== null && val !== '';
            });
          }
        });

        // Conditionally assign the calculated map to the correct view
        if (compare) {
          this.propertyAvailabilityCompare = targetAvailabilityMap;
        } else {
          this.propertyAvailability = targetAvailabilityMap;
        }
        console.log(`Property availability map (${compare ? 'compare' : 'main'}):`, targetAvailabilityMap);

        const firstAvailableProperty = compare
          ? this.colorablePropertiesCompare.find((p) => this.propertyAvailable(p, true))
          : this.colorableProperties.find((p) => this.propertyAvailable(p, false));

        if (compare) {
          if (this.propertyAvailable('cell_type', true)) {
            this.selectedCompareView = 'cell_type';
          } else if (this.propertyAvailable('leiden', true)) {
            this.selectedCompareView = 'leiden';
          } else if (this.propertyAvailable('regulatory_scores', true)) {
            this.selectedCompareView = 'regulatory_scores';
          } else if (firstAvailableProperty) {
            this.selectedCompareView = firstAvailableProperty;
          } else {
            // Keep empty when nothing is available.
            this.selectedCompareView = this.colorablePropertiesCompare[0] || '';
          }
          this.currentCompareLegendType = this.isContinuousScale(this.selectedCompareView, this.compareFeatures, true) ? 'continuous' : 'categorical';
        } else {
          if (this.propertyAvailable('cell_type', false)) {
            this.selectedView = 'cell_type';
          } else if (this.propertyAvailable('leiden', false)) {
            this.selectedView = 'leiden';
          } else if (this.propertyAvailable('regulatory_scores', false)) {
            this.selectedView = 'regulatory_scores';
          } else if (firstAvailableProperty) {
            this.selectedView = firstAvailableProperty;
          } else {
            // Keep empty when nothing is available.
            this.selectedView = this.colorableProperties[0] || '';
          }
          this.currentLegendType = this.isContinuousScale(this.selectedView, this.features, false) ? 'continuous' : 'categorical';
        }



        (compare ? this.compareView : this.mainView)?.renderHexagons(this.buildRenderContext(compare));
        // With "same scale" the other map's scale depends on this dataset's extent too.
        if (this.compareMode && this.compareSameScale) {
          this.rerenderMapGeometry(!compare);
        }

        this.onColorbyPropertyChange(compare);
        this.autoSelectDefaultCluster(compare);
        setTimeout(() => {
          this.setMapLoading(false, compare);
          this.checkInitializationComplete(compare);
        }, 0);
      })
      .catch((error) => {
        console.error('Error loading or rendering data:', error);
        this.setMapLoading(false, compare);
        this.checkInitializationComplete(compare);
      });
  }

  private toNumber(v: unknown): number {
    if (typeof v === 'number') return v;
    if (typeof v === 'string') {
      const n = parseFloat(v);
      return Number.isFinite(n) ? n : NaN;
    }
    return NaN;
  }

  private normalizeGeneKey(gene: string): string {
    return gene.trim().toLowerCase();
  }

  private buildGeneDomainCacheKey(datasetId: string, gene: string): string {
    return `${datasetId}::${this.normalizeGeneKey(gene)}`;
  }

  private getGeneDomainRequests(): Array<{ datasetId: string; gene: string; cacheKey: string }> {
    const requests: Array<{ datasetId: string; gene: string; cacheKey: string }> = [];
    const seen = new Set<string>();

    const add = (datasetId: string | undefined, gene: string | null) => {
      const cleanGene = (gene ?? '').trim();
      if (!datasetId || !cleanGene) return;
      const cacheKey = this.buildGeneDomainCacheKey(datasetId, cleanGene);
      if (seen.has(cacheKey)) return;
      seen.add(cacheKey);
      requests.push({ datasetId, gene: cleanGene, cacheKey });
    };

    if (this.selectedView === 'gene_expression') {
      add(this.selectedDataset?.id, this.selectedGeneExpressionMain);
    }

    if (this.compareMode && this.selectedCompareView === 'gene_expression') {
      const compareDatasetId = this.selectedDatasetCompare?.id ?? this.selectedDataset?.id;
      const compareGene = this.selectedGeneExpressionCompare ?? this.selectedGeneExpressionMain;
      add(compareDatasetId, compareGene);
    }

    return requests;
  }

  private getGeneDomainContextKey(requests: Array<{ cacheKey: string }>): string {
    return requests.map(r => r.cacheKey).sort().join('|');
  }

  private getSharedDomainForGeneExpressionView(): { min: number; max: number } | null {
    return this.sharedGeneExpressionDomain;
  }

  /**
   * Every cell of one map, including those a Xenium-type map does not draw on its base layer.
   * Bound as the gene-expression tables' [features] so their "Show" writes the values into all
   * cells and the magnifier (which draws from the full set) shows them too. Returns the existing
   * array (no copy), so it is safe in a template binding.
   */
  public allMapCells(compare: boolean): CellFeature[] {
    if (compare) {
      return this.isXeniumCompare && this.fullCompareFeatures.length ? this.fullCompareFeatures : this.compareFeatures;
    }
    return this.isXenium && this.fullFeatures.length ? this.fullFeatures : this.features;
  }

  /** Everything renderHexagons() needs for one side, from the current state. */
  private buildRenderContext(compare: boolean): HexagonRenderContext {
    const ownFull = compare ? this.fullCompareFeatures : this.fullFeatures;
    const otherFull = compare ? this.fullFeatures : this.fullCompareFeatures;
    return {
      features: compare ? this.compareFeatures : this.features,
      // Both sides: downsampled base layer + magnifier for Xenium-type datasets.
      isXenium: compare ? this.isXeniumCompare : this.isXenium,
      fullFeatures: ownFull,
      selectedView: compare ? this.selectedCompareView : this.selectedView,
      legendType: compare ? this.currentCompareLegendType : this.currentLegendType,
      // Always the main view's ordinal scale — see HexagonRenderContext.colorScale doc.
      colorScale: this.selectedView === 'leiden' ? this.leidenColorScale : this.colorScale,
      continuousColorScale: compare ? this.continuousColorScaleCompare : this.continuousColorScale,
      leidenClusterAnnotations: (compare ? this.metaCompare : this.meta)?.['leiden_cluster_annotations'],
      leidenCentralityProps: this.leidenCentralityProps,
      sharedScaleFeatures: this.compareMode && this.compareSameScale && otherFull.length ? otherFull : null,
      spotShape: this.spotShape,
      coordScale: this.coordScaleOf(compare),
    };
  }

  /** Data units per micron of the geojson coordinates: meta.coordinate_scale, else the pipeline's 0.5 (all files built before it was recorded). */
  private coordScaleOf(compare: boolean): number {
    const v = Number((compare ? this.metaCompare : this.meta)?.['coordinate_scale']);
    return Number.isFinite(v) && v > 0 ? v : 0.5;
  }

  /**
   * Re-projects one map in place (same cells and colors, new geometry) -- used when the compare
   * extent mode changes or the other map's dataset changes under "same scale". updateHexColors
   * then reapplies the normalized color mapping and the magnifier, exactly as after a load.
   */
  private rerenderMapGeometry(compare: boolean): void {
    const view = compare ? this.compareView : this.mainView;
    const hasData = compare ? this.compareFeatures.length > 0 : this.features.length > 0;
    if (!view?.g || !hasData || (compare && !this.compareMode)) return;
    view.renderHexagons(this.buildRenderContext(compare));
    this.updateHexColors(compare ? '#hexbin-compare' : '#hexbin');
  }

  /** Label / icon / tooltip of the tile option, by the main map's layout (hexagons, squares or a binned heatmap). */
  public get tileOption(): { label: string; icon: string; tooltip: string } {
    switch (this.mainView?.layoutKind) {
      case 'square-lattice':
        return { label: 'Squares', icon: 'grid_view', tooltip: 'Spots as the tiles of their square / rectangular grid (binned data, e.g. Visium HD, Stereo-seq, or the pipeline\'s Xenium/MERFISH gridding)' };
      case 'cells':
        return { label: 'Heatmap', icon: 'blur_on', tooltip: 'Binned heatmap: a hexagon grid over the tissue, each bin coloured by the mean (continuous) or most frequent category of the cells inside it. Display only, bins get finer as you zoom in; zoomed in far enough, the cells are shown.' };
      default:
        return { label: 'Hexagons', icon: 'hexagon', tooltip: 'Spots as tiled hexagons (hexagonal spot lattice, e.g. Visium)' };
    }
  }

  /** Spot shape selector (Circles | tile toggle group). */
  public setSpotShape(shape: SpotShape): void {
    if (shape === this.spotShape) return;
    this.spotShape = shape;
    try {
      localStorage.setItem('swarm.spotShape', this.spotShape);
    } catch {
      /* storage unavailable: the choice just isn't remembered */
    }
    this.rerenderMapGeometry(false);
    this.rerenderMapGeometry(true);
  }

  /**
   * The "Same scale" button only does something when the two maps differ in size: it draws both at the
   * same microns per pixel, so for two sections of the same extent (or the same dataset on both sides)
   * nothing would change. Same units on both sides are required (shared projection works in data units).
   * Stays visible while it is switched on so it can be switched off.
   */
  public get sameScaleUseful(): boolean {
    if (!this.compareMode) return false;
    if (this.compareSameScale) return true;
    const a = this.fullFeatures;
    const b = this.fullCompareFeatures;
    if (!a?.length || !b?.length || a === b) return false;
    if (this.coordScaleOf(false) !== this.coordScaleOf(true)) return false;
    const ext = (f: CellFeature[]): number => {
      const bb = HexagonViewComponent.planarBounds(f);
      return Math.max(bb[1][0] - bb[0][0], bb[1][1] - bb[0][1]);
    };
    const ea = ext(a);
    const eb = ext(b);
    return ea > 0 && eb > 0 && Math.abs(ea / eb - 1) > 0.03;
  }

  /** "Same scale" toggle in compare mode (see compareSameScale). */
  public toggleCompareSameScale(): void {
    this.compareSameScale = !this.compareSameScale;
    this.rerenderMapGeometry(false);
    this.rerenderMapGeometry(true);
  }

  /** True when a drawn map is a single-cell (Xenium / MERFISH type) dataset: shows the map info button. */
  public get hasCellMap(): boolean {
    return this.isXenium || (this.compareMode && this.isXeniumCompare);
  }

  /** Tooltip of the map info button: what is drawn, why only some cells, and how circle sizes are chosen. */
  public cellMapInfo(): string {
    const total = this.fullFeatures.length;
    const drawn = this.features.length;
    const counts = total ? ` Here: ${drawn.toLocaleString()} of ${total.toLocaleString()} cells.` : '';
    return (
      'Each circle is one cell at its centroid (not individual transcripts). ' +
      'To keep the map fast, at most ~5,000 cells are drawn at a time: a random sample of the cells in view. Zoomed out you see a thin sample, zooming in adds cells until all cells in view are drawn.' + counts +
      ' The magnifier (double-click the map) draws all cells inside its window. ' +
      'Tables, correlations, cluster counts and statistics always use all cells. ' +
      'Circle size: the area of each circle equals the cell area from the Xenium/MERFISH cell segmentation ' +
      '(radius = sqrt(area / pi)), so it approximates, but is not, the segmented cell outline. ' +
      'Where cells touch, circles can still overlap a little, since a circle is wider than most cell shapes. ' +
      'Cells without an area get the median size.'
    );
  }

  /** At most ~5k cells are drawn for Xenium-type / very large datasets (every n-th cell). */
  private downsampleForDisplay(features: CellFeature[], isXeniumType: boolean): CellFeature[] {
    if (!isXeniumType && features.length <= 50000) return features;
    const step = Math.ceil(features.length / 5000);
    return step > 1 ? features.filter((_, i) => i % step === 0) : features;
  }

  private cloneGeoJsonData(data: GeoJsonData | null): GeoJsonData | null {
    if (!data) return null;

    try {
      if (typeof structuredClone === 'function') {
        return structuredClone(data);
      }
    } catch (e) {
      console.warn('[compare:data] structuredClone failed, falling back to JSON clone', e);
    }

    return JSON.parse(JSON.stringify(data)) as GeoJsonData;
  }

  private async loadCompareGeoJsonData(): Promise<GeoJsonData | null> {
    const comparePath = this.selectedDatasetCompare?.geojson_path
      ?? this.selectedDataset?.geojson_path
      ?? this.dataPath;

    if (!comparePath) {
      console.warn('[compare init] no compare geojson path available');
      return null;
    }

    const fullUrl = comparePath.startsWith('/api/')
      ? `${this.sessionService.apiUrl}${comparePath}`
      : comparePath;

    const response = await fetch(fullUrl, { credentials: 'include' });
    if (!response.ok) {
      throw new Error(`HTTP Error: ${response.status} ${response.statusText} (${fullUrl})`);
    }

    const data = await response.json() as GeoJsonData;
    console.log('[compare init] loaded geojson from path', {
      comparePath,
      fullUrl,
      featureCount: data?.features?.length ?? 0,
      selectedCompareDatasetId: this.selectedDatasetCompare?.id ?? null,
      selectedMainDatasetId: this.selectedDataset?.id ?? null,
    });

    return data;
  }

  private extractViewValue(feature: CellFeature, view: string, isCompare = false): unknown {
    if (this.leidenCentralityProps.includes(view)) {
      return this.getLeidenClusterAnnotation(feature.properties.leiden, isCompare)?.centrality?.[view];
    }
    if (this.isPadjView(isCompare, view)) {
      return padjToNegLog10(feature.properties[view]);
    }
    return feature.properties[view];
  }

  private collectFiniteValuesForView(
    features: CellFeature[],
    view: string,
    isCompare = false
  ): number[] {
    return features
      .map((f) => this.toNumber(this.extractViewValue(f, view, isCompare)))
      .filter((n) => Number.isFinite(n));
  }

  private getMinMaxForView(
    features: CellFeature[],
    view: string,
    compare: boolean = false
  ): { min: number; max: number } | null {
    const values = this.collectFiniteValuesForView(features, view, compare);
    if (!values.length) {
      console.log('[domain:getMinMaxForView] no finite values', {
        view,
        featureCount: features.length,
      });
      return null;
    }
    // Plain loop rather than Math.min(...values): spreading a large array as call arguments
    // throws a RangeError once the cell count exceeds the engine's argument limit.
    let min = Infinity;
    let max = -Infinity;
    for (const v of values) {
      if (v < min) min = v;
      if (v > max) max = v;
    }
    return { min, max };
  }

  private getMergedMinMaxForView(view: string): { min: number; max: number } | null {
    // Generalized: always merges min/max for both main and compare for a given view
    const mainFeatures = this.features || [];
    const compareFeatures = this.compareFeatures || [];
    if (!mainFeatures.length && !compareFeatures.length) return null;
    const mainMinMax = mainFeatures.length ? this.getMinMaxForView(mainFeatures, view, false) : null;
    const compareMinMax = compareFeatures.length ? this.getMinMaxForView(compareFeatures, view, true) : null;
    if (!mainMinMax && !compareMinMax) return null;
    const min = [mainMinMax?.min, compareMinMax?.min].filter(x => x !== undefined).reduce((a, b) => Math.min(a as number, b as number));
    const max = [mainMinMax?.max, compareMinMax?.max].filter(x => x !== undefined).reduce((a, b) => Math.max(a as number, b as number));
    return { min, max };
  }

  private applySharedDomainAndRepaint(domain: { min: number; max: number } | null, contextKey: string, token: number): void {
    if (token !== this.geneDomainToken) return;
    this.sharedGeneExpressionDomain = domain;
    this.sharedGeneExpressionContextKey = domain ? contextKey : null;

    this.updateHexColors();
    if (this.compareMode) {
      this.updateHexColors('#hexbin-compare');
    }
  }

  private async refreshSharedGeneExpressionDomain(): Promise<void> {
    const requests = this.getGeneDomainRequests();
    if (!requests.length) {
      this.sharedGeneExpressionDomain = null;
      this.sharedGeneExpressionContextKey = null;
      return;
    }

    const contextKey = this.getGeneDomainContextKey(requests);
    const token = ++this.geneDomainToken;
    const now = Date.now();

    const pending = requests.filter((r) => {
      const cached = this.geneDomainCache.get(r.cacheKey);
      return !cached || cached.expiresAt <= now;
    });

    // Fetch pending gene stats if needed
    if (pending.length > 0) {
      this.setMapLoading(true, false);
      if (this.compareMode) this.setMapLoading(true, true);

      try {
        const results = await Promise.allSettled(
          pending.map((r) =>
            firstValueFrom(
              this.sessionService.callWithSession(() =>
                this.http.get<GeneStatsResponse>(
                  `${this.sessionService.apiUrl}/X_stats/${encodeURIComponent(r.gene)}?dataset_ids=${encodeURIComponent(r.datasetId)}`,
                  { withCredentials: true },
                )
              )
            )
          )
        );

        if (token !== this.geneDomainToken) {
          return;
        }

        results.forEach((result, idx) => {
          const req = pending[idx];
          if (result.status === 'fulfilled') {
            this.geneSymbolService.noteCanonical(req.gene, result.value.canonical_gene);
            this.geneDomainCache.set(req.cacheKey, {
              min: result.value.global_min,
              max: result.value.global_max,
              expiresAt: now + this.geneDomainCacheTtlMs,
            });
          } else {
            console.warn('[gene-domain] failed to fetch global stats', req, result.reason);
          }
        });
      } finally {
        this.setMapLoading(false, false);
        if (this.compareMode) this.setMapLoading(false, true);
      }
    }

    // Gather all valid cached domains
    const valid = requests
      .map((r) => this.geneDomainCache.get(r.cacheKey))
      .filter((v): v is { min: number; max: number; expiresAt: number } => !!v && v.expiresAt > Date.now());

    if (!valid.length) {
      this.applySharedDomainAndRepaint(null, contextKey, token);
      return;
    }

    const min = Math.min(...valid.map((v) => v.min));
    const max = Math.max(...valid.map((v) => v.max));
    this.applySharedDomainAndRepaint({ min, max }, contextKey, token);
  }

  public onGeneExpressionSelected(event: { gene: string; action: string }, isCompare: boolean): void {
    if (event.action !== 'gene_expression') return;
    const selectedGene = String(event.gene ?? '').trim();
    if (!selectedGene) return;

    if (!isCompare) {
      this.selectedGeneExpressionMain = selectedGene;
      this.loadedItemByView['gene_expression'] = selectedGene;
    } else {
      this.selectedGeneExpressionCompare = selectedGene;
      this.loadedItemByViewCompare['gene_expression'] = selectedGene;
    }

    this.refreshSharedGeneExpressionDomain();
  }

  /** A Show in one of the TF Activity tab's two ULM-based tables (per TF, by cell type): both sit in one tab,
   * so the map's view has to follow the table first (a tab click did that when they were separate tabs). */
  public onTfTableItemSelected(event: { gene: string; action: string }, view: string, mapView: string, compare: boolean = false): void {
    if (compare) this.selectedCompareView = mapView; else this.selectedView = mapView;
    this.onItemSelected(event, view, compare);
  }

  public onItemSelected(event: { gene: string; action: string }, view: string, compare: boolean = false): void {
    const selectedMap = compare ? this.selectedItemByViewCompare : this.selectedItemByView;
    selectedMap[view] = event.gene;
    // Some tables report a table-view name (e.g. ligand_receptor_global_scores) that is not the property
    // the map is coloured by (ligand_receptor_relationships): remember the loaded column under the map's own
    // view too, or p-value columns would not be recognised (-log10 scale + legend) and switching back to
    // another column would not clear that state.
    const mapView = compare ? this.selectedCompareView : this.selectedView;
    if (mapView && mapView !== view) {
      (compare ? this.loadedColumnByViewCompare : this.loadedColumnByView)[mapView] = event.action;
      (compare ? this.loadedItemByViewCompare : this.loadedItemByView)[mapView] = String(event.gene);
    }
    this.fetchAndUpdate(event.action, event.gene, compare, view);
  }

  /**
   * skipTabJump: true when this was triggered by the user clicking a sidebar tab (via
   * onTabColorChange) rather than the "Color hexagons by" dropdown — the tab is already the one
   * the user wants to be on, so re-deriving a tab from colorProp and jumping to it is not just
   * redundant but actively wrong whenever colorProp's own tab differs from the tab that was
   * clicked (e.g. "Footprints"/"DGEA" fall back to the 'cell_type' color
   * property, which getTabLabelForProperty maps to 'Cell Information' — without this guard,
   * clicking either tab immediately bounced back to Cell Information).
   */
  public onColorbyPropertyChange(compare: boolean = false, skipTabJump: boolean = false, preserveFeaturePin: boolean = false): void {
    // Clears the Live Correlation drawer's pinned feature (see getActiveFeatureId): that pin only
    // exists so the drawer can show an exact feature the "Compare"/bivariate actions chose (needed
    // because the generic derivation below can't always reconstruct e.g. a chromvar/pathway id
    // losslessly). It must not survive a plain color-by change made through any other path (a tab
    // click, a dropdown, a Further Attributes row) or the drawer keeps showing a stale pair forever
    // once ANY pin has ever been set. applySpatialCompareSync passes preserveFeaturePin=true for
    // its own two calls here -- it pins its exact chosen feature BEFORE calling this (so the
    // drawer's very first render already has the right value instead of a generic fallback that
    // can't losslessly reconstruct e.g. a chromvar/pathway id), and this must not immediately wipe
    // that pin back out again.
    if (!preserveFeaturePin && !this.tabJumpPreservesFeaturePin) {
      if (compare) {
        this.lastActiveFeatureCompare = null;
      } else {
        this.lastActiveFeatureMain = null;
      }
      // The drawer's [featureA]/[featureB] bindings call getActiveFeatureId() (see the
      // <app-live-correlation-drawer> template) rather than reading a plain field, so Angular
      // only re-evaluates them on its own next change-detection pass -- normally triggered
      // automatically by the same click/selection event that got us here, but a caller invoked
      // from outside that normal zone-triggered flow (e.g. a table row's own internal event
      // handling) could leave the drawer showing the just-cleared pin's stale feature until
      // something else happens to trigger CD. Forcing it here means the drawer can never lag
      // behind an actual color-by change while it's open.
      this.cdr.detectChanges();
    }

    const colorProp = compare ? this.selectedCompareView : this.selectedView;
    const targetView = compare ? this.compareView : this.mainView;
    targetView?.setCurrentView(colorProp, this.isActiveCategorical(compare));

    // Automatically jump sidebar to matching tab for the selected property
    if (!skipTabJump) {
      const matchingTabLabel = this.getTabLabelForProperty(colorProp, compare);
      if (preserveFeaturePin) {
        // See tabJumpPreservesFeaturePin's own doc: this jump can switch the outer category tab,
        // which re-enters this function (via onCategoryTabChange/onTabChange) for the inner tab
        // it reveals -- that nested call must not clear the pin this one was told to preserve.
        this.tabJumpPreservesFeaturePin = true;
        setTimeout(() => { this.tabJumpPreservesFeaturePin = false; }, 0);
      }
      this.jumpToTabByLabel(matchingTabLabel, compare);
    }

    const regulatoryScore = compare ? this.selectedRegulatoryScoreCompare : this.selectedRegulatoryScore;
    const geneSetGenie3 = compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3;
    const geneSetSponge = compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge;

    console.log('[onColorbyPropertyChange] colorByProperty changed to:', colorProp);

    const dualGeneExpressionCompare =
      this.compareMode &&
      this.selectedView === 'gene_expression' &&
      this.selectedCompareView === 'gene_expression';

    if (dualGeneExpressionCompare) {
      this.refreshSharedGeneExpressionDomain();
    } else {
      this.sharedGeneExpressionDomain = null;
      this.sharedGeneExpressionContextKey = null;
    }

    if (colorProp === 'regulatory_scores') {
      if (regulatoryScore?.endsWith('genie3') && geneSetGenie3) {
        this.fetchAndUpdate(regulatoryScore, geneSetGenie3, compare, undefined, false);
        this.updateSubgraphGenie3(compare);
        this.updateSubgraphSponge(compare);
      } else if (regulatoryScore?.endsWith('sponge') && geneSetSponge) {
        this.fetchAndUpdate(regulatoryScore, geneSetSponge, compare, undefined, false);
        this.updateSubgraphGenie3(compare);
        this.updateSubgraphSponge(compare);
      }
    }

    if (colorProp === 'leiden') {
      const cluster = compare ? this.selectedClusterCompare : this.selectedCluster;
      if (cluster !== null) {
        targetView?.extendCluster(cluster);
      }
    } else {
      targetView?.resetClusterExtension();
    }

    if (compare) {
      console.log('[onColorbyPropertyChange] Updating compare hexagons');
      this.updateHexColors('#hexbin-compare');
    } else {
      console.log('[onColorbyPropertyChange] Updating main hexagons');
      this.updateHexColors();
    }
  }

  /**
   * Determine whether the given view/property should be treated as a continuous numeric scale.
   * If `features` is provided, that dataset is used for the test (used for compare view). Otherwise
   * the main `this.features` is used.
   */
  isContinuousScale(view?: string, features?: CellFeature[], compare: boolean = false): boolean {
    const property = view ?? (compare ? this.selectedCompareView : this.selectedView);
    const sourceFeatures = Array.isArray(features)
      ? features
      : (compare ? this.compareFeatures : this.features) || [];

    // -log10(padj) is always a continuous scale (even when the raw padj is all 0 / few integers).
    if (this.isPadjView(compare, property)) return true;

    // Memoized: this is reached from template bindings (isActiveCategorical, categoricalProperties,
    // ...), i.e. on every change-detection pass, and scanning every cell each time cost ~150 ms per
    // pass on a 24k-cell dataset. See featureDataVersion for when the cache is invalidated.
    const cacheKey = `${compare ? 1 : 0}|${property}`;
    const cached = this.continuousScaleCache.get(cacheKey);
    if (cached && cached.features === sourceFeatures && cached.version === this.featureDataVersion) {
      return cached.result;
    }
    const result = this.computeIsContinuousScale(property, sourceFeatures, compare);
    this.continuousScaleCache.set(cacheKey, { features: sourceFeatures, version: this.featureDataVersion, result });
    return result;
  }

  private computeIsContinuousScale(property: string, sourceFeatures: CellFeature[], compare: boolean): boolean {

    const valuesRaw = sourceFeatures.map((f) => {
      if (this.leidenCentralityProps.includes(property)) {
        const clusterAnnotation = this.getLeidenClusterAnnotation(f.properties.leiden, compare);
        return clusterAnnotation?.centrality?.[property];
      }
      return f.properties[property];
    });

    // FILTER OUT undefined/null values so they don't evaluate to NaN and break the check
    const validRaw = valuesRaw.filter(v => v !== undefined && v !== null && v !== '');

    // If completely empty (e.g., initial state), default to continuous
    if (validRaw.length === 0) return true;

    // The data type stored with the data (meta.column_types, from the AnnData dtype) wins over any guess from the values.
    const declared = ((compare ? this.metaCompare : this.meta)?.['column_types'] as Record<string, string> | undefined)?.[property];
    if (declared === 'categorical') return false;
    if (declared === 'numeric') return true;

    const numericValues = validRaw.map((v) => this.toNumber(v));
    const allNumbers = numericValues.every((n) => Number.isFinite(n));
    const allIntegers = allNumbers && numericValues.every((n) => Number.isInteger(n));
    const uniqueIntegerCount = allIntegers ? new Set(numericValues).size : 0;
    // Integer codes with few values are categories. Columns named like a clustering / label (leiden_niche,
    // louvain_niche, cluster, domain, ...) are categories whatever the number of codes: a niche column with
    // 30 clusters is not a gradient.
    const shouldTreatAsCategorical =
      allIntegers && (uniqueIntegerCount <= 20 || (CATEGORICAL_NAME_HINT.test(property) && uniqueIntegerCount <= 300));

    return allNumbers && !shouldTreatAsCategorical && numericValues.length > 0;
  }

  /** Whether the currently colored-by property should drive cluster-highlighting behavior —
   * true for 'leiden' and any other categorical property (per isContinuousScale), false for
   * continuous ones (gene_expression, regulatory_scores, ...). */
  public isActiveCategorical(compare: boolean = false): boolean {
    const view = compare ? this.selectedCompareView : this.selectedView;
    return !!view && !this.isContinuousScale(view, undefined, compare);
  }

  /** Categorical properties eligible to drive the Cluster Information tab (the dropdown at its
   * top) — any colorable property whose values aren't a continuous scale, excluding the same
   * "silly" attributes (spatial coordinates, IDs, constant columns) hidden in Further Attributes. */
  public categoricalProperties(compare: boolean = false): string[] {
    const props = compare ? this.colorablePropertiesCompare : this.colorableProperties;
    const features = compare ? this.compareFeatures : this.features;
    // Memoized (bound in the template, so evaluated on every change-detection pass). Returning
    // the same array instance also keeps the *ngFor over it from re-diffing each pass.
    const cached = this.categoricalPropertiesCache[compare ? 1 : 0];
    if (cached && cached.props === props && cached.features === features && cached.version === this.featureDataVersion) {
      return cached.result;
    }
    const colTypes = ((compare ? this.metaCompare : this.meta)?.['column_types'] as Record<string, string> | undefined) ?? null;
    const result = props.filter(
      (p) =>
        // meta.column_types (when present) is authoritative: a column declared numeric (probe counts, z_level, ...) is
        // never offered, whatever its values look like. 'leiden' is always kept; without column_types: old behaviour.
        (p === 'leiden' || !colTypes || colTypes[p] !== 'numeric') &&
        !this.isContinuousScale(p, undefined, compare) &&
        !isSpatialOrIdentifierKey(p) &&
        !isUninformativeAttribute(p, features),
    );
    this.categoricalPropertiesCache[compare ? 1 : 0] = { props, features, version: this.featureDataVersion, result };
    return result;
  }

  /**
   * Bumped whenever per-cell property values may have changed in place (every updateHexColors()
   * call, which follows each fetch that writes new values onto the features). Together with the
   * identity of the features array (replaced on every dataset load) this invalidates the
   * memoized per-cell scans below.
   */
  private featureDataVersion = 0;
  private continuousScaleCache = new Map<string, { features: CellFeature[]; version: number; result: boolean }>();
  private categoricalPropertiesCache: Array<
    { props: string[]; features: CellFeature[]; version: number; result: string[] } | undefined
  > = [];
  private activeClusterValuesCache: Array<
    { view: string; features: CellFeature[]; version: number; result: (string | number)[] } | undefined
  > = [];

  /** Distinct values of the currently active categorical property, for the "cluster" select
   * dropdown in the Cluster Information tab. For 'leiden' this reuses availableClusterIds
   * (populated once from leiden_cluster_annotations when data loads); for any other categorical
   * property, computed from the actual distinct values present on the features. */
  public activeClusterValues(compare: boolean = false): (string | number)[] {
    const view = compare ? this.selectedCompareView : this.selectedView;
    if (view === 'leiden') {
      return compare ? this.availableClusterIdsCompare : this.availableClusterIds;
    }
    // A continuous colouring (gene expression, scores, ...) has no clusters: listing its distinct values gave one entry
    // per cell (9,819 options on the 186k-cell PDX set) and took seconds.
    if (!this.isActiveCategorical(compare)) return EMPTY_CLUSTER_VALUES;
    // All cells, so rare values missing from the downsampled Xenium overview are still listed.
    const features = this.allMapCells(compare) || [];
    // Memoized: bound to an @Input() in the template, so a fresh array on every change-detection
    // pass both rescanned every cell and re-triggered the child's ngOnChanges each time.
    const cached = this.activeClusterValuesCache[compare ? 1 : 0];
    if (cached && cached.view === view && cached.features === features && cached.version === this.featureDataVersion) {
      return cached.result;
    }
    const values = new Set<string | number>();
    features.forEach((f) => {
      const raw = f.properties?.[view] as string | number | undefined;
      if (raw !== undefined && raw !== null && raw !== '') values.add(raw);
    });
    const result = Array.from(values).sort((a, b) => String(a).localeCompare(String(b)));
    this.activeClusterValuesCache[compare ? 1 : 0] = { view, features, version: this.featureDataVersion, result };
    return result;
  }


  private cellTypeColorCache: Array<{ features: CellFeature[]; property: string; version: number; fn: (v: string) => string } | undefined> = [undefined, undefined];

  /**
   * Colour function for the Cell Type Distribution list of the Cluster panel. It follows the colours of
   * the cell-type attribute itself (same algorithm as when the map is coloured by it), not whatever
   * the map currently draws. The returned function is cached so the input binding stays stable.
   */
  cellTypeColor(compare: boolean): (v: string) => string {
    const features = (compare ? this.compareFeatures : this.features) || [];
    const property = compare ? this.compareClusterCellTypeProperty : this.clusterCellTypeProperty;
    const slot = compare ? 1 : 0;
    const hit = this.cellTypeColorCache[slot];
    if (hit && hit.features === features && hit.property === property && hit.version === this.featureDataVersion) return hit.fn;
    let fn: (v: string) => string = this.colorScale;
    if (property) {
      const { domain, colors } = this.categoricalColors(this.allMapCells(compare).map((f) => (f.properties as any)?.[property]), property, compare);
      const map = new Map(domain.map((c, i) => [c, colors[i]]));
      fn = (v: string) => map.get(String(v)) ?? this.colorScale(v);
    }
    this.cellTypeColorCache[slot] = { features, property, version: this.featureDataVersion, fn };
    return fn;
  }

  private getViewVariablesToUpdate(containerName: string) {
    const isMainView = containerName === '#hexbin';
    const viewToUpdate = isMainView ? this.selectedView : this.selectedCompareView;
    const featuresToUpdate = isMainView ? this.features : (this.compareFeatures || []);
    const gToUpdate = isMainView ? this.mainView?.g : this.compareView?.g;
    const ordinalScaleToUpdate = viewToUpdate === 'leiden'
      ? (isMainView ? this.leidenColorScale : this.leidenColorScaleCompare)
      : (isMainView ? this.colorScale : this.colorScaleCompare);
    const continuousScaleToUpdate = isMainView ? this.continuousColorScale : this.continuousColorScaleCompare;
    // Pass the compare flag to isContinuousScale for correct logic
    const isContinuous = this.isContinuousScale(viewToUpdate, featuresToUpdate, !isMainView);
    const legendContainerName = isMainView ? 'svg-legend' : 'svg-legend-compare';
    const legendGradientName = isMainView ? 'svg-legend-gradient' : 'svg-legend-gradient-compare';
    return {
      isMainView,
      view: viewToUpdate,
      svg: isMainView ? this.mainView?.svg : this.compareView?.svg,
      features: featuresToUpdate,
      g: gToUpdate,
      ordinal: ordinalScaleToUpdate,
      continuous: continuousScaleToUpdate,
      isContinuous,
      legendContainerName,
      legendGradientName,
      getLegendDomain: () => isMainView ? this.currentLegendDomain : this.currentLegendDomainCompare,
      setLegendDomain: (v: any[]) => { if (isMainView) this.currentLegendDomain = v; else this.currentLegendDomainCompare = v; },
      getLegendType: () => isMainView ? this.currentLegendType : this.currentCompareLegendType,
      setLegendType: (t: 'continuous' | 'categorical') => { if (isMainView) this.currentLegendType = t; else this.currentCompareLegendType = t; }
    } as const;
  }

  // This function checks if the selected view/property is available in the features. If not, it falls back to a default property or the first available property.

  private getAvailableView(selectedView: string, features: CellFeature[], fallback: string = 'cell_type'): string {

    if (!features.length) return fallback;

    // 1. Always trust dynamically fetched properties (even if sparse/empty on cell 0)
    const dynamicProps = [
      'gene_expression', 'regulatory_scores', 'ligand_receptor_relationships',
      'cell_comp_tf_activity_similarity', 'tf_activity', 'pathway_activity', 'chromvar_total_sum'
    ];
    if (dynamicProps.includes(selectedView)) {
      return selectedView;
    }

    // 2. For static properties, check if it exists on the first feature
    const firstFeature = features[0];
    const hasProperty = this.leidenCentralityProps.includes(selectedView)
      ? true
      : selectedView in (firstFeature.properties || {});

    if (hasProperty) return selectedView;
    if (fallback in (firstFeature.properties || {})) return fallback;

    const keys = Object.keys(firstFeature.properties || {});
    return keys.length ? keys[0] : fallback;
  }

  public updateHexColors(containerName?: string): void {
    if (!containerName) {
      containerName = '#hexbin';
    }

    // Per-cell values may have just been rewritten in place (this is called after every fetch
    // that does so) -- invalidate the memoized per-cell scans.
    this.featureDataVersion++;

    // Determine which features and selected view to use
    const isMainView = containerName === '#hexbin';
    const features = isMainView ? this.features : this.compareFeatures;
    const selectedView = isMainView ? this.selectedView : this.selectedCompareView;
    // Use getAvailableView to ensure the property exists
    const viewToUse = this.getAvailableView(selectedView, features, 'cell_type');
    if (viewToUse !== selectedView) {
      console.warn(`[updateHexColors] Property "${selectedView}" not found, falling back to "${viewToUse}".`);
      // Optionally, update the selectedView variable here if you want the UI to reflect the fallback
      // if (isMainView) this.selectedView = viewToUse; else this.selectedCompareView = viewToUse;
    }

    // Get the rest of the view variables (scales, g, etc.)
    const viewVariablesToUpdate = this.getViewVariablesToUpdate(containerName);

    // Overwrite the view property for this rendering
    // (since viewVariablesToUpdate.view is readonly, just use viewToUse in all logic below)
    let valuesRaw: any[] = [];
    if (features.length > 0) {
      const firstFeature = features[0];
      const hasProperty = this.leidenCentralityProps.includes(viewToUse)
        ? true
        : viewToUse in (firstFeature.properties || {});

      if (!hasProperty) {
        console.warn('[updateHexColors] Property not found in features! Available:', Object.keys(firstFeature.properties || {}));
        // Optionally, show a user-facing message here
      }
    }

    const targetView = isMainView ? this.mainView : this.compareView;
    targetView?.setCurrentView(viewToUse, !this.isContinuousScale(viewToUse, features, !isMainView));

    const layerToColor = (
      (isMainView ? this.isXenium : this.isXeniumCompare)
        ? targetView?.baseLayer
        : viewVariablesToUpdate.g
    ) as unknown as d3.Selection<SVGGElement, any, any, any>;

    // Safety check: if layerToColor is null/undefined, skip the color update
    if (!layerToColor) {
      console.warn(`[updateHexColors] Layer not found for ${containerName}`);
      return;
    }

    // Keyed by barcode. The join must NOT go by index: the selected / previewed cell's path is raise()d to the end of
    // its group (HexagonViewComponent.updateSelectionHighlight / previewCell), so DOM order no longer equals feature
    // order, and an index join then handed every later path another cell's datum. Colours, clicks, hover tooltips and
    // the selection frame all read that datum, so they landed on the wrong hexagons after the next recolor.
    const sel = layerToColor
      .selectAll<SVGPathElement, CellFeature>('path')
      .data(features, (d: any) => d?.properties?.barcode);

    if (containerName === '#hexbin-compare' && this.compareMode && sel.size() === 0) {
      console.warn('[updateHexColors] Compare layer has no paths; re-initializing compare plot');
      this.loadAndRenderData(this.selectedDatasetCompare?.geojson_path || '', true);
      return;
    }

    // Legend domain from ALL cells: the Xenium overview draws a subset, whose min/max and
    // category list can miss values that the magnifier then shows.
    valuesRaw = this.allMapCells(!isMainView).map((f) => this.extractViewValue(f, viewToUse, !isMainView));

    // Determine if the property is continuous
    const isContinuous = this.isContinuousScale(viewToUse, features, !isMainView);

    let fillOf: (d: CellFeature) => string;
    // Heatmap bins (single-cell maps): mean of the values / most frequent category, through the same colour mapping.
    let binColorer: BinColorer;

    if (isContinuous) {
      const compareSharedDomain = this.getPairedContinuousDomainForCompare();
      const sharedDomain = compareSharedDomain ?? (viewToUse === 'gene_expression'
        ? this.getSharedDomainForGeneExpressionView()
        : null);

      // Min/max over the cells that actually have a value. Cells without one (null/'' -> NaN) are
      // skipped: Math.min(...values) returned NaN as soon as a single value was missing, which
      // made the domain fall back to [0, 1] and painted every real value (e.g. a depth of 91.6+)
      // in the darkest color.
      let min = Infinity;
      let max = -Infinity;
      if (sharedDomain) {
        min = sharedDomain.min;
        max = sharedDomain.max;
      } else {
        for (const raw of valuesRaw) {
          const n = this.toNumber(raw);
          if (!Number.isFinite(n)) continue;
          if (n < min) min = n;
          if (n > max) max = n;
        }
      }

      if (!Number.isFinite(min) || !Number.isFinite(max)) {
        min = 0;
        max = 1;
      }

      // -log10(padj): clip the colour scale at PADJ_NEGLOG_CLIP so a few huge values (exact
      // zeros -> 300) do not flatten the map; the legend maximum then reads ">=" the clip.
      if (this.isPadjView(!isMainView, viewToUse)) {
        max = Math.min(max, PADJ_NEGLOG_CLIP);
        min = Math.min(min, max);
      }

      // Legend shows the real value range of this view.
      viewVariablesToUpdate.setLegendDomain([min, max]);
      viewVariablesToUpdate.setLegendType('continuous');

      if (min === max) {
        const eps = min === 0 ? 1 : Math.abs(min) * 0.01;
        min -= eps;
        max += eps;
      }

      // The scale itself stays on [0, 1] (the co-occurrence panel also feeds it normalized
      // intensities); values are normalized to that range here.
      viewVariablesToUpdate.continuous.domain([0, 1]);
      const continuous = viewVariablesToUpdate.continuous;
      const span = max - min;
      fillOf = (d) => {
        const n = this.toNumber(this.extractViewValue(d, viewToUse, !isMainView));
        return Number.isFinite(n) ? continuous(Math.min(1, Math.max(0, (n - min) / span))) : '#ccc';
      };
      const padj = this.isPadjView(!isMainView, viewToUse);
      binColorer = {
        kind: 'continuous',
        value: (d) => this.toNumber(this.extractViewValue(d, viewToUse, !isMainView)),
        color: (n) => continuous(Math.min(1, Math.max(0, (n - min) / span))),
        format: (n) => (padj || Math.abs(n) >= 100 ? n.toFixed(1) : n.toPrecision(3)),
      };
    } else {
      // categorical scale
      const ordinal = viewVariablesToUpdate.ordinal;
      const { domain, colors } = this.categoricalColors(valuesRaw, viewToUse, !isMainView);
      // Never wrap around: grow the palette if this property has more categories than colors.
      ensurePaletteCovers(ordinal, viewToUse === 'leiden' ? LEIDEN_CLUSTER_PALETTE : d3.schemeSet2, domain.length);
      ordinal.range(colors);
      ordinal.domain(domain);
      viewVariablesToUpdate.setLegendDomain(domain);
      viewVariablesToUpdate.setLegendType('categorical');

      fillOf = (d) => ordinal(String(this.extractViewValue(d, viewToUse, !isMainView)));
      binColorer = {
        kind: 'categorical',
        value: (d) => String(this.extractViewValue(d, viewToUse, !isMainView)),
        color: (v) => ordinal(v),
      };
    }

    sel.interrupt().attr('fill', fillOf);
    // The Xenium magnifier draws cells that are not in the downsampled base layer; give it the
    // exact same value -> color mapping instead of its own (un-normalized) one.
    targetView?.setFillAccessor(fillOf);
    targetView?.setBinColorer(binColorer);

    this.syncClusterHighlight(!isMainView);
    targetView?.updateSelectionHighlight();

    targetView?.refreshDetailWindowIfVisible();
    this.renderLegend(containerName);

  }

  public updateSubgraphGenie3(compare: boolean = false): void {
    const tokenKey = compare ? 'genie3_compare' : 'genie3';
    const token = this.nextRequestToken(tokenKey);
    console.log('Updating AUCELL graph for TF-GRN...');
    compare ? this.isLoadingGenie3Compare = true : this.isLoadingGenie3 = true;
    const geneSet = compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3;
    const datasetId = compare ? this.selectedDatasetCompare?.id : this.selectedDataset?.id;
    const graphContainerId = compare ? '#aucell_graph_genie3_compare' : '#aucell_graph_genie3';
    d3.select(graphContainerId).selectAll('*').remove();

    if (!geneSet || !datasetId) {
      compare ? this.isLoadingGenie3Compare = false : this.isLoadingGenie3 = false;
      this.checkInitializationComplete(compare);
      return;
    }

    this.sessionService
      .callWithSession(() =>
        this.http.get(
          `${this.sessionService.apiUrl}/geneset_connections_genie?gene_set_name=${encodeURIComponent(geneSet || '')}&dataset_id=${encodeURIComponent(datasetId || '')}`,
          { withCredentials: true },
        ),
      )
      .subscribe({
        next: (res) => {
          if (token !== this.requestTokens[tokenKey]) {
            compare ? this.isLoadingGenie3Compare = false : this.isLoadingGenie3 = false;
            this.checkInitializationComplete(compare);
            return;
          }
          {
            const payload: any = res;
            const data = payload['connections'] as { regulatoryGene: string; targetGene: string; weight: number }[];
            compare ? this.genie3NetworkCompare = data.map((d) => ({
              source: d.regulatoryGene,
              target: d.targetGene,
              weight: d.weight,
            })) : this.genie3Network = data.map((d) => ({
              source: d.regulatoryGene,
              target: d.targetGene,
              weight: d.weight,
            }));

            // slider_data may be returned as an object or an array; handle both safely
            const sliderData: any = payload['slider_data'];

            if (sliderData && typeof sliderData === 'object') {
              if (compare) {
                this.genie3SliderDataCompare = {
                  step: sliderData.step || 1,
                  min_border: sliderData.min_border || 0,
                  max_border: sliderData.max_border || 100,
                  default_value: sliderData.default_value || 50,
                };
                this.genie3WeightCutoffCompare = this.genie3SliderDataCompare.default_value;
              }
              else {
                this.genie3SliderData = {
                  step: sliderData.step || 1,
                  min_border: sliderData.min_border || 0,
                  max_border: sliderData.max_border || 100,
                  default_value: sliderData.default_value || 50,
                };
                this.genie3WeightCutoff = this.genie3SliderData.default_value;
              }
            }

            this.visualizeGenie3Subgraph(compare);

          }
        },
        error: (err) => {
          if (token !== this.requestTokens[tokenKey]) {
            compare ? this.isLoadingGenie3Compare = false : this.isLoadingGenie3 = false;
            this.checkInitializationComplete(compare);
            return;
          }
          console.error(
            `[Backend] Failed to load TF-GRN Connections for["${geneSet}"]`,
            err,
          );
          compare ? this.isLoadingGenie3Compare = false : this.isLoadingGenie3 = false;
          this.checkInitializationComplete(compare);
        },
      });
  }

  private getPairedContinuousDomainForCompare(): { min: number; max: number } | null {
    if (!this.compareMode) {
      console.log('[domain:getPaired] skipped: compare mode is off');
      return null;
    }

    const mainView = this.selectedView;
    const compareView = this.selectedCompareView;

    if (mainView !== 'gene_expression' || compareView !== 'gene_expression') {
      return null;
    }

    const mainFeatures = this.features || [];
    const compareFeatures = this.compareFeatures || [];

    if (!mainFeatures.length || !compareFeatures.length) {
      return null;
    }

    const mainIsContinuous = this.isContinuousScale(mainView, mainFeatures);
    const compareIsContinuous = this.isContinuousScale(compareView, compareFeatures);
    if (!mainIsContinuous || !compareIsContinuous) {
      console.log('[domain:getPaired] skipped: one side is not continuous', {
        mainView,
        compareView,
        mainIsContinuous,
        compareIsContinuous,
      });
      return null;
    }

    const mainMinMax = this.getMinMaxForView(mainFeatures, mainView);
    const compareMinMax = this.getMinMaxForView(compareFeatures, compareView, true);
    if (!mainMinMax || !compareMinMax) {
      console.log('[domain:getPaired] skipped: missing min/max', {
        mainView,
        compareView,
        mainMinMax,
        compareMinMax,
      });
      return null;
    }

    const merged = {
      min: Math.min(mainMinMax.min, compareMinMax.min),
      max: Math.max(mainMinMax.max, compareMinMax.max),
    };

    console.log('[domain:getPaired] merged domain', {
      mainView,
      compareView,
      mainMinMax,
      compareMinMax,
      merged,
    });

    return merged;
  }

  public visualizeGenie3Subgraph(compare: boolean = false): void {
    const graphContainerId = compare ? '#aucell_graph_genie3_compare' : '#aucell_graph_genie3';
    const geneSet = compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3;


    compare ? this.isLoadingGenie3Compare = true : this.isLoadingGenie3 = true;
    d3.select(graphContainerId).html('');

    // Parenthesised: the unparenthesised `a || compare ? x : y || compare ? z : w` chain this replaces
    // parsed as (a || compare) ? x : (y || compare) ? z : w, so the guard tested the wrong things.
    const genie3Net = compare ? this.genie3NetworkCompare : this.genie3Network;
    if (!geneSet || !genie3Net || genie3Net.length === 0) {
      compare ? this.isLoadingGenie3Compare = false : this.isLoadingGenie3 = false;
      this.checkInitializationComplete(compare);
      return;
    }

    let regulator = geneSet ?? '';
    // The compare side has its own gene sets (it may be a different dataset).
    let targets = (compare ? this.geneSetsGenie3Compare : this.geneSetsGenie3)[regulator] || [];

    let nodes: { id: string; x?: number; y?: number; group: number }[] = [];
    let edges: { source: string; target: string; weight: number }[] = [];

    let candidateEdges: { source: string; target: string; weight: number }[] = [];
    let slicedEdges: { source: string; target: string; weight: number }[] = [];

    if (compare) {
      candidateEdges = this.genie3NetworkCompare.filter((edge) => edge.weight > this.genie3WeightCutoffCompare).map((e) => ({
        source: String(e.source),
        target: String(e.target),
        weight: e.weight,
      }));
    }
    else {
      candidateEdges = this.genie3Network.filter((edge) => edge.weight > this.genie3WeightCutoff).map((e) => ({
        source: String(e.source),
        target: String(e.target),
        weight: e.weight,
      }));
    }
    candidateEdges.sort((a, b) => b.weight - a.weight);
    slicedEdges = candidateEdges.slice(0, compare ? this.genie3MinEdgesCompare : this.genie3MinEdges);

    // Infer nodes from edges
    const nodeSet = new Set<string>();

    slicedEdges.forEach((edge) => {
      if (!(nodeSet.has(edge.source) && nodeSet.has(edge.target))) {
        nodeSet.add(edge.source);
        nodeSet.add(edge.target);
      }
    });

    // Add regulator to node set
    nodeSet.add(regulator);

    // Readd edges that passed the cutoff
    candidateEdges.forEach((edge) => {
      if (nodeSet.has(edge.source) && nodeSet.has(edge.target)) {
        edges.push(edge);
      }
    });

    // Add nodes with groups
    nodeSet.forEach((nodeId) => {
      if (nodeId === regulator) {
        nodes.push({ id: nodeId, group: 0 });
      } else if (targets.includes(nodeId)) {
        nodes.push({ id: nodeId, group: 1 });
      } else {
        nodes.push({ id: nodeId, group: 2 });
      }
    });

    console.log(nodes);

    // Create the graph
    let graph = {
      nodes: nodes.filter((node) => node.id && node.id.length > 0),
      edges: edges.filter(
        (edge) =>
          nodes.some((node) => node.id === edge.source) &&
          nodes.some((node) => node.id === edge.target),
      ),
    };

    console.log(graph)

    // Create the graph visualization
    const width = compare ? this.genie3WidthCompare : this.genie3Width;
    const height = 300;

    const svg = d3
      .select(graphContainerId)
      .append('svg')
      .attr('width', width)
      .attr('height', height)
      .style('background-color', '#f8f9fa');

    // Draw links (edges). Weights are GENIE3/GRNBoost importances with no fixed upper bound,
    // so width and colour are scaled relative to the strongest edge in this subgraph
    // (width 1..6 px) instead of using the raw weight.
    const maxEdgeWeight = Math.max(1e-12, ...graph.edges.map((e: any) => Number(e.weight) || 0));
    const link = svg
      .append('g')
      .attr('stroke', '#999')
      .attr('stroke-opacity', 0.6)
      .selectAll('line')
      .data(graph.edges)
      .enter()
      .append('line')
      .attr('stroke-width', (d: any) =>
        1 + 5 * Math.sqrt(Math.max(0, d.weight) / maxEdgeWeight),
      )
      .attr('stroke', (d: any) => {
        // Color edges based on weight relative to the strongest edge
        const intensity = Math.min(Math.max(d.weight / maxEdgeWeight, 0), 1);
        return d3.interpolateReds(0.3 + intensity * 0.7);
      });

    // Draw nodes
    const node = svg
      .append('g')
      .attr('stroke', '#fff')
      .attr('stroke-width', 1.5)
      .selectAll('circle')
      .data(graph.nodes)
      .enter()
      .append('circle')
      .attr('r', (d: any) => {
        switch (d.group) {
          case 0:
            return 15; // regulator
          case 1:
            return 12; // targets
          case 2:
            return 8; // neighbors
          case 3:
            return 6;
          default:
            return 10;
        }
      })
      .attr('fill', (d: any) => {
        switch (d.group) {
          case 0:
            return '#e41a1c'; // regulator - red
          case 1:
            return '#377eb8'; // targets - blue
          case 2:
            return '#4daf4a'; // neighbors - green
          case 3:
            return '#ff7f00'; // high-weight - orange
          default:
            return '#999';
        }
      });

    // Hover text carries the full identifier, so a truncated or symbol-substituted label
    // never hides which gene a node actually is.
    node.append('title').text((d: any) => this.geneNodeTooltip(d.id));

    // Add labels
    const labels = svg
      .append('g')
      .selectAll('text')
      .data(graph.nodes)
      .enter()
      .append('text')
      .attr('text-anchor', 'middle')
      .attr('dy', '.35em')
      .style('font-size', (d: any) => (d.group === 0 ? '12px' : '10px'))
      .style('font-weight', (d: any) =>
        d.group === 0 ? 'bold' : 'normal',
      )
      .style('fill', '#333')
      .text((d: any) => this.geneNodeLabel(d.id));

    // Initialize simulation with stronger forces
    const simulation = d3
      .forceSimulation(graph.nodes)
      .force(
        'link',
        d3
          .forceLink(graph.edges)
          .id((d: any) => d.id)
          .distance(30)
          .strength(0.5),
      )
      .force('charge', d3.forceManyBody().strength(-500))
      .force('center', d3.forceCenter(width / 2, height / 2))
      .force('collision', d3.forceCollide().radius(30))
      .force('boundary', () => {
        graph.nodes.forEach((node: any) => {
          const radius =
            node.group === 0
              ? 15
              : node.group === 1
                ? 12
                : node.group === 2
                  ? 8
                  : 6;

          node.x = Math.max(radius, Math.min(width - radius, node.x));

          node.y = Math.max(radius, Math.min(height - radius, node.y));
        });
      });

    simulation.on('tick', () => {
      link
        .attr('x1', (d: any) => d.source.x)
        .attr('y1', (d: any) => d.source.y)
        .attr('x2', (d: any) => d.target.x)
        .attr('y2', (d: any) => d.target.y);

      node.attr('cx', (d: any) => d.x).attr('cy', (d: any) => d.y);

      labels.attr('x', (d: any) => d.x).attr('y', (d: any) => d.y);
    });

    setTimeout(() => this.updateGraphWidths(compare), 50);

    compare ? this.isLoadingGenie3Compare = false : this.isLoadingGenie3 = false;
    this.checkInitializationComplete(compare);


  }


  public updateSubgraphSponge(compare: boolean = false): void {
    const graphContainerId = compare ? '#aucell_graph_sponge_compare' : '#aucell_graph_sponge';
    const datasetId = compare ? this.selectedDatasetCompare?.id : this.selectedDataset?.id;
    const geneSet = compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge;

    const tokenKey = compare ? 'sponge_compare' : 'sponge';
    const token = this.nextRequestToken(tokenKey);
    console.log('Updating AUCELL graph for Sponge...');
    d3.select(graphContainerId).selectAll('*').remove();

    if (!geneSet || !datasetId) {
      this.checkInitializationComplete(compare);
      return;
    }

    compare ? this.isLoadingSpongeCompare = true : this.isLoadingSponge = true;
    this.sessionService
      .callWithSession(() =>
        this.http.get(
          `${this.sessionService.apiUrl}/geneset_connections_sponge?gene_set_name=${encodeURIComponent(geneSet || '')}&dataset_id=${encodeURIComponent(datasetId || '')}`,
          { withCredentials: true },
        ),
      )
      .subscribe({
        next: (res) => {
          if (token !== this.requestTokens[tokenKey]) {
            compare ? this.isLoadingSpongeCompare = false : this.isLoadingSponge = false;
            this.checkInitializationComplete(compare);
            return;
          }
          {
            const payload: any = res;

            const data = payload['connections'] as {
              geneA: string;
              geneB: string;
              'p.adj': number;
              mscor: number;
            }[];
            const sliderData: any = payload['slider_data'];

            if (sliderData && typeof sliderData === 'object') {
              if (compare) {
                this.spongeSliderDataCompare = {
                  step: sliderData.step || 0.01,
                  min_border: sliderData.min_border || 0,
                  max_border: sliderData.max_border || 100,
                  default_value: sliderData.default_value || 50,
                };
                this.spongePValueCutoffCompare = this.spongeSliderDataCompare.default_value;
              } else {
                this.spongeSliderData = {
                  step: sliderData.step || 0.01,
                  min_border: sliderData.min_border || 0,
                  max_border: sliderData.max_border || 100,
                  default_value: sliderData.default_value || 50,
                };
                this.spongePValueCutoff = this.spongeSliderData.default_value;
              }
            }

            console.log('Sponge Network:', data);

            compare ? this.spongeNetworkCompare = data.map((d) => ({
              source: d.geneA,
              target: d.geneB,
              p_adjusted: d['p.adj'],
              mscore: d['mscor'],
            })) : this.spongeNetwork = data.map((d) => ({
              source: d.geneA,
              target: d.geneB,
              p_adjusted: d['p.adj'],
              mscore: d['mscor'],
            }));

            this.visualizeSpongeSubgraph(compare);
          }
        },
        error: (err) => {
          if (token !== this.requestTokens[tokenKey]) {
            compare ? this.isLoadingSpongeCompare = false : this.isLoadingSponge = false;
            this.checkInitializationComplete(compare);
            return;
          }
          console.error(
            `[Backend] Failed to load Sponge Connections for["${geneSet}"]`,
            err,
          );
          compare ? this.isLoadingSpongeCompare = false : this.isLoadingSponge = false;
          this.checkInitializationComplete(compare);
        },
      });
  }

  /**
   * Gene-set ids ordered by the label the user actually sees. SPONGE's modules are Ensembl ids,
   * whose numeric order is unrelated to the gene symbols they display as — leaving them in id
   * order would make the dropdown look randomly shuffled.
   */
  private sortedByGeneLabel(ids: string[]): string[] {
    // Never allowed to throw. This runs inside the GeoJSON-load callback, upstream of the
    // regulatory score/gene-set wiring — a failure here would silently skip all of it and
    // present as "the regulatory scores are broken", which is a wildly disproportionate
    // outcome for a cosmetic sort.
    try {
      return [...ids].sort((a, b) =>
        this.geneSymbolService.label(a).localeCompare(this.geneSymbolService.label(b)),
      );
    } catch (err) {
      console.warn('[GeneSymbols] could not sort gene sets by label; keeping source order', err);
      return ids;
    }
  }

  /** Re-order the gene-set dropdowns once symbols are known (see sortedByGeneLabel). */
  private resortGeneSetElements(): void {
    this.genie3Elements = this.sortedByGeneLabel(this.genie3Elements);
    this.spongeElements = this.sortedByGeneLabel(this.spongeElements);
    this.genie3ElementsCompare = this.sortedByGeneLabel(this.genie3ElementsCompare);
    this.spongeElementsCompare = this.sortedByGeneLabel(this.spongeElementsCompare);
  }

  /**
   * Re-render whichever regulatory network graphs are currently on screen.
   *
   * Only graphs that already have their edges are redrawn: one whose connections are still in
   * flight would just be cleared and re-drawn a moment later by the request itself, and the
   * blank frame in between is worse than a graph that briefly shows ids.
   */
  private redrawRegulatoryGraphs(): void {
    for (const compare of [false, true]) {
      if (compare && !this.compareMode) continue;
      const genie3Edges = compare ? this.genie3NetworkCompare : this.genie3Network;
      const spongeEdges = compare ? this.spongeNetworkCompare : this.spongeNetwork;
      if ((compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3) && genie3Edges?.length) {
        this.visualizeGenie3Subgraph(compare);
      }
      if ((compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge) && spongeEdges?.length) {
        this.visualizeSpongeSubgraph(compare);
      }
    }
  }

  /**
   * Node label for the regulatory network graphs.
   *
   * SPONGE's ceRNA network is keyed by Ensembl id throughout, so a node that used to read
   * `ENSG0000...` (an eight-character prefix shared by most of the genome, and therefore
   * indistinguishable from its neighbours) now reads its gene symbol. Ids with no symbol in
   * the dataset, and the symbol-keyed GENIE3/TF networks, are unchanged apart from the
   * slightly longer truncation budget symbols can afford.
   */
  private geneNodeLabel(id: string, maxLength = 10): string {
    const label = this.geneSymbolService.label(id);
    return label.length > maxLength ? label.substring(0, maxLength) + '...' : label;
  }

  /** Hover text for a graph node: the symbol, plus the raw id it stands in for. */
  private geneNodeTooltip(id: string): string {
    const ensemblId = this.geneSymbolService.idFor(id);
    return ensemblId ? `${this.geneSymbolService.label(id)} (${ensemblId})` : String(id ?? '');
  }

  public visualizeSpongeSubgraph(compare: boolean = false): void {
    const datasetId = compare ? this.selectedDatasetCompare?.id : this.selectedDataset?.id;
    const geneSet = compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge;
    const graphContainerId = compare ? '#aucell_graph_sponge_compare' : '#aucell_graph_sponge';

    compare ? this.isLoadingSpongeCompare = true : this.isLoadingSponge = true;
    d3.select(graphContainerId).html('');

    const spongeNet = compare ? this.spongeNetworkCompare : this.spongeNetwork;
    if (!geneSet || !datasetId || !spongeNet || spongeNet.length === 0) {
      compare ? this.isLoadingSpongeCompare = false : this.isLoadingSponge = false;
      this.checkInitializationComplete(compare);
      return;
    }

    let regulator = geneSet ?? '';
    let targets = (compare ? this.geneSetsSpongeCompare : this.geneSetsSponge)[regulator] || [];


    let nodes: { id: string; x?: number; y?: number; group: number }[] = [];
    let edges: { source: string; target: string; p_adjusted: number }[] = [];

    let candidateEdges: { source: string; target: string; p_adjusted: number }[] = [];
    let slicedEdges: { source: string; target: string; p_adjusted: number }[] = [];

    if (compare) {
      candidateEdges = this.spongeNetworkCompare.filter((edge) => edge.p_adjusted < this.spongePValueCutoffCompare).map((e) => ({
        source: String(e.source),
        target: String(e.target),
        p_adjusted: e.p_adjusted,
      }));
    }
    else {
      candidateEdges = this.spongeNetwork.filter((edge) => edge.p_adjusted < this.spongePValueCutoff).map((e) => ({
        source: String(e.source),
        target: String(e.target),
        p_adjusted: e.p_adjusted,
      }));
    }

    candidateEdges.sort((a, b) => a.p_adjusted - b.p_adjusted);
    slicedEdges = candidateEdges.slice(0, compare ? this.spongeMinEdgesCompare : this.spongeMinEdges);

    // Infer nodes from edges
    const nodeSet = new Set<string>();

    slicedEdges.forEach((edge) => {
      if (!(nodeSet.has(edge.source) && nodeSet.has(edge.target))) {
        console.log("Adding edge nodes:", edge.source, edge.target);
        nodeSet.add(edge.source);
        nodeSet.add(edge.target);
      }
    });

    // Add regulator to node set
    nodeSet.add(regulator);

    // Add nodes with groups
    nodeSet.forEach((nodeId) => {
      if (nodeId === regulator) {
        nodes.push({ id: nodeId, group: 0 });
      } else if (targets.includes(nodeId)) {
        nodes.push({ id: nodeId, group: 1 });
      } else {
        nodes.push({ id: nodeId, group: 2 });
      }
    });

    // Readd edges of the nodes that passed the cutoff
    candidateEdges.forEach((edge) => {
      if (nodeSet.has(edge.source) && nodeSet.has(edge.target)) {
        edges.push(edge);
      }
    });

    // Create the graph
    let graph = {
      nodes: nodes.filter((node) => node.id && node.id.length > 0),
      edges: edges.filter(
        (edge) =>
          nodes.some((node) => node.id === edge.source) &&
          nodes.some((node) => node.id === edge.target),
      ),
    };

    // Create the graph visualization
    const width = compare ? this.spongeWidthCompare : this.spongeWidth;
    const height = 300;

    const svg = d3
      .select(graphContainerId)
      .append('svg')
      .attr('width', width)
      .attr('height', height)
      .style('background-color', '#f8f9fa');

    // Draw links (edges)
    const link = svg
      .append('g')
      .attr('stroke', '#999')
      .attr('stroke-opacity', 0.6)
      .selectAll('line')
      .data(graph.edges)
      .enter()
      .append('line')
      .attr('stroke-width', (d: any) =>
        Math.max(1, Math.sqrt(d.p_adjusted) * 10),
      )
      .attr('stroke', (d: any) => {
        // Color edges based on p_adjusted
        const intensity = Math.min(d.p_adjusted * 10, 1);
        return d3.interpolateReds(0.3 + intensity * 0.7);
      });

    // Draw nodes
    const node = svg
      .append('g')
      .attr('stroke', '#fff')
      .attr('stroke-width', 1.5)
      .selectAll('circle')
      .data(graph.nodes)
      .enter()
      .append('circle')
      .attr('r', (d: any) => {
        switch (d.group) {
          case 0:
            return 15; // regulator
          case 1:
            return 12; // targets
          case 2:
            return 8; // neighbors
          case 3:
            return 6;
          default:
            return 10;
        }
      })
      .attr('fill', (d: any) => {
        switch (d.group) {
          case 0:
            return '#e41a1c'; // regulator - red
          case 1:
            return '#377eb8'; // targets - blue
          case 2:
            return '#4daf4a'; // neighbors - green
          case 3:
            return '#ff7f00'; // high-weight - orange
          default:
            return '#999';
        }
      });

    // Hover text carries the full identifier, so a truncated or symbol-substituted label
    // never hides which gene a node actually is.
    node.append('title').text((d: any) => this.geneNodeTooltip(d.id));

    // Add labels
    const labels = svg
      .append('g')
      .selectAll('text')
      .data(graph.nodes)
      .enter()
      .append('text')
      .attr('text-anchor', 'middle')
      .attr('dy', '.35em')
      .style('font-size', (d: any) => (d.group === 0 ? '12px' : '10px'))
      .style('font-weight', (d: any) =>
        d.group === 0 ? 'bold' : 'normal',
      )
      .style('fill', '#333')
      .text((d: any) => this.geneNodeLabel(d.id));

    // Initialize simulation with stronger forces
    const simulation = d3
      .forceSimulation(graph.nodes)
      .force(
        'link',
        d3
          .forceLink(graph.edges)
          .id((d: any) => d.id)
          .distance(20)
          .strength(0.5),
      )
      .force('charge', d3.forceManyBody().strength(-500))
      .force('center', d3.forceCenter(width / 2, height / 2))
      .force('collision', d3.forceCollide().radius(30))
      .force('boundary', () => {
        graph.nodes.forEach((node: any) => {
          const radius =
            node.group === 0
              ? 15
              : node.group === 1
                ? 12
                : node.group === 2
                  ? 8
                  : 6;

          node.x = Math.max(radius, Math.min(width - radius, node.x));

          node.y = Math.max(radius, Math.min(height - radius, node.y));
        });
      });

    simulation.on('tick', () => {
      link
        .attr('x1', (d: any) => d.source.x)
        .attr('y1', (d: any) => d.source.y)
        .attr('x2', (d: any) => d.target.x)
        .attr('y2', (d: any) => d.target.y);

      node.attr('cx', (d: any) => d.x).attr('cy', (d: any) => d.y);

      labels.attr('x', (d: any) => d.x).attr('y', (d: any) => d.y);
    });

    compare ? this.isLoadingSpongeCompare = false : this.isLoadingSponge = false;
    this.checkInitializationComplete(compare);

    setTimeout(() => this.updateGraphWidths(compare), 50);

    console.log('Network visualization complete');
  }


  public onSliderChangeSponge(compare: boolean = false): void {
    if (compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge) {
      compare ? this.isLoadingSpongeCompare = true : this.isLoadingSponge = true;
      setTimeout(() => this.visualizeSpongeSubgraph(compare), 50);
    }
  }


  public onSliderChangeGenie3(compare: boolean = false): void {
    if (compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3) {
      compare ? this.isLoadingGenie3Compare = true : this.isLoadingGenie3 = true;
      setTimeout(() => this.visualizeGenie3Subgraph(compare), 50);
    }
  }

  public analyzeGeneSetInGProfiler(networkType: 'genie3' | 'sponge' = 'genie3'): void {
    const geneSets = networkType === 'sponge' ? this.geneSetsSponge : this.geneSetsGenie3;
    const selectedGeneSet = networkType === 'sponge' ? this.selectedGeneSetSponge : this.selectedGeneSetGenie3;

    if (!selectedGeneSet || !geneSets) {
      console.warn(`No ${networkType} gene set selected`);
      return;
    }

    const regulator = selectedGeneSet;
    const targets = geneSets[regulator] || [];

    const allGenes = [regulator, ...targets];

    console.log(`Analyzing all ${networkType} genes in gProfiler:`, allGenes);

    const gProfilerUrl = this.generateGProfilerUrl(allGenes);

    if (gProfilerUrl) {
      // Open in new tab/window
      window.open(gProfilerUrl, '_blank');
    } else {
      console.warn(
        `Could not generate gProfiler URL for ${networkType} gene set:`,
        selectedGeneSet,
      );
    }
  }

  // Make sure you also have the generateGProfilerUrl method
  private generateGProfilerUrl(geneIds: string[]): string | null {
    if (!geneIds || geneIds.length === 0) {
      return null;
    }

    // Join gene IDs with newlines (gProfiler expects one gene per line)
    const geneList = geneIds.join('\n');

    // Base gProfiler URL for functional enrichment analysis
    const baseUrl = 'https://biit.cs.ut.ee/gprofiler/gost';

    // URL encode the gene list
    const encodedGenes = encodeURIComponent(geneList);

    // Construct the full URL with parameters including auto-run
    const gProfilerUrl = `${baseUrl}?organism=hsapiens&query=${encodedGenes}&sources=GO:MF,GO:BP,GO:CC,KEGG,REAC&user_threshold=0.05&significance_threshold_method=fdr&ordered=false&exclude_iea=false&measure_underrepresentation=false&evcodes=false&domain_scope=annotated&numeric_ns=ENTREZGENE_ACC&background=&run_query=1`;

    return gProfilerUrl;
  }


  /** A spot click updates the Cell / Cluster Information panels in place; it only jumps to one of them when the
   * user is on some other tab. Already on either of the two: stay (a click used to switch between them). The tabs of
   * Regulatory Activity (RNA) stay too: they show the scores of the clicked spot, so the click is meant for them. */
  private keepsTabOnCellClick(compare: boolean): boolean {
    const label = (compare ? this.activeTabLabelCompare : this.activeTabLabel) ?? '';
    return label === 'Cell Information' || label === 'Cluster Information'
      || TAB_CATEGORIES.find((c) => c.category === 'Regulatory Activity (RNA)')?.tabs.includes(label) === true;
  }

  public displayCellDetails(cell: CellFeature, compare: boolean = false): void {
    if (!compare) {
      // 1. Always select the clicked cell
      this.selectedCell = cell;

      // 2. If the map is colored by a categorical property (leiden or otherwise), update
      // cluster information in the background for whatever value this cell has there.
      const isCategorical = this.isActiveCategorical(false);
      const rawValue = isCategorical ? (cell.properties?.[this.selectedView] as string | number | undefined) : undefined;
      const clusterValue = rawValue !== undefined && rawValue !== null && rawValue !== '' ? rawValue : null;

      if (clusterValue !== null) {
        this.selectedCluster = clusterValue;
        this.clusterCells = this.allMapCells(false).filter(
          (c) => String(c.properties?.[this.selectedView]).trim() === String(clusterValue).trim(),
        );
        this.calculateClusterStats(false);
        if (this.selectedView === 'leiden') {
          this.updateCoOccurrenceTable(false);
          setTimeout(() => this.updateSubgraphGenie3(false), 100);
          setTimeout(() => this.renderFootprintPlots(this.selectedDataset), 100);
          setTimeout(() => this.mainClusterInfo?.renderNhoodHeatmap(
            clusterValue,
            this.meta?.['leiden_cluster_annotations'],
          ), 300);
        }
      }

      // 3. Fetch regulatory scores if in that view
      if (this.selectedView === 'regulatory_scores') {
        this.getRegulatoryScoresforSpots(cell.properties.barcode, this.selectedDataset?.id, false);
      }

      // 4. View-dependent highlighting & tab navigation
      if (isCategorical && clusterValue !== null) {
        // Outline entire cluster (thin) + clicked cell (thick)
        this.mainView?.extendCluster(clusterValue);
        if (!this.keepsTabOnCellClick(false)) this.jumpToTab(this.tabGroup, this.clusterInfoTab);
      } else {
        // Outline only clicked cell (thick)
        this.mainView?.resetClusterExtension();
        if (!this.keepsTabOnCellClick(false)) this.jumpToTab(this.tabGroup, this.cellInfoTab);
      }
    } else {
      // 1. Always select the clicked cell in compare view
      this.selectedCellCompare = cell;

      // 2. If the map is colored by a categorical property (leiden or otherwise), update
      // compare cluster information in the background for whatever value this cell has there.
      const isCategorical = this.isActiveCategorical(true);
      const rawValue = isCategorical ? (cell.properties?.[this.selectedCompareView] as string | number | undefined) : undefined;
      const clusterValue = rawValue !== undefined && rawValue !== null && rawValue !== '' ? rawValue : null;

      if (clusterValue !== null) {
        this.selectedClusterCompare = clusterValue;
        this.compareClusterCells = this.allMapCells(true).filter(
          (c) => String(c.properties?.[this.selectedCompareView]).trim() === String(clusterValue).trim(),
        );
        this.calculateClusterStats(true);
        if (this.selectedCompareView === 'leiden') {
          this.updateCoOccurrenceTable(true);
          setTimeout(() => this.updateSubgraphGenie3(true), 100);
          setTimeout(() => this.renderFootprintPlots(this.selectedDatasetCompare, true), 100);
          setTimeout(() => this.compareClusterInfo?.renderNhoodHeatmap(
            clusterValue,
            this.metaCompare?.['leiden_cluster_annotations'],
          ), 300);
        }
      }

      // 3. Fetch regulatory scores if in that view
      if (this.selectedCompareView === 'regulatory_scores') {
        this.getRegulatoryScoresforSpots(
          cell.properties.barcode,
          this.selectedDatasetCompare?.id ?? this.selectedDataset?.id,
          true,
        );
      }

      // 4. View-dependent highlighting & tab navigation
      if (isCategorical && clusterValue !== null) {
        // Outline entire cluster (thin) + clicked cell (thick)
        this.compareView?.extendCluster(clusterValue);
        if (!this.keepsTabOnCellClick(true)) this.jumpToTab(this.tabGroupCompare, this.clusterInfoTabCompare);
      } else {
        // Outline only clicked cell (thick)
        this.compareView?.resetClusterExtension();
        if (!this.keepsTabOnCellClick(true)) this.jumpToTab(this.tabGroupCompare, this.cellInfoTabCompare);
      }
    }
  }

  /**
   * Handles a click on a categorical legend entry: picks one cell currently colored with that
   * category and runs it through the exact same selection path as clicking that cell's hexagon
   * directly on the map.
   */
  public onLegendCategoryClicked(category: string, compare: boolean = false): void {
    const view = compare ? this.selectedCompareView : this.selectedView;
    const features = this.allMapCells(compare) || [];
    const representativeCell = features.find((f) => String(f.properties?.[view]) === category);
    if (!representativeCell) return;
    this.displayCellDetails(representativeCell, compare);
  }

  /**
   * Auto-selects a default cluster in the background, without applying map selection borders
   * or selecting an individual cell. For Leiden, prefers a cluster that has co-occurrence data
   * (richest thing to show); for any other categorical property there's no such "richest data"
   * concept (that data doesn't exist for non-Leiden properties), so it defaults to the most
   * populous value instead.
   */
  private autoSelectDefaultCluster(compare: boolean = false): void {
    const view = compare ? this.selectedCompareView : this.selectedView;
    if (!this.isActiveCategorical(compare)) return;

    if (view === 'leiden') {
      const meta = compare ? this.metaCompare : this.meta;
      const annotations = meta?.['leiden_cluster_annotations'] as Record<string, any> | undefined;
      if (!annotations) return;

      const defaultClusterId = Object.keys(annotations).find((id) => {
        const co_occurrence = annotations[id]?.co_occurrence;
        return Array.isArray(co_occurrence) && co_occurrence.length > 0 && Array.isArray(co_occurrence[0]);
      });
      if (defaultClusterId === undefined) return;
      const clusterNum = Number(defaultClusterId);

      if (compare) {
        this.selectedClusterCompare = clusterNum;
        this.compareClusterCells = this.allMapCells(true).filter(
          (c) => Number(c.properties?.leiden) === clusterNum,
        );
        this.calculateClusterStats(true);
        this.updateCoOccurrenceTable(true);
        setTimeout(() => this.updateSubgraphGenie3(true), 100);
        setTimeout(() => this.renderFootprintPlots(this.selectedDatasetCompare, true), 100);
      } else {
        this.selectedCluster = clusterNum;
        this.clusterCells = this.allMapCells(false).filter(
          (c) => Number(c.properties?.leiden) === clusterNum,
        );
        this.calculateClusterStats(false);
        this.updateCoOccurrenceTable(false);
        setTimeout(() => this.updateSubgraphGenie3(false), 100);
        setTimeout(() => this.renderFootprintPlots(this.selectedDataset), 100);
      }
      return;
    }

    // All cells (not the downsampled Xenium overview): counts and members must be complete.
    const features = this.allMapCells(compare) || [];
    const counts = new Map<string, { value: string | number; count: number }>();
    features.forEach((f) => {
      const raw = f.properties?.[view] as string | number | undefined;
      if (raw === undefined || raw === null || raw === '') return;
      const key = String(raw);
      const entry = counts.get(key);
      if (entry) entry.count++;
      else counts.set(key, { value: raw, count: 1 });
    });
    let defaultValue: string | number | null = null;
    let bestCount = -1;
    counts.forEach((entry) => {
      if (entry.count > bestCount) {
        bestCount = entry.count;
        defaultValue = entry.value;
      }
    });
    if (defaultValue === null) return;

    if (compare) {
      this.selectedClusterCompare = defaultValue;
      this.compareClusterCells = features.filter(
        (c) => String(c.properties?.[view]).trim() === String(defaultValue).trim(),
      );
      this.calculateClusterStats(true);
    } else {
      this.selectedCluster = defaultValue;
      this.clusterCells = features.filter(
        (c) => String(c.properties?.[view]).trim() === String(defaultValue).trim(),
      );
      this.calculateClusterStats(false);
    }
  }

  public displayClusterDetails(clusterId: number): void {
    this.selectCluster(clusterId, false);
  }

  public selectCluster(clusterId: string | number, compare: boolean = false): void {
    if (compare) {
      // 1. If nothing categorical is active yet, fall back to Leiden — but don't clobber the
      // user's own choice of a different categorical property.
      if (!this.isActiveCategorical(true)) {
        this.selectedCompareView = 'leiden';
        this.onColorbyPropertyChange(true);
      }
      const view = this.selectedCompareView;

      // 2. Set active cluster state
      this.selectedClusterCompare = clusterId;
      this.compareClusterCells = this.allMapCells(true).filter(
        (cell) => String(cell.properties?.[view]).trim() === String(clusterId).trim(),
      );
      this.calculateClusterStats(true);

      // 3. Clear single cell selection if it was not in this cluster (no auto-selected cell)
      if (this.selectedCellCompare && String(this.selectedCellCompare.properties?.[view]).trim() !== String(clusterId).trim()) {
        this.selectedCellCompare = null;
      }

      // 4. Highlight the cluster with thin border on the map
      this.compareView?.extendCluster(clusterId);

      if (view === 'leiden') {
        this.updateCoOccurrenceTable(true);
        setTimeout(() => this.updateSubgraphGenie3(true), 100);
        setTimeout(() => this.renderFootprintPlots(this.selectedDatasetCompare, true), 100);
        setTimeout(() => this.compareClusterInfo?.renderNhoodHeatmap(
          clusterId,
          this.metaCompare?.['leiden_cluster_annotations'],
        ), 300);
      }
    } else {
      // 1. If nothing categorical is active yet, fall back to Leiden — but don't clobber the
      // user's own choice of a different categorical property.
      if (!this.isActiveCategorical(false)) {
        this.selectedView = 'leiden';
        this.onColorbyPropertyChange(false);
      }
      const view = this.selectedView;

      // 2. Set active cluster state
      this.selectedCluster = clusterId;
      this.clusterCells = this.allMapCells(false).filter(
        (cell) => String(cell.properties?.[view]).trim() === String(clusterId).trim(),
      );
      this.calculateClusterStats(false);

      // 3. Clear single cell selection if it was not in this cluster (no auto-selected cell)
      if (this.selectedCell && String(this.selectedCell.properties?.[view]).trim() !== String(clusterId).trim()) {
        this.selectedCell = null;
      }

      // 4. Highlight the cluster with thin border on the map
      this.mainView?.extendCluster(clusterId);

      if (view === 'leiden') {
        this.updateCoOccurrenceTable(false);
        setTimeout(() => this.updateSubgraphGenie3(false), 100);
        setTimeout(() => this.renderFootprintPlots(this.selectedDataset), 100);
        setTimeout(() => this.mainClusterInfo?.renderNhoodHeatmap(
          clusterId,
          this.meta?.['leiden_cluster_annotations'],
        ), 300);
      }
    }
  }

  public onGeneSetChange(compare: boolean = false): void {
    const geneSetGenie3Changed = compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3;
    const geneSetSpongeChanged = compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge;
    const previousGeneSetGenie3Changed = compare ? this.previousGeneSetGenie3Compare : this.previousGeneSetGenie3;
    const previousGeneSetSpongeChanged = compare ? this.previousGeneSetSpongeCompare : this.previousGeneSetSponge;
    const regulatoryScoreChanged = compare ? this.selectedRegulatoryScoreCompare : this.selectedRegulatoryScore;
    const graphIdGenie3 = compare ? '#aucell_graph_genie3_compare' : '#aucell_graph_genie3';
    const graphIdSponge = compare ? '#aucell_graph_sponge_compare' : '#aucell_graph_sponge';

    if (geneSetGenie3Changed !== previousGeneSetGenie3Changed) {
      compare ? this.previousGeneSetGenie3Compare = this.selectedGeneSetGenie3Compare : this.previousGeneSetGenie3 = this.selectedGeneSetGenie3;
      if (geneSetGenie3Changed) {

        d3.select(graphIdGenie3).selectAll('*').remove();
        compare ? this.isLoadingGenie3Compare = true : this.isLoadingGenie3 = true;
        setTimeout(() => {
          this.updateSubgraphGenie3(compare);
          if (
            regulatoryScoreChanged?.endsWith('genie3') &&
            geneSetGenie3Changed
          ) {
            this.fetchAndUpdate(
              regulatoryScoreChanged,
              geneSetGenie3Changed,
              compare,
              undefined,
              false
            );
          }
        }, 100);
      } else {
        // Clear Genie3 graph if no gene set is selected
        d3.select(graphIdGenie3).selectAll('*').remove();
        compare ? this.isLoadingGenie3Compare = false : this.isLoadingGenie3 = false;
      }
    }

    if (geneSetSpongeChanged !== previousGeneSetSpongeChanged) {
      compare ? this.previousGeneSetSpongeCompare = this.selectedGeneSetSpongeCompare : this.previousGeneSetSponge = this.selectedGeneSetSponge;
      if (geneSetSpongeChanged) {
        d3.select(graphIdSponge).selectAll('*').remove();
        console.log('Updating Sponge graph for:', geneSetSpongeChanged);
        console.log(
          'Sponge targets available:',
          this.geneSetsSponge[geneSetSpongeChanged]?.length || 0,
        );
        compare ? this.isLoadingSpongeCompare = true : this.isLoadingSponge = true;
        setTimeout(() => {
          this.updateSubgraphSponge(compare);
          if (
            regulatoryScoreChanged?.endsWith('sponge') &&
            geneSetSpongeChanged
          ) {
            this.fetchAndUpdate(
              regulatoryScoreChanged,
              geneSetSpongeChanged,
              compare,
              undefined,
              false
            );
          }
        }, 100);
      } else {
        // Clear Sponge graph if no gene set is selected
        d3.select(graphIdSponge).selectAll('*').remove();
        compare ? this.isLoadingSpongeCompare = false : this.isLoadingSponge = false;
      }
    }
  }

  public selectGeneSetFromTable(gene: string, networkType: 'genie3' | 'sponge', compare: boolean = false): void {
    if (networkType === 'genie3') {
      compare ? this.selectedGeneSetGenie3Compare = gene : this.selectedGeneSetGenie3 = gene;
      compare ? this.previousGeneSetGenie3Compare = null : this.previousGeneSetGenie3 = null; // Force update
    } else if (networkType === 'sponge') {
      compare ? this.selectedGeneSetSpongeCompare = gene : this.selectedGeneSetSponge = gene;
      compare ? this.previousGeneSetSpongeCompare = null : this.previousGeneSetSponge = null; // Force update
    }
    // Trigger the graph update
    this.onGeneSetChange(compare);
  }

  public onGeneSelectedFromTable(event: { gene: string; action: string }, networkType: 'genie3' | 'sponge', compare: boolean = false): void {
    if (networkType === 'genie3' && event.action.includes('genie3')) {
      if (compare) {
        this.selectedRegulatoryScoreCompare = event.action;
      } else {
        this.selectedRegulatoryScore = event.action;
      }

      this.selectGeneSetFromTable(event.gene, 'genie3', compare);
    } else if (networkType === 'sponge' && event.action.includes('sponge')) {

      if (compare) {
        this.selectedRegulatoryScoreCompare = event.action;
      } else {
        this.selectedRegulatoryScore = event.action;
      }
      this.selectGeneSetFromTable(event.gene, 'sponge', compare);
    }
  }

  /**
   * Check if initial app loading is complete.
   * Sets isAppInitializing to false once map data fetch and render are done.
   */
  private checkInitializationComplete(compare: boolean = false): void {
    if (compare) {
      if (!this.isLoadingCompare) {
        this.isAppInitializing = false;
        console.log('[Init] Compare view initialization complete - hiding loader');
      }
    }
    else {
      if (!this.isLoadingHexagons) {
        this.isAppInitializing = false;
        console.log('[Init] App initialization complete - hiding loader');
      }
    }
  }

  public selectCellFromCluster(cell: CellFeature, compare: boolean = false): void {
    if (compare) {
      this.selectedCellCompare = cell;
      setTimeout(() => this.updateSubgraphGenie3(true), 0);
    } else {
      this.selectedCell = cell;
      setTimeout(() => this.updateSubgraphGenie3(false), 0);
    }
  }

  public clearClusterData(compare: boolean = false): void {
    if (compare) {
      this.selectedClusterCompare = null;
      this.compareClusterCells = [];
      this.clusterCellTypesCompare = [];
      this.compareCoOccurrenceData = [];
      this.selectedCellCompare = null;
    } else {
      this.selectedCluster = null;
      this.clusterCells = [];
      this.clusterCellTypes = [];
      this.coOccurrenceData = [];
      this.selectedCell = null;
    }

    (compare ? this.compareView : this.mainView)?.resetClusterExtension(compare ? this.compareFeatures : this.features);
    this.updateHexColors(compare ? '#hexbin-compare' : '#hexbin');
  }

  /** The Cluster panel's distribution dropdown: show the proportions of another category in the selected cluster. */
  public onClusterDistributionPropertyChange(prop: string, compare: boolean = false): void {
    if (compare) this.compareClusterDistributionChoice = prop; else this.clusterDistributionChoice = prop;
    this.calculateClusterStats(compare);
  }

  private calculateClusterStats(compare: boolean = false): void {
    const clusterCells = compare ? this.compareClusterCells : this.clusterCells;
    if (!clusterCells || clusterCells.length === 0) return;

    // Cell type distribution of the cluster, from the dataset's cell-type-like column (not every dataset
    // has `cell_type`: GBM has the cell2location `c2l_top_coarse`). Cells without a value are not counted;
    // with no such column the section stays empty and is hidden.
    const chosen = compare ? this.compareClusterDistributionChoice : this.clusterDistributionChoice;
    const cellTypeProperty = (chosen && this.categoricalProperties(compare).includes(chosen) ? chosen : '') || (CELL_TYPE_PROPERTIES.find((prop) =>
      clusterCells.some((cell) => {
        const v = cell.properties[prop];
        return v !== undefined && v !== null && v !== '';
      })
    ) ?? '');
    if (compare) {
      this.compareClusterCellTypeProperty = cellTypeProperty;
    } else {
      this.clusterCellTypeProperty = cellTypeProperty;
    }
    const cellTypeMap = new Map<string, number>();
    if (cellTypeProperty) {
      clusterCells.forEach((cell) => {
        const cellType = cell.properties[cellTypeProperty];
        if (cellType === undefined || cellType === null || cellType === '') return;
        const key = String(cellType);
        cellTypeMap.set(key, (cellTypeMap.get(key) || 0) + 1);
      });
    }

    const clusterCellTypes = Array.from(cellTypeMap.entries())
      .map(([type, count]) => ({
        type,
        count,
        percentage: ((count / clusterCells.length) * 100).toFixed(1),
      }))
      .sort((a, b) => b.count - a.count);



    if (compare) {
      this.compareClusterCellTypes = clusterCellTypes;
    } else {
      this.clusterCellTypes = clusterCellTypes;
    }

    // Centrality averages only exist for Leiden clusters — the backend never computes them for
    // any other categorical property.
    const view = compare ? this.selectedCompareView : this.selectedView;
    if (view === 'leiden') {
      const clusterAnnotation = this.getLeidenClusterAnnotation(
        Number(compare ? this.selectedClusterCompare! : this.selectedCluster!),
        compare
      );

      const centralityAvg = {
        degree_centrality: clusterAnnotation?.centrality?.['degree_centrality'] ?? 0,
        average_clustering: clusterAnnotation?.centrality?.['average_clustering'] ?? 0,
        closeness_centrality: clusterAnnotation?.centrality?.['closeness_centrality'] ?? 0,
      };
      if (compare) {
        this.compareClusterCentralityAvg = centralityAvg;
      } else {
        this.clusterCentralityAvg = centralityAvg;
      }
    }
  }


  private renderFootprintPlots(dataset: Dataset | null, compare: boolean = false): void {
    const raw = dataset?.footprint_pdf_paths;

    const precomputedPaths =
      Array.isArray(raw)
        ? raw
        : raw && typeof raw === 'object'
          ? Object.values(raw)
          : (dataset?.footprint_list ?? []);

    const urls = precomputedPaths.map(path =>
      this.sanitizer.bypassSecurityTrustResourceUrl(
        `${this.sessionService.apiUrl}/api/download/${path.startsWith('/') ? path.slice(1) : path}`
      )
    );
    if (compare) {
      this.footprintPlotUrlsCompare = urls;
    } else {
      this.footprintPlotUrls = urls;
    }

    if (dataset) {
      const params = dataset.id ? `?dataset_id=${encodeURIComponent(dataset.id)}` : '';
      this.http.get<{ motifs: string[] }>(
        `${this.sessionService.apiUrl}/api/motifs${params}`,
        { withCredentials: true }
      ).subscribe({
        next: resp => {
          compare
            ? this.availableMotifsCompare = resp.motifs ?? []
            : this.availableMotifs = resp.motifs ?? [];
        },
        error: () => { compare ? this.availableMotifsCompare = [] : this.availableMotifs = []; }
      });

      this.http.get<{ cell_types: string[] }>(
        `${this.sessionService.apiUrl}/api/cell_types${params}`,
        { withCredentials: true }
      ).subscribe({
        next: resp => {
          compare
            ? this.availableCellTypesCompare = resp.cell_types ?? []
            : this.availableCellTypes = resp.cell_types ?? [];
        },
        error: () => { compare ? this.availableCellTypesCompare = [] : this.availableCellTypes = []; }
      });
    } else if (compare) {
      this.availableMotifsCompare = [];
      this.availableCellTypesCompare = [];
    } else {
      this.availableMotifs = [];
      this.availableCellTypes = [];
    }
  }

  public computeFootprint(compare: boolean = false): void {
    if (compare) {
      if (this.footprintMotifsCompare.length === 0) return;
      this.isComputingFootprintCompare = true;
      this.footprintComputeErrorCompare = '';
      const bodyCompare = new FormData();
      this.footprintMotifsCompare.forEach(m => bodyCompare.append('motif', m));
      bodyCompare.append('cluster_by', this.footPrintClusterByCompare);
      if (this.selectedDatasetCompare?.id) {
        bodyCompare.append('dataset_id', this.selectedDatasetCompare.id);
      }
      this.http.post<{ results: { footprint_url: string; relative_path: string }[] }>(
        `${this.sessionService.apiUrl}/api/compute_footprint`,
        bodyCompare,
        { withCredentials: true }
      ).subscribe({
        next: resp => {
          this.isComputingFootprintCompare = false;
          const newUrls = (resp.results ?? []).map(r =>
            this.sanitizer.bypassSecurityTrustResourceUrl(
              `${this.sessionService.apiUrl}${r.footprint_url}`
            )
          );
          this.onDemandFootprintUrlsCompare = [...this.onDemandFootprintUrlsCompare, ...newUrls];
        },
        error: err => {
          this.isComputingFootprintCompare = false;
          this.footprintComputeErrorCompare =
            err?.error?.detail ?? 'Footprint computation failed. Check the server logs.';
        }
      });
      return;
    }
    else {
      if (this.footprintMotifs.length === 0) return;
      this.isComputingFootprint = true;
      this.footprintComputeError = '';
      const body = new FormData();
      this.footprintMotifs.forEach(m => body.append('motif', m));
      body.append('cluster_by', this.footprintClusterBy);
      // Pass dataset_id for rescanned-dataset fallback (session may not have adata_path set)
      if (this.selectedDataset?.id) {
        body.append('dataset_id', this.selectedDataset.id);
      }
      this.http.post<{ results: { footprint_url: string; relative_path: string }[] }>(
        `${this.sessionService.apiUrl}/api/compute_footprint`,
        body,
        { withCredentials: true }
      ).subscribe({
        next: resp => {
          this.isComputingFootprint = false;
          const newUrls = (resp.results ?? []).map(r =>
            this.sanitizer.bypassSecurityTrustResourceUrl(
              `${this.sessionService.apiUrl}${r.footprint_url}`
            )
          );
          this.onDemandFootprintUrls = [...this.onDemandFootprintUrls, ...newUrls];
        },
        error: err => {
          this.isComputingFootprint = false;
          this.footprintComputeError =
            err?.error?.detail ?? 'Footprint computation failed. Check the server logs.';
        }
      });
    }
  }


  public closeSidenav(compare: boolean = false): void {
    if (compare) {
      this.selectedCellCompare = null;
    } else {
      this.selectedCell = null;
    }
    this.updateHexColors();
  }

  public updateCoOccurrenceTable(compare: boolean = false): void {
    const selectedCluster = compare ? this.selectedClusterCompare : this.selectedCluster;

    // 1. Clear state immediately
    if (compare) {
      this.compareCoOccurrenceData = [];
    } else {
      this.coOccurrenceData = [];
    }

    if (selectedCluster === null || selectedCluster === undefined) return;

    // Only ever called while colored-by leiden (co-occurrence data doesn't exist for any other
    // categorical property), so selectedCluster is always a genuine Leiden cluster id here.
    const clusterAnnotation = this.getLeidenClusterAnnotation(Number(selectedCluster), compare);

    // 2. Validate the 2D array exists for this specific cluster
    if (!clusterAnnotation || !Array.isArray(clusterAnnotation.co_occurrence)) {
      console.warn(`[Co-occurrence] No data matrix found for Cluster ${selectedCluster}`);
      return;
    }

    // This is your [[2.54, 2.10...], [...]] array
    const matrix = clusterAnnotation.co_occurrence;
    const interval = compare ? this.selectedIntervalCompare : this.selectedInterval;
    const data: number[] = [];

    // 3. Safely extract the data
    try {
      // We rely on the actual length of the matrix rather than a hardcoded cluster count
      const numTargetClusters = matrix.length;

      for (let j = 0; j < numTargetClusters; j++) {
        const targetClusterIntervals = matrix[j];

        if (Array.isArray(targetClusterIntervals) && targetClusterIntervals.length > interval) {
          const val = targetClusterIntervals[interval];
          // Guarantee a clean number goes into the array
          data.push(typeof val === 'number' && !isNaN(val) ? val : 0);
        } else {
          data.push(0); // Safe fallback
        }
      }
    } catch (error) {
      console.error('[Co-occurrence] Error parsing 2D matrix:', error);
      data.length = 0; // Wipe on critical failure
    }

    // 4. Update the component state
    if (compare) {
      this.compareCoOccurrenceData = data;
      // Sync the cluster count so the HTML table headers match the data length
      this.clusterCountCompare = data.length;
    } else {
      this.coOccurrenceData = data;
      this.clusterCount = data.length;
    }

    if (data.length > 0) {
      this.calculateCoOccurrenceThreshold(compare);
    }
  }

  private calculateCoOccurrenceThreshold(compare: boolean = false): void {
    const data = compare ? this.compareCoOccurrenceData : this.coOccurrenceData;

    const allValues = data.flat().filter((val) => val > 0);
    if (allValues.length > 0) {
      allValues.sort((a, b) => a - b);
      const percentile75 = Math.floor(allValues.length * 0.75);
      compare ? this.compareCoOccurrenceThreshold = allValues[percentile75] : this.coOccurrenceThreshold = allValues[percentile75];
    }
  }

  public getIntervalBoundaries(compare: boolean = false): number[] {
    const raw = compare ? this.metaCompare?.['interval'] : this.meta?.['interval'];
    return this.memo(`intervalBoundaries:${compare}`, [raw], () =>
      Array.isArray(raw)
        ? raw.map((v: any) => Number(v)).filter((v: number) => Number.isFinite(v))
        : []);
  }

  async getRegulatoryScoresforSpots(barcode: string, datasetId?: string, compare: boolean = false) {
    const datasetQuery = datasetId ? `?dataset_id=${encodeURIComponent(datasetId)}` : '';
    this.sessionService.callWithSession(() =>
      this.http.get(
        `${this.sessionService.apiUrl}/obsm/regulatory_scores/cell/${barcode}${datasetQuery}`,
        { withCredentials: true },
      ),
    ).subscribe({
      next: (res) => {
        const rawData = res as { [scoreType: string]: { [element: string]: number } };

        const genie3Data: TableData = {};
        const spongeData: TableData = {};
        const genie3ElementsSet = new Set<string>();
        const spongeElementsSet = new Set<string>();

        for (const [scoreType, scores] of Object.entries(rawData)) {
          if (scoreType.endsWith('_genie3')) {
            genie3Data[scoreType] = scores;
            Object.keys(scores).forEach(element => genie3ElementsSet.add(element));
          } else if (scoreType.endsWith('_sponge')) {
            spongeData[scoreType] = scores;
            Object.keys(scores).forEach(element => spongeElementsSet.add(element));
          }
        }
        if (compare) {
          this.genie3RawDataCompare = genie3Data;
          this.spongeRawDataCompare = spongeData;
          this.genie3ElementsCompare = this.sortedByGeneLabel(Array.from(genie3ElementsSet));
          this.spongeElementsCompare = this.sortedByGeneLabel(Array.from(spongeElementsSet));
        } else {
          this.genie3RawData = genie3Data;
          this.spongeRawData = spongeData;
          this.genie3Elements = this.sortedByGeneLabel(Array.from(genie3ElementsSet));
          this.spongeElements = this.sortedByGeneLabel(Array.from(spongeElementsSet));
        }
      },
      error: (err) => {
        if (compare) {
          this.genie3RawDataCompare = {};
          this.spongeRawDataCompare = {};
          this.genie3ElementsCompare = [];
          this.spongeElementsCompare = [];
        } else {
          this.genie3RawData = {};
          this.spongeRawData = {};
          this.genie3Elements = [];
          this.spongeElements = [];
        }
        console.error(
          `[Backend] Failed to load regulatory scores for ${barcode}`,
          err,
        );
      }
    });
  }

  /**
   * setPin: false for call sites that are just syncing the map to state that already exists
   * (dataset-load initialization, a tab becoming active) rather than a genuine "correlate this"
   * click -- those should leave lastActiveFeatureMain/Compare alone so getActiveFeatureId's
   * generic derivation (which already reconstructs tf_activity/regulatory_scores views correctly
   * and, unlike a pin, stays reactive to whatever's actually selected) keeps driving the Live
   * Correlation drawer instead of a pin that can go stale the moment the user moves on. Confirmed
   * bug: entering compare mode schedules an "initial graph visualization" fetchAndUpdate (for the
   * default gene set, e.g. the first TF in the network) purely to prime the regulatory-score
   * graph -- with setPin defaulting true, that alone pinned the drawer to that TF indefinitely,
   * showing it long after the user picked an unrelated feature elsewhere. Only literal
   * single-item selections (a gene/TF/pathway row clicked in a table) default to true.
   */
  async fetchAndUpdate(columnName: string, index: string, compare: boolean = false, view?: string, setPin: boolean = true) {
    const tokenType = compare ? 'obsm_compare' : 'obsm_main';
    const token = this.nextRequestToken(tokenType);
    const safeIndex = encodeURIComponent(index);
    const isGeneExpression = columnName === 'gene_expression';
    if (view) {
      (compare ? this.loadedColumnByViewCompare : this.loadedColumnByView)[view] = columnName;
    }
    // The map property this fetch fills (see propertyToUpdate below) and the row it holds, for the legend.
    (compare ? this.loadedItemByViewCompare : this.loadedItemByView)[view || (isGeneExpression ? 'gene_expression' : 'regulatory_scores')] = index;

    // Determine the property name to update based on the view
    // If view is provided, use it; otherwise default to 'regulatory_scores' for backward compatibility
    const propertyToUpdate =
      view || (isGeneExpression ? 'gene_expression' : 'regulatory_scores');

    if (setPin) {
      const featId = isGeneExpression ? `gene_expression::${index}` : `obsm::${columnName}::${index}`;
      const featName = isGeneExpression ? `Gene: ${this.geneSymbolService.label(index)}` : `${index}`;
      if (compare) {
        this.lastActiveFeatureCompare = { id: featId, name: featName };
      } else {
        this.lastActiveFeatureMain = { id: featId, name: featName };
      }
    }

    const baseRequest = isGeneExpression
      ? `${this.sessionService.apiUrl}/X/${safeIndex}`
      : `${this.sessionService.apiUrl}/obsm/${encodeURIComponent(columnName)}/${safeIndex}`;

    // Change query dataset based on whether we're updating the main view or compare view

    const datasetQuery = compare
      ? this.selectedDatasetCompare?.id
        ? `?dataset_id=${encodeURIComponent(this.selectedDatasetCompare.id)}`
        : ''
      : this.selectedDataset?.id
        ? `?dataset_id=${encodeURIComponent(this.selectedDataset.id)}`
        : '';

    const request = `${baseRequest}${datasetQuery}`;

    this.setMapLoading(true, compare);

    this.sessionService
      .callWithSession(() =>
        this.http.get(
          request,
          { withCredentials: true, observe: 'response' },
        ),
      )
      .subscribe({
        next: (response) => {
          // Gene names are resolved case-insensitively by the backend; remember which one it
          // used (display only -- `index` stays what is sent) and show that in the drawer's pin.
          const canonical = readCanonicalHeader(response.headers);
          if (isGeneExpression && canonical) {
            this.geneSymbolService.noteCanonical(index, canonical);
            const pinKey = compare ? 'lastActiveFeatureCompare' : 'lastActiveFeatureMain';
            const pin = this[pinKey];
            if (setPin && pin?.id === `gene_expression::${index}`) {
              this[pinKey] = { id: pin.id, name: `Gene: ${this.geneSymbolService.label(index)}` };
            }
          }
          if (token !== this.requestTokens[tokenType]) {
            this.setMapLoading(false, compare);
            return;
          }
          const data = (response.body ?? {}) as { [barcode: string]: any };

          // 1. Update ONLY the main view if compare is false
          if (!compare && this.features) {
            // Downsampled (Xenium) mode: this.features is only the subset drawn on the base
            // layer -- write to every cell so the magnifier window shows the new values too.
            const targets = this.isXenium && this.fullFeatures.length ? this.fullFeatures : this.features;
            for (const feature of targets) {
              const barcode = feature.properties?.barcode;
              if (barcode && data[barcode] !== undefined) {
                feature.properties[propertyToUpdate] = data[barcode];
              }
            }
            console.log(`[Backend] Updated main view property '${propertyToUpdate}' from obsm["${columnName}"][${index}]`);
          }

          // 2. Update ONLY the compare view if compare is true
          if (compare && this.compareMode && this.compareFeatures) {
            // Downsampled (Xenium) compare map: write to every cell, for its magnifier.
            const compareTargets = this.isXeniumCompare && this.fullCompareFeatures.length
              ? this.fullCompareFeatures
              : this.compareFeatures;
            for (const feature of compareTargets) {
              const barcode = feature.properties?.barcode;
              if (barcode && data[barcode] !== undefined) {
                feature.properties[propertyToUpdate] = data[barcode];
              }
            }
            console.log(`[Backend] Updated compare view property '${propertyToUpdate}' from obsm["${columnName}"][${index}]`);
          }

          // The generic correlation-feature view only becomes selectable once something is painted on it.
          const syncView = compare ? this.spatialSyncViews.compare : this.spatialSyncViews.main;
          if (propertyToUpdate === 'spatial_feature' || (syncView === propertyToUpdate && (compare ? this.spatialSyncPins.compare : this.spatialSyncPins.main))) {
            if (propertyToUpdate === 'spatial_feature') {
              (compare ? this.propertyAvailabilityCompare : this.propertyAvailability)[propertyToUpdate] = true;
            }
            // The tab jump that comes with a Spatial Correlation sync can reset this side to Leiden
            // (onTabChange does that for any non-categorical view) and clear the drawer pin before this
            // data arrives: select the view again now that its values are there, and restore the pin.
            if ((compare ? this.selectedCompareView : this.selectedView) !== propertyToUpdate) {
              if (compare) {
                this.selectedCompareView = propertyToUpdate;
              } else {
                this.selectedView = propertyToUpdate;
              }
              this.onColorbyPropertyChange(compare, /* skipTabJump */ true, /* preserveFeaturePin */ true);
            }
            const pin = compare ? this.spatialSyncPins.compare : this.spatialSyncPins.main;
            if (pin) {
              if (compare) {
                this.lastActiveFeatureCompare = pin;
              } else {
                this.lastActiveFeatureMain = pin;
              }
              this.cdr.detectChanges();
            }
          }

          this.repaintBothViews();
          this.setMapLoading(false, compare);

          // Mark regulatory scores fetch as complete if during initialization
          if (this.isInitializing) {
            this.isLoadingRegulatoryScores = false;
            this.checkInitializationComplete(compare);
          }
        },
        error: (err) => {
          console.error(
            `[Backend] Failed to load adata.obsm["${columnName}][${index}]`,
            err,
          );
          this.setMapLoading(false, compare);
          // Mark as complete even on error
          if (this.isInitializing) {
            this.isLoadingRegulatoryScores = false;
            this.checkInitializationComplete(compare);
          }
        },
      });
  }

  public onRegulatoryScoreChange(compare: boolean = false): void {
    const selectedRegulatoryScore = compare ? this.selectedRegulatoryScoreCompare : this.selectedRegulatoryScore;
    const selectedGeneSetGenie3 = compare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3;
    const selectedGeneSetSponge = compare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge;

    if (selectedRegulatoryScore?.endsWith('genie3') && selectedGeneSetGenie3) {
      this.fetchAndUpdate(selectedRegulatoryScore, selectedGeneSetGenie3, compare);
    } else if (selectedRegulatoryScore?.endsWith('sponge') && selectedGeneSetSponge) {
      this.fetchAndUpdate(selectedRegulatoryScore, selectedGeneSetSponge, compare);
    }
  }


  public onRegulatoryDisplayModeChange(compare: boolean = false): void {
    const displayMode = compare ? this.regulatoryScoreDisplayModeCompare : this.regulatoryScoreDisplayMode;
    const meta = compare ? this.metaCompare : this.meta;

    // Validate that data exists for the selected display mode
    const genie3Key = displayMode === 'raw'
      ? 'global_regulatory_scores_genie3'
      : displayMode === 'moranI'
        ? 'global_regulatory_moranI_genie3'
        : 'global_regulatory_gearyC_genie3';

    const spongeKey = displayMode === 'raw'
      ? 'global_regulatory_scores_sponge'
      : displayMode === 'moranI'
        ? 'global_regulatory_moranI_sponge'
        : 'global_regulatory_gearyC_sponge';

    const hasGenie3Data = meta?.[genie3Key] && Object.keys(meta[genie3Key]).length > 0;
    const hasSpongeData = meta?.[spongeKey] && Object.keys(meta[spongeKey]).length > 0;

    if (!hasGenie3Data && !hasSpongeData) {
      console.warn(
        `[RegulatoryScores] No ${displayMode} data available for ${compare ? 'compare' : 'main'} view. Available keys:`,
        Object.keys(meta || {}).filter(k => k.includes('regulatory'))
      );
    }

    console.log(
      `[RegulatoryScores] Display mode changed to '${displayMode}' for ${compare ? 'compare' : 'main'} view`
    );
  }

  public getRegulatoryActionColumns(networkType: 'genie3' | 'sponge', compare: boolean): string[] {
    const meta = compare ? this.metaCompare : this.meta;
    const scoreNames = meta?.['grn_score_names'];
    return this.memo(`regActionCols:${networkType}:${compare}`, [scoreNames], () =>
      Array.isArray(scoreNames)
        ? scoreNames.filter((name: string) => name.endsWith(`_${networkType}`))
        : []);
  }

  public getRegulatoryTableData(networkType: 'genie3' | 'sponge', compare: boolean): TableData {
    const displayMode = compare ? this.regulatoryScoreDisplayModeCompare : this.regulatoryScoreDisplayMode;
    const meta = compare ? this.metaCompare : this.meta;
    const key =
      displayMode === 'raw'
        ? `global_regulatory_scores_${networkType}`
        : displayMode === 'moranI'
          ? `global_regulatory_moranI_${networkType}`
          : `global_regulatory_gearyC_${networkType}`;

    const table = meta?.[key];
    if (!table || typeof table !== 'object') {
      return EMPTY_TABLE_DATA;
    }
    return table as TableData;
  }

  public getRegulatoryEmptyMessage(networkType: 'genie3' | 'sponge', compare: boolean): string {
    const displayMode = compare ? this.regulatoryScoreDisplayModeCompare : this.regulatoryScoreDisplayMode;
    if (displayMode === 'moranI') {
      return `No ${networkType === 'genie3' ? 'TF-GRN' : 'Sponge'} Moran's I regulatory scores loaded`;
    }
    if (displayMode === 'gearyC') {
      return `No ${networkType === 'genie3' ? 'TF-GRN' : 'Sponge'} Geary's C regulatory scores loaded`;
    }
    return `No ${networkType === 'genie3' ? 'TF-GRN' : 'Sponge'} global regulatory scores loaded`;
  }
  // isArray/isNestedArray/isNumberLike/toNumberLike/isNumericArray/isPrimitive/getArrayStats/
  // formatValue/toggleExpand/isExpanded/trackByIndex/asArrayRow/looksLikeArrayString/
  // toJsonCompact/shouldShowProperty/groupedCellProperties/computeGroupedProperties/
  // isPlainObject/objectKeyCount/objectEntries/prettyKey/dictId/expandedProps/hiddenPropKeys all
  // moved into CellInfoPanelComponent along with the ng-template they backed — see
  // cell-info-panel/cell-info-panel.component.ts. `label()` below is kept here too (small,
  // duplicated, pure) since this component's own renderLegend still needs it.

  label(key: string): string {
    const translated = this.translationService.translateSync(key);
    if (translated !== key) return translated;
    // display only: the key suffix 'genie3' is a data-contract name; users see the method-neutral 'TF-GRN'
    return key.replace(/_/g, ' ').replace(/\bgenie3\b/gi, 'TF-GRN').replace(/\b\w/g, c => c.toUpperCase());
  }

  public selectViewTutorial(): void {
    const tour = new Shepherd.Tour({
      useModalOverlay: true,
      defaultStepOptions: {
        classes: 'shepherd-theme-custom'
      }
    });

    tour.addStep({
      id: 'info-btn-dropdown',
      attachTo: { element: '#color-by-property', on: 'left' },
      text: 'This button allows you to select the view you want to access. You can choose TF and ceRNA activity scores, ligand–receptor scores, Leiden Clustering and more. You can color by your obs columns in the view',
      buttons: [{ text: "Done", action: tour.complete }]
    });

    tour.start();
  }

  public selectDatasetTutorial(): void {
    const tour = new Shepherd.Tour({
      useModalOverlay: true,
      defaultStepOptions: {
        classes: 'shepherd-theme-custom'
      }
    });

    tour.addStep({
      id: 'dataset-dropdown',
      attachTo: { element: '#dataset-dropdown-main', on: 'left' },
      text: 'This dropdown allows you to select the dataset you want to explore.  It shows:' +
      ' <ul><li>All of your uploaded and the builtin datasets</li>' +
      ' <li>Tangram datasets will allow you to also select to visualize the mapped data as well (under Tangram)</li></ul>',
      buttons: [{ text: "Done", action: tour.complete }]
    });

    tour.start();
  }

  public globalRegulatoryScoresTutorial(network: 'genie3' | 'sponge' = 'genie3'): void {
    const tour = new Shepherd.Tour({
      useModalOverlay: true,
      defaultStepOptions: {
        classes: 'shepherd-theme-custom'
      }
    });

    tour.addStep({
      id: 'global-regulatory-scores',
      attachTo: { element: `#global-regulatory-scores-info${network === 'sponge' ? '-cerna' : ''}`, on: 'left' },
      text: `The summary over all spots gives one value per ${network === 'sponge' ? 'ceRNA module' : 'TF regulon'}: its mean activity score, or with the Statistic switch its spatial autocorrelation (Moran's I / Geary's C). Use it to find ${network === 'sponge' ? 'modules' : 'TFs'} that are active overall or form spatial patterns, and click Show to colour the map.`,
      buttons: [{ text: "Done", action: tour.complete }]
    });

    tour.start();
  }

  public networkRegulatoryScoresTutorial(network: 'genie3' | 'sponge' = 'genie3'): void {
    const tour = new Shepherd.Tour({
      useModalOverlay: true,
      defaultStepOptions: {
        classes: 'shepherd-theme-custom'
      }
    });

    tour.addStep({
      id: 'network-regulatory-scores',
      attachTo: { element: `#network-regulatory-scores-info${network === 'sponge' ? '-cerna' : ''}`, on: 'left' },
      text: `The network graph shows the ${network === 'sponge' ? 'ceRNA module around the selected hub gene (SPONGE edges)' : "selected TF and its targets (the TF's regulon)"}: the set whose activity is scored per spot. Use the sliders to keep only the strongest edges.`,
      buttons: [{ text: "Done", action: tour.complete }]
    });

    tour.start();
  }

  public cellRegulatoryScoresTutorial(network: 'genie3' | 'sponge' = 'genie3'): void {
    const tour = new Shepherd.Tour({
      useModalOverlay: true,
      defaultStepOptions: {
        classes: 'shepherd-theme-custom'
      }
    });

    tour.addStep({
      id: 'cell-regulatory-scores',
      attachTo: { element: `#cell-regulatory-scores-info${network === 'sponge' ? '-cerna' : ''}`, on: 'left' },
      text: `Activity of every ${network === 'sponge' ? 'ceRNA module' : 'TF regulon'} in the spot you clicked on the map, for each scoring method. Use it to see which programs are active in a particular spot.`,
      buttons: [{ text: "Done", action: tour.complete }]
    });

    tour.start();
  }

  private renderLegend(containerName: string): void {
    const viewVariablesToUpdate = this.getViewVariablesToUpdate(containerName);
    const svg = viewVariablesToUpdate.svg;
    if (svg) {
      svg.selectAll(`.${viewVariablesToUpdate.legendContainerName}`).remove();
    }

    const titleText = this.translationService.translateSync(viewVariablesToUpdate.view);
    let legendTitle = titleText && String(titleText).trim() ? titleText : this.label(viewVariablesToUpdate.view);
    // Name the table row the colours show (gene, TF, motif, pathway, pair, ...), e.g. "Gene Expression: GFAP".
    const shownItem = this.shownItemForView(viewVariablesToUpdate.view, !viewVariablesToUpdate.isMainView);
    if (viewVariablesToUpdate.view === 'ligand_receptor_relationships' && this.ligandReceptorMapShowsProgram(!viewVariablesToUpdate.isMainView)) {
      legendTitle = 'Ligand–Receptor Program';
    }
    if (shownItem && viewVariablesToUpdate.getLegendType() !== 'categorical') {
      legendTitle = `${legendTitle}: ${viewVariablesToUpdate.view === 'gene_expression' ? this.geneLabel(shownItem) : shownItem}`;
    }
    const padjLegend = this.isPadjView(!viewVariablesToUpdate.isMainView, viewVariablesToUpdate.view);
    if (padjLegend) {
      const col = (viewVariablesToUpdate.isMainView ? this.loadedColumnByView : this.loadedColumnByViewCompare)[viewVariablesToUpdate.view];
      legendTitle = `${legendTitle} ${pValueLegendLabel(col)}`;
    }

    let legendInfo: MapLegendInfo | null = null;

    if (viewVariablesToUpdate.getLegendType() === 'continuous') {
      // Legend domain = the real [min, max] of the values; the color scale itself runs on the
      // normalized [0, 1] range (see updateHexColors).
      const [min, max] = (viewVariablesToUpdate.getLegendDomain() as number[]) || [0, 1];
      const numStops = 10;
      const stops: string[] = [];
      for (let i = 0; i <= numStops; i++) {
        const t = i / numStops;
        stops.push(`${viewVariablesToUpdate.continuous(t)} ${Math.round(t * 100)}%`);
      }
      const gradientStops = `linear-gradient(to right, ${stops.join(', ')})`;

      legendInfo = {
        title: legendTitle,
        type: 'continuous',
        minText: this.formatLegendNumber(min ?? 0),
        maxText: (padjLegend && (max ?? 0) >= PADJ_NEGLOG_CLIP ? '\u2265 ' : '') + this.formatLegendNumber(max ?? 0),
        gradientStops,
      };
    } else {
      const rawCategories = [...((viewVariablesToUpdate.getLegendDomain() as string[]) || [])];
      const categories = this.sortCategoriesMeaningfully(rawCategories);
      const items = categories.map((cat) => ({
        label: String(cat),
        color: viewVariablesToUpdate.ordinal(String(cat)),
      }));

      legendInfo = {
        title: legendTitle,
        type: 'categorical',
        items,
      };
    }

    if (viewVariablesToUpdate.isMainView) {
      this.mainLegendInfo = legendInfo;
    } else {
      this.compareLegendInfo = legendInfo;
    }
  }

  /** Two decimals for ordinary magnitudes; more precision for tiny values (which would otherwise
   * all print as "0.00") and exponent notation for very large/small ones. */
  private formatLegendNumber(v: number): string {
    if (!Number.isFinite(v)) return String(v);
    const abs = Math.abs(v);
    if (abs === 0) return '0';
    if (abs >= 1e6 || abs < 1e-4) return v.toExponential(2);
    if (abs < 0.01) return v.toPrecision(2);
    return v.toFixed(2);
  }

  /**
   * Sorts category labels in a human-meaningful order:
   * 1. Pure numbers are sorted numerically (0, 1, 2, ... 9, 10, 11).
   * 2. Alphanumeric strings are sorted with natural collation (e.g. "Cluster 2" before "Cluster 10").
   * 3. Fallback / missing / other categories ("unknown", "other", "nan", "null", "undefined", "n/a", "none", "unassigned")
   *    are sorted to the end of the list.
   */
  public sortCategoriesMeaningfully(categories: string[]): string[] {
    const isSpecialFallback = (val: string): boolean => {
      const s = String(val ?? '').trim().toLowerCase();
      return (
        s === '' ||
        s === 'unknown' ||
        s === 'other' ||
        s === 'others' ||
        s === 'nan' ||
        s === 'null' ||
        s === 'undefined' ||
        s === 'n/a' ||
        s === 'na' ||
        s === 'none' ||
        s === 'unassigned'
      );
    };

    return [...categories].sort((a, b) => {
      const aStr = String(a ?? '').trim();
      const bStr = String(b ?? '').trim();

      const aFallback = isSpecialFallback(aStr);
      const bFallback = isSpecialFallback(bStr);

      if (aFallback && !bFallback) return 1;
      if (!aFallback && bFallback) return -1;
      if (aFallback && bFallback) return aStr.localeCompare(bStr, undefined, { numeric: true, sensitivity: 'base' });

      const aNum = Number(aStr);
      const bNum = Number(bStr);
      const aIsNum = !isNaN(aNum) && aStr !== '';
      const bIsNum = !isNaN(bNum) && bStr !== '';

      if (aIsNum && bIsNum) {
        return aNum - bNum;
      }

      return aStr.localeCompare(bStr, undefined, { numeric: true, sensitivity: 'base' });
    });
  }

  /**
   * Load TF graph data from the backend API
   */
  public loadTfGraph(compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;

    if (!dataset?.id) {
      console.warn('No dataset selected');
      return;
    }

    const loading = compare ? 'tfGraphLoadingCompare' : 'tfGraphLoading';
    this[loading] = true;

    // Build the API URL
    const apiUrl = `/api/tf_graph/${dataset.id}`;
    const fullUrl = `${this.sessionService.apiUrl}${apiUrl}`;

    console.log('[TF Graph] Loading from:', fullUrl);
    console.log('[TF Graph] Loading flag set for', compare ? 'compare' : 'main');

    // Ensure container exists in DOM
    const containerId = compare ? '#tf_gene_net_container_compare' : '#tf_gene_net_container';
    const container = document.querySelector(containerId);
    console.log('[TF Graph] Container exists:', !!container, 'ID:', containerId);

    // Load the JSON file using fetch like GeoJSON does
    fetch(fullUrl, { credentials: 'include' })
      .then(response => {
        if (!response.ok) {
          throw new Error(`HTTP Error: ${response.status} ${response.statusText}`);
        }
        return response.json();
      })
      .then((data: { nodes: any[], links: any[] }) => {
        console.log('✓ Loaded TF graph data:', data);
        this.visualizeTfGraph(data, compare);
        this[loading] = false;
      })
      .catch((err) => {
        console.error('✗ Failed to load TF graph:', err);
        this[loading] = false;
      });
  }

  /**
   * Visualize TF graph using D3
   */
  private visualizeTfGraph(graphData: { nodes: any[], links: any[] }, compare: boolean = false): void {
    const containerId = compare ? '#tf_gene_net_container_compare' : '#tf_gene_net_container';

    console.log('[visualizeTfGraph] Selecting container:', containerId);
    const container = d3.select(containerId);
    console.log('[visualizeTfGraph] Container selected:', container.empty() ? 'EMPTY' : 'EXISTS');

    // Clear previous content
    container.html('');

    if (!graphData.nodes || !graphData.links || graphData.nodes.length === 0) {
      console.warn('[visualizeTfGraph] No graph data available');
      container.append('p').text('No TF graph data available');
      return;
    }

    console.log('[visualizeTfGraph] Nodes:', graphData.nodes.length, 'Links:', graphData.links.length);

    // SVG dimensions
    const width = 1000;
    const height = 600;

    // Create SVG
    const svg = d3
      .select(containerId)
      .append('svg')
      .attr('width', '100%')
      .attr('height', height)
      .style('background-color', '#f8f9fa')
      .style('border', '1px solid #ddd');

    console.log('[visualizeTfGraph] SVG created and appended');

    // Add zoom behavior
    const g = svg.append('g');
    const zoom = d3.zoom<SVGSVGElement, any>().on('zoom', (event) => {
      g.attr('transform', event.transform);
    });
    svg.call(zoom);

    // Create map from node id to node object for efficient lookup
    const nodeMap = new Map(graphData.nodes.map((node: any) => [node.id, node]));

    // Transform links to use node objects instead of just ids
    const links = graphData.links.map((link: any) => ({
      source: nodeMap.get(link.source),
      target: nodeMap.get(link.target),
      edge_color: link.edge_color || '#999',
      edge_width: link.edge_width || 1,
      edge_dash: link.edge_dash || '0'
    })).filter((link: any) => link.source && link.target);

    console.log('[visualizeTfGraph] Filtered links:', links.length);

    // Force simulation
    const simulation = d3
      .forceSimulation(graphData.nodes)
      .force(
        'link',
        d3
          .forceLink(links)
          .id((d: any) => d.id)
          .distance(50)
          .strength(0.4)
      )
      .force('charge', d3.forceManyBody().strength(-500))
      .force('center', d3.forceCenter(width / 2, height / 2))
      .force('collision', d3.forceCollide().radius(30));

    // Draw links
    const link = g
      .append('g')
      .attr('stroke', '#999')
      .attr('stroke-opacity', 0.3)
      .selectAll('line')
      .data(links)
      .enter()
      .append('line')
      .attr('stroke', (d: any) => d.edge_color)
      .attr('stroke-width', (d: any) => d.edge_width)
      .style('stroke-dasharray', (d: any) => d.edge_dash);

    // Draw nodes
    const node = g
      .append('g')
      .attr('stroke', '#fff')
      .attr('stroke-width', 2)
      .selectAll('circle')
      .data(graphData.nodes)
      .enter()
      .append('circle')
      .attr('r', (d: any) => d.type === 'from' ? 8 : 6)
      .attr('fill', (d: any) => d.node_fill || '#999')
      .attr('opacity', 0.9)
      .call(
        d3
          .drag<SVGCircleElement, any>()
          .on('start', (event: any, d: any) => {
            if (!event.active) simulation.alphaTarget(0.3).restart();
            d.fx = d.x;
            d.fy = d.y;
          })
          .on('drag', (event: any, d: any) => {
            d.fx = event.x;
            d.fy = event.y;
          })
          .on('end', (event: any, d: any) => {
            if (!event.active) simulation.alphaTarget(0);
            d.fx = null;
            d.fy = null;
          })
      );

    // Add node labels
    const labels = g
      .append('g')
      .selectAll('text')
      .data(graphData.nodes)
      .enter()
      .append('text')
      .attr('text-anchor', 'middle')
      .attr('dy', '.35em')
      .attr('font-size', (d: any) => d.type === 'from' ? '11px' : '10px')
      .attr('font-weight', (d: any) => d.priorTF ? 'bold' : 'normal')
      .attr('fill', '#333')
      .attr('pointer-events', 'none')
      .text((d: any) => this.geneNodeLabel(d.name));

    // Add tooltips on hover
    node.append('title').text(
      (d: any) => `${this.geneNodeTooltip(d.name)}${d.priorTF ? ' (Prior TF)' : ''}`,
    );

    // Update positions on simulation tick
    simulation.on('tick', () => {
      link
        .attr('x1', (d: any) => d.source.x)
        .attr('y1', (d: any) => d.source.y)
        .attr('x2', (d: any) => d.target.x)
        .attr('y2', (d: any) => d.target.y);

      node
        .attr('cx', (d: any) => d.x)
        .attr('cy', (d: any) => d.y);

      labels
        .attr('x', (d: any) => d.x)
        .attr('y', (d: any) => d.y);
    });

    // Add legend
    this.addTfGraphLegend(svg, width, height);
  }

  /**
   * Add legend to TF graph visualization
   */
  private addTfGraphLegend(svg: any, width: number, height: number): void {
    const legendX = 20;
    const legendY = 20;

    const legend = svg.append('g')
      .attr('transform', `translate(${legendX}, ${legendY})`);

    // Background
    legend.append('rect')
      .attr('width', 180)
      .attr('height', 100)
      .attr('fill', 'white')
      .attr('stroke', '#ccc')
      .attr('rx', 4);

    // Title
    legend.append('text')
      .attr('x', 10)
      .attr('y', 20)
      .attr('font-weight', 'bold')
      .attr('font-size', '12px')
      .text('Legend');

    // TF nodes
    legend.append('circle')
      .attr('cx', 20)
      .attr('cy', 40)
      .attr('r', 5)
      .attr('fill', '#1f77b4');

    legend.append('text')
      .attr('x', 35)
      .attr('y', 45)
      .attr('font-size', '11px')
      .text('Regulator');

    // Prior TF indicator
    legend.append('circle')
      .attr('cx', 20)
      .attr('cy', 60)
      .attr('r', 5)
      .attr('fill', '#ff7f0e');

    legend.append('text')
      .attr('x', 35)
      .attr('y', 65)
      .attr('font-size', '11px')
      .text('Prior TF');

    // Target nodes
    legend.append('circle')
      .attr('cx', 20)
      .attr('cy', 80)
      .attr('r', 4)
      .attr('fill', '#cccccc');

    legend.append('text')
      .attr('x', 35)
      .attr('y', 85)
      .attr('font-size', '11px')
      .text('Target');
  }

  /**
   * Load pre-computed GRN graph (from dataset metadata)
   * Loads all 3 filter modes in parallel and stores them for display
   */
  public loadPrecomputedGrnGraph(compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;

    if (!dataset?.id) {
      console.warn('[loadPrecomputedGrnGraph] No dataset selected');
      return;
    }

    // Get the GRN evaluation name from dataset metadata or use default
    const evalName = dataset.grn_evaluation_name || 'GRN_Evaluation';
    console.log('[loadPrecomputedGrnGraph] Loading for dataset:', dataset.id, 'evaluation:', evalName);

    // Load all 3 filter modes in parallel
    const filterModes: Array<'prior' | 'extended' | 'full'> = ['prior', 'extended', 'full'];
    const self = this as any;

    filterModes.forEach((filterMode) => {
      const loadingKey = compare
        ? `isLoadingGrnGraph${filterMode.charAt(0).toUpperCase() + filterMode.slice(1)}Compare`
        : `isLoadingGrnGraph${filterMode.charAt(0).toUpperCase() + filterMode.slice(1)}`;
      const dataKey = compare
        ? `grnGraphData${filterMode.charAt(0).toUpperCase() + filterMode.slice(1)}Compare`
        : `grnGraphData${filterMode.charAt(0).toUpperCase() + filterMode.slice(1)}`;

      self[loadingKey] = true;

      // fetch() bypasses the HttpClient interceptor that adds the /swarm base path
      const url = `${this.sessionService.apiUrl}/api/grn_evaluation/${dataset.id}/${evalName}/graph?filter_mode=${filterMode}`;
      console.log(`[loadPrecomputedGrnGraph] Fetching ${filterMode}: ${url}`);

      fetch(url, { credentials: 'include' })
        .then((response) => {
          if (!response.ok) {
            throw new Error(`HTTP ${response.status}: ${response.statusText}`);
          }
          return response.json();
        })
        .then((data) => {
          console.log(`[loadPrecomputedGrnGraph] Loaded ${filterMode} data:`, data?.nodes?.length, 'nodes,', data?.links?.length, 'links');
          self[dataKey] = data;
          self[loadingKey] = false;

          // Check if this is the currently selected filter and auto-visualize only then
          const currentFilterKey = compare ? 'grnGraphFilterCompare' : 'grnGraphFilter';
          if (self[currentFilterKey] === filterMode) {
            console.log(`[loadPrecomputedGrnGraph] Auto-visualizing ${filterMode} (current selection)`);
            // Use setTimeout to ensure DOM is ready
            setTimeout(() => {
              this.visualizeGrnGraph(data, compare, filterMode);
            }, 50);
          } else {
            console.log(`[loadPrecomputedGrnGraph] Cached ${filterMode} data, not visualizing (current filter is ${self[currentFilterKey]})`);
          }
        })
        .catch((err) => {
          console.error(`[loadPrecomputedGrnGraph] Error loading ${filterMode}:`, err);
          self[loadingKey] = false;
        });
    });
  }

  /**
   * Load pre-computed GRN plots (peak_plots and motif_plots directories)
   */
  public loadPrecomputedGrnPlots(compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;

    if (!dataset?.id) {
      console.warn('[loadPrecomputedGrnPlots] No dataset selected');
      return;
    }

    // Get the GRN evaluation name from dataset metadata or use default
    const evalName = dataset.grn_evaluation_name || 'GRN_Evaluation';
    console.log('[loadPrecomputedGrnPlots] Loading for dataset:', dataset.id, 'evaluation:', evalName);

    const plotsKey = compare ? 'grnPlotsCompare' : 'grnPlots';
    const isLoadingKey = compare ? 'isLoadingGrnPlotsCompare' : 'isLoadingGrnPlots';

    const self = this as any;
    self[isLoadingKey] = true;

    const url = `${this.sessionService.apiUrl}/api/grn_evaluation/${dataset.id}/${evalName}/plots`;
    console.log(`[loadPrecomputedGrnPlots] Fetching from: ${url}`);

    fetch(url, { credentials: 'include' })
      .then((response) => {
        if (!response.ok) {
          throw new Error(`HTTP ${response.status}: ${response.statusText}`);
        }
        return response.json();
      })
      .then((data) => {
        console.log('[loadPrecomputedGrnPlots] Loaded plots:', data);
        self[plotsKey] = data;
        self[isLoadingKey] = false;
      })
      .catch((err) => {
        console.error('[loadPrecomputedGrnPlots] Error loading plots:', err);
        self[isLoadingKey] = false;
        self[plotsKey] = {}; // Empty object on error
      });
  }

  computeOnDemandGrnEvaluation(compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    if (!dataset) {
      compare ? this.onDemandGrnErrorCompare = 'No dataset selected' : this.onDemandGrnError = 'No dataset selected';
      return;
    }

    const params = compare ? this.onDemandGrnParamsCompare : this.onDemandGrnParams;
    compare ? this.isComputingOnDemandGrnCompare = true : this.isComputingOnDemandGrn = true;
    compare ? this.onDemandGrnErrorCompare = '' : this.onDemandGrnError = '';

    const payload = {
      dataset_id: dataset.id,
      grn_evaluation_obs_key: params.obsKey,
      grn_evaluation_cluster: params.cluster,
      grn_evaluation_name: params.name,
      grn_evaluation_gene_set: params.geneSet,
      grn_evaluation_use_prior_grn: params.usePriorGrn,
    };

    this.http.post('/api/on_demand_grn_evaluation', payload).subscribe({
      next: (response: any) => {
        compare ? this.isComputingOnDemandGrnCompare = false : this.isComputingOnDemandGrn = false;
        alert('GRN Evaluation computed successfully');
        if (compare) {
          this.onDemandOutputPathCompare = response.output_path;
        } else {
          this.onDemandOutputPath = response.output_path;
        }

      },
      error: (err) => {
        const message = err?.error?.detail || err.message || 'Error computing GRN Evaluation';
        if (compare) {
          this.isComputingOnDemandGrnCompare = false;
          this.onDemandGrnErrorCompare = message;
        } else {
          this.isComputingOnDemandGrn = false;
          this.onDemandGrnError = message;
        }
      }
    });
  }

  public loadOnDemandGrnRuns(compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    if (!dataset) return;

    const isLoadingKey = compare ? 'isLoadingGrnRunsCompare' : 'isLoadingGrnRuns';
    const runsKey = compare ? 'onDemandGrnRunsCompare' : 'onDemandGrnRuns';
    const errorKey = compare ? 'grnTabErrorCompare' : 'grnTabError';

    this[isLoadingKey] = true;
    this[errorKey] = null;

    this.http.get<{ runs: string[] }>(`/api/grn_evaluation/${dataset.id}/available_runs`)
      .subscribe({
        next: (response) => {
          this[runsKey] = response.runs;
          this[isLoadingKey] = false;
        },
        error: (err) => {
          this[errorKey] = 'Failed to load available GRN runs';
          this[isLoadingKey] = false;
        }
      });
  }

  /**
   * Handle when user selects a GRN run
   */
  public onSelectGrnRun(runName: string, compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    if (!dataset) return;

    const selectedRunKey = compare ? 'selectedOnDemandRunCompare' : 'selectedOnDemandRun';
    const errorKey = compare ? 'grnTabErrorCompare' : 'grnTabError';

    this[selectedRunKey] = runName;
    this[errorKey] = null;

    // Load graph, plots, and stats in parallel
    this.loadGrnGraph(runName, compare);
    this.loadGrnStats(runName, compare);
    this.loadGrnPlots(runName, compare);
  }

  /**
   * Load all 3 GRN graphs (prior, extended, full) and display selected one
   */
  private loadGrnGraph(runName: string, compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    if (!dataset) {
      console.warn('[loadGrnGraph] No dataset selected');
      return;
    }

    console.log('[loadGrnGraph] Loading GRN graphs for run:', runName, 'Dataset:', dataset.id, 'Compare:', compare);

    // Load PRIOR
    this.isLoadingGrnGraphPrior = !compare ? true : this.isLoadingGrnGraphPrior;
    if (compare) this.isLoadingGrnGraphPriorCompare = true;
    this.http.get<any>(
      `/api/grn_evaluation/${dataset.id}/${runName}/graph`,
      { params: { filter_mode: 'prior' } }
    ).subscribe({
      next: (graphData) => {
        console.log('[loadGrnGraph] Loaded PRIOR data. Nodes:', graphData?.nodes?.length, 'Links:', graphData?.links?.length);
        if (compare) {
          this.grnGraphDataPriorCompare = graphData;
          this.isLoadingGrnGraphPriorCompare = false;
        } else {
          this.grnGraphDataPrior = graphData;
          this.isLoadingGrnGraphPrior = false;
        }
        this.visualizeGrnGraphForFilter('prior', compare);
      },
      error: (err) => {
        console.error('[loadGrnGraph] Error loading PRIOR:', err);
        if (compare) this.isLoadingGrnGraphPriorCompare = false;
        else this.isLoadingGrnGraphPrior = false;
      }
    });

    // Load EXTENDED
    this.isLoadingGrnGraphExtended = !compare ? true : this.isLoadingGrnGraphExtended;
    if (compare) this.isLoadingGrnGraphExtendedCompare = true;
    this.http.get<any>(
      `/api/grn_evaluation/${dataset.id}/${runName}/graph`,
      { params: { filter_mode: 'extended' } }
    ).subscribe({
      next: (graphData) => {
        console.log('[loadGrnGraph] Loaded EXTENDED data. Nodes:', graphData?.nodes?.length, 'Links:', graphData?.links?.length);
        if (compare) {
          this.grnGraphDataExtendedCompare = graphData;
          this.isLoadingGrnGraphExtendedCompare = false;
        } else {
          this.grnGraphDataExtended = graphData;
          this.isLoadingGrnGraphExtended = false;
        }
        this.visualizeGrnGraphForFilter('extended', compare);
      },
      error: (err) => {
        console.error('[loadGrnGraph] Error loading EXTENDED:', err);
        if (compare) this.isLoadingGrnGraphExtendedCompare = false;
        else this.isLoadingGrnGraphExtended = false;
      }
    });

    // Load FULL
    this.isLoadingGrnGraphFull = !compare ? true : this.isLoadingGrnGraphFull;
    if (compare) this.isLoadingGrnGraphFullCompare = true;
    this.http.get<any>(
      `/api/grn_evaluation/${dataset.id}/${runName}/graph`,
      { params: { filter_mode: 'full' } }
    ).subscribe({
      next: (graphData) => {
        console.log('[loadGrnGraph] Loaded FULL data. Nodes:', graphData?.nodes?.length, 'Links:', graphData?.links?.length);
        if (compare) {
          this.grnGraphDataFullCompare = graphData;
          this.isLoadingGrnGraphFullCompare = false;
        } else {
          this.grnGraphDataFull = graphData;
          this.isLoadingGrnGraphFull = false;
        }
        this.visualizeGrnGraphForFilter('full', compare);
      },
      error: (err) => {
        console.error('[loadGrnGraph] Error loading FULL:', err);
        if (compare) this.isLoadingGrnGraphFullCompare = false;
        else this.isLoadingGrnGraphFull = false;
      }
    });
  }

  /**
   * Visualize the currently selected GRN graph filter
   */
  private visualizeGrnGraphForFilter(filterMode: 'prior' | 'extended' | 'full', compare: boolean = false): void {
    const currentFilter = compare ? this.grnGraphFilterCompare : this.grnGraphFilter;

    console.log('[visualizeGrnGraphForFilter] Mode:', filterMode, 'CurrentFilter:', currentFilter, 'Match:', filterMode === currentFilter);

    // Only visualize if this is the currently selected filter
    if (filterMode === currentFilter) {
      let graphData: any = null;

      if (compare) {
        if (filterMode === 'prior') graphData = this.grnGraphDataPriorCompare;
        else if (filterMode === 'extended') graphData = this.grnGraphDataExtendedCompare;
        else if (filterMode === 'full') graphData = this.grnGraphDataFullCompare;
      } else {
        if (filterMode === 'prior') graphData = this.grnGraphDataPrior;
        else if (filterMode === 'extended') graphData = this.grnGraphDataExtended;
        else if (filterMode === 'full') graphData = this.grnGraphDataFull;
      }

      console.log('[visualizeGrnGraphForFilter] Graph data exists:', !!graphData, 'Nodes:', graphData?.nodes?.length);

      if (graphData) {
        this.visualizeGrnGraph(graphData, compare);
      } else {
        console.warn('[visualizeGrnGraphForFilter] No graph data for mode:', filterMode);
      }
    }
  }

  /**
   * Change graph filter mode and switch visualization
   */
  public onChangeGrnGraphFilter(newFilter: 'prior' | 'extended' | 'full', compare: boolean = false): void {
    console.log('[onChangeGrnGraphFilter] Changing filter to:', newFilter, 'Compare:', compare);

    if (compare) {
      this.grnGraphFilterCompare = newFilter;
    } else {
      this.grnGraphFilter = newFilter;
    }

    // Get the data for the selected filter
    let graphData: any = null;

    if (compare) {
      if (newFilter === 'prior') graphData = this.grnGraphDataPriorCompare;
      else if (newFilter === 'extended') graphData = this.grnGraphDataExtendedCompare;
      else if (newFilter === 'full') graphData = this.grnGraphDataFullCompare;
    } else {
      if (newFilter === 'prior') graphData = this.grnGraphDataPrior;
      else if (newFilter === 'extended') graphData = this.grnGraphDataExtended;
      else if (newFilter === 'full') graphData = this.grnGraphDataFull;
    }

    console.log('[onChangeGrnGraphFilter] Data exists for', newFilter + ':', !!graphData);

    if (graphData) {
      console.log('[onChangeGrnGraphFilter] Rendering immediately for filter:', newFilter);
      this.visualizeGrnGraph(graphData, compare, newFilter);
    } else {
      // Otherwise load from backend
      const runName = compare ? this.selectedOnDemandRunCompare : this.selectedOnDemandRun;
    }
  }

  /**
   * Load available plot images
   */
  private loadGrnPlots(runName: string, compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    if (!dataset) return;

    const isLoadingKey = compare ? 'isLoadingGrnPlotsCompare' : 'isLoadingGrnPlots';
    const plotsKey = compare ? 'grnPlotsCompare' : 'grnPlots';

    this[isLoadingKey] = true;

    this.http.get<{ [dir: string]: string[] }>(
      `/api/grn_evaluation/${dataset.id}/${runName}/plots`
    ).subscribe({
      next: (plots) => {
        this[plotsKey] = plots;
        this[isLoadingKey] = false;
      },
      error: (err) => {
        this[plotsKey] = {};
        this[isLoadingKey] = false;
      }
    });
  }

  /**
   * Load peak and motif stats
   */
  private loadGrnStats(runName: string, compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    if (!dataset) return;

    const isLoadingKey = compare ? 'isLoadingGrnStatsCompare' : 'isLoadingGrnStats';
    const peakStatsKey = compare ? 'grnPeakStatsCompare' : 'grnPeakStats';
    const motifStatsKey = compare ? 'grnMotifStatsCompare' : 'grnMotifStats';

    this[isLoadingKey] = true;

    // Load peak stats
    this.http.get<any>(
      `/api/grn_evaluation/${dataset.id}/${runName}/stats/peak`
    ).subscribe({
      next: (stats) => {
        this[peakStatsKey] = stats;
      },
      error: () => {
        this[peakStatsKey] = null;
      }
    });

    // Load motif stats
    this.http.get<any>(
      `/api/grn_evaluation/${dataset.id}/${runName}/stats/motif`
    ).subscribe({
      next: (stats) => {
        this[motifStatsKey] = stats;
        this[isLoadingKey] = false;
      },
      error: () => {
        this[motifStatsKey] = null;
        this[isLoadingKey] = false;
      }
    });
  }

  /**
   * Visualize GRN graph using D3 (reuse TF Gene-Net logic)
   */
  /** Edge colours of the GRN evaluation graph (network_assembly.R in swarm_nextflow): the grade of the edge's deciding motif. */
  private static readonly GRN_EDGE_GRADES: { color: string; label: string }[] = [
    { color: 'green', label: 'motif in a linked peak, footprint supports binding' },
    { color: 'yellow', label: 'motif in a linked peak, footprint inconclusive' },
    { color: 'red', label: 'motif in a linked peak, footprint does not support binding' },
    { color: 'blue', label: 'TF has a motif, but none in the linked peaks' },
    { color: 'gray', label: 'no motif known for the TF' },
    { color: 'black', label: 'no peaks linked to the gene' },
  ];

  /** Legend over the top-left corner of a GRN evaluation graph: node and edge encodings, only those the graph uses.
   * Click its title to fold it. */
  private drawGrnGraphLegend(containerId: string, graphData: any): void {
    const nodes: any[] = graphData?.nodes ?? [];
    const links: any[] = graphData?.links ?? [];
    const fills = new Set(nodes.map((n) => n.node_fill));
    const colors = new Set(links.map((l) => l.edge_color));
    const hasDash = (v: string) => links.some((l) => String(l.edge_dash || '0') === v);
    const hasWidth = (v: number) => links.some((l) => Number(l.edge_width || 1) === v);

    const nodeRows = [
      { fill: '#ff7f0e', r: 8, label: 'TF in the prior GRN' },
      { fill: '#1f77b4', r: 8, label: 'de novo TF (motif evidence only)' },
      { fill: '#cccccc', r: 6, label: 'target gene' },
    ].filter((n) => fills.has(n.fill));
    const edgeRows = HexagonPlotComponent.GRN_EDGE_GRADES.filter((e) => colors.has(e.color));
    const styleRows = [
      hasDash('0') && { dash: '0', width: 1.5, label: 'solid: motif in a promoter-proximal linked peak' },
      hasDash('4,4') && { dash: '4,4', width: 1.5, label: 'dashed: motif in distal linked peaks only' },
      hasWidth(3) && { dash: '0', width: 3, label: 'thick: motif in the gene promoter' },
    ].filter(Boolean) as { dash: string; width: number; label: string }[];

    const box = d3.select(containerId).append('div').attr('class', 'grn-graph-legend')
      .style('position', 'absolute').style('top', '8px').style('left', '8px').style('z-index', '2')
      .style('background', 'rgba(255,255,255,0.92)').style('border', '1px solid #ddd').style('border-radius', '4px')
      .style('padding', '6px 8px').style('font-size', '11px').style('line-height', '16px').style('color', '#333')
      .style('max-width', '340px');
    const title = box.append('div').style('font-weight', '600').style('cursor', 'pointer').text('Legend ▾');
    const body = box.append('div');
    title.on('click', () => {
      const hidden = body.style('display') === 'none';
      body.style('display', hidden ? 'block' : 'none');
      title.text(hidden ? 'Legend ▾' : 'Legend ▸');
    });

    const section = (name: string) => body.append('div').style('margin-top', '4px').style('font-weight', '600').text(name);
    const row = () => body.append('div').style('display', 'flex').style('align-items', 'center').style('gap', '6px');
    const swatch = (r: d3.Selection<HTMLDivElement, unknown, HTMLElement, any>) =>
      r.append('svg').attr('width', 24).attr('height', 12).style('flex-shrink', '0');

    if (nodeRows.length) {
      section('Nodes');
      for (const n of nodeRows) {
        const r = row();
        swatch(r).append('circle').attr('cx', 12).attr('cy', 6).attr('r', n.r - 2).attr('fill', n.fill);
        r.append('span').text(n.label);
      }
    }
    if (edgeRows.length) {
      section('Edge colour: evidence for TF → gene');
      for (const e of edgeRows) {
        const r = row();
        swatch(r).append('line').attr('x1', 2).attr('x2', 22).attr('y1', 6).attr('y2', 6).attr('stroke', e.color).attr('stroke-width', 3);
        r.append('span').text(e.label);
      }
    }
    if (styleRows.length) {
      section('Edge style');
      for (const st of styleRows) {
        const r = row();
        swatch(r).append('line').attr('x1', 2).attr('x2', 22).attr('y1', 6).attr('y2', 6).attr('stroke', '#666')
          .attr('stroke-width', st.width).style('stroke-dasharray', st.dash);
        r.append('span').text(st.label);
      }
    }
  }

  private visualizeGrnGraph(graphData: any, compare: boolean = false, filterMode?: 'prior' | 'extended' | 'full'): void {
    // If filterMode not provided, get it from component state
    if (!filterMode) {
      const filterKey = compare ? 'grnGraphFilterCompare' : 'grnGraphFilter';
      filterMode = this[filterKey];
    }

    // Determine container ID based on filter mode and compare status
    let containerId = '#tf_gene_net_container_' + filterMode;
    if (compare) {
      containerId = '#tf_gene_net_container_' + filterMode + '_compare';
    }

    console.log('[visualizeGrnGraph] Starting visualization');
    console.log('[visualizeGrnGraph] Filter mode:', filterMode);
    console.log('[visualizeGrnGraph] Container ID:', containerId);
    console.log('[visualizeGrnGraph] Compare:', compare);
    console.log('[visualizeGrnGraph] Graph data:', graphData);

    // Check if container exists in DOM
    const containerElement = document.querySelector(containerId);
    console.log('[visualizeGrnGraph] Container element found in DOM:', !!containerElement);
    if (!containerElement) {
      console.error('[visualizeGrnGraph] Container not found in DOM! ID:', containerId);
      return;
    }

    // Clear previous content
    d3.select(containerId).html('');
    console.log('[visualizeGrnGraph] Cleared previous content');

    if (!graphData || !graphData.nodes || !graphData.links || graphData.nodes.length === 0) {
      console.warn('[visualizeGrnGraph] No graph data available for mode:', filterMode);
      d3.select(containerId).append('p').text('No GRN graph data available');
      return;
    }

    console.log('[visualizeGrnGraph] Rendering graph with', graphData.nodes.length, 'nodes and', graphData.links.length, 'links');

    // SVG dimensions
    const width = 1000;
    const height = 600;

    // Create SVG
    const svg = d3
      .select(containerId)
      .append('svg')
      .attr('width', '100%')
      .attr('height', height)
      .style('background-color', '#f8f9fa')
      .style('border', '1px solid #ddd');

    this.drawGrnGraphLegend(containerId, graphData);

    // Add zoom behavior
    const g = svg.append('g');
    const zoom = d3.zoom<SVGSVGElement, any>().on('zoom', (event) => {
      g.attr('transform', event.transform);
    });
    svg.call(zoom);

    // Create map from node id to node object
    const nodeMap = new Map(graphData.nodes.map((node: any) => [node.id, node]));

    // Transform links to use node objects
    const links = graphData.links.map((link: any) => ({
      source: nodeMap.get(link.source),
      target: nodeMap.get(link.target),
      edge_color: link.edge_color || '#999',
      edge_width: link.edge_width || 1,
      edge_dash: link.edge_dash || '0'
    })).filter((link: any) => link.source && link.target);

    // Force simulation
    const simulation = d3
      .forceSimulation(graphData.nodes)
      .force(
        'link',
        d3
          .forceLink(links)
          .id((d: any) => d.id)
          .distance(50)
          .strength(0.4)
      )
      .force('charge', d3.forceManyBody().strength(-500))
      .force('center', d3.forceCenter(width / 2, height / 2))
      .force('collision', d3.forceCollide().radius(30));

    // Draw links
    const link = g
      .append('g')
      .attr('stroke', '#999')
      .attr('stroke-opacity', 0.3)
      .selectAll('line')
      .data(links)
      .enter()
      .append('line')
      .attr('stroke', (d: any) => d.edge_color)
      .attr('stroke-width', (d: any) => d.edge_width)
      .style('stroke-dasharray', (d: any) => d.edge_dash);

    // Draw nodes
    const node = g
      .append('g')
      .attr('stroke', '#fff')
      .attr('stroke-width', 2)
      .selectAll('circle')
      .data(graphData.nodes)
      .enter()
      .append('circle')
      .attr('r', (d: any) => d.type === 'from' ? 8 : 6)
      .attr('fill', (d: any) => d.node_fill || '#999')
      .attr('opacity', 0.9)
      .call(
        d3
          .drag<SVGCircleElement, any>()
          .on('start', (event: any, d: any) => {
            if (!event.active) simulation.alphaTarget(0.3).restart();
            d.fx = d.x;
            d.fy = d.y;
          })
          .on('drag', (event: any, d: any) => {
            d.fx = event.x;
            d.fy = event.y;
          })
          .on('end', (event: any, d: any) => {
            if (!event.active) simulation.alphaTarget(0);
            d.fx = null;
            d.fy = null;
          })
      );

    // Add node labels
    const labels = g
      .append('g')
      .selectAll('text')
      .data(graphData.nodes)
      .enter()
      .append('text')
      .attr('text-anchor', 'middle')
      .attr('dy', '.35em')
      .attr('font-size', (d: any) => d.type === 'from' ? '11px' : '10px')
      .attr('font-weight', (d: any) => d.priorTF ? 'bold' : 'normal')
      .attr('fill', '#333')
      .attr('pointer-events', 'none')
      .text((d: any) => this.geneNodeLabel(d.name));

    // Add tooltips
    node.append('title').text(
      (d: any) => `${this.geneNodeTooltip(d.name)}${d.priorTF ? ' (Prior TF)' : ''}`,
    );

    // Update positions on tick
    simulation.on('tick', () => {
      link
        .attr('x1', (d: any) => d.source.x)
        .attr('y1', (d: any) => d.source.y)
        .attr('x2', (d: any) => d.target.x)
        .attr('y2', (d: any) => d.target.y);

      node
        .attr('cx', (d: any) => d.x)
        .attr('cy', (d: any) => d.y);

      labels
        .attr('x', (d: any) => d.x)
        .attr('y', (d: any) => d.y);
    });
  }

  /**
   * Get image URL for a plot
   */
  public getGrnImageUrl(imageName: string, compare: boolean = false): string {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    if (!dataset) return '';

    // For on-demand runs, use the selected run name
    const selectedRun = compare ? this.selectedOnDemandRunCompare : this.selectedOnDemandRun;
    if (selectedRun) {
      return `${this.sessionService.apiUrl}/api/grn_evaluation/${dataset.id}/${selectedRun}/image/${imageName}`;
    }

    // For pre-computed plots, use the dataset's GRN evaluation name
    const evalName = dataset.grn_evaluation_name || 'GRN_Evaluation';
    // <img src> is loaded by the browser, not HttpClient: needs the base path itself
    return `${this.sessionService.apiUrl}/api/grn_evaluation/${dataset.id}/${evalName}/image/${imageName}`;
  }

  /**
   * Register on-demand run to dataset
   */
  public registerOnDemandGrnRun(compare: boolean = false): void {
    const dataset = compare ? this.selectedDatasetCompare : this.selectedDataset;
    const selectedRun = compare ? this.selectedOnDemandRunCompare : this.selectedOnDemandRun;
    if (!dataset || !selectedRun) return;

    const formData = new FormData();
    formData.append('grn_evaluation_name', selectedRun);

    this.http.post(
      `/api/grn_evaluation/${dataset.id}/register_on_demand`,
      formData
    ).subscribe({
      next: () => {
        alert(`GRN run '${selectedRun}' registered successfully`);
      },
      error: (err) => {
        alert('Failed to register: ' + (err?.error?.detail || err.message));
      }
    });
  }

  /**
   * Tab <-> colour rules: a tab the USER clicks may set the map colouring (data tabs: Gene Expression, TF
   * Activity, ...; Cluster Information asks for a categorical one). A tab change the CODE causes (a jump
   * after a table "Show", a cell click, "Compare on Spatial Map", ...) never touches the colouring: the
   * caller has just chosen the view it wants. The jump primitive stamps this; onTabChange reads it.
   */
  private programmaticTabJumpUntil = 0;
  private get isProgrammaticTabChange(): boolean {
    return Date.now() < this.programmaticTabJumpUntil;
  }

  /** The exact features the last Spatial Correlation sync pinned for the drawer, per side (see fetchAndUpdate). */
  /** View each side was switched to by the last Spatial Correlation sync (chromvar / pathway / generic feature). */
  private spatialSyncViews: { main?: string; compare?: string } = {};
  private spatialSyncPins: { main?: { id: string; name: string }; compare?: { id: string; name: string } } = {};

  /** Motif id -> TF / JASPAR family / class, from the ChromVAR table of the side's metadata (memoized: it is an
   * @Input() of the diff-motif panel, see memo()). */
  public motifInfo(compare: boolean = false): { [motifId: string]: { TF?: string; JASPAR_family?: string; JASPAR_class?: string } } | null {
    const table = (compare ? this.metaCompare : this.meta)?.['chromvar_moranI'];
    return this.memo(`motifInfo:${compare}`, [table], () => {
      if (!table || typeof table !== 'object' || !table['motif_id']) return null;
      const out: { [motifId: string]: { TF?: string; JASPAR_family?: string; JASPAR_class?: string } } = {};
      for (const row of Object.keys(table['motif_id'])) {
        out[String(table['motif_id'][row])] = {
          TF: table['TF']?.[row],
          JASPAR_family: table['JASPAR_family']?.[row],
          JASPAR_class: table['JASPAR_class']?.[row],
        };
      }
      return out;
    });
  }

  /** A Spatial Correlation feature stored in an obsm table that the map has no dedicated view for. */
  private isGenericObsmFeature(feat: any): boolean {
    return !!feat?.obsm_key && !!feat?.column
      && !['tf_activity', 'chromvar', 'pathway', 'gene_expression', 'obs_metadata', 'obs'].includes(feat.category);
  }

  public mapSpatialFeatureToViewProp(feat: { category: string; id: string; name: string }): string {
    if (!feat) return 'leiden';
    if (feat.category === 'tf_activity') return 'tf_activity';
    if (feat.category === 'chromvar') return 'chromvar_total_sum';
    if (feat.category === 'gene_expression') return 'gene_expression';
    if (feat.category === 'pathway') return 'pathway_activity';
    if (this.isGenericObsmFeature(feat)) return 'spatial_feature';
    if (feat.category === 'obs_metadata' || feat.category === 'obs') {
      const parts = feat.id.split('::');
      const prop = parts[1] || parts[0] || 'leiden';
      const allProps = (this.groupedProperties || []).flatMap(g => g.value);
      if (allProps.includes(prop) || prop === 'cell_type' || prop === 'leiden') {
        return prop;
      }
      return 'cell_type';
    }
    return 'leiden';
  }

  /** Display label for a gene name/id (symbol for Ensembl ids, the dataset's casing for re-cased
   * lookups -- see GeneSymbolService.label); '' for nothing. */
  public geneLabel(gene: string | null | undefined): string {
    return gene ? this.geneSymbolService.label(gene) : '';
  }

  /** Table row a score view shows when nothing was loaded yet: the backend paints the FIRST column of the
   * obsm table (pathway_activity / tf_activity), which is the first entry of the table's meta list. */
  private defaultItemForView(view: string, isCompare: boolean): string | null {
    const m = isCompare ? this.metaCompare : this.meta;
    // Gene Expression before any gene was picked: the map shows the dataset's default gene (it is stored in the cells).
    if (view === 'gene_expression') return (m?.['default_gene_expression_gene'] as string | undefined) || null;
    const list = view === 'pathway_activity' ? m?.['pathway_names'] : view === 'tf_activity' ? m?.['tf_names'] : null;
    return Array.isArray(list) && list.length ? String(list[0]) : null;
  }

  /** The table row (pathway, TF, motif, ...) one side's map currently shows for a view: last loaded, else the default. */
  public shownItemForView(view: string | null | undefined, isCompare: boolean): string | null {
    if (!view) return null;
    const loaded = (isCompare ? this.loadedItemByViewCompare : this.loadedItemByView)[view];
    return loaded || this.defaultItemForView(view, isCompare);
  }

  /** Bound to the regulatory tables panel's [shownItemMap] ("Selected index" readout); memoised for a stable reference. */
  public getShownItemMap(isCompare: boolean): { [view: string]: string | null } {
    const loaded = isCompare ? this.loadedItemByViewCompare : this.loadedItemByView;
    const pathway = this.shownItemForView('pathway_activity', isCompare);
    const tf = this.shownItemForView('tf_activity', isCompare);
    return this.memo(`shownItems:${isCompare}`, [JSON.stringify(loaded), pathway, tf], () => ({
      ...loaded, pathway_activity: pathway, tf_activity: tf,
    }));
  }

  /** Gene shown on one map's Gene Expression view (selection, else last loaded, else dataset default). */
  public shownGeneLabel(isCompare: boolean): string {
    const m = isCompare ? this.metaCompare : this.meta;
    const gene = (isCompare ? this.selectedGeneExpressionCompare : this.selectedGeneExpressionMain)
      || (isCompare ? this.loadedItemByViewCompare : this.loadedItemByView)['gene_expression']
      || (m?.['default_gene_expression_gene'] as string | undefined);
    return this.geneLabel(gene);
  }

  /** Bound to an @Input() of the correlation drawer: same id/name -> the same object (see memo()). */
  public getActiveFeatureId(isCompare: boolean): { id: string; name: string } {
    const feature = this.computeActiveFeatureId(isCompare);
    return this.memo(`activeFeature:${isCompare}`, [feature.id, feature.name], () => feature);
  }

  private computeActiveFeatureId(isCompare: boolean): { id: string; name: string } {
    const lastFeat = isCompare ? this.lastActiveFeatureCompare : this.lastActiveFeatureMain;
    if (lastFeat && lastFeat.id) {
      return lastFeat;
    }

    const view = isCompare ? this.selectedCompareView : this.selectedView;
    // The gene shown on the map: the explicit table selection, else the row that was last loaded
    // into the map for this side (a tab opening loads a gene without emitting a selection), else the
    // dataset's default gene. Without it the id degraded to `obs::gene_expression` -> backend error
    // "Column 'gene_expression' does not exist in the cell metadata (obs)".
    const sideMeta = isCompare ? this.metaCompare : this.meta;
    const loadedItems = isCompare ? this.loadedItemByViewCompare : this.loadedItemByView;
    const loadedCols = isCompare ? this.loadedColumnByViewCompare : this.loadedColumnByView;
    const gene = (isCompare ? this.selectedGeneExpressionCompare : this.selectedGeneExpressionMain)
      || loadedItems['gene_expression']
      || (view === 'gene_expression' ? (sideMeta?.['default_gene_expression_gene'] as string | undefined) : null)
      || null;
    const genie3Tf = isCompare ? this.selectedGeneSetGenie3Compare : this.selectedGeneSetGenie3;
    const spongeTf = isCompare ? this.selectedGeneSetSpongeCompare : this.selectedGeneSetSponge;
    const tf = genie3Tf || spongeTf;

    if (view === 'gene_expression' && gene) {
      return { id: `gene_expression::${gene}`, name: `Gene: ${this.geneSymbolService.label(gene)}` };
    }
    if ((view === 'tf_activity' || view === 'aucell_genie3' || view === 'aucell_sponge' || view === 'regulatory_scores') && tf) {
      return { id: `tf_activity::${tf}`, name: `TF: ${tf}` };
    }
    // Pathway / ChromVAR / other obsm-backed views: name the exact table row on the map (a
    // pathway, a motif, ...) instead of the view, which the backend resolves to a map default.
    const shownItem = view && view !== 'gene_expression' ? this.shownItemForView(view, isCompare) : null;
    const shownCol = view
      ? (loadedCols[view] || (view === 'pathway_activity' ? 'pathway_activity_score_mlm' : view === 'tf_activity' ? 'tf_activity_score_ulm' : null))
      : null;
    if (view && shownItem && shownCol && shownCol !== 'gene_expression') {
      return { id: `obsm::${shownCol}::${shownItem}`, name: String(shownItem) };
    }
    if (view && view !== 'leiden' && view !== 'cell_type') {
      return { id: `obs::${view}`, name: `View: ${view.replace(/_/g, ' ').toUpperCase()}` };
    }
    return { id: `obs::${view || 'leiden'}`, name: `Cluster: ${(view || 'leiden').toUpperCase()}` };
  }

  public onSyncSpatialCompare(event: { featA: any; featB: any }, isCompare: boolean = false): void {
    const wasCompareModeOff = !this.compareMode;
    if (wasCompareModeOff) {
      this.onCompareMode();
    }

    const applySync = () => this.applySpatialCompareSync(event, isCompare);
    if (wasCompareModeOff) {
      // onCompareMode() just re-emitted the main dataset into the compare stream, which triggers
      // a full async reload of the compare geojson/meta (even though it's the same dataset) --
      // and once THAT finishes, it resets selectedCompareView/selectedGeneSet*Compare back to
      // their fresh-load defaults (cell_type / first gene set). A fixed short delay here used to
      // race that reload and lose: applySync would run first, then the reload's own default-
      // setting would silently clobber it a moment later, which is why the compare map fell back
      // to Cell Information/cell_type. Wait for the reload to actually finish instead of guessing
      // a delay.
      this.waitForCompareDataReady(applySync);
    } else {
      setTimeout(applySync, 50);
    }
  }

  /** See onSyncSpatialCompare's call site comment for why this needs to wait rather than use a
   * fixed delay. Edge-triggered (waits for a true->false transition, not just "currently false")
   * because isLoadingCompare doesn't flip to true until reloadComparisonView's own 50ms delay
   * elapses, so checking it immediately after triggering the reload would false-positive as
   * "already done". Times out after ~7.5s as a safety net rather than waiting forever. */
  private waitForCompareDataReady(cb: () => void, seenLoading: boolean = false, attempt: number = 0): void {
    const maxAttempts = 150;
    const isLoadingNow = this.isLoadingCompare;
    if ((seenLoading && !isLoadingNow) || attempt >= maxAttempts) {
      cb();
      return;
    }
    setTimeout(() => this.waitForCompareDataReady(cb, seenLoading || isLoadingNow, attempt + 1), 50);
  }

  private applySpatialCompareSync(event: { featA: any; featB: any }, isCompare: boolean): void {

    // chromvar / pathway features name one table row (a motif / a pathway). Setting only the view
    // left the map on the previously selected row (or the chromvar total) -> "wrong score". Their
    // exact item is loaded below, after the view switch.
    const itemLoads: { action: string; item: string; view: string; compare: boolean }[] = [];
    const setFeatureProps = (feat: any, isCompareTarget: boolean) => {
      if (!feat) return;
      if (feat.category === 'chromvar' || feat.category === 'pathway') {
        const item = String(feat.id ?? '').split('::').slice(1).join('::');
        if (item) {
          itemLoads.push(feat.category === 'chromvar'
            ? { action: 'chromvar_spot_scores', item, view: 'chromvar_total_sum', compare: isCompareTarget }
            : { action: 'pathway_activity_score_mlm', item, view: 'pathway_activity', compare: isCompareTarget });
        }
      } else if (this.isGenericObsmFeature(feat)) {
        itemLoads.push({ action: feat.obsm_key, item: feat.column, view: 'spatial_feature', compare: isCompareTarget });
      }
      const cat = feat.category;
      const sym = feat.symbol || (feat.id ? feat.id.split('::')[1] : null);

      if (cat === 'gene_expression' && sym) {
        if (isCompareTarget) {
          this.selectedGeneExpressionCompare = sym;
          this.selectedCompareView = 'gene_expression';
        } else {
          this.selectedGeneExpressionMain = sym;
          this.selectedView = 'gene_expression';
        }
      } else if (cat === 'tf_activity' && sym) {
        // The target side's gene-set list may spell the TF differently (`Sox2` vs `sox2`): pick
        // its own entry (exact match first) so the select and the network lookups find it.
        const tf = matchGeneName(sym, isCompareTarget ? this.genie3ElementsCompare : this.genie3Elements) ?? sym;
        if (isCompareTarget) {
          this.selectedGeneSetGenie3Compare = tf;
          this.selectedCompareView = 'tf_activity';
        } else {
          this.selectedGeneSetGenie3 = tf;
          this.selectedView = 'tf_activity';
        }
      } else {
        const prop = this.mapSpatialFeatureToViewProp(feat);
        if (isCompareTarget) {
          this.selectedCompareView = prop;
        } else {
          this.selectedView = prop;
        }
      }
    };

    setFeatureProps(event.featA, isCompare);
    setFeatureProps(event.featB, !isCompare);

    // Pin the exact chosen features BEFORE opening the drawer/detectChanges below: the drawer's
    // featureA/featureB inputs read this pin first (see getActiveFeatureId), falling back to a
    // generic derivation from selectedView otherwise -- a derivation that can't losslessly
    // reconstruct e.g. a chromvar/pathway feature id. Pinning here, before the drawer ever renders,
    // means its very first fetch already uses the right id instead of a wrong generic guess for one
    // render cycle (which used to happen when this was pinned only after onColorbyPropertyChange
    // ran, further down).
    this.spatialSyncPins = {};
    this.spatialSyncViews = {};
    for (const l of itemLoads) this.spatialSyncViews[l.compare ? 'compare' : 'main'] = l.view;
    if (event.featA) {
      const target = isCompare ? 'lastActiveFeatureCompare' : 'lastActiveFeatureMain';
      this[target] = { id: event.featA.id, name: event.featA.name };
      this.spatialSyncPins[isCompare ? 'compare' : 'main'] = { id: event.featA.id, name: event.featA.name };
    }
    if (event.featB) {
      const target = isCompare ? 'lastActiveFeatureMain' : 'lastActiveFeatureCompare';
      this[target] = { id: event.featB.id, name: event.featB.name };
      this.spatialSyncPins[isCompare ? 'main' : 'compare'] = { id: event.featB.id, name: event.featB.name };
    }

    // Open drawer AFTER features are set so the first API call uses the correct feature IDs.
    // If opened before setFeatureProps, getActiveFeatureId() still returns the previous view
    // (e.g. leiden) which the backend returns as 0 correlation for categorical data.
    this.isLiveDrawerOpen = true;
    this.cdr.detectChanges();

    // skipTabJump=false: jump both sidebars to whichever tab matches the newly-selected
    // attribute (e.g. Further Attributes for a plain obs column) instead of staying on Spatial
    // Correlation -- the user wants to land on the tab/table that actually explains the value
    // they just picked, not stay on the picker they came from. preserveFeaturePin=true: these two
    // calls must not clear the pin just set above (see onColorbyPropertyChange's own comment).
    setTimeout(() => {
      this.onColorbyPropertyChange(false, /* skipTabJump */ false, /* preserveFeaturePin */ true);
      this.onColorbyPropertyChange(true, /* skipTabJump */ false, /* preserveFeaturePin */ true);
      for (const l of itemLoads) {
        (l.compare ? this.selectedItemByViewCompare : this.selectedItemByView)[l.view] = l.item;
        // setPin=false: the drawer pin set above (exact feature id) must stay.
        const load = () => this.fetchAndUpdate(l.action, l.item, l.compare, l.view, false);
        if (l.view === 'spatial_feature') {
          // Not the first thing on the compare side: the tab jump above resets the view and starts its own
          // obsm fetch, whose request token would supersede this one (the result would be dropped).
          setTimeout(load, 800);
        } else {
          load();
        }
      }
    }, 50);
  }

  /** Recolors the real MAIN hexagon map with the 2D bivariate blend. Also works in compare mode
   * (then only the main map changes, the compare map keeps its own property; cleaned up when the
   * drawer closes or compare mode ends). The Live Correlation drawer has its own mini-map. */
  public onApplyBivariateColor(event: { featA: any; featB: any; enabled?: boolean }): void {
    // Compare mode too: same behaviour as the drawer's 'Show on main map' (main map only, compare map
    // untouched, restored when compare mode / the drawer closes).
    if (event.enabled === false) {
      this.restoreMainFromBivariate();
      return;
    }

    const dataset = this.selectedDataset;
    if (!dataset) return;

    // Only capture on the initial on-toggle -- if the pair is changed while bivariate coloring
    // is already active, selectedView is already 'bivariate_overlay' and must not clobber the
    // real property saved from before bivariate was first turned on.
    if (this.selectedView !== 'bivariate_overlay') {
      this.preBivariateSelectedView = this.selectedView;
    }

    this.bivariateFromDrawer = this.compareMode;
    if (this.compareMode) this.lastActiveFeatureMain = { id: event.featA.id, name: event.featA.name };
    const url = `/api/datasets/${encodeURIComponent(dataset.id)}/spatial_correlation_pair?feature_id_a=${encodeURIComponent(event.featA.id)}&feature_id_b=${encodeURIComponent(event.featB.id)}`;

    this.http.get<any>(url, { withCredentials: true }).subscribe({
      next: (res) => {
        this.bivariateEvent = event;
        this.bivariateRes = res;
        this.bivariateRanks = null;
        this.paintBivariate();
      },
      error: (err) => console.error('Failed to fetch bivariate colors:', err)
    });
  }

  /** Leaves the bivariate overlay on the main map and restores the colour-by it replaced. */
  private restoreMainFromBivariate(): void {
    this.bivariateFromDrawer = false;
    this.mainView?.setBivariateFill(null);
    this.selectedView = this.preBivariateSelectedView ?? 'cell_type';
    this.preBivariateSelectedView = null;
    this.onColorbyPropertyChange(false, true);
  }

  /** True while the main-map bivariate overlay was started from the Live Correlation drawer
   * ("Show on main map", works in compare mode); cleaned up when the drawer closes or compare ends. */
  public bivariateFromDrawer = false;

  /** Live Correlation drawer "Show on main map": same overlay as the Spatial Correlation tab's
   * "2D Bivariate Map Color", but allowed in compare mode (the drawer only exists there). Only the
   * MAIN map is recoloured, the compare map is left alone. The pair may be cross-dataset, so the
   * drawer hands over its already-loaded spatial_correlation_pair response instead of refetching. */
  public onShowOnMainMap(event: { featA: any; featB: any; enabled: boolean; res?: any }): void {
    if (!event.enabled) {
      if (this.selectedView === 'bivariate_overlay') this.restoreMainFromBivariate();
      this.bivariateFromDrawer = false;
      return;
    }
    if (!event.res?.bivariate_coords) return;
    if (this.selectedView !== 'bivariate_overlay') {
      this.preBivariateSelectedView = this.selectedView;
    }
    // Pin the main feature so the drawer keeps its pair while selectedView is the synthetic overlay.
    this.lastActiveFeatureMain = { id: event.featA.id, name: event.featA.name };
    this.bivariateFromDrawer = true;
    this.bivariateEvent = { featA: event.featA, featB: event.featB };
    this.bivariateRes = event.res;
    this.bivariateRanks = null;
    this.paintBivariate();
    this.cdr.detectChanges();
  }

  /** Bivariate colour scale: 'linear' = min-max per feature (default), 'rank' = per-spot percentile. */
  public bivariateScale: 'linear' | 'rank' = 'linear';
  private bivariateEvent: { featA: any; featB: any } | null = null;
  private bivariateRes: any = null;
  /** Percentiles (0..1) of x and y, cached per fetched response (res.bivariate_coords arrays). */
  private bivariateRanks: { x: Float64Array; y: Float64Array } | null = null;

  public readonly bivariateScaleInfo =
    'Linear: each feature is scaled min-max to 0..1, so a few extreme spots can compress everyone else into one colour. ' +
    'Rank: each spot is coloured by its percentile (0..1) of that feature among all spots (ties share the average rank), ' +
    'which makes the two features comparable regardless of their distribution. ' +
    'Whether the two distributions actually match is what a QQ plot shows; the colouring does not test that.';

  public setBivariateScale(scale: 'linear' | 'rank'): void {
    if (scale === this.bivariateScale) return;
    this.bivariateScale = scale;
    if (this.selectedView === 'bivariate_overlay') this.paintBivariate();
  }

  /** Percentile of each value (average rank for ties) scaled to 0..1. */
  private percentiles(vals: number[]): Float64Array {
    const n = vals.length;
    const idx = new Uint32Array(n);
    for (let i = 0; i < n; i++) idx[i] = i;
    idx.sort((i, j) => vals[i] - vals[j]);
    const out = new Float64Array(n);
    let i = 0;
    while (i < n) {
      let j = i;
      while (j + 1 < n && vals[idx[j + 1]] === vals[idx[i]]) j++;
      const r = n > 1 ? ((i + j) / 2) / (n - 1) : 0.5;
      for (let k = i; k <= j; k++) out[idx[k]] = r;
      i = j + 1;
    }
    return out;
  }

  private paintBivariate(): void {
    const event = this.bivariateEvent;
    const res = this.bivariateRes;
    if (!event || !res) return;
    {
      {
        const rank = this.bivariateScale === 'rank';
        const coords = res.bivariate_coords;
        const allX: number[] = coords?.x || [];
        const allY: number[] = coords?.y || [];
        if (allX.length === 0 || allY.length === 0) return;
        if (rank && !this.bivariateRanks) {
          this.bivariateRanks = { x: this.percentiles(allX), y: this.percentiles(allY) };
        }
        const px = rank ? this.bivariateRanks!.x : null;
        const py = rank ? this.bivariateRanks!.y : null;
        const pointsMap = new Map<string, { x: number; y: number }>();
        if (coords?.cell_ids) {
          for (let i = 0; i < coords.cell_ids.length; i++) {
            pointsMap.set(String(coords.cell_ids[i]),
              rank ? { x: px![i], y: py![i] } : { x: allX[i], y: allY[i] });
          }
        }

        // d3.extent rather than Math.min(...all): spreading every cell as call arguments throws
        // once the cell count exceeds the engine's argument limit. Ranks are already 0..1.
        const [minX, maxX] = rank ? [0, 1] : d3.extent(allX) as [number, number];
        const [minY, maxY] = rank ? [0, 1] : d3.extent(allY) as [number, number];

        this.mainView?.resetClusterExtension();
        this.mainView?.setCurrentView('bivariate_overlay', false);
        this.selectedCluster = null;
        this.selectedView = 'bivariate_overlay';
        this.mainLegendInfo = {
          title: `Bivariate: ${event.featA.name} vs ${event.featB.name}`,
          type: 'bivariate',
          bivariateInfo: {
            labelA: rank ? `${event.featA.name} (percentile)` : event.featA.name,
            labelB: rank ? `${event.featB.name} (percentile)` : event.featB.name,
            colorA: '#0284c7',
            colorB: '#c026d3'
          }
        };

        // Same blend as the legend canvas and the drawer's mini-map: green = both low, white = both high.
        const fillOf = (d: any): string => {
          const cellId = String(d?.properties?.barcode || d?.properties?.['cell_id'] || d?.properties?.['id'] || d?.id || '');
          const pt = pointsMap.get(cellId);
          if (!pt) return '#ccc';
          const u = maxX > minX ? (pt.x - minX) / (maxX - minX) : 0.5;
          const v = maxY > minY ? (pt.y - minY) / (maxY - minY) : 0.5;
          const r = Math.round(255 * v);
          const g = Math.round(255 * Math.max(0, 1 - Math.abs(u - v)));
          const b = Math.round(255 * u);
          return `rgb(${r},${g},${b})`;
        };
        // Registered with the view so later redraws (and the Xenium magnifier) keep the overlay.
        this.mainView?.setBivariateFill(fillOf);
        this.mainView?.setFillAccessor(fillOf);

        const sel = this.mainView?.g ? this.mainView.g.selectAll('path') : d3.select('#hexbin').selectAll('path');
        // attr (not style): inline stroke styles would override the selection frame set via attributes.
        sel.interrupt()
          .style('stroke', null)
          .style('stroke-width', null)
          .attr('stroke', 'transparent')
          .attr('stroke-width', '1px')
          .attr('fill', fillOf)
          .style('opacity', 0.85);
      }
    }
  }

  /** A scatterplot point is hovered (null = left): show the selection frame on that cell of the map. */
  public onSpatialCellHovered(cellId: string | null, isCompare: boolean = false): void {
    (isCompare ? this.compareView : this.mainView)?.previewCell(cellId);
  }

  public onSpatialCellSelected(cellId: string, isCompare: boolean = false): void {
    const featList = this.allMapCells(isCompare);
    const targetCell = (featList || []).find((f: any) => {
      const props = f?.properties;
      return (
        String(f?.id) === String(cellId) ||
        String(props?.['cell_id']) === String(cellId) ||
        String(props?.['id']) === String(cellId) ||
        String(props?.barcode) === String(cellId)
      );
    });
    if (targetCell) {
      this.displayCellDetails(targetCell, isCompare);
      // The frame itself is drawn by the map (HexagonViewComponent.updateSelectionHighlight) from selectedCell.
      // Do NOT write inline stroke styles here: they beat the stroke attributes it sets and, once written,
      // no frame is ever drawn again (neither for this cell nor for any later click on the map).
    }
  }
}



// CellGeometry/CellProperties/CellFeature/PropertyGroup/PropertyGroupItem moved to
// hexagon-view/cell-feature.types.ts (imported at the top of this file) so
// HexagonViewComponent can use the same types without a circular import back to this file.

interface GeoJsonData {
  type: 'FeatureCollection';
  features: CellFeature[];
  meta?: { [key: string]: any };
}

interface genie3RegGraphConnection {
  source: string;
  target: string;
  weight: number;
}

interface spongeRegGraphConnection {
  source: string;
  target: string;
  p_adjusted: number;
}

interface TableData {
  [columnHeader: string]: { [rowHeader: string]: string | number };
}

interface GeneStatsResponse {
  gene: string;
  /** The name the backend resolved `gene` to (case-insensitive lookup); absent on older backends. */
  canonical_gene?: string;
  dataset_ids: string[];
  global_min: number;
  global_max: number;
  per_dataset: { [datasetId: string]: { min: number; max: number } };
  missing_in: string[];
}

interface tfGraphData {
  nodes: { id: string; name: string }[];
  links: { source: string; target: string; weight: number }[];
}

