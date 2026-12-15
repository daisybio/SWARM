import { CellFeature } from './cell-feature.types';

/**
 * Spot shape drawn on the map. The backend's GeoJSON carries either hexagon polygons with an
 * arbitrary baked-in radius (Visium) or bare points (Xenium cells, which d3.geoPath drew as a
 * fixed 4.5 px circle regardless of the real cell size). Both are re-derived here from each
 * spot's center and the dataset's measured spacing, so every technology gets a sensible size.
 *
 * Geometry per layout (pitch p = median nearest-neighbour distance, data units):
 *  - Hexagonal lattice (Visium / ST-like; detected by d6/d1 ~ 1): Visium spots are 55 um
 *    circles on a 100 um center-to-center lattice, so circle radius = 0.275 p (real size).
 *    Hexagons tile the lattice at circumradius p/sqrt(3); drawn at HEX_FILL of that so a gap
 *    shows, rotated to the lattice orientation.
 *  - Square / rectangular lattice (binned grids: Visium HD and Stereo-seq bins, DBiT-seq pixels,
 *    original ST arrays, and the pipeline's own Xenium/MERFISH gridding, whose n x n grid over the
 *    tissue's bounding box has rectangular bins when the tissue is not square). Detected by the
 *    four nearest neighbours lying on two perpendicular axes; the two pitches px, py are measured
 *    separately. Tiles are rectangles px x py drawn at SQUARE_FILL; circle radius = 0.45 min(px, py).
 *  - Irregular single cells (Xenium / MERFISH): circle radius from obs cell_area (area-equivalent
 *    disc, i.e. the real cell size), else 0.5 d1. There is no lattice to tile, so the tile option
 *    is a binned heatmap instead (see heatmap-bins.ts): a regular hexagon grid over the tissue,
 *    each bin coloured by the aggregate of the cells inside it; zoomed in it gives way to the cells.
 */
/** The user's choice: circles, or the tile that fits the layout (hexagon / square / heatmap). */
export type SpotShape = 'circle' | 'tile';
/** What is actually drawn for one spot. 'heatmap' draws the cells as circles under the bin layer. */
export type DrawnShape = 'circle' | 'hexagon' | 'square' | 'heatmap';
export type SpotLayoutKind = 'hex-lattice' | 'square-lattice' | 'cells';

export interface SpotLayout {
  kind: SpotLayoutKind;
  /** Median nearest-neighbour distance (data units). */
  pitch: number;
  /** Square lattice: pitch along the grid's own x / y axis (equal for square bins). Else = pitch. */
  pitchX: number;
  pitchY: number;
  /** Square lattice: angle (rad) of the grid's x axis, modulo 90 deg. Else 0. */
  gridAngle: number;
  /** Median distance to the 6th neighbour (data units). */
  d6: number;
  /** Lattice orientation: angle (rad) of the nearest-neighbour direction, modulo 60 deg. */
  latticeAngle: number;
  /** Median area-equivalent cell radius from `cell_area`, if usable (cells only). */
  medianCellRadius: number | null;
  /** Data units per micron of the original coordinates (the geojson coordinates are scaled by this; cell_area is in um^2). */
  coordScale: number;
}

/** Fraction of the touching size hexagons are drawn at (1 = no gap). */
const HEX_FILL = 0.86;
/** Same for square / rectangular bins (they touch on the real grid; a thin gap keeps them readable). */
const SQUARE_FILL = 0.92;

/** The shape drawn for the user's choice on this layout: hexagons on a hexagonal lattice, rectangles on a square one,
 * and a binned heatmap for single cells (a per-cell hexagon has nothing to do with the cell's real shape). */
export function drawnShape(shape: SpotShape | string, kind: SpotLayoutKind): DrawnShape {
  if (shape === 'circle') return 'circle';
  return kind === 'hex-lattice' ? 'hexagon' : kind === 'square-lattice' ? 'square' : 'heatmap';
}
/** Smallest drawn radius at the fitted (unzoomed) view, in screen px, so tiny cells stay visible. */
export const MIN_SCREEN_RADIUS = 0.8;

const layoutCache = new WeakMap<CellFeature[], SpotLayout>();

/** Spot center in data coordinates (properties.centroid, else the geometry). Cached per feature. */
export function spotCenter(f: CellFeature): [number, number] | null {
  const p = f.properties as any;
  if (p.__center !== undefined) return p.__center;
  let c: [number, number] | null = null;
  const pc = p.centroid;
  if (Array.isArray(pc) && pc.length >= 2 && Number.isFinite(+pc[0]) && Number.isFinite(+pc[1])) {
    c = [+pc[0], +pc[1]];
  } else {
    const g = f.geometry as any;
    if (g?.type === 'Point' && Array.isArray(g.coordinates)) {
      c = [+g.coordinates[0], +g.coordinates[1]];
    } else if (g?.type === 'Polygon' && Array.isArray(g.coordinates?.[0])) {
      const ring: number[][] = g.coordinates[0];
      const n = ring.length > 1 && ring[0][0] === ring[ring.length - 1][0] && ring[0][1] === ring[ring.length - 1][1]
        ? ring.length - 1 : ring.length;
      if (n > 0) {
        let sx = 0, sy = 0;
        for (let i = 0; i < n; i++) { sx += ring[i][0]; sy += ring[i][1]; }
        c = [sx / n, sy / n];
      }
    }
  }
  Object.defineProperty(p, '__center', { value: c, enumerable: false, writable: true, configurable: true });
  return c;
}

function median(a: number[]): number {
  if (!a.length) return NaN;
  const s = [...a].sort((x, y) => x - y);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
}

/**
 * Measures the layout of a dataset from (a sample of) its spot centers with a uniform bucket
 * grid -- O(n) to build, a few thousand k-NN queries -- and caches it per features array.
 */
export function measureSpotLayout(features: CellFeature[], coordScale = 1): SpotLayout {
  const cached = layoutCache.get(features);
  if (cached) return cached;

  const pts: [number, number][] = [];
  for (const f of features) {
    const c = spotCenter(f);
    if (c && Number.isFinite(c[0]) && Number.isFinite(c[1])) pts.push(c);
  }
  const fallback: SpotLayout = { kind: 'cells', pitch: 1, pitchX: 1, pitchY: 1, gridAngle: 0, d6: 2, latticeAngle: 0, medianCellRadius: null, coordScale };
  if (pts.length < 8) {
    layoutCache.set(features, fallback);
    return fallback;
  }

  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
  for (const [x, y] of pts) {
    if (x < minX) minX = x; if (x > maxX) maxX = x;
    if (y < minY) minY = y; if (y > maxY) maxY = y;
  }
  const w = Math.max(maxX - minX, 1e-9);
  const h = Math.max(maxY - minY, 1e-9);
  // ~2 points per bucket on average.
  const bucket = Math.max(Math.sqrt((w * h) / pts.length) * 1.4, 1e-9);
  const nx = Math.max(1, Math.ceil(w / bucket) + 1);
  const ny = Math.max(1, Math.ceil(h / bucket) + 1);
  const grid = new Map<number, number[]>();
  pts.forEach(([x, y], i) => {
    const key = Math.floor((y - minY) / bucket) * nx + Math.floor((x - minX) / bucket);
    let arr = grid.get(key);
    if (!arr) grid.set(key, (arr = []));
    arr.push(i);
  });

  const sampleN = Math.min(2000, pts.length);
  const step = pts.length / sampleN;
  const d1s: number[] = [];
  const d6s: number[] = [];
  const ratios: number[] = [];
  let sumCos = 0, sumSin = 0;
  let sumCos4 = 0, sumSin4 = 0;
  /** Offsets to the four nearest neighbours of each sampled spot (square-lattice test). */
  const near4: [number, number][][] = [];
  for (let s = 0; s < sampleN; s++) {
    const i = Math.floor(s * step);
    const [x, y] = pts[i];
    const bx = Math.floor((x - minX) / bucket);
    const by = Math.floor((y - minY) / bucket);
    // Grow the search ring until 6 neighbours are found inside a radius that is certainly covered.
    for (let r = 2; r <= 8; r++) {
      const cand: { d: number; dx: number; dy: number }[] = [];
      for (let yy = Math.max(0, by - r); yy <= Math.min(ny - 1, by + r); yy++) {
        for (let xx = Math.max(0, bx - r); xx <= Math.min(nx - 1, bx + r); xx++) {
          const arr = grid.get(yy * nx + xx);
          if (!arr) continue;
          for (const j of arr) {
            if (j === i) continue;
            const dx = pts[j][0] - x, dy = pts[j][1] - y;
            const d = Math.hypot(dx, dy);
            if (d > 0) cand.push({ d, dx, dy });
          }
        }
      }
      cand.sort((a, b) => a.d - b.d);
      if (cand.length >= 6 && cand[5].d <= r * bucket) {
        d1s.push(cand[0].d);
        d6s.push(cand[5].d);
        ratios.push(cand[5].d / cand[0].d);
        // Lattice direction: average 6*theta so the six neighbour directions agree.
        const th = Math.atan2(cand[0].dy, cand[0].dx);
        sumCos += Math.cos(6 * th);
        sumSin += Math.sin(6 * th);
        sumCos4 += Math.cos(4 * th);
        sumSin4 += Math.sin(4 * th);
        near4.push(cand.slice(0, 4).map((c) => [c.dx, c.dy] as [number, number]));
        break;
      }
    }
  }

  const pitch = median(d1s);
  const d6 = median(d6s);
  const ratio = median(ratios);
  if (!Number.isFinite(pitch) || pitch <= 0) {
    layoutCache.set(features, fallback);
    return fallback;
  }
  const latticeAngle = Math.atan2(sumSin, sumCos) / 6;
  let kind: SpotLayoutKind = 'cells';
  let pitchX = pitch, pitchY = pitch, gridAngle = 0;
  if (ratio < 1.08) {
    kind = 'hex-lattice';
  } else {
    // Square / rectangular lattice: the four nearest neighbours of (nearly) every spot lie on the grid's two axes. Holds for
    // any aspect ratio of the bins (d6/d1 is sqrt(2) only for square ones), and practically never for irregular cells.
    const angle = Math.atan2(sumSin4, sumCos4) / 4;
    const ca = Math.cos(-angle), sa = Math.sin(-angle);
    const xs: number[] = [], ys: number[] = [];
    // Share of neighbour offsets lying on an axis. Empty bins are dropped from binned data, which pulls a diagonal into a
    // spot's four nearest now and then, so this is scored per offset rather than per spot (lattice with 30% of bins missing: ~70%; random cells: ~15%).
    let aligned = 0, total = 0;
    for (const offs of near4) {
      let bx = Infinity, by = Infinity;
      for (const [dx, dy] of offs) {
        const rx = Math.abs(dx * ca - dy * sa), ry = Math.abs(dx * sa + dy * ca);
        total++;
        if (Math.min(rx, ry) > 0.12 * Math.hypot(rx, ry)) continue;
        aligned++;
        if (rx > ry) bx = Math.min(bx, rx); else by = Math.min(by, ry);
      }
      if (Number.isFinite(bx)) xs.push(bx);
      if (Number.isFinite(by)) ys.push(by);
    }
    if (total && aligned / total > 0.55) {
      kind = 'square-lattice';
      gridAngle = angle;
      pitchX = xs.length ? median(xs) : pitch;
      pitchY = ys.length ? median(ys) : pitch;
    }
  }

  let medianCellRadius: number | null = null;
  if (kind === 'cells') {
    const radii: number[] = [];
    const cstep = Math.max(1, Math.floor(features.length / 5000));
    for (let i = 0; i < features.length; i += cstep) {
      const a = +(features[i].properties as any)?.cell_area;
      if (Number.isFinite(a) && a > 0) radii.push(Math.sqrt(a / Math.PI) * coordScale);
    }
    const r = median(radii);
    // Only trust cell_area when it is in the same units as the coordinates (cells shouldn't be
    // much larger than the spacing between their centers).
    if (Number.isFinite(r) && r > 0.1 * pitch && r < 3 * pitch) medianCellRadius = r;
  }

  const layout: SpotLayout = { kind, pitch, pitchX, pitchY, gridAngle, d6: Number.isFinite(d6) ? d6 : 2 * pitch, latticeAngle, medianCellRadius, coordScale };
  layoutCache.set(features, layout);
  return layout;
}

/** Circle radius (data units) for one spot. */
function circleRadius(f: CellFeature, layout: SpotLayout): number {
  switch (layout.kind) {
    case 'hex-lattice': return 0.275 * layout.pitch;
    case 'square-lattice': return 0.45 * Math.min(layout.pitchX, layout.pitchY);
    default: {
      if (layout.medianCellRadius !== null) {
        const a = +(f.properties as any)?.cell_area;
        if (Number.isFinite(a) && a > 0) return Math.sqrt(a / Math.PI) * layout.coordScale;
        return layout.medianCellRadius;
      }
      return 0.5 * layout.pitch;
    }
  }
}

/** Hexagon circumradius (data units) and vertex angle offset (rad). */
function hexagonGeometry(layout: SpotLayout): { R: number; angle: number } {
  switch (layout.kind) {
    case 'hex-lattice':
      // Tiling hexagons have a vertex 30 deg off the nearest-neighbour direction.
      return { R: (HEX_FILL * layout.pitch) / Math.sqrt(3), angle: layout.latticeAngle + Math.PI / 6 };
    case 'square-lattice':
      return { R: (0.42 * layout.pitch) / Math.cos(Math.PI / 6), angle: Math.PI / 2 };
    default: {
      // Area per cell = pi*d6^2/7; hexagon area = 1.5*sqrt(3)*R^2.
      const R = Math.sqrt((Math.PI * layout.d6 * layout.d6) / 7 / (1.5 * Math.sqrt(3)));
      return { R: HEX_FILL * R, angle: Math.PI / 2 };
    }
  }
}

/**
 * Returns an SVG path generator for spots of the given shape, in projected (screen-at-fit)
 * coordinates. `project` maps data -> projected coordinates and `k` is its scale (projected
 * units per data unit).
 */
export function makeSpotPathGenerator(
  shape: DrawnShape,
  layout: SpotLayout,
  project: (p: [number, number]) => [number, number] | null,
  k: number,
): (d: CellFeature) => string {
  const minR = MIN_SCREEN_RADIUS;
  const f2 = (v: number) => Math.round(v * 100) / 100;
  if (shape === 'circle' || shape === 'heatmap') {
    return (d: CellFeature) => {
      const c = spotCenter(d);
      if (!c) return '';
      const p = project(c);
      if (!p) return '';
      const r = Math.max(circleRadius(d, layout) * k, minR);
      const x = f2(p[0] - r), y = f2(p[1]), rr = f2(r), dd = f2(2 * r);
      return `M${x},${y}a${rr},${rr} 0 1,0 ${dd},0a${rr},${rr} 0 1,0 ${-dd},0Z`;
    };
  }
  if (shape === 'square') {
    // Rectangle corners, rotated with the grid.
    const hx = Math.max((SQUARE_FILL * layout.pitchX * k) / 2, minR);
    const hy = Math.max((SQUARE_FILL * layout.pitchY * k) / 2, minR);
    const ca = Math.cos(layout.gridAngle), sa = Math.sin(layout.gridAngle);
    const corners: [number, number][] = [[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]]
      .map(([x, y]) => [x * ca - y * sa, x * sa + y * ca] as [number, number]);
    return (d: CellFeature) => {
      const c = spotCenter(d);
      if (!c) return '';
      const p = project(c);
      if (!p) return '';
      let s = `M${f2(p[0] + corners[0][0])},${f2(p[1] + corners[0][1])}`;
      for (let i = 1; i < 4; i++) s += `L${f2(p[0] + corners[i][0])},${f2(p[1] + corners[i][1])}`;
      return s + 'Z';
    };
  }
  const { R, angle } = hexagonGeometry(layout);
  const Rs = Math.max(R * k, minR);
  // Precomputed vertex offsets (projection is a uniform scale + translate, no reflection).
  const offs: [number, number][] = [];
  for (let i = 0; i < 6; i++) {
    offs.push([Rs * Math.cos(angle + (Math.PI / 3) * i), Rs * Math.sin(angle + (Math.PI / 3) * i)]);
  }
  return (d: CellFeature) => {
    const c = spotCenter(d);
    if (!c) return '';
    const p = project(c);
    if (!p) return '';
    let s = `M${f2(p[0] + offs[0][0])},${f2(p[1] + offs[0][1])}`;
    for (let i = 1; i < 6; i++) s += `L${f2(p[0] + offs[i][0])},${f2(p[1] + offs[i][1])}`;
    return s + 'Z';
  };
}

/** Typical spot diameter (data units) for the given shape -- used to scale outline widths. */
export function typicalSpotDiameter(shape: DrawnShape, layout: SpotLayout): number {
  if (shape === 'hexagon') return 2 * hexagonGeometry(layout).R;
  if (shape === 'square') return SQUARE_FILL * Math.min(layout.pitchX, layout.pitchY);
  switch (layout.kind) {
    case 'hex-lattice': return 0.55 * layout.pitch;
    case 'square-lattice': return 0.9 * Math.min(layout.pitchX, layout.pitchY);
    default: return 2 * (layout.medianCellRadius ?? 0.5 * layout.pitch);
  }
}

/** Full-size lattice cell (the Voronoi hexagon of a spot, no gap) path generator for a hexagonal lattice, in projected
 * coordinates: the unit the group outlines are built from, so neighbouring cells of one group share their edges exactly. */
export function makeLatticeCellPathGenerator(
  layout: SpotLayout,
  project: (p: [number, number]) => [number, number] | null,
  k: number,
): (d: CellFeature) => string {
  const f2 = (v: number) => Math.round(v * 100) / 100;
  const R = (layout.pitch * k) / Math.sqrt(3);
  const angle = layout.latticeAngle + Math.PI / 6;
  const offs: [number, number][] = [];
  for (let i = 0; i < 6; i++) offs.push([R * Math.cos(angle + (Math.PI / 3) * i), R * Math.sin(angle + (Math.PI / 3) * i)]);
  return (d: CellFeature) => {
    const c = spotCenter(d);
    if (!c) return '';
    const p = project(c);
    if (!p) return '';
    let s = `M${f2(p[0] + offs[0][0])},${f2(p[1] + offs[0][1])}`;
    for (let i = 1; i < 6; i++) s += `L${f2(p[0] + offs[i][0])},${f2(p[1] + offs[i][1])}`;
    return s + 'Z';
  };
}

/** Half-width of a drawn spot across a cell edge towards its neighbour, in pitch units (hexagon: its apothem; circle: its radius). */
function drawnHalfWidthPitch(shape: DrawnShape): number {
  return shape === 'hexagon' ? HEX_FILL / 2 : 0.275;
}

/**
 * Group-outline geometry for a hexagonal lattice, in projected units (valid at the fitted view; the outline layer sits in
 * the zoomed group, so it scales with the map). The lattice cell boundary lies in the middle of the white space between two
 * neighbouring spots. An unselected outline fills the group's own (inner) half of that space: from the boundary in by
 * `gap` = (1 - f) - 0.5 pitch (f = drawn half-width of a spot, 0.5 the apothem of a lattice cell), i.e. up to where the
 * group's own spots begin. A selected outline keeps the boundary as its outer edge and reaches `reachIn` into the group.
 */
export function outlineGeometry(
  shape: DrawnShape,
  layout: SpotLayout,
  k: number,
): { gap: number; reachIn: number } {
  const pitchPx = layout.pitch * k;
  return { gap: ((1 - drawnHalfWidthPitch(shape)) - 0.5) * pitchPx, reachIn: Math.max(0.3 * pitchPx, 3) };
}

/** A boundary edge of a group of lattice cells: endpoints and the unit normal pointing out of the group. */
export type BoundaryEdge = [x1: number, y1: number, x2: number, y2: number, nx: number, ny: number];

/**
 * Boundary of a group of lattice cells: the cell edges that have no neighbouring cell of the same group, in projected units.
 * `centres` are the projected spot centres of the group; the six neighbours of a cell lie at `pitchPx` in directions
 * latticeAngle + j*60deg, and the edge facing direction j joins the cell's vertices j-1 and j (vertices at
 * latticeAngle + 30deg + m*60deg, circumradius pitchPx/sqrt(3)) -- the same convention as makeLatticeCellPathGenerator, so
 * these edges lie exactly on the cells' outlines.
 */
export function latticeBoundaryEdges(
  centres: [number, number][],
  pitchPx: number,
  latticeAngle: number,
): BoundaryEdge[] {
  const cellSize = pitchPx / 2;
  const key = (x: number, y: number) => `${Math.round(x / cellSize)},${Math.round(y / cellSize)}`;
  const buckets = new Map<string, [number, number][]>();
  for (const c of centres) {
    const kk = key(c[0], c[1]);
    const arr = buckets.get(kk);
    if (arr) arr.push(c); else buckets.set(kk, [c]);
  }
  const has = (x: number, y: number): boolean => {
    const bx = Math.round(x / cellSize), by = Math.round(y / cellSize);
    for (let dx = -1; dx <= 1; dx++) {
      for (let dy = -1; dy <= 1; dy++) {
        const arr = buckets.get(`${bx + dx},${by + dy}`);
        if (!arr) continue;
        for (const c of arr) if (Math.hypot(c[0] - x, c[1] - y) < 0.35 * pitchPx) return true;
      }
    }
    return false;
  };
  const R = pitchPx / Math.sqrt(3);
  const a0 = latticeAngle + Math.PI / 6;
  const edges: BoundaryEdge[] = [];
  for (const [x, y] of centres) {
    for (let j = 0; j < 6; j++) {
      const th = latticeAngle + (Math.PI / 3) * j;
      if (has(x + pitchPx * Math.cos(th), y + pitchPx * Math.sin(th))) continue;
      const m1 = a0 + (Math.PI / 3) * (j - 1), m2 = a0 + (Math.PI / 3) * j;
      edges.push([x + R * Math.cos(m1), y + R * Math.sin(m1), x + R * Math.cos(m2), y + R * Math.sin(m2), Math.cos(th), Math.sin(th)]);
    }
  }
  return edges;
}

/** A closed boundary loop of a group of lattice cells: its vertices with the outward normals of the two edges meeting there. */
export type BoundaryLoop = { x: number; y: number; n1: [number, number]; n2: [number, number] }[];

/**
 * The closed boundary loops of a group of lattice cells (outer boundary of each part, and of each hole), from its boundary
 * edges. Real spot centres are jittered (often rounded), so neighbouring cells' shared vertices differ slightly: a vertex is
 * identified by proximity (distinct lattice vertices are at least 0.5 pitch apart) rather than by exact position. On a
 * hexagonal lattice every vertex of a boundary has exactly two boundary edges, so the loops are unambiguous.
 */
export function latticeBoundaryLoops(edges: BoundaryEdge[], pitchPx: number): BoundaryLoop[] {
  const bucket = pitchPx / 4;
  const known = new Map<string, { id: number; x: number; y: number }[]>();
  let nextId = 0;
  const vid = (x: number, y: number): number => {
    const bx = Math.round(x / bucket), by = Math.round(y / bucket);
    for (let dx = -1; dx <= 1; dx++) {
      for (let dy = -1; dy <= 1; dy++) {
        for (const v of known.get(`${bx + dx},${by + dy}`) ?? []) if (Math.hypot(v.x - x, v.y - y) < 0.2 * pitchPx) return v.id;
      }
    }
    const v = { id: nextId++, x, y };
    const kk = `${bx},${by}`;
    const arr = known.get(kk);
    if (arr) arr.push(v); else known.set(kk, [v]);
    return v.id;
  };
  const ends = edges.map((e) => [vid(e[0], e[1]), vid(e[2], e[3])] as [number, number]);
  const at = new Map<number, number[]>();
  ends.forEach((pair, i) => {
    for (const id of pair) {
      const arr = at.get(id);
      if (arr) arr.push(i); else at.set(id, [i]);
    }
  });
  const used = new Array(edges.length).fill(false);
  const loops: BoundaryLoop[] = [];
  for (let start = 0; start < edges.length; start++) {
    if (used[start]) continue;
    const verts: BoundaryLoop = [];
    let cur = start;
    let fromFirst = true; // leave `cur` through its second endpoint
    for (let guard = 0; guard <= edges.length; guard++) {
      used[cur] = true;
      const e = edges[cur];
      const x: number = fromFirst ? e[2] : e[0];
      const y: number = fromFirst ? e[3] : e[1];
      const id: number = fromFirst ? ends[cur][1] : ends[cur][0];
      const next: number | undefined = (at.get(id) ?? []).find((i) => i !== cur && !used[i]);
      const nn = next === undefined ? edges[start] : edges[next];
      verts.push({ x, y, n1: [e[4], e[5]], n2: [nn[4], nn[5]] });
      if (next === undefined) break;
      fromFirst = ends[next][0] === id;
      cur = next;
    }
    loops.push(verts);
  }
  return loops;
}

/**
 * SVG path (fill with fill-rule evenodd) of the ring of one boundary loop: the region between the loop pushed `outward` away
 * from the group and pushed `inward` into it (either may be 0). Pushing is a mitre offset; on a hexagonal lattice every
 * corner turns by 60 deg, so it is exact for offsets below about half a cell. Plain polygon fills: no seams between cells
 * (stroking or clipping cell by cell leaves hairlines).
 */
export function loopRingPath(loop: BoundaryLoop, outward: number, inward: number): string {
  const f2 = (v: number) => (Math.round(v * 100) / 100).toString();
  const poly = (dist: number, sign: number) => loop.map((v, i) => {
    const d = 1 + v.n1[0] * v.n2[0] + v.n1[1] * v.n2[1];
    const k = d > 1e-6 ? sign * dist / d : 0;
    return `${i ? 'L' : 'M'}${f2(v.x + (v.n1[0] + v.n2[0]) * k)},${f2(v.y + (v.n1[1] + v.n2[1]) * k)}`;
  }).join('') + 'Z';
  return poly(outward, 1) + poly(inward, -1);
}

/** Distance from point (px, py) to segment (x1, y1)-(x2, y2). */
export function distToSegment(px: number, py: number, x1: number, y1: number, x2: number, y2: number): number {
  const dx = x2 - x1, dy = y2 - y1;
  const len2 = dx * dx + dy * dy;
  const t = len2 === 0 ? 0 : Math.max(0, Math.min(1, ((px - x1) * dx + (py - y1) * dy) / len2));
  return Math.hypot(px - (x1 + t * dx), py - (y1 + t * dy));
}

/**
 * Distance from (px, py) to the union of lattice cells centred at `centres` (0 inside), or Infinity beyond `maxDist`.
 * Only cells whose centre is within circumradius + maxDist are examined.
 */
export function distToLatticeUnion(
  px: number, py: number,
  centres: [number, number][],
  pitchPx: number, latticeAngle: number, maxDist: number,
): number {
  const R = pitchPx / Math.sqrt(3);
  const reach = R + maxDist;
  const a0 = latticeAngle + Math.PI / 6;
  const vx: number[] = [], vy: number[] = [];
  for (let m = 0; m < 6; m++) { vx.push(R * Math.cos(a0 + (Math.PI / 3) * m)); vy.push(R * Math.sin(a0 + (Math.PI / 3) * m)); }
  let best = Infinity;
  for (const [cx, cy] of centres) {
    if (Math.abs(px - cx) > reach || Math.abs(py - cy) > reach) continue;
    // inside the convex hexagon (all cross products of one sign)?
    let pos = 0, neg = 0, d = Infinity;
    for (let m = 0; m < 6; m++) {
      const m2 = (m + 1) % 6;
      const ax = cx + vx[m], ay = cy + vy[m], bx = cx + vx[m2], by = cy + vy[m2];
      const cr = (bx - ax) * (py - ay) - (by - ay) * (px - ax);
      if (cr > 0) pos++; else neg++;
      d = Math.min(d, distToSegment(px, py, ax, ay, bx, by));
    }
    if (pos === 0 || neg === 0) return 0;
    if (d < best) best = d;
  }
  return best <= maxDist ? best : Infinity;
}
