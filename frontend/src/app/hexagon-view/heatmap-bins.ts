import { CellFeature } from './cell-feature.types';
import { spotCenter } from './spot-geometry';

/**
 * Binned heatmap for single-cell maps (Xenium / MERFISH): a regular grid of pointy-top hexagons laid over the tissue, each
 * bin coloured by the aggregate of the cells whose centre falls inside it. It is a display aggregation only (the analysis
 * ran on the cells, or on the pipeline's own grid), so the bin size follows the zoom: a roughly constant size on screen,
 * finer as one zooms in, until bins would hold only a few cells and the map shows the cells themselves.
 */

/** How the parent turns cells into a bin colour. Continuous: mean of the values. Categorical: most frequent category. */
export type BinColorer =
  | { kind: 'continuous'; value: (d: CellFeature) => number; color: (v: number) => string; format: (v: number) => string }
  | { kind: 'categorical'; value: (d: CellFeature) => string; color: (v: string) => string }
  | { kind: 'color'; color: (d: CellFeature) => string };

export interface HeatBin {
  /** Bin centre, data units. */
  x: number;
  y: number;
  n: number;
  fill: string;
  /** Hover text: the aggregate value. */
  label: string;
  /** Hover sub-line, e.g. the majority share. */
  detail: string;
}

/** Bin circumradius on screen (viewBox units of the 1000 x 1000 map). */
export const HEAT_BIN_SCREEN_R = 9;
/** Zoomed in so far that a bin would hold fewer than about this many cells: draw the cells instead. */
export const HEAT_MIN_CELLS_PER_BIN = 4;

/**
 * Aggregates `features` into hexagons of circumradius `r` (data units, pointy-top grid anchored at the origin, so the bins
 * of one zoom level never shift while panning). Only bins whose centre lies inside `view` (data-space bounds, with margin)
 * are returned.
 */
export function computeHeatBins(
  features: CellFeature[],
  r: number,
  colorer: BinColorer,
  view: { minX: number; minY: number; maxX: number; maxY: number } | null,
): HeatBin[] {
  const dx = Math.sqrt(3) * r;
  const dy = 1.5 * r;
  type Acc = { i: number; j: number; n: number; sum: number; cnt: number; cats: Map<string, number> | null; rgb: [number, number, number] };
  const bins = new Map<number, Acc>();
  const KEY = 1 << 20;
  for (const f of features) {
    const c = (f.properties as any).__centroidData ?? spotCenter(f);
    if (!c) continue;
    const px = c[0], py = c[1];
    if (!Number.isFinite(px) || !Number.isFinite(py)) continue;
    // Nearest hexagon centre = the hexagon containing the point. It lies in one of the two rows around py.
    const j0 = Math.floor(py / dy);
    let pi = 0, pj = 0, best = Infinity;
    for (let j = j0; j <= j0 + 1; j++) {
      const i = Math.round(px / dx - (j & 1) / 2);
      const ex = px - (i + (j & 1) / 2) * dx, ey = py - j * dy;
      const d2 = ex * ex + ey * ey;
      if (d2 < best) { best = d2; pi = i; pj = j; }
    }
    const key = (pj + KEY / 2) * KEY + (pi + KEY / 2);
    let acc = bins.get(key);
    if (!acc) {
      acc = { i: pi, j: pj, n: 0, sum: 0, cnt: 0, cats: colorer.kind === 'categorical' ? new Map() : null, rgb: [0, 0, 0] };
      bins.set(key, acc);
    }
    acc.n++;
    if (colorer.kind === 'continuous') {
      const v = colorer.value(f);
      if (Number.isFinite(v)) { acc.sum += v; acc.cnt++; }
    } else if (colorer.kind === 'categorical') {
      const v = colorer.value(f);
      acc.cats!.set(v, (acc.cats!.get(v) ?? 0) + 1);
    } else {
      const rgb = parseColor(colorer.color(f));
      if (rgb) { acc.rgb[0] += rgb[0]; acc.rgb[1] += rgb[1]; acc.rgb[2] += rgb[2]; acc.cnt++; }
    }
  }

  const out: HeatBin[] = [];
  for (const a of bins.values()) {
    const x = (a.i + (a.j & 1) / 2) * dx;
    const y = a.j * dy;
    if (view && (x < view.minX || x > view.maxX || y < view.minY || y > view.maxY)) continue;
    let fill = '#ccc', label = 'N/A', detail = '';
    if (colorer.kind === 'continuous') {
      if (a.cnt) {
        const m = a.sum / a.cnt;
        fill = colorer.color(m);
        label = `${colorer.format(m)} (mean)`;
      }
    } else if (colorer.kind === 'categorical') {
      let best = '', bestN = -1;
      for (const [cat, n] of a.cats!) if (n > bestN || (n === bestN && cat < best)) { best = cat; bestN = n; }
      fill = colorer.color(best);
      label = best;
      detail = `${Math.round((100 * bestN) / a.n)}% of the bin`;
    } else if (a.cnt) {
      fill = `rgb(${Math.round(a.rgb[0] / a.cnt)},${Math.round(a.rgb[1] / a.cnt)},${Math.round(a.rgb[2] / a.cnt)})`;
      label = 'mean colour';
    }
    out.push({ x, y, n: a.n, fill, label, detail });
  }
  return out;
}

/** SVG path of one pointy-top hexagon of circumradius `R` around the projected point (cx, cy). */
export function heatBinPath(cx: number, cy: number, R: number): string {
  const f2 = (v: number) => Math.round(v * 100) / 100;
  let s = '';
  for (let i = 0; i < 6; i++) {
    const a = Math.PI / 6 + (Math.PI / 3) * i;
    s += `${i ? 'L' : 'M'}${f2(cx + R * Math.cos(a))},${f2(cy + R * Math.sin(a))}`;
  }
  return s + 'Z';
}

const colorCache = new Map<string, [number, number, number] | null>();
function parseColor(c: string): [number, number, number] | null {
  let v = colorCache.get(c);
  if (v !== undefined) return v;
  v = null;
  const hex = /^#([0-9a-f]{3}|[0-9a-f]{6})$/i.exec(c);
  if (hex) {
    const h = hex[1].length === 3 ? hex[1].split('').map((ch) => ch + ch).join('') : hex[1];
    v = [parseInt(h.slice(0, 2), 16), parseInt(h.slice(2, 4), 16), parseInt(h.slice(4, 6), 16)];
  } else {
    const m = /rgba?\(\s*([\d.]+)[,\s]+([\d.]+)[,\s]+([\d.]+)/i.exec(c);
    if (m) v = [+m[1], +m[2], +m[3]];
  }
  if (colorCache.size > 5000) colorCache.clear();
  colorCache.set(c, v);
  return v;
}
