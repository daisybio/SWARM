import {
  AfterViewInit, Component, ElementRef, Input, NgZone, OnChanges, OnDestroy, SimpleChanges, ViewChild,
} from '@angular/core';
import { CommonModule } from '@angular/common';
import * as d3 from 'd3';

export interface DistGroup { name: string; values: number[]; color: string; }
/** One panel: a section (one feature across sections) or a feature (one section); its two groups and the contrast's numbers. */
export interface DistPanel { id?: string; title: string; titleTip?: string; subtitle: string; groups: DistGroup[]; }

interface ViolinShape {
  name: string; lines: string[]; color: string; n: number; cx: number; path: string;
  q1: number; med: number; q3: number; lo: number; hi: number;
  /** Tooltip text: the raw median and quartiles. */
  medText: string; iqrText: string;
}
interface PanelShape {
  id: string; title: string; titleTip: string; subtitle: string; ticks: { y: number; label: string }[]; violins: ViolinShape[]; empty: boolean;
}

/**
 * The raw values of the two groups: a violin (Gaussian kernel density, Silverman bandwidth) with a box (quartiles,
 * whiskers to the most extreme value within 1.5 IQR). One panel per section (one feature across sections) or, compact,
 * one per feature (one section; the groups then go in one legend above the grid). Each panel has its own y-axis: scores
 * are on different scales in different datasets and layers. The violins wear the groups' map colours. Values are not
 * adjusted for the covariates; the subtitle carries the adjusted numbers.
 */
@Component({
  selector: 'app-contrast-dist-plot',
  standalone: true,
  imports: [CommonModule],
  template: `
<div class="dist" #host [class.compact]="compact">
  <div *ngIf="compact && legendGroups.length" class="legend">
    <span *ngFor="let g of legendGroups" class="key"><span class="swatch" [style.background]="g.color"></span>{{ g.name }} <span class="key-n">(n = {{ g.n }})</span></span>
  </div>
  <div class="panels">
    <div *ngFor="let p of shapes; trackBy: trackPanel" class="panel" [class.highlight]="p.id && p.id === highlightId" [attr.data-id]="p.id" [style.width.px]="panelW">
      <div class="p-title" [title]="p.titleTip">{{ p.title }}</div>
      <div class="p-sub">{{ p.subtitle }}</div>
      <svg [attr.width]="panelW" [attr.height]="H" role="img" [attr.aria-label]="p.title + ': ' + p.subtitle">
        <ng-container *ngFor="let t of p.ticks">
          <line [attr.x1]="LEFT" [attr.x2]="panelW - RIGHT" [attr.y1]="t.y" [attr.y2]="t.y" class="grid" />
          <text [attr.x]="LEFT - 6" [attr.y]="t.y" dy="0.35em" text-anchor="end" class="tick">{{ t.label }}</text>
        </ng-container>
        <text *ngIf="p.empty" [attr.x]="panelW / 2" [attr.y]="H / 2" text-anchor="middle" class="tick">No values</text>
        <g *ngFor="let v of p.violins" (mouseenter)="showTip($event, v)" (mousemove)="moveTip($event)" (mouseleave)="tip = null">
          <path [attr.d]="v.path" [attr.fill]="v.color" fill-opacity="0.35" [attr.stroke]="v.color" stroke-width="1.5" />
          <line [attr.x1]="v.cx" [attr.x2]="v.cx" [attr.y1]="v.hi" [attr.y2]="v.lo" class="whisker" />
          <rect [attr.x]="v.cx - 5" [attr.y]="v.q3" width="10" [attr.height]="Math.max(1, v.q1 - v.q3)" rx="2" class="box" />
          <line [attr.x1]="v.cx - 7" [attr.x2]="v.cx + 7" [attr.y1]="v.med" [attr.y2]="v.med" class="median" />
          <ng-container *ngIf="!compact">
            <text *ngFor="let line of v.lines; let k = index" [attr.x]="v.cx" [attr.y]="H - BOTTOM + 15 + 12 * k" text-anchor="middle" class="x-label">{{ line }}<title>{{ v.name }}</title></text>
            <text [attr.x]="v.cx" [attr.y]="H - BOTTOM + 41" text-anchor="middle" class="x-n">n = {{ v.n }}</text>
          </ng-container>
        </g>
      </svg>
    </div>
  </div>
  <div *ngIf="tip" class="tip" [class.flip]="tip.flip" [style.left.px]="tip.x" [style.top.px]="tip.y">
    <div class="tip-value">median {{ tip.median }}</div>
    <div class="tip-line">{{ tip.name }}</div>
    <div class="tip-line">IQR {{ tip.iqr }} · n = {{ tip.n }}</div>
  </div>
</div>
  `,
  styles: [`
    :host { display: block; }
    .dist { position: relative; width: 100%; }
    .panels { display: flex; flex-wrap: wrap; gap: 8px 12px; justify-content: center; }
    .compact .panels { justify-content: flex-start; }
    .panel { display: flex; flex-direction: column; align-items: stretch; border-radius: 8px; box-sizing: border-box;
      border: 2px solid transparent; transition: border-color 0.3s; }
    .panel.highlight { border-color: #f47230; background: #fff8eb; }
    .legend { display: flex; flex-wrap: wrap; justify-content: center; gap: 4px 18px; font-size: 0.78rem; color: #191919; margin: 2px 0 8px; }
    .key { display: inline-flex; align-items: center; gap: 6px; }
    .key-n { color: #666666; font-variant-numeric: tabular-nums; }
    .swatch { width: 12px; height: 12px; border-radius: 3px; display: inline-block; }
    .p-title { font-size: 0.82rem; font-weight: 600; color: #191919; text-align: center; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
    .p-sub { font-size: 0.75rem; color: #666666; text-align: center; margin-bottom: 2px; font-variant-numeric: tabular-nums; }
    svg { display: block; font-family: inherit; }
    .grid { stroke: #e7e7e7; stroke-width: 1; }
    .tick { font-size: 11px; fill: #666666; font-variant-numeric: tabular-nums; }
    .whisker { stroke: #334155; stroke-width: 1; }
    .box { fill: #ffffff; stroke: #334155; stroke-width: 1.5; }
    .median { stroke: #191919; stroke-width: 2; stroke-linecap: round; }
    .x-label { font-size: 11px; fill: #191919; }
    .x-n { font-size: 10px; fill: #666666; }
    .tip { position: absolute; z-index: 5; pointer-events: none; transform: translate(12px, -50%); background: #ffffff;
      border: 1px solid rgba(11, 11, 11, 0.10); border-radius: 6px; box-shadow: 0 4px 12px rgba(15, 23, 42, 0.12);
      padding: 6px 9px; font-size: 0.75rem; color: #666666; white-space: nowrap; }
    .tip.flip { transform: translate(calc(-100% - 12px), -50%); }
    .tip-value { font-weight: 700; color: #191919; font-size: 0.85rem; font-variant-numeric: tabular-nums; }
  `],
})
export class ContrastDistPlotComponent implements AfterViewInit, OnChanges, OnDestroy {
  constructor(private zone: NgZone) {}

  @Input() panels: DistPanel[] = [];
  /** One panel per feature: smaller panels, the groups named once in a legend instead of under every panel. */
  @Input() compact = false;
  /** Outline this panel (DistPanel.id) and scroll it into view. */
  @Input() highlightId = '';
  @ViewChild('host') host?: ElementRef<HTMLDivElement>;

  get H(): number { return this.compact ? 170 : 250; }
  get BOTTOM(): number { return this.compact ? 8 : 48; }
  readonly TOP = 8;
  readonly LEFT = 44;
  readonly RIGHT = 8;
  readonly Math = Math;

  width = 0;
  shapes: PanelShape[] = [];
  legendGroups: { name: string; color: string; n: number }[] = [];
  private scrollPending = false;
  tip: { x: number; y: number; flip: boolean; name: string; median: string; iqr: string; n: number } | null = null;
  private resize?: ResizeObserver;
  private prevWidth = 0;
  private changedAt = 0;

  /** As many columns as fit at the minimum width (170 px, compact 150), sharing the row; at most 320 px (compact 230). */
  get panelW(): number {
    const [min, max, gap] = this.compact ? [150, 230, 12] : [170, 320, 12];
    const cols = Math.max(1, Math.min(this.panels.length || 1, Math.floor((this.width + gap) / (min + gap))));
    return Math.max(min, Math.min(max, Math.floor((this.width - gap * (cols - 1)) / cols)));
  }

  readonly trackPanel = (i: number, p: PanelShape): string => p.id || String(i);

  ngAfterViewInit(): void {
    const el = this.host?.nativeElement;
    if (!el) return;
    this.resize = new ResizeObserver(entries => {
      const w = Math.floor(entries[0].contentRect.width);
      if (w <= 0 || w === this.width) return;
      // A relayout that wraps the panels can toggle the page's scrollbar, which toggles the width back: ignore a quick
      // return to the width before last instead of rebuilding back and forth.
      const now = performance.now();
      if (w === this.prevWidth && now - this.changedAt < 300) return;
      this.prevWidth = this.width;
      this.changedAt = now;
      // inside Angular's zone: the violins' hover listeners are created here (see the z plot)
      this.zone.run(() => { this.width = w; this.build(); });
    });
    this.resize.observe(el);
  }

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['highlightId'] && this.highlightId) this.scrollPending = true;
    if (changes['panels'] || changes['compact']) this.build();
    else if (this.scrollPending) this.scrollToHighlight();
  }
  ngOnDestroy(): void { this.resize?.disconnect(); }

  private build(): void {
    const first = this.panels[0]?.groups ?? [];
    this.legendGroups = first.map(g => ({ name: g.name, color: g.color, n: g.values.filter(Number.isFinite).length }));
    if (!this.width) { this.shapes = []; return; }   // the ResizeObserver builds once the width is known
    const w = this.panelW;
    this.shapes = this.panels.map(p => this.panelShape(p, w));
    if (this.scrollPending) this.scrollToHighlight();
  }

  /** After the next render: bring the outlined panel into view (once per new highlight). */
  private scrollToHighlight(): void {
    const id = this.highlightId;
    if (!id || !this.shapes.some(s => s.id === id)) return;
    this.scrollPending = false;
    setTimeout(() => {
      const el = [...(this.host?.nativeElement.querySelectorAll<HTMLElement>('.panel') ?? [])].find(e => e.dataset['id'] === id);
      el?.scrollIntoView({ block: 'nearest', behavior: 'smooth' });
    });
  }

  private panelShape(p: DistPanel, w: number): PanelShape {
    const groups = p.groups.map(g => ({ ...g, values: g.values.filter(Number.isFinite).sort((a, b) => a - b) }));
    const all = groups.flatMap(g => g.values);
    const head = { id: p.id ?? '', title: p.title, titleTip: p.titleTip ?? p.title, subtitle: p.subtitle };
    if (!all.length) return { ...head, ticks: [], violins: [], empty: true };
    let [lo, hi] = [all[0], all[all.length - 1]];
    if (hi - lo < 1e-12) { lo -= 0.5; hi += 0.5; }
    const pad = (hi - lo) * 0.05;
    const y = d3.scaleLinear().domain([lo - pad, hi + pad]).range([this.H - this.BOTTOM, this.TOP]);
    const fmt = d3.format('.3~g');
    const ticks = y.ticks(this.compact ? 4 : 5).map(t => ({ y: y(t), label: fmt(t) }));
    const slot = (w - this.LEFT - this.RIGHT) / groups.length;
    const half = Math.min(slot * 0.4, 46);
    const maxChars = Math.max(6, Math.floor(slot / 6.5));   // 11px labels: about 6.5 px a character
    const violins = groups.map((g, i): ViolinShape => {
      const cx = this.LEFT + slot * (i + 0.5);
      const v = g.values;
      const q = (f: number) => d3.quantileSorted(v, f) ?? NaN;
      const q1 = q(0.25), med = q(0.5), q3 = q(0.75), iqr = q3 - q1;
      const wlo = v.find(t => t >= q1 - 1.5 * iqr) ?? v[0];
      const whi = [...v].reverse().find(t => t <= q3 + 1.5 * iqr) ?? v[v.length - 1];
      return {
        name: g.name, lines: this.wrap(g.name, maxChars), color: g.color, n: v.length, cx,
        path: this.violinPath(v, y, cx, half, lo - pad, hi + pad),
        q1: y(q1), med: y(med), q3: y(q3), lo: y(wlo), hi: y(whi),
        medText: fmt(med), iqrText: `${fmt(q1)} to ${fmt(q3)}`,
      };
    });
    return { ...head, ticks, violins, empty: false };
  }

  /** A group name on at most two lines of `max` characters (word breaks; the second line is cut with an ellipsis). */
  private wrap(name: string, max: number): string[] {
    if (name.length <= max) return [name];
    const words = name.split(/\s+/);
    let first = '';
    while (words.length && (first ? first.length + 1 : 0) + words[0].length <= max) first = first ? `${first} ${words.shift()}` : words.shift()!;
    if (!first) first = words.shift()!;   // one long word: it is cut below
    const cut = (t: string) => t.length > max ? t.slice(0, max - 1) + '…' : t;
    const rest = words.join(' ');
    return rest ? [cut(first), cut(rest)] : [cut(first)];
  }

  /** Mirrored kernel density of the sorted values `v`, scaled so its widest point is `half` px from the centre. */
  private violinPath(v: number[], y: d3.ScaleLinear<number, number>, cx: number, half: number, lo: number, hi: number): string {
    const n = v.length;
    if (n < 2) return '';
    const mean = d3.mean(v)!;
    const sd = Math.sqrt(d3.sum(v, t => (t - mean) ** 2) / (n - 1));
    const iqr = (d3.quantileSorted(v, 0.75) ?? 0) - (d3.quantileSorted(v, 0.25) ?? 0);
    const spread = Math.min(sd, iqr / 1.34) || sd || (hi - lo) / 10;
    const bw = 0.9 * spread * Math.pow(n, -0.2);
    const vmin = v[0] - 2 * bw, vmax = v[n - 1] + 2 * bw;
    const a = Math.max(lo, vmin), b = Math.min(hi, vmax);
    const grid = d3.range(48).map(i => a + (b - a) * i / 47);
    const dens = grid.map(g => d3.sum(v, t => Math.exp(-0.5 * ((g - t) / bw) ** 2)));
    const peak = d3.max(dens) || 1;
    const pts = grid.map((g, i) => [y(g), (dens[i] / peak) * half] as [number, number]);
    const right = pts.map(([py, d]) => `${(cx + d).toFixed(1)},${py.toFixed(1)}`);
    const left = [...pts].reverse().map(([py, d]) => `${(cx - d).toFixed(1)},${py.toFixed(1)}`);
    return `M${right.join('L')}L${left.join('L')}Z`;
  }

  showTip(ev: MouseEvent, v: ViolinShape): void {
    this.tip = { ...this.tipPos(ev), name: v.name, n: v.n, median: v.medText, iqr: v.iqrText };
  }
  moveTip(ev: MouseEvent): void { if (this.tip) Object.assign(this.tip, this.tipPos(ev)); }
  private tipPos(ev: MouseEvent): { x: number; y: number; flip: boolean } {
    const box = this.host!.nativeElement.getBoundingClientRect();
    const x = ev.clientX - box.left;
    return { x, y: ev.clientY - box.top, flip: x > box.width / 2 };
  }
}
