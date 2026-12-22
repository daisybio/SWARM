import {
  AfterViewInit, Component, ElementRef, EventEmitter, Input, NgZone, OnChanges, OnDestroy, Output, SimpleChanges, ViewChild,
} from '@angular/core';
import { CommonModule } from '@angular/common';
import * as d3 from 'd3';

/** One dot: a feature's z in the single-section contrast, or in one section of the cross-section contrast. */
export interface ZDot {
  z: number;
  /** Single section: q < 0.05 (filled) or not (hollow). Across sections every dot is filled. */
  filled: boolean;
  /** Hover text: the value leads, the details follow. */
  tipValue: string;
  tipLines: string[];
}
export interface ZRow {
  id: string;
  label: string;
  fullName: string;
  dots: ZDot[];
  /** Across sections: the median z, drawn as a tick. */
  median?: number | null;
}

/**
 * Group Contrast overview: one row per feature (in the table's order), x = z of the partial rank correlation against the
 * spatial null. Shaded band and dashed lines: |z| <= zStrong. A dot is blue (lower in group 1) or red (higher) once it
 * leaves the band, grey inside it -- the same rule as the table's tinted cells. Click a row: that feature's distribution.
 */
@Component({
  selector: 'app-contrast-z-plot',
  standalone: true,
  imports: [CommonModule],
  template: `
<div class="zplot" #host>
  <div class="legend">
    <ng-container *ngIf="mode === 'single'; else sectionsLegend">
      <span class="key"><svg width="12" height="12"><circle cx="6" cy="6" r="4.5" [attr.fill]="NEG" /></svg>q &lt; 0.05</span>
      <span class="key"><svg width="12" height="12"><circle cx="6" cy="6" r="4" fill="#fff" [attr.stroke]="NEG" stroke-width="2" /></svg>q &ge; 0.05</span>
    </ng-container>
    <ng-template #sectionsLegend>
      <span class="key"><svg width="12" height="12"><circle cx="6" cy="6" r="4.5" [attr.fill]="NEG" /></svg>one section</span>
      <span class="key"><svg width="6" height="14"><line x1="3" x2="3" y1="1" y2="13" [attr.stroke]="INK" stroke-width="2" /></svg>median of the sections</span>
    </ng-template>
    <span class="key"><span class="swatch" [style.background]="NEG"></span>lower in group 1</span>
    <span class="key"><span class="swatch" [style.background]="POS"></span>higher in group 1</span>
    <span class="key"><span class="swatch band"></span>|z| &le; {{ zStrong }}</span>
  </div>

  <svg *ngIf="width > 0 && shown.length" [attr.width]="width" [attr.height]="height" role="img"
    [attr.aria-label]="'z of ' + shown.length + ' features'">
    <!-- band |z| <= zStrong, gridlines, zero line -->
    <rect [attr.x]="x(-zStrong)" [attr.y]="TOP" [attr.width]="x(zStrong) - x(-zStrong)" [attr.height]="plotH" class="band" />
    <line *ngFor="let t of ticks" [attr.x1]="x(t)" [attr.x2]="x(t)" [attr.y1]="TOP" [attr.y2]="TOP + plotH"
      [attr.class]="t === 0 ? 'zero' : 'grid'" />
    <ng-container *ngFor="let s of [-zStrong, zStrong]">
      <line [attr.x1]="x(s)" [attr.x2]="x(s)" [attr.y1]="TOP - 4" [attr.y2]="TOP + plotH" class="ref" />
      <text [attr.x]="x(s)" [attr.y]="TOP - 8" text-anchor="middle" class="ref-label">{{ s > 0 ? '+' : '−' }}{{ zStrong }}</text>
    </ng-container>

    <!-- rows -->
    <g *ngFor="let r of shown; let i = index; trackBy: trackRow" class="row" [class.selected]="r.id === selectedId"
      (click)="rowClicked.emit(r.id)">
      <rect class="row-bg" x="0" [attr.y]="rowY(i) - ROW_H / 2" [attr.width]="width" [attr.height]="ROW_H" />
      <text x="4" [attr.y]="rowY(i)" dy="0.35em" class="row-label">{{ truncate(r.label) }}<title>{{ r.fullName }}</title></text>
      <line *ngIf="r.median != null" [attr.x1]="x(r.median)" [attr.x2]="x(r.median)" [attr.y1]="rowY(i) - 7" [attr.y2]="rowY(i) + 7" class="median" />
      <g *ngFor="let d of r.dots">
        <circle [attr.cx]="x(d.z)" [attr.cy]="rowY(i)" [attr.r]="d.filled ? 5 : 4"
          [attr.fill]="d.filled ? color(d.z) : '#ffffff'" [attr.stroke]="d.filled ? '#ffffff' : color(d.z)"
          [attr.stroke-width]="2" class="dot" />
        <circle [attr.cx]="x(d.z)" [attr.cy]="rowY(i)" r="11" class="hit"
          (mouseenter)="showTip($event, d)" (mousemove)="moveTip($event)" (mouseleave)="tip = null" />
      </g>
    </g>

    <!-- x axis -->
    <text *ngFor="let t of ticks" [attr.x]="x(t)" [attr.y]="TOP + plotH + 16" text-anchor="middle" class="tick">{{ t }}</text>
    <text [attr.x]="LABEL_W" [attr.y]="TOP + plotH + 34" class="axis-note">← lower in group 1</text>
    <text [attr.x]="LABEL_W + plotW / 2" [attr.y]="TOP + plotH + 34" text-anchor="middle" class="axis-title">z</text>
    <text [attr.x]="LABEL_W + plotW" [attr.y]="TOP + plotH + 34" text-anchor="end" class="axis-note">higher in group 1 →</text>
  </svg>

  <div *ngIf="rows.length > shown.length || limit > PAGE" class="more">
    <span>{{ shown.length }} of {{ rows.length }} features, in the table's order.</span>
    <button *ngIf="rows.length > shown.length" type="button" class="link" (click)="setLimit(limit + PAGE)">Show {{ Math.min(PAGE, rows.length - shown.length) }} more</button>
    <button *ngIf="limit > PAGE" type="button" class="link" (click)="setLimit(PAGE)">Show fewer</button>
  </div>

  <div *ngIf="tip" class="tip" [class.flip]="tip.flip" [style.left.px]="tip.x" [style.top.px]="tip.y">
    <div class="tip-value">{{ tip.value }}</div>
    <div *ngFor="let l of tip.lines" class="tip-line">{{ l }}</div>
  </div>
</div>
  `,
  styles: [`
    :host { display: block; }
    .zplot { position: relative; width: 100%; }
    .legend { display: flex; flex-wrap: wrap; gap: 4px 16px; font-size: 0.75rem; color: #666666; margin: 4px 0 6px; }
    .key { display: inline-flex; align-items: center; gap: 5px; }
    .swatch { width: 12px; height: 8px; border-radius: 2px; display: inline-block; }
    .swatch.band { background: #f1f5f9; border: 1px solid #e2e8f0; }
    svg { display: block; font-family: inherit; }
    .band { fill: #f1f5f9; }
    .grid { stroke: #e7e7e7; stroke-width: 1; }
    .zero { stroke: #c2c2c2; stroke-width: 1; }
    .ref { stroke: #666666; stroke-width: 1.5; stroke-dasharray: 6 4; }
    .ref-label { font-size: 11px; fill: #666666; }
    .row { cursor: pointer; }
    .row-bg { fill: transparent; }
    .row:hover .row-bg { fill: rgba(241, 245, 249, 0.7); }
    .row.selected .row-bg { fill: #fff8eb; }
    .row-label { font-size: 12px; fill: #191919; }
    .row.selected .row-label { font-weight: 600; }
    .median { stroke: #191919; stroke-width: 2; stroke-linecap: round; }
    .hit { fill: transparent; }
    .dot { pointer-events: none; }
    .tick { font-size: 11px; fill: #666666; font-variant-numeric: tabular-nums; }
    .axis-title { font-size: 12px; fill: #666666; font-style: italic; }
    .axis-note { font-size: 11px; fill: #666666; }
    .more { display: flex; gap: 12px; align-items: center; font-size: 0.78rem; color: #666666; margin-top: 4px; }
    .link { border: none; background: none; padding: 0; color: #2563eb; cursor: pointer; font: inherit; }
    .tip { position: absolute; z-index: 5; pointer-events: none; transform: translate(12px, -50%); background: #ffffff;
      border: 1px solid rgba(11, 11, 11, 0.10); border-radius: 6px; box-shadow: 0 4px 12px rgba(15, 23, 42, 0.12);
      padding: 6px 9px; font-size: 0.75rem; color: #666666; white-space: nowrap; }
    .tip.flip { transform: translate(calc(-100% - 12px), -50%); }
    .tip-value { font-weight: 700; color: #191919; font-size: 0.85rem; font-variant-numeric: tabular-nums; }
  `],
})
export class ContrastZPlotComponent implements AfterViewInit, OnChanges, OnDestroy {
  constructor(private zone: NgZone) {}

  @Input() rows: ZRow[] = [];
  @Input() zStrong = 1.96;
  @Input() selectedId = '';
  @Input() mode: 'single' | 'sections' = 'single';
  @Output() rowClicked = new EventEmitter<string>();
  @ViewChild('host') host?: ElementRef<HTMLDivElement>;

  readonly NEG = '#257de0';   // diverging pair (blue <-> red), the same sides as the table's tint
  readonly POS = '#ec4647';
  readonly MID = '#9ca3af';
  readonly INK = '#191919';
  readonly TOP = 26;
  readonly ROW_H = 24;
  readonly LABEL_W = 150;
  readonly RIGHT = 16;
  readonly PAGE = 30;
  readonly Math = Math;

  width = 0;
  limit = 30;
  domain = 3;
  ticks: number[] = [];
  tip: { x: number; y: number; flip: boolean; value: string; lines: string[] } | null = null;
  private resize?: ResizeObserver;

  /** The first `limit` rows; a field, so the rows keep their DOM between change-detection passes. */
  shown: ZRow[] = [];
  get plotW(): number { return Math.max(60, this.width - this.LABEL_W - this.RIGHT); }
  get plotH(): number { return this.shown.length * this.ROW_H; }
  get height(): number { return this.TOP + this.plotH + 44; }

  ngAfterViewInit(): void {
    const el = this.host?.nativeElement;
    if (!el) return;
    this.resize = new ResizeObserver(entries => {
      const w = Math.floor(entries[0].contentRect.width);
      // ResizeObserver calls back outside Angular's zone; the rows (and their click / hover listeners) are first drawn
      // here, so draw them inside the zone or what the listeners change is never rendered.
      if (w > 0 && w !== this.width) this.zone.run(() => { this.width = w; });
    });
    this.resize.observe(el);
  }

  ngOnChanges(changes: SimpleChanges): void {
    if (!changes['rows']) return;
    const zs = this.rows.flatMap(r => r.dots.map(d => Math.abs(d.z))).filter(Number.isFinite);
    this.domain = Math.max(3, Math.ceil(Math.max(0, ...zs) * 1.08));
    this.ticks = d3.ticks(-this.domain, this.domain, 7);
    this.setLimit(this.PAGE);
  }

  setLimit(n: number): void {
    this.limit = n;
    this.shown = this.rows.slice(0, n);
  }

  readonly trackRow = (_: number, r: ZRow): string => r.id;

  ngOnDestroy(): void { this.resize?.disconnect(); }

  x(z: number): number { return this.LABEL_W + ((z + this.domain) / (2 * this.domain)) * this.plotW; }
  rowY(i: number): number { return this.TOP + i * this.ROW_H + this.ROW_H / 2; }
  color(z: number): string { return Math.abs(z) <= this.zStrong ? this.MID : z < 0 ? this.NEG : this.POS; }
  truncate(s: string): string { return s.length > 22 ? s.slice(0, 21) + '…' : s; }

  showTip(ev: MouseEvent, d: ZDot): void {
    this.tip = { ...this.tipPos(ev), value: d.tipValue, lines: d.tipLines };
  }
  moveTip(ev: MouseEvent): void {
    if (this.tip) Object.assign(this.tip, this.tipPos(ev));
  }
  private tipPos(ev: MouseEvent): { x: number; y: number; flip: boolean } {
    const box = this.host!.nativeElement.getBoundingClientRect();
    // keep the box inside the plot: in the right half it opens to the left of the pointer
    const x = ev.clientX - box.left;
    return { x, y: ev.clientY - box.top, flip: x > box.width / 2 };
  }
}
