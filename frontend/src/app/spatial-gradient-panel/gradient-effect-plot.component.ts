import {
  AfterViewInit, Component, ElementRef, EventEmitter, Input, NgZone, OnChanges, OnDestroy, Output, SimpleChanges, ViewChild,
} from '@angular/core';
import { CommonModule } from '@angular/common';
import * as d3 from 'd3';

export interface EffectRow {
  id: string;
  label: string;
  fullName: string;
  effect: number;
  /** The method's reference interval of this feature (null = the method has none). */
  lo: number | null;
  hi: number | null;
  /** q < 0.05 (filled dot) or not (hollow). */
  filled: boolean;
  tipLines: string[];
}

/**
 * Spatial Gradient overview: one row per feature (in the table's order), the dot is its effect (x), the grey bar behind it
 * the reference interval of the method. Blue = highest near the region, red = rises away from it, grey = inside the
 * interval. Nothing here knows the method: labels and intervals come with the result. Click a row: its distance profile.
 */
@Component({
  selector: 'app-gradient-effect-plot',
  standalone: true,
  imports: [CommonModule],
  template: `
<div class="plot" #host>
  <div class="legend">
    <span class="key"><svg width="12" height="12"><circle cx="6" cy="6" r="4.5" [attr.fill]="NEG" /></svg>q &lt; 0.05</span>
    <span class="key"><svg width="12" height="12"><circle cx="6" cy="6" r="4" fill="#fff" [attr.stroke]="NEG" stroke-width="2" /></svg>q &ge; 0.05</span>
    <span class="key"><span class="swatch" [style.background]="NEG"></span>highest near the region</span>
    <span class="key"><span class="swatch" [style.background]="POS"></span>rises away from it</span>
    <span *ngIf="intervalLabel" class="key"><span class="swatch interval"></span>{{ intervalLabel }}</span>
    <span *ngIf="intervalLabel" class="key"><svg width="12" height="12"><circle cx="6" cy="6" r="4.5" [attr.fill]="MID" /></svg>inside that range</span>
  </div>

  <svg *ngIf="width > 0 && shown.length" [attr.width]="width" [attr.height]="height" role="img"
    [attr.aria-label]="effectLabel + ' of ' + shown.length + ' features'">
    <line *ngFor="let t of ticks" [attr.x1]="x(t)" [attr.x2]="x(t)" [attr.y1]="TOP" [attr.y2]="TOP + plotH"
      [attr.class]="t === 0 ? 'zero' : 'grid'" />
    <g *ngFor="let r of shown; let i = index; trackBy: trackRow" class="row" [class.selected]="r.id === selectedId"
      (click)="rowClicked.emit(r.id)" (mouseenter)="showTip($event, r)" (mousemove)="moveTip($event)" (mouseleave)="tip = null">
      <rect class="row-bg" x="0" [attr.y]="rowY(i) - ROW_H / 2" [attr.width]="width" [attr.height]="ROW_H" />
      <text x="4" [attr.y]="rowY(i)" dy="0.35em" class="row-label">{{ truncate(r.label) }}</text>
      <rect *ngIf="r.lo !== null && r.hi !== null" [attr.x]="x(r.lo)" [attr.y]="rowY(i) - 5" [attr.width]="Math.max(1, x(r.hi) - x(r.lo))"
        height="10" rx="3" class="interval" />
      <circle [attr.cx]="x(r.effect)" [attr.cy]="rowY(i)" [attr.r]="r.filled ? 5 : 4" [attr.fill]="r.filled ? color(r) : '#ffffff'"
        [attr.stroke]="r.filled ? '#ffffff' : color(r)" stroke-width="2" />
    </g>
    <text *ngFor="let t of ticks" [attr.x]="x(t)" [attr.y]="TOP + plotH + 16" text-anchor="middle" class="tick">{{ tickText(t) }}</text>
    <text [attr.x]="LABEL_W" [attr.y]="TOP + plotH + 34" class="axis-note">← near</text>
    <text [attr.x]="LABEL_W + plotW / 2" [attr.y]="TOP + plotH + 34" text-anchor="middle" class="axis-title">{{ effectLabel }}</text>
    <text [attr.x]="LABEL_W + plotW" [attr.y]="TOP + plotH + 34" text-anchor="end" class="axis-note">far →</text>
  </svg>

  <div *ngIf="rows.length > PAGE" class="more">
    <span>{{ shown.length }} of {{ rows.length }} features, in the table's order.</span>
    <button *ngIf="rows.length > shown.length" type="button" class="link" (click)="setLimit(limit + PAGE)">Show {{ Math.min(PAGE, rows.length - shown.length) }} more</button>
    <button *ngIf="limit > PAGE" type="button" class="link" (click)="setLimit(PAGE)">Show fewer</button>
  </div>

  <div *ngIf="tip" class="tip" [class.flip]="tip.flip" [style.left.px]="tip.x" [style.top.px]="tip.y">
    <div class="tip-value">{{ tip.row.fullName }}</div>
    <div *ngFor="let l of tip.row.tipLines" class="tip-line">{{ l }}</div>
  </div>
</div>
  `,
  styles: [`
    :host { display: block; }
    .plot { position: relative; width: 100%; }
    .legend { display: flex; flex-wrap: wrap; gap: 4px 16px; font-size: 0.75rem; color: #666666; margin: 4px 0 6px; }
    .key { display: inline-flex; align-items: center; gap: 5px; }
    .swatch { width: 12px; height: 8px; border-radius: 2px; display: inline-block; }
    .swatch.interval { background: #dde3ea; }
    svg { display: block; font-family: inherit; }
    .grid { stroke: #e7e7e7; stroke-width: 1; }
    .zero { stroke: #a3a3a3; stroke-width: 1; }
    .row { cursor: pointer; }
    .row-bg { fill: transparent; }
    .row:hover .row-bg { fill: rgba(241, 245, 249, 0.7); }
    .row.selected .row-bg { fill: #fff8eb; }
    .row-label { font-size: 12px; fill: #191919; }
    .row.selected .row-label { font-weight: 600; }
    .interval { fill: #dde3ea; }
    .tick { font-size: 11px; fill: #666666; font-variant-numeric: tabular-nums; }
    .axis-title { font-size: 12px; fill: #666666; }
    .axis-note { font-size: 11px; fill: #666666; }
    .more { display: flex; gap: 12px; align-items: center; font-size: 0.78rem; color: #666666; margin-top: 4px; }
    .link { border: none; background: none; padding: 0; color: #2563eb; cursor: pointer; font: inherit; }
    .tip { position: absolute; z-index: 5; pointer-events: none; transform: translate(12px, -50%); background: #ffffff;
      border: 1px solid rgba(11, 11, 11, 0.10); border-radius: 6px; box-shadow: 0 4px 12px rgba(15, 23, 42, 0.12);
      padding: 6px 9px; font-size: 0.75rem; color: #666666; white-space: nowrap; }
    .tip.flip { transform: translate(calc(-100% - 12px), -50%); }
    .tip-value { font-weight: 700; color: #191919; font-size: 0.85rem; }
    .tip-line { font-variant-numeric: tabular-nums; }
  `],
})
export class GradientEffectPlotComponent implements AfterViewInit, OnChanges, OnDestroy {
  constructor(private zone: NgZone) {}

  @Input() rows: EffectRow[] = [];
  @Input() effectLabel = '';
  @Input() intervalLabel = '';
  @Input() selectedId = '';
  @Output() rowClicked = new EventEmitter<string>();
  @ViewChild('host') host?: ElementRef<HTMLDivElement>;

  readonly NEG = '#257de0';   // the diverging pair of the Group Contrast plots
  readonly POS = '#ec4647';
  readonly MID = '#9ca3af';
  readonly TOP = 8;
  readonly ROW_H = 24;
  readonly LABEL_W = 150;
  readonly RIGHT = 16;
  readonly PAGE = 30;
  readonly Math = Math;

  width = 0;
  limit = 30;
  ticks: number[] = [];
  shown: EffectRow[] = [];
  tip: { x: number; y: number; flip: boolean; row: EffectRow } | null = null;
  private domain = 1;
  private resize?: ResizeObserver;

  get plotW(): number { return Math.max(60, this.width - this.LABEL_W - this.RIGHT); }
  get plotH(): number { return this.shown.length * this.ROW_H; }
  get height(): number { return this.TOP + this.plotH + 44; }

  ngAfterViewInit(): void {
    const el = this.host?.nativeElement;
    if (!el) return;
    this.resize = new ResizeObserver(entries => {
      const w = Math.floor(entries[0].contentRect.width);
      // the callback runs outside Angular's zone: draw inside it, or the listeners of the rows never re-render
      if (w > 0 && w !== this.width) this.zone.run(() => { this.width = w; });
    });
    this.resize.observe(el);
  }

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['selectedId'] && !changes['rows']) this.revealSelected();
    if (!changes['rows']) return;
    const vs = this.rows.flatMap(r => [r.effect, r.lo ?? 0, r.hi ?? 0]).map(Math.abs).filter(Number.isFinite);
    this.domain = (Math.max(...vs, 0) || 1) * 1.08;
    this.ticks = d3.ticks(-this.domain, this.domain, 7);
    this.setLimit(this.PAGE);
    this.revealSelected();
  }

  /** Show enough rows that the selected feature is among them. */
  private revealSelected(): void {
    const at = this.rows.findIndex(r => r.id === this.selectedId);
    if (at >= this.limit) this.setLimit(Math.ceil((at + 1) / this.PAGE) * this.PAGE);
  }

  ngOnDestroy(): void { this.resize?.disconnect(); }

  setLimit(n: number): void {
    this.limit = n;
    this.shown = this.rows.slice(0, n);
  }

  readonly trackRow = (_: number, r: EffectRow): string => r.id;

  x(v: number): number { return this.LABEL_W + ((v + this.domain) / (2 * this.domain)) * this.plotW; }
  rowY(i: number): number { return this.TOP + i * this.ROW_H + this.ROW_H / 2; }
  color(r: EffectRow): string {
    if (r.lo !== null && r.hi !== null && r.effect >= r.lo && r.effect <= r.hi) return this.MID;
    return r.effect < 0 ? this.NEG : this.POS;
  }
  truncate(s: string): string { return s.length > 22 ? s.slice(0, 21) + '…' : s; }
  tickText(t: number): string { return (t < 0 ? '−' : '') + String(Math.abs(t)); }

  showTip(ev: MouseEvent, row: EffectRow): void { this.tip = { ...this.tipPos(ev), row }; }
  moveTip(ev: MouseEvent): void { if (this.tip) Object.assign(this.tip, this.tipPos(ev)); }
  private tipPos(ev: MouseEvent): { x: number; y: number; flip: boolean } {
    const box = this.host!.nativeElement.getBoundingClientRect();
    const x = ev.clientX - box.left;
    return { x, y: ev.clientY - box.top, flip: x > box.width / 2 };
  }
}
