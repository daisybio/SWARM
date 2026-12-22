import {
  AfterViewInit, Component, ElementRef, Input, NgZone, OnChanges, OnDestroy, SimpleChanges, ViewChild,
} from '@angular/core';
import { CommonModule } from '@angular/common';
import * as d3 from 'd3';

export interface ProfileBin { from: number; to: number; mean: number; n: number; }
export interface ProfilePanel {
  id: string; title: string; titleTip: string; subtitle: string;
  overall: number;
  mean: number[];
  /** Pointwise range of the method's reference maps per bin (null = the method has none). */
  lo: number[] | null;
  hi: number[] | null;
}
interface PanelShape {
  panel: ProfilePanel; line: string; band: string; overallY: number;
  dots: { x: number; y: number; w: number; lines: string[] }[];
  ticks: { y: number; label: string }[];
}

/**
 * Distance profiles: one panel per feature, its mean in equal-count distance bins (near to far) over the pointwise range
 * the method's reference maps give in the same bins. Bins are evenly spaced, the x labels are their mean distances: the
 * band belongs to the bins, not to fixed distances. Each panel has its own y-axis.
 */
@Component({
  selector: 'app-gradient-profile-plot',
  standalone: true,
  imports: [CommonModule],
  template: `
<div class="profiles" #host>
  <div class="legend">
    <span class="key"><svg width="18" height="10"><line x1="1" x2="17" y1="5" y2="5" [attr.stroke]="LINE" stroke-width="2" /><circle cx="9" cy="5" r="3.5" [attr.fill]="LINE" /></svg>mean of the bin</span>
    <span *ngIf="bandLabel" class="key"><span class="swatch"></span>{{ bandLabel }}, per bin</span>
    <span class="key"><svg width="18" height="10"><line x1="1" x2="17" y1="5" y2="5" class="overall" /></svg>mean of all tested spots</span>
  </div>
  <div class="panels">
    <div *ngFor="let s of shapes; trackBy: trackPanel" class="panel" [class.highlight]="s.panel.id === highlightId"
      [attr.data-id]="s.panel.id" [style.width.px]="panelW">
      <div class="p-title" [title]="s.panel.titleTip">{{ s.panel.title }}</div>
      <div class="p-sub">{{ s.panel.subtitle }}</div>
      <svg [attr.width]="panelW" [attr.height]="H" role="img" [attr.aria-label]="s.panel.title + ': ' + s.panel.subtitle">
        <ng-container *ngFor="let t of s.ticks">
          <line [attr.x1]="LEFT" [attr.x2]="panelW - RIGHT" [attr.y1]="t.y" [attr.y2]="t.y" class="grid" />
          <text [attr.x]="LEFT - 6" [attr.y]="t.y" dy="0.35em" text-anchor="end" class="tick">{{ t.label }}</text>
        </ng-container>
        <path *ngIf="s.band" [attr.d]="s.band" class="band" />
        <line [attr.x1]="LEFT" [attr.x2]="panelW - RIGHT" [attr.y1]="s.overallY" [attr.y2]="s.overallY" class="overall" />
        <path [attr.d]="s.line" fill="none" [attr.stroke]="LINE" stroke-width="2" stroke-linejoin="round" />
        <g *ngFor="let d of s.dots; let i = index" (mouseenter)="showTip($event, d.lines)" (mousemove)="moveTip($event)" (mouseleave)="tip = null">
          <circle [attr.cx]="d.x" [attr.cy]="d.y" r="4" [attr.fill]="LINE" stroke="#ffffff" stroke-width="1.5" />
          <rect [attr.x]="d.x - d.w / 2" [attr.y]="TOP" [attr.width]="d.w" [attr.height]="H - TOP - BOTTOM" fill="transparent" />
          <text [attr.x]="d.x" [attr.y]="H - BOTTOM + 14" text-anchor="middle" class="tick">{{ binLabel(i) }}</text>
        </g>
        <text [attr.x]="(LEFT + panelW - RIGHT) / 2" [attr.y]="H - 4" text-anchor="middle" class="axis-title">distance (spot pitches)</text>
      </svg>
    </div>
  </div>
  <div *ngIf="tip" class="tip" [class.flip]="tip.flip" [style.left.px]="tip.x" [style.top.px]="tip.y">
    <div class="tip-value">{{ tip.lines[0] }}</div>
    <div *ngFor="let l of tip.lines.slice(1)">{{ l }}</div>
  </div>
</div>
  `,
  styles: [`
    :host { display: block; }
    .profiles { position: relative; width: 100%; }
    .legend { display: flex; flex-wrap: wrap; justify-content: center; gap: 4px 18px; font-size: 0.75rem; color: #666666; margin: 2px 0 8px; }
    .key { display: inline-flex; align-items: center; gap: 6px; }
    .swatch { width: 14px; height: 10px; border-radius: 2px; display: inline-block; background: #dde3ea; }
    .panels { display: flex; flex-wrap: wrap; gap: 8px 12px; }
    .panel { border-radius: 8px; box-sizing: border-box; border: 2px solid transparent; transition: border-color 0.3s; }
    .panel.highlight { border-color: #f47230; background: #fff8eb; }
    .p-title { font-size: 0.82rem; font-weight: 600; color: #191919; text-align: center; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
    .p-sub { font-size: 0.75rem; color: #666666; text-align: center; margin-bottom: 2px; font-variant-numeric: tabular-nums; }
    svg { display: block; font-family: inherit; }
    .grid { stroke: #e7e7e7; stroke-width: 1; }
    .band { fill: #dde3ea; fill-opacity: 0.75; }
    .overall { stroke: #666666; stroke-width: 1; stroke-dasharray: 4 3; }
    .tick { font-size: 11px; fill: #666666; font-variant-numeric: tabular-nums; }
    .axis-title { font-size: 11px; fill: #666666; }
    .tip { position: absolute; z-index: 5; pointer-events: none; transform: translate(12px, -50%); background: #ffffff;
      border: 1px solid rgba(11, 11, 11, 0.10); border-radius: 6px; box-shadow: 0 4px 12px rgba(15, 23, 42, 0.12);
      padding: 6px 9px; font-size: 0.75rem; color: #666666; white-space: nowrap; font-variant-numeric: tabular-nums; }
    .tip.flip { transform: translate(calc(-100% - 12px), -50%); }
    .tip-value { font-weight: 700; color: #191919; font-size: 0.85rem; }
  `],
})
export class GradientProfilePlotComponent implements AfterViewInit, OnChanges, OnDestroy {
  constructor(private zone: NgZone) {}

  @Input() panels: ProfilePanel[] = [];
  @Input() bins: ProfileBin[] = [];
  @Input() bandLabel = '';
  /** Outline this panel and scroll it into view. */
  @Input() highlightId = '';
  @ViewChild('host') host?: ElementRef<HTMLDivElement>;

  readonly LINE = '#257de0';
  readonly H = 186;
  readonly TOP = 8;
  readonly BOTTOM = 34;
  readonly LEFT = 48;
  readonly RIGHT = 8;

  panelW = 0;
  shapes: PanelShape[] = [];
  tip: { x: number; y: number; flip: boolean; lines: string[] } | null = null;
  private resize?: ResizeObserver;

  ngAfterViewInit(): void {
    const el = this.host?.nativeElement;
    if (!el) return;
    this.resize = new ResizeObserver(entries => {
      const w = Math.floor(entries[0].contentRect.width);
      if (w <= 0) return;
      const perRow = Math.max(1, Math.floor((w + 12) / (220 + 12)));
      const panelW = Math.min(340, Math.floor((w - 12 * (perRow - 1)) / perRow));
      if (panelW !== this.panelW) this.zone.run(() => { this.panelW = panelW; this.build(); this.scrollToHighlight(); });
    });
    this.resize.observe(el);
  }

  ngOnChanges(changes: SimpleChanges): void {
    if (changes['panels'] || changes['bins']) this.build();
    if (changes['highlightId'] || changes['panels']) this.scrollToHighlight();
  }

  ngOnDestroy(): void { this.resize?.disconnect(); }

  readonly trackPanel = (_: number, s: PanelShape): string => s.panel.id;

  binLabel(i: number): string { const m = this.bins[i]?.mean ?? 0; return m < 10 ? m.toFixed(1) : m.toFixed(0); }

  private scrollToHighlight(): void {
    if (!this.highlightId || !this.panelW) return;
    setTimeout(() => this.host?.nativeElement.querySelector(`[data-id="${CSS.escape(this.highlightId)}"]`)
      ?.scrollIntoView({ block: 'nearest', behavior: 'smooth' }));
  }

  private build(): void {
    if (!this.panelW) return;
    const step = (this.panelW - this.LEFT - this.RIGHT) / Math.max(1, this.bins.length);
    const xs = this.bins.map((_, i) => this.LEFT + step * (i + 0.5));
    this.shapes = this.panels.map(p => {
      const all = [...p.mean, ...(p.lo ?? []), ...(p.hi ?? []), p.overall].filter(Number.isFinite);
      const lo = Math.min(...all), hi = Math.max(...all), pad = (hi - lo || Math.abs(hi) || 1) * 0.08;
      const y = d3.scaleLinear().domain([lo - pad, hi + pad]).range([this.H - this.BOTTOM, this.TOP]);
      const fmt = y.tickFormat(4);
      return {
        panel: p, overallY: y(p.overall),
        line: d3.line<number>().x((_, i) => xs[i]).y(v => y(v))(p.mean) ?? '',
        band: p.lo && p.hi ? d3.area<number>().x((_, i) => xs[i]).y0(v => y(v)).y1((_, i) => y(p.hi![i]))(p.lo) ?? '' : '',
        ticks: y.ticks(4).map(t => ({ y: y(t), label: fmt(t) })),
        dots: p.mean.map((v, i) => ({
          x: xs[i], y: y(v), w: step,
          lines: [`mean ${this.num(v)}`, `distance ${this.num(this.bins[i].from)} to ${this.num(this.bins[i].to)} pitches, n = ${this.bins[i].n}`,
            ...(p.lo && p.hi ? [`${this.bandLabel}: ${this.num(p.lo[i])} to ${this.num(p.hi[i])}`] : [])],
        })),
      };
    });
  }

  private num(v: number): string { return (v < 0 ? '−' : '') + String(+Math.abs(v).toPrecision(3)); }

  showTip(ev: MouseEvent, lines: string[]): void { this.tip = { ...this.tipPos(ev), lines }; }
  moveTip(ev: MouseEvent): void { if (this.tip) Object.assign(this.tip, this.tipPos(ev)); }
  private tipPos(ev: MouseEvent): { x: number; y: number; flip: boolean } {
    const box = this.host!.nativeElement.getBoundingClientRect();
    const x = ev.clientX - box.left;
    return { x, y: ev.clientY - box.top, flip: x > box.width / 2 };
  }
}
