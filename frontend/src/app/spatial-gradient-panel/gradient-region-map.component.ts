import { AfterViewInit, Component, ElementRef, Input, OnChanges, OnDestroy, ViewChild } from '@angular/core';
import { CommonModule } from '@angular/common';
import * as d3 from 'd3';

/** GET spatial_gradient_region: role 2 = reference region, 1 = tested, 0 = neither; distance of the tested spots. */
export interface RegionMap { x: number[]; y: number[]; role: number[]; distance: (number | null)[]; }

/** The section with the reference region and the distance of every tested spot, to check what is being measured. */
@Component({
  selector: 'app-gradient-region-map',
  standalone: true,
  imports: [CommonModule],
  template: `
<div class="map" #host>
  <div class="legend">
    <span class="key"><span class="dot" [style.background]="REGION"></span>reference region</span>
    <span class="key">tested spots: 0 <span class="ramp" [style.background]="ramp"></span> {{ maxText }} spot pitches away</span>
    <span *ngIf="hasOther" class="key"><span class="dot" [style.background]="OTHER"></span>not used</span>
  </div>
  <canvas #canvas role="img" aria-label="Map of the reference region and the distance of every tested spot"></canvas>
</div>
  `,
  styles: [`
    :host { display: block; }
    .legend { display: flex; flex-wrap: wrap; justify-content: center; gap: 4px 18px; font-size: 0.78rem; color: #666666; margin: 2px 0 8px; }
    .key { display: inline-flex; align-items: center; gap: 6px; }
    .dot { width: 11px; height: 11px; border-radius: 50%; display: inline-block; }
    .ramp { width: 90px; height: 9px; border-radius: 2px; display: inline-block; }
    canvas { display: block; margin: 0 auto; }
  `],
})
export class GradientRegionMapComponent implements AfterViewInit, OnChanges, OnDestroy {
  @Input() data: RegionMap | null = null;
  @ViewChild('host') host?: ElementRef<HTMLDivElement>;
  @ViewChild('canvas') canvas?: ElementRef<HTMLCanvasElement>;

  readonly REGION = '#f47230';
  readonly OTHER = '#f0f0f0';
  /** One hue, dark near the region to light far away; the far end stays clearly bluer than the grey of unused spots. */
  private readonly color = d3.interpolateRgb('#0b3a75', '#8db8ec');
  readonly ramp = `linear-gradient(to right, ${this.color(0)}, ${this.color(0.5)}, ${this.color(1)})`;
  maxText = '';
  hasOther = false;
  private resize?: ResizeObserver;

  ngAfterViewInit(): void {
    this.resize = new ResizeObserver(() => this.draw());
    if (this.host) this.resize.observe(this.host.nativeElement);
  }

  ngOnChanges(): void {
    const max = d3.max(this.data?.distance ?? [], v => v ?? 0) ?? 0;
    this.maxText = max < 10 ? max.toFixed(1) : max.toFixed(0);
    this.hasOther = !!this.data?.role.some(r => r === 0);
    this.draw();
  }

  ngOnDestroy(): void { this.resize?.disconnect(); }

  private draw(): void {
    const el = this.canvas?.nativeElement, d = this.data, box = this.host?.nativeElement.clientWidth ?? 0;
    if (!el || !d || !d.x.length || box <= 0) return;
    const [x0, x1] = d3.extent(d.x) as [number, number], [y0, y1] = d3.extent(d.y) as [number, number];
    const w = x1 - x0 + 2, h = y1 - y0 + 2;                     // in spot pitches, one pitch of margin
    const k = Math.min(Math.min(box, 620) / w, 460 / h);
    const ratio = window.devicePixelRatio || 1;
    el.width = Math.round(w * k * ratio);
    el.height = Math.round(h * k * ratio);
    el.style.width = `${w * k}px`;
    el.style.height = `${h * k}px`;
    const ctx = el.getContext('2d')!;
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    const max = d3.max(d.distance, v => v ?? 0) || 1, r = Math.max(0.8, 0.44 * k);
    for (let i = 0; i < d.x.length; i++) {
      ctx.fillStyle = d.role[i] === 2 ? this.REGION : d.role[i] === 1 ? this.color((d.distance[i] ?? 0) / max) : this.OTHER;
      ctx.beginPath();
      ctx.arc((d.x[i] - x0 + 1) * k, (d.y[i] - y0 + 1) * k, r, 0, 2 * Math.PI);
      ctx.fill();
    }
  }
}
