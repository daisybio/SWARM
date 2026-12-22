import { Component, ElementRef, HostListener } from '@angular/core';
import { CommonModule } from '@angular/common';
import { FormsModule } from '@angular/forms';
import { GeoDataService } from '../geo-data.service';
import { HttpClient } from '@angular/common/http';
import { SessionService } from '../session.service';
import { HexagonViewComponent } from '../hexagon-view/hexagon-view.component';

@Component({
  selector: 'app-download-menu',
  imports: [CommonModule, FormsModule],
  templateUrl: './download-menu.component.html',
  styleUrl: './download-menu.component.scss',
})
export class DownloadMenuComponent {
  menuOpen = false;
  /** Image downloads (SVG/PNG): keep the black outlines of the selected cell / cluster members (default) or drop them. */
  includeHighlights = true;
  /** Image downloads (SVG/PNG): append the map legend (title + colour scale) below the map. */
  includeLegend = true;

  constructor(
    private eRef: ElementRef,
    private geoDataService: GeoDataService,
    private http: HttpClient,
    private sessionService: SessionService,
  ) {}

  toggleMenu() {
    this.menuOpen = !this.menuOpen;
  }

  @HostListener('document:click', ['$event'])
  onClickOutside(event: Event) {
    if (this.menuOpen && !this.eRef.nativeElement.contains(event.target)) {
      this.menuOpen = false;
    }
  }

  doAction(action: string) {
    this.menuOpen = false; // close menu after action
    switch (action) {
      case 'one':
        console.log('Action One executed!');
        break;
      case 'two':
        alert('Action Two executed!');
        break;
      case 'three':
        console.log('Action Three executed! Performing calculation:', 2 + 2);
        break;
      case 'four':
        window.open('https://angular.dev', '_blank');
        break;
    }
  }

  /** Removes the selection / cluster highlight outlines (black strokes set by updateSelectionHighlight) from a cloned map SVG. */
  private stripHighlights(svg: SVGSVGElement): void {
    svg.querySelectorAll<SVGPathElement>('path[stroke="#000"]').forEach((el) => {
      el.setAttribute('stroke', 'transparent');
      el.setAttribute('stroke-width', '1px');
    });
  }

  /**
   * Draws the legend that is currently shown over the main map (HTML overlay) as SVG elements in a strip below
   * the map and enlarges the clone's viewBox accordingly. Reads the overlay DOM, so it shows exactly what is on screen
   * (continuous: gradient + min/max, categorical: swatches + labels, bivariate: blend image + axis names).
   */
  private appendLegend(svg: SVGSVGElement, shown: DOMRect): void {
    const overlay = document.querySelector<HTMLElement>('#main-map-container .map-legend-overlay');
    const vb = svg.viewBox.baseVal;
    // `shown` must come from the LIVE svg: the clone is detached, so its getBoundingClientRect() is all zeros.
    if (!overlay || !vb || vb.width <= 0 || vb.height <= 0 || shown.width <= 0) return;

    const NS = 'http://www.w3.org/2000/svg';
    // The map SVG is letterboxed (preserveAspectRatio meet): one screen pixel = 1/min(w/vbW, h/vbH) viewBox units.
    const scale = Math.min(shown.width / vb.width, shown.height > 0 ? shown.height / vb.height : Infinity);
    const u = 1 / scale; // viewBox units per screen pixel
    const pad = 12 * u;
    const g = document.createElementNS(NS, 'g');
    const mk = (tag: string, attrs: Record<string, string | number>, text?: string): SVGElement => {
      const el = document.createElementNS(NS, tag);
      for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
      if (text !== undefined) el.textContent = text;
      return el;
    };
    const txt = (x: number, y: number, size: number, text: string, extra: Record<string, string | number> = {}) =>
      mk('text', { x, y, 'font-size': size * u, 'font-family': 'sans-serif', fill: '#222', ...extra }, text);
    const clip = (t: string, n: number) => (t.length > n ? t.slice(0, n - 1) + '\u2026' : t);
    const content = (sel: string) => overlay.querySelector(sel)?.textContent?.trim() ?? '';

    let y = vb.y + vb.height + pad;
    const x0 = vb.x + pad;
    const title = content('.legend-title');
    g.appendChild(txt(x0, y + 14 * u, 14, clip(title, 90), { 'font-weight': 'bold' }));
    y += 24 * u;

    const bar = overlay.querySelector<HTMLElement>('.gradient-bar');
    const cats = Array.from(overlay.querySelectorAll<HTMLElement>('.legend-category-item'));
    const canvas = overlay.querySelector<HTMLCanvasElement>('canvas.bivariate-legend-canvas');
    if (bar) {
      const colors = Array.from(getComputedStyle(bar).backgroundImage.matchAll(/(rgba?\([^)]*\)|#[0-9a-fA-F]{3,8})(?:\s+([\d.]+)%)?/g));
      const stops = colors.map((m, i) => [m[0], m[1], m[2] ?? String((100 * i) / Math.max(1, colors.length - 1))]);
      const w = Math.min(vb.width - 2 * pad, 320 * u);
      const id = 'dl-legend-grad';
      const grad = document.createElementNS(NS, 'linearGradient');
      grad.setAttribute('id', id);
      stops.forEach((m) => grad.appendChild(mk('stop', { offset: `${m[2]}%`, 'stop-color': m[1] })));
      g.appendChild(grad);
      g.appendChild(mk('rect', { x: x0, y, width: w, height: 14 * u, fill: `url(#${id})`, stroke: '#888', 'stroke-width': 0.5 * u }));
      const labels = Array.from(overlay.querySelectorAll('.gradient-labels span')).map((e) => e.textContent?.trim() ?? '');
      g.appendChild(txt(x0, y + 28 * u, 12, labels[0] ?? ''));
      g.appendChild(txt(x0 + w, y + 28 * u, 12, labels[1] ?? '', { 'text-anchor': 'end' }));
      y += 36 * u;
    } else if (cats.length) {
      const perCol = 12;
      const colW = 210 * u;
      cats.forEach((el, i) => {
        const col = Math.floor(i / perCol);
        const row = i % perCol;
        const color = getComputedStyle(el.querySelector('.category-color-swatch') as HTMLElement).backgroundColor;
        const cx = x0 + col * colW;
        const cy = y + row * 18 * u;
        g.appendChild(mk('rect', { x: cx, y: cy, width: 12 * u, height: 12 * u, fill: color, stroke: '#888', 'stroke-width': 0.5 * u }));
        g.appendChild(txt(cx + 18 * u, cy + 11 * u, 12, clip(el.querySelector('.category-label')?.textContent?.trim() ?? '', 28)));
      });
      y += Math.min(cats.length, perCol) * 18 * u;
    } else if (canvas) {
      const size = 100 * u;
      g.appendChild(mk('image', { x: x0, y, width: size, height: size, href: canvas.toDataURL('image/png') }));
      const keys = Array.from(overlay.querySelectorAll<HTMLElement>('.legend-key')).map(
        (k) => `${k.querySelector('.key-axis')?.textContent?.replace(/\u00a0/g, ' ').trim()} ${k.querySelector('.key-name')?.textContent?.trim() ?? ''}`,
      );
      keys.forEach((k, i) => g.appendChild(txt(x0 + size + 12 * u, y + (20 + i * 20) * u, 12, clip(k, 60))));
      g.appendChild(txt(x0 + size + 12 * u, y + (20 + keys.length * 20) * u, 11, content('.legend-hint'), { fill: '#555' }));
      y += size;
    }
    // Second legend (colour of every outlined category), below the colour legend.
    const outlineOverlay = document.querySelector<HTMLElement>('#main-map-container .outline-legend-overlay');
    if (outlineOverlay) {
      y += pad;
      g.appendChild(txt(x0, y + 14 * u, 14, clip(outlineOverlay.querySelector('.legend-title')?.textContent?.trim() ?? 'Outline', 90), { 'font-weight': 'bold' }));
      y += 24 * u;
      const oItems = Array.from(outlineOverlay.querySelectorAll<HTMLElement>('.legend-category-item'));
      // Same swatch + label layout as the colour legend; a swatch is the outline's colour.
      const perCol = 12;
      const colW = 210 * u;
      oItems.forEach((el, i) => {
        const col = Math.floor(i / perCol);
        const row = i % perCol;
        const color = getComputedStyle(el.querySelector('.category-color-swatch') as HTMLElement).backgroundColor;
        const cx = x0 + col * colW;
        const cy = y + row * 18 * u;
        g.appendChild(mk('rect', { x: cx, y: cy, width: 12 * u, height: 12 * u, fill: color, stroke: '#888', 'stroke-width': 0.5 * u }));
        g.appendChild(txt(cx + 18 * u, cy + 11 * u, 12, clip(el.querySelector('.category-label')?.textContent?.trim() ?? '', 28)));
      });
      y += Math.min(oItems.length, perCol) * 18 * u;
    }
    y += pad;

    const bg = mk('rect', { x: vb.x, y: vb.y + vb.height, width: vb.width, height: y - (vb.y + vb.height), fill: '#ffffff' });
    svg.appendChild(bg);
    svg.appendChild(g);
    svg.setAttribute('viewBox', `${vb.x} ${vb.y} ${vb.width} ${y - vb.y}`);
  }

  downloadSvg() {
    this.menuOpen = false;
    const svg = document.querySelector<HTMLDivElement>('#hexbin > svg');
    if (!svg) {
      console.warn('No <svg> found inside #hexbin');
      return;
    }

    const clonedSvg = svg.cloneNode(true) as SVGSVGElement;
    HexagonViewComponent.mainInstance?.fillCloneWithAllCells(clonedSvg); // Xenium: all cells, not the on-screen sample
    if (!this.includeHighlights) this.stripHighlights(clonedSvg);
    if (this.includeLegend) {
      // the on-screen map's viewBox (it follows the frame's shape), read before the legend extends the clone's
      const vb0 = (svg as unknown as SVGSVGElement).viewBox.baseVal;
      const vbw = vb0?.width || 1000;
      const vbh = vb0?.height || 1000;
      this.appendLegend(clonedSvg, svg.getBoundingClientRect());
      // a viewBox-only SVG: give it a size so it opens in the same aspect as the extended viewBox
      const vbn = clonedSvg.viewBox.baseVal;
      const r = svg.getBoundingClientRect();
      if (vbn.width > 0 && r.width > 0 && r.height > 0) {
        const sc = Math.min(r.width / vbw, r.height / vbh); // screen px per viewBox unit
        clonedSvg.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
        clonedSvg.setAttribute('xmlns:xlink', 'http://www.w3.org/1999/xlink');
        clonedSvg.setAttribute('width', String(vbn.width * sc));
        clonedSvg.setAttribute('height', String(vbn.height * sc));
      }
    }

    const svgData = new XMLSerializer().serializeToString(clonedSvg);
    const svgBlob = new Blob([svgData], {
      type: 'image/svg+xml;charset=utf-8',
    });
    const svgUrl = URL.createObjectURL(svgBlob);

    const link = document.createElement('a');
    link.href = svgUrl;
    link.download = 'map.svg';
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);

    URL.revokeObjectURL(svgUrl);
  }

  downloadPng() {
    this.menuOpen = false;
    // Grab the D3-generated SVG inside #hexbin
    const svgElement = document.querySelector<SVGSVGElement>('#hexbin > svg');
    if (!svgElement) {
      console.warn('No SVG found inside #hexbin');
      return;
    }

    // The map SVG only has a viewBox (no width/height), so an <img> of it has no size of its own: drawing
    // it onto a fixed canvas stretched it to that canvas' shape (distorted) from a tiny default raster
    // (blurry). Give the clone an explicit size in the map's own aspect ratio, big enough for print.
    const shown = svgElement.getBoundingClientRect();
    // Clone the SVG to avoid mutating the original
    const clonedSvg = svgElement.cloneNode(true) as SVGSVGElement;
    HexagonViewComponent.mainInstance?.fillCloneWithAllCells(clonedSvg); // Xenium: all cells, not the on-screen sample
    if (!this.includeHighlights) this.stripHighlights(clonedSvg);
    if (this.includeLegend) this.appendLegend(clonedSvg, shown); // extends the clone's viewBox downwards
    const viewBox = clonedSvg.viewBox.baseVal;
    const aspect = viewBox && viewBox.width > 0 && viewBox.height > 0
      ? viewBox.width / viewBox.height
      : (shown.width && shown.height ? shown.width / shown.height : 1);
    const LONG_SIDE = 3600; // px of the longer image side
    const width = aspect >= 1 ? LONG_SIDE : Math.round(LONG_SIDE * aspect);
    const height = aspect >= 1 ? Math.round(LONG_SIDE / aspect) : LONG_SIDE;

    clonedSvg.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
    clonedSvg.setAttribute('width', String(width));
    clonedSvg.setAttribute('height', String(height));

    // Outlines use non-scaling strokes (a constant number of screen pixels). At this size that would
    // make them hairlines compared with the on-screen map: scale them with the enlargement.
    const enlargement = shown.width > 0 ? width / shown.width : 1;
    clonedSvg.querySelectorAll<SVGElement>('[vector-effect="non-scaling-stroke"]').forEach((el) => {
      const sw = parseFloat(el.getAttribute('stroke-width') ?? '');
      if (Number.isFinite(sw)) el.setAttribute('stroke-width', String(sw * enlargement));
    });

    const svgData = new XMLSerializer().serializeToString(clonedSvg);
    const svgUrl = URL.createObjectURL(new Blob([svgData], { type: 'image/svg+xml;charset=utf-8' }));

    const img = new Image();
    img.onload = () => {
      const canvas = document.createElement('canvas');
      canvas.width = width;
      canvas.height = height;
      const ctx = canvas.getContext('2d');
      if (!ctx) {
        URL.revokeObjectURL(svgUrl);
        return;
      }
      // White background: the SVG itself is transparent, which shows black in many viewers.
      ctx.fillStyle = '#ffffff';
      ctx.fillRect(0, 0, width, height);
      ctx.drawImage(img, 0, 0, width, height);
      URL.revokeObjectURL(svgUrl);

      canvas.toBlob((blob) => {
        if (!blob) return;
        const url = URL.createObjectURL(blob);
        const link = document.createElement('a');
        link.href = url;
        link.download = 'map.png';
        document.body.appendChild(link);
        link.click();
        document.body.removeChild(link);
        URL.revokeObjectURL(url);
      }, 'image/png');
    };
    img.onerror = () => {
      URL.revokeObjectURL(svgUrl);
      console.warn('Could not render the map SVG to PNG');
    };

    img.src = svgUrl;
  }

  downloadGeojson() {
    this.menuOpen = false;

    const data = this.geoDataService.getData();
    if (!data) {
      console.warn('No GeoJSON data available for download');
      return;
    }

    const jsonString = JSON.stringify(data, null, 4);
    const jsonBlob = new Blob([jsonString], { type: 'application/json' });
    const jsonUrl = URL.createObjectURL(jsonBlob);

    const link = document.createElement('a');
    link.href = jsonUrl;
    link.download = 'map.geojson';
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);

    URL.revokeObjectURL(jsonUrl);
  }

  downloadAnndata() {
    this.menuOpen = false;

    this.sessionService
      .callWithSession(() =>
        this.http.get(`${this.sessionService.apiUrl}/download_adata`, {
          withCredentials: true,
          responseType: 'blob',
        }),
      )
      .subscribe((blob) => {
        const url = window.URL.createObjectURL(blob);
        const link = document.createElement('a');
        link.href = url;
        link.download = 'adata.h5ad';
        document.body.appendChild(link);
        link.click();
        document.body.removeChild(link);
        window.URL.revokeObjectURL(url);
      });
  }
}
