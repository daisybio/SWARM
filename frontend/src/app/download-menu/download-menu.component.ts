import { Component, ElementRef, HostListener } from '@angular/core';
import { CommonModule } from '@angular/common';
import { GeoDataService } from '../geo-data.service';
import { HttpClient } from '@angular/common/http';
import { SessionService } from '../session.service';

@Component({
  selector: 'app-download-menu',
  imports: [CommonModule],
  templateUrl: './download-menu.component.html',
  styleUrl: './download-menu.component.scss',
})
export class DownloadMenuComponent {
  menuOpen = false;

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

  downloadSvg() {
    this.menuOpen = false;
    const svg = document.querySelector<HTMLDivElement>('#hexbin > svg');
    if (!svg) {
      console.warn('No <svg> found inside #hexbin');
      return;
    }

    const clonedSvg = svg.cloneNode(true) as SVGSVGElement;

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
    const viewBox = svgElement.viewBox.baseVal;
    const shown = svgElement.getBoundingClientRect();
    const aspect = viewBox && viewBox.width > 0 && viewBox.height > 0
      ? viewBox.width / viewBox.height
      : (shown.width && shown.height ? shown.width / shown.height : 1);
    const LONG_SIDE = 3600; // px of the longer image side
    const width = aspect >= 1 ? LONG_SIDE : Math.round(LONG_SIDE * aspect);
    const height = aspect >= 1 ? Math.round(LONG_SIDE / aspect) : LONG_SIDE;

    // Clone the SVG to avoid mutating the original
    const clonedSvg = svgElement.cloneNode(true) as SVGSVGElement;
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
