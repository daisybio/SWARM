import { Injectable } from '@angular/core';
import { BehaviorSubject } from 'rxjs';

/** Size of the map frame in px. */
export interface MapSize { w: number; h: number; }

/**
 * Width and height (px) of the map frame, shared by the main and the compare map so the two stay the same size and
 * aligned. The user changes them with the grip in the frame's bottom-right corner (freely: the frame need not be square;
 * the map inside keeps the tissue's real proportions and uses the extra room, see HexagonViewComponent.updateViewBox).
 * They are remembered between visits.
 *
 * The upper limit of the width is not fixed: the tab panel to the right of the map keeps MIN_SIDE_PANEL px, so a wide map
 * can never squeeze it to nothing or push the page sideways. The height only has MIN / MAX: a tall map makes the map
 * column scroll. The lower limit keeps the frame usable.
 */
@Injectable({ providedIn: 'root' })
export class MapSizeService {
  static readonly DEFAULT = 480;
  static readonly MIN = 280;
  static readonly MAX = 1600;
  /** Room kept for the tab panel beside the map (and the page margins / gap). */
  static readonly MIN_SIDE_PANEL = 380;
  private static readonly PAGE_CHROME = 16 + 16 + 16;
  /** Old key: one number, the side of the square frame. Read once so a remembered size carries over. */
  private static readonly LEGACY_KEY = 'swarm.mapSize';
  private static readonly KEY = 'swarm.mapSize.wh';

  private readonly subject = new BehaviorSubject<MapSize>({ w: MapSizeService.DEFAULT, h: MapSizeService.DEFAULT });
  readonly size$ = this.subject.asObservable();

  constructor() {
    try {
      const raw = localStorage.getItem(MapSizeService.KEY);
      if (raw) {
        const s = JSON.parse(raw);
        if (Number.isFinite(s?.w) && Number.isFinite(s?.h) && s.w > 0 && s.h > 0) this.subject.next(this.clamp(s));
      } else {
        const side = Number(localStorage.getItem(MapSizeService.LEGACY_KEY));
        if (Number.isFinite(side) && side > 0) this.subject.next(this.clamp({ w: side, h: side }));
      }
    } catch { /* storage unavailable: keep the default */ }
    if (typeof window !== 'undefined') {
      // A smaller window may no longer have room for the remembered width.
      window.addEventListener('resize', () => {
        const cur = this.subject.value;
        const clamped = this.clamp(cur);
        if (clamped.w !== cur.w || clamped.h !== cur.h) this.subject.next(clamped);
      });
    }
  }

  get size(): MapSize { return this.subject.value; }
  get isDefault(): boolean {
    const s = this.subject.value;
    return s.w === MapSizeService.DEFAULT && s.h === MapSizeService.DEFAULT;
  }

  /** Widest frame that still leaves the side panel its room (never below MIN, never above MAX). */
  maxWidth(): number {
    const room = (typeof window !== 'undefined' ? window.innerWidth : 1600)
      - MapSizeService.PAGE_CHROME - MapSizeService.MIN_SIDE_PANEL;
    return Math.max(MapSizeService.MIN, Math.min(MapSizeService.MAX, room));
  }

  clamp(s: MapSize): MapSize {
    const lim = (v: number, max: number) => Math.round(Math.min(max, Math.max(MapSizeService.MIN, v)));
    return { w: lim(s.w, this.maxWidth()), h: lim(s.h, MapSizeService.MAX) };
  }

  set(s: MapSize): void {
    const next = this.clamp(s);
    const cur = this.subject.value;
    if (next.w === cur.w && next.h === cur.h) return;
    this.subject.next(next);
    try {
      localStorage.setItem(MapSizeService.KEY, JSON.stringify(next));
      localStorage.removeItem(MapSizeService.LEGACY_KEY);
    } catch { /* not persisted */ }
  }

  reset(): void {
    this.subject.next({ w: MapSizeService.DEFAULT, h: MapSizeService.DEFAULT });
    try {
      localStorage.removeItem(MapSizeService.KEY);
      localStorage.removeItem(MapSizeService.LEGACY_KEY);
    } catch { /* not persisted */ }
  }
}
