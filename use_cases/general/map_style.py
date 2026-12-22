"""Shared spot-map style of the use-case figures (BRCA: 157, GBM: 166).

The default style copies SWARM's web map (frontend/src/app/hexagon-view):
  * spots are hexagons of the Visium lattice, shrunk to HEX_FILL of a pitch (spot-geometry.ts HEX_FILL = 0.86), so a thin
    white gap separates neighbours;
  * "Outline by": each category is outlined by a ring along the boundary of the UNION of its lattice cells, lying on the
    group's own (inner) side of that boundary, so two abutting categories get two rings side by side, never on top of
    each other; holes and single spots survive (outline mode "lattice");
  * continuous values on a sequential scale, clipped to the 2nd-98th percentile (shared range rule).
The earlier smoothed-contour outline (Gaussian-blurred spot mask, 0.5 contour, white halo; an earlier version)
is kept as outline mode "contour" (env SWARM_OUTLINE=contour switches both figures at once).

Colour bars are drawn as vector: matplotlib rasterises a colour bar's fill when the colormap has >= 50 steps, at the
figure's 100 dpi, which in a vector PDF shifts the fill against its frame.
"""
import os
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter

HEX_FILL = 0.86                 # drawn spot size, fraction of a pitch (web tool: spot-geometry.ts HEX_FILL)
OUTLINE_LW = 0.6                # pt, every outline in both figures
OUTLINE_MODE = os.environ.get("SWARM_OUTLINE", "lattice")   # "lattice" (web tool) | "contour" (smoothed)
OTHER_GREY = "#E3E3E3"          # spots outside the coloured set
PCT = (2, 98)                   # continuous colour range


def normalise(xy):
    """Coordinates in units of the spot pitch (median nearest-neighbour distance)."""
    xy = np.asarray(xy, float)
    pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
    return xy / pitch


def hex_cells(xy):
    """Lattice cell (Voronoi hexagon) of every spot; xy pitch-normalised. Returns (N, 6, 2) vertices."""
    tree = cKDTree(xy)
    d = xy[tree.query(xy, k=2)[1][:, 1]] - xy
    th0 = float(np.median(np.arctan2(d[:, 1], d[:, 0]) % (np.pi / 3)))
    k = np.arange(6)
    ring = (1 / np.sqrt(3)) * np.column_stack([np.cos(th0 + np.pi / 6 + k * np.pi / 3),
                                               np.sin(th0 + np.pi / 6 + k * np.pi / 3)])
    return xy[:, None, :] + ring[None, :, :]


def setup_map(ax):
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")


def draw_spots(ax, xy, cells, colors, zorder=2):
    """Filled hexagons at HEX_FILL of the lattice cell, no edge (vector)."""
    fill = xy[:, None, :] + HEX_FILL * (cells - xy[:, None, :])
    pc = PolyCollection(fill, facecolors=colors, edgecolors="none", zorder=zorder)
    ax.add_collection(pc)
    ax.autoscale_view()
    return pc


def colour_range(v):
    v = np.asarray(v, float)
    return float(np.nanpercentile(v, PCT[0])), float(np.nanpercentile(v, PCT[1]))


def _pt_per_pitch(ax):
    fig = ax.figure
    fig.canvas.draw()                                      # the aspect is applied at draw time
    bb = ax.get_window_extent(fig.canvas.get_renderer())
    return (bb.width / abs(ax.get_xlim()[1] - ax.get_xlim()[0])) * 72 / fig.dpi


def outline(ax, xy, cells, sel, color, lw=OUTLINE_LW, mode=None, zorder=5, **contour_kw):
    """Outline the spots in boolean mask `sel`. Call after all spots are drawn (the lattice ring is sized in pt)."""
    mode = mode or OUTLINE_MODE
    sel = np.asarray(sel, bool)
    if not sel.any():
        return 0
    if mode == "contour":
        return outline_contour(ax, xy, sel, color, lw=lw, zorder=zorder, **contour_kw)
    return outline_lattice(ax, cells, sel, color, lw=lw, zorder=zorder)


def outline_lattice(ax, cells, sel, color, lw=OUTLINE_LW, zorder=5):
    """Web-tool ring: boundary of the union of the selected lattice cells, moved half a line width INTO the group, so the
    line's outer edge lies on the cell boundary (the middle of the white gap) and abutting groups sit side by side."""
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    eps = 0.02                                             # closes sliver gaps from lattice jitter
    u = unary_union([Polygon(v).buffer(eps) for v in cells[sel]]).buffer(-eps, join_style=2)
    inset = (lw / 2) / _pt_per_pitch(ax)
    u = u.buffer(-inset, join_style=2, mitre_limit=2.0)
    rings = []
    for g in (u.geoms if hasattr(u, "geoms") else [u]):
        if g.is_empty:
            continue
        rings.append(np.asarray(g.exterior.coords))
        rings += [np.asarray(r.coords) for r in g.interiors]
    ax.add_collection(LineCollection(rings, colors=color, linewidths=lw, zorder=zorder,
                                     capstyle="butt", joinstyle="miter"))
    return len(rings)


def outline_contour(ax, xy, sel, color, lw=OUTLINE_LW, zorder=5, step=0.5, sigma=2.0, mult=9.0, halo=1.0):
    """Smoothed outline : spot mask on a half-pitch grid, Gaussian blur, 0.5 contour, white
    halo underneath. mult sets how far the contour reaches beyond the spots (Fig. 3 necrosis used 22)."""
    gx = np.arange(xy[:, 0].min() - 3, xy[:, 0].max() + 3, step)
    gy = np.arange(xy[:, 1].min() - 3, xy[:, 1].max() + 3, step)
    GX, GY = np.meshgrid(gx, gy)
    m = np.zeros(GX.shape)
    ii = np.round((xy[:, 0] - gx[0]) / step).astype(int); jj = np.round((xy[:, 1] - gy[0]) / step).astype(int)
    m[jj[sel], ii[sel]] = 1.0
    m = gaussian_filter(m, sigma) * mult
    if halo:
        ax.contour(GX, GY, m, levels=[0.5], colors="white", linewidths=lw + 2 * halo * lw, zorder=zorder - 1)
    ax.contour(GX, GY, m, levels=[0.5], colors=color, linewidths=lw, zorder=zorder)
    return 1


def colorbar(fig, ax, mappable, label, labelsize=6, ticksize=6, shrink=0.8, **kw):
    """Horizontal colour bar under a map, fill drawn as vector so it fills its frame exactly."""
    kw = {"location": "bottom", "fraction": 0.045, "pad": 0.02, "aspect": 22, **kw}
    cb = fig.colorbar(mappable, ax=ax, shrink=shrink, **kw)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor("face")                        # no hairline seams between the colour steps
    cb.solids.set_linewidth(0.0)
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=ticksize, width=0.4, length=1.5)
    cb.set_label(label, fontsize=labelsize)
    return cb
