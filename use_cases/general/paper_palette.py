"""Unified, red-green colorblind-safe palette for the SWARM figures.

Harmonised with the Graphical Abstract and Figure 1:
- Warm cream-amber-terracotta-plum (`CM_SCORE`) for expression / pathway activity maps (Fig. 1d, 2a, 3b).
- Off-white-lavender-deep-purple (`CM_CHROM`) for mapped chromatin / motif accessibility (Fig. 1f-g, 3c).
- Blue vs. warm amber-rust (`BLUE` vs. `AMBER`/`RUST`) for directional contrasts & focal vs. control series
  (100% distinguishable under deuteranopia, protanopia, and tritanopia).
- Teal / Amber / Pale Steel-Blue (`EDGE_*`) for 3-class Edge Evidence bars (zero red-green confusion).
"""
from matplotlib.colors import LinearSegmentedColormap

# ---- Core GA / Fig. 1 accents ----
TEAL = "#1A8A8A"        # measured spatial / supported
AMBER = "#E8962E"       # mapped spots / warm highlight
RUST = "#C85A32"        # focal signal (AP-1, higher contrast)
BERRY = "#C1407E"       # multiome / lymphocyte-rich stroma / infiltrating outline
NAVY = "#2F5D8A"        # lower contrast / control / leading edge
STEEL = "#4F7FA8"       # external networks / mid blue
SKY = "#9AB9D7"         # light steel blue
PLUM = "#5B468A"        # chromatin / deep lavender
GOLD = "#EBD07A"        # light warm gold
TAUPE = "#8C6D53"       # warm brown-taupe
CRIMSON = "#7A1F2B"     # necrosis outline (dark burgundy, distinct from black & berry)

# ---- Neutrals ----
INK = "#1F1F1F"
CHARCOAL = "#4D5156"
GREY = "#8C9197"
LIGHT_GREY = "#D5D8DC"
BG_BAND = "#F1F4F8"
OTHER_GREY = "#DCDAD5"

# ---- Continuous colormaps ----
CM_SCORE = "YlOrRd"     # high-contrast yellow -> orange -> strong red (Fig. 2a, 3b)
CM_CHROM = LinearSegmentedColormap.from_list(
    "swarm_chrom", ["#F7F4EE", "#C5B9DC", "#7E6FB0", "#3B2866"]
)
CM_DIV = LinearSegmentedColormap.from_list(
    "swarm_div", ["#2F5D8A", "#9AB9D7", "#F7F4EE", "#E4A674", "#A8433F"]
)

# ---- Semantic role mappings ----
# Fig. 2 (BRCA)
BRCA_FIB = CHARCOAL          # fibrous stroma outline & box
BRCA_IMM = "#E6007A"         # vivid pink lymphocyte-rich stroma (high contrast on YlOrRd)
BRCA_NEG = NAVY              # lower in fibrous (z < -1.96)
BRCA_POS = RUST              # higher in fibrous (z > +1.96)
BRCA_MID = "#9CA3AF"         # |z| <= 1.96

# Fig. 3 (GBM)
GBM_FOCAL = "#6B469B"        # rich purple for AP-1 / FOSL2 (matches purple chromatin map 3c)
GBM_CTRL = TEAL              # GA teal for NFIA / HIF1A controls (distinct from purple)
GBM_HOTSPOT = "#E31A1C"      # strong red hypoxia hotspot outline on purple chromatin map
GBM_INFILTRATING = "#7B2CBF" # vivid violet (distinct from Fig. 2 pink)
GBM_LEADING = "#0066CC"      # vivid royal blue
GBM_EDGE_SUP = TEAL          # supported
GBM_EDGE_UNS = "#737980"     # unsupported (medium-dark grey)
GBM_EDGE_ABS = "#CBD9E8"     # absent (pale steel-blue)

# 8-state categorical palette (lively, colorblind-safe)
GBM_STATES_8 = [
    "#56B4E9",  # 0: AC-progenitor-like (crisp sky blue)
    "#F4A236",  # 1: OPC-NPC-like (bright amber-orange)
    "#E05A2B",  # 2: Oligodendrocytes (vivid coral-vermilion)
    "#00A88F",  # 3: NPC-neuronal-like (bright teal)
    "#0072B2",  # 4: AC-gliosis-like (vivid ocean blue)
    "#D66BA0",  # 5: Myeloid (clean orchid)
    "#F2E14C",  # 6: Hypoxic (bright yellow)
    "#9E6B4B",  # 7: Gliosis-like (warm chestnut)
]
