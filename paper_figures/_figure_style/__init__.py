import os
import matplotlib.font_manager as fm
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap

FONT_DIR = os.path.join(os.path.dirname(__file__), "fonts")
for fname in os.listdir(FONT_DIR):
    if fname.endswith(".ttf"):
        fm.fontManager.addfont(os.path.join(FONT_DIR, fname))

mpl.rcParams["mathtext.fontset"] = "custom"
mpl.rcParams["mathtext.rm"] = "Archivo"
mpl.rcParams["mathtext.it"] = "Archivo"
mpl.rcParams["mathtext.bf"] = "Archivo:bold"

SERIF = "Newsreader"
SANS = "Archivo"

PAPER = "#FFFFFF"
PANEL = "#FFFFFF"
INK = "#12151C"
INK_SOFT = "#4A5060"
GENOTYPE = "#453C82"      # branch A: paired genotype
GENOTYPE_SOFT = "#A79FD1"
GENOTYPE_FILL = "#E4E1F2"
ATLAS = "#B5651D"         # branch B: genotype-free / atlas
ATLAS_SOFT = "#E8C39A"
ATLAS_FILL = "#F5E6D3"
GRID = "#D5D9E0"
NULL_GREY = "#9DA3B0"
GOOD = "#3E7A5C"          # sparing use: confirms/replicates
BAD = "#B23A48"           # sparing use: flags a real discrepancy/artifact

# sequential colormaps for heatmap panels, branch-coded like the accent colors above
GENOTYPE_CMAP = LinearSegmentedColormap.from_list("genotype_seq", ["#F3F1FA", "#A79FD1", "#453C82", "#211C40"])
ATLAS_CMAP = LinearSegmentedColormap.from_list("atlas_seq", ["#FBF0E4", "#E8C39A", "#B5651D", "#5C300E"])

def apply_style():
    mpl.rcParams.update({
        "font.family": SANS,
        "font.size": 11,
        "text.color": INK,
        "axes.edgecolor": INK_SOFT,
        "axes.labelcolor": INK,
        "axes.facecolor": PANEL,
        "figure.facecolor": PAPER,
        "savefig.facecolor": PAPER,
        "xtick.color": INK_SOFT,
        "ytick.color": INK_SOFT,
        "axes.grid": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.fonttype": "path",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

def title_font(size=15, weight="semibold"):
    fname = {"regular": "Newsreader-Regular.ttf", "medium": "Newsreader-Medium.ttf",
             "semibold": "Newsreader-SemiBold.ttf", "italic": "Newsreader-Italic.ttf"}[weight]
    return fm.FontProperties(fname=os.path.join(FONT_DIR, fname), size=size)

def sans_font(size=10, weight="regular"):
    fname = {"regular": "Archivo-Regular.ttf", "medium": "Archivo-Medium.ttf",
             "semibold": "Archivo-SemiBold.ttf", "bold": "Archivo-Bold.ttf"}[weight]
    return fm.FontProperties(fname=os.path.join(FONT_DIR, fname), size=size)


def title_block(fig, title, subtitle, **kwargs):
    """Prints the title and subtitle as a note; not drawn on the figure."""
    print(f"[NOTE: title] {title}")
    if subtitle:
        print(f"[NOTE: subtitle] {subtitle}")


def caption(fig, text, **kwargs):
    """Prints the caption as a note; not drawn on the figure."""
    print(f"[NOTE: caption] {text}")


_COHORT_DISPLAY = {
    "ukb": "UKB", "ukb_european": "UKB-European", "gh": "G&H",
    "gh_pakistani": "G&H-Pakistani", "gh_bangladeshi": "G&H-Bangladeshi", "gh_combined": "G&H-combined",
}


import re as _re

# superscript bright/high/low/dim qualifiers (e.g. CD56^bright) via mathtext
_EXPRESSION_LEVEL_RE = _re.compile(r"(?<=[A-Za-z0-9])(bright|high|low|dim)\b")


def clean_label(s):
    """Display-format a raw identifier: 'ukb_european' -> 'UKB-European', 'NK_CD56bright' -> 'NK CD56$^{bright}$'."""
    if s in _COHORT_DISPLAY:
        return _COHORT_DISPLAY[s]
    label = str(s).replace("_", " ")
    return _EXPRESSION_LEVEL_RE.sub(r"$^{\1}$", label)
