import os, math
from pathlib import Path
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.font_manager as fm

BASE = Path(os.environ.get("HG_ANALYSIS_ROOT", str(Path(__file__).resolve().parent / "analysis")))
DATA_DIR = Path(os.environ.get("HG_DATA_DIR", str(Path(__file__).resolve().parents[1] / "data")))
OUT = Path(os.environ.get("HG_FIG_OUT", str(BASE / "figures" / "out")))
OFFICIAL_DIR = OUT / "official"
OUT.mkdir(parents=True, exist_ok=True)
OFFICIAL_DIR.mkdir(parents=True, exist_ok=True)

BLUE = "#1F4E79"
MBLUE = "#6C93B8"
LBLUE = "#C9D9E8"
BG_BLUE = "#EEF3F8"
RED = "#C0392B"
MRED = "#D96B5F"
LRED = "#F3D5D1"
BG_RED = "#FBF1F0"
GREY = "#8C949E"
LGREY = "#D6DAE0"
BG_GREY = "#F4F5F7"
INK = "#000000"
MIDGREY = "#3A3F46"
ZERO = "#4B525A"

MM = 1 / 25.4

STEM_MAP = {
    "Fig1_StudyDesign_v2": "Fig1",
    "Fig2_DomainMatrix": "Fig2",
    "Fig3_PairedForest": "Fig3",
    "Fig4_LocusPanels": "Fig4",
    "Fig5_ExternalReplication": "Fig5",
    "Fig6_DirectionIntervention_v2": "Fig6",
}

SHORT_TRAIT = {
    "O15_LABOUR_LONG": "long labour",
    "HERING_UNILATERAL": "unilateral inguinal hernia",
    "I9_ANGINA": "angina",
    "C3_THYROID_PAPILLARY_ADENO_EXALLC": "papillary thyroid cancer",
    "I9_CABG": "CABG",
    "H7_RETINASEPAR": "retinal layer separation",
    "C3_PROSTATE_EXALLC": "prostate cancer",
    "CD2_BENIGN_LEIOMYOMA_UTERI": "uterine leiomyoma",
    "N14_ENDOMETRIOSIS_OVARY": "endometriosis (ovary)",
    "E4_PCOS": "PCOS",
    "T1D_EARLY": "early-onset T1D",
    "ULCERPROCT": "ulcerative proctitis",
    "AB1_VIRAL_HEMOR_FEVER_NOS": "viral haemorrhagic fever NOS",
    "HERING_BILATERAL": "bilateral inguinal hernia",
    "H8_EXT_INFNAS": "external ear infection",
    "O15_GESTAT_HYPERT": "gestational hypertension",
    "POLYCYTVERA": "polycythaemia vera",
    "I9_REVASC": "coronary revascularization",
    "M13_JUVERHEU": "juvenile arthritis",
    "ALLERG_RHINITIS": "allergic rhinitis",
    "I9_PHLETHROM": "phlebitis and thrombosis",
    "THYROTOXICOSIS": "thyrotoxicosis",
}


def trait_label(pheno):
    if pheno in SHORT_TRAIT:
        return SHORT_TRAIT[pheno]
    s = str(pheno)
    for p in ("C3_", "I9_", "E4_", "O15_", "M13_", "K11_", "N14_", "H7_", "H8_", "F5_", "G6_", "J10_", "L12_", "D3_"):
        if s.startswith(p):
            s = s[len(p):]
            break
    return s.replace("_EXALLC", "").replace("_", " ").strip().lower()


def main_table_ordered():
    import pandas as pd
    m = pd.read_csv(BASE / "out/stage5_main_table.tsv", sep="\t")
    m["_t"] = m.tier.map({"anchor": 0, "control": 1}).fillna(9)
    m["_r"] = m.role.map({"pos": 0, "neg": 1})
    return m.sort_values(["_t", "symbol", "_r"]).drop(columns=["_t", "_r"]).reset_index(drop=True)


def effect_axis_name():
    import pandas as pd
    m = main_table_ordered()
    is_quant = []
    man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t").set_index("phenocode")
    for ep in m.pheno_r12:
        if ep in man.index and ep in ("BMI_IRN", "HEIGHT_IRN", "WEIGHT_IRN"):
            is_quant.append(True)
        else:
            is_quant.append(False)
    if not any(is_quant):
        return "log odds ratio per SD higher protein (95% CI)", "log odds ratio (95% CI)", True
    return "effect estimate β (95% CI)", "effect estimate β (95% CI)", False


def setup_style():
    avail = {f.name for f in fm.fontManager.ttflist}
    fam = "Arial" if "Arial" in avail else "Liberation Sans"
    mpl.rcParams.update({
        "font.family": fam,
        "font.size": 8,
        "axes.titlesize": 8.5,
        "axes.labelsize": 8.2,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.8,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "dejavusans",
        "savefig.transparent": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })


def mm_figure(w_mm, h_mm, **kwargs):
    setup_style()
    return plt.figure(figsize=(w_mm * MM, h_mm * MM), **kwargs)


def save_figure(fig, stem):
    for d, prefix in [(OUT, stem), (OFFICIAL_DIR, STEM_MAP.get(stem, stem))]:
        for ext, fmt in [("eps", "eps"), ("pdf", "pdf")]:
            fig.savefig(d / f"{prefix}.{ext}", format=fmt, dpi=600, facecolor="white")
        fig.savefig(d / f"{prefix}.png", format="png", dpi=400, facecolor="white")
    tmp = OUT / f"{stem}_raw.tiff"
    fig.savefig(tmp, format="tiff", dpi=600, facecolor="white")
    plt.close(fig)
    im = Image.open(tmp).convert("RGB")
    for d, prefix in [(OUT, stem), (OFFICIAL_DIR, STEM_MAP.get(stem, stem))]:
        im.save(d / f"{prefix}.tiff", format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    tmp.unlink(missing_ok=True)
    print("saved", stem)


def panel_label(ax, x, y, letter, fontsize=9):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=fontsize,
            fontweight="bold", va="top", ha="left", color=INK)


def fmt_p(p):
    if p is None or not (p == p):
        return "—"
    if p < 1e-300:
        return "<1e-300"
    if 0.0495 <= p < 0.05:
        return f"{p:.4f}"
    if p >= 0.001:
        return f"{p:.3f}"
    m, e = f"{float(p):.2e}".split("e")
    return f"{m}e{int(e)}"
