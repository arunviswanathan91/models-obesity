# Figure S2a, S2b and their key with LMM, glmmTMB and limma on the effect-size grid.
# Uses freq_benchmark/freq_benchmark_grid_by_replicate.csv from sim_freq_grid_benchmark.ipynb.
# Writes svg/ and tiff/ (300 dpi) with each panel, the key and the combined a + b + key panel to
# new_dysfunction/paper_A4_figures/r19_simulation/S2_grid/, and zips them.
import io, json, shutil, logging
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

BASE = Path("/content/drive/MyDrive/new_dysfunction")
SIM_ROOT = BASE / "k1_validation_fine4_mount5_cpu_v1"
OUT = BASE / "paper_A4_figures" / "r19_simulation" / "S2_grid"
SVG_DIR, TIFF_DIR = OUT / "svg", OUT / "tiff"
for d in (SVG_DIR, TIFF_DIR): d.mkdir(parents=True, exist_ok=True)

# ---- r10 style
BLUE, MAGENTA, TEAL, INK, MID_GREY, GRID_GREY = "#2C5AA0", "#D81B60", "#0E7C7B", "#1F1F1F", "#6F7378", "#DCDDE0"
ORANGE, PURPLE, BROWN = "#E08A00", "#6A3D9A", "#8B5A2B"
FONT, MM = 10, 1 / 25.4
DPI = 300
mpl.rcParams.update({
    "font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "svg.fonttype": "none",
    "font.size": FONT, "axes.labelsize": FONT, "xtick.labelsize": FONT, "ytick.labelsize": FONT, "legend.fontsize": FONT,
    "axes.edgecolor": INK, "axes.linewidth": 0.9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelpad": 4, "xtick.major.size": 3.5, "ytick.major.size": 3.5, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.color": INK, "ytick.color": INK, "text.color": INK, "axes.labelcolor": INK, "legend.frameon": False,
    "grid.color": GRID_GREY, "grid.linewidth": 0.45, "figure.facecolor": "white", "savefig.facecolor": "white"})

def panel(w_mm, h_mm, left=16, bottom=13, right=3, top=2):
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
    return fig, fig.add_axes([left / w_mm, bottom / h_mm, 1 - (left + right) / w_mm, 1 - (bottom + top) / h_mm])

def fit_inside(fig, pad_in=0.02, tries=4):
    W, H = fig.get_size_inches()
    for _ in range(tries):
        fig.canvas.draw(); bb = fig.get_tightbbox(fig.canvas.get_renderer())
        l, r, b, t = max(0.0, -bb.x0), max(0.0, bb.x1 - W), max(0.0, -bb.y0), max(0.0, bb.y1 - H)
        if max(l, r, b, t) <= 0.005: return
        l, r, b, t = [v + pad_in if v > 0 else 0.0 for v in (l, r, b, t)]
        sx, sy = (W - l - r) / W, (H - b - t) / H
        for ax in fig.axes:
            p = ax.get_position(); ax.set_position([l / W + p.x0 * sx, b / H + p.y0 * sy, p.width * sx, p.height * sy])

def save(fig, name, key=False):
    if not key: fit_inside(fig)
    fig.savefig(SVG_DIR / f"{name}.svg", format="svg")
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=DPI); buf.seek(0)
    Image.open(buf).convert("RGB").save(TIFF_DIR / f"{name}.tiff", format="TIFF", compression="tiff_lzw", dpi=(DPI, DPI))
    w, h = fig.get_size_inches() / MM; plt.close(fig); print("saved", name, f"{w:.0f} x {h:.0f} mm")

# ---- data
def mean_ci(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return (v.mean(), 1.96 * v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else ((v.mean(), 0.0) if len(v) else (np.nan, np.nan))
GRID = [0.05, 0.10, 0.20, 0.30]; GS = [f"grid_{e:.2f}" for e in GRID]
P2 = pd.read_csv(SIM_ROOT / "sim2_by_replicate.csv")
fp = SIM_ROOT / "freq_benchmark" / "freq_benchmark_grid_by_replicate.csv"
if not fp.exists():
    fp = fp.with_name("freq_benchmark_grid_by_replicate_smoke.csv"); print("full grid results not found; using the smoke run")
FB = pd.read_csv(fp)
T_NAME, O_NAME = "Student-t intercept", "Orthogonal patient-effect"
def sel(model, tag):
    g = P2[P2.model.eq(model) & P2.level.eq("feature") & P2.method_tag.eq(tag) & P2.scenario.isin(GS)]
    return g[g.converged.astype(bool)].rename(columns={"true": "ntrue"})
def freq(m):
    return FB[FB.method.eq(m) & FB.level.eq("feature") & FB.scenario.isin(GS)].rename(columns={"unadj_true": "ntrue"})
SERIES = [(T_NAME, sel("hc_t", "hdi")), (O_NAME, sel("published", "hdi")), ("glmmTMB", freq("glmmtmb_t")), ("LMM", freq("lmer")),
          ("limma", freq("limma")), ("OLS", sel("ols", "unadj")), ("OLS + BH", sel("ols", "bh"))]
COL = {T_NAME: MAGENTA, O_NAME: TEAL, "glmmTMB": PURPLE, "LMM": ORANGE, "limma": BROWN, "OLS": "#4A4A4A", "OLS + BH": BLUE}
LS = {T_NAME: "-", O_NAME: "-", "glmmTMB": "-", "LMM": "-.", "limma": (0, (5, 1.5, 1, 1.5, 1, 1.5)), "OLS": ":", "OLS + BH": "--"}
SHOW = {"power": [T_NAME, O_NAME, "glmmTMB", "LMM", "OLS", "OLS + BH"],          # limma power matches LMM
        "coverage": [T_NAME, O_NAME, "glmmTMB", "LMM", "limma", "OLS"]}

# ---- S2a power, S2b coverage (66 x 56 mm each, as in the r10 layout)
VAL = {}
for slot, what, ylabel, ylim in [("p01", "power", "Power", (0, 1.02)), ("p02", "coverage", "Coverage", (0.4, 1.0))]:
    fig, ax = panel(66, 56); ax.grid(axis="y", color=GRID_GREY, linewidth=0.45, zorder=0); ax.set_axisbelow(True)
    for name, g in SERIES:
        if name not in SHOW[what]: continue
        vals, cis = [], []
        for gs in GS:
            gg = g[g.scenario.eq(gs)]
            if what == "power":
                vals.append(gg.ntrue.sum() / gg.n_nonnull.sum() if gg.n_nonnull.sum() else np.nan)
                cis.append(mean_ci(gg.ntrue / gg.n_nonnull.replace(0, np.nan))[1])
            else:
                m, ci = mean_ci(gg.coverage); vals.append(m); cis.append(ci)
        vals, cis = np.array(vals), np.nan_to_num(np.array(cis))
        ax.fill_between(GRID, vals - cis, vals + cis, color=COL[name], alpha=0.22, lw=0, zorder=1)
        ax.plot(GRID, vals, color=COL[name], lw=1.4, ls=LS[name], marker="o", ms=3.2, zorder=3)
        VAL[(what, name)] = np.round(vals, 3)
    if what == "coverage": ax.axhline(0.95, color=INK, ls=":", lw=0.9, zorder=1)
    ax.set_xticks(GRID, ["0.05", "0.1", "0.2", "0.3"]); ax.set_xlim(0.03, 0.32); ax.set_ylim(*ylim)
    ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v * 100:.0f}%"))
    ax.set_xlabel("Mean true effect (SD per BMI SD)"); ax.set_ylabel(ylabel)
    save(fig, f"S2_{slot}_grid_{what}")

# ---- key (46 x 56 mm)
names = [T_NAME, O_NAME, "glmmTMB", "LMM", "limma", "OLS", "OLS + BH"]
labels = [T_NAME, "Orthogonal\npatient-effect", "glmmTMB (95% CI)", "LMM (95% CI)", "limma (95% CI)", "OLS (95% CI)", "OLS +\nBenjamini–Hochberg"]
fig = plt.figure(figsize=(46 * MM, 56 * MM))
fig.legend([Line2D([], [], color=COL[n], ls=LS[n], lw=1.5) for n in names] + [Patch(color=MID_GREY, alpha=0.4), Line2D([], [], color=INK, ls=":", lw=0.9)],
           labels + ["±1.96 Monte\nCarlo SE", "Nominal 95%"], loc="center", frameon=False, handlelength=1.8, labelspacing=0.4, handletextpad=0.5, borderaxespad=0)
save(fig, "S2_k01_key_lines", key=True)

print("\nvalue at 0.05, 0.10, 0.20, 0.30 SD:")
for (what, name), v in VAL.items(): print(f"  {what:8s} {name:28s} {v}")

# ---- combined panel: a, b and the key side by side (186 x 56 mm), SVG + 300-dpi TIFF
import copy, zipfile
from lxml import etree
from PIL import ImageDraw, ImageFont
import matplotlib.font_manager as fm
SVG_NS = "http://www.w3.org/2000/svg"
PARTS = [("S2_p01_grid_power", 0, 66, "a"), ("S2_p02_grid_coverage", 70, 66, "b"), ("S2_k01_key_lines", 140, 46, None)]
W_MM, H_MM, TOP = 186, 60, 4      # 4 mm strip on top for the panel letters
root = etree.Element(f"{{{SVG_NS}}}svg", nsmap={None: SVG_NS}, width=f"{W_MM}mm", height=f"{H_MM}mm", viewBox=f"0 0 {W_MM} {H_MM}", version="1.1")
etree.SubElement(root, f"{{{SVG_NS}}}rect", x="0", y="0", width=str(W_MM), height=str(H_MM), fill="white")
for name, x, w, letter in PARTS:
    p = etree.parse(str(SVG_DIR / f"{name}.svg")).getroot()
    g = etree.SubElement(root, f"{{{SVG_NS}}}svg", x=str(x), y=str(TOP), width=str(w), height="56", viewBox=p.get("viewBox"))
    for ch in p: g.append(copy.deepcopy(ch))
    if letter:
        t = etree.SubElement(root, f"{{{SVG_NS}}}text", x=str(x + 1), y="4.5")
        t.set("style", "font-family: Arial, 'Liberation Sans', sans-serif; font-size: 3.53px; font-weight: bold; fill: #000000"); t.text = letter
(SVG_DIR / "S2_ab_grid_panel.svg").write_bytes(etree.tostring(root, xml_declaration=True, encoding="utf-8"))
px = lambda mm: int(round(mm / 25.4 * DPI))
page = Image.new("RGB", (px(W_MM), px(H_MM)), "white"); d = ImageDraw.Draw(page)
fnt = ImageFont.truetype(fm.findfont(fm.FontProperties(family=["Arial", "Liberation Sans", "DejaVu Sans"], weight="bold")), size=int(round(10 / 72 * DPI)))
for name, x, w, letter in PARTS:
    page.paste(Image.open(TIFF_DIR / f"{name}.tiff").convert("RGB"), (px(x), px(TOP)))
    if letter: d.text((px(x + 1), px(0.6)), letter, font=fnt, fill="black")
page.save(TIFF_DIR / "S2_ab_grid_panel.tiff", format="TIFF", compression="tiff_lzw", dpi=(DPI, DPI))
print("saved S2_ab_grid_panel (combined a, b, key)")

# ---- zip svg/ and tiff/ and download
zp = OUT / "S2_grid_figures.zip"
with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
    for folder in (SVG_DIR, TIFF_DIR):
        for f in sorted(folder.glob("*")): z.write(f, f"{folder.name}/{f.name}")
print("zip:", zp)
try:
    from google.colab import files; files.download(str(zp))
except ImportError:
    pass
