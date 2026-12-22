# Figure 2 and Figure S2 (simulation) with the frequentist comparators (LMM, glmmTMB, limma).
# Reads new_dysfunction/ on Drive; writes panels, A4 pages and simulation_figures_r19.zip to
# new_dysfunction/paper_A4_figures/r19_simulation/.
import os, sys, subprocess, importlib
from google.colab import drive
drive.mount("/content/drive")
subprocess.run("apt-get -qq install -y fonts-liberation > /dev/null", shell=True)
os.makedirs("/content/r19", exist_ok=True); os.chdir("/content/r19")
if "/content/r19" not in sys.path: sys.path.insert(0, "/content/r19")
import matplotlib.font_manager as _fm; _fm._load_fontmanager(try_read_cache=False)

# ---------------- 1. shared helpers (r10 fig_common.py with comparator colours) ----------------
FIG_COMMON = r'''import io, json, shutil, time
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image

BASE = Path("/content/drive/MyDrive/new_dysfunction")
SENS = BASE / "normalized_state_bhm_ri_hc_v1"
ROOT = SENS / "_primary_sensitivity"
PRIM = ROOT / "_primary_summaries"
PPCR = ROOT / "_ppc_reports"
SIM_ROOT = BASE / "k1_validation_fine4_mount5_cpu_v1"
ARCH = {"immune_coarse": "v2p2_g1_fixed_ctnu", "immune_fine": "v2p1c_g1_fixed_gnu", "nonimmune": "v2p1c_g1_fixed_gnu"}
FAMS = ["immune_coarse", "immune_fine", "nonimmune"]
FAM_LABEL = {"immune_coarse": "Immune coarse", "immune_fine": "Immune fine", "nonimmune": "Non-immune"}
FAM_PREFIX = {"immune_coarse": "C", "immune_fine": "F", "nonimmune": "N"}
ALLREF = {"immune_coarse": "allprofiles_long", "immune_fine": "allprofiles", "nonimmune": "allprofiles_ta995"}
RS_ALL = {"immune_coarse": "readscale_all", "immune_fine": "readscale_all_long", "nonimmune": "readscale_all"}
INT_WIDE = {"immune_coarse": "int_wide", "immune_fine": "int_wide", "nonimmune": "int_wide_ta995"}

OUT = BASE / "paper_A4_figures" / "r19_simulation"
TIFF_DIR, SVG_DRIVE = OUT / "tiff", OUT / "svg"
SVG_LOCAL = Path("/content/r19_svg")
for d in (TIFF_DIR, SVG_DRIVE, SVG_LOCAL):
    d.mkdir(parents=True, exist_ok=True)
MANIFEST, VALUES = OUT / "manifest.csv", OUT / "values.json"

BLUE, LIGHT_BLUE, MAGENTA, LIGHT_MAGENTA, TEAL = "#2C5AA0", "#A9BEDF", "#D81B60", "#F2B6CB", "#0E7C7B"
INK, MID_GREY, BAND_GREY, GRID_GREY, EMPTY_CELL, ZEBRA = "#1F1F1F", "#6F7378", "#E8E8EA", "#DCDDE0", "#FAF9F6", "#F4F4F6"
GREY, LINE = MID_GREY, "#B9BCC2"
ORANGE, PURPLE, BROWN = "#E08A00", "#6A3D9A", "#8B5A2B"  # LMM, glmmTMB, limma
FAM_COLOR = {"immune_coarse": BLUE, "immune_fine": MAGENTA, "nonimmune": TEAL}
DIVERGING = mpl.colors.LinearSegmentedColormap.from_list("bmi_diverging", [BLUE, "#FFFFFF", MAGENTA])
FONT = 10
SIZE = {"value": 9, "axis_line": 0.9, "grid_line": 0.45, "interval_line": 1.9, "zero_line": 1.0, "marker": 32}
EFFECT_LABEL = "Change in pathway score (SD)\nper 5 kg/m² higher BMI"
CONTRAST_LABEL = "Group difference in\npathway score (SD)"
EFFECT_SHORT = "Change in score (SD)\nper 5 kg/m²"
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "svg.fonttype": "none",
    "font.size": FONT, "axes.labelsize": FONT, "xtick.labelsize": FONT, "ytick.labelsize": FONT, "legend.fontsize": FONT,
    "axes.edgecolor": INK, "axes.linewidth": SIZE["axis_line"], "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelpad": 4, "xtick.major.size": 3.5, "ytick.major.size": 3.5, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.color": INK, "ytick.color": INK, "text.color": INK, "axes.labelcolor": INK, "legend.frameon": False,
    "grid.color": GRID_GREY, "grid.linewidth": SIZE["grid_line"], "figure.facecolor": "white", "savefig.facecolor": "white"})
mpl.rcParams["font.family"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
import logging; logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
MM = 1 / 25.4

def panel(w_mm, h_mm, left=16, bottom=13, right=3, top=3):
    """Figure drawn at its final size; margins (mm) hold tick and axis labels. No titles."""
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
    ax = fig.add_axes([left / w_mm, bottom / h_mm, 1 - (left + right) / w_mm, 1 - (bottom + top) / h_mm])
    return fig, ax

def style_axis(ax, grid_axis="x"):
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(SIZE["axis_line"]); ax.spines[side].set_color(INK)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID_GREY, linewidth=SIZE["grid_line"], zorder=0); ax.set_axisbelow(True)

def row_axis(ax):
    """Forest-style y axis: no spine, no ticks."""
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0, pad=4)

def zebra(ax, ys, half=0.5, horizontal=True):
    for k, y in enumerate(ys):
        if k % 2 == 0:
            (ax.axhspan if horizontal else ax.axvspan)(y - half, y + half, color=ZEBRA, zorder=0, lw=0)

def dir_colors(mean):
    return np.where(np.asarray(mean, float) >= 0, MAGENTA, BLUE)

def points(ax, x, y, colors, filled, marker="o", size=None):
    """v4 markers: filled with a white edge for strong directional evidence, open otherwise."""
    size = size or SIZE["marker"]
    x, y, colors, filled = (np.asarray(v) for v in (x, y, colors, filled))
    filled = filled.astype(bool)
    if filled.any():
        ax.scatter(x[filled], y[filled], s=size, c=colors[filled], marker=marker, edgecolor="white", linewidth=0.7, zorder=4)
    if (~filled).any():
        ax.scatter(x[~filled], y[~filled], s=size, facecolor="white", edgecolor=colors[~filled], marker=marker,
                   linewidth=1.2, zorder=4)

def strong(p):
    p = np.asarray(p, float); return (p >= 0.95) | (p <= 0.05)

def forest(ax, y, mean, lo, hi, p, lw=None, colors=None, marker="o", size=None):
    colors = dir_colors(mean) if colors is None else np.asarray(colors)
    ax.hlines(y, lo, hi, colors=colors, linewidth=lw or SIZE["interval_line"], zorder=2, capstyle="round")
    points(ax, mean, y, colors, strong(p), marker=marker, size=size)

def symmetric_span(*arrays, pad=1.1):
    v = np.concatenate([np.asarray(a, float).ravel() for a in arrays]); v = v[np.isfinite(v)]
    return float(np.max(np.abs(v)) * pad) if len(v) else 1.0

def right_column(ax, y, texts, header=None, colors=None, x=1.02):
    for k, (yy, t) in enumerate(zip(y, texts)):
        ax.text(x, yy, t, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=SIZE["value"],
                color=INK if colors is None else colors[k])
    if header:
        ax.text(x, 1.0, header, transform=ax.transAxes, ha="left", va="bottom", fontsize=SIZE["value"], color=MID_GREY)

def evidence_handles():
    def h(color, filled, label):
        return Line2D([0], [0], color=color, lw=SIZE["interval_line"], marker="o", markersize=6,
                      markerfacecolor=color if filled else "white", markeredgecolor="white" if filled else color,
                      markeredgewidth=0.7 if filled else 1.2, label=label)
    return [h(MAGENTA, True, "Positive posterior mean, P(>0) ≥ 0.95"), h(MAGENTA, False, "Positive posterior mean, P(>0) < 0.95"),
            h(BLUE, True, "Negative posterior mean, P(>0) ≤ 0.05"), h(BLUE, False, "Negative posterior mean, P(>0) > 0.05")]

def _manifest_upsert(row):
    m = pd.read_csv(MANIFEST) if MANIFEST.exists() else pd.DataFrame()
    if len(m):
        m = m[~((m.figure == row["figure"]) & (m.slot == row["slot"])) & (m.file != row["file"])]
    pd.concat([m, pd.DataFrame([row])], ignore_index=True).to_csv(MANIFEST, index=False)

def fit_inside(fig, pad_in=0.02, tries=4):
    """PowerPoint clips an SVG at its canvas edge; pull every axes inward until all drawn content (tick labels,
    rotated labels, colour-bar text) lies inside the canvas. Size of the canvas (= slot) is unchanged."""
    W, H = fig.get_size_inches()
    for _ in range(tries):
        fig.canvas.draw(); bb = fig.get_tightbbox(fig.canvas.get_renderer())
        l, r = max(0.0, -bb.x0), max(0.0, bb.x1 - W); b, t = max(0.0, -bb.y0), max(0.0, bb.y1 - H)
        if max(l, r, b, t) <= 0.005:
            return True
        l, r, b, t = [v + pad_in if v > 0 else 0.0 for v in (l, r, b, t)]
        sx, sy = (W - l - r) / W, (H - b - t) / H
        for ax in fig.axes:
            p = ax.get_position()
            ax.set_position([l / W + p.x0 * sx, b / H + p.y0 * sy, p.width * sx, p.height * sy])
    print(f"WARNING: content still outside the canvas after {tries} passes")
    return False

def save(fig, figure, slot, stem, source, kind="panel"):
    name = f"{figure}_{slot}_{stem}"
    if kind != "key" and not str(stem).endswith("schematic"):
        fit_inside(fig)
    svg = SVG_LOCAL / f"{name}.svg"
    fig.savefig(svg, format="svg")
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=600); buf.seek(0)
    Image.open(buf).convert("RGB").save(TIFF_DIR / f"{name}.tiff", format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    shutil.copy2(svg, SVG_DRIVE / svg.name)
    w, h = fig.get_size_inches() / MM
    plt.close(fig)
    _manifest_upsert(dict(figure=figure, slot=slot, kind=kind, file=svg.name, tiff=f"{name}.tiff",
                          width_mm=round(w, 2), height_mm=round(h, 2), source=str(source), created=time.strftime("%Y-%m-%d %H:%M")))
    print("saved", svg.name, f"{w:.0f} x {h:.0f} mm")

def save_key(figure, slot, stem, handles, labels, w_mm, h_mm, ncol=1, source="key"):
    """Key drawn inside its own box: columns are reduced until the key fits the width (PowerPoint crops anything outside)."""
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
    for n in range(min(ncol, len(labels)), 0, -1):
        leg = fig.legend(handles, labels, loc="center", ncol=n, frameon=False, handlelength=1.8, handleheight=0.9,
                         columnspacing=1.2, handletextpad=0.5, labelspacing=0.45, borderaxespad=0)
        fig.canvas.draw(); bb = leg.get_window_extent()
        if bb.width <= fig.bbox.width * 0.98 or n == 1:
            break
        leg.remove()
    if bb.width > fig.bbox.width * 0.98 or bb.height > fig.bbox.height * 0.98:
        print(f"WARNING {figure} {slot}: key {bb.width / fig.dpi / MM:.0f} x {bb.height / fig.dpi / MM:.0f} mm "
              f"does not fit its {w_mm} x {h_mm} mm box; enlarge the slot in cell 3")
    save(fig, figure, slot, stem, source, kind="key")

def save_colorbar(figure, slot, stem, cmap, vmin, vmax, label, w_mm, h_mm, vertical=True):
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
    cax = fig.add_axes([0.08, 0.06, 0.16, 0.88] if vertical else [0.15, 0.62, 0.7, 0.22])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(vmin, vmax), cmap=cmap), cax=cax,
                      orientation="vertical" if vertical else "horizontal")
    cb.outline.set_linewidth(0.9); cb.ax.tick_params(length=3, width=0.8, labelsize=FONT)
    cb.set_label(label, fontsize=FONT, labelpad=6)
    fit_inside(fig); save(fig, figure, slot, stem, "colourbar", kind="key")

def set_value(**kw):
    v = json.loads(VALUES.read_text()) if VALUES.exists() else {}
    for k, x in kw.items():
        v[k] = float(x) if isinstance(x, np.floating) else int(x) if isinstance(x, np.integer) else x
    VALUES.write_text(json.dumps(v, indent=2, ensure_ascii=False))

CT_NAMES = {"CD4+ T CELLS": "CD4⁺ T cells", "CD8_T_GENERAL": "CD8⁺ T cells", "CD8_T_EXHAUSTED": "Exh. CD8⁺ T",
            "CD4_T_REGULATORY": "Regulatory T", "T_CELLS": "T cells", "T_GAMMA_DELTA": "γδ T cells",
            "B_CELLS": "B cells", "B_CELLS_NAIVE": "Naive B cells", "NK_CELLS": "NK cells", "BASOPHILS": "Basophils",
            "DENDRITIC_CELLS": "Dendritic cells", "MDC": "mDC", "PDC": "pDC", "TAM": "TAM", "MONOCYTES": "Monocytes",
            "MONOCYTE_CLASSICAL": "Class. mono.", "MONOCYTE_NON_CLASSICAL": "Non-class. mono.",
            "ADIPOCYTES": "Adipocytes", "NORMAL_DUCTAL": "Normal ductal", "STELLATE": "Stellate", "TUMOR_EPITHELIAL": "Tumour epithelial"}
def ct_label(name, prefix=None):
    raw = str(name).split("||")[-1]
    lab = CT_NAMES.get(raw, raw.replace("_", " ").capitalize())
    return f"{prefix}: {lab}" if prefix else lab

def sig_label(feature):
    return str(feature).split("||")[-1].replace("_Signature", "").replace("_", " ")

def celltype_order():
    out = []
    for fam in FAMS:
        out += [(fam, x) for x in pd.read_csv(PRIM / f"{fam}_celltype.csv").celltype]
    return out

def block_positions(order, gap=1.0):
    pos, x, prev = [], 0.0, None
    for fam, _ in order:
        if prev is not None and fam != prev:
            x += gap
        pos.append(x); x += 1.0; prev = fam
    return np.array(pos)

def load_primary():
    PF = pd.concat([pd.read_csv(PRIM / f"{f}_feature.csv").assign(family=f) for f in FAMS], ignore_index=True)
    PC = pd.concat([pd.read_csv(PRIM / f"{f}_celltype.csv").assign(family=f) for f in FAMS], ignore_index=True)
    PF["celltype"] = PF.feature.str.split("||", regex=False).str[:2].str.join("||")
    PF["signature"] = PF.feature.map(sig_label)
    return PF, PC

def load_sim2(refresh=False):
    """Per-replicate metrics from SIM_ROOT/tasks_v2; cached as sim2_by_replicate.csv."""
    cache = SIM_ROOT / "sim2_by_replicate.csv"
    if cache.exists() and not refresh:
        return pd.read_csv(cache)
    rows = []
    for p in sorted((SIM_ROOT / "tasks_v2").glob("*.json")):
        r = json.loads(p.read_text()); base = dict(scenario=r["scenario"], model=r["model"], replicate=r["replicate"])
        if r["model"] in ("ols", "ols_group"):
            blocks = [(None, r["feature"])] if r["model"] == "ols" else list(r["feature"].items())
            for contrast, m in blocks:
                for tag in ("unadj", "bh"):
                    rows.append(dict(base, level="feature", contrast=contrast, method_tag=tag, converged_first=True, converged=True,
                                     coverage=m["coverage"] if tag == "unadj" else np.nan, width=m["mean_width"] if tag == "unadj" else np.nan,
                                     rmse=m["rmse"], false=m[f"{tag}_false"], n_null=m["n_null"], true=m[f"{tag}_true"],
                                     n_nonnull=m["n_nonnull"], calls=m[f"{tag}_calls"], minutes=0.0))
            continue
        a = r["attempts"][r["final_attempt"]]
        for level in ("feature", "celltype"):
            blocks = list(a[level].items()) if r["model"] == "group_t" else [(None, a[level])]
            for contrast, m in blocks:
                rows.append(dict(base, level=level, contrast=contrast, method_tag="hdi", converged_first=r["converged_first"],
                                 converged=r["converged"], coverage=m["coverage"], width=m["mean_width"], rmse=m["rmse"],
                                 false=m["false_calls"], n_null=m["n_null"], true=m["true_calls"], n_nonnull=m["n_nonnull"],
                                 calls=m["n_calls"], minutes=r["minutes"], n_attempts=len(r["attempts"])))
    df = pd.DataFrame(rows); df.to_csv(cache, index=False); return df

def hc_t_by_replicate(scenarios):
    """First-study Student-t rows in the same shape as load_sim2() (feature and cell-type levels)."""
    M = pd.read_csv(SIM_ROOT / "task_metrics_verified.csv"); H = M[M.model.eq("hc_t") & M.scenario.isin(scenarios)]
    out = []
    for level in ("feature", "celltype"):
        f = lambda c: H[f"final_{level}_{c}"].to_numpy()
        out.append(pd.DataFrame(dict(scenario=H.scenario.to_numpy(), model="hc_t", replicate=H.replicate.to_numpy(), level=level,
                                     contrast=None, method_tag="hdi", converged_first=H.converged_first.to_numpy(),
                                     converged=H.converged_final.to_numpy(), coverage=f("coverage"), width=f("mean_width"),
                                     rmse=f("rmse"), false=f("false_calls"), n_null=f("n_null"), true=f("true_calls"),
                                     n_nonnull=f("n_nonnull"), calls=f("n_calls"))))
    return pd.concat(out, ignore_index=True)

PUB = BLUE
T_NAME, O_NAME = "Student-t intercept", "Orthogonal patient-effect"
METHOD_STYLE = {T_NAME: (MAGENTA, "o"), O_NAME: (BLUE, "o"), "OLS": (INK, "^"), "OLS + BH": (INK, "v"),
                "Composite": (MID_GREY, "D"), "Group model": (TEAL, "o"), "OLS by group": (INK, "^"), "OLS by group + BH": (INK, "v"),
                "One-factor": (MID_GREY, "^")}
SLUG = {T_NAME: "t", O_NAME: "orth", "OLS": "ols", "OLS + BH": "bh"}

MO = BASE / "multiomics_extensions"
R_DIR = MO / "rna_protein_original_signatures_v2/shards_4/aggregate/publication/056205a4e2ca"
P_DIR = MO / "protein_ptm_paired_v2/publication/2687095c8b4e1e44/shards_4/aggregate"
DA_DIR = P_DIR / "deeper_analysis_20260925T152006651162Z" / "tables"
X_DIR = BASE / "paper_A4_figures/PTM_Extended_Figures_20261004T161611_905289Z/tables"
B_DIR = BASE / "paper_A4_figures/bulk_PTM_plotting/PDAC_Bulk_PTM_Plots_20261011T215214_372590Z/tables"
DRIVERS = BASE / "paper_A4_figures/headline_gene_drivers_student_t"
TABLES = OUT / "tables"; TABLES.mkdir(parents=True, exist_ok=True)
PTM_UNIT = "Change (SD) per 5 kg/m²\nwithin plex"
RP_UNIT = "Change (SD) per 5 kg/m²"
ASSAY_LABEL = {"phospho": "Phosphosites", "glyco": "Glycoforms"}
ASSAY_COLOR = {"phospho": BLUE, "glyco": MAGENTA}

def rd(path, **kw):
    """CSV reader that keeps literal strings such as 'null' (a scenario name) instead of turning them into NaN."""
    return pd.read_csv(path, keep_default_na=False, na_values=[""], low_memory=False, **kw)

def tb(s):
    return pd.Series(s).astype(str).str.strip().str.lower().isin(["true", "1", "1.0"]).to_numpy()

def hdi_forest(ax, y, mean, lo, hi, excl, colors=None, marker="o", size=None, lw=None):
    """Forest row for HDI-based outputs: filled marker when the 95% HDI excludes zero, open otherwise."""
    colors = dir_colors(mean) if colors is None else np.asarray(colors)
    ax.hlines(y, lo, hi, colors=colors, linewidth=lw or SIZE["interval_line"], zorder=2, capstyle="round")
    points(ax, mean, y, colors, np.asarray(excl, bool), marker=marker, size=size)

def hdi_handles(pos="Positive, 95% HDI excludes zero", neg="Negative, 95% HDI excludes zero"):
    def h(color, filled, label):
        return Line2D([0], [0], color=color, lw=SIZE["interval_line"], marker="o", markersize=6,
                      markerfacecolor=color if filled else "white", markeredgecolor="white" if filled else color,
                      markeredgewidth=0.7 if filled else 1.2, label=label)
    return [h(MAGENTA, True, pos), h(BLUE, True, neg), h(MID_GREY, False, "95% HDI includes zero")]

def programme_labels():
    """RNA–protein gene sets: label from the first source signature; number of source features sharing the gene set."""
    cov = rd(R_DIR / "inputs_used" / "coverage.csv")
    cov = cov[tb(cov.included)]
    lab, n = {}, cov.groupby("programme").size().to_dict()
    for r in cov.itertuples():
        lab.setdefault(r.programme, f"{FAM_PREFIX[r.family]}: {ct_label(r.CellType)} · {sig_label(r.Signature)}")
    return lab, n

def rp_effects():
    """Primary RNA–protein effects, one row per gene set and quantity."""
    e = rd(R_DIR / "results" / "all_effects_95HDI.csv"); e = e[e.variant.eq("primary")].copy()
    e["excl"] = (e.hdi_95_lower > 0) | (e.hdi_95_upper < 0)
    return e

def ptm_primary():
    """Primary protein–PTM fits: PTM_given_Protein term bmi_5_within, every eligible feature (1,648) with diagnostics."""
    a = rd(DA_DIR / "all_primary_features.csv")
    a["adequate"] = tb(a.numerical_checks_pass); a["excl"] = tb(a.hdi_excludes_zero)
    a["lfsr"] = np.minimum(a.probability_positive, 1 - a.probability_positive)
    return a

def site_label(gene, feature_id):
    """Phosphosite 'GENE S252'; glycoform 'GENE N2H5F0S0' (glycan composition, no peptide)."""
    f = str(feature_id)
    if "-N" in f and "[" in f:
        comp = f.rsplit("-", 1)[-1]; comp = comp[:-2] if comp.endswith("G0") else comp
        return f"{gene} {comp}"
    return f"{gene} {f.rsplit('_', 1)[-1]}"

def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h

def group_bands(ax, y, groups, color="#F7F7F8"):
    """Very light grey band behind every other group of rows (e.g. analysis blocks), instead of per-row stripes."""
    y = np.asarray(y, float); groups = list(groups); k = 0; start = 0
    for i in range(1, len(groups) + 1):
        if i == len(groups) or groups[i] != groups[start]:
            if k % 2 == 0:
                ax.axhspan(y[i - 1] - 0.5, y[start] + 0.5, color=color, zorder=0, lw=0)
            k += 1; start = i

def heat(ax, values, vmax, row_labels, col_labels, rings=None, crosses=None, row_colors=None, col_rotation=90, fontsize=None,
         cmap=None, vmin=None, text_fmt=None, col_breaks=()):
    """The single heatmap style of the paper (as Figure 3): diverging blue–white–pink, off-white empty cells,
    thin grey cell grid, white rings for marked cells, black frame."""
    v = np.asarray(values, float); n_r, n_c = v.shape; fs = fontsize or FONT - 1
    ax.set_facecolor(EMPTY_CELL)
    cm = cmap or DIVERGING; lo = -vmax if vmin is None else vmin
    ax.imshow(np.ma.masked_invalid(v), cmap=cm, vmin=lo, vmax=vmax, aspect="equal", interpolation="nearest", extent=(0, n_c, n_r, 0))
    ax.set_anchor("NW")
    if text_fmt:
        for r in range(n_r):
            for c in range(n_c):
                if np.isfinite(v[r, c]):
                    dark = (v[r, c] - lo) / (vmax - lo) > 0.75 or (v[r, c] - lo) / (vmax - lo) < 0.12 and cm is DIVERGING
                    ax.text(c + 0.5, r + 0.5, text_fmt.format(v[r, c]), ha="center", va="center", fontsize=SIZE["value"],
                            color="white" if dark else INK, zorder=6)
    for b in col_breaks:
        ax.axvline(b, color=INK, lw=0.9, zorder=6)
    for (mask, kind) in [(rings, "ring"), (crosses, "cross")]:
        if mask is None: continue
        m = np.asarray(mask, bool)
        for r, c in zip(*np.where(m)):
            if kind == "ring":
                ax.add_patch(mpatches.Circle((c + 0.5, r + 0.5), 0.22, facecolor="white", edgecolor=INK, lw=0.7, zorder=5))
            else:
                ax.plot([c + 0.3, c + 0.7], [r + 0.3, r + 0.7], color=INK, lw=0.9, zorder=5)
                ax.plot([c + 0.3, c + 0.7], [r + 0.7, r + 0.3], color=INK, lw=0.9, zorder=5)
    ax.set_xticks(np.arange(n_c + 1), minor=True); ax.set_yticks(np.arange(n_r + 1), minor=True)
    ax.grid(which="minor", color="#9A9DA2", linewidth=0.3); ax.tick_params(which="both", length=0, pad=2)
    ax.set_xticks(np.arange(n_c) + 0.5, col_labels, rotation=col_rotation, ha="center" if col_rotation == 90 else "right", fontsize=fs)
    ax.set_yticks(np.arange(n_r) + 0.5, row_labels, fontsize=fs, fontweight="bold")
    if row_colors is not None:
        for lab, c in zip(ax.get_yticklabels(), row_colors): lab.set_color(c)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.9); sp.set_edgecolor(INK)

def shared_row_axes(w_mm, h_mm, left, n, gap=4, right=3, bottom=13, top=2, widths=None):
    """One figure, n side-by-side axes sharing the same rows (labels drawn on the first only)."""
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM)); avail = w_mm - left - right - gap * (n - 1)
    widths = widths or [1] * n; tot = sum(widths); axes, x = [], left
    for wv in widths:
        cw = avail * wv / tot
        axes.append(fig.add_axes([x / w_mm, bottom / h_mm, cw / w_mm, (h_mm - bottom - top) / h_mm])); x += cw + gap
    return fig, axes

def dumbbell(ax, y, series, xmax=1.0, pct=True, connector=LIGHT_MAGENTA, size=110, vfs=6.5):
    """Previous-version comparison style: open circles with the value printed inside, joined by a pale connector.
    Where circles of one row overlap, they are left overlapping and their values are printed just outside instead
    (first above, second below, any further to the right), each in its method's colour. series = [(values, colour), ...]."""
    y = np.asarray(y, float); vals = np.array([np.asarray(v, float) for v, _ in series]); cols = [c for _, c in series]
    ax.set_xlim(-0.04 * xmax, xmax * 1.04)
    lo, hi = np.nanmin(vals, axis=0), np.nanmax(vals, axis=0)
    ax.hlines(y, lo, hi, color=connector, lw=3.2, zorder=1, alpha=0.8)
    fig = ax.figure; w_mm = ax.get_position().width * fig.get_size_inches()[0] / MM
    d_data = (np.sqrt(size) / 72 * 25.4) * 1.05 * (ax.get_xlim()[1] - ax.get_xlim()[0]) / w_mm
    fmt = (lambda v: f"{v * 100:.0f}") if pct else (lambda v: f"{v:.2f}")
    for j, yy in enumerate(y):
        v = vals[:, j]; ok = np.where(np.isfinite(v))[0]
        for k in ok:
            ax.scatter([v[k]], [yy], s=size, facecolor="white", edgecolor=cols[k], lw=1.1, zorder=3 + k * 0.01)
        order = ok[np.argsort(v[ok])]
        clusters, cur = [], ([order[0]] if len(order) else [])
        for k in order[1:]:
            if v[k] - v[cur[-1]] < d_data: cur.append(k)
            else: clusters.append(cur); cur = [k]
        if cur: clusters.append(cur)
        for cl in clusters:
            if len(cl) == 1:
                k = cl[0]; ax.text(v[k], yy, fmt(v[k]), ha="center", va="center", fontsize=vfs, color=cols[k], zorder=4)
                continue
            mid = float(np.mean(v[cl]))
            for n, k in enumerate(cl):
                if n == 0: ax.text(mid, yy + 0.30, fmt(v[k]), ha="center", va="bottom", fontsize=vfs, color=cols[k], zorder=4)
                elif n == 1: ax.text(mid, yy - 0.30, fmt(v[k]), ha="center", va="top", fontsize=vfs, color=cols[k], zorder=4)
                else: ax.text(v[cl].max() + d_data * 0.7 * (n - 1), yy, fmt(v[k]), ha="left", va="center", fontsize=vfs, color=cols[k], zorder=4)
'''
open("fig_common.py", "w").write(FIG_COMMON)
for _m in [m for m in list(sys.modules) if m == "fig_common"]: del sys.modules[_m]
importlib.invalidate_caches()


# ---------------- 2. layout ----------------
# Slot positions in mm on an A4 page
import json
from fig_common import OUT
def S(slot, x, y, w, h, letter=None):
    d = dict(slot=slot, x=x, y=y, w=w, h=h)
    if letter: d["letter"] = letter
    return d
LAYOUT = {
 "Figure 2": dict(slots=[
     S("p01", 15, 15, 88, 58, "a"), S("p02", 107, 15, 88, 58, "b"), S("p03", 15, 77, 88, 58, "c"), S("p04", 107, 77, 88, 58, "d"),
     S("k01", 15, 138, 180, 22), S("p05", 15, 163, 97, 100, "e"), S("p06", 114, 163, 81, 100, "f"), S("k02", 15, 265, 180, 12)]),
 "Figure S2": dict(slots=[
     S("p01", 15, 15, 66, 56, "a"), S("p02", 85, 15, 66, 56, "b"), S("k01", 154, 18, 46, 46),
     S("p03", 15, 76, 88, 52, "c"), S("p04", 107, 76, 88, 60, "d"),
     S("p05", 15, 140, 88, 60, "e"), S("p06", 107, 140, 88, 40, "f")]),
 "Figure S2 (continued 2)": dict(slots=[
     S("p07", 15, 15, 88, 30, "g"), S("p08", 107, 15, 88, 30, "h"), S("k03", 15, 47, 180, 12),
     S("p09", 15, 64, 88, 60, "i"), S("p10", 107, 64, 88, 52, "j"), S("p11", 15, 126, 88, 40, "k")]),
}
SLOT = {fig: {s["slot"]: s for s in d["slots"]} for fig, d in LAYOUT.items()}
(OUT / "layout_r19_simulation.json").write_text(json.dumps(LAYOUT, indent=2))
print("layout ready")

# ---------------- 3. Figure 2 ----------------
from fig_common import *
S = SLOT["Figure 2"]
M = pd.read_csv(SIM_ROOT / "task_metrics_verified.csv")
SC = ["null_corr", "fitted_corr", "sparse_corr", "positive_copula", "contamination", "small_n"]
SCL = {"null_corr": "Null", "fitted_corr": "Fitted effects", "sparse_corr": "Sparse effects", "positive_copula": "Equicorrelated",
       "contamination": "Contaminated", "small_n": "Small n (80)"}
H, C = M[M.model.eq("hc_t") & M.scenario.isin(SC)], M[M.model.eq("composite") & M.scenario.isin(SC)]
set_value(sim_n_rep=int(H.groupby("scenario").replicate.nunique().min()))
def mean_ci(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return (v.mean(), 1.96 * v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else (np.nan, np.nan)
TCOL, CCOL, OCOL = MAGENTA, MID_GREY, INK
O = pd.read_csv(SIM_ROOT / "ols_feature_benchmark_by_replicate.csv")
P2 = load_sim2(); P = P2[P2.model.eq("published") & P2.scenario.isin(SC) & P2.converged.astype(bool)]
PF_, PC_ = P[P.level.eq("feature")], P[P.level.eq("celltype")]
FB = pd.read_csv(SIM_ROOT / "freq_benchmark" / "freq_benchmark_by_replicate.csv")
LF, LC = FB[FB.method.eq("lmer") & FB.level.eq("feature")], FB[FB.method.eq("lmer") & FB.level.eq("celltype")]
GF, GC = FB[FB.method.eq("glmmtmb_t") & FB.level.eq("feature")], FB[FB.method.eq("glmmtmb_t") & FB.level.eq("celltype")]
MS = 20  # marker area for five-to-eleven series per row

def scenario_rows(slot, series, xlabel, ref=None, xlim=None, stem="", rows=SC, xscale=None, ylabels=None):
    fig, ax = panel(S[slot]["w"], S[slot]["h"], left=27, bottom=12, right=6, top=2)
    y = -np.arange(len(rows)); zebra(ax, y)
    for df, col, colour, marker, dy in series:
        for yy, s in zip(y, rows):
            m, ci = mean_ci(df[df.scenario.eq(s)][col]) if callable(col) is False else col(df, s)
            if not np.isfinite(m): continue
            ax.plot([max(m - ci, 0) if xscale else m - ci, m + ci], [yy + dy] * 2, color=colour, lw=3, alpha=0.35,
                    solid_capstyle="butt", zorder=2)
            ax.scatter([m], [yy + dy], s=MS, color=colour, marker=marker, edgecolor="white", lw=0.6, zorder=4)
    if ref is not None: ax.axvline(ref, color=INK, ls="--", lw=0.9, zorder=1)
    ax.set_yticks(y, ylabels or [SCL[s] for s in rows]); ax.set_ylim(y.min() - 0.6, 0.6)
    if xscale == "sqrt":
        ax.set_xscale("function", functions=(lambda v: np.sqrt(np.clip(v, 0, None)), lambda v: v ** 2))
        ax.set_xticks([0, 0.01, 0.05, 0.25, 0.5], ["0", "0.01", "0.05", "0.25", "0.5"])
    if xlim: ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel); style_axis(ax, "x"); row_axis(ax)
    save(fig, "F2", slot, stem, SIM_ROOT / "task_metrics_verified.csv + freq_benchmark_by_replicate.csv")

D5 = [0.36, 0.18, 0.0, -0.18, -0.36]
scenario_rows("p01", [(H, "final_feature_coverage", TCOL, "o", D5[0]), (PF_, "coverage", PUB, "o", D5[1]), (GF, "coverage", PURPLE, "o", D5[2]),
                      (LF, "coverage", ORANGE, "o", D5[3]), (O, "coverage", OCOL, "^", D5[4])],
              "Coverage, feature effects", 0.95, (0.3, 1.02), "feature_coverage")
scenario_rows("p02", [(H, "final_celltype_coverage", TCOL, "s", D5[0]), (PC_, "coverage", PUB, "s", D5[1]), (GC, "coverage", PURPLE, "s", D5[2]),
                      (LC, "coverage", ORANGE, "s", D5[3]), (C, "final_celltype_coverage", CCOL, "D", D5[4])],
              "Coverage, cell-type effects", 0.95, (0.3, 1.02), "celltype_coverage")
def fcr(level):
    def f(df, s):
        g = df[df.scenario.eq(s)]; nn = g[f"final_{level}_n_null"].astype(float)
        if nn.sum() == 0: return np.nan, np.nan
        return g[f"final_{level}_false_calls"].sum() / nn.sum(), mean_ci(g[f"final_{level}_false_calls"] / nn.replace(0, np.nan))[1]
    return f
def ols_fcr(kind):
    def f(df, s):
        g = df[df.scenario.eq(s)]
        if g.n_null.sum() == 0: return np.nan, np.nan
        return g[f"{kind}_false"].sum() / g.n_null.sum(), mean_ci(g[f"{kind}_false"] / g.n_null.replace(0, np.nan))[1]
    return f
def pub_fcr(df, s):
    g = df[df.scenario.eq(s)]
    if g.n_null.sum() == 0: return np.nan, np.nan
    return g["false"].sum() / g.n_null.sum(), mean_ci(g["false"] / g.n_null.replace(0, np.nan))[1]
D11 = list(np.linspace(0.42, -0.42, 11))
scenario_rows("p03", [(H, fcr("feature"), TCOL, "o", D11[0]), (PF_, pub_fcr, PUB, "o", D11[1]), (GF, ols_fcr("unadj"), PURPLE, "o", D11[2]),
                      (LF, ols_fcr("unadj"), ORANGE, "o", D11[3]), (O, ols_fcr("unadj"), OCOL, "^", D11[4]), (O, ols_fcr("bh"), OCOL, "v", D11[5]),
                      (H, fcr("celltype"), TCOL, "s", D11[6]), (PC_, pub_fcr, PUB, "s", D11[7]), (GC, ols_fcr("unadj"), PURPLE, "s", D11[8]),
                      (LC, ols_fcr("unadj"), ORANGE, "s", D11[9]), (C, fcr("celltype"), CCOL, "D", D11[10])],
              "False-call rate among null effects", 0.05, (0, 0.62), "false_call_rate", rows=["null_corr", "sparse_corr"], xscale="sqrt")
for s in ["null_corr", "sparse_corr"]:
    for df, lev, tag in [(H, "feature", "hc_t_feature"), (H, "celltype", "hc_t_celltype"), (C, "celltype", "composite_celltype")]:
        r = fcr(lev)(df, s)[0]; set_value(**{f"fcr_{s}_{tag}": None if not np.isfinite(r) else round(float(r), 4)})
    for df, tag in [(PF_, "published_feature"), (PC_, "published_celltype")]:
        r = pub_fcr(df, s)[0]; set_value(**{f"fcr_{s}_{tag}": None if not np.isfinite(r) else round(float(r), 3)})
    for df, tag in [(LF, "lmer_feature"), (GF, "glmmtmb_feature"), (LC, "lmer_celltype"), (GC, "glmmtmb_celltype")]:
        r = ols_fcr("unadj")(df, s)[0]; set_value(**{f"fcr_{s}_{tag}": None if not np.isfinite(r) else round(float(r), 4)})
scenario_rows("p04", [(H, "final_feature_mean_width", TCOL, "o", D5[0]), (PF_, "width", PUB, "o", D5[1]), (GF, "mean_width", PURPLE, "o", D5[2]),
                      (LF, "mean_width", ORANGE, "o", D5[3]), (O, "mean_width", OCOL, "^", D5[4])],
              "Interval width, feature effects (SD)", None, (0, None), "feature_width")
w = H.groupby("scenario").final_feature_mean_width.mean() / O.groupby("scenario").mean_width.mean()
wl = H.groupby("scenario").final_feature_mean_width.mean() / LF.groupby("scenario").mean_width.mean()
wg = H.groupby("scenario").final_feature_mean_width.mean() / GF.groupby("scenario").mean_width.mean()
cov_p = PF_.groupby("scenario").coverage.mean()
set_value(feature_width_ratio_min=round(float(w.min()), 2), feature_width_ratio_max=round(float(w.max()), 2),
          lmer_width_ratio_min=round(float(wl.min()), 2), lmer_width_ratio_max=round(float(wl.max()), 2),
          glmmtmb_width_ratio_min=round(float(wg.min()), 2), glmmtmb_width_ratio_max=round(float(wg.max()), 2),
          lmer_cov_min=f"{LF.groupby('scenario').coverage.mean().min():.3f}", lmer_cov_max=f"{LF.groupby('scenario').coverage.mean().max():.3f}",
          glmmtmb_cov_min=f"{GF.groupby('scenario').coverage.mean().min():.3f}", glmmtmb_cov_max=f"{GF.groupby('scenario').coverage.mean().max():.3f}",
          ols_fpr_null=round(float(O[O.scenario.eq("null_corr")].unadj_false.sum() / O[O.scenario.eq("null_corr")].n_null.sum()), 4),
          bh_fpr_null=round(float(O[O.scenario.eq("null_corr")].bh_false.sum() / O[O.scenario.eq("null_corr")].n_null.sum()), 4),
          pub_cov_min=f"{cov_p.min():.2f}", pub_cov_max=f"{cov_p.max():.2f}",
          pub_width_ratio=f"{(PF_.groupby('scenario').width.mean() / H.groupby('scenario').final_feature_mean_width.mean()).mean():.2f}")

order = celltype_order(); y = -block_positions(order, gap=0.8)
ppc = {f: pd.read_csv(SENS / f"{ARCH[f]}__{f}__lowread1000__ri_hc_t" / "publication" / "ppc_domain_checks.csv") for f in FAMS}
for slot, domain, xlabel, labels in [("p05", "conditional_residual_dependence", "Residual pairs with |r| ≥ 0.9", True),
                                     ("p06", "studentized_residual_tails", "Features outside tail range", False)]:
    fig, ax = panel(S[slot]["w"], S[slot]["h"], left=31 if labels else 4, bottom=12, right=3, top=2)
    zebra(ax, y)
    for (fam, ct), yy in zip(order, y):
        r = ppc[fam][ppc[fam].domain.eq(domain) & ppc[fam].celltype.eq(ct)].iloc[0]
        ax.plot([r.replicated_q025, max(r.replicated_q975, r.replicated_q025 + 0.15)], [yy, yy], color=BAND_GREY, lw=6,
                solid_capstyle="butt", zorder=2)
        over = r.observed_median > r.replicated_q975
        ax.scatter([r.observed_median], [yy], s=SIZE["marker"], color=MAGENTA if over else INK, edgecolor="white", lw=0.7, zorder=4)
    ax.set_yticks(y, [ct_label(c, FAM_PREFIX[f]) for f, c in order] if labels else [""] * len(y), fontsize=FONT - 1)
    ax.set_ylim(y.min() - 0.6, 0.6); ax.set_xlim(0, None); ax.set_xlabel(xlabel); style_axis(ax, "x"); row_axis(ax)
    save(fig, "F2", slot, domain, "primary ppc_domain_checks.csv")

mk = lambda m, c, ms=6: Line2D([], [], marker=m, color=c, ls="", ms=ms, mec="white")
save_key("F2", "k01", "simulation_key",
         [mk("o", TCOL), mk("o", PUB), mk("o", PURPLE), mk("o", ORANGE), mk("^", OCOL), mk("v", OCOL), mk("D", CCOL, 5.5),
          mk("o", MID_GREY), mk("s", MID_GREY), Line2D([], [], color=INK, lw=4, alpha=0.35), Line2D([], [], color=INK, ls="--", lw=0.9)],
         [T_NAME, O_NAME, "glmmTMB, Student-t, pooled slopes", "LMM (lme4), patient intercept", "OLS per feature", "OLS per feature + BH",
          "Composite (OLS)", "Circle, feature effect", "Square, cell-type effect", "95% Monte Carlo interval", "Nominal"],
         S["k01"]["w"], S["k01"]["h"], ncol=3)
save_key("F2", "k02", "ppc_key",
         [Line2D([], [], marker="o", color=INK, ls="", ms=6, mec="white"), Line2D([], [], marker="o", color=MAGENTA, ls="", ms=6, mec="white"),
          Line2D([], [], color=BAND_GREY, lw=6)],
         ["Observed, within replicated range", "Observed, above replicated range", "Replicated, 95% interval"],
         S["k02"]["w"], S["k02"]["h"], ncol=2)


# ---------------- 4. Figure S2 (pages 1 and 2) ----------------
from fig_common import *
S = {**SLOT["Figure S2"], **SLOT["Figure S2 (continued 2)"]}
SC = ["null_corr", "fitted_corr", "sparse_corr", "positive_copula", "contamination", "small_n"]
SCL = {"null_corr": "Null", "fitted_corr": "Fitted effects", "sparse_corr": "Sparse effects", "positive_copula": "Equicorrelated",
       "contamination": "Contaminated", "small_n": "Small n (80)"}
def mean_ci(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return (v.mean(), 1.96 * v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else ((v.mean(), 0.0) if len(v) else (np.nan, np.nan))
K1C = MID_GREY
O = pd.read_csv(SIM_ROOT / "ols_feature_benchmark_by_replicate.csv")

M = pd.read_csv(SIM_ROOT / "task_metrics_verified.csv")
H, C = (M[M.model.eq(m) & M.scenario.isin(SC)] for m in ("hc_t", "composite"))
K_all = M[M.model.eq("factor_K1")]; K = K_all[K_all.scenario.isin(SC)]
set_value(k1_converged=int(K.converged_first.sum()), k1_fits=int(len(K)), k1_converged_all=int(K_all.converged_first.sum()),
          k1_attempted_all=int(len(K_all)), k1_converged_final_all=int(K_all.converged_final.sum()))
Hc = H[H.converged_final.astype(bool)]; P2 = load_sim2()
FB = pd.read_csv(SIM_ROOT / "freq_benchmark" / "freq_benchmark_by_replicate.csv")
FQ = lambda m, level="feature": FB[FB.method.eq(m) & FB.level.eq(level)]
L_NAME, G_NAME, LI_NAME = "LMM (lme4)", "glmmTMB (Student-t)", "limma eBayes"
GRID = [0.05, 0.10, 0.20, 0.30]; GS = [f"grid_{e:.2f}" for e in GRID]
def rate(g, num, den):
    d = g[den].sum(); return g[num].sum() / d if d else np.nan
def sel(model, level="feature", tag=None, contrast=None, scen=None, all_fits=False):
    g = P2[P2.model.eq(model) & P2.level.eq(level)]
    if not all_fits: g = g[g.converged.astype(bool)]
    if tag: g = g[g.method_tag.eq(tag)]
    if contrast: g = g[g.contrast.eq(contrast)]
    if scen is not None: g = g[g.scenario.isin(scen)]
    return g
COL = {T_NAME: MAGENTA, O_NAME: TEAL, "OLS + BH": BLUE, "OLS": "#4A4A4A", "LMM (lme4)": ORANGE, "glmmTMB (Student-t)": PURPLE, "limma eBayes": BROWN}
LS = {T_NAME: "-", O_NAME: "-", "OLS + BH": "--", "OLS": ":"}
NONNULL = [s for s in SC if s != "null_corr"]
def rows_axis(slot, rows, xlabel, xmax=1.0, left=30, pct_ticks=True):
    fig, ax = panel(S[slot]["w"], S[slot]["h"], left=left, bottom=12, right=3, top=2)
    y = -np.arange(len(rows)); ax.set_yticks(y, rows); ax.set_ylim(y.min() - 0.6, 0.6)
    ax.set_xlabel(xlabel); style_axis(ax, "x"); row_axis(ax)
    if pct_ticks: ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v * 100:.0f}%"))
    return fig, ax, y

GRID_SERIES = [(T_NAME, sel("hc_t", scen=GS)), (O_NAME, sel("published", scen=GS)), ("OLS", sel("ols", tag="unadj", scen=GS)),
               ("OLS + BH", sel("ols", tag="bh", scen=GS))]
for slot, what, ylabel, ylim in [("p01", "power", "Power", (0, 1.02)), ("p02", "coverage", "Coverage", (0.4, 1.0))]:
    fig, ax = panel(S[slot]["w"], S[slot]["h"], left=16, bottom=13, right=3, top=2); style_axis(ax, "y")
    for name, g in GRID_SERIES:
        if what == "coverage" and name == "OLS + BH": continue
        vals, cis = [], []
        for gs in GS:
            gg = g[g.scenario.eq(gs)]
            if what == "power": vals.append(rate(gg, "true", "n_nonnull")); cis.append(mean_ci(gg["true"] / gg.n_nonnull)[1])
            else: m, ci = mean_ci(gg.coverage); vals.append(m); cis.append(ci)
        vals, cis = np.array(vals), np.array(cis)
        ax.fill_between(GRID, vals - cis, vals + cis, color=COL[name], alpha=0.28, lw=0, zorder=1)
        ax.plot(GRID, vals, color=COL[name], lw=1.5, ls=LS[name], marker="o", ms=3.5, zorder=3)
        set_value(**{f"grid_{what}_{SLUG[name]}_{round(e * 100):02d}": round(float(v), 3) for e, v in zip(GRID, vals)})
    if what == "coverage": ax.axhline(0.95, color=INK, ls=":", lw=0.9, zorder=1)
    ax.set_xticks(GRID, ["0.05", "0.1", "0.2", "0.3"]); ax.set_xlim(0.03, 0.32); ax.set_ylim(*ylim)
    ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v * 100:.0f}%"))
    ax.set_xlabel("Mean true effect (SD per BMI SD)"); ax.set_ylabel(ylabel)
    save(fig, "S2", slot, f"grid_{what}", SIM_ROOT / "tasks_v2")
save_key("S2", "k01", "key_lines", [Line2D([], [], color=COL[n], ls=LS[n], lw=1.5) for n in [T_NAME, O_NAME, "OLS", "OLS + BH"]] +
         [Patch(color=MID_GREY, alpha=0.4), Line2D([], [], color=INK, ls=":", lw=0.9)],
         [T_NAME, "Orthogonal\npatient-effect", "OLS (95% CI)", "OLS +\nBenjamini–Hochberg", "±1.96 Monte\nCarlo SE", "Nominal 95%"], S["k01"]["w"], S["k01"]["h"], ncol=1)

DB3 = [T_NAME, O_NAME, G_NAME, L_NAME, "OLS + BH"]
vals = {T_NAME: [rate(Hc[Hc.scenario.eq(s)], "final_feature_true_calls", "final_feature_n_nonnull") for s in NONNULL],
        O_NAME: [rate(sel("published", scen=[s]), "true", "n_nonnull") for s in NONNULL],
        "OLS + BH": [rate(O[O.scenario.eq(s)], "bh_true", "n_nonnull") for s in NONNULL],
        G_NAME: [rate(FQ("glmmtmb_t")[FQ("glmmtmb_t").scenario.eq(s)], "unadj_true", "n_nonnull") for s in NONNULL],
        L_NAME: [rate(FQ("lmer")[FQ("lmer").scenario.eq(s)], "unadj_true", "n_nonnull") for s in NONNULL]}
for n in DB3:
    set_value(**{f"power_{SLUG.get(n, n)}_{s}": round(float(v), 3) for s, v in zip(NONNULL, vals[n])})
cov = {T_NAME: [Hc[Hc.scenario.eq(s)].final_feature_coverage.mean() for s in SC], O_NAME: [sel("published", scen=[s]).coverage.mean() for s in SC],
       "OLS": [O[O.scenario.eq(s)].coverage.mean() for s in SC],
       **{n: [FQ(m)[FQ(m).scenario.eq(s)].coverage.mean() for s in SC] for n, m in [(G_NAME, "glmmtmb_t"), (L_NAME, "lmer"), (LI_NAME, "limma")]}}
set_value(pub_cov_min=f"{min(cov[O_NAME]):.2f}", pub_cov_max=f"{max(cov[O_NAME]):.2f}")
rm = {T_NAME: [Hc[Hc.scenario.eq(s)].final_feature_rmse.mean() for s in SC], O_NAME: [sel("published", scen=[s]).rmse.mean() for s in SC],
      "OLS": [O[O.scenario.eq(s)].rmse.mean() for s in SC],
      **{n: [FQ(m)[FQ(m).scenario.eq(s)].rmse.mean() for s in SC] for n, m in [(G_NAME, "glmmtmb_t"), (L_NAME, "lmer"), (LI_NAME, "limma")]}}
FROWS = [("Null: any call", "null_corr", "any"), ("Sparse: any false call", "sparse_corr", "anyfalse"), ("Sparse: mean FDP", "sparse_corr", "fdp")]
def fstat(false, calls, kind):
    f, c = np.asarray(false, float), np.asarray(calls, float)
    if kind == "any": return float((c > 0).mean())
    if kind == "anyfalse": return float((f > 0).mean())
    return float(np.mean(np.where(c > 0, f / np.where(c > 0, c, 1), 0.0)))
fv = {T_NAME: [], O_NAME: [], G_NAME: [], L_NAME: [], "OLS + BH": []}
for _, s, kind in FROWS:
    h_, p_, o_ = Hc[Hc.scenario.eq(s)], sel("published", scen=[s]), O[O.scenario.eq(s)]
    fv[T_NAME].append(fstat(h_.final_feature_false_calls, h_.final_feature_n_calls, kind))
    fv[O_NAME].append(fstat(p_["false"], p_.calls, kind)); fv["OLS + BH"].append(fstat(o_.bh_false, o_.bh_calls, kind))
    for n, m in [(G_NAME, "glmmtmb_t"), (L_NAME, "lmer")]:
        q_ = FQ(m)[FQ(m).scenario.eq(s)]; fv[n].append(fstat(q_.unadj_false, q_.unadj_calls, kind))
for n in DB3:
    set_value(**{f"false_{SLUG.get(n, n)}_{k}": round(v, 3) for (_, _, k), v in zip(FROWS, fv[n])})
set_value(t_null_any_call=f"{fv[T_NAME][0]:.2f}", t_null_fcr=f"{rate(Hc[Hc.scenario.eq('null_corr')], 'final_feature_false_calls', 'final_feature_n_null'):.3f}")

# ---- value tables: one column per method, one row per scenario ----
from matplotlib.colors import TwoSlopeNorm, Normalize, LinearSegmentedColormap
HDR = {T_NAME: ("Student-t", MAGENTA), O_NAME: ("Orthogonal", TEAL), G_NAME: ("glmmTMB", PURPLE), L_NAME: ("LMM", "#A35F00"),
       LI_NAME: ("limma", BROWN), "OLS": ("OLS", "#4A4A4A"), "OLS + BH": ("OLS + BH", BLUE), "Composite": ("Composite", INK)}
GREYS = LinearSegmentedColormap.from_list("lightgrey", ["#FFFFFF", "#C9CACD"])
DIV = LinearSegmentedColormap.from_list("cov", ["#B9CCE8", "#FFFFFF", "#F4C3D4"])
def vtable(slot, rows, data, order, fmt, kind, stem, xlabel, left=27):
    fig, ax = panel(S[slot]["w"], S[slot]["h"], left=left, bottom=8, right=4, top=15)
    V = np.array([np.asarray(data[n], float) for n in order]).T
    if kind == "coverage": norm, cmap = TwoSlopeNorm(vcenter=0.95, vmin=min(0.45, np.nanmin(V)), vmax=1.0), DIV
    else: norm, cmap = Normalize(0, np.nanmax(V) if np.nanmax(V) > 0 else 1), GREYS
    ax.imshow(np.ma.masked_invalid(V), cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    for i in range(V.shape[0]):
        for j in range(V.shape[1]):
            ax.text(j, i, "n.d." if not np.isfinite(V[i, j]) else fmt(V[i, j]), ha="center", va="center", fontsize=SIZE["value"], color=INK)
    ax.set_yticks(range(len(rows)), rows); ax.set_xticks(range(len(order)), [HDR[n][0] for n in order], fontsize=FONT - 1)
    ax.xaxis.tick_top(); ax.tick_params(length=0, pad=2)
    plt.setp(ax.get_xticklabels(), rotation=35, ha="left", rotation_mode="anchor")
    for t, n in zip(ax.get_xticklabels(), order): t.set_color(HDR[n][1]); t.set_fontweight("bold")
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(order)), minor=True); ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
    ax.grid(which="minor", color="white", lw=1.5); ax.tick_params(which="minor", length=0)
    ax.xaxis.set_label_position("bottom"); ax.set_xlabel(xlabel, fontsize=FONT - 1, labelpad=3)
    save(fig, "S2", slot, stem, SIM_ROOT)
pct = lambda v: f"{v * 100:.0f}"; pct1 = lambda v: f"{v * 100:.1f}"; x100 = lambda v: f"{v * 100:.1f}"
NN, ALL = [SCL[s] for s in NONNULL], [SCL[s] for s in SC]
vtable("p03", NN, vals, [T_NAME, O_NAME, G_NAME, L_NAME, "OLS + BH"], pct, "power", "power_scenarios", "Feature power (%)")
vtable("p04", ALL, cov, [T_NAME, O_NAME, G_NAME, L_NAME, LI_NAME, "OLS"], pct1, "coverage", "coverage_scenarios", "Coverage of 95% intervals (%)")
vtable("p05", ALL, rm, [T_NAME, O_NAME, G_NAME, L_NAME, LI_NAME, "OLS"], x100, "rmse", "rmse_scenarios", "RMSE of feature effects (SD × 100)")
vtable("p06", [r[0] for r in FROWS], fv, [T_NAME, O_NAME, G_NAME, L_NAME, "OLS + BH"], pct, "false", "false_discoveries", "Share of datasets or mean FDP (%)", left=38)

GCOL = {"Group model": MAGENTA, "OLS by group": "#4A4A4A", "OLS by group + BH": BLUE}
CON = [("overweight_vs_normal", "Overweight vs normal"), ("obese_vs_normal", "Obese vs normal")]
fig, ax, y = rows_axis("p07", [l for _, l in CON], "Power")
gp = {"Group model": [rate(sel("group_t", contrast=c, scen=NONNULL), "true", "n_nonnull") for c, _ in CON],
      "OLS by group + BH": [rate(sel("ols_group", tag="bh", contrast=c, scen=NONNULL), "true", "n_nonnull") for c, _ in CON]}
dumbbell(ax, y, [(gp[n], GCOL[n]) for n in gp], xmax=0.3); save(fig, "S2", "p07", "group_power", SIM_ROOT / "tasks_v2")
fig, ax, y = rows_axis("p08", [l for _, l in CON], "Null datasets with any call")
gn = {"Group model": [float((sel("group_t", contrast=c, scen=["null_corr"]).calls > 0).mean()) for c, _ in CON],
      "OLS by group + BH": [float((sel("ols_group", tag="bh", contrast=c, scen=["null_corr"]).calls > 0).mean()) for c, _ in CON]}
dumbbell(ax, y, [(gn[n], GCOL[n]) for n in gn], xmax=1.0); save(fig, "S2", "p08", "group_null_calls", SIM_ROOT / "tasks_v2")
set_value(group_power_max=f"{max(gp['Group model']):.3f}", group_null_any=f"{max(gn['Group model']):.2f}")
fig, ax, y = rows_axis("p09", [SCL[s] for s in SC], "Coverage, obese vs normal")
gc = {"Group model": [sel("group_t", contrast="obese_vs_normal", scen=[s]).coverage.mean() for s in SC],
      "OLS by group": [sel("ols_group", tag="unadj", contrast="obese_vs_normal", scen=[s]).coverage.mean() for s in SC]}
dumbbell(ax, y, [(gc[n], GCOL[n]) for n in gc], xmax=1.0); ax.axvline(0.95, color=INK, ls=":", lw=0.9, zorder=0)
save(fig, "S2", "p09", "group_coverage", SIM_ROOT / "tasks_v2")
set_value(group_n_copula_used=int(sel("group_t", contrast="obese_vs_normal", scen=["positive_copula"]).replicate.nunique()))
save_key("S2", "k03", "key_group", [Line2D([], [], marker="o", ls="", mfc="white", mec=GCOL[n], ms=8, mew=1.1) for n in GCOL],
         ["WHO group model (Student-t intercept)", "OLS by group (95% CI)", "OLS by group + Benjamini–Hochberg"], S["k03"]["w"], S["k03"]["h"], ncol=3)
cd_ = {T_NAME: [rate(Hc[Hc.scenario.eq(s)], "final_celltype_true_calls", "final_celltype_n_nonnull") for s in NONNULL],
       "Composite": [rate(C[C.scenario.eq(s)], "final_celltype_true_calls", "final_celltype_n_nonnull") for s in NONNULL],
       G_NAME: [rate(FQ("glmmtmb_t", "celltype")[FQ("glmmtmb_t", "celltype").scenario.eq(s)], "unadj_true", "n_nonnull") for s in NONNULL],
       L_NAME: [rate(FQ("lmer", "celltype")[FQ("lmer", "celltype").scenario.eq(s)], "unadj_true", "n_nonnull") for s in NONNULL]}
vtable("p10", NN, cd_, [T_NAME, G_NAME, L_NAME, "Composite"], pct, "power", "celltype_power", "Cell-type power (%)")
gt_all = sel("group_t", "feature", contrast="obese_vs_normal", scen=SC, all_fits=True); pub_all = sel("published", scen=SC, all_fits=True)
_g = FQ("glmmtmb_t", "celltype")[FQ("glmmtmb_t", "celltype").scenario.isin(SC)].groupby(["scenario", "replicate"]).n_failed.sum().eq(0)
GT = pd.DataFrame({"converged_first": _g.values, "converged_final": _g.values})
CONV = [(T_NAME, H), (O_NAME, pub_all), ("WHO group model", gt_all), ("One-factor model", K), ("glmmTMB (Student-t)", GT)]
fig, ax = panel(S["p11"]["w"], S["p11"]["h"], left=44, bottom=12, right=16, top=2)
y = -np.arange(len(CONV)); ax.set_yticks(y, [n for n, _ in CONV]); ax.set_ylim(y.min() - 0.6, 0.6)
ax.set_xlabel("Fits converged at first attempt"); style_axis(ax, "x"); row_axis(ax)
ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v * 100:.0f}%"))
for yy, (n, df) in zip(y, CONV):
    v = float(df.converged_first.astype(bool).mean()); fin = float(df.converged_final.astype(bool).mean()) if "converged_final" in df else float(df.converged.astype(bool).mean())
    ax.barh(yy, 1.0, height=0.62, color=BAND_GREY, zorder=1); ax.barh(yy, v, height=0.62, color=MAGENTA, zorder=2)
    ax.text(1.02, yy, f"{v * 100:.0f}% ({fin * 100:.0f}%)", va="center", ha="left", fontsize=SIZE["value"], color=MAGENTA,
            transform=ax.get_yaxis_transform())
ax.set_xlim(0, 1); save(fig, "S2", "p11", "convergence", SIM_ROOT)
pc = gt_all[gt_all.scenario.eq("positive_copula")]
set_value(group_conv_first_copula=int(pc.converged_first.astype(bool).sum()), group_conv_final_copula=int(pc.converged.astype(bool).sum()),
          group_n_copula=int(len(pc)), pub_conv_first=int(pub_all.converged_first.astype(bool).sum()), pub_n=int(len(pub_all)))
w = H.groupby("scenario").final_celltype_mean_width.mean() / C.groupby("scenario").final_celltype_mean_width.mean()
set_value(ct_width_ratio_min=f"{w.min():.2f}", ct_width_ratio_max=f"{w.max():.2f}")



# ---------------- 5. A4 pages (SVG + 600-dpi TIFF) and zip ----------------
from PIL import Image
# Assemble full A4 pages: SVG (panels nested at their slot positions) and 600-dpi TIFF (panel TIFFs pasted in place)
import copy, glob, zipfile
from lxml import etree
from PIL import ImageDraw, ImageFont
import matplotlib.font_manager as fm
from fig_common import OUT, SVG_LOCAL, TIFF_DIR
SVG_NS = "http://www.w3.org/2000/svg"
S2ALL = {**SLOT["Figure S2"], **SLOT["Figure S2 (continued 2)"]}
PAGES = {"Figure2": ("F2", list(SLOT["Figure 2"].values())),
         "FigureS2_page1": ("S2", [S2ALL[k] for k in ["p01", "p02", "k01", "p03", "p04", "p05", "p06"]]),
         "FigureS2_page2": ("S2", [S2ALL[k] for k in ["p07", "p08", "k03", "p09", "p10", "p11"]])}
PAGE_DIR = OUT / "pages"; PAGE_DIR.mkdir(parents=True, exist_ok=True)
DPI = 600; px = lambda mm: int(round(mm / 25.4 * DPI))
FNT = ImageFont.truetype(fm.findfont(fm.FontProperties(family=["Arial", "Liberation Sans", "DejaVu Sans"], weight="bold")), size=int(round(10 / 72 * DPI)))
def one(folder, tag, slot, ext):
    f = glob.glob(str(folder / f"{tag}_{slot}_*.{ext}")); assert len(f) == 1, (tag, slot, f); return f[0]
for name, (tag, slots) in PAGES.items():
    # SVG page
    root = etree.Element(f"{{{SVG_NS}}}svg", nsmap={None: SVG_NS, "xlink": "http://www.w3.org/1999/xlink"},
                         width="210mm", height="297mm", viewBox="0 0 210 297", version="1.1")
    etree.SubElement(root, f"{{{SVG_NS}}}rect", x="0", y="0", width="210", height="297", fill="white")
    for s in slots:
        p = etree.parse(one(SVG_LOCAL, tag, s["slot"], "svg")).getroot()
        g = etree.SubElement(root, f"{{{SVG_NS}}}svg", x=str(s["x"]), y=str(s["y"]), width=str(s["w"]), height=str(s["h"]), viewBox=p.get("viewBox"))
        for ch in p: g.append(copy.deepcopy(ch))
        if s.get("letter"):
            t = etree.SubElement(root, f"{{{SVG_NS}}}text", x=str(s["x"] - 4.5), y=str(s["y"] + 2.6))
            t.set("style", "font-family: Arial, 'Liberation Sans', sans-serif; font-size: 3.53px; font-weight: bold; fill: #000000"); t.text = s["letter"]
    (PAGE_DIR / f"{name}.svg").write_bytes(etree.tostring(root, xml_declaration=True, encoding="utf-8"))
    # TIFF page
    page = Image.new("RGB", (px(210), px(297)), "white"); d = ImageDraw.Draw(page)
    for s in slots:
        im = Image.open(one(TIFF_DIR, tag, s["slot"], "tiff")).convert("RGB")
        if abs(im.width - px(s["w"])) > 3 or abs(im.height - px(s["h"])) > 3: im = im.resize((px(s["w"]), px(s["h"])), Image.LANCZOS)
        page.paste(im, (px(s["x"]), px(s["y"])))
        if s.get("letter"): d.text((px(s["x"] - 4.5), px(s["y"] - 0.8)), s["letter"], font=FNT, fill="black")
    page.save(PAGE_DIR / f"{name}.tiff", format="TIFF", compression="tiff_lzw", dpi=(DPI, DPI))
    print("page", name)
# zip pages and panels
zp = OUT / "simulation_figures_r19.zip"
with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(PAGE_DIR.glob("*")): z.write(f, f.name)
    for tag in ("F2", "S2"):
        for f in sorted(SVG_LOCAL.glob(f"{tag}_*.svg")): z.write(f, f"panels_svg/{f.name}")
        for f in sorted(TIFF_DIR.glob(f"{tag}_*.tiff")): z.write(f, f"panels_tiff/{f.name}")
    if (OUT / "values.json").exists(): z.write(OUT / "values.json", "values.json")
print("zip:", zp)
