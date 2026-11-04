from __future__ import annotations

import os
import sys
from pathlib import Path

BASE = Path("/Users/dyy/Documents/论文")
LOCAL_DEPS = BASE / ".python_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))

OUT = BASE / "outputs" / "figure8_panels"
OUT.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(OUT / "mplconfig"))
(OUT / "mplconfig").mkdir(parents=True, exist_ok=True)

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import auc, roc_curve
from sklearn.preprocessing import StandardScaler


SOURCE = BASE / "outputs" / "figure6_clinical_python" / "figure6_clinical_source_data.csv"
SOFA_RENAL_SCORE2_SCR_UMOL = 176.8

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.65,
        "legend.frameon": False,
    }
)

COL = {
    "Control": "#0F2B55",
    "AKI": "#D79AB7",
    "Control_s": "#D4E6F2",
    "AKI_s": "#FCE7EC",
    "Non-severe": "#E28E2C",
    "Severe": "#D79AB7",
    "Non-severe_s": "#F8E4C2",
    "Severe_s": "#FCE7EC",
    "blue": "#5B7FAF",
    "teal": "#42949E",
    "muted": "#777777",
    "grid": "#D8DDE6",
    "text": "#0F2B55",
    "cream": "#FCF7EF",
}

AA_LABELS = {
    "AA12_Ser-1": "Ser",
    "AA01_Ala-1": "Ala",
    "AA02_Asp-1": "Asp",
    "AA03_Glu-1": "Glu",
    "AA04_Phe-1": "Phe",
    "AA05_Tyr-1": "Tyr",
    "AA06_Trp-1": "Trp",
    "AA07_Val-1": "Val",
    "AA08_Arg-1": "Arg",
    "AA09_Gly-1": "Gly",
    "AA10_Orn-1": "Orn",
    "AA11_His-1": "His",
    "AA13_Thr-1": "Thr",
    "AA14_Pro-1": "Pro",
    "AA15_Met-1": "Met",
    "AA16_Lys-1": "Lys",
    "AA17_Leu-1": "Leu",
    "AA18_Ile-1": "Ile",
    "AA19_Tau": "Tau",
    "AA21_Asn-1": "Asn",
    "AA22_Hyp-1": "Hyp",
    "AA23_Gln-1": "Gln",
    "AA25_Cit-1": "Cit",
    "AA26_Sar-1": "Sar",
    "AA33_bAib-1": "bAib",
    "AA34_Abu-1": "Abu",
    "GAMAbu-1": "GABA",
    "AA37_bAla-1": "bAla",
    "AA40_Aad-1": "Aad",
}

HEATMAP_CMAP = LinearSegmentedColormap.from_list(
    "blue_white_rose",
    [(0.00, "#0F2B55"), (0.25, "#9CC6E6"), (0.50, "#FFFFFF"), (0.75, "#E8B3C6"), (1.00, "#D79AB7")],
    N=256,
)
HEATMAP_CMAP.set_bad("#FFFFFF")

CORR_CMAP = LinearSegmentedColormap.from_list(
    "corr_blue_white_rose",
    [(0.00, "#0F2B55"), (0.25, "#9CC6E6"), (0.50, "#FFFFFF"), (0.75, "#E8B3C6"), (1.00, "#D79AB7")],
    N=256,
)
CORR_CMAP.set_bad("#FFFFFF")


def load_data() -> tuple[pd.DataFrame, list[str]]:
    df = pd.read_csv(SOURCE)
    control_bool = df["Control"].astype(str).str.lower().isin(["true", "1"])
    df["Group2"] = np.where(control_bool, "Control", "AKI")
    df["Group2"] = pd.Categorical(df["Group2"], categories=["Control", "AKI"], ordered=True)
    severe = (df["CRE"] >= SOFA_RENAL_SCORE2_SCR_UMOL) & df["Group2"].astype(str).eq("AKI")
    df["AKI_severity"] = np.where(
        df["Group2"].astype(str).eq("Control"),
        "Control",
        np.where(severe, "Severe", "Non-severe"),
    )
    df["AKI_severity"] = pd.Categorical(df["AKI_severity"], categories=["Control", "Non-severe", "Severe"], ordered=True)
    aa_cols = [c for c in AA_LABELS if c in df.columns]
    for raw, label in AA_LABELS.items():
        if raw in df.columns:
            df[label] = df[raw]
    return df, aa_cols


def save_fig(fig: plt.Figure, name: str, png: bool = True, tight: bool = True) -> None:
    kwargs = {"bbox_inches": "tight"} if tight else {}
    fig.savefig(OUT / f"{name}.svg", **kwargs)
    if png:
        fig.savefig(OUT / f"{name}.png", dpi=300, **kwargs)
    plt.close(fig)


def add_panel(ax: plt.Axes, label: str, x: float = -0.12, y: float = 1.05) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="left", va="bottom")


def style_ax(ax: plt.Axes, grid: bool = True) -> None:
    if grid:
        ax.grid(axis="y", color=COL["grid"], lw=0.35, alpha=0.85)
    ax.tick_params(labelsize=6, width=0.6, length=2.5)
    ax.xaxis.label.set_size(6.5)
    ax.yaxis.label.set_size(6.5)
    for spine in ax.spines.values():
        spine.set_linewidth(0.65)


def p_text(p: float) -> str:
    if not np.isfinite(p):
        return "P=NA"
    if p < 1e-4:
        return "P<1e-4"
    if p < 0.001:
        return f"P={p:.1e}"
    return f"P={p:.3f}"


def p_number_text(p: float) -> str:
    if not np.isfinite(p):
        return "P=NA"
    if p < 0.001:
        return f"P={p:.1e}"
    return f"P={p:.3f}"


def mann(df: pd.DataFrame, y: str, group_col: str, a: str, b: str) -> tuple[float, int, int, float, float]:
    x = df.loc[df[group_col].astype(str).eq(a), y].dropna().astype(float)
    z = df.loc[df[group_col].astype(str).eq(b), y].dropna().astype(float)
    if len(x) == 0 or len(z) == 0:
        return np.nan, len(x), len(z), np.nan, np.nan
    p = stats.mannwhitneyu(x, z, alternative="two-sided").pvalue
    return float(p), len(x), len(z), float(x.median()), float(z.median())


def spearman(df: pd.DataFrame, x: str, y: str) -> tuple[float, float, int]:
    sub = df[[x, y]].dropna()
    if len(sub) < 3:
        return np.nan, np.nan, len(sub)
    rho, p = stats.spearmanr(sub[x], sub[y])
    return float(rho), float(p), len(sub)


def zscore(df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    x = df[cols].astype(float)
    return (x - x.mean(axis=0, skipna=True)) / x.std(axis=0, skipna=True, ddof=0)


def boxstrip(ax: plt.Axes, df: pd.DataFrame, y: str, group_col: str, order: list[str], ylabel: str, title: str) -> None:
    vals = [df.loc[df[group_col].astype(str).eq(g), y].dropna().astype(float).to_numpy() for g in order]
    pos = np.arange(len(order))
    bp = ax.boxplot(
        vals,
        positions=pos,
        widths=0.52,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#272727", "lw": 0.9},
        boxprops={"color": "#272727", "lw": 0.7},
        whiskerprops={"color": "#272727", "lw": 0.7},
        capprops={"color": "#272727", "lw": 0.7},
    )
    rng = np.random.default_rng(101 + len(y) + len(order))
    for i, (group, v) in enumerate(zip(order, vals)):
        bp["boxes"][i].set_facecolor(COL.get(f"{group}_s", "#E6E6E6"))
        bp["boxes"][i].set_alpha(0.96)
        if len(v):
            ax.scatter(
                np.full(len(v), pos[i]) + rng.normal(0, 0.055, len(v)),
                v,
                s=13,
                color=COL.get(group, "#777777"),
                edgecolor="white",
                linewidth=0.3,
                alpha=0.88,
                zorder=3,
            )
            ax.text(pos[i], 0.02, f"n={len(v)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5, color=COL["muted"])
    ax.set_xticks(pos)
    ax.set_xticklabels(order, rotation=0)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=7.2, fontweight="bold", pad=2)
    style_ax(ax)


def draw_tube(ax: plt.Axes, x: float, y: float, scale: float, angle: float = -16) -> None:
    trans = Affine2D().rotate_deg_around(x, y, angle) + ax.transData
    ax.add_patch(Rectangle((x - 0.010 * scale, y - 0.030 * scale), 0.020 * scale, 0.080 * scale, facecolor="white", edgecolor="#333333", lw=0.5, transform=trans))
    ax.add_patch(Rectangle((x - 0.008 * scale, y - 0.030 * scale), 0.016 * scale, 0.052 * scale, facecolor="#C21F3A", edgecolor="none", transform=trans))
    ax.plot([x - 0.012 * scale, x + 0.012 * scale], [y + 0.052 * scale, y + 0.052 * scale], color="#333333", lw=0.5, transform=trans)


def figure8a_workflow(df: pd.DataFrame) -> None:
    counts = df["Group2"].astype(str).value_counts().to_dict()
    fig, ax = plt.subplots(figsize=(2.1, 4.6))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_axis_off()
    add_panel(ax, "A", x=-0.06, y=1.02)

    def box(x: float, y: float, w: float, h: float, text: str, face: str, edge: str, fs: float = 7.0, weight: str = "bold") -> None:
        ax.add_patch(
            FancyBboxPatch(
                (x, y),
                w,
                h,
                boxstyle="round,pad=0.012,rounding_size=0.018",
                facecolor=face,
                edgecolor=edge,
                linewidth=0.7,
            )
        )
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, fontweight=weight, linespacing=1.25)

    box(0.10, 0.76, 0.34, 0.17, "", COL["Control_s"], "#74A8D8", fs=7.0)
    box(0.56, 0.76, 0.34, 0.17, "", COL["AKI_s"], "#E9A5B9", fs=7.0)
    draw_tube(ax, 0.27, 0.900, 0.62)
    draw_tube(ax, 0.73, 0.900, 0.62)
    ax.text(0.27, 0.805, f"Control\nn={counts.get('Control', 0)}", ha="center", va="center", fontsize=7.0, fontweight="bold", linespacing=1.25)
    ax.text(0.73, 0.805, f"AKI\nn={counts.get('AKI', 0)}", ha="center", va="center", fontsize=7.0, fontweight="bold", linespacing=1.25)

    steps = [
        "Clinical data collection",
        "Blood PSAT1 concentration",
        "Amino acid profiling",
        "Correlation analysis",
        "ROC curve analysis",
    ]
    y0 = 0.64
    for i, step in enumerate(steps):
        y = y0 - i * 0.105
        box(0.10, y, 0.80, 0.055, step, COL["cream"], "none", fs=6.5, weight="bold")
        if i < len(steps) - 1:
            ax.add_patch(FancyArrowPatch((0.50, y - 0.005), (0.50, y - 0.045), arrowstyle="-|>", mutation_scale=6, lw=0.55, color=COL["muted"]))
    save_fig(fig, "Figure8A_clinical_workflow")


def figure8b_renal_psat1(df: pd.DataFrame) -> None:
    metrics = [
        ("CRE", "Scr (umol/L)", "Scr"),
        ("BUN", "BUN (mmol/L)", "BUN"),
        ("UA", "UA (umol l$^{-1}$)", "UA"),
        ("eGFR", "eGFR", "eGFR"),
        ("CysC", "CysC(mg/L)", "CysC"),
        ("PSAT1", "PSAT1 (ng/ml)", "PSAT1"),
    ]
    fig = plt.figure(figsize=(7.6, 4.15))
    gs = fig.add_gridspec(2, 3, left=0.08, right=0.98, bottom=0.13, top=0.91, hspace=0.47, wspace=0.44)
    axes = [fig.add_subplot(gs[i // 3, i % 3]) for i in range(6)]
    for ax, (var, ylabel, title) in zip(axes, metrics):
        boxstrip(ax, df, var, "Group2", ["Control", "AKI"], ylabel, title)
        p, *_ = mann(df, var, "Group2", "Control", "AKI")
        ax.text(0.05, 0.95, p_text(p), transform=ax.transAxes, ha="left", va="top", fontsize=6)
    add_panel(axes[0], "B", x=-0.26, y=1.00)
    save_fig(fig, "Figure8B_biochemistry_PSAT1")


def figure8c_pca(df: pd.DataFrame, aa_cols: list[str]) -> None:
    complete = df.dropna(subset=aa_cols).copy()
    x = StandardScaler().fit_transform(complete[aa_cols].astype(float))
    pca = PCA(n_components=2, random_state=0)
    pcs = pca.fit_transform(x)
    fig, ax = plt.subplots(figsize=(3.2, 3.1))
    for group in ["Control", "AKI"]:
        mask = complete["Group2"].astype(str).eq(group)
        ax.scatter(pcs[mask, 0], pcs[mask, 1], s=28, color=COL[group], edgecolor="white", linewidth=0.4, alpha=0.9, label=f"{group} n={mask.sum()}")
    ax.axhline(0, color=COL["grid"], lw=0.5)
    ax.axvline(0, color=COL["grid"], lw=0.5)
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}%)")
    ax.set_title("Amino-acid PCA", fontsize=7.5, fontweight="bold")
    ax.legend(loc="best", fontsize=5.5)
    style_ax(ax, grid=False)
    add_panel(ax, "C")
    save_fig(fig, "Figure8C_amino_acid_PCA")


def figure8d_heatmap(df: pd.DataFrame, aa_cols: list[str]) -> pd.DataFrame:
    hm = df.dropna(subset=aa_cols, how="all").copy()
    hm = hm[hm[aa_cols].notna().mean(axis=1) > 0.8].copy()
    hm["sort_group"] = hm["Group2"].astype(str).map({"Control": 0, "AKI": 1})
    hm["sort_severity"] = hm["AKI_severity"].astype(str).map({"Control": 0, "Non-severe": 1, "Severe": 2})
    hm = hm.sort_values(["sort_group", "sort_severity", "SampleID"])
    z = zscore(hm, aa_cols).fillna(0)
    order = (z.loc[hm["Group2"].astype(str).eq("AKI")].mean(axis=0) - z.loc[hm["Group2"].astype(str).eq("Control")].mean(axis=0)).sort_values(ascending=False).index.tolist()
    mat = z[order].T.to_numpy()

    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(3, 2, left=0.12, right=0.91, bottom=0.10, top=0.90, height_ratios=[0.12, 0.075, 1.0], width_ratios=[1.0, 0.035], hspace=0.04, wspace=0.06)
    ax_title = fig.add_subplot(gs[0, 0])
    ax_title.axis("off")
    add_panel(ax_title, "D", x=-0.08, y=0.25)
    ax_title.text(0.38, 0.65, "Amino-acid abundance heatmap", fontsize=8.5, fontweight="bold", va="center")

    ax_group = fig.add_subplot(gs[1, 0])
    group_arr = hm["Group2"].astype(str).map({"Control": 0, "AKI": 1}).to_numpy()[None, :]
    ax_group.imshow(group_arr, aspect="auto", cmap=ListedColormap([COL["Control"], COL["AKI"]]), vmin=0, vmax=1)
    ax_group.set_xticks([])
    ax_group.set_yticks([0])
    ax_group.set_yticklabels(["Group"], fontsize=6)
    for spine in ax_group.spines.values():
        spine.set_visible(False)

    ax = fig.add_subplot(gs[2, 0])
    img = ax.imshow(mat, cmap=HEATMAP_CMAP, vmin=-2, vmax=2, aspect="auto", interpolation="nearest")
    ax.set_xticks(np.arange(-0.5, mat.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, mat.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.55)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_xticks([])
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels([AA_LABELS.get(c, c) for c in order], fontsize=5.8)
    n_control = int((hm["Group2"].astype(str) == "Control").sum())
    n_aki = int((hm["Group2"].astype(str) == "AKI").sum())
    ax.axvline(n_control - 0.5, color="white", lw=1.3)
    ax_group.axvline(n_control - 0.5, color="white", lw=1.3)
    for spine in ax.spines.values():
        spine.set_color("#555555")
        spine.set_linewidth(0.65)
    cax = fig.add_subplot(gs[2, 1])
    cbar = fig.colorbar(img, cax=cax)
    cbar.set_label("z-score", fontsize=6)
    cbar.ax.tick_params(labelsize=5)
    handles = [
        Rectangle((0, 0), 1, 1, facecolor=COL["Control"], edgecolor="none", label="Control"),
        Rectangle((0, 0), 1, 1, facecolor=COL["AKI"], edgecolor="none", label="AKI"),
    ]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.91, 0.97), ncol=2, fontsize=6, handlelength=1, columnspacing=0.8)
    save_fig(fig, "Figure8D_amino_acid_heatmap")
    source = pd.concat(
        [hm[["SampleID", "Name", "Group2", "AKI_severity"]].reset_index(drop=True), z.reset_index(drop=True)[order].rename(columns={c: AA_LABELS.get(c, c) for c in order})],
        axis=1,
    )
    source.to_csv(OUT / "Figure8D_amino_acid_heatmap_source_zscore.csv", index=False, encoding="utf-8-sig")
    return source


def corr_heatmap(df: pd.DataFrame, analytes: list[str], renal: list[str], name: str, title: str, label: str) -> pd.DataFrame:
    mat = np.full((len(analytes), len(renal)), np.nan)
    pmat = np.full_like(mat, np.nan)
    nmat = np.zeros_like(mat)
    rows = []
    for i, a in enumerate(analytes):
        for j, r in enumerate(renal):
            rho, p, n = spearman(df, a, r)
            mat[i, j] = rho
            pmat[i, j] = p
            nmat[i, j] = n
            rows.append({"analyte": a, "renal_index": r, "rho": rho, "p": p, "n": n})
    fig, ax = plt.subplots(figsize=(3.8, 2.5))
    img = ax.imshow(mat, cmap=CORR_CMAP, vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(np.arange(len(renal)))
    ax.set_xticklabels(["Scr" if r == "CRE" else r for r in renal])
    ax.set_yticks(np.arange(len(analytes)))
    ax.set_yticklabels(["Ser" if a == "Ser" else a for a in analytes])
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                ax.text(j, i, f"{mat[i,j]:.2f}\n{p_number_text(pmat[i,j])}\nn={int(nmat[i,j])}", ha="center", va="center", fontsize=4.7)
    ax.set_title(title, fontsize=7.5, fontweight="bold")
    ax.tick_params(length=0, labelsize=6)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = fig.colorbar(img, ax=ax, fraction=0.045, pad=0.035)
    cbar.set_label("Spearman rho", fontsize=5.5)
    cbar.ax.tick_params(labelsize=5)
    add_panel(ax, label, x=-0.15, y=1.08)
    save_fig(fig, name)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / f"{name}.csv", index=False, encoding="utf-8-sig")
    return out


def oriented_roc(y_true: np.ndarray, score: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, str]:
    mask = np.isfinite(score)
    y = y_true[mask]
    s = score[mask]
    if len(np.unique(y)) < 2:
        return np.array([0, 1]), np.array([0, 1]), np.nan, ""
    fpr, tpr, _ = roc_curve(y, s)
    a = auc(fpr, tpr)
    direction = ""
    if a < 0.5:
        fpr, tpr, _ = roc_curve(y, -s)
        a = auc(fpr, tpr)
        direction = " (inverse)"
    return fpr, tpr, float(a), direction


def roc_panel(df: pd.DataFrame, y: np.ndarray, name: str, title: str, label: str, target: str) -> pd.DataFrame:
    fig, ax = plt.subplots(figsize=(3.1, 3.0))
    rows = []
    colors = [("PSAT1", COL["AKI"]), ("Ser", COL["teal"]), ("Glu", COL["blue"]), ("Asp", "#7A5195")]
    for var, color in colors:
        score = df[var].astype(float).to_numpy()
        fpr, tpr, a, direction = oriented_roc(y, score)
        ax.plot(fpr, tpr, lw=1.2, color=color, label=f"{var}{direction} AUC={a:.2f}")
        rows.append({"model": var + direction, "auc": a, "n": int(np.isfinite(score).sum()), "target": target})
    combo = df[["PSAT1", "Glu", "Asp"]].astype(float)
    mask = combo.notna().all(axis=1).to_numpy()
    if len(np.unique(y[mask])) == 2 and mask.sum() >= 8:
        x = StandardScaler().fit_transform(combo.loc[mask])
        clf = LogisticRegression(class_weight="balanced", random_state=0)
        clf.fit(x, y[mask])
        score = clf.predict_proba(x)[:, 1]
        fpr, tpr, _ = roc_curve(y[mask], score)
        a = auc(fpr, tpr)
        ax.plot(fpr, tpr, lw=1.5, color="#111111", label=f"PSAT1+Glu+Asp AUC={a:.2f}")
        rows.append({"model": "PSAT1+Glu+Asp", "auc": float(a), "n": int(mask.sum()), "target": target})
    ax.plot([0, 1], [0, 1], ls="--", lw=0.7, color=COL["muted"])
    ax.set_xlabel("1 - specificity")
    ax.set_ylabel("Sensitivity")
    ax.set_title(title, fontsize=7.5, fontweight="bold")
    ax.legend(fontsize=5, loc="lower right", handlelength=1.2)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    style_ax(ax)
    add_panel(ax, label)
    save_fig(fig, name)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / f"{name}.csv", index=False, encoding="utf-8-sig")
    return out


def figure8h_psat1_sofa(df: pd.DataFrame) -> None:
    aki = df[df["Group2"].astype(str).eq("AKI")].copy()
    fig = plt.figure(figsize=(2.8, 2.8))
    ax = fig.add_axes([0.25, 0.26, 0.68, 0.61])
    boxstrip(ax, aki, "PSAT1", "AKI_severity", ["Non-severe", "Severe"], "PSAT1", "PSAT1 by SOFA renal score")
    ax.set_xticklabels(["SOFA<2", "SOFA>=2"], rotation=20, ha="right")
    p, n1, n2, med1, med2 = mann(aki, "PSAT1", "AKI_severity", "Non-severe", "Severe")
    ax.text(0.03, 0.98, p_text(p), transform=ax.transAxes, ha="left", va="top", fontsize=6, bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.88, "pad": 1.1})
    save_fig(fig, "Figure8H_PSAT1_SOFA_renal_score", tight=False)
    pd.DataFrame(
        [
            {
                "comparison": "AKI SOFA renal <2 vs >=2",
                "variable": "PSAT1",
                "p": p,
                "n_sofa_lt2": n1,
                "n_sofa_ge2": n2,
                "median_sofa_lt2": med1,
                "median_sofa_ge2": med2,
            }
        ]
    ).to_csv(OUT / "Figure8H_PSAT1_SOFA_renal_score.csv", index=False, encoding="utf-8-sig")


def clean_svg_metadata() -> None:
    for path in OUT.glob("*.svg"):
        text = path.read_text(encoding="utf-8")
        while "<metadata>" in text and "</metadata>" in text:
            start = text.find("<metadata>")
            end = text.find("</metadata>", start) + len("</metadata>")
            text = text[:start] + text[end:]
        path.write_text(text, encoding="utf-8")


def write_manifest() -> None:
    rows = [
        ("A", "Figure8A_clinical_workflow.svg", "Clinical cohort workflow"),
        ("B", "Figure8B_biochemistry_PSAT1.svg", "Biochemical indices and blood PSAT1 concentration"),
        ("C", "Figure8C_amino_acid_PCA.svg", "Amino-acid profiling PCA"),
        ("D", "Figure8D_amino_acid_heatmap.svg", "Amino-acid abundance heatmap"),
        ("E", "Figure8E_candidate_metabolites_renal_function.svg", "Candidate metabolite and renal-function correlations in all samples"),
        ("F", "Figure8F_candidate_metabolites_renal_function_AKI.svg", "Candidate metabolite and renal-function correlations in AKI"),
        ("G", "Figure8G_ROC_control_vs_AKI.svg", "ROC curve for Control vs AKI"),
        ("H", "Figure8H_SOFA_renal_dysfunction_ROC.svg", "ROC curve for SOFA renal score >=2 within AKI"),
        ("H", "Figure8H_PSAT1_SOFA_renal_score.svg", "PSAT1 stratified by SOFA renal score"),
    ]
    pd.DataFrame(rows, columns=["panel", "file", "content"]).to_csv(OUT / "Figure8_panel_manifest.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    df, aa_cols = load_data()
    figure8a_workflow(df)
    figure8b_renal_psat1(df)
    figure8c_pca(df, aa_cols)
    figure8d_heatmap(df, aa_cols)
    corr_heatmap(
        df,
        ["PSAT1", "Ser", "Glu", "Asp"],
        ["CRE", "BUN", "CysC", "eGFR"],
        "Figure8E_candidate_metabolites_renal_function",
        "Candidate metabolites and renal function",
        "E",
    )
    aki = df[df["Group2"].astype(str).eq("AKI")].copy()
    corr_heatmap(
        aki,
        ["PSAT1", "Ser", "Glu", "Asp"],
        ["CRE", "BUN", "CysC", "eGFR"],
        "Figure8F_candidate_metabolites_renal_function_AKI",
        "Candidate metabolites and renal function in AKI",
        "F",
    )
    y_control_aki = df["Group2"].astype(str).eq("AKI").astype(int).to_numpy()
    roc_panel(df, y_control_aki, "Figure8G_ROC_control_vs_AKI", "Exploratory ROC", "G", "AKI vs Control")
    y_sofa = aki["AKI_severity"].astype(str).eq("Severe").astype(int).to_numpy()
    roc_panel(aki, y_sofa, "Figure8H_SOFA_renal_dysfunction_ROC", "SOFA renal dysfunction ROC", "H", "SOFA renal score >=2 vs <2 within AKI")
    figure8h_psat1_sofa(df)
    write_manifest()
    clean_svg_metadata()
    print(OUT)


if __name__ == "__main__":
    main()
