#!/usr/bin/env python3
"""
Supplementary Figure S3:
CPTAC-COAD Mass-Spec Proteomics Orthogonal Validation (n=96 Paired Tumor-Normal + n=97 Clinical)
& Human Protein Atlas (HPA v24) Colon/Rectum vs Lymph Node IHC Protein Atlas
"""
import os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu, wilcoxon, spearmanr, kruskal
from statsmodels.stats.multitest import multipletests

ROOT = os.environ.get("PROJECT_DIR", ".")
OUT_S = os.path.join(ROOT, "orthogonal_validation")
ORTHO = "data/orthogonal_data"
os.makedirs(OUT_S, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.9,
})

# Load CPTAC-COAD Mass-Spec Proteomics
cp = pd.read_csv(os.path.join(ORTHO, "03_CPTAC_Proteomics/CPTAC_COAD_proteomics_clean.tsv.gz"), sep="\t", index_col=0)
is_norm = cp.index.astype(str).str.endswith(".N")
cp_t, cp_n = cp.loc[~is_norm], cp.loc[is_norm]
paired = sorted(set(cp_t.index) & set(x[:-2] for x in cp_n.index))

igg_c = ["IGHG1", "IGHG2", "IGHG3", "IGHG4"]
iga_c = ["IGHA1", "IGHA2"]

# ==============================================================================
# Panel S3A: Paired CPTAC-COAD (n=96) Protein-Level IgG - IgA Class Switch
# ==============================================================================
rat_t = cp_t.loc[paired, igg_c].mean(axis=1) - cp_t.loc[paired, iga_c].mean(axis=1)
rat_n = cp_n.loc[[p + ".N" for p in paired], igg_c].mean(axis=1).values - cp_n.loc[[p + ".N" for p in paired], iga_c].mean(axis=1).values
ok_p = (~np.isnan(rat_t.values)) & (~np.isnan(rat_n))
rt, rn = rat_t.values[ok_p], rat_n[ok_p]
_, pv_pair = wilcoxon(rt, rn)
pct_up = 100.0 * np.mean(rt > rn)

fig, ax = plt.subplots(figsize=(6.4, 5.0), dpi=300)
for a, b in zip(rn, rt):
    col_l = "#984EA3" if b > a else "#BDC3C7"
    ax.plot([0, 1], [a, b], color=col_l, alpha=0.35, lw=0.75, zorder=1)
parts = ax.violinplot([rn, rt], positions=[0, 1], widths=0.42, showmeans=False, showextrema=False)
for pc, c in zip(parts["bodies"], ["#66C2A5", "#984EA3"]):
    pc.set_facecolor(c); pc.set_alpha(0.55); pc.set_edgecolor("#333333"); pc.set_linewidth(0.7)
bp = ax.boxplot([rn, rt], positions=[0, 1], widths=0.16, patch_artist=True, showfliers=False,
                medianprops=dict(color="#111111", lw=1.6), boxprops=dict(facecolor="white", alpha=0.92, lw=1.0))
ax.set_xticks([0, 1])
ax.set_xticklabels([f"Paired Normal\n(n = {len(rn)})\nMed = {np.median(rn):.2f}",
                    f"Primary CRC\n(n = {len(rt)})\nMed = {np.median(rt):.2f}"], fontsize=9.2, fontweight="bold")
ax.set_ylabel("Mass-Spec Protein log2(IgG / IgA) Ratio", fontsize=9.5, fontweight="bold")
ax.set_title("CPTAC-COAD Paired Mass-Spec Proteomics:\nProtein-Level IgA-to-IgG Switch", fontsize=10.2, fontweight="bold", pad=10)
ymax = max(rn.max(), rt.max())
ax.text(0.5, ymax + 0.35, f"Paired Wilcoxon P = {pv_pair:.2e}\n({pct_up:.1f}% patients increased in Tumor)",
        ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#B2182B",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFF5F5", ec="#E6B0AA", lw=0.8))
ax.set_ylim(min(rn.min(), rt.min()) - 0.5, ymax + 1.5)
plt.tight_layout()
plt.savefig(os.path.join(OUT_S, "Panel_S3A_CPTAC_Paired_Protein_IgSwitch.png"), dpi=300, facecolor="white")
plt.close()

# ==============================================================================
# Panel S3B: CPTAC-COAD Mass-Spec Differential Protein Lollipop (Tumor n=97 vs Normal n=100)
# ==============================================================================
prots = [
    ("MMP7", "Metastatic Target"), ("ITGB2", "NicheNet Ligand"),
    ("CD74", "MHC-II / TAAB"), ("HLA-DRA", "MHC-II / TAAB"),
    ("GAS6", "NicheNet Ligand"), ("MZB1", "Plasma Cell"),
    ("C1QB", "Complement"), ("CD55", "Complement Reg."), ("C1QC", "Complement"), ("C1QA", "Complement"),
    ("PIGR", "Mucosal IgA"), ("MUC2", "Normal Epithelium"), ("IGHG4", "IgG Heavy Chain"),
    ("IGHG3", "IgG Heavy Chain"), ("IGHG1", "IgG Heavy Chain"), ("C3", "Complement"),
    ("CD99", "NicheNet Ligand"), ("IGHG2", "IgG Heavy Chain"), ("MS4A1", "TAAB / B-Cell"),
    ("IGHA1", "Mucosal IgA"), ("JCHAIN", "Mucosal IgA/PC"), ("CA4", "Normal Epithelium"),
    ("IGHA2", "Mucosal IgA"), ("ZG16", "Normal Epithelium"),
]
rows = []
for g, ax_nm in prots:
    if g in cp.columns:
        tv = pd.to_numeric(cp_t[g], errors="coerce").dropna()
        nv = pd.to_numeric(cp_n[g], errors="coerce").dropna()
        if len(tv) >= 10 and len(nv) >= 10:
            _, pv = mannwhitneyu(tv, nv)
            rows.append({"Protein": g, "Axis": ax_nm, "Delta": tv.mean() - nv.mean(), "P": pv, "nT": len(tv), "nN": len(nv)})
dfp = pd.DataFrame(rows)
dfp["FDR"] = multipletests(dfp["P"], method="fdr_bh")[1]
dfp.to_csv(os.path.join(OUT_S, "CPTAC_COAD_Humoral_Metastatic_Proteins.tsv"), sep="\t", index=False)
dfp_s = dfp.sort_values("Delta", ascending=True)

fig, ax = plt.subplots(figsize=(7.6, 5.2), dpi=300)
y_pos = np.arange(len(dfp_s))
cols_b = ["#B2182B" if (d > 0 and f < 0.05) else ("#2166AC" if (d < 0 and f < 0.05) else "#99A3A4")
          for d, f in zip(dfp_s["Delta"], dfp_s["FDR"])]
ax.axvline(0, color="#444444", ls="--", lw=0.8)
ax.hlines(y_pos, 0, dfp_s["Delta"], color=cols_b, lw=2.0, alpha=0.85)
ax.scatter(dfp_s["Delta"], y_pos, c=cols_b, s=48, zorder=3, edgecolors="white", lw=0.5)
for i, (_, r) in enumerate(dfp_s.iterrows()):
    star = "***" if r["FDR"] < 1e-4 else ("**" if r["FDR"] < 1e-2 else ("*" if r["FDR"] < 0.05 else ""))
    if star:
        off = 0.06 if r["Delta"] >= 0 else -0.06
        ha = "left" if r["Delta"] >= 0 else "right"
        ax.text(r["Delta"] + off, i, star, va="center", ha=ha, fontsize=8.0, fontweight="bold", color=cols_b[i])
ax.set_yticks(y_pos)
ax.set_yticklabels([f"{r.Protein} ({r.Axis})" for _, r in dfp_s.iterrows()], fontsize=7.6, fontweight="bold")
ax.set_xlabel("Mass-Spec Protein Abundance Shift (Tumor − Normal, log2)", fontsize=9.0, fontweight="bold")
ax.set_title("CPTAC-COAD Proteomics (Tumor n=97 vs Normal n=100)\nMucosal IgA/Goblet Collapse vs MMP7/ITGB2 Surge", fontsize=9.6, fontweight="bold")
ax.set_xlim(dfp_s["Delta"].min() - 0.35, dfp_s["Delta"].max() + 0.35)
plt.tight_layout()
plt.savefig(os.path.join(OUT_S, "Panel_S3B_CPTAC_Protein_Lollipop.png"), dpi=300, facecolor="white")
plt.close()

# ==============================================================================
# Panel S3C: CPTAC-COAD Tumor Protein Scatter: IgG (IGHG1-4) vs Complement (C1Q/C3)
# ==============================================================================
igg_t   = cp_t[igg_c].mean(axis=1)
iga_t   = cp_t[iga_c].mean(axis=1)
comp_t  = cp_t[["C1QA", "C1QB", "C1QC", "C3"]].mean(axis=1)
mhcii_t = cp_t[["HLA-DRA", "HLA-DRB1", "CD74"]].mean(axis=1)
sw_t    = igg_t - iga_t

ok_c = (~igg_t.isna()) & (~comp_t.isna())
r_ic, p_ic = spearmanr(igg_t[ok_c], comp_t[ok_c])
fig, ax = plt.subplots(figsize=(6.4, 5.0), dpi=300)
sns.regplot(x=igg_t[ok_c], y=comp_t[ok_c], ax=ax,
            scatter_kws=dict(s=34, alpha=0.82, color="#984EA3", edgecolors="white", linewidths=0.4),
            line_kws=dict(color="#B2182B", lw=1.8))
ax.set_xlabel("Tumor IgG Heavy Chain Protein (IGHG1–4 Mean log2)", fontsize=9.2, fontweight="bold")
ax.set_ylabel("Tumor Complement Protein (C1QA/B/C/C3 Mean log2)", fontsize=9.2, fontweight="bold")
ax.set_title("CPTAC-COAD Tumors (n = 97): Mass-Spec Protein\nIgG–Complement Co-Abundance Validation", fontsize=10.0, fontweight="bold")
ax.text(0.05, 0.93, f"Spearman r = {r_ic:.3f}\nP = {p_ic:.2e}", transform=ax.transAxes,
        va="top", ha="left", fontsize=9.4, fontweight="bold", color="#B2182B",
        bbox=dict(boxstyle="round,pad=0.32", fc="#FFF5F5", ec="#E6B0AA", lw=0.8))
plt.tight_layout()
plt.savefig(os.path.join(OUT_S, "Panel_S3C_CPTAC_IgG_Complement_Scatter.png"), dpi=300, facecolor="white")
plt.close()

# ==============================================================================
# Panel S3D: CPTAC-COAD Tumor Protein Program Correlation Matrix (n=97)
# ==============================================================================
prog_df = pd.DataFrame({
    "IgG (IGHG1–4)": igg_t,
    "IgG−IgA Switch": sw_t,
    "Complement (C1Q/C3)": comp_t,
    "MHC-II (HLA-DR/CD74)": mhcii_t,
    "ITGB2 (NicheNet)": cp_t["ITGB2"],
    "MMP7 (Metastatic)": cp_t["MMP7"],
    "Mucosal IgA (IGHA1/2)": iga_t,
})
cols_p = list(prog_df.columns)
rmat = np.zeros((len(cols_p), len(cols_p)))
pmat = np.ones((len(cols_p), len(cols_p)))
for i, c1 in enumerate(cols_p):
    for j, c2 in enumerate(cols_p):
        ok = (~prog_df[c1].isna()) & (~prog_df[c2].isna())
        r, p = spearmanr(prog_df[c1][ok], prog_df[c2][ok])
        rmat[i, j], pmat[i, j] = r, p

fig, ax = plt.subplots(figsize=(7.2, 5.2), dpi=300)
im = ax.imshow(rmat, cmap="RdBu_r", vmin=-0.65, vmax=0.65)
for i in range(len(cols_p)):
    for j in range(len(cols_p)):
        st = "***" if pmat[i,j] < 1e-3 else ("**" if pmat[i,j] < 1e-2 else ("*" if pmat[i,j] < 0.05 else ""))
        txt = "1.00" if i == j else f"{rmat[i,j]:.2f}\n{st}"
        tc = "white" if abs(rmat[i,j]) > 0.42 else "#1B2631"
        ax.text(j, i, txt, ha="center", va="center", fontsize=7.6, fontweight="bold", color=tc)
ax.set_xticks(range(len(cols_p))); ax.set_yticks(range(len(cols_p)))
ax.set_xticklabels(cols_p, rotation=32, ha="right", fontsize=8.2, fontweight="bold")
ax.set_yticklabels(cols_p, fontsize=8.2, fontweight="bold")
cb = plt.colorbar(im, ax=ax, fraction=0.042, pad=0.03)
cb.set_label("Spearman r", fontsize=8.5, fontweight="bold")
ax.set_title("CPTAC-COAD Tumor Mass-Spec Protein Network (n = 97)", fontsize=9.8, fontweight="bold", pad=10)
plt.tight_layout()
plt.savefig(os.path.join(OUT_S, "Panel_S3D_CPTAC_Protein_CorMatrix.png"), dpi=300, facecolor="white")
plt.close()

# ==============================================================================
# Panel S3E: CPTAC-COAD Clinical Pathology Integration (n=97 Matched Tumors)
# ==============================================================================
clin_cp = pd.read_csv(os.path.join(ORTHO, "03_CPTAC_Proteomics/_raw/mssm-all_cancers-clinical-clinical_Pan-cancer.May2022.tsv.gz"), sep="\t")
coad_cl = clin_cp[clin_cp["tumor_code"] == "CO"].set_index("case_id")
common = sorted(set(coad_cl.index) & set(cp_t.index))
m_cl = coad_cl.loc[common].copy()
m_cl["IgSwitch"] = sw_t.loc[common].values
m_cl["MMP7"]     = pd.to_numeric(cp_t.loc[common, "MMP7"], errors="coerce").values
m_cl["LN_Pos"]   = pd.to_numeric(m_cl["baseline/number_of_lymph_nodes_positive_for_tumor_by_he_staining"], errors="coerce")
m_cl["Stage_Raw"] = m_cl["baseline/tumor_stage_pathological"].astype(str)
def clean_stage(s):
    if "IV" in s: return "Stage IV"
    if "III" in s: return "Stage III"
    if "II" in s: return "Stage II"
    if "I" in s: return "Stage I"
    return np.nan
m_cl["Stage"] = m_cl["Stage_Raw"].map(clean_stage)
m_cl["LN_Status"] = m_cl["LN_Pos"].map(lambda v: np.nan if pd.isna(v) else ("LN+ (N1/N2)" if v > 0 else "LN− (N0)"))

sub_st = m_cl.dropna(subset=["Stage", "IgSwitch"])
st_order = ["Stage I", "Stage II", "Stage III", "Stage IV"]
st_groups = [sub_st.loc[sub_st["Stage"] == s, "IgSwitch"].values for s in st_order]
_, kw_st = kruskal(*[g for g in st_groups if len(g) >= 2])

sub_ln = m_cl.dropna(subset=["LN_Status", "MMP7"])
ln0 = sub_ln.loc[sub_ln["LN_Status"] == "LN− (N0)", "MMP7"].values
ln1 = sub_ln.loc[sub_ln["LN_Status"] == "LN+ (N1/N2)", "MMP7"].values
_, pv_ln = mannwhitneyu(ln0, ln1)

fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.9), dpi=300)
pal_st = ["#66C2A5", "#8DA0CB", "#FC8D62", "#984EA3"]
sns.boxplot(data=sub_st, x="Stage", y="IgSwitch", order=st_order, palette=pal_st, width=0.55, fliersize=0, ax=axes[0])
sns.stripplot(data=sub_st, x="Stage", y="IgSwitch", order=st_order, color="#222222", size=3.4, alpha=0.65, jitter=0.18, ax=axes[0])
axes[0].axhline(np.median(rn), color="#2166AC", ls="--", lw=1.0, label=f"Normal Med ({np.median(rn):.2f})")
axes[0].set_title(f"CPTAC IgG−IgA Switch by Stage\n(n={len(sub_st)}, Sustained I–IV; KW P={kw_st:.2f})", fontsize=8.8, fontweight="bold")
axes[0].set_xlabel(""); axes[0].set_ylabel("Protein log2(IgG / IgA)", fontsize=8.8, fontweight="bold")
axes[0].tick_params(axis="x", labelsize=8.2); axes[0].legend(fontsize=7.2, frameon=True, loc="lower right")

sns.violinplot(data=sub_ln, x="LN_Status", y="MMP7", order=["LN− (N0)", "LN+ (N1/N2)"], palette=["#8DA0CB", "#B2182B"], inner="box", ax=axes[1])
axes[1].set_title(f"CPTAC Metastatic MMP7 Protein\n(n={len(sub_ln)}, LN+ vs LN− P={pv_ln:.3f})", fontsize=8.8, fontweight="bold")
axes[1].set_xlabel(""); axes[1].set_ylabel("MMP7 Mass-Spec Protein (log2)", fontsize=8.8, fontweight="bold")
axes[1].tick_params(axis="x", labelsize=8.4)
plt.tight_layout()
plt.savefig(os.path.join(OUT_S, "Panel_S3E_CPTAC_Clinical_Stage_LN.png"), dpi=300, facecolor="white")
plt.close()

# ==============================================================================
# Panel S3F: Human Protein Atlas (HPA v24) Official Tissue IHC Matrix
# ==============================================================================
hpa = pd.read_csv(os.path.join(ORTHO, "01_HPA_IHC_Proteins/normal_ihc_data.tsv"), sep="\t")
lvl_map = {"Not detected": 0, "Low": 1, "Medium": 2, "High": 3}
hpa["Score"] = hpa["Level"].map(lvl_map)
genes_hpa = ["PIGR", "MUC2", "CA4", "JCHAIN", "CD55", "MIF", "MS4A1", "CD79A", "HLA-DRA", "CD74", "MZB1", "ITGB2", "CD99"]
tissues   = ["Colon", "Rectum", "Lymph node"]
sub_h = hpa[hpa["Gene name"].isin(genes_hpa) & hpa["Tissue"].isin(tissues)]
# Take max IHC staining intensity across cell types within each tissue (standard HPA tissue-level summary)
piv = sub_h.groupby(["Gene name", "Tissue"])["Score"].max().unstack().reindex(index=genes_hpa, columns=tissues).fillna(0)
lbl_rev = {0: "ND", 1: "Low", 2: "Med", 3: "High"}

fig, ax = plt.subplots(figsize=(6.8, 5.2), dpi=300)
cmap_hpa = matplotlib.colors.ListedColormap(["#F2F4F8", "#BDD7E7", "#6BAED6", "#984EA3"])
im = ax.imshow(piv.values, cmap=cmap_hpa, vmin=-0.5, vmax=3.5, aspect="auto")
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        v = int(piv.values[i, j])
        tc = "white" if v >= 2 else "#2C3E50"
        ax.text(j, i, lbl_rev[v], ha="center", va="center", fontsize=8.4, fontweight="bold", color=tc)
ax.set_xticks(range(len(tissues))); ax.set_xticklabels(["Normal Colon", "Normal Rectum", "Lymph Node"], fontsize=9.0, fontweight="bold")
ax.set_yticks(range(len(genes_hpa))); ax.set_yticklabels(genes_hpa, fontsize=8.6, fontweight="bold")
ax.axhline(5.5, color="#B2182B", ls="--", lw=1.4)
ax.text(2.58, 2.5, "Mucosal IgA /\nEpithelial", rotation=270, va="center", ha="center", fontsize=8.0, fontweight="bold", color="#2166AC")
ax.text(2.58, 9.5, "Humoral B/TLS /\nNicheNet Axis", rotation=270, va="center", ha="center", fontsize=8.0, fontweight="bold", color="#984EA3")
ax.set_xlim(-0.5, 2.85)
ax.set_title("Human Protein Atlas (HPA v24) Tissue IHC\nMucosal Barrier vs Lymphoid Humoral Niche", fontsize=9.8, fontweight="bold", pad=10)
plt.tight_layout()
plt.savefig(os.path.join(OUT_S, "Panel_S3F_HPA_v24_Tissue_IHC_Atlas.png"), dpi=300, facecolor="white")
plt.close()

print(f"[ALL DONE] Supplementary Figure S3 Panels Generated! Paired CPTAC P={pv_pair:.2e}, IgG-Comp r={r_ic:.3f} (P={p_ic:.2e})")
