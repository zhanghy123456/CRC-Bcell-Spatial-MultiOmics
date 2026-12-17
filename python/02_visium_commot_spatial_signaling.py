#!/usr/bin/env python3
"""
NON-DUPLICATE SUPPLEMENTARY FIGURE S4 REPLICATION (PATIENT 17: CTC17P vs CTC17M):
  - #37_COMMOT_NatMethods2023_SpatialCCC (ct.tl.spatial_communication + communication_direction + plot_cell_communication)
  - #35_BANKSY (prabhakarlab/Banksy_py: initialize_banksy + generate_banksy_matrix lambda=0.8 max_m=1 + run_Leiden_partition)
Provides completely independent patient-level replication on GSM8265213_CTC17P vs GSM8265214_CTC17M
so Supplementary Figure S4 has ZERO overlap with Main Figure 8 (which shows Patient 21: CTC21P/CTC21M)!
"""
import os, sys, gzip, json, types, inspect
import numpy as np, pandas as pd
import scipy.io
import scanpy as sc, anndata as ad
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/tmp/r_pkgs_install/Banksy_py/src")
sys.modules.setdefault("karateclub", types.ModuleType("karateclub"))

import commot as ct
import banksy
from banksy.initialize_banksy import initialize_banksy
from banksy.embed_banksy import generate_banksy_matrix
from banksy.cluster_methods import run_Leiden_partition
from banksy_utils.umap_pca import pca_umap

print("  commot.__file__:", ct.__file__)
print("  banksy.__file__:", banksy.__file__)

ROOT = os.environ.get("PROJECT_DIR", ".")
OUT_N   = os.path.join(ROOT, "Nuclear_5Weapons")
GSE_DIR = "data/GSE267401"

df_cc = pd.read_csv(os.path.join(OUT_N, "CellChatDB_human_for_COMMOT.csv"))
target_pws = ["COMPLEMENT", "MIF", "BAFF", "APRIL", "CD99", "APP"]
df_lr = df_cc[df_cc["pathway_name"].isin(target_pws)][["ligand", "receptor", "pathway_name", "annotation"]].reset_index(drop=True)

def load_visium(prefix, label):
    mtx = scipy.io.mmread(os.path.join(GSE_DIR, f"{prefix}_matrix.mtx.gz")).tocsr().T
    with gzip.open(os.path.join(GSE_DIR, f"{prefix}_barcodes.tsv.gz"), "rt") as f:
        barcodes = [l.strip() for l in f]
    with gzip.open(os.path.join(GSE_DIR, f"{prefix}_features.tsv.gz"), "rt") as f:
        genes = [l.strip().split("\t")[1] if "\t" in l else l.strip() for l in f]
    pos_path = os.path.join(GSE_DIR, f"{prefix}_tissue_positions.csv.gz")
    pos = pd.read_csv(pos_path)
    if "barcode" not in pos.columns:
        pos = pd.read_csv(pos_path, header=None, names=["barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres"])
    pos = pos.set_index("barcode")
    with gzip.open(os.path.join(GSE_DIR, f"{prefix}_scalefactors.json.gz"), "rt") as f:
        sf = json.load(f)
    hires_sf = float(sf.get("tissue_hires_scalef", 1.0))
    spot_diam = float(sf.get("spot_diameter_fullres", 90.0)) * hires_sf
    with gzip.open(os.path.join(GSE_DIR, f"{prefix}_tissue_hires_image.png.gz"), "rb") as f:
        he = np.array(Image.open(f).convert("RGB"))
    adata = ad.AnnData(X=mtx.astype(np.float32))
    adata.obs_names = pd.Index(barcodes); adata.var_names = pd.Index(genes); adata.var_names_make_unique()
    common = adata.obs_names.intersection(pos.index)
    adata = adata[common].copy(); p_sub = pos.loc[common]
    if "in_tissue" in p_sub.columns:
        adata = adata[p_sub["in_tissue"].values == 1].copy()
        p_sub = p_sub.loc[adata.obs_names]
    adata.obsm["spatial"] = np.column_stack([p_sub["pxl_col_in_fullres"].values * hires_sf,
                                             p_sub["pxl_row_in_fullres"].values * hires_sf]).astype(np.float64)
    adata.uns["hires_img"] = he; adata.uns["spot_diam_hires"] = spot_diam
    sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
    print(f"  Loaded {label}: {adata.n_obs} spots x {adata.n_vars} genes")
    return adata

slides17 = [("GSM8265213_CTC17P", "Patient 17 Primary\n(CTC17P)"), ("GSM8265214_CTC17M", "Patient 17 Liver Met\n(CTC17M)")]
ad17 = {}
flux17 = []
for prefix, label in slides17:
    adata = load_visium(prefix, label.replace("\n", " "))
    dis_thr = float(adata.uns["spot_diam_hires"] * 6.5)
    df_f = ct.pp.filter_lr_database(df_lr, adata, min_cell_pct=0.01)
    ct.tl.spatial_communication(adata, database_name="cellchat", df_ligrec=df_f, dis_thr=dis_thr,
                                heteromeric=True, pathway_sum=True, cot_eps_p=0.1, cot_rho=10.0, cot_nitermax=500)
    sdf = adata.obsm["commot-cellchat-sum-sender"]
    for pw in target_pws:
        if f"s-{pw}" in sdf.columns:
            ct.tl.communication_direction(adata, database_name="cellchat", pathway_name=pw, k=5)
            flux17.append({"Prefix": prefix, "Pathway": pw, "Mean_Sender_Flux": float(sdf[f"s-{pw}"].mean())})
    ad17[prefix] = adata

f17_df = pd.DataFrame(flux17)
f17_df.to_csv(os.path.join(OUT_N, "COMMOT_Patient17_Flux_Summary.tsv"), sep="\t", index=False)
print("=== [VERIFIED Patient 17 #37 COMMOT Flux] ===\n", f17_df.to_string(index=False))

# S4A: Official COMMOT streamlines on Patient 17
plot_pws = [pw for pw in ["COMPLEMENT", "MIF", "BAFF"] if f"s-{pw}" in ad17["GSM8265213_CTC17P"].obsm["commot-cellchat-sum-sender"].columns]
fig, axes = plt.subplots(2, len(plot_pws), figsize=(12.2, 7.6), dpi=300)
fig.patch.set_facecolor("white")
for r_idx, (prefix, label) in enumerate(slides17):
    adata = ad17[prefix]; he = adata.uns["hires_img"]; xy = adata.obsm["spatial"]
    pad = 45
    xmin, xmax = max(0, xy[:,0].min()-pad), min(he.shape[1], xy[:,0].max()+pad)
    ymin, ymax = max(0, xy[:,1].min()-pad), min(he.shape[0], xy[:,1].max()+pad)
    for c_idx, pw in enumerate(plot_pws):
        ax = axes[r_idx, c_idx]
        ax.imshow(he, alpha=0.86)
        ct.pl.plot_cell_communication(
            adata, database_name="cellchat", pathway_name=pw, plot_method="stream",
            background="summary", background_legend=False, summary="receiver",
            cmap="inferno", ndsize=6, normalize_v=True, normalize_v_quantile=0.95,
            arrow_color="#0A192F", stream_density=1.05, stream_linewidth=1.05, stream_cutoff_perc=15, ax=ax
        )
        for coll in ax.collections:
            if hasattr(coll, "set_alpha") and coll.__class__.__name__ == "PathCollection":
                coll.set_alpha(0.42)
        ax.set_xlim(xmin, xmax); ax.set_ylim(ymax, ymin); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        mf = f17_df[(f17_df["Prefix"]==prefix) & (f17_df["Pathway"]==pw)]["Mean_Sender_Flux"].values[0]
        if r_idx == 0:
            ax.set_title(f"{pw} Spatial OT Streamlines\n(Mean OT Flux = {mf:.3f})", fontsize=9.6, fontweight="bold", pad=4)
        else:
            ax.set_title(f"(Mean OT Flux = {mf:.3f})", fontsize=9.2, fontweight="bold", color="#B2182B", pad=3)
        if c_idx == 0:
            ax.text(-0.04, 0.5, label, transform=ax.transAxes, rotation=90, va="center", ha="right", fontsize=10.0, fontweight="bold")
fig.suptitle("Independent Replication (Patient 17, GSE267401): COMMOT Spatial OT Streamlines on Real H&E",
             fontsize=10.8, fontweight="bold", y=0.985)
plt.tight_layout(rect=[0.03, 0, 1, 0.955], w_pad=0.6, h_pad=0.7)
fig.savefig(os.path.join(OUT_N, "Panel_S4A_Patient17_COMMOT_RealHE.png"), dpi=300, facecolor="white")
plt.close(fig)

sig_dict = {
    "Tumor Core":  ["EPCAM","CEACAM5","KRT8","KRT18","KRT19","MYC"],
    "Humoral / TLS": ["MS4A1","CD79A","IGHG1","IGHG2","IGHA1","JCHAIN","MZB1","CXCL13","CCL19"],
    "Invasive Front / C1Q+": ["C1QA","C1QB","C1QC","C3","C3AR1","C5AR1","SPP1","CD68"],
    "Fibrotic Stroma": ["COL1A1","COL1A2","COL3A1","FAP","POSTN","FN1","ACTA2","VIM"],
    "Normal / Parenchyma": ["MUC2","ZG16","PIGR","CA1","ALB","APOA1","HP","SERPINA1"],
}
pal_roles = {"Tumor Core":"#D62728","Invasive Front / C1Q+":"#FF7F0E","Humoral / TLS":"#1F77B4","Fibrotic Stroma":"#9467BD","Normal / Parenchyma":"#2CA02C"}
extra_cols = ["#E377C2","#17BECF","#8C564B","#BCBD22","#7F7F7F"]

fig, axes = plt.subplots(1, 2, figsize=(9.4, 5.6), dpi=300)
fig.patch.set_facecolor("white")
for idx, (prefix, label) in enumerate(slides17):
    ad_full = ad17[prefix]; he = ad_full.uns["hires_img"]; xy = ad_full.obsm["spatial"]
    ad_b = ad_full.copy()
    sc.pp.highly_variable_genes(ad_b, n_top_genes=2000, flavor="seurat")
    hvgs = ad_b.var["highly_variable"].values.copy()
    for gs in sig_dict.values():
        for g in gs:
            if g in ad_b.var_names: hvgs[ad_b.var_names.get_loc(g)] = True
    ad_b = ad_b[:, hvgs].copy()
    ad_b.obs["xcoord"] = xy[:,0]; ad_b.obs["ycoord"] = xy[:,1]; ad_b.obsm["coord_xy"] = xy.copy()
    bdict = initialize_banksy(ad_b, coord_keys=("xcoord","ycoord","coord_xy"), num_neighbours=15,
                              nbr_weight_decay="scaled_gaussian", max_m=1, plt_edge_hist=False,
                              plt_nbr_weights=False, plt_agf_angles=False, plt_theta=False)
    bdict, _ = generate_banksy_matrix(ad_b, bdict, lambda_list=[0.8], max_m=1, plot_std=False, save_matrix=False, verbose=False)
    pca_umap(bdict, pca_dims=[20], plt_remaining_var=False, add_umap=False)
    res_df, _ = run_Leiden_partition(bdict, resolutions=[0.45], num_nn=30, partition_seed=1234, match_labels=False)
    lbl = res_df["labels"].iloc[0]
    labels = (lbl.dense if hasattr(lbl, "dense") else np.asarray(lbl)).astype(str)
    # Biological annotation
    sc_s = {}
    for nm, gs in sig_dict.items():
        gs_in = [g for g in gs if g in ad_full.var_names]
        arr = ad_full[:, gs_in].X
        arr = arr.toarray() if hasattr(arr, "toarray") else np.asarray(arr)
        v = arr.mean(axis=1); sc_s[nm] = (v - v.mean()) / (v.std() + 1e-8)
    means = pd.DataFrame(sc_s).assign(dom=labels).groupby("dom").mean()
    dmap, used = {}, {}
    for d in means.index:
        base = means.loc[d].idxmax(); used[base] = used.get(base, 0) + 1
        dmap[d] = base if used[base] == 1 else f"{base} ({used[base]})"
    doms = pd.Series(labels).map(dmap).values

    ax = axes[idx]; ax.imshow(he, alpha=0.82)
    ex_i = 0
    for dn in sorted(set(doms)):
        mk = (doms == dn); base = dn.split(" (")[0]
        col = pal_roles[base] if (base in pal_roles and "(" not in dn) else extra_cols[ex_i % len(extra_cols)]
        if "(" in dn: ex_i += 1
        ax.scatter(xy[mk,0], xy[mk,1], s=7.5, c=col, alpha=0.72, edgecolors="none", label=f"{dn} ({100*mk.mean():.1f}%)")
    cx, cy = 0.5 * (xy[:,0].min() + xy[:,0].max()), 0.5 * (xy[:,1].min() + xy[:,1].max())
    half = 0.5 * max(xy[:,0].max() - xy[:,0].min(), xy[:,1].max() - xy[:,1].min()) * 1.07
    ax.set_xlim(max(0, cx - half), min(he.shape[1], cx + half))
    ax.set_ylim(min(he.shape[0], cy + half), max(0, cy - half))
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for spn in ax.spines.values(): spn.set_color("#444444"); spn.set_linewidth(0.75)
    ax.set_title(f"{label.replace(chr(10),' ')}\nBANKSY (λ=0.8, {len(set(doms))} Spatial Domains)", fontsize=9.5, fontweight="bold", pad=5)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=7.0, markerscale=1.5, handletextpad=0.25, columnspacing=0.6)
fig.suptitle("Independent Replication (Patient 17, GSE267401): BANKSY Spatial Domains on Real H&E",
             fontsize=10.5, fontweight="bold", y=0.975)
fig.subplots_adjust(left=0.015, right=0.985, top=0.845, bottom=0.23, wspace=0.05)
fig.savefig(os.path.join(OUT_N, "Panel_S4C_Patient17_Banksy_RealHE.png"), dpi=300, facecolor="white")
plt.close(fig)
print("[ALL DONE] Independent Patient 17 #37 COMMOT + #35 BANKSY Complete!")
