import os, time
import h5py, numpy as np, pandas as pd
from scipy import sparse
from scipy.io import mmwrite

t0 = time.time()
h5_path = "data/final_crc_atlas-adata.h5ad"
out_dir = os.environ.get("OUT_DIR", "results")

def read_col(grp, key):
    obj = grp[key]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = [c.decode("utf-8", errors="ignore") if isinstance(c, bytes) else str(c) for c in obj["categories"][:]]
        return np.array([cats[c] if c >= 0 else "NA" for c in obj["codes"][:]], dtype=object)
    raw = obj[:]
    return np.array([x.decode("utf-8", errors="ignore") if isinstance(x, bytes) else str(x) for x in raw], dtype=object) if raw.dtype.kind in ("S","O") else raw

print(">>> [1/4]  4.26M  4.26M & 804k B/Plasma ...", flush=True)
with h5py.File(h5_path, "r") as f:
    cols = ["dataset","patient_id","sample_id","sample_type","sample_tissue",
            "atlas_cell_type_coarse","atlas_cell_type_middle","atlas_cell_type_fine",
            "APC_status","TP53_status","KRAS_status","BRAF_status",
            "CMS_type_Guinney_2015_Nat_Med","microsatellite_status","tumor_stage"]
    cols = [c for c in cols if c in f["obs"]]
    meta = pd.DataFrame({c: read_col(f["obs"], c) for c in cols})
    barcodes = read_col(f["obs"], "_index")
    meta["Barcode"] = barcodes

    st = meta["sample_type"].astype(str).str.lower()
    ts = meta["sample_tissue"].astype(str).str.lower()
    site = np.full(len(meta), "Other", dtype=object)
    site[st.isin(["adjacent normal", "healthy normal"])] = "Normal"
    site[st == "primary tumor"] = "Primary_CRC"
    site[st == "lymph node"] = "LN_Met"
    site[(st == "metastasis") & (ts.str.contains("liver|hepatic"))] = "Liver_Met"
    meta["Site4"] = site

    apc = meta["APC_status"].astype(str).str.lower()
    tp53 = meta["TP53_status"].astype(str).str.lower()
    cm = np.full(len(meta), "Unknown", dtype=object)
    cm[(apc == "mut") & (tp53 == "mut")] = "Dou_Mut"
    cm[(apc == "mut") & (tp53 == "wt")]  = "APC_Only"
    cm[(apc == "wt")  & (tp53 == "mut")] = "TP53_Only"
    cm[(apc == "wt")  & (tp53 == "wt")]  = "Double_WT"
    meta["CoMut_Status"] = cm

    sub4 = meta[meta["Site4"] != "Other"]
    sub4[["Site4","atlas_cell_type_coarse","CoMut_Status"]].to_csv(
        os.path.join(out_dir, "Full_3.5M_Site4_Lineage_Meta.tsv"), sep="\t", index=False
    )
    b_mask = sub4["atlas_cell_type_fine"].astype(str).str.contains("B cell|Plasma|GC B", case=False, na=False)
    b_full = sub4.loc[b_mask, ["Site4","atlas_cell_type_fine","CoMut_Status","dataset","patient_id"]]
    b_full.to_csv(os.path.join(out_dir, "Full_BPlasma_Site4_Fine_Meta.tsv"), sep="\t", index=False)
    print(f"    Full 4-site cells: {len(sub4):,} | Full B/Plasma cells: {len(b_full):,}", flush=True)
    print(pd.crosstab(b_full["atlas_cell_type_fine"], b_full["Site4"]))

    vkeys = list(f["var"].keys())
    gcol = "GeneSymbol" if "GeneSymbol" in vkeys else "_index"
    genes = read_col(f["var"], gcol)
    n_genes = len(genes)
    _, uniq_idx = np.unique(genes, return_index=True)
    uniq_idx = np.sort(uniq_idx)
    valid_g = uniq_idx[(genes[uniq_idx] != "") & (genes[uniq_idx] != "nan")]
    print(f"    Genes total={n_genes:,} | unique valid={len(valid_g):,}", flush=True)

    rng = np.random.default_rng(1234)
    sel_multi = []
    for sname, target_n in [("Normal", 10000), ("Primary_CRC", 16000), ("LN_Met", 11000), ("Liver_Met", 11000)]:
        idx_s = np.where(meta["Site4"].values == sname)[0]
        if sname == "Liver_Met":
            unb = idx_s[np.isin(meta["dataset"].values[idx_s], ["Liu_2024_mixCD45PosCD45Neg","Ji_2024_scopeV2","Terekhanova_2023_HTAN","WUSTL_HTAN","Wang_2023_CD45Pos","Wang_2023_CD45Neg","Wu_2022_CD45Pos"])]
            if len(unb) >= target_n: idx_s = unb
        cts = meta["atlas_cell_type_coarse"].values[idx_s]
        known = idx_s[meta["CoMut_Status"].values[idx_s] != "Unknown"]
        if len(known) > 0 and sname in ("Primary_CRC", "LN_Met"):
            n_k = min(len(known), int(target_n * 0.65))
            p1 = rng.choice(known, size=n_k, replace=False)
            rem = np.setdiff1d(idx_s, p1)
            p2 = rng.choice(rem, size=min(len(rem), target_n - n_k), replace=False)
            pick = np.concatenate([p1, p2])
        else:
            pick = rng.choice(idx_s, size=min(len(idx_s), target_n), replace=False)
        sel_multi.append(pick)
    idx_multi = np.sort(np.unique(np.concatenate(sel_multi)))
    print(f">>> [2/4]  48k : {len(idx_multi):,} cells", flush=True)

    idx_b_all = np.where((meta["Site4"].values != "Other") &
                         meta["atlas_cell_type_fine"].astype(str).str.contains("B cell|Plasma|GC B", case=False, na=False).values)[0]
    sel_b = []
    for sname, cap in [("Normal", 5000), ("Primary_CRC", 8000), ("LN_Met", 5500), ("Liver_Met", 5500)]:
        ix = idx_b_all[meta["Site4"].values[idx_b_all] == sname]
        pick = rng.choice(ix, size=min(len(ix), cap), replace=False) if len(ix) > cap else ix
        sel_b.append(pick)
    idx_b = np.sort(np.unique(np.concatenate(sel_b)))
    print(f">>> [3/4]  24k B/Plasma : {len(idx_b):,} cells", flush=True)

    X_grp = f["X"]
    indptr = X_grp["indptr"][:]
    X_data = X_grp["data"]
    X_idx  = X_grp["indices"]

    def dump_subset(row_indices, prefix):
        t1 = time.time()
        sub_dir = os.path.join(out_dir, prefix)
        os.makedirs(sub_dir, exist_ok=True)
        n_r = len(row_indices)
        d_list, i_list, p_list = [], [], [0]
        for k, r in enumerate(row_indices):
            s0, s1 = int(indptr[r]), int(indptr[r + 1])
            if s1 > s0:
                d_list.append(X_data[s0:s1])
                i_list.append(X_idx[s0:s1])
                p_list.append(p_list[-1] + (s1 - s0))
            else:
                p_list.append(p_list[-1])
        data_all = np.concatenate(d_list) if d_list else np.array([], dtype=np.float32)
        idx_all  = np.concatenate(i_list) if i_list else np.array([], dtype=np.int32)
        csr = sparse.csr_matrix((data_all, idx_all, np.array(p_list, dtype=np.int64)), shape=(n_r, n_genes))
        csr = csr[:, valid_g]
        csc = csr.T.tocsc()
        g_keep = np.diff(csc.tocsr().indptr) >= 15
        csc = csc[g_keep, :]
        g_out = genes[valid_g][g_keep]
        mmwrite(os.path.join(sub_dir, "matrix.mtx"), csc)
        pd.Series(g_out).to_csv(os.path.join(sub_dir, "genes.tsv"), index=False, header=False)
        m_out = meta.iloc[row_indices].copy()
        m_out["Cell_UID"] = [f"C{i:06d}" for i in range(n_r)]
        m_out.to_csv(os.path.join(sub_dir, "metadata.tsv"), sep="\t", index=False)
        print(f"    [DUMPED {prefix}] shape={csc.shape[0]} genes x {csc.shape[1]} cells | nnz={csc.nnz:,} | {time.time()-t1:.1f}s", flush=True)

    print(">>> [4/4] ...", flush=True)
    dump_subset(idx_multi, "mtx_MultiSite_48k")
    dump_subset(idx_b, "mtx_BPlasma_24k")

print(f"[ALL PYTHON EXTRACTION DONE] total {time.time()-t0:.1f}s", flush=True)
