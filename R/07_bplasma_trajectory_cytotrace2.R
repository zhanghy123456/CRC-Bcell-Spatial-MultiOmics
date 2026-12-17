set.seed(1234)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggpubr); library(ggridges); library(patchwork); library(scales); library(viridis)
  library(ComplexHeatmap); library(circlize); library(grid)
  library(monocle); library(CytoTRACE2); library(clusterProfiler); library(org.Hs.eg.db)
})

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out6 <- file.path(ROOT, "Fig6_BPlasma_Monocle2_CytoTRACE2")
source("config/palette.R")

sc_sci <- readRDS(file.path(ROOT, "01_data/CRC_BPlasma_APC_CSMD1_Scissor.rds"))
b_keep <- c("Naive B","Memory B","GC B","TAAB (Activated B)","Plasmablast","IgA+ Plasma","IgG+ Plasma")
sc_sci <- sc_sci[, sc_sci$B_Subtype %in% b_keep]
sc_sci$B_Subtype <- factor(sc_sci$B_Subtype, levels = b_keep)
sc_sci$Site4     <- factor(sc_sci$Site4, levels = names(PAL_SITE4))
pal_b7 <- PAL_B8[b_keep]

idx_m2 <- unlist(lapply(split(seq_len(ncol(sc_sci)), sc_sci$B_Subtype), function(ix) sample(ix, min(length(ix), 300))))
sc_m2  <- sc_sci[, idx_m2]

cnt_m <- GetAssayData(sc_m2, assay = "RNA", layer = "counts")
nz <- cnt_m@x[1:min(2000, length(cnt_m@x))]
if (!all(abs(nz - round(nz)) < 1e-4)) {
  cnt_m@x <- round(expm1(cnt_m@x))
}
expr_data_m <- GetAssayData(sc_m2, assay = "RNA", layer = "data")

ct2_res <- tryCatch({
  cytotrace2(input = as.matrix(cnt_m[Matrix::rowSums(cnt_m > 0) >= 10, , drop = FALSE]),
             species = "human", is_seurat = FALSE, slot_type = "counts",
             ncores = 8, seed = 1234)
}, error = function(e) {
  cat("  [WARN CytoTRACE2 fallback 1-core]:", conditionMessage(e), "\n")
  cytotrace2(input = as.matrix(cnt_m[Matrix::rowSums(cnt_m > 0) >= 10, , drop = FALSE]),
             species = "human", is_seurat = FALSE, slot_type = "counts",
             ncores = 1, seed = 1234)
})
ct2_score_col <- intersect(c("CytoTRACE2_Score", "CytoTRACE2_Relative", "score"), colnames(ct2_res))[1]
sc_m2$CytoTRACE2_Score <- as.numeric(ct2_res[colnames(sc_m2), ct2_score_col])
cat("  [VERIFIED CytoTRACE2 median potency by Subtype]:\n")
print(sc_m2@meta.data |> dplyr::group_by(B_Subtype) |>
        dplyr::summarise(med_potency = round(median(CytoTRACE2_Score, na.rm = TRUE), 3)))

pd <- new("AnnotatedDataFrame", data = sc_m2@meta.data)
fd <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = rownames(cnt_m), row.names = rownames(cnt_m)))
cds <- newCellDataSet(cnt_m, phenoData = pd, featureData = fd,
                      lowerDetectionLimit = 0.5, expressionFamily = negbinomial.size())
cds <- estimateSizeFactors(cds)

sc_m2 <- FindVariableFeatures(sc_m2, nfeatures = 1800, verbose = FALSE)
key_ord <- intersect(c("MS4A1","CD79A","TCL1A","IGHD","CD27","BCL6","RGS13","CD69","CD83","BCL2A1",
                       "DUSP2","COTL1","NR4A2","TNF","LTB","MKI67","TOP2A","XBP1","MZB1","PRDM1",
                       "JCHAIN","SDC1","IGHA1","IGHA2","IGHG1","IGHG2","IGHG3","IGHG4"), rownames(cds))
ord_genes <- unique(c(head(VariableFeatures(sc_m2), 1400), key_ord))
cds <- setOrderingFilter(cds, ord_genes)
cds <- reduceDimension(cds, max_components = 2, method = "DDRTree", norm_method = "log", pseudo_expr = 1, verbose = FALSE)
m2_ok <- tryCatch({
  cds <- orderCells(cds)
  st_nb <- table(pData(cds)$State, pData(cds)$B_Subtype)
  root_st <- names(which.max(st_nb[, "Naive B"] / pmax(rowSums(st_nb), 1)))
  cds <- tryCatch(orderCells(cds, root_state = root_st), error = function(e) cds)
  TRUE
}, error = function(e) {
  message("Monocle2 ordering fallback to slingshot: ", conditionMessage(e))
  library(slingshot)
  rd <- t(reducedDimS(cds))
  sl <- slingshot(rd, clusterLabels = as.character(pData(cds)$B_Subtype), start.clus = "Naive B")
  pt_mat <- slingPseudotime(sl)
  pt_v <- apply(pt_mat, 1, function(r) mean(r, na.rm = TRUE))
  pt_v[is.na(pt_v)] <- median(pt_v, na.rm = TRUE)
  pData(cds)$Pseudotime <- as.numeric(pt_v)
  wt_m <- slingCurveWeights(sl)
  st_v <- paste0("B", apply(wt_m, 1, which.max))
  pData(cds)$State <- factor(st_v)
  FALSE
})
saveRDS(cds, file.path(out6, "Monocle2_BPlasma_DDRTree_CDS.rds"))

dd_coords <- t(reducedDimS(cds)); colnames(dd_coords) <- c("Dim1", "Dim2")
m2_df <- cbind(pData(cds), dd_coords)
fwrite(m2_df, file.path(out6, "Monocle2_CytoTRACE2_BPlasma_CoordsMeta.tsv"), sep = "\t")

safe_traj <- function(col_by, sz = 0.65, show_bp = FALSE) {
  if (isTRUE(m2_ok)) {
    plot_cell_trajectory(cds, color_by = col_by, cell_size = sz, show_branch_points = show_bp)
  } else {
    ggplot(m2_df, aes(x = Dim1, y = Dim2, color = .data[[col_by]])) +
      geom_point(size = sz, alpha = 0.85) + labs(x = "DDRTree 1", y = "DDRTree 2")
  }
}
p_a1 <- safe_traj("Pseudotime", 0.65, TRUE) +
        scale_color_viridis_c(option = "inferno", name = "Pseudotime") +
        labs(title = "Monocle2 DDRTree Pseudotime") + theme_classic(base_size = 10) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5), legend.position = "right")
p_a2 <- safe_traj("State", 0.65, TRUE) +
        scale_color_brewer(palette = "Set2", name = "State") +
        labs(title = "Developmental Branch States") + theme_classic(base_size = 10) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5), legend.position = "right")
ggsave(file.path(out6, "Panel_A_Monocle2_Pseudotime_and_State.png"), p_a1 | p_a2, width = 10.2, height = 4.6, dpi = 300, bg = "white")

p_b1 <- safe_traj("B_Subtype", 0.65, FALSE) +
        scale_color_manual(values = pal_b7, name = NULL) +
        labs(title = "B / Plasma Subtypes on DDRTree") + theme_classic(base_size = 10) +
        guides(color = guide_legend(ncol = 2, override.aes = list(size = 2.6))) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
              legend.position = "bottom", legend.text = element_text(size = 8.2, face = "bold"))
p_b2 <- safe_traj("Site4", 0.5, FALSE) +
        facet_wrap(~ Site4, nrow = 2) +
        scale_color_manual(values = PAL_SITE4, name = NULL) +
        labs(title = "Organ-Specific Branch Collapse (LN vs Liver Met)") + theme_classic(base_size = 9.2) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
              legend.position = "none",
              strip.background = element_rect(fill = "#F0F3F7", color = "grey65"),
              strip.text = element_text(face = "bold", size = 8.8))
ggsave(file.path(out6, "Panel_B_Monocle2_Subtype_and_Site4_Facets.png"),
       (p_b1 | p_b2) + plot_layout(widths = c(1.0, 1.25)), width = 11.4, height = 5.0, dpi = 300, bg = "white")

p_c1 <- safe_traj("CytoTRACE2_Score", 0.65, FALSE) +
        scale_color_viridis_c(option = "mako", direction = -1, name = "Potency") +
        labs(title = "CytoTRACE2 Developmental Potency") + theme_classic(base_size = 10) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2), legend.position = "right")
p_c2 <- ggplot(m2_df, aes(x = reorder(B_Subtype, -CytoTRACE2_Score, FUN = median), y = CytoTRACE2_Score, fill = B_Subtype)) +
        geom_violin(trim = TRUE, scale = "width", alpha = 0.85, linewidth = 0.25) +
        geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, linewidth = 0.3) +
        stat_compare_means(method = "kruskal.test", label.x = 1.2, size = 3.1) +
        scale_fill_manual(values = pal_b7) +
        labs(title = "Potency Hierarchy", x = NULL, y = "CytoTRACE2 Potency Score") +
        theme_classic(base_size = 9.8) +
        theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
              axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 8.4))
ggsave(file.path(out6, "Panel_C_CytoTRACE2_Potency_Trajectory_and_Rank.png"),
       (p_c1 | p_c2) + plot_layout(widths = c(1.05, 1.0)), width = 10.2, height = 4.6, dpi = 300, bg = "white")

p_d1 <- ggplot() +
  geom_point(data = dplyr::filter(m2_df, Scissor_DouMut == "Background"), aes(x = Dim1, y = Dim2),
             color = "#D8DCE2", size = 0.55, alpha = 0.5) +
  geom_point(data = dplyr::filter(m2_df, Scissor_DouMut != "Background"), aes(x = Dim1, y = Dim2, color = Scissor_DouMut),
             size = 1.25, alpha = 0.92) +
  scale_color_manual(values = c("Scissor+ (DouMut)"="#B2182B","Scissor- (Other)"="#2166AC"), name = NULL) +
  labs(title = "Scissor (APC+CSMD1) on Trajectory", x = "Component 1", y = "Component 2") +
  theme_classic(base_size = 9.8) +
  guides(color = guide_legend(override.aes = list(size = 2.8))) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
        legend.position = "bottom", legend.text = element_text(size = 8.4, face = "bold"))

p_d2 <- ggplot() +
  geom_point(data = dplyr::filter(m2_df, Scissor_DSS == "Background"), aes(x = Dim1, y = Dim2),
             color = "#D8DCE2", size = 0.55, alpha = 0.5) +
  geom_point(data = dplyr::filter(m2_df, Scissor_DSS != "Background"), aes(x = Dim1, y = Dim2, color = Scissor_DSS),
             size = 1.25, alpha = 0.92) +
  scale_color_manual(values = c("Scissor+ (Worse DSS)"="#D95F02","Scissor- (Better DSS)"="#1B9E77"), name = NULL) +
  labs(title = "Scissor (TCGA DSS) on Trajectory", x = "Component 1", y = "Component 2") +
  theme_classic(base_size = 9.8) +
  guides(color = guide_legend(override.aes = list(size = 2.8))) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
        legend.position = "bottom", legend.text = element_text(size = 8.4, face = "bold"))

ggsave(file.path(out6, "Panel_D_Scissor_APC_CSMD1_DSS_on_Trajectory.png"),
       p_d1 | p_d2, width = 10.2, height = 4.6, dpi = 300, bg = "white")

kin_genes <- intersect(c("MS4A1","CD83","BCL2A1","LTB","XBP1","PRDM1","IGHA1","IGHG1"), rownames(expr_data_m))
df_kin <- as.data.frame(t(as.matrix(expr_data_m[kin_genes, colnames(sc_m2), drop = FALSE])))
df_kin$Pseudotime <- m2_df$Pseudotime
df_kin$B_Subtype  <- m2_df$B_Subtype
df_kin_long <- df_kin |> tidyr::pivot_longer(cols = dplyr::all_of(kin_genes), names_to = "Gene", values_to = "Expr")
df_kin_long$Gene <- factor(df_kin_long$Gene, levels = kin_genes)

p_e <- ggplot(df_kin_long, aes(x = Pseudotime, y = Expr)) +
  geom_point(aes(color = B_Subtype), size = 0.35, alpha = 0.35) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 5), color = "#111111", linewidth = 1.05, se = TRUE, fill = "#BDC3C7") +
  facet_wrap(~ Gene, nrow = 2, scales = "free_y") +
  scale_color_manual(values = pal_b7, name = NULL) +
  labs(title = "B-Cell Activation to IgA/IgG Class-Switch Pseudotime Kinetics", x = "Monocle2 Pseudotime", y = "Normalized Expression") +
  theme_classic(base_size = 9.5) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.4, alpha = 1))) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
        legend.position = "bottom", legend.text = element_text(size = 8.0, face = "bold"),
        strip.background = element_rect(fill = "#F0F3F7", color = "grey65"),
        strip.text = element_text(face = "bold.italic", size = 9.2))
ggsave(file.path(out6, "Panel_E_IgA_to_IgG_Pseudotime_Kinetics.png"), p_e, width = 10.2, height = 5.4, dpi = 300, bg = "white")

p_f1 <- ggplot(m2_df, aes(x = Pseudotime, y = reorder(B_Subtype, Pseudotime, FUN = median), fill = B_Subtype)) +
  geom_density_ridges(alpha = 0.85, scale = 1.35, color = "white", linewidth = 0.35) +
  scale_fill_manual(values = pal_b7) +
  labs(title = "Subtype Pseudotime Density", x = NULL, y = NULL) +
  theme_classic(base_size = 9.6) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 10.0),
        axis.text.y = element_text(face = "bold", size = 8.6))

p_f2 <- ggplot(m2_df, aes(x = Pseudotime, y = Site4, fill = Site4)) +
  geom_density_ridges(alpha = 0.85, scale = 1.25, color = "white", linewidth = 0.35) +
  scale_fill_manual(values = PAL_SITE4) +
  labs(title = "Anatomical Site Pseudotime Shift", x = "Monocle2 Pseudotime", y = NULL) +
  theme_classic(base_size = 9.6) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 10.0),
        axis.text.y = element_text(face = "bold", size = 8.8))

ggsave(file.path(out6, "Panel_F_ggridges_Pseudotime_Subtype_and_Site4.png"),
       p_f1 / p_f2 + plot_layout(heights = c(1.3, 1.0)), width = 6.8, height = 5.4, dpi = 300, bg = "white")

ord_pt <- order(m2_df$Pseudotime)
pt_vec <- m2_df$Pseudotime[ord_pt]
st_ord <- m2_df$B_Subtype[ord_pt]
cand_g <- unique(c(head(VariableFeatures(sc_m2), 800), kin_genes))
mat_ord <- as.matrix(expr_data_m[cand_g, colnames(sc_m2)[ord_pt], drop = FALSE])
cor_pt  <- apply(mat_ord, 1, function(v) suppressWarnings(cor(v, pt_vec, method = "spearman")))
cor_pt  <- cor_pt[!is.na(cor_pt)]
top120  <- unique(c(names(sort(abs(cor_pt), decreasing = TRUE))[1:110], kin_genes))
top120  <- intersect(top120, rownames(mat_ord))

bins <- cut(seq_along(pt_vec), breaks = 50, labels = FALSE)
bin_mat <- sapply(1:50, function(b) rowMeans(mat_ord[top120, bins == b, drop = FALSE]))
bin_z   <- pmax(pmin(t(scale(t(bin_mat))), 2.2), -2.2); bin_z[is.na(bin_z)] <- 0
bin_dom <- sapply(1:50, function(b) names(sort(table(st_ord[bins == b]), decreasing = TRUE))[1])
bin_pt  <- sapply(1:50, function(b) mean(pt_vec[bins == b]))

km_pt <- kmeans(bin_z, centers = 4, nstart = 25)
pk_ord <- order(sapply(1:4, function(k) mean(apply(bin_z[km_pt$cluster == k, , drop = FALSE], 1, which.max))))
cl_map <- setNames(paste0("C", 1:4), pk_ord)
cl_vec <- factor(cl_map[as.character(km_pt$cluster)], levels = paste0("C", 1:4))
pal_c4 <- c(C1="#80B1D3", C2="#D73027", C3="#377EB8", C4="#984EA3")

mark_idx <- which(rownames(bin_z) %in% c("TCL1A","IGHD","MS4A1","CD79A","CD69","CD83","BCL2A1","DUSP2",
                                         "TNF","LTB","MKI67","XBP1","PRDM1","MZB1","JCHAIN","IGHA1","IGHG1","IGHG3"))
ha_pt_top <- HeatmapAnnotation(
  Pseudotime = bin_pt,
  Dominant   = bin_dom,
  col = list(Pseudotime = colorRamp2(range(bin_pt), c("#FCFDBF", "#721F81")), Dominant = pal_b7),
  show_legend = c(FALSE, FALSE), annotation_name_gp = gpar(fontsize = 8.4, fontface = "bold"),
  simple_anno_size = unit(3.0, "mm")
)
ra_pt <- rowAnnotation(
  Module = cl_vec,
  col = list(Module = pal_c4), show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.2, "mm")
)
ra_mk <- rowAnnotation(
  Gene = anno_mark(at = mark_idx, labels = rownames(bin_z)[mark_idx],
                   labels_gp = gpar(fontsize = 8.0, fontface = "bold.italic"))
)
png(file.path(out6, "Panel_G_Pseudotime_4Module_Dynamics_Heatmap.png"), width = 8.4, height = 6.2, units = "in", res = 300, bg = "white")
draw(Heatmap(
  bin_z, name = "Scaled Expr",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
  top_annotation = ha_pt_top, left_annotation = ra_pt, right_annotation = ra_mk,
  row_split = cl_vec, cluster_rows = TRUE, cluster_columns = FALSE,
  show_row_names = FALSE, show_column_names = FALSE, show_row_dend = FALSE,
  row_title_gp = gpar(fontsize = 9.5, fontface = "bold"), border = TRUE
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

cl_genes_list <- split(rownames(bin_z), cl_vec)
cc_go <- compareCluster(geneClusters = cl_genes_list, fun = "enrichGO", OrgDb = org.Hs.eg.db,
                        keyType = "SYMBOL", ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
p_h <- dotplot(cc_go, showCategory = 5, font.size = 8.5) +
       scale_color_gradient(low = "#B2182B", high = "#4575B4", name = "p.adjust") +
       labs(title = "GO Biological Process Divergence (C1–C4)", x = NULL) +
       theme_classic(base_size = 9.5) +
       theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
             axis.text.x = element_text(face = "bold", size = 9.2),
             axis.text.y = element_text(size = 8.0, face = "bold"))
ggsave(file.path(out6, "Panel_H_compareCluster_Pseudotime_GO_Divergence.png"), p_h, width = 8.6, height = 6.2, dpi = 300, bg = "white")
