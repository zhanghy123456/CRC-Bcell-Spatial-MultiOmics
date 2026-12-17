set.seed(1234)
suppressPackageStartupMessages({
  library(SingleCellExperiment); library(Seurat); library(Matrix); library(data.table)
  library(dplyr); library(tidyr); library(tibble); library(ggplot2); library(ggpubr); library(patchwork)
  library(ComplexHeatmap); library(circlize); library(grid); library(scales); library(MASS)
  library(WGCNA); library(AUCell); library(UCell); library(singscore); library(GSVA); library(msigdbr)
  library(Scissor); library(survival); library(survminer); library(maxstat)
})
options(stringsAsFactors = FALSE)
disableWGCNAThreads()

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out2 <- file.path(ROOT, "Fig2_BPlasma_WGCNA_Scissor_BayesPrism")
source("config/palette.R")

scb  <- readRDS("data/CRC_BPlasma_24k_Harmony.rds")
try({ if (inherits(scb[["RNA"]], "Assay5")) scb <- JoinLayers(scb) }, silent = TRUE)
scb$B_Subtype <- factor(scb$B_Subtype, levels = intersect(names(PAL_B8), unique(scb$B_Subtype)))
scb$Site4     <- factor(scb$Site4, levels = names(PAL_SITE4))
Idents(scb)   <- "B_Subtype"

tcga <- readRDS(file.path(ROOT, "01_data/TCGA_APC_CSMD1_Matched_Bulk.rds"))
expr_bulk <- tcga$log2TPM
clin_bulk <- tcga$clinical
bp_raw <- fread("data/TCGA_COADREAD_BayesPrism_Deconv_523pts.tsv")
bp_raw$P12 <- substr(bp_raw$P12, 1, 12)
bp_m <- merge(clin_bulk, bp_raw[, .(P12, TAAB, Other_B, IgG_Plasma, IgA_Plasma, T_NK, Myeloid, Stromal, Malignant,
                                    TypeFinal_B_cell, TypeFinal_Plasma, TypeFinal_Malignant)], by = "P12")
bp_m$IgG_Switch_BP <- (bp_m$IgG_Plasma + 1e-4) / (bp_m$IgG_Plasma + bp_m$IgA_Plasma + 1e-4)
fwrite(bp_m, file.path(out2, "TCGA523_APC_CSMD1_BayesPrism_Merged.tsv"), sep = "\t")

suppressPackageStartupMessages(library(plot1cell))
circ_b <- prepare_circlize_data(scb, scale = 0.78)
png(file.path(out2, "Panel_A_plot1cell_24k_BPlasma_CircularUMAP.png"), width = 8.2, height = 8.0, units = "in", res = 300, bg = "white")
plot_circlize(circ_b, do.label = FALSE, pt.size = 0.22,
              col.use = PAL_B8[sort(unique(as.character(circ_b$Cluster)))],
              bg.color = "white", kde2d.n = 150)
add_track(circ_b, group = "Site4", colors = PAL_SITE4, track_num = 2)
meds_b <- circ_b |> dplyr::group_by(Cluster) |> dplyr::summarise(mx = median(x), my = median(y), .groups = "drop")
meds_b$my[meds_b$Cluster == "Memory B"] <- meds_b$my[meds_b$Cluster == "Memory B"] + 0.09
meds_b$my[meds_b$Cluster == "Naive B"]  <- meds_b$my[meds_b$Cluster == "Naive B"]  - 0.08
meds_b$my[meds_b$Cluster == "IgM+ Plasma"] <- meds_b$my[meds_b$Cluster == "IgM+ Plasma"] + 0.09
text(meds_b$mx, meds_b$my, labels = gsub(" \\(Activated B\\)", "", meds_b$Cluster), cex = 0.88, font = 2, col = "#111111")
legend("topright", legend = c("Normal","Primary CRC","LN Met","Liver Met"),
       fill = unname(PAL_SITE4), bty = "n", cex = 0.85, title = "Outer Ring: Site", title.font = 2)
dev.off()

mk_blocks <- list(
  "Naive / GC"   = c("TCL1A","IGHD","FCER2","BCL6","RGS13","AICDA"),
  "TAAB / TNF"   = c("MS4A1","CD79A","CD69","CD83","BCL2A1","DUSP2","COTL1","NR4A2","TNF","LTB"),
  "Memory / Prol"= c("CD27","AIM2","GPR183","MKI67","TOP2A","TYMS"),
  "IgA+ Plasma"  = c("IGHA1","IGHA2","JCHAIN","CCR10","PIGR"),
  "IgG+ Plasma"  = c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","XBP1","PRDM1","SDC1")
)
mk_vec <- unlist(mk_blocks)
mk_grp <- factor(rep(names(mk_blocks), times = lengths(mk_blocks)), levels = names(mk_blocks))
keep_mk <- mk_vec %in% rownames(scb)
mk_vec <- mk_vec[keep_mk]; mk_grp <- mk_grp[keep_mk]

avg_mat <- AverageExpression(scb, assays = "RNA", features = mk_vec, group.by = "B_Subtype", layer = "data")$RNA
avg_mat <- as.matrix(avg_mat[mk_vec, levels(scb$B_Subtype), drop = FALSE])
z_mat   <- t(scale(t(avg_mat)))
z_mat[is.na(z_mat)] <- 0
z_mat <- pmax(pmin(z_mat, 2.2), -2.2)

ha_top <- HeatmapAnnotation(
  Subtype = colnames(z_mat),
  col = list(Subtype = PAL_B8[colnames(z_mat)]),
  show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.5, "mm")
)
png(file.path(out2, "Panel_B_ComplexHeatmap_BPlasma_CanonicalMarkers.png"), width = 7.4, height = 8.0, units = "in", res = 300, bg = "white")
draw(Heatmap(
  z_mat, name = "Scaled Expr",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
  top_annotation = ha_top, row_split = mk_grp, cluster_rows = FALSE, cluster_columns = FALSE,
  row_title_rot = 0, row_title_gp = gpar(fontsize = 9, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.5, fontface = "italic"),
  column_names_gp = gpar(fontsize = 9.2, fontface = "bold"), column_names_rot = 38,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.5)
), padding = unit(c(4, 6, 4, 4), "mm"))
dev.off()

z_sc <- function(gs) { gg <- intersect(gs, rownames(expr_bulk)); colMeans(t(scale(t(expr_bulk[gg,,drop=FALSE]))), na.rm=TRUE) }
comp_v <- z_sc(c("C1QA","C1QB","C1QC","C3","C3AR1","C5AR1","CFB","C4A","C4B"))
igsw_v <- z_sc(c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","XBP1")) - z_sc(c("IGHA1","IGHA2"))
taab_v <- z_sc(c("CD69","CD83","BCL2A1","DUSP2","COTL1","NR4A2","TNF","LTB","MS4A1","CD79A"))

vars <- apply(expr_bulk, 1, mad, na.rm = TRUE)
top_g <- names(sort(vars, decreasing = TRUE))[1:4000]
datExpr <- t(expr_bulk[top_g, , drop = FALSE])
cor <- WGCNA::cor
net <- blockwiseModules(datExpr, power = 6, TOMType = "unsigned", minModuleSize = 35,
                        reassignThreshold = 0, mergeCutHeight = 0.25, numericLabels = FALSE,
                        maxBlockSize = 5000, saveTOMs = FALSE, verbose = 0)
MEs <- orderMEs(moduleEigengenes(datExpr, net$colors)$eigengenes)
cor <- stats::cor

bp_ord <- bp_m[match(rownames(datExpr), bp_m$P12), ]
sr <- toupper(as.character(clin_bulk$ajcc_pathologic_tumor_stage))
trait_df <- data.frame(
  "APC+CSMD1"   = as.numeric(clin_bulk$DouMut_Binary == "Dou_Mut"),
  "CSMD1_Mut"   = as.numeric(clin_bulk$CSMD1 == "Mut"),
  "Complement"  = as.numeric(comp_v),
  "IgG_Switch"  = as.numeric(igsw_v),
  "TAAB_Sig"    = as.numeric(taab_v),
  "BP_TAAB"     = as.numeric(bp_ord$TAAB),
  "BP_IgG_Plas" = as.numeric(bp_ord$IgG_Plasma),
  "Stage_III_IV"= as.numeric(grepl("III|IV", sr)),
  "DSS_Event"   = suppressWarnings(as.numeric(clin_bulk$DSS)),
  row.names     = rownames(datExpr), check.names = FALSE
)
mod_cor <- cor(MEs, trait_df, use = "pairwise.complete.obs")
mod_p   <- corPvalueStudent(mod_cor, nrow(datExpr))

mod_names <- sub("^ME", "", rownames(mod_cor))
ra_w <- rowAnnotation(
  Mod = mod_names,
  col = list(Mod = setNames(mod_names, mod_names)),
  show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.5, "mm")
)
png(file.path(out2, "Panel_C_WGCNA_APC_CSMD1_Complement_IgSwitch.png"), width = 7.8, height = 6.2, units = "in", res = 300, bg = "white")
draw(Heatmap(
  mod_cor, name = "Pearson r",
  col = colorRamp2(c(-0.7, 0, 0.7), c("#2166AC", "#FFFFFF", "#B2182B")),
  left_annotation = ra_w, cluster_rows = TRUE, cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 8.8, fontface = "bold"),
  column_names_gp = gpar(fontsize = 9.0, fontface = "bold"), column_names_rot = 35,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.6),
  cell_fun = function(j, i, x, y, w, h, fill) {
    r <- mod_cor[i, j]; pv <- mod_p[i, j]
    st <- if (pv < 0.001) "***" else if (pv < 0.01) "**" else if (pv < 0.05) "*" else ""
    grid.text(sprintf("%.2f%s", r, st), x, y,
              gp = gpar(fontsize = 7.2, fontface = ifelse(st != "", "bold", "plain"),
                        col = ifelse(abs(r) > 0.48, "white", "black")))
  }
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

non_grey <- setdiff(rownames(mod_cor), "MEgrey")
best_hum_mod <- sub("^ME", "", non_grey[which.max(mod_cor[non_grey, "TAAB_Sig"] + mod_cor[non_grey, "Complement"])])
hum_genes <- colnames(datExpr)[net$colors == best_hum_mod]
cat(sprintf("  [WGCNA Key Humoral-Complement Module]: %s (n=%d genes, r_TAAB=%.3f, r_Comp=%.3f)\n",
            best_hum_mod, length(hum_genes), mod_cor[paste0("ME",best_hum_mod),"TAAB_Sig"], mod_cor[paste0("ME",best_hum_mod),"Complement"]))
fwrite(data.frame(Gene = hum_genes, Module = best_hum_mod), file.path(out2, "WGCNA_HumoralComplement_Module.tsv"), sep = "\t")

idx_6 <- unlist(lapply(split(seq_len(ncol(scb)), scb$B_Subtype), function(ix) sample(ix, min(length(ix), 600))))
sc_6 <- scb[, idx_6]
mat_d <- GetAssayData(sc_6, assay = "RNA", layer = "data")
msig_h <- msigdbr(species = "Homo sapiens", collection = "H")
gs_list <- list(
  TNFA_NFKB    = intersect(unique(msig_h$gene_symbol[msig_h$gs_name == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"]), rownames(sc_6)),
  COMP_HUMORAL = intersect(c(head(hum_genes, 100), "IGHG1","IGHG3","CD83","CD69","TNF","LTB","BCL2A1","C1QA","MZB1","XBP1"), rownames(sc_6))
)
cells_rank <- AUCell_buildRankings(mat_d, splitByBlocks = TRUE, plotStats = FALSE, verbose = FALSE)
au_m <- getAUC(AUCell_calcAUC(gs_list, cells_rank, verbose = FALSE))
sc_6 <- AddModuleScore_UCell(sc_6, features = gs_list, name = "_UC")
sc_6 <- AddModuleScore(sc_6, features = gs_list, name = "AMS_")
g_sel <- unique(c(head(VariableFeatures(sc_6), 1500), unlist(gs_list)))
sub_dense <- as.matrix(mat_d[g_sel, , drop = FALSE])
rk_ss <- rankGenes(sub_dense)
ss_sc <- simpleScore(rk_ss, upSet = intersect(gs_list$TNFA_NFKB, rownames(rk_ss)))$TotalScore
if (exists("ssgseaParam", where = asNamespace("GSVA"), inherits = FALSE)) {
  ssg_m <- gsva(GSVA::ssgseaParam(sub_dense, gs_list), verbose = FALSE)
  gsv_m <- gsva(GSVA::gsvaParam(sub_dense, gs_list), verbose = FALSE)
} else {
  ssg_m <- gsva(sub_dense, gs_list, method = "ssgsea", verbose = FALSE)
  gsv_m <- gsva(sub_dense, gs_list, method = "gsva", verbose = FALSE)
}

sc_df <- data.frame(
  B_Subtype = sc_6$B_Subtype,
  AUCell    = as.numeric(scale(au_m["TNFA_NFKB", ])),
  UCell     = as.numeric(scale(sc_6$TNFA_NFKB_UC)),
  singscore = as.numeric(scale(ss_sc)),
  ssGSEA    = as.numeric(scale(ssg_m["TNFA_NFKB", ])),
  GSVA      = as.numeric(scale(gsv_m["TNFA_NFKB", ])),
  AddModule = as.numeric(scale(sc_6$AMS_1))
)
sc_df$Consensus_6Algo <- rowMeans(sc_df[, 2:7], na.rm = TRUE)
fwrite(sc_df, file.path(out2, "Panel_D_6Algo_Consensus_Scores.tsv"), sep = "\t")

mean_6 <- sc_df |> dplyr::group_by(B_Subtype) |>
  dplyr::summarise(dplyr::across(AUCell:AddModule, \(x) mean(x, na.rm = TRUE)), .groups = "drop") |>
  tibble::column_to_rownames("B_Subtype") |> as.matrix()

g_hm6 <- grid.grabExpr(draw(Heatmap(
  t(mean_6), name = "Mean Z",
  col = colorRamp2(c(-1.0, 0, 0.5), c("#2166AC", "#F7F7F7", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = TRUE, column_names_rot = 35,
  row_names_gp = gpar(fontsize = 8.8, fontface = "bold"),
  column_names_gp = gpar(fontsize = 8.8, fontface = "bold"),
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.6),
  cell_fun = function(j, i, x, y, w, h, fill) {
    v <- t(mean_6)[i, j]
    grid.text(sprintf("%.2f", v), x, y, gp = gpar(fontsize = 7.8, fontface = ifelse(v >= 0.2, "bold", "plain"),
                                                  col = ifelse(v > 0.35 | v < -0.65, "white", "black")))
  }
), padding = unit(c(2, 4, 2, 4), "mm")))

p_con_box <- ggplot(sc_df, aes(x = reorder(B_Subtype, Consensus_6Algo, FUN = median), y = Consensus_6Algo, fill = B_Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, linewidth = 0.25) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, linewidth = 0.3) +
  stat_compare_means(method = "kruskal.test", label.x = 1.2, size = 3.2) +
  scale_fill_manual(values = PAL_B8) +
  labs(x = NULL, y = "6-Algorithm Mean Z-score") +
  theme_classic(base_size = 9.8) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 8.5))

ggsave(file.path(out2, "Panel_D_6Algo_Consensus_Heatmap_and_Rank.png"),
       wrap_elements(g_hm6) / p_con_box + plot_layout(heights = c(1.05, 1.0)),
       width = 7.8, height = 6.2, dpi = 300, bg = "white")

sc_sci <- sc_6
if (inherits(sc_sci[["RNA"]], "Assay5")) sc_sci[["RNA"]] <- as(sc_sci[["RNA"]], Class = "Assay")
DefaultAssay(sc_sci) <- "RNA"
sc_sci <- FindNeighbors(sc_sci, reduction = "harmony", dims = 1:20, graph.name = c("RNA_nn","RNA_snn"), verbose = FALSE)

# 1) Scissor_APC_CSMD1 (binomial)
ph_mut <- as.numeric(clin_bulk$DouMut_Binary == "Dou_Mut"); names(ph_mut) <- colnames(expr_bulk)
r_mut <- Scissor(bulk_dataset = expr_bulk, sc_dataset = sc_sci, phenotype = ph_mut,
                 tag = c("Others", "Dou_Mut"), alpha = 0.05, cutoff = 0.25, family = "binomial",
                 Save_file = file.path(out2, "Scissor_BPlasma_APC_CSMD1.RData"))
sm <- rep("Background", ncol(sc_sci)); names(sm) <- colnames(sc_sci)
sm[r_mut$Scissor_pos] <- "Scissor+ (DouMut)"; sm[r_mut$Scissor_neg] <- "Scissor- (Other)"
sc_sci$Scissor_DouMut <- factor(sm, levels = c("Scissor+ (DouMut)","Scissor- (Other)","Background"))

# 2) Scissor_DSS (cox)
ok_dss <- !is.na(clin_bulk$DSS.time) & clin_bulk$DSS.time > 0 & !is.na(clin_bulk$DSS)
ph_dss <- cbind(time = as.numeric(clin_bulk$DSS.time[ok_dss]), status = as.numeric(clin_bulk$DSS[ok_dss]))
rownames(ph_dss) <- colnames(expr_bulk)[ok_dss]
r_dss <- Scissor(bulk_dataset = expr_bulk[, ok_dss, drop = FALSE], sc_dataset = sc_sci, phenotype = ph_dss,
                 alpha = 0.05, cutoff = 0.25, family = "cox",
                 Save_file = file.path(out2, "Scissor_BPlasma_DSS.RData"))
sd_v <- rep("Background", ncol(sc_sci)); names(sd_v) <- colnames(sc_sci)
sd_v[r_dss$Scissor_pos] <- "Scissor+ (Worse DSS)"; sd_v[r_dss$Scissor_neg] <- "Scissor- (Better DSS)"
sc_sci$Scissor_DSS <- factor(sd_v, levels = c("Scissor+ (Worse DSS)","Scissor- (Better DSS)","Background"))

cat("  [Scissor APC+CSMD1 table]:\n"); print(table(sc_sci$B_Subtype, sc_sci$Scissor_DouMut))
cat("  [Scissor DSS table]:\n");       print(table(sc_sci$B_Subtype, sc_sci$Scissor_DSS))
saveRDS(sc_sci, file.path(ROOT, "01_data/CRC_BPlasma_APC_CSMD1_Scissor.rds"))

mk_sci_umap <- function(col_g, pal_g, ttl) {
  um <- as.data.frame(Embeddings(sc_sci, "umap")); colnames(um) <- c("U1","U2")
  um$Grp <- sc_sci@meta.data[[col_g]]
  um <- um[order(um$Grp == "Background", decreasing = TRUE), ]
  ggplot(um, aes(x = U1, y = U2, color = Grp)) +
    geom_point(size = ifelse(um$Grp == "Background", 0.25, 0.7), alpha = ifelse(um$Grp == "Background", 0.35, 0.9)) +
    scale_color_manual(values = pal_g, name = NULL) +
    labs(title = ttl) + theme_void(base_size = 10) +
    guides(color = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
          legend.position = "bottom", legend.text = element_text(size = 8.5),
          panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.5))
}
p_e1 <- mk_sci_umap("Scissor_DouMut", c("Scissor+ (DouMut)"="#B2182B","Scissor- (Other)"="#2166AC","Background"="#E6E8EB"),
                    "Scissor: APC+CSMD1 Dou_Mut")
p_e2 <- mk_sci_umap("Scissor_DSS", c("Scissor+ (Worse DSS)"="#D95F02","Scissor- (Better DSS)"="#1B9E77","Background"="#E6E8EB"),
                    "Scissor: TCGA Disease-Specific Survival")

df_bar_m <- sc_sci@meta.data |> dplyr::filter(Scissor_DouMut != "Background") |>
  dplyr::count(B_Subtype, Scissor_DouMut) |> dplyr::group_by(B_Subtype) |> dplyr::mutate(pct = n / sum(n))
p_e3 <- ggplot(df_bar_m, aes(x = pct, y = reorder(B_Subtype, pct * (Scissor_DouMut == "Scissor+ (DouMut)")), fill = Scissor_DouMut)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c("Scissor+ (DouMut)"="#B2182B","Scissor- (Other)"="#2166AC"), name = NULL) +
  scale_x_continuous(labels = percent_format(), expand = c(0, 0)) +
  labs(title = "APC+CSMD1 Scissor+ Ratio", x = NULL, y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        legend.position = "bottom", legend.key.size = unit(0.32, "cm"),
        axis.text.y = element_text(face = "bold", size = 8.5))

df_bar_d <- sc_sci@meta.data |> dplyr::filter(Scissor_DSS != "Background") |>
  dplyr::count(B_Subtype, Scissor_DSS) |> dplyr::group_by(B_Subtype) |> dplyr::mutate(pct = n / sum(n))
p_e4 <- ggplot(df_bar_d, aes(x = pct, y = reorder(B_Subtype, pct * (Scissor_DSS == "Scissor+ (Worse DSS)")), fill = Scissor_DSS)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c("Scissor+ (Worse DSS)"="#D95F02","Scissor- (Better DSS)"="#1B9E77"), name = NULL) +
  scale_x_continuous(labels = percent_format(), expand = c(0, 0)) +
  labs(title = "Worse DSS Scissor+ Ratio", x = NULL, y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        legend.position = "bottom", legend.key.size = unit(0.32, "cm"),
        axis.text.y = element_text(face = "bold", size = 8.5))

ggsave(file.path(out2, "Panel_E_Official_Scissor_APC_CSMD1_and_DSS.png"),
       (p_e1 | p_e2 | (p_e3 / p_e4)) + plot_layout(widths = c(1.05, 1.05, 0.95)),
       width = 14.2, height = 5.4, dpi = 300, bg = "white")

plot_km_5yr <- function(df, score_col, t_col, e_col, ttl, ylab_txt, pal_2 = c("#B2182B","#2166AC")) {
  d <- df[!is.na(df[[score_col]]) & !is.na(df[[t_col]]) & df[[t_col]] > 0 & !is.na(df[[e_col]]), , drop = FALSE]
  d$T_mo  <- if (max(d[[t_col]], na.rm = TRUE) > 300) d[[t_col]] / 30.4375 else d[[t_col]]
  d$T_60  <- pmin(d$T_mo, 60)
  d$Ev_60 <- ifelse(d$T_mo > 60, 0, as.numeric(d[[e_col]]))
  d$Score <- as.numeric(d[[score_col]])
  mt <- maxstat.test(Surv(T_60, Ev_60) ~ Score, data = d, smethod = "LogRank", pmethod = "none", minprop = 0.2, maxprop = 0.8)
  cut_v <- as.numeric(mt$estimate)
  d$Grp <- factor(ifelse(d$Score >= cut_v, "High", "Low"), levels = c("High", "Low"))
  fit <- surv_fit(Surv(T_60, Ev_60) ~ Grp, data = d)
  cx  <- summary(coxph(Surv(T_60, Ev_60) ~ I(Grp == "High"), data = d))
  hr  <- cx$conf.int[1,1]; lo <- cx$conf.int[1,3]; hi <- cx$conf.int[1,4]
  pv  <- surv_pvalue(fit, data = d)$pval
  cat(sprintf("  [5yr KM %-36s] n=%d | HR=%.2f (%.2f-%.2f) | P=%.4g\n", ttl, nrow(d), hr, lo, hi, pv))
  g <- ggsurvplot(
    fit, data = d, pval = FALSE, conf.int = TRUE, risk.table = TRUE,
    xlim = c(0, 60), break.time.by = 12,
    risk.table.height = 0.28, risk.table.y.text = FALSE, risk.table.fontsize = 3.2,
    tables.theme = theme_cleantable(), palette = pal_2, linewidth = 1.0, censor.size = 2.4,
    xlab = "Time (Months)", ylab = ylab_txt, legend.title = "",
    legend.labs = c(sprintf("High (n=%d)", sum(d$Grp=="High")), sprintf("Low (n=%d)", sum(d$Grp=="Low"))),
    ggtheme = theme_classic(base_size = 10)
  )
  g$plot <- g$plot + labs(title = ttl) +
    annotate("text", x = 2, y = 0.14, hjust = 0, size = 3.2, fontface = "bold",
             label = sprintf("HR = %.2f (%.2f–%.2f)\nLog-rank P = %.4f", hr, lo, hi, pv)) +
    theme(plot.title = element_text(size = 10.2, face = "bold", hjust = 0.5),
          legend.position = c(0.72, 0.22), legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
          legend.text = element_text(size = 8.8, face = "bold"))
  (g$plot / g$table) + plot_layout(heights = c(3.0, 1.15))
}

p_f1 <- plot_km_5yr(bp_m, "TAAB", "OS.time",  "OS",  "BayesPrism TAAB: 5-Year OS",  "Overall Survival")
p_f2 <- plot_km_5yr(bp_m, "TAAB", "DSS.time", "DSS", "BayesPrism TAAB: 5-Year DSS", "Disease-Specific Survival")
ggsave(file.path(out2, "Panel_F_BayesPrism_TAAB_5yr_OS_DSS_RiskTable.png"),
       p_f1 | p_f2, width = 10.4, height = 5.2, dpi = 300, bg = "white")

d_j <- bp_m[!is.na(bp_m$DSS.time) & bp_m$DSS.time > 0 & !is.na(bp_m$DSS) & !is.na(bp_m$TAAB), ]
d_j$T_mo  <- d_j$DSS.time / 30.4375
d_j$T_60  <- pmin(d_j$T_mo, 60)
d_j$Ev_60 <- ifelse(d_j$T_mo > 60, 0, as.numeric(d_j$DSS))
mt_t <- maxstat.test(Surv(T_60, Ev_60) ~ TAAB, data = d_j, smethod = "LogRank", pmethod = "none", minprop = 0.2, maxprop = 0.8)
taab_hi <- d_j$TAAB >= as.numeric(mt_t$estimate)
dm_flag <- d_j$DouMut_Binary == "Dou_Mut"
d_j$Joint_Risk <- factor(dplyr::case_when(
  dm_flag & taab_hi  ~ "DouMut + TAAB-High",
  dm_flag | taab_hi  ~ "Single Risk",
  TRUE               ~ "Double Low"
), levels = c("DouMut + TAAB-High", "Single Risk", "Double Low"))
fit_j <- surv_fit(Surv(T_60, Ev_60) ~ Joint_Risk, data = d_j)
pv_j  <- surv_pvalue(fit_j, data = d_j)$pval
cat(sprintf("  [5yr KM Joint APC+CSMD1 x BayesPrism TAAB] n=%d | 3-arm Log-rank P=%.4g\n", nrow(d_j), pv_j))
print(table(d_j$Joint_Risk))

g_j <- ggsurvplot(
  fit_j, data = d_j, pval = FALSE, conf.int = FALSE, risk.table = TRUE,
  xlim = c(0, 60), break.time.by = 12,
  risk.table.height = 0.30, risk.table.y.text = FALSE, risk.table.fontsize = 3.1,
  tables.theme = theme_cleantable(), palette = c("#B2182B", "#E08214", "#2166AC"),
  linewidth = 1.05, censor.size = 2.4,
  xlab = "Time (Months)", ylab = "5-Year Disease-Specific Survival",
  legend.title = "",
  legend.labs = c(sprintf("DouMut+TAAB-Hi (%d)", sum(d_j$Joint_Risk=="DouMut + TAAB-High")),
                  sprintf("Single Risk (%d)", sum(d_j$Joint_Risk=="Single Risk")),
                  sprintf("Double Low (%d)", sum(d_j$Joint_Risk=="Double Low"))),
  ggtheme = theme_classic(base_size = 10)
)
g_j$plot <- g_j$plot + labs(title = "Joint Stratification: APC+CSMD1 x TAAB") +
  annotate("text", x = 2, y = 0.12, hjust = 0, size = 3.2, fontface = "bold",
           label = sprintf("Global Log-rank\nP = %.4f", pv_j)) +
  theme(plot.title = element_text(size = 10.2, face = "bold", hjust = 0.5),
        legend.position = c(0.68, 0.23), legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
        legend.text = element_text(size = 8.4, face = "bold"))
p_g <- (g_j$plot / g_j$table) + plot_layout(heights = c(2.9, 1.25))
ggsave(file.path(out2, "Panel_G_Joint_APC_CSMD1_x_BayesPrism_TAAB_5yrDSS.png"), p_g, width = 5.6, height = 5.2, dpi = 300, bg = "white")
