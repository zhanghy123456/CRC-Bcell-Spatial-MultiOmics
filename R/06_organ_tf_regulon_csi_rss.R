set.seed(1234)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(ggpubr); library(patchwork); library(scales)
  library(ComplexHeatmap); library(circlize); library(grid); library(viridis)
  library(CellChat); library(decoupleR); library(dorothea)
})

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out3 <- file.path(ROOT, "Fig3_TAAB_IgG_Function_CellChat")
out5 <- file.path(ROOT, "Fig5_OrganSignals_TF_CSI_RSS")
source("config/palette.R")

cc_all <- readRDS(file.path(out3, "CellChat_CRC_AllTumor_TME.rds"))
cc_ln  <- readRDS(file.path(out3, "CellChat_CRC_LN_Met.rds"))
cc_lm  <- readRDS(file.path(out3, "CellChat_CRC_Liver_Met.rds"))

all_grps <- levels(cc_ln@idents)
cc_lm_lift <- liftCellChat(cc_lm, group.new = all_grps)
cc_merged  <- mergeCellChat(list(LN_Met = cc_ln, Liver_Met = cc_lm_lift), add.names = c("LN_Met", "Liver_Met"))

p_rn1 <- rankNet(cc_merged, mode = "comparison", stacked = TRUE, do.stat = TRUE,
                 color.use = c("#8DA0CB", "#984EA3"), font.size = 9.5) +
         labs(title = "Relative Information Flow (LN vs Liver Met)") +
         theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
               axis.text.y = element_text(face = "bold", size = 8.4))
p_rn2 <- rankNet(cc_merged, mode = "comparison", stacked = FALSE, do.stat = TRUE,
                 color.use = c("#8DA0CB", "#984EA3"), font.size = 9.5) +
         labs(title = "Absolute Information Flow") +
         theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
               axis.text.y = element_text(face = "bold", size = 8.4))
ggsave(file.path(out5, "Panel_A_CellChat_LN_vs_LiverMet_RankNet.png"),
       p_rn1 | p_rn2, width = 10.6, height = 6.2, dpi = 300, bg = "white")
cat("  [OK] Panel A (CellChat LN_Met vs Liver_Met rankNet)\n")

key_pws <- intersect(c("MIF","BAFF","APRIL","CD22","CD23","MHC-II","GALECTIN","CXCL","ICAM","SPP1"), cc_all@netP$pathways)
cent_rows <- list()
for (pw in key_pws) {
  cs <- cc_all@netP$centr[[pw]]
  if (is.null(cs)) next
  s_out <- cs$outdeg; s_in <- cs$indeg
  if (max(s_out) > 0) s_out <- s_out / max(s_out)
  if (max(s_in)  > 0) s_in  <- s_in  / max(s_in)
  cent_rows[[paste0(pw, " (Sender)")]]   <- s_out
  cent_rows[[paste0(pw, " (Receiver)")]] <- s_in
}
cent_mat <- do.call(rbind, cent_rows)
role_grp <- ifelse(grepl("\\(Sender\\)", rownames(cent_mat)), "Sender (Out-degree)", "Receiver (In-degree)")
pal_cc <- c(TAAB="#D73027", IgG_Plasma="#984EA3", IgA_Plasma="#377EB8", Other_B="#80B1D3",
            Malignant="#C83E3B", T_NK="#E6AB02", Myeloid="#1B9E77", Stromal="#A6D854")
ha_cc <- HeatmapAnnotation(Cell = colnames(cent_mat), col = list(Cell = pal_cc[colnames(cent_mat)]),
                           show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.5, "mm"))
png(file.path(out5, "Panel_B_CellChat_Humoral_Pathway_Centrality.png"), width = 8.4, height = 6.2, units = "in", res = 300, bg = "white")
draw(Heatmap(
  cent_mat, name = "Importance",
  col = colorRamp2(c(0, 0.35, 0.7, 1.0), c("#F7F7F7", "#FDDBC7", "#D6604D", "#67001F")),
  top_annotation = ha_cc, row_split = factor(role_grp, levels = c("Sender (Out-degree)","Receiver (In-degree)")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_title_gp = gpar(fontsize = 9.5, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.4, fontface = "bold"),
  column_names_gp = gpar(fontsize = 9.2, fontface = "bold"), column_names_rot = 35,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.6)
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()
cat("  [OK] Panel B (CellChat Pathway Centrality)\n")

scb <- readRDS("data/CRC_BPlasma_24k_Harmony.rds")
try({ if (inherits(scb[["RNA"]], "Assay5")) scb <- JoinLayers(scb) }, silent = TRUE)
b_keep <- c("Naive B","Memory B","GC B","TAAB (Activated B)","Plasmablast","IgA+ Plasma","IgG+ Plasma")
scb <- scb[, scb$B_Subtype %in% b_keep]
scb$B_Subtype <- factor(scb$B_Subtype, levels = b_keep)
scb$Site4     <- factor(scb$Site4, levels = names(PAL_SITE4))

idx_tf <- unlist(lapply(split(seq_len(ncol(scb)), scb$B_Subtype), function(ix) sample(ix, min(length(ix), 600))))
sc_tf  <- scb[, idx_tf]

data(dorothea_hs, package = "dorothea")
net_tf <- dorothea_hs |> dplyr::filter(confidence %in% c("A","B","C")) |>
  dplyr::select(source = tf, target, mor) |> dplyr::distinct()
expr_tf <- as.matrix(GetAssayData(sc_tf, assay = "RNA", layer = "data"))
g_ok <- intersect(rownames(expr_tf), unique(net_tf$target))
acts <- decoupleR::run_wmean(mat = expr_tf[g_ok, , drop = FALSE], net = net_tf,
                             .source = "source", .target = "target", .mor = "mor",
                             times = 100, minsize = 5)
tf_mat <- acts |> dplyr::filter(statistic == "norm_wmean") |>
  dplyr::select(source, condition, score) |>
  tidyr::pivot_wider(names_from = condition, values_from = score) |>
  tibble::column_to_rownames("source") |> as.matrix()
tf_mat <- tf_mat[, colnames(sc_tf), drop = FALSE]
tf_mat[is.na(tf_mat)] <- 0
saveRDS(list(tf_mat = tf_mat, meta = sc_tf@meta.data, umap = Embeddings(sc_tf, "umap")),
        file.path(out5, "BPlasma_DoRothEA_TF_Activity.rds"))
cat(sprintf("  [OK decoupleR] Computed %d TFs x %d B/Plasma cells\n", nrow(tf_mat), ncol(tf_mat)))

tf_sd <- apply(tf_mat, 1, sd, na.rm = TRUE)
top48 <- names(sort(tf_sd, decreasing = TRUE))[1:min(48, length(tf_sd))]
pcc   <- cor(t(tf_mat[top48, , drop = FALSE]), method = "pearson")
n_tf  <- nrow(pcc)
csi   <- matrix(0, n_tf, n_tf, dimnames = dimnames(pcc))
for (i in seq_len(n_tf)) {
  for (j in seq_len(n_tf)) {
    thr <- pcc[i, j] - 0.05
    csi[i, j] <- mean(pcc[i, ] < thr & pcc[j, ] < thr)
  }
}
diag(csi) <- 1.0
hc_csi <- hclust(dist(csi), method = "ward.D2")
mod_k  <- cutree(hc_csi, k = 4)
mod_lbl <- paste0("M", mod_k)
names(mod_lbl) <- names(mod_k)
pal_mod <- c(M1="#386CB0", M2="#D73027", M3="#984EA3", M4="#1B9E77")

ha_m_row <- rowAnnotation(Module = mod_lbl, col = list(Module = pal_mod),
                          show_annotation_name = FALSE, simple_anno_size = unit(3.2, "mm"))
ha_m_col <- HeatmapAnnotation(Module = mod_lbl, col = list(Module = pal_mod),
                              show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.2, "mm"))
png(file.path(out5, "Panel_C_TF_Regulon_CSI_Module_Heatmap.png"), width = 8.4, height = 7.6, units = "in", res = 300, bg = "white")
draw(Heatmap(
  csi, name = "CSI",
  col = colorRamp2(c(0, 0.4, 0.75, 1.0), c("#2166AC", "#92C5DE", "#F4A582", "#B2182B")),
  cluster_rows = hc_csi, cluster_columns = hc_csi,
  left_annotation = ha_m_row, top_annotation = ha_m_col,
  row_names_gp = gpar(fontsize = 6.8, fontface = "bold"),
  column_names_gp = gpar(fontsize = 6.8, fontface = "bold"), column_names_rot = 45,
  border = TRUE
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

site_grp <- paste0(sc_tf$Site4)
sub_means <- sapply(b_keep, function(s) rowMeans(tf_mat[, sc_tf$B_Subtype == s, drop = FALSE]))
top28_tf  <- names(sort(apply(sub_means, 1, sd), decreasing = TRUE))[1:28]
site_means <- sapply(names(PAL_SITE4), function(st) rowMeans(tf_mat[top28_tf, sc_tf$Site4 == st, drop = FALSE]))
comb_mat   <- cbind(t(scale(t(sub_means[top28_tf, , drop = FALSE]))),
                    t(scale(t(site_means[top28_tf, , drop = FALSE]))))
comb_mat   <- pmax(pmin(comb_mat, 2.2), -2.2)
col_blk    <- factor(c(rep("B / Plasma Subtypes", ncol(sub_means)), rep("Anatomical Sites", ncol(site_means))),
                     levels = c("B / Plasma Subtypes", "Anatomical Sites"))
ha_d <- HeatmapAnnotation(
  Group = colnames(comb_mat),
  col = list(Group = c(PAL_B8[b_keep], PAL_SITE4)),
  show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.5, "mm")
)
png(file.path(out5, "Panel_D_Top28_TF_Subtype_and_Site4_Heatmap.png"), width = 8.4, height = 7.6, units = "in", res = 300, bg = "white")
draw(Heatmap(
  comb_mat, name = "TF Activity Z",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "#F7F7F7", "#B2182B")),
  top_annotation = ha_d, column_split = col_blk, cluster_rows = TRUE, cluster_columns = FALSE,
  column_title_gp = gpar(fontsize = 9.8, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.4, fontface = "bold"),
  column_names_gp = gpar(fontsize = 8.8, fontface = "bold"), column_names_rot = 38,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.5)
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

calc_rss <- function(act_mat, cell_types) {
  lvls <- levels(factor(cell_types))
  rss <- matrix(0, nrow = nrow(act_mat), ncol = length(lvls), dimnames = list(rownames(act_mat), lvls))
  pos_m <- apply(act_mat, 1, function(v) {
    v2 <- v - min(v, na.rm = TRUE)
    s  <- sum(v2, na.rm = TRUE)
    if (s <= 0) rep(1 / length(v2), length(v2)) else v2 / s
  }) # cells x TFs
  eps <- 1e-12
  for (ct in lvls) {
    q <- as.numeric(cell_types == ct); q <- q / sum(q)
    for (k in seq_len(ncol(pos_m))) {
      p <- pos_m[, k]
      m <- 0.5 * (p + q)
      kl1 <- sum(ifelse(p > 0, p * log2((p + eps) / (m + eps)), 0))
      kl2 <- sum(ifelse(q > 0, q * log2((q + eps) / (m + eps)), 0))
      jsd <- max(0, 0.5 * (kl1 + kl2))
      rss[k, ct] <- 1 - sqrt(jsd)
    }
  }
  rss
}
rss_mat <- calc_rss(tf_mat, sc_tf$B_Subtype)
fwrite(as.data.frame(rss_mat) |> tibble::rownames_to_column("TF"), file.path(out5, "BPlasma_TF_RSS_Matrix.tsv"), sep = "\t")

cat("  [VERIFIED Top 5 Master TFs by RSS]:\n")
for (ct in colnames(rss_mat)) {
  top5 <- names(sort(rss_mat[, ct], decreasing = TRUE))[1:5]
  cat(sprintf("    %-20s : %s\n", ct, paste(top5, collapse = ", ")))
}

top_rss_tfs <- unique(unlist(lapply(colnames(rss_mat), function(ct) names(sort(rss_mat[, ct], decreasing = TRUE))[1:4])))
z_sub <- t(scale(t(sub_means[top_rss_tfs, , drop = FALSE])))
df_rss_bub <- expand.grid(TF = top_rss_tfs, Subtype = colnames(rss_mat), stringsAsFactors = FALSE) |>
  dplyr::mutate(
    RSS = mapply(function(t, s) rss_mat[t, s], TF, Subtype),
    Z   = mapply(function(t, s) z_sub[t, s],   TF, Subtype),
    Subtype = factor(Subtype, levels = b_keep),
    TF      = factor(TF, levels = rev(top_rss_tfs))
  )
p_e <- ggplot(df_rss_bub, aes(x = Subtype, y = TF, size = RSS, color = pmax(pmin(Z, 2), -2))) +
  geom_point() +
  scale_color_gradientn(colors = c("#2166AC","#92C5DE","#F7F7F7","#F4A582","#B2182B"), name = "Activity Z") +
  scale_size_continuous(range = c(1.5, 5.8), name = "RSS") +
  labs(title = "Subtype-Specific Regulon Activity (RSS x Z-score)", x = NULL, y = NULL) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
        axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", size = 8.8),
        axis.text.y = element_text(face = "bold", size = 8.2),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35))
ggsave(file.path(out5, "Panel_E_RSS_Subtype_BubbleMatrix.png"), p_e, width = 7.4, height = 7.6, dpi = 300, bg = "white")

show_6 <- c("TAAB (Activated B)", "IgG+ Plasma", "IgA+ Plasma", "GC B", "Memory B", "Plasmablast")
rss_rank_list <- lapply(show_6, function(ct) {
  v <- sort(rss_mat[, ct], decreasing = TRUE)
  data.frame(Subtype = ct, TF = names(v), RSS = as.numeric(v), Rank = seq_along(v),
             IsTop5 = seq_along(v) <= 5, stringsAsFactors = FALSE)
})
df_rank6 <- dplyr::bind_rows(rss_rank_list)
df_rank6$Subtype <- factor(df_rank6$Subtype, levels = show_6)
p_f <- ggplot(df_rank6, aes(x = Rank, y = RSS)) +
  geom_point(aes(color = IsTop5, size = IsTop5), alpha = 0.88) +
  geom_text_repel(data = dplyr::filter(df_rank6, IsTop5),
                  aes(label = TF), size = 3.0, fontface = "bold", color = "#B2182B",
                  box.padding = 0.25, max.overlaps = 15, seed = 1234) +
  facet_wrap(~ Subtype, nrow = 2, scales = "free_y") +
  scale_color_manual(values = c("FALSE"="#8FA6C4", "TRUE"="#B2182B")) +
  scale_size_manual(values = c("FALSE"=1.1, "TRUE"=2.5)) +
  labs(title = "Regulon Specificity Score (RSS) Rank per B/Plasma Subtype", x = "Regulon Rank", y = "RSS") +
  theme_classic(base_size = 9.8) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
        strip.background = element_rect(fill = "#F0F3F7", color = "grey65"),
        strip.text = element_text(face = "bold", size = 9.0))
ggsave(file.path(out5, "Panel_F_RSS_6Subtype_RankCurves.png"), p_f, width = 9.6, height = 7.6, dpi = 300, bg = "white")

taab_top2 <- names(sort(rss_mat[, "TAAB (Activated B)"], decreasing = TRUE))[1:4]
igg_top2  <- names(sort(rss_mat[, "IgG+ Plasma"], decreasing = TRUE))[1:4]
pick4_tf  <- unique(c(taab_top2[1:2], igg_top2[1:2], taab_top2, igg_top2))[1:4]
cat("  [Selected 4 Master TFs for G & H]:", paste(pick4_tf, collapse = ", "), "\n")

um_tf <- as.data.frame(Embeddings(sc_tf, "umap")); colnames(um_tf) <- c("U1","U2")
um_tf$Site4 <- sc_tf$Site4; um_tf$B_Subtype <- sc_tf$B_Subtype
for (tf in pick4_tf) um_tf[[tf]] <- as.numeric(tf_mat[tf, colnames(sc_tf)])

g_list <- lapply(seq_along(pick4_tf), function(k) {
  tf <- pick4_tf[k]
  v  <- um_tf[[tf]]
  cap <- quantile(abs(v), 0.98, na.rm = TRUE)
  um_tf$Val <- pmax(pmin(v, cap), -cap)
  ord <- order(um_tf$Val)
  ggplot(um_tf[ord, ], aes(x = U1, y = U2, color = Val)) +
    geom_point(size = 0.45, alpha = 0.88) +
    scale_color_viridis_c(option = ifelse(k <= 2, "inferno", "magma"), name = "Act") +
    labs(title = paste0(tf, ifelse(k <= 2, " (TAAB Master TF)", " (IgG+ Plasma TF)"))) +
    theme_void(base_size = 9.5) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
          legend.key.height = unit(0.42, "cm"), legend.key.width = unit(0.22, "cm"),
          panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.45))
})
ggsave(file.path(out5, "Panel_G_Top4_MasterTF_UMAP_Maps.png"),
       (g_list[[1]] | g_list[[2]]) / (g_list[[3]] | g_list[[4]]), width = 8.0, height = 6.2, dpi = 300, bg = "white")

df_h <- um_tf |> dplyr::select(Site4, dplyr::all_of(pick4_tf)) |>
  tidyr::pivot_longer(-Site4, names_to = "TF", values_to = "Activity")
df_h$TF <- factor(df_h$TF, levels = pick4_tf)
p_h <- ggplot(df_h, aes(x = Site4, y = Activity, fill = Site4)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.82, linewidth = 0.25) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, linewidth = 0.3) +
  stat_compare_means(method = "kruskal.test", label.x = 1.2, size = 3.0) +
  facet_wrap(~ TF, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = PAL_SITE4) +
  labs(title = "Master TF Reprogramming Across CRC Metastatic Sites", x = NULL, y = "Regulon Activity (norm_wmean)") +
  theme_classic(base_size = 9.8) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
        strip.background = element_rect(fill = "#F0F3F7", color = "grey65"),
        strip.text = element_text(face = "bold", size = 9.2),
        axis.text.x = element_text(angle = 28, hjust = 1, face = "bold", size = 8.4))
ggsave(file.path(out5, "Panel_H_MasterTF_Across_Site4_Evolution.png"), p_h, width = 8.6, height = 6.2, dpi = 300, bg = "white")
