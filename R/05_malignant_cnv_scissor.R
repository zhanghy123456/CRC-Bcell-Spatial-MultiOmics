set.seed(1234)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(dplyr); library(tidyr)
  library(ggplot2); library(ggpubr); library(patchwork); library(ComplexHeatmap); library(circlize)
  library(grid); library(scales); library(MASS); library(Scissor); library(survival)
})

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out4 <- file.path(ROOT, "Fig4_Malignant_CNV_Scissor")
source("config/palette.R")

pal_ep5 <- c(
  Normal_Epi      = "#66C2A5",
  PRI_Low_EMT     = "#80B1D3",
  PRI_High_EMT    = "#FC8D62",
  LN_Met_Tumor    = "#8DA0CB",
  Liver_Met_Tumor = "#984EA3"
)

ck_res  <- readRDS("data/copykat_CRC_MultiSite_Result.rds")
sc_ep   <- readRDS("data/CRC_Epithelial_Scissor_4k.rds")
sc_ep$Epi_State <- factor(sc_ep$Epi_State, levels = names(pal_ep5))
sc_ep$Site4     <- factor(sc_ep$Site4, levels = names(PAL_SITE4))

cna_df   <- as.data.frame(ck_res$CNAmat)
chr_vec  <- cna_df$chrom
pos_vec  <- cna_df$chrompos
cell_ids <- intersect(colnames(cna_df), colnames(sc_ep))
cna_mat  <- t(as.matrix(cna_df[, cell_ids, drop = FALSE])) # cells x genomic bins

cnv_mse  <- rowMeans(cna_mat^2, na.rm = TRUE)
chr8p_ix <- which(chr_vec == 8 & pos_vec <= 45e6)
if (length(chr8p_ix) < 5) chr8p_ix <- which(chr_vec == 8)
chr8p_cnv <- rowMeans(cna_mat[, chr8p_ix, drop = FALSE], na.rm = TRUE)

ck_meta <- data.frame(
  Cell      = cell_ids,
  Epi_State = sc_ep$Epi_State[match(cell_ids, colnames(sc_ep))],
  Site4     = sc_ep$Site4[match(cell_ids, colnames(sc_ep))],
  CNV_MSE   = cnv_mse,
  Chr8p_CNV = chr8p_cnv,
  Ploidy    = ck_res$prediction$copykat.pred[match(cell_ids, ck_res$prediction$cell.names)]
)
fwrite(ck_meta, file.path(out4, "copykat_CNV_and_Chr8p_CSMD1_Stats.tsv"), sep = "\t")
cat("  [VERIFIED Chr8p (CSMD1 arm) median CNV by Epi_State]:\n")
print(ck_meta |> dplyr::group_by(Epi_State) |>
        dplyr::summarise(n = dplyr::n(), med_MSE = round(median(CNV_MSE), 4), med_chr8p = round(median(Chr8p_CNV), 4)))

bin_idx  <- unique(round(seq(1, ncol(cna_mat), length.out = min(650, ncol(cna_mat)))))
cna_plot <- cna_mat[, bin_idx, drop = FALSE]
chr_plot <- factor(paste0("chr", chr_vec[bin_idx]), levels = paste0("chr", unique(chr_vec[bin_idx])))
ord_r    <- order(ck_meta$Epi_State, ck_meta$CNV_MSE)
cna_plot <- cna_plot[ord_r, , drop = FALSE]
ck_ord   <- ck_meta[ord_r, ]

ra_cnv <- rowAnnotation(
  State  = ck_ord$Epi_State,
  Ploidy = ck_ord$Ploidy,
  col = list(State = pal_ep5, Ploidy = c(aneuploid="#B2182B", diploid="#2166AC", "not.defined"="#CCCCCC")),
  show_annotation_name = TRUE, annotation_name_gp = gpar(fontsize = 9, fontface = "bold")
)
png(file.path(out4, "Panel_A_copykat_Chr1_22_CNV_Heatmap.png"), width = 13.0, height = 5.4, units = "in", res = 300, bg = "white")
draw(Heatmap(
  cna_plot, name = "CNV log2",
  col = colorRamp2(c(-0.35, 0, 0.35), c("#2166AC", "#F7F7F7", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE, show_column_names = FALSE,
  column_split = chr_plot, column_title_rot = 45, column_title_gp = gpar(fontsize = 8.4, fontface = "bold"),
  left_annotation = ra_cnv, use_raster = TRUE, raster_quality = 4, border = TRUE
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

p_b1 <- ggplot(ck_meta, aes(x = Epi_State, y = CNV_MSE, fill = Epi_State)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, linewidth = 0.3) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, linewidth = 0.35) +
  stat_compare_means(method = "kruskal.test", label.x = 1.2, size = 3.2) +
  scale_fill_manual(values = pal_ep5) +
  labs(title = "Genome-Wide CNV Burden", x = NULL, y = "CNV Score (copykat MSE)") +
  theme_classic(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
        axis.text.x = element_text(angle = 30, hjust = 1, face = "bold", size = 8.6))

p_b2 <- ggplot(ck_meta, aes(x = Epi_State, y = Chr8p_CNV, fill = Epi_State)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.45) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, linewidth = 0.3) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, linewidth = 0.35) +
  stat_compare_means(method = "kruskal.test", label.x = 1.2, size = 3.2) +
  scale_fill_manual(values = pal_ep5) +
  labs(title = "Chr8p (CSMD1 Locus) Copy-Number Loss", x = NULL, y = "Mean Chr8p CNV (log2)") +
  theme_classic(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
        axis.text.x = element_text(angle = 30, hjust = 1, face = "bold", size = 8.6))

ggsave(file.path(out4, "Panel_B_CNV_Load_and_Chr8p_CSMD1_Loss.png"), p_b1 | p_b2, width = 9.4, height = 4.6, dpi = 300, bg = "white")

tcga <- readRDS(file.path(ROOT, "01_data/TCGA_APC_CSMD1_Matched_Bulk.rds"))
expr_bulk <- tcga$log2TPM; clin_bulk <- tcga$clinical

if (inherits(sc_ep[["RNA"]], "Assay5")) sc_ep[["RNA"]] <- as(sc_ep[["RNA"]], Class = "Assay")
DefaultAssay(sc_ep) <- "RNA"
if (!("RNA_snn" %in% names(sc_ep@graphs))) {
  sc_ep <- FindNeighbors(sc_ep, reduction = "harmony", dims = 1:20, graph.name = c("RNA_nn","RNA_snn"), verbose = FALSE)
}

# 1) Scissor APC+CSMD1 Dou_Mut (binomial)
ph_mut <- as.numeric(clin_bulk$DouMut_Binary == "Dou_Mut"); names(ph_mut) <- colnames(expr_bulk)
r_m <- Scissor(bulk_dataset = expr_bulk, sc_dataset = sc_ep, phenotype = ph_mut,
               tag = c("Others", "Dou_Mut"), alpha = 0.05, cutoff = 0.25, family = "binomial",
               Save_file = file.path(out4, "Scissor_Epi_APC_CSMD1.RData"))
sm <- rep("Background", ncol(sc_ep)); names(sm) <- colnames(sc_ep)
sm[r_m$Scissor_pos] <- "Scissor+ (DouMut)"; sm[r_m$Scissor_neg] <- "Scissor- (Other)"
sc_ep$Scissor_DouMut <- factor(sm, levels = c("Scissor+ (DouMut)","Scissor- (Other)","Background"))

# 2) Scissor TCGA DSS (cox)
ok_dss <- !is.na(clin_bulk$DSS.time) & clin_bulk$DSS.time > 0 & !is.na(clin_bulk$DSS)
ph_dss <- cbind(time = as.numeric(clin_bulk$DSS.time[ok_dss]), status = as.numeric(clin_bulk$DSS[ok_dss]))
rownames(ph_dss) <- colnames(expr_bulk)[ok_dss]
r_d <- Scissor(bulk_dataset = expr_bulk[, ok_dss, drop = FALSE], sc_dataset = sc_ep, phenotype = ph_dss,
               alpha = 0.05, cutoff = 0.25, family = "cox",
               Save_file = file.path(out4, "Scissor_Epi_DSS.RData"))
sd_v <- rep("Background", ncol(sc_ep)); names(sd_v) <- colnames(sc_ep)
sd_v[r_d$Scissor_pos] <- "Scissor+ (Worse DSS)"; sd_v[r_d$Scissor_neg] <- "Scissor- (Better DSS)"
sc_ep$Scissor_DSS <- factor(sd_v, levels = c("Scissor+ (Worse DSS)","Scissor- (Better DSS)","Background"))

cat("  [Epi Scissor APC+CSMD1]:\n"); print(table(sc_ep$Epi_State, sc_ep$Scissor_DouMut))
cat("  [Epi Scissor TCGA DSS ]:\n"); print(table(sc_ep$Epi_State, sc_ep$Scissor_DSS))
saveRDS(sc_ep, file.path(ROOT, "01_data/CRC_Epithelial_APC_CSMD1_Scissor.rds"))

mk_ep_bar <- function(col_g, pos_lvl, pal_2, ttl) {
  df_b <- sc_ep@meta.data |> dplyr::filter(.data[[col_g]] != "Background") |>
    dplyr::count(Epi_State, Grp = .data[[col_g]]) |>
    dplyr::group_by(Epi_State) |> dplyr::mutate(pct = n / sum(n)) |> dplyr::ungroup()
  ggplot(df_b, aes(x = Epi_State, y = pct, fill = Grp)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.35) +
    geom_text(data = dplyr::filter(df_b, Grp == pos_lvl & pct >= 0.14),
              aes(y = pct / 2, label = sprintf("%.0f%%", pct * 100)),
              color = "white", fontface = "bold", size = 3.2) +
    scale_fill_manual(values = pal_2, name = NULL) +
    scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
    labs(title = ttl, x = NULL, y = "Scissor+/- Proportion") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
          legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
          legend.text = element_text(size = 8.8, face = "bold"),
          axis.text.x = element_text(angle = 28, hjust = 1, face = "bold", size = 8.5))
}
p_c1 <- mk_ep_bar("Scissor_DouMut", "Scissor+ (DouMut)",
                  c("Scissor+ (DouMut)"="#B2182B","Scissor- (Other)"="#2166AC"),
                  "APC+CSMD1 Dou_Mut Enrichment")
p_c2 <- mk_ep_bar("Scissor_DSS", "Scissor+ (Worse DSS)",
                  c("Scissor+ (Worse DSS)"="#D95F02","Scissor- (Better DSS)"="#1B9E77"),
                  "Worse DSS Enrichment")
ggsave(file.path(out4, "Panel_C_Epi_Scissor_State_Enrichment.png"), p_c1 | p_c2, width = 8.4, height = 4.6, dpi = 300, bg = "white")

suppressPackageStartupMessages(library(plot1cell))
Idents(sc_ep) <- "Epi_State"
circ_ep <- prepare_circlize_data(sc_ep, scale = 0.78)
med_ep <- circ_ep |> dplyr::group_by(Cluster) |> dplyr::summarise(mx = median(x), my = median(y), .groups = "drop")
med_ep$my[med_ep$Cluster == "PRI_High_EMT"] <- med_ep$my[med_ep$Cluster == "PRI_High_EMT"] + 0.08
med_ep$my[med_ep$Cluster == "PRI_Low_EMT"]  <- med_ep$my[med_ep$Cluster == "PRI_Low_EMT"]  - 0.08

pal_sm <- c("Scissor+ (DouMut)"="#B2182B", "Scissor- (Other)"="#2166AC", "Background"="#E5E7E9")
pal_sd <- c("Scissor+ (Worse DSS)"="#D95F02", "Scissor- (Better DSS)"="#1B9E77", "Background"="#E5E7E9")

png(file.path(out4, "Panel_D_plot1cell_Epi_3Ring_Scissor_APC_CSMD1.png"), width = 8.2, height = 8.0, units = "in", res = 300, bg = "white")
plot_circlize(circ_ep, do.label = FALSE, pt.size = 0.42,
              col.use = pal_ep5[sort(unique(as.character(circ_ep$Cluster)))],
              bg.color = "white", kde2d.n = 150)
add_track(circ_ep, group = "Site4", colors = PAL_SITE4, track_num = 2)
add_track(circ_ep, group = "Scissor_DouMut", colors = pal_sm, track_num = 3)
text(med_ep$mx, med_ep$my, labels = gsub("_", " ", med_ep$Cluster), cex = 0.86, font = 2, col = "#111111")
legend("topright", legend = c("Scissor+ (APC+CSMD1)","Scissor- (Other)","Background"),
       fill = unname(pal_sm), bty = "n", cex = 0.84, title = "Ring 3: Scissor", title.font = 2)
legend("bottomright", legend = c("Normal","Primary CRC","LN Met","Liver Met"),
       fill = unname(PAL_SITE4), bty = "n", cex = 0.84, title = "Ring 2: Site", title.font = 2)
dev.off()

png(file.path(out4, "Panel_E_plot1cell_Epi_3Ring_Scissor_DSS.png"), width = 8.2, height = 8.0, units = "in", res = 300, bg = "white")
plot_circlize(circ_ep, do.label = FALSE, pt.size = 0.42,
              col.use = pal_ep5[sort(unique(as.character(circ_ep$Cluster)))],
              bg.color = "white", kde2d.n = 150)
add_track(circ_ep, group = "Site4", colors = PAL_SITE4, track_num = 2)
add_track(circ_ep, group = "Scissor_DSS", colors = pal_sd, track_num = 3)
text(med_ep$mx, med_ep$my, labels = gsub("_", " ", med_ep$Cluster), cex = 0.86, font = 2, col = "#111111")
legend("topright", legend = c("Scissor+ (Worse DSS)","Scissor- (Better DSS)","Background"),
       fill = unname(pal_sd), bty = "n", cex = 0.84, title = "Ring 3: Scissor DSS", title.font = 2)
legend("bottomright", legend = c("Normal","Primary CRC","LN Met","Liver Met"),
       fill = unname(PAL_SITE4), bty = "n", cex = 0.84, title = "Ring 2: Site", title.font = 2)
dev.off()
