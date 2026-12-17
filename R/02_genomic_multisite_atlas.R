set.seed(1234)
suppressPackageStartupMessages({
  library(maftools); library(data.table); library(dplyr); library(tidyr); library(tibble)
  library(limma); library(survival); library(survminer); library(Seurat); library(UCell)
  library(ggplot2); library(ggpubr); library(patchwork); library(ComplexHeatmap); library(circlize)
  library(grid); library(scales); library(MASS); library(viridis); library(SingleCellExperiment)
})

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out1 <- file.path(ROOT, "Fig1_Genomic_MultiSiteAtlas")
source("config/palette.R")

maf_cln <- "data/TCGA_COADREAD_PanCan2018_clean.maf.gz"
raw_maf <- fread(maf_cln)
ns_maf  <- raw_maf[Variant_Classification != "Silent"]
all_samps <- unique(raw_maf$Tumor_Sample_Barcode)
apc_m   <- unique(ns_maf[Hugo_Symbol == "APC"]$Tumor_Sample_Barcode)
csmd1_m <- unique(ns_maf[Hugo_Symbol == "CSMD1"]$Tumor_Sample_Barcode)
kras_m  <- unique(ns_maf[Hugo_Symbol == "KRAS"]$Tumor_Sample_Barcode)

clin_df <- data.frame(
  Tumor_Sample_Barcode = all_samps,
  P12 = substr(all_samps, 1, 12),
  APC   = ifelse(all_samps %in% apc_m, "Mut", "WT"),
  CSMD1 = ifelse(all_samps %in% csmd1_m, "Mut", "WT"),
  KRAS  = ifelse(all_samps %in% kras_m, "Mut", "WT"),
  stringsAsFactors = FALSE
)
clin_df$CoMut_Group <- dplyr::case_when(
  clin_df$APC == "Mut" & clin_df$CSMD1 == "Mut" ~ "APC_CSMD1_DouMut",
  clin_df$APC == "Mut" & clin_df$CSMD1 == "WT"  ~ "APC_Only",
  clin_df$APC == "WT"  & clin_df$CSMD1 == "Mut" ~ "CSMD1_Only",
  TRUE ~ "Double_WT"
)
clin_df$DouMut_Binary <- factor(ifelse(clin_df$CoMut_Group == "APC_CSMD1_DouMut", "Dou_Mut", "Others"),
                                levels = c("Others", "Dou_Mut"))

tcga_clin <- fread("data/TCGA_COAD_READ_Clinical_Matched.tsv")
tcga_clin$P12 <- substr(as.character(tcga_clin$bcr_patient_barcode), 1, 12)
clin_m <- merge(clin_df, tcga_clin[!duplicated(tcga_clin$P12), ], by = "P12", all.x = TRUE)
sr <- toupper(as.character(clin_m$ajcc_pathologic_tumor_stage))
clin_m$Stage_Simple <- dplyr::case_when(
  grepl("IV", sr) ~ "Stage_IV", grepl("III", sr) ~ "Stage_III",
  grepl("II", sr) ~ "Stage_II", grepl("I", sr) ~ "Stage_I", TRUE ~ "NA"
)
fwrite(clin_m, file.path(ROOT, "01_data/TCGA_APC_CSMD1_CoMut_Clinical.tsv"), sep = "\t")
cat("  [APC+CSMD1 CoMut counts]:\n"); print(table(clin_m$CoMut_Group))

log_dt <- fread("data/TCGA_COADREAD_Full621_log2TPM.tsv")
g_all <- log_dt[[1]]
mat <- as.matrix(log_dt[, -1, with = FALSE]); rownames(mat) <- g_all
p12_e <- substr(colnames(mat), 1, 12)
ku <- !duplicated(p12_e); mat <- mat[, ku, drop = FALSE]; colnames(mat) <- p12_e[ku]
clin_u <- clin_m[!duplicated(clin_m$P12), ]
com_p <- intersect(colnames(mat), clin_u$P12)
mat_c <- mat[, com_p, drop = FALSE]
clin_c <- as.data.frame(clin_u[match(com_p, clin_u$P12), ])

fit <- eBayes(lmFit(mat_c, model.matrix(~ clin_c$DouMut_Binary)))
deg <- topTable(fit, coef = 2, number = Inf, sort.by = "t")
deg$Gene <- rownames(deg)
fwrite(deg, file.path(ROOT, "01_data/TCGA_APC_CSMD1_DouMut_DEGs.tsv"), sep = "\t")
saveRDS(list(log2TPM = mat_c, clinical = clin_c, deg = deg),
        file.path(ROOT, "01_data/TCGA_APC_CSMD1_Matched_Bulk.rds"))
cat(sprintf("  [TCGA Matched n=%d | Dou_Mut=%d] limma DEGs Up(P<0.05,lfc>0.2)=%d | Down=%d\n",
            length(com_p), sum(clin_c$DouMut_Binary=="Dou_Mut"),
            sum(deg$P.Value<0.05 & deg$logFC>0.2), sum(deg$P.Value<0.05 & deg$logFC < -0.2)))

laml <- read.maf(maf = maf_cln, clinicalData = clin_m, verbose = FALSE)
top_genes <- unique(c("APC", "CSMD1", head(getGeneSummary(laml)$Hugo_Symbol, 18)))[1:18]
anno_cols <- list(
  CoMut_Group  = PAL_COMUT,
  Stage_Simple = c(Stage_I="#E5F5E0", Stage_II="#A1D99B", Stage_III="#41AB5D", Stage_IV="#005A32", "NA"="#E0E0E0")
)
png(file.path(out1, "Panel_A_maftools_APC_CSMD1_Oncoplot.png"), width = 10.6, height = 6.2, units = "in", res = 300, bg = "white")
oncoplot(
  maf = laml, genes = top_genes, keepGeneOrder = TRUE, colors = PAL_MAF_VC,
  clinicalFeatures = c("CoMut_Group", "Stage_Simple"),
  sortByAnnotation = TRUE, annotationColor = anno_cols,
  annotationOrder = c("APC_CSMD1_DouMut", "APC_Only", "CSMD1_Only", "Double_WT"),
  showTitle = FALSE, fontSize = 0.80, legendFontSize = 0.95, annotationFontSize = 0.95,
  draw_titv = TRUE, bgCol = "#F5F6F8", borderCol = NA
)
dev.off()

png(file.path(out1, "Panel_B_maftools_SomaticInteractions.png"), width = 6.4, height = 6.2, units = "in", res = 300, bg = "white")
si <- somaticInteractions(maf = laml, genes = top_genes[1:15], pvalue = c(0.05, 0.01),
                          fontSize = 0.72, showCounts = FALSE, showSum = FALSE,
                          colPal = "RdBu", countStats = "sig")
dev.off()

d_dss <- clin_c[!is.na(clin_c$DSS.time) & clin_c$DSS.time > 0 & !is.na(clin_c$DSS), ]
d_dss$T_mo  <- d_dss$DSS.time / 30.4375
d_dss$Event <- as.numeric(d_dss$DSS)
d_dss$Grp   <- factor(ifelse(d_dss$DouMut_Binary == "Dou_Mut", "APC/CSMD1 Dou_Mut", "Others"),
                      levels = c("APC/CSMD1 Dou_Mut", "Others"))
fit_dss <- surv_fit(Surv(T_mo, Event) ~ Grp, data = d_dss)
cx_dss  <- summary(coxph(Surv(T_mo, Event) ~ I(Grp == "APC/CSMD1 Dou_Mut"), data = d_dss))
hr_d <- cx_dss$conf.int[1,1]; lo_d <- cx_dss$conf.int[1,3]; hi_d <- cx_dss$conf.int[1,4]
pv_d <- surv_pvalue(fit_dss, data = d_dss)$pval
cat(sprintf("  [VERIFIED TCGA DSS APC+CSMD1] n=%d | HR=%.2f (%.2f-%.2f) | P=%.4f\n", nrow(d_dss), hr_d, lo_d, hi_d, pv_d))

g_km <- ggsurvplot(
  fit_dss, data = d_dss, pval = FALSE, conf.int = TRUE, risk.table = TRUE,
  risk.table.height = 0.28, risk.table.y.text = FALSE, tables.theme = theme_cleantable(),
  palette = c("#B2182B", "#2166AC"), size = 1.0, censor.size = 3.0,
  xlab = "Time (Months)", ylab = "Disease-Specific Survival Probability",
  legend.title = "", legend.labs = c(sprintf("APC+CSMD1 Dou_Mut (n=%d)", sum(d_dss$Grp=="APC/CSMD1 Dou_Mut")),
                                     sprintf("Others (n=%d)", sum(d_dss$Grp=="Others"))),
  ggtheme = theme_classic(base_size = 11)
)
g_km$plot <- g_km$plot +
  annotate("text", x = 3, y = 0.16, hjust = 0, size = 3.5, fontface = "bold",
           label = sprintf("HR = %.2f (95%% CI: %.2f–%.2f)\nLog-rank P = %.4f", hr_d, lo_d, hi_d, pv_d)) +
  theme(legend.position = c(0.65, 0.22), legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
        legend.text = element_text(size = 9.5, face = "bold"))
p_c <- (g_km$plot / g_km$table) + plot_layout(heights = c(3.2, 1.15))
ggsave(file.path(out1, "Panel_C_TCGA_APC_CSMD1_DSS_KM_RiskTable.png"), p_c, width = 6.2, height = 5.4, dpi = 300, bg = "white")

z_sig <- function(gs) {
  gg <- intersect(gs, rownames(mat_c))
  if (length(gg) == 1) as.numeric(scale(mat_c[gg, ])) else colMeans(t(scale(t(mat_c[gg, , drop = FALSE]))), na.rm = TRUE)
}
bp_tsv <- "data/TCGA_COADREAD_BayesPrism_Deconv_523pts.tsv"
bp_df  <- fread(bp_tsv)
bp_m   <- bp_df[match(clin_c$P12, bp_df$P12), ]

sig_df <- data.frame(
  Group = factor(ifelse(clin_c$DouMut_Binary=="Dou_Mut", "Dou_Mut", "Others"), levels = c("Others", "Dou_Mut")),
  "Complement\nCascade"      = z_sig(c("C1QA","C1QB","C1QC","C3","C3AR1","C5AR1","CFB","C4A","C4B")),
  "IgG / IgA\nSwitch Index"  = z_sig(c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","XBP1")) - z_sig(c("IGHA1","IGHA2")),
  "Wnt / EMT\nInvasion"      = z_sig(c("AXIN2","LGR5","MYC","MMP7","FN1","VIM","TGFBI","COL1A1")),
  "B / Plasma\nActivation"   = z_sig(c("CD79A","MS4A1","CD69","CD83","BCL2A1","LTB","TNF","PRDM1")),
  check.names = FALSE
)
sig_long <- sig_df |> pivot_longer(-Group, names_to = "Program", values_to = "Z_Score")
p_d <- ggplot(sig_long, aes(x = Group, y = Z_Score, fill = Group)) +
  geom_violin(trim = TRUE, alpha = 0.85, width = 0.82, linewidth = 0.3) +
  geom_boxplot(width = 0.22, fill = "white", outlier.shape = NA, linewidth = 0.35) +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 3.2, label.x = 1.15) +
  facet_wrap(~ Program, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(Others = "#2166AC", Dou_Mut = "#B2182B")) +
  labs(x = NULL, y = "Pathway Activity (Z-score, TCGA n=523)") +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "#F0F3F7", color = "grey65", linewidth = 0.4),
        strip.text = element_text(face = "bold", size = 9),
        axis.text.x = element_text(face = "bold", size = 9.5))
ggsave(file.path(out1, "Panel_D_APC_CSMD1_Complement_Humoral_Reprogramming.png"), p_d, width = 8.4, height = 4.6, dpi = 300, bg = "white")

sc <- readRDS("data/CRC_MultiSite_48k_Harmony.rds")
try({ if (inherits(sc[["RNA"]], "Assay5")) sc <- JoinLayers(sc) }, silent = TRUE)
sc$Major_Lineage <- dplyr::recode(as.character(sc$Lineage),
  "Cancer cell"="Malignant", "Epithelial cell"="Normal_Epi",
  "B cell"="B_cell", "Plasma cell"="Plasma",
  "T cell"="T_NK_cell", "NK cell"="T_NK_cell", "ILC"="T_NK_cell",
  "Myeloid cell"="Myeloid", "Granulocyte"="Myeloid",
  "Stromal cell"="Stromal", "Schwann cell"="Stromal", "Hepatocyte"="Hepatocyte"
)
top_cm_up <- deg |> dplyr::filter(logFC > 0.2, P.Value < 0.05, Gene %in% rownames(sc)) |>
  dplyr::slice_max(order_by = t, n = 50) |> dplyr::pull(Gene)
if (length(top_cm_up) < 20) top_cm_up <- head(deg$Gene[deg$Gene %in% rownames(sc) & deg$logFC > 0], 50)
cat(sprintf("  [UCell APC+CSMD1] %d genes (Top5: %s)\n", length(top_cm_up), paste(head(top_cm_up, 5), collapse=",")))
sc <- AddModuleScore_UCell(sc, features = list(APC_CSMD1_Sig = top_cm_up), name = "")
sc$DouMut_Tier <- factor(ifelse(sc$APC_CSMD1_Sig >= quantile(sc$APC_CSMD1_Sig, 0.75, na.rm=TRUE), "High_Q4", "Low_Q1_3"),
                         levels = c("High_Q4", "Low_Q1_3"))
saveRDS(sc, file.path(ROOT, "01_data/CRC_APC_CSMD1_MultiSite_48k.rds"))

suppressPackageStartupMessages(library(plot1cell))
Idents(sc) <- "Major_Lineage"
circ_data <- prepare_circlize_data(sc, scale = 0.78)
png(file.path(out1, "Panel_E_plot1cell_3Ring_MultiSite_UMAP.png"), width = 8.4, height = 8.2, units = "in", res = 300, bg = "white")
plot_circlize(circ_data, do.label = FALSE, pt.size = 0.18,
              col.use = PAL_LIN8[sort(unique(as.character(circ_data$Cluster)))],
              bg.color = "white", kde2d.n = 150)
add_track(circ_data, group = "Site4", colors = PAL_SITE4, track_num = 2)
add_track(circ_data, group = "DouMut_Tier", colors = c(High_Q4="#B2182B", Low_Q1_3="#E5E7E9"), track_num = 3)
meds <- circ_data |> group_by(Cluster) |> summarise(mx = median(x), my = median(y), .groups = "drop")
meds$my[meds$Cluster == "Normal_Epi"] <- meds$my[meds$Cluster == "Normal_Epi"] + 0.08
meds$my[meds$Cluster == "Malignant"]  <- meds$my[meds$Cluster == "Malignant"]  - 0.07
meds$my[meds$Cluster == "Hepatocyte"] <- meds$my[meds$Cluster == "Hepatocyte"] + 0.08
text(meds$mx, meds$my, labels = gsub("_", " ", meds$Cluster), cex = 0.88, font = 2, col = "#111111")
legend("topright", legend = c("Normal","Primary CRC","LN Met","Liver Met"),
       fill = unname(PAL_SITE4), bty = "n", cex = 0.85, title = "Ring 2: Site", title.font = 2)
legend("bottomright", legend = c("APC+CSMD1 Top 25%","Baseline"),
       fill = c("#B2182B","#E5E7E9"), bty = "n", cex = 0.85, title = "Ring 3: UCell", title.font = 2)
dev.off()

full_b <- as.data.frame(fread("data/Full_BPlasma_Site4_Fine_Meta.tsv"))
full_b$Site4 <- factor(full_b$Site4, levels = c("Normal", "Primary_CRC", "LN_Met", "Liver_Met"))
full_b$B_Subtype <- factor(dplyr::recode(as.character(full_b$atlas_cell_type_fine),
  "B cell activated"="TAAB (Activated B)", "B cell memory"="Memory B", "B cell naive"="Naive B",
  "GC B cell"="GC B", "Plasma IgA"="IgA+ Plasma", "Plasma IgG"="IgG+ Plasma",
  "Plasma IgM"="IgM+ Plasma", "Plasmablast"="Plasmablast"
), levels = names(PAL_B8))

prop_df <- full_b |> count(Site4, B_Subtype) |> group_by(Site4) |> mutate(pct = n / sum(n))
p_f1 <- ggplot(prop_df, aes(x = Site4, y = pct, fill = B_Subtype)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = PAL_B8, name = "B / Plasma Subtype") +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
  labs(x = NULL, y = "Proportion (n = 749,712 cells)") +
  theme_classic(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, face = "bold"),
        legend.key.size = unit(0.38, "cm"), legend.text = element_text(size = 8.5))

pat_sw <- full_b |>
  dplyr::filter(B_Subtype %in% c("IgA+ Plasma", "IgG+ Plasma")) |>
  dplyr::group_by(Site4, patient_id) |>
  dplyr::summarise(
    n_iga = sum(B_Subtype == "IgA+ Plasma"),
    n_igg = sum(B_Subtype == "IgG+ Plasma"),
    n_tot = n_iga + n_igg,
    IgG_Switch_Frac = n_igg / n_tot,
    .groups = "drop"
  ) |>
  dplyr::filter(n_tot >= 20)
fwrite(pat_sw, file.path(out1, "PatientLevel_IgA_to_IgG_Switch_Stats.tsv"), sep = "\t")
cat("  [Patient-level IgG/(IgA+IgG) medians by Site4]:\n")
print(pat_sw |> group_by(Site4) |> summarise(n_patients = n(), median_IgG_frac = round(median(IgG_Switch_Frac), 3)))

p_f2 <- ggplot(pat_sw, aes(x = Site4, y = IgG_Switch_Frac, fill = Site4)) +
  geom_violin(trim = TRUE, alpha = 0.78, width = 0.85, linewidth = 0.3) +
  geom_boxplot(width = 0.22, fill = "white", outlier.shape = NA, linewidth = 0.35) +
  geom_jitter(width = 0.12, size = 0.9, alpha = 0.45, color = "#2C3E50") +
  stat_compare_means(comparisons = list(c("Normal","Primary_CRC"), c("Primary_CRC","Liver_Met"), c("LN_Met","Liver_Met")),
                     method = "wilcox.test", label = "p.signif", step.increase = 0.09, size = 3.6) +
  scale_fill_manual(values = PAL_SITE4) +
  scale_y_continuous(labels = percent_format(), limits = c(0, 1.28), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "Patient-Level IgG / (IgA + IgG)") +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1, face = "bold"))

ggsave(file.path(out1, "Panel_F_Full750k_IgA_to_IgG_ClassSwitch.png"),
       p_f1 / p_f2 + plot_layout(heights = c(1.1, 1.0)), width = 6.8, height = 8.0, dpi = 300, bg = "white")

suppressPackageStartupMessages(library(Nebulosa))
if (!requireNamespace("ks", quietly = TRUE)) {
  wkde2d <- function(x, y, w, h, adjust = 1, n = 100, lims = c(range(x), range(y))) {
    h <- c(MASS::bandwidth.nrd(x), MASS::bandwidth.nrd(y)) * adjust / 4; h[h <= 0] <- 0.5
    gx <- seq.int(lims[1L], lims[2L], length.out = n); gy <- seq.int(lims[3L], lims[4L], length.out = n)
    ax <- outer(gx, x, "-") / h[1L]; ay <- outer(gy, y, "-") / h[2L]
    z <- (Matrix::Matrix(dnorm(ax)) %*% Matrix::Diagonal(x = w) %*% Matrix::t(Matrix::Matrix(dnorm(ay)))) / (sum(w) * h[1L] * h[2L])
    list(x = gx, y = gy, z = as.matrix(z))
  }
}
sc_neb <- sc[, sample(ncol(sc), min(15000, ncol(sc)))]
mk_neb <- function(feat, pal_opt, ttl) {
  plot_density(sc_neb, features = feat, pal = pal_opt, size = 0.25, method = "wkde") +
    labs(title = ttl) + theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
          legend.key.height = unit(0.45, "cm"), legend.key.width = unit(0.25, "cm"),
          legend.title = element_blank(), panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.4))
}
p_g <- (mk_neb("APC_CSMD1_Sig", "inferno", "APC+CSMD1 UCell") | mk_neb("IGHG1", "magma", "IGHG1 (IgG+ Plasma)")) /
       (mk_neb("IGHA1", "viridis", "IGHA1 (IgA+ Plasma)") | mk_neb("C1QA", "plasma", "C1QA (Complement)"))
ggsave(file.path(out1, "Panel_G_Nebulosa_4Density_UMAP.png"), p_g, width = 7.4, height = 6.2, dpi = 300, bg = "white")

full_all <- as.data.frame(fread("data/Full_3.5M_Site4_Lineage_Meta.tsv"))
full_all$Site4 <- factor(full_all$Site4, levels = c("Normal", "Primary_CRC", "LN_Met", "Liver_Met"))
calc_roe <- function(tb) { cs <- suppressWarnings(chisq.test(tb)); as.matrix(tb / cs$expected) }
roe1 <- calc_roe(table(full_all$atlas_cell_type_coarse, full_all$Site4))
roe2 <- calc_roe(table(full_b$B_Subtype, full_b$Site4))
col_roe <- colorRamp2(c(0, 0.5, 1.0, 1.6, 2.6), c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"))

mk_roe_hm <- function(m, ttl) {
  Heatmap(pmin(m, 3.0), name = "Ro/e", col = col_roe, cluster_rows = TRUE, cluster_columns = FALSE,
          column_title = ttl, column_title_gp = gpar(fontsize = 10.5, fontface = "bold"),
          row_names_gp = gpar(fontsize = 9), column_names_gp = gpar(fontsize = 9.5, fontface = "bold"),
          column_names_rot = 30, border = TRUE, rect_gp = gpar(col = "white", lwd = 0.8),
          cell_fun = function(j, i, x, y, w, h, fill) {
            v <- m[i, j]
            grid.text(sprintf("%.2f", v), x, y,
                      gp = gpar(fontsize = 8.2, fontface = ifelse(v >= 1.25, "bold", "plain"),
                                col = ifelse(v > 1.75 | v < 0.25, "white", "black")))
          })
}
png(file.path(out1, "Panel_H_Dual_Roe_3.62M_and_750k.png"), width = 8.8, height = 6.2, units = "in", res = 300, bg = "white")
draw(mk_roe_hm(roe1, "All Lineages (n=3.62M)") + mk_roe_hm(roe2, "B / Plasma Subtypes (n=750k)"),
     ht_gap = unit(0.8, "cm"), merge_legend = TRUE)
dev.off()
