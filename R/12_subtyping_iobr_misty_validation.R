set.seed(1234)
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggpubr); library(patchwork); library(scales); library(grid)
  library(ComplexHeatmap); library(circlize); library(survival); library(survminer)
  library(maxstat); library(CMScaller); library(IOBR); library(mistyR)
})

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out_s <- file.path(ROOT, "results", "orthogonal_validation")
dir.create(out_s, recursive = TRUE, showWarnings = FALSE)
source("config/palette.R")

# ==============================================================================
# PART 1: SUPPLEMENTARY FIGURE S1
# External Independent CRC Cohorts (GSE39582 n=585, GSE44076 n=246, GSE41258 n=240)
# ==============================================================================
cat(">>> [S1] Loading External GSE39582 (n=585) + Official CMScaller + Official IOBR...\n")
g39_e <- fread("data/GSE39582.geneMatrix.txt")
gn39  <- g39_e[[1]]; m39 <- as.matrix(g39_e[, -1, with = FALSE]); rownames(m39) <- gn39
m39   <- m39[!duplicated(rownames(m39)), ]

clin39 <- as.data.frame(fread("data/GSE39582_Clin.tsv"))
colnames(clin39)[1] <- "Sample"
# Strictly exclude 19 Non Tumoral normal colon mucosa samples -> exact n=566 primary CRC tumors!
clin39 <- clin39[clin39$dataset != "Non Tumoral", , drop = FALSE]
ids39  <- intersect(clin39$Sample, colnames(m39))
clin39 <- clin39[match(ids39, clin39$Sample), ]; m39 <- m39[, ids39]

zscore_sig <- function(m, genes) {
  g <- intersect(genes, rownames(m))
  rowMeans(scale(t(m[g, , drop = FALSE])))
}
taab_g <- c("CD19","MS4A1","CD79A","CD79B","CD83","CD69","HLA-DRA","HLA-DRB1","HLA-DQA1","HLA-DQB1","NR4A1","NR4A2","TNF","BCL2A1","NFKBIA","CCR7","BANK1","CD37")
igg_g  <- c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","JCHAIN","SDC1","XBP1","PRDM1","TNFRSF17")
iga_g  <- c("IGHA1","IGHA2","PIGR","CCL28")
tls_g  <- c("CCL19","CCL21","CXCL13","CCR7","CXCR5","SELL","LAMP3","MS4A1","CD79A","LTB","CD3D","CD8A")
eegk_b_g  <- c("CD19","MS4A1","CD27","CD38")
eegk_pc_g <- c("MZB1","IGHG1","IGHG2","IGHG3","IGHG4","IGHA1","IGHA2","JCHAIN","XBP1")

clin39$TAAB_Score <- zscore_sig(m39, taab_g)
clin39$IgG_Score  <- zscore_sig(m39, igg_g)
clin39$IgA_Score  <- zscore_sig(m39, iga_g)
clin39$TLS_TAAB   <- zscore_sig(m39, tls_g)
clin39$IgSwitch   <- clin39$IgG_Score - clin39$IgA_Score
clin39$JIF52_B    <- zscore_sig(m39, eegk_b_g)
clin39$JIF52_PC   <- zscore_sig(m39, eegk_pc_g)
clin39$OS_ev      <- suppressWarnings(as.numeric(clin39$`os.event`))
clin39$OS_mo      <- suppressWarnings(as.numeric(clin39$`os.delay (months)`))
clin39$RFS_ev     <- suppressWarnings(as.numeric(clin39$`rfs.event`))
clin39$RFS_mo     <- suppressWarnings(as.numeric(clin39$`rfs.delay`))

cms39 <- suppressMessages(CMScaller(emat = m39, rowNames = "symbol", RNAseq = FALSE, doPlot = FALSE))
clin39$CMS <- as.character(cms39$prediction[match(clin39$Sample, rownames(cms39))])

data(signature_tme, package = "IOBR")
sel_iobr <- intersect(c("CD_8_T_effector","Immune_Checkpoint","TMEscoreA_CIR","B_cells_Bindea_et_al",
                        "TLS_Nature","EMT2","Pan_F_TBRs","TMEscoreB_CIR"), names(signature_tme))
iobr39 <- suppressMessages(calculate_sig_score(pdata = NULL, eset = m39, signature = signature_tme[sel_iobr],
                                               method = "zscore", mini_gene_count = 2))
clin39 <- cbind(clin39, iobr39[match(clin39$Sample, iobr39$ID), setdiff(colnames(iobr39), c("ID","Index")), drop = FALSE])
fwrite(clin39, file.path(out_s, "GSE39582_CMScaller_IOBR_Merged.tsv"), sep = "\t")

# --- Panel S1A & S1B: External GSE39582 OS (n=573) & RFS (n=536) KM + Risk Table ---
cat(">>> [S1 A-B] Plotting GSE39582 OS & RFS KM with Risk Tables...\n")
plot_ext_km <- function(df, tcol, ecol, scol, ttl, ylab_t, xlim_max = 120, brk = 24) {
  d <- df[!is.na(df[[tcol]]) & !is.na(df[[ecol]]) & df[[tcol]] > 0 & !is.na(df[[scol]]), ]
  d$T_mo <- d[[tcol]]; d$Ev <- d[[ecol]]; d$Val <- d[[scol]]
  mt <- maxstat.test(Surv(T_mo, Ev) ~ Val, data = d, smethod = "LogRank", pmethod = "none", minprop = 0.25, maxprop = 0.75)
  d$Grp <- factor(ifelse(d$Val >= as.numeric(mt$estimate), "TLS/TAAB-High", "TLS/TAAB-Low"),
                  levels = c("TLS/TAAB-High", "TLS/TAAB-Low"))
  fit <- surv_fit(Surv(T_mo, Ev) ~ Grp, data = d)
  pv  <- surv_pvalue(fit, data = d)$pval
  cx  <- summary(coxph(Surv(T_mo, Ev) ~ I(Grp == "TLS/TAAB-High"), data = d))
  hr_s <- sprintf("HR = %.2f (%.2f–%.2f)\nLog-rank P = %.4g", cx$conf.int[1,1], cx$conf.int[1,3], cx$conf.int[1,4], pv)
  n_hi <- sum(d$Grp == "TLS/TAAB-High"); n_lo <- sum(d$Grp == "TLS/TAAB-Low")
  g <- ggsurvplot(
    fit, data = d, palette = c("#2166AC", "#B2182B"), conf.int = TRUE, conf.int.alpha = 0.16,
    risk.table = TRUE, risk.table.height = 0.26, risk.table.y.text = FALSE,
    xlim = c(0, xlim_max), break.time.by = brk,
    legend.labs = c(sprintf("TLS/TAAB-High (%d)", n_hi), sprintf("TLS/TAAB-Low (%d)", n_lo)),
    legend.title = "", xlab = "Time (Months)", ylab = ylab_t,
    title = sprintf("%s (n = %d)", ttl, nrow(d)),
    ggtheme = theme_classic(base_size = 9.5) + theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2)),
    tables.theme = theme_cleantable() + theme(plot.title = element_text(size = 8.5, face = "bold"))
  )
  g$plot <- g$plot +
    annotate("text", x = 3, y = 0.15, label = hr_s, hjust = 0, size = 3.1, fontface = "bold") +
    theme(legend.position = c(0.75, 0.20), legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
          legend.text = element_text(size = 8.2, face = "bold"))
  g$plot / g$table + plot_layout(heights = c(3.1, 1.0))
}
p_s1a <- plot_ext_km(clin39, "OS_mo",  "OS_ev",  "TLS_TAAB", "External GSE39582: Overall Survival", "Overall Survival", 120, 24)
p_s1b <- plot_ext_km(clin39, "RFS_mo", "RFS_ev", "TLS_TAAB", "External GSE39582: Relapse-Free Survival", "Relapse-Free Survival", 120, 24)
ggsave(file.path(out_s, "Panel_S1A_GSE39582_TLS_TAAB_OS_KM.png"),  p_s1a, width = 6.8, height = 5.4, dpi = 300, bg = "white")
ggsave(file.path(out_s, "Panel_S1B_GSE39582_TLS_TAAB_RFS_KM.png"), p_s1b, width = 6.8, height = 5.4, dpi = 300, bg = "white")

# --- Panel S1C: 3-Cohort Independent Bulk CRC Replication (n=1,071) of IgA -> IgG Class Switch ---
cat(">>> [S1 C] Plotting 3-Cohort Bulk CRC IgA->IgG Class-Switch Replication (n=1,071)...\n")
sw_list <- list()
for (ds in c("GSE44076", "GSE39582", "GSE41258")) {
  f  <- sprintf("data/%s.geneMatrix.txt", ds)
  s1 <- readLines(sprintf("data/%s.s1.txt", ds))
  s2 <- readLines(sprintf("data/%s.s2.txt", ds))
  dt <- fread(f); gn <- dt[[1]]; mm <- as.matrix(dt[, -1, with = FALSE]); rownames(mm) <- gn; mm <- mm[!duplicated(rownames(mm)), ]
  s1 <- intersect(s1, colnames(mm)); s2 <- intersect(s2, colnames(mm))
  igg_g2 <- intersect(c("IGHG1","IGHG2","IGHG3","IGHG4"), rownames(mm))
  iga_g2 <- intersect(c("IGHA1","IGHA2","PIGR"), rownames(mm))
  rat <- colMeans(mm[igg_g2, c(s1, s2), drop = FALSE]) - colMeans(mm[iga_g2, c(s1, s2), drop = FALSE])
  grp <- factor(c(rep("Normal", length(s1)), rep("Tumor", length(s2))), levels = c("Normal", "Tumor"))
  pv  <- wilcox.test(rat ~ grp)$p.value
  sw_list[[ds]] <- data.frame(
    Cohort = sprintf("%s\n(N=%d, T=%d)", ds, length(s1), length(s2)),
    Group = grp, SwitchRatio = as.numeric(rat), Pval = pv, stringsAsFactors = FALSE
  )
}
sw_df <- bind_rows(sw_list)
sw_df$Cohort <- factor(sw_df$Cohort, levels = unique(sw_df$Cohort))
p_lbl <- sw_df %>% group_by(Cohort) %>% summarise(y = max(SwitchRatio) + 0.55, Pval = first(Pval), .groups = "drop") %>%
  mutate(lbl = ifelse(Pval < 1e-4, sprintf("P = %.1e", Pval), sprintf("P = %.3f", Pval)))

p_s1c <- ggplot(sw_df, aes(x = Group, y = SwitchRatio, fill = Group)) +
  geom_violin(trim = TRUE, alpha = 0.72, linewidth = 0.35) +
  geom_boxplot(width = 0.20, outlier.size = 0.5, fill = "white", alpha = 0.90) +
  geom_text(data = p_lbl, aes(x = 1.5, y = y, label = lbl), inherit.aes = FALSE, size = 3.0, fontface = "bold", color = "#B2182B") +
  facet_wrap(~ Cohort, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Normal" = "#66C2A5", "Tumor" = "#984EA3"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  labs(title = "3-Cohort External CRC Bulk Replication (n = 1,071): IgA-to-IgG Class Switch",
       x = NULL, y = "log2(IgG / IgA-PIGR) Switch Ratio") +
  theme_classic(base_size = 9.4) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.8),
        strip.background = element_rect(fill = "#F2F4F8", color = "grey75"),
        strip.text = element_text(face = "bold", size = 8.4),
        axis.text.x = element_text(face = "bold", size = 8.8))
ggsave(file.path(out_s, "Panel_S1C_3Cohort_Bulk_IgA_to_IgG_Replication.png"), p_s1c, width = 7.8, height = 5.0, dpi = 300, bg = "white")

cat(">>> [S1 D] Running Official #30 CMScaller on TCGA (n=523)...\n")
tcga_rds <- readRDS(file.path(ROOT, "01_data/TCGA_APC_CSMD1_Matched_Bulk.rds"))
expr_t   <- if (is.list(tcga_rds)) tcga_rds$expr else tcga_rds
if (is.null(expr_t) && is.list(tcga_rds)) expr_t <- tcga_rds[[1]]
bp_m <- as.data.frame(fread(file.path(ROOT, "Fig2_BPlasma_WGCNA_Scissor_BayesPrism/TCGA523_APC_CSMD1_BayesPrism_Merged.tsv")))
cms_tc <- suppressMessages(CMScaller(emat = expr_t, rowNames = "symbol", RNAseq = FALSE, doPlot = FALSE))
bp_m$CMS <- as.character(cms_tc$prediction[match(bp_m$P12, rownames(cms_tc))])
bp_cms <- bp_m[!is.na(bp_m$CMS), ]
bp_cms$CMS <- factor(bp_cms$CMS, levels = c("CMS1","CMS2","CMS3","CMS4"))
pal_cms <- c(CMS1="#E69F00", CMS2="#386CB0", CMS3="#CC79A7", CMS4="#009E73")

fp_cms <- fisher.test(table(bp_cms$DouMut_Binary, bp_cms$CMS), simulate.p.value = TRUE)$p.value
p_d1 <- bp_cms %>% count(DouMut_Binary, CMS) %>% group_by(DouMut_Binary) %>% mutate(Pct = n / sum(n)) %>%
  mutate(Grp = ifelse(DouMut_Binary == "Dou_Mut", "APC+CSMD1\nDou_Mut", "Others")) %>%
  ggplot(aes(x = Grp, y = Pct, fill = CMS)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f%%", Pct * 100)), position = position_stack(vjust = 0.5), size = 2.8, fontface = "bold", color = "white") +
  scale_fill_manual(values = pal_cms, name = "CMScaller") +
  scale_y_continuous(labels = percent_format()) +
  labs(title = sprintf("TCGA CMScaller\n(Fisher P = %.2f)", fp_cms), x = NULL, y = "Subtype Proportion") +
  theme_classic(base_size = 9.0) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.4),
        axis.text.x = element_text(face = "bold", size = 8.4), legend.position = "bottom",
        legend.key.size = unit(0.32, "cm"), legend.text = element_text(size = 7.6))

kw_taab <- kruskal.test(TAAB ~ CMS, data = bp_cms)$p.value
p_d2 <- ggplot(bp_cms, aes(x = CMS, y = log10(TAAB + 1e-6), fill = CMS)) +
  geom_violin(trim = TRUE, alpha = 0.75, linewidth = 0.35) +
  geom_boxplot(width = 0.22, outlier.size = 0.5, fill = "white") +
  scale_fill_manual(values = pal_cms, guide = "none") +
  labs(title = sprintf("TCGA TAAB by CMS\n(Kruskal-Wallis P = %.3f)", kw_taab), x = NULL, y = "log10(BayesPrism TAAB)") +
  theme_classic(base_size = 9.0) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.4),
        axis.text.x = element_text(face = "bold", size = 8.4))
ggsave(file.path(out_s, "Panel_S1D_TCGA_CMScaller_DouMut_TAAB.png"), p_d1 + p_d2 + plot_layout(widths = c(1.0, 1.15)),
       width = 7.8, height = 5.0, dpi = 300, bg = "white")

cat(">>> [S1 E] Plotting Official #51 IOBR x #30 CMScaller Landscape in GSE39582...\n")
iobr_cols <- c("TLS_TAAB","CD_8_T_effector","Immune_Checkpoint","TMEscoreA_CIR","B_cells_Bindea_et_al","EMT2","Pan_F_TBRs","TMEscoreB_CIR")
iobr_lbls <- c("TLS / TAAB-Niche","CD8 T Effector (IOBR)","Immune Checkpoint (IOBR)","TMEscoreA Immune (IOBR)",
               "B Cells Bindea (IOBR)","EMT2 Program (IOBR)","Pan-F-TBRS TGFb (IOBR)","TMEscoreB Stroma (IOBR)")
d_hm <- clin39[!is.na(clin39$CMS), c("CMS", iobr_cols)]
d_hm$CMS <- factor(d_hm$CMS, levels = c("CMS1","CMS2","CMS3","CMS4"))
mat_cms <- sapply(levels(d_hm$CMS), function(cc) colMeans(d_hm[d_hm$CMS == cc, iobr_cols, drop = FALSE], na.rm = TRUE))
rownames(mat_cms) <- iobr_lbls
mat_cms_z <- t(scale(t(mat_cms)))
kw_vec <- sapply(iobr_cols, function(cc) {
  pv <- kruskal.test(as.formula(paste0("`", cc, "` ~ CMS")), data = d_hm)$p.value
  ifelse(pv < 1e-10, "***", ifelse(pv < 1e-4, "**", ifelse(pv < 0.05, "*", "ns")))
})

png(file.path(out_s, "Panel_S1E_GSE39582_IOBR_CMScaller_Heatmap.png"), width = 7.6, height = 5.2, units = "in", res = 300, bg = "white")
ht_s1e <- Heatmap(
  mat_cms_z, name = "Row Z",
  col = colorRamp2(c(-1.5, 0, 1.5), c("#2166AC", "#F7F7F7", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_title = sprintf("External GSE39582 Tumors (n = %d): IOBR x CMScaller", nrow(d_hm)),
  column_title_gp = gpar(fontsize = 10.0, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.8, fontface = "bold"),
  column_names_gp = gpar(fontsize = 9.4, fontface = "bold"),
  column_names_rot = 0, column_names_centered = TRUE,
  top_annotation = HeatmapAnnotation(CMS = colnames(mat_cms_z), col = list(CMS = pal_cms), show_legend = FALSE, show_annotation_name = FALSE),
  right_annotation = rowAnnotation(KW = anno_text(kw_vec, gp = gpar(fontsize = 9.0, fontface = "bold", col = "#B2182B"))),
  cell_fun = function(j, i, x, y, w, h, fill) grid.text(sprintf("%.2f", mat_cms_z[i, j]), x, y, gp = gpar(fontsize = 8.0, fontface = "bold")),
  border = TRUE
)
draw(ht_s1e, padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

cat(">>> [S1 F] Plotting Official #51 IOBR Prognostic Forest Plot in GSE39582...\n")
f_vars <- c("TLS_TAAB","CD_8_T_effector","TMEscoreA_CIR","B_cells_Bindea_et_al","IgG_Score","Pan_F_TBRs","EMT2","TMEscoreB_CIR","IgSwitch")
f_nms  <- c("TLS / TAAB-Niche (12g)","CD8 T Effector (IOBR)","TMEscoreA Immune (IOBR)","B Cells Bindea (IOBR)",
            "IgG+ Plasma Sig.","Pan-F-TBRS Stroma (IOBR)","EMT2 Program (IOBR)","TMEscoreB Stroma (IOBR)","IgG - IgA Switch")
f_rows <- lapply(seq_along(f_vars), function(i) {
  v <- f_vars[i]
  d <- clin39[!is.na(clin39$OS_mo) & !is.na(clin39$OS_ev) & clin39$OS_mo > 0 & !is.na(clin39[[v]]), ]
  mt <- maxstat.test(as.formula(paste0("Surv(OS_mo, OS_ev) ~ `", v, "`")), data = d, smethod = "LogRank", pmethod = "none", minprop = 0.25, maxprop = 0.75)
  d$G <- ifelse(d[[v]] >= as.numeric(mt$estimate), 1, 0)
  cx <- summary(coxph(Surv(OS_mo, OS_ev) ~ G, data = d))
  data.frame(Name = f_nms[i], HR = cx$conf.int[1,1], Lo = cx$conf.int[1,3], Hi = cx$conf.int[1,4], P = cx$coefficients[1,5])
})
f_df <- bind_rows(f_rows)
f_df$Name <- factor(f_df$Name, levels = rev(f_df$Name))
f_df$Dir  <- ifelse(f_df$P >= 0.05, "NS", ifelse(f_df$HR < 1, "Protective", "Risk"))
f_df$Lbl  <- sprintf("%.2f (%.2f–%.2f)  P=%.3g", f_df$HR, f_df$Lo, f_df$Hi, f_df$P)

p_s1f <- ggplot(f_df, aes(x = HR, y = Name, color = Dir)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.5) +
  geom_errorbar(aes(xmin = Lo, xmax = Hi), width = 0.24, linewidth = 0.72, orientation = "y") +
  geom_point(size = 3.2) +
  geom_text(aes(x = max(Hi) * 1.05, label = Lbl), hjust = 0, size = 2.75, fontface = "bold", color = "grey15") +
  scale_color_manual(values = c("Protective"="#2166AC", "Risk"="#B2182B", "NS"="grey55"), name = NULL) +
  scale_x_continuous(limits = c(0.30, max(f_df$Hi) * 1.92), breaks = c(0.5, 1.0, 1.5, 2.0)) +
  labs(title = sprintf("External GSE39582 Tumors (n = %d): IOBR & Humoral OS Cox",
                       sum(!is.na(clin39$OS_mo) & !is.na(clin39$OS_ev) & clin39$OS_mo > 0)),
       x = "Hazard Ratio (95% CI, High vs Low)", y = NULL) +
  theme_classic(base_size = 9.2) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
        axis.text.y = element_text(face = "bold", size = 8.4),
        legend.position = "bottom", legend.text = element_text(size = 8.2, face = "bold"),
        legend.margin = margin(t = -2))
ggsave(file.path(out_s, "Panel_S1F_GSE39582_IOBR_OS_Forest.png"), p_s1f, width = 7.8, height = 5.2, dpi = 300, bg = "white")

# ==============================================================================
# PART 2: SUPPLEMENTARY FIGURE S2
# ==============================================================================
cat(">>> [S2] Loading Official #31 MISTy Orthogonal 5-Program 14-Slide Results...\n")
misty_res <- readRDS(file.path(out_s, "misty_14slides_ortho5/MISTy_14Slides_Ortho5_Collected.rds"))
clean_sp <- function(x) {
  x <- gsub("TLS_TAAB", "TLS / TAAB", x)
  x <- gsub("IgG_Plasma", "IgG+ Plasma", x)
  x <- gsub("IgA_Plasma", "IgA+ Plasma", x)
  x
}

# --- Panel S2A: MISTy Multi-View Variance Explained (Intra R2 + Spatial Gain R2) ---
imp_st <- misty_res$improvements.stats %>%
  filter(measure %in% c("intra.R2", "gain.R2", "multi.R2")) %>%
  select(target, measure, mean) %>%
  pivot_wider(names_from = measure, values_from = mean) %>%
  mutate(Target = clean_sp(target)) %>%
  arrange(desc(gain.R2))
imp_long <- imp_st %>%
  select(Target, `Intrinsic (Intra R²)` = intra.R2, `Spatial Gain (Juxta+Para R²)` = gain.R2) %>%
  pivot_longer(-Target, names_to = "Component", values_to = "R2") %>%
  mutate(Target = factor(Target, levels = rev(imp_st$Target)),
         Component = factor(Component, levels = c("Spatial Gain (Juxta+Para R²)", "Intrinsic (Intra R²)")))

p_s2a <- ggplot(imp_long, aes(x = R2, y = Target, fill = Component)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.3) +
  geom_text(data = imp_st, aes(x = multi.R2 + 1.2, y = factor(Target, levels = rev(imp_st$Target)),
                               label = sprintf("+%.1f%% spatial", gain.R2)),
            inherit.aes = FALSE, hjust = 0, size = 3.1, fontface = "bold", color = "#B2182B") +
  scale_fill_manual(values = c("Intrinsic (Intra R²)"="#8DA0CB", "Spatial Gain (Juxta+Para R²)"="#B2182B"), name = NULL) +
  scale_x_continuous(limits = c(0, max(imp_st$multi.R2) * 1.34)) +
  labs(title = "MISTy Spatial Modeling (14 CRC Visium Slides, 20.7k Spots): Spatial R² Gain",
       x = "Variance Explained (R², %)", y = NULL) +
  theme_classic(base_size = 9.4) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
        axis.text.y = element_text(face = "bold", size = 9.0),
        legend.position = "bottom", legend.text = element_text(size = 8.2, face = "bold"))
ggsave(file.path(out_s, "Panel_S2A_MISTy_14Slides_Spatial_R2_Gain.png"), p_s2a, width = 7.6, height = 4.9, dpi = 300, bg = "white")

# --- Panel S2B: MISTy View Contribution Breakdown (Intra vs Juxta 1.6x vs Para 4x) ---
vc <- misty_res$contributions.stats %>%
  filter(!view %in% c("intercept")) %>%
  mutate(Target = factor(clean_sp(target), levels = rev(imp_st$Target)),
         View = case_when(view == "intra" ~ "Intraview (Spot)",
                          grepl("juxta", view) ~ "Juxtaview (1.6x Neighbor)",
                          grepl("para", view)  ~ "Paraview (4x Niche)", TRUE ~ view)) %>%
  group_by(Target) %>% mutate(Pct = mean / sum(mean)) %>% ungroup()
vc$View <- factor(vc$View, levels = c("Paraview (4x Niche)", "Juxtaview (1.6x Neighbor)", "Intraview (Spot)"))

p_s2b <- ggplot(vc, aes(x = Pct, y = Target, fill = View)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(Pct >= 0.08, sprintf("%.0f%%", Pct * 100), "")),
            position = position_stack(vjust = 0.5), size = 2.9, fontface = "bold", color = "white") +
  scale_fill_manual(values = c("Intraview (Spot)"="#4575B4", "Juxtaview (1.6x Neighbor)"="#FC8D62", "Paraview (4x Niche)"="#984EA3"), name = NULL) +
  scale_x_continuous(labels = percent_format()) +
  labs(title = "MISTy Multi-View Contributions (Intra vs Juxta vs Para)",
       x = "Relative View Contribution", y = NULL) +
  theme_classic(base_size = 9.4) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
        axis.text.y = element_text(face = "bold", size = 9.0),
        legend.position = "bottom", legend.text = element_text(size = 8.0, face = "bold"))
ggsave(file.path(out_s, "Panel_S2B_MISTy_View_Contributions.png"), p_s2b, width = 7.6, height = 4.9, dpi = 300, bg = "white")

# --- Panel S2C & S2D: MISTy Juxtaview & Paraview Spatial Predictor Importance Heatmaps ---
plot_misty_hm <- function(view_pat, ttl, col_mid, col_hi, out_p) {
  sub_imp <- misty_res$importances.aggregated %>%
    filter(grepl(view_pat, view)) %>%
    mutate(Pred = clean_sp(Predictor), Tgt = clean_sp(Target))
  lvls <- c("TLS / TAAB", "IgG+ Plasma", "IgA+ Plasma", "Complement", "Malignant")
  mat_i <- matrix(0, nrow = length(lvls), ncol = length(lvls), dimnames = list(lvls, lvls))
  for (k in seq_len(nrow(sub_imp))) {
    v <- sub_imp$Importance[k]
    if (!is.na(v) && is.finite(v) && sub_imp$Pred[k] %in% lvls && sub_imp$Tgt[k] %in% lvls) {
      mat_i[sub_imp$Pred[k], sub_imp$Tgt[k]] <- max(0, v)
    }
  }
  mx <- max(mat_i, na.rm = TRUE); if (!is.finite(mx) || mx <= 0) mx <- 1
  png(out_p, width = 6.8, height = 5.2, units = "in", res = 300, bg = "white")
  ht <- Heatmap(
    mat_i, name = "Importance",
    col = colorRamp2(c(0, mx * 0.5, mx), c("#F7F8FA", col_mid, col_hi)),
    cluster_rows = FALSE, cluster_columns = FALSE,
    column_title = ttl, column_title_gp = gpar(fontsize = 9.8, fontface = "bold"),
    row_title = "Spatial Predictor", row_title_gp = gpar(fontsize = 9.0, fontface = "bold"),
    row_names_gp = gpar(fontsize = 8.8, fontface = "bold"),
    column_names_gp = gpar(fontsize = 8.8, fontface = "bold"),
    column_names_rot = 35,
    cell_fun = function(j, i, x, y, w, h, fill) {
      val <- mat_i[i, j]
      txt <- if (i == j) "—" else sprintf("%.2f", val)
      col_t <- if (val > mx * 0.62) "white" else "grey15"
      grid.text(txt, x, y, gp = gpar(fontsize = 8.4, fontface = "bold", col = col_t))
    },
    border = TRUE
  )
  draw(ht, padding = unit(c(4, 5, 4, 4), "mm"))
  dev.off()
}
plot_misty_hm("juxta", "MISTy Juxtaview (Direct Neighbor, 1.6x) Importance", "#FDBB84", "#D95F02",
              file.path(out_s, "Panel_S2C_MISTy_Juxtaview_Importance.png"))
plot_misty_hm("para",  "MISTy Paraview (Paracrine Niche, 4x) Importance", "#BCBDDC", "#984EA3",
              file.path(out_s, "Panel_S2D_MISTy_Paraview_Importance.png"))

# --- Panel S2E: 14-Slide Per-Slide Spatial Gain R2 Consistency ---
per_sl <- misty_res$improvements %>%
  filter(measure == "gain.R2") %>%
  mutate(Target = factor(clean_sp(target), levels = imp_st$Target))
pal_t5 <- c("IgA+ Plasma"="#66C2A5", "IgG+ Plasma"="#984EA3", "Complement"="#FC8D62", "Malignant"="#B2182B", "TLS / TAAB"="#386CB0")

p_s2e <- ggplot(per_sl, aes(x = Target, y = value, fill = Target)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.45) +
  geom_boxplot(width = 0.55, alpha = 0.72, outlier.shape = NA) +
  geom_jitter(width = 0.16, size = 1.9, alpha = 0.85, color = "grey15") +
  scale_fill_manual(values = pal_t5, guide = "none") +
  labs(title = "Per-Slide Reproducibility of MISTy Spatial Gain (n = 14 Visium Slides)",
       x = NULL, y = "Spatial Variance Gain (gain.R2, %)") +
  theme_classic(base_size = 9.4) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
        axis.text.x = element_text(face = "bold", size = 8.6, angle = 18, hjust = 1))
ggsave(file.path(out_s, "Panel_S2E_MISTy_14Slide_Consistency.png"), p_s2e, width = 7.4, height = 5.0, dpi = 300, bg = "white")

cat(">>> [S2 F] Benchmarking vs JIF15-80 #52 eegk (IgG1+ Plasma) across TCGA, GSE39582 & IMvigor210...\n")
# 1) TCGA (n=523)
tc_jif_b  <- zscore_sig(expr_t, eegk_b_g)
tc_jif_pc <- zscore_sig(expr_t, eegk_pc_g)
tc_taab   <- zscore_sig(expr_t, taab_g)
tc_igg    <- zscore_sig(expr_t, igg_g)
tc_tls    <- zscore_sig(expr_t, tls_g)
# 2) IMvigor210 (n=348)
suppressPackageStartupMessages({ library(IMvigor210CoreBiologies); library(Biobase) })
data(cds, package = "IMvigor210CoreBiologies")
imv_cnt <- Biobase::assayData(cds)$counts
imv_fd  <- Biobase::fData(cds)
sym_c   <- intersect(c("symbol","Symbol","SYMBOL","gene_name"), colnames(imv_fd))[1]
imv_sym <- as.character(imv_fd[[sym_c]])
keep_im <- !is.na(imv_sym) & imv_sym != "" & !duplicated(imv_sym)
imv_mat <- log2(imv_cnt[keep_im, , drop = FALSE] + 1); rownames(imv_mat) <- imv_sym[keep_im]

bm_df <- data.frame(
  Cohort = rep(c("TCGA COAD/READ\n(n = 523)", sprintf("External GSE39582\n(n = %d)", nrow(clin39)), "IMvigor210 ICB\n(n = 348)"), each = 2),
  Axis   = rep(c("TAAB vs Published B-Cell Sig.", "IgG+ Plasma vs Published IgG1-PC"), 3),
  Spearman_r = c(
    cor(tc_taab, tc_jif_b, method = "spearman"),
    cor(tc_igg,  tc_jif_pc, method = "spearman"),
    cor(clin39$TAAB_Score, clin39$JIF52_B, method = "spearman"),
    cor(clin39$IgG_Score,  clin39$JIF52_PC, method = "spearman"),
    cor(zscore_sig(imv_mat, taab_g), zscore_sig(imv_mat, eegk_b_g), method = "spearman"),
    cor(zscore_sig(imv_mat, igg_g),  zscore_sig(imv_mat, eegk_pc_g), method = "spearman")
  )
)
bm_df$Cohort <- factor(bm_df$Cohort, levels = unique(bm_df$Cohort))

p_s2f <- ggplot(bm_df, aes(x = Cohort, y = Spearman_r, fill = Axis)) +
  geom_col(position = position_dodge(0.72), width = 0.62, color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("r = %.2f", Spearman_r)),
            position = position_dodge(0.72), vjust = -0.45, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c("TAAB vs Published B-Cell Sig."="#386CB0", "IgG+ Plasma vs Published IgG1-PC"="#984EA3"), name = NULL) +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.2)) +
  labs(title = "Benchmark vs Published IgG1+ Plasma Cell Signature (IMbrave150)",
       x = NULL, y = "Cross-Cohort Spearman Correlation (r)") +
  theme_classic(base_size = 9.4) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
        axis.text.x = element_text(face = "bold", size = 8.6),
        legend.position = "bottom", legend.text = element_text(size = 8.0, face = "bold"))
ggsave(file.path(out_s, "Panel_S2F_JIF15_52_IgG1Plasma_Benchmark.png"), p_s2f, width = 7.4, height = 5.0, dpi = 300, bg = "white")

cat("[ALL DONE] Supplementary Figures S1 & S2 Panels Generated Successfully!\n")
