set.seed(1234)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork); library(scales); library(grid)
  library(ComplexHeatmap); library(circlize); library(limma); library(GSVA); library(msigdbr)
  library(UpSetR); library(clusterProfiler); library(org.Hs.eg.db); library(fgsea)
})

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out7 <- file.path(ROOT, "Fig7_OrganMet_GSVA_UpSet_CircGSEA")
source("config/palette.R")

sc_ep <- readRDS(file.path(ROOT, "01_data/CRC_Epithelial_APC_CSMD1_Scissor.rds"))
sc_b  <- readRDS(file.path(ROOT, "01_data/CRC_BPlasma_APC_CSMD1_Scissor.rds"))
try({ if (inherits(sc_ep[["RNA"]], "Assay5")) sc_ep <- JoinLayers(sc_ep) }, silent = TRUE)
try({ if (inherits(sc_b[["RNA"]], "Assay5"))  sc_b  <- JoinLayers(sc_b)  }, silent = TRUE)

msig_h <- msigdbr(species = "Homo sapiens", collection = "H")
pw_h   <- split(msig_h$gene_symbol, msig_h$gs_name)

run_gsva_tbar <- function(seu_obj, site_col, ttl, col_lm = "#984EA3", col_ln = "#8DA0CB") {
  sub <- seu_obj[, seu_obj@meta.data[[site_col]] %in% c("Liver_Met", "LN_Met")]
  grp_v <- as.character(sub@meta.data[[site_col]])
  mat_d <- GetAssayData(sub, assay = "RNA", layer = "data")
  pb_cols <- list(); pb_grp <- character()
  for (g in c("LN_Met", "Liver_Met")) {
    ix <- which(grp_v == g)
    n_b <- min(25, max(8, floor(length(ix) / 15)))
    b_id <- sample(rep(seq_len(n_b), length.out = length(ix)))
    for (b in seq_len(n_b)) {
      pb_cols[[paste0(g, "_", b)]] <- Matrix::rowMeans(mat_d[, ix[b_id == b], drop = FALSE])
      pb_grp <- c(pb_grp, g)
    }
  }
  pb_mat <- do.call(cbind, pb_cols)
  pb_mat <- pb_mat[apply(pb_mat, 1, sd) > 1e-6, , drop = FALSE]
  if (exists("gsvaParam", where = asNamespace("GSVA"), inherits = FALSE)) {
    gs_m <- gsva(GSVA::gsvaParam(pb_mat, pw_h, minSize = 10), verbose = FALSE)
  } else {
    gs_m <- gsva(pb_mat, pw_h, method = "gsva", min.sz = 10, verbose = FALSE)
  }
  grp_f <- factor(pb_grp, levels = c("LN_Met", "Liver_Met"))
  fit <- eBayes(lmFit(gs_m, model.matrix(~ grp_f)))
  tt  <- topTable(fit, coef = 2, number = Inf, sort.by = "t") |> tibble::rownames_to_column("Pathway")
  tt$Clean <- gsub("_", " ", sub("^HALLMARK_", "", tt$Pathway))
  tt$Dir   <- ifelse(tt$t > 2, "Liver_Met Enriched", ifelse(tt$t < -2, "LN_Met Enriched", "NS"))
  top_tt <- rbind(head(tt[order(-tt$t), ], 12), head(tt[order(tt$t), ], 12)) |> dplyr::distinct(Pathway, .keep_all = TRUE)
  p <- ggplot(top_tt, aes(x = t, y = reorder(Clean, t), fill = Dir)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.25) +
    geom_vline(xintercept = c(-2, 0, 2), linetype = c("dashed","solid","dashed"), color = "grey40", linewidth = 0.4) +
    scale_fill_manual(values = c("Liver_Met Enriched"=col_lm, "LN_Met Enriched"=col_ln, "NS"="#CCCCCC"), name = NULL) +
    labs(title = ttl, x = "GSVA limma t-value (Liver_Met vs LN_Met)", y = NULL) +
    theme_classic(base_size = 9.6) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
          legend.position = "bottom", legend.text = element_text(size = 8.4, face = "bold"),
          axis.text.y = element_text(size = 7.8, face = "bold"))
  list(plot = p, table = tt)
}

g7a <- run_gsva_tbar(sc_ep, "Site4", "Malignant Epithelium: Liver_Met vs LN_Met GSVA")
g7b <- run_gsva_tbar(sc_b,  "Site4", "B / Plasma Lineage: Liver_Met vs LN_Met GSVA")
fwrite(g7a$table, file.path(out7, "Fig7A_Malignant_LM_vs_LN_GSVA.tsv"), sep = "\t")
fwrite(g7b$table, file.path(out7, "Fig7B_BPlasma_LM_vs_LN_GSVA.tsv"), sep = "\t")
ggsave(file.path(out7, "Panel_A_GSVA_Malignant_LM_vs_LN_tBar.png"), g7a$plot, width = 8.4, height = 6.2, dpi = 300, bg = "white")
ggsave(file.path(out7, "Panel_B_GSVA_BPlasma_LM_vs_LN_tBar.png"),   g7b$plot, width = 8.4, height = 6.2, dpi = 300, bg = "white")

Idents(sc_ep) <- "Epi_State"
deg_lm_ln <- FindMarkers(sc_ep, ident.1 = "Liver_Met_Tumor", ident.2 = "LN_Met_Tumor", logfc.threshold = 0, min.pct = 0.05, verbose = FALSE) |>
  tibble::rownames_to_column("Gene")
deg_lm_n  <- FindMarkers(sc_ep, ident.1 = "Liver_Met_Tumor", ident.2 = "Normal_Epi",   logfc.threshold = 0.25, min.pct = 0.1, verbose = FALSE) |>
  tibble::rownames_to_column("Gene")
deg_ln_n  <- FindMarkers(sc_ep, ident.1 = "LN_Met_Tumor",    ident.2 = "Normal_Epi",   logfc.threshold = 0.25, min.pct = 0.1, verbose = FALSE) |>
  tibble::rownames_to_column("Gene")
deg_emt_n <- FindMarkers(sc_ep, ident.1 = "PRI_High_EMT",    ident.2 = "Normal_Epi",   logfc.threshold = 0.25, min.pct = 0.1, verbose = FALSE) |>
  tibble::rownames_to_column("Gene")
Idents(sc_ep) <- "Scissor_DouMut"
deg_cm    <- FindMarkers(sc_ep, ident.1 = "Scissor+ (DouMut)", ident.2 = "Scissor- (Other)", logfc.threshold = 0.15, min.pct = 0.08, verbose = FALSE) |>
  tibble::rownames_to_column("Gene")
Idents(sc_b) <- "B_Subtype"
deg_igg_iga <- FindMarkers(sc_b, ident.1 = "IgG+ Plasma", ident.2 = "IgA+ Plasma", logfc.threshold = 0.2, min.pct = 0.08, verbose = FALSE) |>
  tibble::rownames_to_column("Gene")
fwrite(deg_lm_ln, file.path(out7, "Fig7D_Malignant_LiverMet_vs_LNMet_DEGs.tsv"), sep = "\t")

upset_list <- list(
  Liver_Met_Up      = deg_lm_n$Gene[deg_lm_n$avg_log2FC > 0.3 & deg_lm_n$p_val_adj < 0.05],
  LN_Met_Up         = deg_ln_n$Gene[deg_ln_n$avg_log2FC > 0.3 & deg_ln_n$p_val_adj < 0.05],
  PRI_High_EMT_Up   = deg_emt_n$Gene[deg_emt_n$avg_log2FC > 0.3 & deg_emt_n$p_val_adj < 0.05],
  APC_CSMD1_ScisPos = deg_cm$Gene[deg_cm$avg_log2FC > 0.2 & deg_cm$p_val_adj < 0.05],
  IgG_vs_IgA_Up     = deg_igg_iga$Gene[deg_igg_iga$avg_log2FC > 0.25 & deg_igg_iga$p_val_adj < 0.05]
)
png(file.path(out7, "Panel_C_UpSetR_5Way_Metastatic_Intersection.png"), width = 8.8, height = 5.6, units = "in", res = 300, bg = "white")
print(UpSetR::upset(UpSetR::fromList(upset_list), nsets = 5, nintersects = 18, order.by = "freq",
                    main.bar.color = "#984EA3", sets.bar.color = c("#984EA3","#8DA0CB","#FC8D62","#B2182B","#377EB8"),
                    matrix.color = "#2C3E50", text.scale = c(1.2, 1.1, 1.05, 1.0, 1.15, 1.05),
                    mainbar.y.label = "Shared Up-Regulated Genes", sets.x.label = "Set Size"))
dev.off()

vdf <- deg_lm_ln |> dplyr::mutate(
  neglogP = pmin(-log10(pmax(p_val_adj, 1e-300)), 80),
  Grp = dplyr::case_when(avg_log2FC > 0.5 & p_val_adj < 0.01 ~ "Liver_Met Up",
                         avg_log2FC < -0.5 & p_val_adj < 0.01 ~ "LN_Met Up", TRUE ~ "NS")
)
lbl_v <- rbind(head(vdf[vdf$Grp=="Liver_Met Up",][order(-vdf$avg_log2FC[vdf$Grp=="Liver_Met Up"]),], 12),
               head(vdf[vdf$Grp=="LN_Met Up",][order(vdf$avg_log2FC[vdf$Grp=="LN_Met Up"]),], 12))
p_d <- ggplot(vdf, aes(x = avg_log2FC, y = neglogP, color = Grp)) +
  geom_point(size = 0.85, alpha = 0.72) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey45", linewidth = 0.4) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "grey45", linewidth = 0.4) +
  geom_text_repel(data = lbl_v, aes(label = Gene), size = 2.9, fontface = "bold.italic", max.overlaps = 20, box.padding = 0.25, seed = 1234) +
  scale_color_manual(values = c("Liver_Met Up"="#984EA3", "LN_Met Up"="#8DA0CB", "NS"="#D5D8DC"), name = NULL) +
  labs(title = "Organ-Specific Metastatic DEGs (Liver_Met vs LN_Met)", x = "avg_log2FC (Liver_Met / LN_Met)", y = "-log10(adj. P)") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.4), legend.position = "bottom",
        legend.text = element_text(size = 8.8, face = "bold"))
ggsave(file.path(out7, "Panel_D_LiverMet_vs_LNMet_Volcano.png"), p_d, width = 7.6, height = 5.6, dpi = 300, bg = "white")

lm_up_g <- head(deg_lm_ln$Gene[deg_lm_ln$avg_log2FC > 0.4 & deg_lm_ln$p_val_adj < 0.05], 200)
ln_up_g <- head(deg_lm_ln$Gene[deg_lm_ln$avg_log2FC < -0.4 & deg_lm_ln$p_val_adj < 0.05], 200)
cc_org <- compareCluster(list(Liver_Met = lm_up_g, LN_Met = ln_up_g), fun = "enrichGO",
                         OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP", pvalueCutoff = 0.05)
p_e <- dotplot(cc_org, showCategory = 8, font.size = 8.6) +
       scale_color_gradient(low = "#B2182B", high = "#386CB0", name = "p.adjust") +
       labs(title = "GO-BP Divergence: Liver_Met vs LN_Met", x = NULL) +
       theme_classic(base_size = 9.8) +
       theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.4),
             axis.text.x = element_text(face = "bold", size = 9.5), axis.text.y = element_text(size = 8.2, face = "bold"))
ggsave(file.path(out7, "Panel_E_compareCluster_LM_vs_LN_GOBP.png"), p_e, width = 7.8, height = 6.2, dpi = 300, bg = "white")

rk_org <- sort(setNames(deg_lm_ln$avg_log2FC, deg_lm_ln$Gene), decreasing = TRUE)
rk_org <- rk_org[!is.na(rk_org) & is.finite(rk_org)]
t2g_h  <- msig_h[, c("gs_name", "gene_symbol")]
t2g_h$gs_name <- gsub("_", " ", sub("^HALLMARK_", "", t2g_h$gs_name))
gsea_org <- clusterProfiler::GSEA(geneList = rk_org, TERM2GENE = t2g_h, pvalueCutoff = 0.25, minGSSize = 10, maxGSSize = 500, verbose = FALSE)
gr_df <- as.data.frame(gsea_org@result) |> dplyr::arrange(p.adjust)
fwrite(gr_df, file.path(out7, "Fig7F_LiverMet_vs_LNMet_GSEA.tsv"), sep = "\t")

circ_g <- rbind(head(gr_df[gr_df$NES > 0, ], 7), head(gr_df[gr_df$NES < 0, ], 7)) |> dplyr::distinct(ID, .keep_all = TRUE)
circ_g$Short <- ifelse(nchar(circ_g$ID) > 22, paste0(substr(circ_g$ID, 1, 20), ".."), circ_g$ID)
circ_g$negP  <- pmin(-log10(pmax(circ_g$p.adjust, 1e-12)), 12)
circ_g$Col   <- ifelse(circ_g$NES > 0, "#984EA3", "#8DA0CB")
png(file.path(out7, "Panel_F_Circular_GSEA_LM_vs_LN.png"), width = 7.8, height = 7.2, units = "in", res = 300, bg = "white")
circos.clear()
circos.par(start.degree = 90, gap.degree = 3, track.margin = c(0.01, 0.01), cell.padding = c(0, 0, 0, 0))
facs <- factor(circ_g$Short, levels = circ_g$Short)
circos.initialize(factors = facs, xlim = cbind(rep(0, nrow(circ_g)), pmax(circ_g$setSize, 20)))
# Track 1: Pathway sector name + Liver/LN color block
circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.16, bg.border = NA, panel.fun = function(x, y) {
  i <- CELL_META$sector.numeric.index
  circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 0.42, col = circ_g$Col[i], border = "white", lwd = 0.8)
  circos.text(CELL_META$xcenter, 0.55, circ_g$Short[i], facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 0.64, font = 2)
})
# Track 2: -log10(padj) radial bar track
circos.trackPlotRegion(ylim = c(0, max(circ_g$negP, 3) * 1.1), track.height = 0.18, bg.col = "#F7F8FA", bg.border = "grey80", panel.fun = function(x, y) {
  i <- CELL_META$sector.numeric.index
  circos.rect(CELL_META$xlim[1] + 2, 0, CELL_META$xlim[2] - 2, circ_g$negP[i],
              col = alpha(circ_g$Col[i], 0.82), border = NA)
  circos.text(CELL_META$xcenter, circ_g$negP[i] * 0.5, sprintf("%.1f", circ_g$NES[i]), cex = 0.6, font = 2, col = "white")
})
# Track 3: Core enrichment chords connecting pathways sharing leading-edge genes!
le_sets <- lapply(circ_g$core_enrichment, function(s) unique(unlist(strsplit(s, "/"))))
for (i in seq_len(nrow(circ_g) - 1)) {
  for (j in (i + 1):nrow(circ_g)) {
    ov <- length(intersect(le_sets[[i]], le_sets[[j]]))
    if (ov >= 4) {
      w <- min(ov * 1.5, 18)
      col_lk <- if (circ_g$NES[i] > 0 && circ_g$NES[j] > 0) alpha("#984EA3", 0.32) else if (circ_g$NES[i] < 0 && circ_g$NES[j] < 0) alpha("#8DA0CB", 0.32) else alpha("#FC8D62", 0.22)
      circos.link(circ_g$Short[i], c(0, w), circ_g$Short[j], c(0, w), col = col_lk, border = NA)
    }
  }
}
legend("bottomright", legend = c("Liver_Met Enriched (NES>0)", "LN_Met Enriched (NES<0)"),
       fill = c("#984EA3", "#8DA0CB"), bty = "n", cex = 0.8, title = "Circular GSEA (Outer: NES)", title.font = 2)
circos.clear()
dev.off()

suppressPackageStartupMessages(library(GseaVis))
fn_gseaNb <- GseaVis::gseaNb
sel5 <- c(head(gr_df$ID[gr_df$NES > 0], 3), head(gr_df$ID[gr_df$NES < 0], 2))
p_g <- fn_gseaNb(object = gsea_org, geneSetID = sel5, subPlot = 2,
                 curveCol = c("#984EA3","#D73027","#E08214","#2166AC","#66C2A5")[seq_along(sel5)],
                 addPval = TRUE, pvalX = 0.62, pvalY = 0.62, pvalSize = 3.1, termWidth = 30, newGsea = FALSE)
ggsave(file.path(out7, "Panel_G_GseaVis_LM_vs_LN_Curves.png"), p_g, width = 8.4, height = 6.0, dpi = 300, bg = "white")

sc48 <- readRDS(file.path(ROOT, "01_data/CRC_APC_CSMD1_MultiSite_48k.rds"))
try({ if (inherits(sc48[["RNA"]], "Assay5")) sc48 <- JoinLayers(sc48) }, silent = TRUE)
pws_h <- list(
  "IgG Class Switch"  = c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","XBP1","PRDM1"),
  "Mucosal IgA"       = c("IGHA1","IGHA2","JCHAIN","PIGR","CCR10"),
  "Complement C1Q/C3" = c("C1QA","C1QB","C1QC","C3","C3AR1","C5AR1","CFB"),
  "TNF / NF-kB TAAB"  = c("TNF","LTB","CD83","CD69","BCL2A1","NFKBIA","RELB"),
  "EMT / Invasion"    = c("VIM","FN1","MMP7","TGFBI","COL1A1","EMP1","SPP1"),
  "OXPHOS / Lipid"    = c("ATP5F1B","UQCRFS1","COX5A","NDUFA4","APOE","APOC1","FABP1"),
  "MHC-I / II"        = c("HLA-A","HLA-B","B2M","HLA-DRA","HLA-DRB1","CD74"),
  "Lymphoid TLS"      = c("CCL19","CCL21","CXCL13","MS4A1","CCR7","SELL","LTB")
)
mat48 <- GetAssayData(sc48, assay = "RNA", layer = "data")
site_lvls <- c("Normal","Primary_CRC","LN_Met","Liver_Met")
hm_m <- sapply(site_lvls, function(s) {
  ix <- which(as.character(sc48$Site4) == s)
  sapply(pws_h, function(gs) { gg <- intersect(gs, rownames(mat48)); mean(Matrix::colMeans(mat48[gg, ix, drop = FALSE])) })
})
hm_z <- pmax(pmin(t(scale(t(hm_m))), 1.8), -1.8)
ha_h <- HeatmapAnnotation(Site = site_lvls, col = list(Site = PAL_SITE4), show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.5, "mm"))
png(file.path(out7, "Panel_H_Site4_Program_Reprogramming_Heatmap.png"), width = 7.4, height = 6.0, units = "in", res = 300, bg = "white")
draw(Heatmap(
  hm_z, name = "Site Z-score",
  col = colorRamp2(c(-1.6, 0, 1.6), c("#2166AC", "#F7F7F7", "#B2182B")),
  top_annotation = ha_h, cluster_rows = TRUE, cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 9.5, fontface = "bold"),
  column_names_gp = gpar(fontsize = 9.8, fontface = "bold"), column_names_rot = 25,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.8),
  cell_fun = function(j, i, x, y, w, h, fill) {
    v <- hm_z[i, j]
    grid.text(sprintf("%.2f", v), x, y, gp = gpar(fontsize = 8.4, fontface = ifelse(abs(v)>0.8,"bold","plain"),
                                                  col = ifelse(abs(v)>1.05,"white","black")))
  }
), padding = unit(c(4, 6, 4, 4), "mm"))
dev.off()
