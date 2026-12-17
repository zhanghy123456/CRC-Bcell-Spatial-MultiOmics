set.seed(1234)
suppressPackageStartupMessages({
  library(SingleCellExperiment); library(Seurat); library(Matrix); library(data.table)
  library(dplyr); library(tidyr); library(tibble); library(purrr); library(stringr); library(reshape2)
  library(ggplot2); library(ggrepel); library(patchwork); library(ComplexHeatmap); library(circlize); library(grid)
  library(clusterProfiler); library(org.Hs.eg.db); library(scales); library(CellChat)
})
future::plan("sequential")

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out3 <- file.path(ROOT, "Fig3_TAAB_IgG_Function_CellChat")
source("config/palette.R")

scb <- readRDS("data/CRC_BPlasma_24k_Harmony.rds")
try({ if (inherits(scb[["RNA"]], "Assay5")) scb <- JoinLayers(scb) }, silent = TRUE)
b_keep <- c("Naive B","Memory B","GC B","TAAB (Activated B)","Plasmablast","IgA+ Plasma","IgG+ Plasma")
scb <- scb[, scb$B_Subtype %in% b_keep]
scb$B_Subtype <- factor(scb$B_Subtype, levels = b_keep)
Idents(scb) <- "B_Subtype"
pal_b7 <- PAL_B8[b_keep]

idx_m <- unlist(lapply(split(seq_len(ncol(scb)), scb$B_Subtype), function(ix) sample(ix, min(length(ix), 800))))
scb_m <- scb[, idx_m]
markers_b <- FindAllMarkers(scb_m, only.pos = FALSE, min.pct = 0.12, logfc.threshold = 0.25, verbose = FALSE)
fwrite(markers_b, file.path(out3, "BPlasma_7Subtypes_Markers.tsv"), sep = "\t")

sv_dir <- find_cb("43_scRNAtoolVis*")
if (requireNamespace("scRNAtoolVis", quietly = TRUE)) {
  fn_jj <- scRNAtoolVis::jjVolcano
} else {
  source(file.path(sv_dir, "R", "jjVolcano.R"))
  fn_jj <- jjVolcano
}
p_vol <- fn_jj(diffData = markers_b, topGeneN = 5, tile.col = unname(pal_b7),
               aesCol = c("#2166AC", "#B2182B"), size = 2.8, fontface = "italic",
               legend.position = c(0.90, 0.92)) +
         theme(axis.text = element_text(size = 10, face = "bold"),
               axis.title = element_text(size = 11, face = "bold"))
ggsave(file.path(out3, "Panel_B_scRNAtoolVis_BPlasma_jjVolcano.png"), p_vol, width = 12.6, height = 5.4, dpi = 300, bg = "white")
cat("  [OK] Panel B (#43 scRNAtoolVis)\n")

cg_dir <- find_cb("44_ClusterGVis*")
for (fn in c("utils.R", "prepareDataFromscRNA.R", "3.enrichCluster.R", "4.visCluster.R")) {
  fp <- file.path(cg_dir, "R", fn)
  if (file.exists(fp)) source(fp)
}
mk_pos <- markers_b |> dplyr::filter(avg_log2FC > 0.4, p_val_adj < 0.01) |>
  dplyr::group_by(cluster) |> dplyr::slice_max(order_by = avg_log2FC, n = 35) |> dplyr::ungroup()
st_data <- prepareDataFromscRNA(object = scb_m, diffData = mk_pos, showAverage = TRUE)
enrich_bp <- enrichCluster(object = st_data, OrgDb = org.Hs.eg.db, type = "BP",
                           organism = "hsa", pvalueCutoff = 0.05, topn = 4, seed = 1234)
mark_g <- intersect(c("TCL1A","IGHD","CD27","AIM2","BCL6","RGS13","CD69","CD83","BCL2A1","DUSP2",
                      "COTL1","NR4A2","TNF","LTB","MKI67","TOP2A","IGHA1","JCHAIN","IGHG1","IGHG3","XBP1","MZB1"),
                    st_data$wide.res$gene)

vc_args <- list(
  object = st_data, plot.type = "both", column_names_rot = 35, show_row_dend = FALSE,
  markGenes = mark_g, markGenes.side = "left", annoTerm.data = enrich_bp,
  line.side = "left", cluster.order = seq_along(b_keep),
  go.col = rep(unname(pal_b7), each = 4)[seq_len(nrow(enrich_bp))],
  sample.col = unname(pal_b7), go.size = 9.0
)
vc_args <- vc_args[names(vc_args) %in% names(formals(visCluster))]
png(file.path(out3, "Panel_A_ClusterGVis_BPlasma_TrendHeatmapGO.png"), width = 13.6, height = 7.4, units = "in", res = 300, bg = "white")
do.call(visCluster, vc_args)
dev.off()
cat("  [OK] Panel A (#44 ClusterGVis)\n")

sc48 <- readRDS(file.path(ROOT, "01_data/CRC_APC_CSMD1_MultiSite_48k.rds"))
try({ if (inherits(sc48[["RNA"]], "Assay5")) sc48 <- JoinLayers(sc48) }, silent = TRUE)

ct <- as.character(sc48$atlas_cell_type_coarse)
cf <- as.character(sc48$atlas_cell_type_fine)
sc48$CC_Group <- dplyr::case_when(
  cf == "B cell activated" ~ "TAAB",
  cf == "Plasma IgG"       ~ "IgG_Plasma",
  cf == "Plasma IgA"       ~ "IgA_Plasma",
  ct == "B cell"           ~ "Other_B",
  ct == "Cancer cell"      ~ "Malignant",
  ct %in% c("T cell","NK cell","ILC") ~ "T_NK",
  ct %in% c("Myeloid cell","Granulocyte") ~ "Myeloid",
  ct %in% c("Stromal cell","Schwann cell") ~ "Stromal",
  TRUE ~ "Drop"
)
cc_lvls <- c("TAAB","IgG_Plasma","IgA_Plasma","Other_B","Malignant","T_NK","Myeloid","Stromal")
pal_cc  <- c(TAAB="#D73027", IgG_Plasma="#984EA3", IgA_Plasma="#377EB8", Other_B="#80B1D3",
             Malignant="#C83E3B", T_NK="#E6AB02", Myeloid="#1B9E77", Stromal="#A6D854")

run_one_cellchat <- function(seu_sub, max_per_grp = 1100) {
  seu_sub <- seu_sub[, seu_sub$CC_Group %in% cc_lvls]
  tb <- table(seu_sub$CC_Group)
  ok_g <- names(tb)[tb >= 15]
  seu_sub <- seu_sub[, seu_sub$CC_Group %in% ok_g]
  idx <- unlist(lapply(split(seq_len(ncol(seu_sub)), seu_sub$CC_Group), function(ix) sample(ix, min(length(ix), max_per_grp))))
  seu_sub <- seu_sub[, idx]
  dm <- GetAssayData(seu_sub, assay = "RNA", layer = "data")
  md <- data.frame(labels = factor(seu_sub$CC_Group, levels = intersect(cc_lvls, ok_g)), row.names = colnames(seu_sub))
  cc_o <- createCellChat(object = dm, meta = md, group.by = "labels")
  cc_o@DB <- CellChatDB.human
  cc_o <- subsetData(cc_o)
  cc_o <- identifyOverExpressedGenes(cc_o)
  cc_o <- identifyOverExpressedInteractions(cc_o)
  cc_o <- computeCommunProb(cc_o, type = "triMean", raw.use = TRUE, population.size = TRUE)
  cc_o <- filterCommunication(cc_o, min.cells = 10)
  cc_o <- computeCommunProbPathway(cc_o)
  cc_o <- aggregateNet(cc_o)
  cc_o <- netAnalysis_computeCentrality(cc_o, slot.name = "netP")
  cc_o
}

cc_all <- run_one_cellchat(sc48[, sc48$Site4 %in% c("Primary_CRC","LN_Met","Liver_Met")], max_per_grp = 1100)
saveRDS(cc_all, file.path(out3, "CellChat_CRC_AllTumor_TME.rds"))
cat("  [CellChat AllTumor Pathways]:", paste(head(cc_all@netP$pathways, 30), collapse=", "), "\n")

cc_ln <- run_one_cellchat(sc48[, sc48$Site4 == "LN_Met"], max_per_grp = 900)
cc_lm <- run_one_cellchat(sc48[, sc48$Site4 == "Liver_Met"], max_per_grp = 900)
saveRDS(cc_ln, file.path(out3, "CellChat_CRC_LN_Met.rds"))
saveRDS(cc_lm, file.path(out3, "CellChat_CRC_Liver_Met.rds"))
cat("  [LN_Met Pathways]:", paste(head(cc_ln@netP$pathways, 18), collapse=", "), "\n")
cat("  [LM_Met Pathways]:", paste(head(cc_lm@netP$pathways, 18), collapse=", "), "\n")

png(file.path(out3, "Panel_C_CellChat_Interaction_Networks.png"), width = 10.6, height = 5.2, units = "in", res = 300, bg = "white")
par(mfrow = c(1, 2), xpd = TRUE, mar = c(0.5, 0.5, 2.0, 0.5))
gs <- as.numeric(table(cc_all@idents))
netVisual_circle(cc_all@net$count, vertex.weight = gs, weight.scale = TRUE, label.edge = FALSE,
                 color.use = pal_cc[levels(cc_all@idents)], title.name = "Number of Interactions", vertex.label.cex = 0.95)
netVisual_circle(cc_all@net$weight, vertex.weight = gs, weight.scale = TRUE, label.edge = FALSE,
                 color.use = pal_cc[levels(cc_all@idents)], title.name = "Interaction Strength", vertex.label.cex = 0.95)
dev.off()

ht_out <- netAnalysis_signalingRole_heatmap(cc_all, pattern = "outgoing", color.use = pal_cc[levels(cc_all@idents)],
                                            width = 6.2, height = 9.2, font.size = 8.2, title = "Outgoing Signaling")
ht_in  <- netAnalysis_signalingRole_heatmap(cc_all, pattern = "incoming", color.use = pal_cc[levels(cc_all@idents)],
                                            width = 6.2, height = 9.2, font.size = 8.2, title = "Incoming Signaling")
png(file.path(out3, "Panel_D_CellChat_SignalingRole_Heatmaps.png"), width = 10.4, height = 6.6, units = "in", res = 300, bg = "white")
draw(ht_out + ht_in, ht_gap = unit(0.6, "cm"))
dev.off()

p_bub <- netVisual_bubble(cc_all, sources.use = c("TAAB", "IgG_Plasma", "Myeloid"),
                          targets.use = c("Malignant", "T_NK", "Myeloid", "TAAB", "IgG_Plasma"),
                          remove.isolate = TRUE, font.size = 9.2) +
         scale_color_gradientn(colors = c("#2166AC","#92C5DE","#F7F7F7","#F4A582","#B2182B")) +
         theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 8.4, face = "bold"),
               axis.text.y = element_text(size = 8.2, face = "italic"))
ggsave(file.path(out3, "Panel_E_CellChat_TAAB_IgG_Complement_Bubble.png"), p_bub, width = 9.2, height = 6.8, dpi = 300, bg = "white")

df_cc <- subsetCommunication(cc_all) |>
  dplyr::filter(source %in% c("TAAB", "IgG_Plasma", "Myeloid", "T_NK"),
                target %in% c("Malignant", "T_NK", "Myeloid", "TAAB", "Stromal")) |>
  dplyr::mutate(
    ligand_g   = trimws(sub(" - .*$", "", interaction_name_2)),
    receptor_g = gsub("[\\(\\)]", "", trimws(sub("^.* - ", "", interaction_name_2))),
    from_node  = paste0(source, ":", ligand_g),
    to_node    = paste0(target, ":", receptor_g)
  ) |>
  dplyr::group_by(source, target, pathway_name, from_node, to_node) |>
  dplyr::summarise(w = sum(prob), .groups = "drop") |>
  dplyr::group_by(source) |> dplyr::slice_max(order_by = w, n = 7) |> dplyr::ungroup()
fwrite(df_cc, file.path(out3, "Panel_F_Efremova_Chord_Edges.tsv"), sep = "\t")

png(file.path(out3, "Panel_F_Efremova_TAAB_IgG_CausalChord.png"), width = 7.8, height = 7.4, units = "in", res = 300, bg = "white")
circos.clear()
circos.par(start.degree = 90, gap.degree = 2.2, track.margin = c(-0.02, 0.02))
all_nodes <- unique(c(df_cc$from_node, df_cc$to_node))
node_grp  <- sub(":.*$", "", all_nodes)
grid_col  <- setNames(pal_cc[node_grp], all_nodes); grid_col[is.na(grid_col)] <- "#7F8C8D"
chordDiagram(df_cc[, c("from_node", "to_node", "w")], grid.col = grid_col,
             transparency = 0.22, directional = 1, direction.type = c("diffHeight", "arrows"),
             link.arr.type = "big.arrow", annotationTrack = "grid",
             preAllocateTracks = list(track.height = 0.24))
circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
  sn <- get.cell.meta.data("sector.index")
  lbl <- sub("^[^:]+:", "", sn)
  circos.text(CELL_META$xcenter, CELL_META$ylim[1] + 0.1, lbl, facing = "clockwise",
              niceFacing = TRUE, adj = c(0, 0.5), cex = 0.72, font = 3)
}, bg.border = NA)
legend("topright", legend = names(pal_cc), fill = pal_cc, bty = "n", cex = 0.82, title = "Compartment", title.font = 2)
circos.clear()
dev.off()
