set.seed(1234)
suppressPackageStartupMessages({
  library(maftools); library(data.table); library(dplyr); library(limma)
})

out1 <- Sys.getenv("OUT_DIR", "results")
maf_in  <- "data/TCGA_COADREAD_PanCan2018.maf.gz"
maf_cln <- "data/TCGA_COADREAD_PanCan2018_clean.maf.gz"

raw_maf <- fread(maf_in)
std_vc <- c("Frame_Shift_Del","Frame_Shift_Ins","Splice_Site","Translation_Start_Site",
            "Nonsense_Mutation","Nonstop_Mutation","In_Frame_Del","In_Frame_Ins",
            "Missense_Mutation","Silent","3'UTR","5'UTR","3'Flank","5'Flank","IGR","Intron","RNA","Splice_Region")
raw_maf <- raw_maf[!is.na(Variant_Classification) & Variant_Classification %in% std_vc &
                   !is.na(Hugo_Symbol) & Hugo_Symbol != "" & !is.na(Tumor_Sample_Barcode)]
raw_maf[, Center := "TCGA"]
raw_maf[, NCBI_Build := "GRCh37"]
raw_maf[, Strand := "+"]
fwrite(raw_maf, maf_cln, sep = "\t")

ns_maf <- raw_maf[Variant_Classification != "Silent"]
all_samps <- unique(raw_maf$Tumor_Sample_Barcode)
apc_mut  <- unique(ns_maf[Hugo_Symbol == "APC"]$Tumor_Sample_Barcode)
tp53_mut <- unique(ns_maf[Hugo_Symbol == "TP53"]$Tumor_Sample_Barcode)
kras_mut <- unique(ns_maf[Hugo_Symbol == "KRAS"]$Tumor_Sample_Barcode)

clin_df <- data.frame(
  Tumor_Sample_Barcode = all_samps,
  P12 = substr(all_samps, 1, 12),
  APC  = ifelse(all_samps %in% apc_mut, "Mut", "WT"),
  TP53 = ifelse(all_samps %in% tp53_mut, "Mut", "WT"),
  KRAS = ifelse(all_samps %in% kras_mut, "Mut", "WT"),
  stringsAsFactors = FALSE
)
clin_df$CoMut_Group <- dplyr::case_when(
  clin_df$APC == "Mut" & clin_df$TP53 == "Mut" ~ "APC_TP53_DouMut",
  clin_df$APC == "Mut" & clin_df$TP53 == "WT"  ~ "APC_Only",
  clin_df$APC == "WT"  & clin_df$TP53 == "Mut" ~ "TP53_Only",
  TRUE ~ "Double_WT"
)
clin_df$DouMut_Binary <- ifelse(clin_df$CoMut_Group == "APC_TP53_DouMut", "Dou_Mut", "Others")

tcga_clin <- fread("data/TCGA_COAD_READ_Clinical_Matched.tsv")
tcga_clin$P12 <- substr(as.character(tcga_clin$bcr_patient_barcode), 1, 12)
clin_m <- merge(clin_df, tcga_clin[!duplicated(P12)], by = "P12", all.x = TRUE)
fwrite(clin_m, "data/TCGA_COADREAD_APC_TP53_CoMut_Clinical.tsv", sep = "\t")

laml <- read.maf(maf = maf_cln, clinicalData = clin_m, verbose = FALSE)
cat(sprintf("[OK maftools] Samples=%d | Variants=%d\n", nrow(getSampleSummary(laml)), nrow(laml@data)))

vc_cols <- c(
  Missense_Mutation = "#2B5C8F", Nonsense_Mutation = "#C83E3B",
  Frame_Shift_Del = "#E69F00", Frame_Shift_Ins = "#009E73",
  In_Frame_Del = "#9B59B6", In_Frame_Ins = "#F39C12",
  Splice_Site = "#16A085", Translation_Start_Site = "#7F8C8D",
  Multi_Hit = "#2C3E50"
)
grp_cols <- list(
  CoMut_Group = c(APC_TP53_DouMut="#B2182B", APC_Only="#EF8A62", TP53_Only="#67A9CF", Double_WT="#2166AC"),
  KRAS = c(Mut="#8E44AD", WT="#D5D8DC")
)

png(file.path(out1, "Fig1A_maftools_Oncoplot_APC_TP53_300dpi.png"), width = 11.2, height = 7.2, units = "in", res = 300, bg = "white")
oncoplot(
  maf = laml, top = 20, colors = vc_cols,
  clinicalFeatures = c("CoMut_Group", "KRAS"),
  sortByAnnotation = TRUE, annotationColor = grp_cols,
  annotationOrder = c("APC_TP53_DouMut", "APC_Only", "TP53_Only", "Double_WT"),
  showTitle = FALSE, fontSize = 0.78, legendFontSize = 1.0, annotationFontSize = 1.0,
  draw_titv = TRUE, bgCol = "#F4F6F7"
)
dev.off()

png(file.path(out1, "Fig1B1_maftools_Summary_300dpi.png"), width = 9.5, height = 6.2, units = "in", res = 300, bg = "white")
plotmafSummary(maf = laml, rmOutlier = TRUE, addStat = "median", dashboard = TRUE, titvRaw = FALSE, color = vc_cols)
dev.off()

png(file.path(out1, "Fig1B2_maftools_SomaticInteractions_300dpi.png"), width = 7.6, height = 7.2, units = "in", res = 300, bg = "white")
si <- somaticInteractions(maf = laml, top = 20, pvalue = c(0.05, 0.01), fontSize = 0.74, showCounts = FALSE)
dev.off()
fwrite(as.data.frame(si), file.path(out1, "Fig1B2_maftools_SomaticInteractions.tsv"), sep = "\t")

log_dt <- fread("data/TCGA_COADREAD_Full621_log2TPM.tsv")
genes <- log_dt[[1]]
mat <- as.matrix(log_dt[, -1, with = FALSE]); rownames(mat) <- genes
p12_expr <- substr(colnames(mat), 1, 12)
keep_u <- !duplicated(p12_expr)
mat <- mat[, keep_u, drop = FALSE]; colnames(mat) <- p12_expr[keep_u]

clin_u <- clin_m[!duplicated(P12)]
common_p <- intersect(colnames(mat), clin_u$P12)
mat_c <- mat[, common_p, drop = FALSE]
clin_c <- clin_u[match(common_p, clin_u$P12), ]
cat(sprintf("Matched TCGA samples: n = %d (Dou_Mut = %d, Others = %d)\n",
            length(common_p), sum(clin_c$DouMut_Binary=="Dou_Mut"), sum(clin_c$DouMut_Binary=="Others")))

grp <- factor(clin_c$DouMut_Binary, levels = c("Others", "Dou_Mut"))
design <- model.matrix(~ grp)
fit <- eBayes(lmFit(mat_c, design))
deg <- topTable(fit, coef = 2, number = Inf, sort.by = "t")
deg$Gene <- rownames(deg)
fwrite(deg, "data/TCGA_COADREAD_DouMut_limma_DEGs.tsv", sep = "\t")
saveRDS(list(log2TPM = mat_c, clinical = clin_c, deg = deg),
        "data/TCGA_COADREAD_DouMut_Matched_Bulk.rds")
cat(sprintf("limma DEGs (P < 0.05, |logFC| > 0.25): up = %d, down = %d\n",
            sum(deg$P.Value < 0.05 & deg$logFC > 0.25), sum(deg$P.Value < 0.05 & deg$logFC < -0.25)))
