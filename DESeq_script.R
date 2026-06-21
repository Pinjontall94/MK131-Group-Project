#setwd("/vol/mk131vm02b/Alignment/testset/kallisto/paired")
setwd(
 "~/Documents/notes/gene-expression/group-project/Alignment/testset/kallisto/paired"
)
{
  library(tximport)
  library(DESeq2)
  library(pheatmap)
  library(ggplot2)
  library(readr)
  library(apeglm)
}

samples <- c("H35_25","H35_26","H35_27","H35_28","H35_29","H35_30","H35_40","H35_41","H35_42","H35_46","H35_47","H35_48","L35_25","L35_26","L35_27","L35_28","L35_29","L35_30","L35_40","L35_41","L35_42","L35_46","L35_47","L35_48")

# read in all kallisto abundance files
files <- list.files(path=".", pattern="*.tsv", recursive=T, full.names=T)

# rename files
names(files) <- samples

# import with tximport
txi <- tximport(files,
                type = "kallisto",
                txOut = TRUE,
                dropInfReps = TRUE)

# define factors
meta <- data.frame(
    sample=colnames(txi$counts),
    genotype=factor(c(
        "Tiffany","Tiffany","Tiffany",
        "FAB238", "FAB238","FAB238",
        "Giza617","Giza617","Giza617",
        "Sakha4","Sakha4","Sakha4",
        "Tiffany","Tiffany","Tiffany",
        "FAB238", "FAB238", "FAB238",
        "Giza617","Giza617","Giza617",
        "Sakha4","Sakha4","Sakha4")),
    treatment=factor(c(
        "high","high","high",
        "high","high","high",
        "high","high","high",
        "high","high","high",
        "low","low","low",
        "low","low","low",
        "low","low","low",
        "low","low","low")))

# hand over data to DESeq2
# Lec5.Sld49
# „In this model, you assume no interaction, and you can output each genotype comparison separately”
dds.intrxn.none.naive <- DESeqDataSetFromTximport(
  txi,
  colData = meta,
  design = ~ genotype + treatment)

# „If you assume a genotype-treatment interaction, you have to change the model.”
# (note the * instead of a +)
dds.intrxn.naive <- DESeqDataSetFromTximport(
  txi,
  colData = meta,
  design = ~ genotype * treatment)

# run DESeq2
dds.intrxn.none <- DESeq(dds.intrxn.none.naive)
dds.intrxn <- DESeq(dds.intrxn.naive)

# Store results (view with `summary()`)
res.intrxn <- results(dds.intrxn)
res.intrxn.geno.Tiffany.Sakha4 <- results(dds.intrxn, 
                                          contrast=c("genotype","Tiffany","Sakha4"))
res.intrxn.none <- results(dds.intrxn.none)
res.intrxn.none.geno.Tiffany.Sakha4 <- results(dds.intrxn.none, 
                                          contrast=c("genotype","Tiffany","Sakha4"))

# Plot the data so far
pdf("test-intrxn-MA-plot.pdf", width = 8, height = 8)
plotMA(res.intrxn)
dev.off()

pdf("test-intrxn-none-MA-plot.pdf", width = 8, height = 8)
plotMA(res.intrxn.none)
dev.off()

# If you want to scale down LFC
resultsNames(dds.intrxn)
res.lfc.intrxn <- lfcShrink(dds.intrxn, coef = "treatment_low_vs_high", type = "apeglm")
res.lfc.intrxn.none <- lfcShrink(dds.intrxn.none, coef = "treatment_low_vs_high", type = "apeglm")


# Plot to see if anything changed
pdf("test-lfc-intrxn-MA-plot.pdf", width = 8, height = 8)
plotMA(res.lfc.intrxn)
dev.off()

pdf("test-lfc-intrxn-none-MA-plot.pdf", width = 8, height = 8)
plotMA(res.lfc.intrxn.none)
dev.off()

# Heatmap of top genes intrxn & no-intrxn
genHeatmap <- function(res, dds, pdfName) {
  r <- res[order(res$padj), ]
  r <- r[!is.na(r$padj), ]
  topGenes <- head(rownames(r), 50)
  mat <- counts(dds, normalized = TRUE)
  mat <- mat[topGenes, ]
  mat <- log2(mat + 1)
  pdf(pdfName, width = 8, height = 8)
  pheatmap(mat,
           scale = "row",
           clustering_distance_rows="euclidean",
           clustering_distance_columns="euclidean",
           clustering_method="complete")
  dev.off()
}

genHeatmap(res.intrxn, dds.intrxn, "test-intrxn-heatmap-top50.pdf")
genHeatmap(res.intrxn.none, dds.intrxn.none, "test-intrxn-none-heatmap-top50.pdf")

genVolcano <- function(res) {
  res_df <- as.data.frame(res)
  res_df <- res_df[!is.na(res_df$padj), ]
  res_df$significant <- res_df$padj < 0.05
  ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), colour = significant)) +
    geom_point(alpha=0.6, size=1.2) +
    scale_colour_manual(values = c("grey", "red")) +
    theme_minimal() +
    xlab("Log2 Fold Change") +
    ylab("-Log10 P-Value") +
    ggtitle("Volcano Plot")
}

pdf("test-intrxn-volcano.pdf", width = 8, height = 8)
genVolcano(res.intrxn)
dev.off()

pdf("test-intrxn-none-volcano.pdf", width = 8, height = 8)
genVolcano(res.intrxn.none)
dev.off()

# Sort by adjusted p-value (for convenience):
res.intrxn.ordered <- res.intrxn[order(res.intrxn$padj),]
# Filter for adjusted p-value
sig <- subset(res.intrxn.ordered, padj < 0.05)
# Output:
write.csv(as.data.frame(sig),
          file="kallisto_deseq2_significant_genes.csv")

res.intrxn.none.ordered <- res.intrxn.none[order(res.intrxn.none$padj),]
sig.intrxn.none <- subset(res.intrxn.none.ordered, padj < 0.05)
write.csv(as.data.frame(sig.intrxn.none),
          file="kallisto_deseq2_sig_genes_intrxn_none.csv")

#############################################################
# GO (Gene Ontology) Enrichment (after running eggnog-mapper)
#############################################################
BiocManager::install("topGO")
library(topGO)


GOEnrichment <- function(outFile, emapperExtr, kallistoSigGenes) {
  # Read in the total GO terms and match them to the topGO format
  geneID2GO<-readMappings(emapperExtr)
  geneNames <- names(geneID2GO)

  # Read in your list of interesting genes and match them to the topGO format
  deg_list <- read.csv(kallistoSigGenes)
  deg <- c(deg_list$X)

  geneList <- factor(as.integer(geneNames %in% deg))
  names(geneList) <- geneNames

  # Construct topGO object for a selected category
  GOdata <- new("topGOdata",
    ontology = "BP",
    allGenes = geneList,
    annot = annFUN.gene2GO,
    gene2GO = geneID2GO)
 
  # Test the significance of enrichment for each GO term
  result.elim <- runTest(GOdata, algorithm = "elim", statistic = "Fisher")

  # Summarize data in tabular format and output
  tab <- GenTable(GOdata, elimFisher = result.elim, orderBy = "elimFisher", topNodes = 20)
  write.table(tab, file = outFile, sep = "\t", quote = FALSE, row.names = FALSE)
}

GOEnrichment("topGO_results_test_BP.txt", 
             "Annotation/output/V.faba.Tiffany.v1.emapper.GO_extracted.csv",
             "Alignment/testset/kallisto/kallisto_deseq2_significant_genes.csv")

GOEnrichment("topGO_results_test_BP_no_intrxn.txt", 
             "Annotation/output/V.faba.Tiffany.v1.emapper.GO_extracted.csv",
             "Alignment/testset/kallisto/kallisto_deseq2_sig_genes_intrxn_none.csv")


####################################
# Prep for WGCNA and export to local
####################################

# Summarize the TPM files (example for kallisto, adapt if you used a different mapper)
install.packages("data.table")
library(data.table)

# Define paths
abund_files <- list.files(
  "/vol/mk131vm02b/Alignment/testset/kallisto/paired",
  pattern = "abundance\\.tsv$",
  full.names = TRUE,
  recursive = TRUE)

# Extract sample names
sample_names <- basename(dirname(abund_files))

# Extract each file into an object, keep the cols (rename if necessary), and rename ID with sample name
dt_list <- mapply(
  FUN = function(file, name) {
    dt <- fread(file, select = c("target_id", "tpm"))
    setnames(dt, "tpm", paste0(name, "_tpm"))
    return(dt)
  },
  file = abund_files,
  name = sample_names,
  SIMPLIFY = FALSE)

# Merge all objects
merged <- Reduce(function(x, y) merge(x, y, by = "target_id", all = TRUE), 
  dt_list)

# Output
fwrite(merged, "kallisto_TPM.txt", quote = FALSE, sep = "\t")