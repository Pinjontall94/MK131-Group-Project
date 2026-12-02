library(tximport)
library(DESeq2)
library(pheatmap)
library(ggplot2)
library(readr)
library(apeglm)

samples <- c("H35_25","H35_26","H35_27",
             "H35_28","H35_29","H35_30",
             "H35_40","H35_41","H35_42",
             "H35_46","H35_47","H35_48",
             "L35_25","L35_26","L35_27",
             "L35_28","L35_29","L35_30",
             "L35_40","L35_41","L35_42",
             "L35_46","L35_47","L35_48")

# read in all kallisto abundance files
files <- list.files(path="Alignment/testset/kallisto/paired/", pattern="*.tsv", recursive=T, full.names=T)

# rename files
names(files) <- samples

gff <- read.delim(
  "Reference/Vfaba.Tiffany.v1.gff3",
  comment.char="#",
  header=FALSE,
  sep="\t",
  stringsAsFactors=FALSE
)

colnames(gff) <- c("seqid","source","type","start","end","score","strand","phase","attributes")

transcripts <- gff[gff$type == "mRNA", ]

transcript_id <- sub(".*ID=([^;]+).*", "\\1", transcripts$attributes)
gene_id <- sub(".*Parent=([^;]+).*", "\\1", transcripts$attributes)

tx2gene <- data.frame(
  TXNAME = transcript_id,
  GENEID = gene_id,
  stringsAsFactors=FALSE
)

# import with tximport
txi <- tximport(files,
                type = "kallisto",
                tx2gene = tx2gene,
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
dds.naive <- DESeqDataSetFromTximport(
  txi,
  colData = meta,
  design = ~ genotype + treatment)

# run DESeq2
dds <- DESeq(dds.naive)

# Store results (view with `summary()`)
res <- results(dds)
res.geno.Tiffany.Sakha4 <- results(dds, contrast=c("genotype","Tiffany","Sakha4"))

# Plot the data so far
pdf("test-MA-plot.pdf", width = 8, height = 8)
plotMA(res)
dev.off()

# If you want to scale down LFC
resultsNames(dds)
res.lfc <- lfcShrink(dds, coef = "treatment_low_vs_high", type = "apeglm")


# Plot to see if anything changed
pdf("test-lfc-MA-plot.pdf", width = 8, height = 8)
plotMA(res.lfc)
dev.off()

# Heatmap of top genes
genHeatmap <- function(res) {
  res.ordered <- res[order(res$padj), ]
  res.ordered <- res.ordered[!is.na(res.ordered$padj), ]

  topGenes <- head(rownames(res.ordered), 50)
  mat <- counts(dds, normalized = TRUE)
  mat <- mat[topGenes, ]
  mat <- log2(mat + 1)

  pheatmap(mat,
           scale = "row",
           clustering_distance_rows="euclidean",
           clustering_distance_columns="euclidean",
           clustering_method="complete")
}

pdf("test-heatmap-top50.pdf", width = 8, height = 8)
genHeatmap(res)
dev.off()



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

pdf("test-volcano.pdf", width = 8, height = 8)
genVolcano(res)
dev.off()


# Sort by adjusted p-value (for convenience):
res.ordered <- res[order(res$padj),]
# Filter for adjusted p-value
sig <- subset(res.ordered, padj < 0.05)
# Output:
write.csv(as.data.frame(sig),
          file="kallisto_deseq2_sig_genes.csv")