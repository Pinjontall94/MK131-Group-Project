# WGCNA for MK131 Group Project
setwd("~/Documents/notes/gene-expression/group-project")

library(topGO)
library(WGCNA)

# Read in gene expression matrix (gem): [file in]
gem <- read.csv("kallisto_TPM.txt", sep = "\t")

# Check if everything looks good
dim(gem)
names(gem)

# Rename the columns for convienence:
names(gem) <- c(
  "ID",
  "Tiffany_L_1",
  "Tiffany_L_2",
  "Tiffany_L_3",
  "FAB238_L_1",
  "FAB238_L_2",
  "FAB238_L_3",
  "Giza617_L_1",
  "Giza617_L_2",
  "Giza617_L_3",
  "Sakha4_L_1",
  "Sakha4_L_2",
  "Sakha4_L_3",
  "Tiffany_H_1",
  "Tiffany_H_2",
  "Tiffany_H_3",
  "FAB238_H_1",
  "FAB238_H_2",
  "FAB238_H_3",
  "Giza617_H_1",
  "Giza617_H_2",
  "Giza617_H_3",
  "Sakha4_H_1",
  "Sakha4_H_2",
  "Sakha4_H_3"
)

# The gene expression matrix needs to be a transposition of what it is now
# (minus the name column):
datExpr0 = as.data.frame(t(gem[2:25]))

# We need the gene names not as column, but as name:
names(datExpr0) <- gem$ID
rownames(datExpr0) <- names(gem[2:25])

# Sanity check:
str(datExpr0)


##################################
# Noise Filtering [extract?]
##################################

# Many genes have generally a very low expression and therefore quite noisy. To exclude
# their impact, we filter the matrix against mean TPM higher than 2.

geneMeans <- colMeans(datExpr0)
thrMean <- 2 # you can change this threshold if you want [extract?]

genesPass <- geneMeans >= thrMean
datExpr1 <- datExpr0[, genesPass]

# Display genes before and after filtering:
cat("Genes before:", ncol(datExpr0), "\n")
cat("Genes after filtering:", sum(genesPass), "\n")

# WGCNA needs complete data sets. Some genes may have missing values and
# therefore need to be excluded:
gsg <- goodSamplesGenes(datExpr1, verbose = 3)
gsg$allOK


#################################
# Check for outliers
#################################

# We use the package hclust to cluster the samples based on their expression
# profiles:
sampleTree <- hclust(dist(datExpr1), method = "average")


# and plot it:
sizeGrWindow(24, 9)
tiff(
  file = "sampleTree_kallisto.tiff",
  res = 300,
  units = "in",
  width = 24,
  height = 9
)
par(cex = 1.5)
par(mar = c(2, 4, 2, 2))
plot(
  sampleTree,
  main = "Sample clustering to detect outliers",
  sub = "",
  xlab = "",
  cex.lab = 1.5,
  cex.axis = 1.5,
  cex.main = 2
)
dev.off()

# In some cases, you might want to exclude samples. In that case, change the
# cutHeight parameter (look at plot) and check how many samples fall in cluster 0: [extract?]
clust <- cutreeStatic(sampleTree, cutHeight = 100000, minSize = 10)
table(clust)
# cluster 0 contains the outliers, so if you continue with the others, you are safe:
keepSamples <- (clust > 0)
datExpr <- datExpr1[keepSamples, ]
nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)


###################################
# Read phenotypic data
###################################

# Please download the phenotypic data from StudIP and place them where
# you need them.
traitData <- read.csv("mk131_phenotypes.txt", sep = "\t")

# Remove columns that hold information we do not need:
allTraits <- traitData[, 5:15]

# Sanity check:
dim(allTraits)
names(allTraits)

# To allow further process, both data sets need to match, that is, the sample
# names need to be identical and connected:
gemSamples <- rownames(datExpr)
traitRows <- match(gemSamples, allTraits$plantID)
head(traitRows)
str(traitRows)
datTraits = allTraits[traitRows, -1]
rownames(datTraits) = allTraits[traitRows, 1]
collectGarbage()

##################################
# Choose a soft thresholding power [extract?]
##################################

# Define the range of powers to check
powers <- c(1:15)
# Call the network topology analysis function (takes a moment depending on
# the number of genes)
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)


############################################
# Cluster genes into modules (adjust these!) [extract?]
############################################

# The net function is used to cluster all genes according to their gene
# expression pattern:
net <- blockwiseModules(
  datExpr,
  power = 9,
  TOMType = "unsigned",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = TRUE,
  saveTOMFileBase = "gemTOM",
  verbose = 3
)

##########################
# Check clusters [file out]
##########################

# Convert labels to colors for plotting
mergedColors <- labels2colors(net$colors)

# alias for mergedColors for compat
moduleColors <- mergedColors
# Plot the dendrogram and the module colors underneath
sizeGrWindow(12, 9)
tiff(
  file = "gemClustering_module_colors_kallisto_cutoff_TPM_2.tiff",
  res = 300,
  units = "in",
  width = 24,
  height = 9
)
plotDendroAndColors(
  net$dendrograms[[1]],
  moduleColors[net$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05
)
dev.off()


##############################
# Expression-Trait Correlation [file out]
##############################

# Extract module eigengenes:
MEs <- net$MEs
# Correlate eigengenes with traits (datTraits?):
moduleTraitCor <- cor(MEs, datTraits, use = "p")
# Display correlation matrix as heatmap:
png(file.path("WGCNA", "module_trait_heatmap.png"), 1000, 800)
labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(datTraits),
  yLabels = colnames(MEs),
  colors = blueWhiteRed(50),
  textMatrix = signif(moduleTraitCor, 2),
  main = "Module-trait relationships"
)
dev.off()

# Define numbers of genes and samples:
nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)
# Recalculate MEs with color labels (orig: moduleColors, now: moduleColors, correct?):
MEs0 <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)
# Calculate correlations and p-values:
moduleTraitCor <- cor(MEs, datTraits, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)


#####################################
# Prep the WGCNA Display
#####################################

# To display significance levels with stars, define
stars <- ifelse(moduleTraitPvalue < 0.001,
                "***",
                ifelse(
                  moduleTraitPvalue < 0.01,
                  "**",
                  ifelse(moduleTraitPvalue < 0.05, "*", "")
                ))
textMatrix <- paste0(signif(moduleTraitCor, 2), "\t", stars)

png(file.path("WGCNA", "module_trait_heatmap.png"), 1000, 800)
par(mar = c(6, 10, 3, 3))
labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = names(datTraits),
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 1.2,
  zlim = c(-1, 1),
  main = paste("Module-trait relationships")
)
dev.off()

############################################
# Extract Signif. Assoc. Modules
############################################

# Seed Weight (as a target trait to investigate) is just one option here,
#  so change to something else if you want, along with a different
#  significance level if desired (0.05 here) [extract?]
seed_weight_sig <- row.names(subset(moduleTraitPvalue, (moduleTraitPvalue[, 5] <
                                                          0.05) == TRUE))
plant_height_sig <- row.names(subset(moduleTraitPvalue, (moduleTraitPvalue[, 6] <
                                                          0.05) == TRUE))
ccm_sig <- row.names(subset(moduleTraitPvalue, (moduleTraitPvalue[, 9] <
                                                          0.05) == TRUE))
hundred_seed_sig <- row.names(subset(moduleTraitPvalue, (moduleTraitPvalue[, 4] <
                                                           0.05) == TRUE))
pod_size_sig <- row.names(subset(moduleTraitPvalue, (moduleTraitPvalue[, 2] <
                                                           0.05) == TRUE))
mda_sig <- row.names(subset(moduleTraitPvalue, (moduleTraitPvalue[, 10] <
                                                          0.05) == TRUE))

seed_weight_sig
ccm_sig

# Extract all genes from a specific module
magenta <- data.frame(names(datExpr)[moduleColors == "magenta"], "magenta")
names(magenta) <- c("gene", "module")
write.csv(magenta,
          file = "all_magenta.csv",
          row.names = F,
          quote = F)


#######################################
# Module Membership Analysis 
#######################################

# Define variable (yield in this case, for seed weight):
YIE <- as.data.frame(datTraits$seed_weight)
names(YIE) <- "YIE"

# Get names (colors) of the modules:
modNames <- substring(names(MEs), 3)
# Calculate module membership for each gene:
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))

MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))

names(geneModuleMembership) <- paste("MM", modNames, sep = "")
names(MMPvalue) <- paste("p.MM", modNames, sep = "")


# Calculate each gene‘s significance for the specific chosen trait:
geneTraitSignificance <- as.data.frame(cor(datExpr, YIE, use = "p"))
GSPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) = paste("GS.", names(YIE), sep = "")
names(GSPvalue) = paste("p.GS.", names(YIE), sep = "")

# Select a module of interest:
module <- "magenta"
column <- match(module, modNames)

moduleGenes <- moduleColors == module



# Plot the module's genes
sizeGrWindow(7, 7)

par(mfrow = c(1, 1))

verboseScatterplot(
  abs(geneModuleMembership[moduleGenes, column]),
  abs(geneTraitSignificance[moduleGenes, 1]),
  xlab = paste("Module Membership in", module, "module"),
  ylab = "Gene significance for Seed Yield",
  main = paste("Module membership vs. gene significance\n"),
  cex.main = 1.2,
  cex.lab = 1.2,
  cex.axis = 1.2,
  col = module
)

# Select a threshold [extract?]
abline(h = 0.2, lty = 2)
abline(v = 0.8, lty = 2)


# Select genes surpassing a certain trait correlation in a given module:
sig_mem <- data.frame(geneModuleMembership, geneTraitSignificance, moduleColors)

YIE_sig_magenta <- subset(sig_mem,
                          abs(sig_mem$GS.YIE) > 0.3 & sig_mem$moduleColors == "magenta")
write.csv(
  YIE_sig_magenta,
  file = "selected_seed_yield_magenta.csv",
  row.names = F,
  quote = F
)



#########################################
# Gene Ontology (for WGCNA, not DESeq!)
#########################################

# Read in the total GO terms and match them to the topGO format:
geneID2GO <- readMappings("Annotation/V.faba.Tiffany.v1.emapper.GO_extracted.csv")
geneNames <- names(geneID2GO)


# Read in your list of interesting genes and match them to the topGO format:
deg_list <- read.csv("all_magenta.csv") 
# alternative: deg_list<-read.csv(„selected_seed_yield_magenta.csv")
deg <- c(deg_list$gene)
geneList <- factor(as.integer(geneNames %in% deg))
names(geneList) <- geneNames

###########################################
# Compare DEG List to Background Genes
###########################################

# Construct topGO object for a selected category:
GOdata <- new("topGOdata",
              ontology = "BP",
              allGenes = geneList,
              annot = annFUN.gene2GO,
              gene2GO = geneID2GO)
# Test the significance of enrichment for each GO term:
result.elim <- runTest(GOdata, algorithm = "elim", statistic = "Fisher")
# Summarize data in tabular format and output:
tab <- GenTable(GOdata, elimFisher = result.elim, orderBy = "elimFisher", topNodes = 20)
write.table(tab, file = "topGO_results_all_magenta_seed_yield_BP.txt", sep = "\t", quote = FALSE, row.names = FALSE)


############################################
# Look at the annotation
############################################

# Read in the annotation from eggNOG and merge with respective module:
annotation<-read.csv("Annotation/Vfaba.Tiffany.v1.emapper.annotations", sep="\t", header=F, skip=5)
annotation_reduced<-as.data.frame(annotation[,1], annotation[,8])
selected_magenta_annotated<-merge(deg_list, annotation_reduced, by.x="gene", by.y="gene", all=F)
magenta_reduced<-data.frame(selected_magenta_annotated$X, selected_magenta_annotated$MEmagenta,
                          selected_magenta_annotated$GS.YIE, selected_magenta_annotated$description)
names(magenta_reduced)<-c("gene", "membership","significance","description")


# Read in TPM matrix again, rename and merge with annotated module genes:
tpm<-read.table(file="kallisto_TPM.txt", header=T)
names(tpm)<-
  c("ID","Tiffany_L_1","Tiffany_L_2","Tiffany_L_3","FAB238_L_1","FAB238_L_2","FAB238_L_3",
    "Giza617_L_1","Giza617_L_2","Giza617_L_3","Sakha4_L_1","Sakha4_L_2","Sakha4_L_3",
    "Tiffany_H_1","Tiffany_H_2","Tiffany_H_3","FAB238_H_1","FAB238_H_2","FAB238_H_3",
    "Giza617_H_1","Giza617_H_2","Giza617_H_3","Sakha4_H_1","Sakha4_H_2","Sakha4_H_3")
magenta_tpm_annotated<-merge(magenta_reduced,tpm, by.x="gene", by.y="ID", all=F)


# Final Heatmap for gene expression:
library(pheatmap)
tpm_heatmap<-
  pheatmap(magenta_tpm_annotated[,5:28], scale="row")
tpm_heatmap