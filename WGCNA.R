# WGCNA for MK131 Group Project
setwd("~/Documents/notes/gene-expression/group-project")

# Read in gene expression matrix (gem):
gem <- read.csv("kallisto_TPM.txt", sep="\t")

# Check if everything looks good
dim(gem)
names(gem)

# Rename the columns for convience:
names(gem)<-c("ID","Tiffany_L_1","Tiffany_L_2","Tiffany_L_3","FAB238_L_1","FAB238_L_2","FAB238_L_3",
              "Giza617_L_1","Giza617_L_2","Giza617_L_3","Sakha4_L_1","Sakha4_L_2","Sakha4_L_3",
              "Tiffany_H_1","Tiffany_H_2","Tiffany_H_3","FAB238_H_1","FAB238_H_2","FAB238_H_3",
              "Giza617_H_1","Giza617_H_2","Giza617_H_3","Sakha4_H_1","Sakha4_H_2","Sakha4_H_3")

# The gene expression matrix needs to be a transposition of what it is now 
# (minus the name column):
datExpr0 = as.data.frame(t(gem[2:25]))

# We need the gene names not as column, but as name:
names(datExpr0) <- gem$ID
rownames(datExpr0) <- names(gem[2:25])

# Sanity check:
str(datExpr0)


##################################
# Noise Filtering
##################################

# Many genes have generally a very low expression and therefore quite noisy. To exclude
# their impact, we filter the matrix against mean TPM higher than 2.

geneMeans <- colMeans(datExpr0)
thrMean <- 2 # you can change this threshold if you want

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
sampleTree <- hclust(dist(datExpr1), method = "average");

# and plot it:
sizeGrWindow(24,9)
tiff(file = "sampleTree_kallisto.tiff", res=300, units="in", width = 24, height = 9)
par(cex = 1.5)
par(mar = c(2,4,2,2))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="",
     cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
dev.off()

# In some cases, you might want to exclude samples. In that case, change the
# cutHeight parameter (look at plot) and check how many samples fall in cluster 0:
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
traitData <- read.csv("mk131_phenotypes.txt", sep="\t")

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
# Choose a soft thresholding power
##################################

# Define the range of powers to check
powers <- c(1:15)
# Call the network topology analysis function (takes a moment depending on
# the number of genes)
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)


############################################
# Cluster genes into modules (adjust these!)
############################################

# The net function is used to cluster all genes according to their gene
# expression pattern:
net <- blockwiseModules(datExpr, power = 9,
                        TOMType = "unsigned", minModuleSize = 30,
                        reassignThreshold = 0, mergeCutHeight = 0.25,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        saveTOMs = TRUE,
                        saveTOMFileBase = "gemTOM",
                        verbose = 3)

##########################
# Check clusters
##########################

# Convert labels to colors for plotting
mergedColors <- labels2colors(net$colors)
# Plot the dendrogram and the module colors underneath
sizeGrWindow(12, 9)
tiff(file = "gemClustering_module_colors_kallisto_cutoff_TPM_2.tiff", res=300,
     units="in", width = 24, height =9)
plotDendroAndColors(net$dendrograms[[1]], 
                    mergedColors[net$blockGenes[[1]]],
                    "Module colors", 
                    dendroLabels = FALSE, 
                    hang = 0.03, 
                    addGuide = TRUE, 
                    guideHang = 0.05)
dev.off()


##############################
# Expression-Trait Correlation
##############################

# Extract module eigengenes:
MEs <- net$Mes
# Correlate eigengenes with traits:
moduleTraitCor <- cor(MEs, traits, use = "p")
# Display correlation matrix as heatmap:
png(file.path(outdir, "module_trait_heatmap.png"), 1000, 800)
labeledHeatmap( Matrix = moduleTraitCor,
                xLabels = colnames(traits), yLabels = colnames(MEs),
                colors = blueWhiteRed(50), textMatrix = signif(moduleTraitCor, 2),
                main = "Module-trait relationships")
dev.off()

# Define numbers of genes and samples:
nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)
# Recalculate MEs with color labels:
MEs0 <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)
# Calculate correlations and p-values:
moduleTraitCor <- cor(MEs, datTraits, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)


#####################################
# Prep the WGCNA Display
#####################################

# To display significance levels with stars, define
stars <- ifelse(moduleTraitPvalue < 0.001, "***",
                ifelse(moduleTraitPvalue < 0.01, "**",
                       ifelse(moduleTraitPvalue < 0.05, "*", "")))
textMatrix <- paste0(signif(moduleTraitCor, 2), "\t", stars)

png(file.path(outdir, "module_trait_heatmap.png"), 1000, 800)
par(mar = c(6, 10, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(datTraits), yLabels = names(MEs),ySymbols = names(MEs),
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = textMatrix, setStdMargins = FALSE, cex.text = 1.2, zlim = c(-1,1),
               main = paste("Module-trait relationships"))
dev.off()