wgcna_prep <- function(tpmListCSV, phenoCSV, obsList, powerVector=c(1:15)) {
  
  # Read in gene expression matrix (gem): [file in]
  gem <- read.csv(tpmListCSV, sep = "\t")
  
  # Rename the columns for convienence:
  names(gem) <- obsList
  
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
  traitData <- read.csv(phenoCSV, sep = "\t")
  
  # Remove columns that hold information we do not need:
  allTraits <- traitData[, 5:15]
  
  # To allow further process, both data sets need to match, that is, the sample
  # names need to be identical and connected:
  gemSamples <- rownames(datExpr)
  traitRows <- match(gemSamples, allTraits$plantID)
  datTraits = allTraits[traitRows, -1]
  rownames(datTraits) = allTraits[traitRows, 1]
  collectGarbage()
  
  ##################################
  # Choose a soft thresholding power
  ##################################
  
  # Call the network topology analysis function (takes a moment depending on
  # the number of genes)
  sft <- pickSoftThreshold(datExpr, powerVector, verbose = 5)
  
  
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
  
  
  list(
    net=net,
    datExpr=datExpr,
    datTraits=datTraits
    )
}

module_test <- function(topGOOutFile, targetColor, moduleColors, MEs, trait, degList) {
  # Seed Weight (as a target trait to investigate) is just one option here,
  #  so change to something else if you want, along with a different
  #  significance level if desired (0.05 here) [extract?]
  seed_weight_sig <- row.names(subset(moduleTraitPvalue, (moduleTraitPvalue[, 5] <
                                                            0.05) == TRUE))
  green <- data.frame(names(datExpr)[mergedColors == "green"], "green")
  names(green) <- c("gene", "module")
  write.csv(green,
            file = "all_green.csv",
            row.names = F,
            quote = F)
  
  # Module Membership
  # Define variable (yield in this case, for seed weight):
  YIE = as.data.frame(datTraits$seed_weight)
  
  names(YIE) <- "YIE"
  # Get names (colors) of the modules:
  modNames <- substring(names(MEs), 3)
  # Calculate module membership for each gene:
  geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
  
  MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
  
  names(geneModuleMembership) <- paste("MM", modNames, sep = "")
  
  names(MMPvalue) <- paste("p.MM", modNames, sep = "")
  
  
  # Calculate each gene‘s significance for the specific chosen trait:
  geneTraitSignificance = as.data.frame(cor(datExpr, YIE, use = "p"))
  
  GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
  
  names(geneTraitSignificance) = paste("GS.", names(YIE), sep = "")
  
  names(GSPvalue) = paste("p.GS.", names(YIE), sep = "")
  
  # Select a module of interest:
  module <- moduleColor
  column <- match(moduleColor, modNames)
  
  moduleGenes <- mergedColors == moduleColor
  
  # Plot the module's genes
  sizeGrWindow(7, 7)
  
  par(mfrow = c(1, 1))
  
  verboseScatterplot(
    abs(geneModuleMembership[moduleGenes, column]),
    abs(geneTraitSignificance[moduleGenes, 1]),
    xlab = paste("Module Membership in", module, "module"),
    ylab = "Gene significance for yield",
    main = paste("Module membership vs. gene significance\n"),
    cex.main = 1.2,
    cex.lab = 1.2,
    cex.axis = 1.2,
    col = module
  )
}

mma <- function(outCSV, targetTrait, targetModule, moduleColors, datTraits, datExpr, MEs) {
  tgt <- as.data.frame(datTraits$targetTrait)
  modNames <- substring(names(MEs), 3)
  geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
  names(geneModuleMembership) <- paste("MM", modNames, sep = "")
  names(MMPvalue) <- paste("p.MM", modNames, sep = "")
  geneTraitSignificance <- as.data.frame(cor(datExpr, tgt, use = "p"))
  GSPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
  names(geneTraitSignificance) = paste("GS.", names(tgt), sep = "")
  names(GSPvalue) = paste("p.GS.", names(tgt), sep = "")
  column <- match(targetModule, modNames)
  
  moduleGenes <- mergedColors == targetModule
  sig_mem <- data.frame(geneModuleMembership, geneTraitSignificance, mergedColors)
  
  tgt_sig_module <- subset(sig_mem,
                           abs(sig_mem$GS.tgt) > 0.3 & sig_mem$mergedColors == targetModule)
  write.csv(
    tgt_sig_module,
    file = outCSV,
    row.names = F,
    quote = F
  )
}

cmp_deg_to_bg <- function(outFile, emappings, moduleGenesCSV, topNodes) {
  geneID2GO <- readMappings("Annotation/V.faba.Tiffany.v1.emapper.GO_extracted.csv")
  geneNames <- names(geneID2GO)
  deg_list <- read.csv(moduleGenesCSV)
  deg <- c(deg_list$gene)
  geneList <- factor(as.integer(geneNames %in% deg))
  names(geneList) <- geneNames
  GOdata <- new("topGOdata",
                ontology = "BP",
                allGenes = geneList,
                annot = annFUN.gene2GO,
                gene2GO = geneID2GO)
  result.elim <- runTest(GOdata, algorithm = "elim", statistic = "Fisher")
  tab <- GenTable(GOdata, elimFisher = result.elim, orderBy = "elimFisher", topNodes)
  write.table(tab, file = outFile, sep = "\t", quote = FALSE, row.names = FALSE)
}

cmp_deg_to_bg(outFile = "topGO_results_all_magenta_CCM_BP-1.txt",
              emappings = "Annotation/V.faba.Tiffany.v1.emapper.GO_extracted.csv",
              moduleGenesCSV = "all_magenta.csv",
              topNodes = 20)

