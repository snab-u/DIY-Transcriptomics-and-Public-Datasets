# Load packages----
library(rhdf5)
library(tidyverse)
library(tximport)
library(ensembldb)
library(EnsDb.Hsapiens.v86)
library(datapasta)
library(dplyr)
library(readr)
library(edgeR)
library(matrixStats)
library(cowplot)
library(ggplot2)
library(plotly)
library(DT)
library(gt)
library(limma)
library(gplots)
library(RColorBrewer)
library(heatmaply)
library(d3heatmap)
library(Biobase)
library(GSEABase)
library(GSVA)
library(gprofiler2)
library(clusterProfiler)
library(msigdbr)
library(enrichplot)
# Read in your study design----
targets <- read_tsv("path/to/studydesign.txt") # study design was creating on a google spreadsheets
# for the study design, it was healthy vs disease skin biopsies
path <- file.path(targets$sample, "abundance.tsv")
# Get annotations using organism-specific package----
Tx <- ensembldb::transcripts(EnsDb.Hsapiens.v86, columns=c("tx_id", "gene_name"))
Tx <- as_tibble(Tx)

Tx <- dplyr::rename(Tx, target_id = tx_id)
Tx <- dplyr::select(Tx, "target_id", "gene_name")
# Import Kallisto transcript counts into R using Tximport----
Txi_gene <- tximport(path,
                     type = "kallisto",
                     tx2gene = Tx,
                     txOut = FALSE,
                     countsFromAbundance = "lengthScaledTPM",
                     ignoreTxVersion = TRUE)

class(Txi_gene)

# Collecting stats from my current data ----

TPM <- Txi_gene$abundance
Counts <- Txi_gene$counts
colSums(TPM)
colSums(Counts)

#Pulling the sample labels from the "study_design.txt" file
sampleLabel <- targets$sample

#Finding the stats of our dataset
TPM.stats <- transform(TPM,
                       SD = rowSds(TPM),
                       AVG = rowMeans(TPM),
                       MED = rowMedians(TPM))

#Plotting using ggplot2
ggplot(TPM.stats) +
  aes(x = SD, y = MED) +
  geom_point(shape = 16, size = 2) +
  geom_smooth(method = lm) +
  labs(y = "Median", x = "Standard Deviation",
       title = "Transcripts per million (TPR)",
       subtitle = "unfiltered, non-normalized data",
       caption = "DIY_Transcriptomics - Sadek Nabil") +
  theme_classic()

# Create a DEG list and perform TTM normalization on a log2 scale ----
DGEList <- DGEList(Counts)
log2.cpm <- cpm(DGEList, log=TRUE)
DGEList

# 'coerce' your data matrix back into a dataframe so Tidyverse can read it
# we are adding a column here that says 'gene_ID' to add categorical data
log2.cpm.df <- as_tibble(log2.cpm, rownames = "geneID")
log2.cpm.df

#adding sample names back in to each of the columns
colnames(log2.cpm.df) <- c("geneID", sampleLabel)

# make our data longer
log2.cpm.df.pivot <- pivot_longer(log2.cpm.df,
                                  cols = HS01:CL13,
                                  names_to = "samples",
                                  values_to = "expression")
log2.cpm.df.pivot

#Plot this tidyr data
ggplot(log2.cpm.df.pivot) +
  aes(x = samples, y = expression, fill=samples) +
  geom_violin(trim = FALSE, show.legend = FALSE) +
  stat_summary(fun = "median",
               geom = "point",
               shape = 95,
               size = 10,
               color = "black")
labs(y = "log2 expression", x = "sample",
     title = "log2 Counts per million (CPM)",
     subtitle = "unfiltered, non-normalized") +  
  theme_classic()
coord_flip()

#group your data and pull the group column from your experimental design file

group <- targets$group
group <- factor(group)
group

# Hierarchical data separation ----

distance <- dist(t(log2.cpm), method = "maximum")
hclust <- hclust(distance, method = "complete")
plot(hclust, labels = sampleLabel)

# Performing Principal Component Analysis (PCA) -----
pca.results <- prcomp(t(log2.cpm), scale=F, retx=T)
#look at the results
ls(pca.results)
summary(pca.results)
pca.results$rotation
pca.results$x

#look at these results on a screeplot
screeplot(pca.results)
#percent variance
percent_var <- pca.results$sdev^2
percent_per <- round(percent_var/sum(percent_var)*100, 1)
percent_var
percent_per

#Turning our results into a tibble
pca.results.df <- as_tibble(pca.results$x)

# Plot the PC1 against PC2
ggplot(pca.results.df) +
  aes(label=sampleLabel, x=PC1, y=PC2, color = group) +
  geom_point(size=4) +
  geom_label() +
  stat_ellipse()
labs(x = paste0("PC1 (", percent_per[1], "%)"),
     y = paste0("PC2 (", percent_per[2], "%)")) +
  labs(title = "PCA Plot") +
  coord_fixed() +
  theme_classic()

#Producing a 'small multiples' or 'faceting' plot by making our data 'tidyr'
pca.results.df <- pca.results$x[,1:4] %>%
  as_tibble() %>%
  add_column(sample = sampleLabel,
             group = group)

pca.pivot <- pivot_longer(pca.results.df,
                          cols = PC1:PC4,
                          names_to = "PC",
                          values_to = "loadings")

ggplot(pca.pivot) +
  aes(x=sample, y=loadings, fill = group) +
  geom_bar(stat = "identity") +
  facet_wrap(~PC) +
  labs(title = "PCA 'small multiples' Plot") +
  coord_flip() +
  theme_classic()

# Using 'dplyr' to change and filter data ----
data.df <- log2.cpm.df %>%
  mutate(healthy.AVG = (HS01+HS02+HS03+HS04+HS05)/5,
         disease.AVG = (CL08+CL10+CL11+CL12+CL13)/5,
         LogFC = (disease.AVG - healthy.AVG)) %>%
  mutate_if(is.numeric, round, 2) # takes all numeric data and rounds to two decimal places
data.df

data.sort <- data.df %>%
  dplyr::arrange(desc(LogFC)) %>%
  dplyr::select(geneID, LogFC)
data.sort

data.filter <- data.df %>%
  dplyr::filter(geneID=="MMP1" | geneID=="GZMB"| geneID=="IL1B"| geneID=="GNLY"| geneID=="IFNG"|
                  geneID=="CCL4" | geneID=="KIR2DL4"| geneID=="PRF1"| geneID=="AP0BEC3A"| geneID=="UNC13A") %>%
  dplyr::select(geneID, healthy.AVG, disease.AVG, LogFC) %>%
  dplyr::arrange(desc(LogFC))
data.filter

# Using the 'grepl' argument
data.grepl <- data.df %>%
  dplyr::filter(grepl("CXCL|IFI", geneID)) %>%
  dplyr::select(geneID, healthy.AVG, disease.AVG, LogFC) %>%
  dplyr::arrange(desc(LogFC))
data.grepl

# Creating ggplot2 interactive graphs with our dataframe ----
plot <- ggplot(data.df) +
  aes(x=healthy.AVG, y=disease.AVG,
      text = paste("Symbol:", geneID)) +
  geom_point(size = 1, shape = 16) +
  ggtitle("disease vs. healthy") +
  theme_classic()

ggplotly(plot)


# DGE Analysis ----

# Setting up my design matrix
group <- factor(targets$group)
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

# Use the VOOM function to model the mean-variance relationship to prepare for the linear model
v.DGEList <- voom(DGEList, design, plot = TRUE)
# fitting a linear model to my data
fit <- lmFit(v.DGEList, design)
# Contrast Matrix
contrast.matrix <- makeContrasts(infection = disease - healthy,
                                 levels = design)
fit <- contrasts.fit(fit, contrast.matrix)
ebFit <- eBayes(fit) # used to apply bayesian statistics to your linear model fit

# TopTable to view DEGs
TopHits <- topTable(ebFit, 
                    adjust = "BH", 
                    coef = 1,
                    number=40000,
                    sort.by="logFC")
TopHits_50 <- topTable(ebFit,
                       adjust = "BH",
                       coef = 1,
                       number = 50,
                       sort.by = "logFC")
TopHits.df <- as_tibble(TopHits, rownames = "geneID")
gt(TopHits.df) # creates a gt table

# Visualizing DGE ----
# Volcano Plot
DGEplot <- ggplot(TopHits.df) +
  aes(x = logFC, y = -log10(P.Value), text = paste("Symbol:", geneID)) +
  geom_point(size = 1) +
  geom_hline(yintercept = -log10(0.01), linetype="longdash") +
  geom_vline(xintercept = 1, linetype="longdash", color = "Blue") +
  geom_vline(xintercept = -1, linetype="longdash", color = "Orange") +
  labs(x = "LogFC", y = "Adjusted P-value", title = "Volcano Plot")

ggplotly(DGEplot)

# Venn Diagram
results <- decideTests(ebFit, 
                       method = "global", 
                       adjust.method = "BH", 
                       p.value = 0.01,
                       lfc = 2)
results
summary(results)
vennDiagram(results, include="up")

head(v.DGEList$E)
colnames(v.DGEList$E) <- sampleLabel

diffGenes <- v.DGEList$E[results[,1] !=0,]
head(diffGenes)
dim(diffGenes)

diffGenes.df <- as_tibble(diffGenes, rownames = "geneID")

datatable(diffGenes.df,
          extensions = c('KeyTable', 'FixedHeader'),
          caption = 'Table 1: DEGs in cutaneous leishmaniasis',
          options = list(keys = TRUE, searchHighLight = TRUE, pageLength = 10))
formatRound(columns = c(2:11), digits=2)

# Writing our DEGs as a .txt file
write_tsv(diffGenes.df, "output/path/to/DiffGenes.txt")



# Module/Cluster identification using heatmaps ----

# Choosing our heatmap colors
color.palette <- bluered(75)
display.brewer.all()
heatcolors <- colorRampPalette(colors=c("blue","white","red"))(100)

# Clustering
clustRows <- hclust(as.dist(1-cor(t(diffGenes), method="pearson")), 
                    method="complete")
clustColumns <- hclust(as.dist(1-cor(diffGenes, method="spearman")),
                       method = "complete")
# cut our clusters into two modules
module.assign <- cutree(clustRows, k=2)

# assign a color to each module
module.color <- rainbow(length(unique(module.assign)), start=0.1, end=0.9)
module.color <- module.color[as.vector(module.assign)]

# making a static heatmap
heatmap.2(diffGenes,
          Rowv=as.dendrogram(clustRows),
          Colv=as.dendrogram(clustColumns),
          RowSideColors = module.color,
          col=heatcolors, scale='row', labRow=NA,
          density.info="none", trace="none",
          cexRow=1, cexCol=1, margins=c(8,20))

# interactive heatmap
heatmaply(diffGenes,
          colors = heatcolors,
          Rowv=as.dendrogram(clustRows),
          row_side_colors = module.color,
          scale = 'row')

# colnames(diffGenes) <- targets$group
# diffGenes.AVG <- avearrays(diffGenes)
# 
# heatmap.2(diffGenes.AVG,
#           Rowv=as.dendrogram(clustRows),
#           RowSideColors = module.color,
#           col=heatcolors, scale='row', labRow=NA,
#           density.info="none", trace="none",
#           cexRow=1, cexCol=1, margins=c(8,20))

# View modules of co-regulated genes
names(module.color) <- names(module.assign)

module.assign.df <- as_tibble(as.list(module.assign))
module.assign.pivot <- pivot_longer(module.assign.df,
                                    cols = 1:2282,
                                    names_to = "geneID",
                                    values_to = "module")
module.assign.pivot <- module.assign.pivot %>%
  mutate(moduleColor = case_when(
    module == 1 ~ "#FF0099",
    module == 2 ~ "#FF9900"))

ggplot(module.assign.pivot) +
  aes(module) +
  geom_bar(aes(file=moduleColor)) +
  theme_bw()

# choosing a sub-cluster
modulePick <- 2
coModule <- diffGenes[names(module.assign[module.assign %in% modulePick]),]
hrsub <- hclust(as.dist(1-cor(t(coModule), method = "pearson")), method = "complete")

# creating the heatmap for the chosen sub-cluster
heatmap.2(coModule,
          Rowv=as.dendrogram(hrsub),
          Colv=NA,
          col=heatcolors, scale='row', labRow=NA,
          density.info="none", trace="none",
          RowSideColors = module.color[module.assign%in%modulePick], margins=c(8,20))

# Export modules for downstream analysis
moduleSymbols <- tibble(geneID = rev(hrsub$labels[hrsub$order]))
moduleData <- diffGenes[moduleSymbols$geneID,]
moduleData.df <- as_tibble(moduleData, rownames = "geneSymbol")
write_tsv(moduleData.df, "output/path/to/module_upRegulated.tsv")
# GO Enrichment using gProflier2----

# Identifying the top 50 DEGs
GOhits <- topTable(ebFit, 
                   adjust = "BH", 
                   coef = 1,
                   number=50,
                   sort.by="logFC")
# GO enrichment analysis
gost.res <- gost(rownames(diffGenes), organism = "hsapiens", correction_method = 'fdr')

# produce a graphic of my GO analysis
# static plot
gost.plot.static <- gostplot(gost.res, interactive = F, capped = T)
# interactive plot
gost.plot.int <- gostplot(gost.res, interactive = T, capped = T)

publish_gostplot(
  gost.plot.static,
  highlight_terms = c("GO:0019814", "GO:0003823"),
  filename = NULL,
  width = NA,
  height = NA)








# GSEA Analysis using clusterProfiler----
gmtFile <- read.gmt("path/to/c2.gene.symbols.hs.gmt")

# Retrieves your entire species' database from GSEA (in this case homo sapiens), and
# Allows you to choose which subcategory/category you want to focus on
hs_gsea <- msigdbr(species="Homo sapiens") %>%
  dplyr::distinct(gs_collection, gs_subcollection) %>%
  dplyr::arrange(gs_collection, gs_subcollection)

hs_gsea_c2 <- msigdbr(species="Homo sapiens",
                      collection = "C2") %>%
  dplyr::select(gs_name, gene_symbol) # extracting the gene symbols/identifers only

# Preparing our data for GSEA
data.df.sub <- dplyr::select(data.df, geneID, LogFC) # Pulling out these columns from our dataframe

data.gsea <- data.df.sub$LogFC
names(data.gsea) <- as.character(data.df$geneID)
data.gsea <- sort(data.gsea, decreasing = T)

# run GSEA using clusterProfiler's 'GSEA()' function
GSEA.res <- GSEA(data.gsea, TERM2GENE = hs_gsea_c2, verbose = F)
GSEA.df <- as_tibble(GSEA.res@result)

# interactive table
datatable(GSEA.df,
          extensions = c('KeyTable', "FixedHeader"),
          caption = "Signatures enriched in leishmaniasis",
          options = list(keys=T, searchHighlight = T, pageLength = 10))
formatRound(columns=c(2:10), digits=2)

# GSEA plot
gseaplot2(GSEA.res,
          geneSetID = c(28, 37, 16, 118, 13),
          pvalue_table = T,
          title = GSEA.res$Description[47])

# add a variable to this result that matches enrichment diredction with phenotype

GSEA.df <- GSEA.df %>%
  mutate(phenotype = case_when(
    NES > 0 ~ "disease",
    NES < 0 ~ "healthy"
  ))

# creating a bubble plot to summarize y signatures over x phenotypes
ggplot(GSEA.df[1:20,], aes(x=phenotype, y=ID)) +
  geom_point(aes(size=setSize, color = NES, alpha = -log10(p.adjust))) +
  scale_color_gradient(low="blue", high="red")

# Mock Competitive GSEA & Self-contained GSEA ----
# Null hypothesis: the differentially expressed genes in my subset
# are no more differentially expressed than genes outside my subset
mSig <- rownames(TopHits_50)
mSig2 <- sample(rownames(v.DGEList$E), size = 50, replace = F)
collection <- list(real = mSig, fake = mSig2)
competitive.GSEA <- camera(v.DGEList$E, collection, design, contrast.matrix[,1])
competitive.GSEA.df <- as_tibble(competitive.GSEA, rownames = "setName")

# Self contained GSEA
# Null hypothesis: No genes are differentially expressed
self.contained.GSEA <- mroast(v.DGEList$E, collection, design, contrast=1)



# Competitive GSEA & Self-contained GSEA using real dataset ----
broadSet <- getGmt("path/to/c2.gene.symbols.hs.gmt")
c2.ALL <- geneIds(broadSet)
competitive_GSEA <- camera(v.DGEList, c2.ALL, design, contrast.matrix[,1])
competitive_GSEA.df <- as_tibble(competitive_GSEA, rownames = "setName")

# Self-contained GSEA
self_contained_GSEA <- mroast(v.DGEList, c2.ALL, design, contrast=1)

# Filtering insignificant p-values
competitive_GSEA.df.filtered <- dplyr::filter(competitive_GSEA.df, FDR <= 0.1)

competitive_GSEA.df.filtered <- competitive_GSEA.df.filtered %>%
  mutate(phenotype = case_when(
    Direction == "Up" ~ "disease",
    Direction == "Down" ~ "healthy"
  ))

# Extracting genes using grepl()
competitive_GSEA.df.filtered.subset <- competitive_GSEA.df.filtered %>%
  dplyr::filter(grepl("Wnt|Ras_Erk", setName, ignore.case = TRUE))

ggplot(competitive_GSEA.df.filtered.subset, aes(x=phenotype, y=setName)) +
  geom_point(aes(size=NGenes, color = Direction, alpha = -log10(FDR))) +
  theme_bw()

# GSVA analysis----
v.DGEList.E.matrix <- as.matrix(v.DGEList$E)

params <- gsvaParam(
  exprData = v.DGEList.E.matrix,
  geneSets = c2.ALL,
  minSize = 5,
  maxSize = 500,
  kcdf = "Gaussian", # Use "Gaussian" for log-CPM/microarray data, or "Poisson" for counts
  assay = "gsva")

gsva.results <- gsva(params)

# Applying a linear model fit
gsva.results.lm <- lmFit(gsva.results, design)
gsva.results.lm.eb <- eBayes(gsva.results.lm)

gsva.TopPaths <- topTable(gsva.results.lm.eb, 
                          adjust = "BH", 
                          coef = 1,
                          number=50,
                          sort.by="logFC")
threshold.gsva <- decideTests(gsva.results.lm.eb, 
                              method = "global", 
                              adjust.method = "BH", 
                              p.value = 0.01,
                              lfc = 0.2)

diffSets <- gsva.results[threshold.gsva[,1] !=0,] # This pulls the sets that actually meet the criteria set by decideTests() from the gsva results

# Clustering of gsva dataset----
clustRows.gsva <- hclust(as.dist(1-cor(t(diffSets), method="pearson")), 
                         method="complete")
clustColumns.gsva <- hclust(as.dist(1-cor(diffSets, method="spearman")),
                            method = "complete")

module.assign.gsva <- cutree(clustRows.gsva, k=2)
module.color.gsva <- rainbow(length(unique(module.assign.gsva)), start=0.1, end=0.9)
module.color.gsva <- module.color.gsva[as.vector(module.assign.gsva)]

# colors
heatcolors <- colorRampPalette(colors=c("blue","white","red"))(100)
# making a static heatmap
heatmap.2(diffSets,
          Rowv=as.dendrogram(clustRows.gsva),
          Colv=as.dendrogram(clustColumns.gsva),
          RowSideColors = module.color.gsva,
          col=heatcolors, scale='row', labRow=NA,
          density.info="none", trace="none",
          cexRow=1, cexCol=1, margins=c(8,20))

# interactive heatmap
heatmaply(diffSets,
          colors = heatcolors,
          Rowv=as.dendrogram(clustRows.gsva),
          row_side_colors = module.color.gsva,
          scale = 'row')







