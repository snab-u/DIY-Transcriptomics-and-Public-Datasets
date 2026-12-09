# Loading packages----
library(dplyr)
library(readr)
library(tidyverse)
library(ensembldb)
library(ggplot2)
library(AnnotationHub)
library(matrixStats)
library(ggrepel)
library(plotly)
library(edgeR)
library(limma)
library(patchwork)
library(AnnotationHub)

# Reading in featureCounts .txt file & study design file-----
pathFile <- "processed/gene_counts.txt"
fc_data <- read.table(pathFile, header = TRUE, sep = "\t", comment.char = "#")

design <- read_tsv('clean.vs.marrow.design.tsv')

# parsing the featureCount .txt file-----
fc_data.df <- as_tibble(fc_data)

fc_data.df.filtered <- fc_data.df %>%
  dplyr::select(Geneid, Clean_1.bam, Clean_2.bam, Marrow_1.bam, Marrow_2.bam) %>%
  dplyr::filter(Clean_1.bam != 0, Clean_2.bam != 0, Marrow_1.bam != 0, Marrow_2.bam != 0)

geneIDs <- fc_data.df.filtered %>%
  dplyr::select(Geneid)

# CPM & Log2 Normalization-----
fc_data.df.cpm <- cpm(fc_data.df.filtered[,2:5], log = TRUE)
rownames(fc_data.df.cpm) <- rownames(fc_data.df.filtered)

fc_data.df.cpm <- dplyr::bind_cols(geneIDs, fc_data.df.cpm)

fc_data.df.cpm <- fc_data.df.cpm %>%
  dplyr::rename(Clean1 = Clean_1.bam, Clean2 = Clean_2.bam, Marrow1 = Marrow_1.bam, Marrow2 = Marrow_2.bam)

fc_data.df.cpm.pivot <- pivot_longer(fc_data.df.cpm, cols = c('Clean1', 'Clean2', 'Marrow1', 'Marrow2'))
fc_data.df.cpm.pivot <- dplyr::rename(fc_data.df.cpm.pivot, expression = value, sample = name, geneID = Geneid)

# Log2(CPM) violin plot-----
ggplot(fc_data.df.cpm.pivot) +
  aes(x = sample, y = expression, fill=sample) +
  geom_violin(trim = FALSE, show.legend = FALSE) +
  stat_summary(fun = "median",
               geom = "point",
               shape = 95,
               size = 10,
               color = "black") +
  labs(y = "log2 expression", x = "sample",
       title = "log2 Counts per million (CPM)",
       subtitle = "filtered, normalized",
       caption = paste("Generated on:", Sys.time())) +
  theme_classic()
coord_flip()

# Grouping data----
group <- design$group
group <- factor(group)

# Converting Gene IDs to gene names using biomaRt----

ah <- AnnotationHub()

mouse.anno <- query(ah, c("Mus musculus", "EnsDB"))
ahID <- rev(mouse.anno$ah_id)[1]
EnsDb.Mus_Musculus.v113 <- ah[[ahID]]

class(EnsDb.Mus_Musculus.v113)

geneid.mouse <- genes(EnsDb.Mus_Musculus.v113, columns = c("gene_id", "gene_name"))
geneid.mouse <- as_tibble(geneid.mouse)
geneid.mouse <- geneid.mouse %>%
  dplyr::select(gene_id, gene_name) %>%
  dplyr::rename(Geneid = gene_id) %>%
  dplyr::distinct()

fc_data.df.cpm$Geneid <- gsub("\\.[0-9]+$","", fc_data.df.cpm$Geneid) # getting rid of gene id version names

gene_data.df.cpm <- inner_join(fc_data.df.cpm, geneid.mouse, by = "Geneid") %>%
  dplyr::select(gene_name, Clean1, Clean2, Marrow1, Marrow2) %>%
  dplyr::rename(Geneid = gene_name)

duplicated_genes.filtered <- gene_data.df.cpm %>%
  dplyr::count(Geneid) %>%
  dplyr::filter(n == 1)

gene_data.df.cpm.filtered <- inner_join(gene_data.df.cpm, duplicated_genes.filtered, by = "Geneid") %>%
  dplyr::rename(GeneID = Geneid) %>%
  dplyr::select(GeneID, Clean1, Clean2, Marrow1, Marrow2)

gene_data.matrix.cpm <- gene_data.df.cpm.filtered %>%
  tibble::column_to_rownames("GeneID") %>%
  as.matrix()

# Dendrogram----
dist <- dist(t(gene_data.matrix.cpm), method = "maximum")
clust <- hclust(dist, method = "complete")
plot(clust, labels = design$sample)

# Principal Component Analysis ----
pca_result <- prcomp(t(gene_data.matrix.cpm), scale=F, retx=T)

screeplot(pca_result)
varience <- pca_result$sdev^2
percent <- round(varience/sum(varience)*100, 1)

pca_result.df <- as_tibble(pca_result$x)

# Plot the PC1 against PC2
ggplot(pca_result.df) +
  aes(label=design$sample, x=PC1, y=PC2, color = group) +
  geom_point(size=4) +
  geom_label() +
  stat_ellipse()
labs(x = paste0("PC1 (", percent[1], "%)"),
     y = paste0("PC2 (", percent[2], "%)")) +
  labs(title = "PCA Plot") +
  coord_fixed() +
  theme_classic()

# small multiples plot
pca_result.df <- pca_result$x[,1:4] %>%
  as_tibble() %>%
  add_column(sample = design$sample,
             group = group)

pca_result.pivot <- pivot_longer(pca_result.df,
                          cols = PC1:PC4,
                          names_to = "PC",
                          values_to = "loadings")

ggplot(pca_result.pivot) +
  aes(x=sample, y=loadings, fill = group) +
  geom_bar(stat = "identity") +
  facet_wrap(~PC) +
  labs(title = "PCA 'small multiples' Plot") +
  coord_flip() +
  theme_classic()

# DGE analysis----
model_matrix <- model.matrix(~0 + group)
colnames(model_matrix) <- levels(group)

fc_data.df.filtered$Geneid <- gsub("\\.[0-9]+$","", fc_data.df.filtered$Geneid)

# changing gene ID version names to common gene names and getting rid of duplicated gene rows in the gene count dataframe
gene_counts.df <- inner_join(fc_data.df.filtered, geneid.mouse, by = "Geneid") %>%
  dplyr::select(gene_name, Clean_1.bam, Clean_2.bam, Marrow_1.bam, Marrow_2.bam) %>%
  dplyr::rename(Geneid = gene_name)

duplicated_geneCounts.filtered <- gene_counts.df %>%
  dplyr::count(Geneid) %>%
  dplyr::filter(n == 1)

gene_counts.df.filtered <- inner_join(gene_counts.df, duplicated_geneCounts.filtered, by = "Geneid") %>%
  dplyr::rename(GeneID = Geneid) %>%
  dplyr::select(GeneID, Clean_1.bam, Clean_2.bam, Marrow_1.bam, Marrow_2.bam)

# DGEList
dgeList <- DGEList(gene_counts.df.filtered, group = design$sample)

v_dgeList <- voom(dgeList, model_matrix, plot = TRUE)

# Linear model
lm.fit <- lmFit(v_dgeList, model_matrix)
contrast_mtx <- makeContrasts(type = osteocyte - marrow,
                                 levels = model_matrix)

lm.fit <- contrasts.fit(lm.fit, contrast_mtx)
eb.fit <- eBayes(lm.fit) # applying bayesian statistics to lm fit

# Tophits----
topHits <- topTable(eb.fit, 
                    adjust = "BH", 
                    coef = 1,
                    number=40000,
                    sort.by="logFC")
topHits.50 <- topTable(eb.fit, 
                    adjust = "BH", 
                    coef = 1,
                    number= 50,
                    sort.by="logFC")

topHits.df <- as_tibble(topHits)

volcanoPlot <- ggplot(topHits.df) +
  aes(x = logFC, y = -log10(P.Value), text = paste("Symbol:", GeneID)) +
  geom_point(size = 1) +
  geom_hline(yintercept = -log10(0.01), linetype="longdash") +
  geom_vline(xintercept = 1, linetype="longdash", color = "Blue") +
  geom_vline(xintercept = -1, linetype="longdash", color = "Orange") +
  labs(x = "LogFC", y = "Adjusted P-value", title = "Volcano Plot")

ggplotly(volcanoPlot)




