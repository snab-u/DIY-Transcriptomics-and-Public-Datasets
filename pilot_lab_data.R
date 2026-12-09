# Loading packages----
library(dplyr)
library(readr)
library(tidyverse)
library(tximport)
library(ensembldb)
library(ggplot2)
library(AnnotationHub)
library(matrixStats)
library(ggrepel)
library(plotly)
library(edgeR)
library(limma)
library(patchwork)
# Loading in my abundance.tsv file path ----
abundance.path <- file.path("path/to/MM01/abundance.tsv") # MM01 representing the eight week age group
all.path <- file.path(abundance.path, design$sample, "abundance.tsv")

# Loading in the study design file----
design.path <- file.path("path/to/study_design.tsv") # the .tsv file was created on a google spreadsheets
design <- read_tsv(design.path, "/study_design.tsv")

# Accessing annotations using Annotation Hub----
ah <- AnnotationHub()

mouse.anno <- query(ah, c("Mus musculus", "EnsDB"))
ahID <- rev(mouse.anno$ah_id)[1] #Finding the most recent mouse database through annotationHub
EnsDb.Mus_Musculus.v113 <- ah[[ahID]]

class(EnsDb.Mus_Musculus.v113)


tx.mouse <- transcripts(EnsDb.Mus_Musculus.v113, columns = c("tx_id", "gene_name"))
tx.mouse <- as_tibble(tx.mouse)
tx.mouse <- tx.mouse %>%
  dplyr::select(tx_id, gene_name)

# Importing transcript level data from 'EnDb.Mmusculus' package and converting it to a gene level dataset----

Txi_gene <- tximport(abundance.path,
                     type = "kallisto",
                     tx2gene = tx.mouse,
                     txOut = FALSE,
                     countsFromAbundance = "lengthScaledTPM", # Automatically perform TPM normalization
                     ignoreTxVersion = TRUE,
                     ignoreAfterBar = TRUE)

all_gene <- tximport(all.path,
                     type = "kallisto",
                     tx2gene = tx.mouse,
                     txOut = FALSE,
                     countsFromAbundance = "lengthScaledTPM", # Automatically perform TPM normalization
                     ignoreTxVersion = TRUE,
                     ignoreAfterBar = TRUE)

summary(Txi_gene)

log2.tpm <- log2(Txi_gene$abundance + 1)
colnames(log2.tpm) <- "Abundance" # Adding headers to our abundance matrix

# Checking data
head(log2.tpm)
class(log2.tpm)
rowSums(log2.tpm)

# Filtering out genes that aren't expressed ----
log2.tpm.df <- as.data.frame(log2.tpm)
log2.tpm.df.filtered <- log2.tpm.df %>%
  dplyr::filter(Abundance != 0)

# Summary stats of data ----
log2.tpm.df.filtered.matrix <- as.matrix(log2.tpm.df.filtered)

log2.tpm.stats <- transform(log2.tpm.df.filtered.matrix,
  AVG = rowMeans(log2.tpm.df.filtered.matrix))

head(log2.tpm.stats)
nrow(log2.tpm.stats)

MM01_distribution.histo <- ggplot(log2.tpm.stats, aes(x = AVG)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "black") +
  theme_classic() +
  labs(x = "Average of Log2(TPM + 1)", y = "Count", title = "Gene Expression Distribution")

# Hox vs Actin gene comparison ----
hox.genes <- log2.tpm.df.filtered  %>%
  dplyr::filter(grepl("^Hox", rownames(log2.tpm.df.filtered), , ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::mutate(gene_family = "Hox")

actin.genes <- log2.tpm.df.filtered %>%
  dplyr::filter(grepl("^Act", rownames(log2.tpm.df.filtered), ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::filter(GeneID %in% c("Actbl2", "Actc1", "Actg1", "Actl11", 
                              "Actl6a", "Actmap", "Actn1", "Actr1b", "Actr5")) %>%
  dplyr::mutate(gene_family = "Actin")


hox.vs.actin <- dplyr::bind_rows(hox.genes, actin.genes)
hox.vs.actin.df <- as_tibble(combined.dataset)

# Comparing gene families on a violin plot
ggplot(hox.vs.actin.df) +
  aes(x = gene_family, y = Abundance, fill = gene_family) +
  geom_violin(trim = FALSE) +
  labs(x = "Gene Family", y = "log2(TPM) Expression") +
  theme_classic()


# Osteogenic vs osteoclastogenic marker comparison ------
osteogenic.genes <- log2.tpm.df.filtered  %>%
  dplyr::filter(grepl("^Runx2|^Sp7|^Col1a1|^Sparc|^Bglap2|^Spp1|^Alpl|^Dmp1|^Sost|^Mepe", 
                      rownames(log2.tpm.df.filtered), 
                      ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::mutate(group = "Osteogenic")

osteoclastogenic.genes <- log2.tpm.df.filtered  %>%
  dplyr::filter(grepl("^Nfatc1|^Acp5|^Mmp9|^Ctsk|^Itgb3|^Cd68|^Egfr|^Sema5a", 
                      rownames(log2.tpm.df.filtered), 
                      ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::mutate(group = "Osteoclastogenic")

osteogenic.vs.osteoclastogenic <- dplyr::bind_rows(osteogenic.genes, osteoclastogenic.genes)
osteogenic.vs.osteoclastogenic.df <- as_tibble(osteogenic.vs.osteoclastogenic)

# Comparing gene families on a violin plot
ggplot(osteogenic.vs.osteoclastogenic.df) +
  aes(x = group, y = Abundance, fill = group) +
  geom_violin(trim = FALSE) +
  geom_boxplot(
    width = 0.15, 
    fill = "white", 
    color = "black", 
    outlier.shape = NA,
    alpha = 0.8) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.7) +
  geom_text_repel(
    aes(label = GeneID),
    size = 3.5,                  # Adjust font size
    box.padding = 0.35,          # Space around each label
    point.padding = 0.3,         # Space around each point
    max.overlaps = Inf,          # Ensures every gene gets a label
    segment.color = "grey50",    # Color of the tiny line pointing to the dot
    segment.size = 0.3) +
  labs(x = "Group of Genes", y = "log2(TPM + 1) Expression", title = "Osteoclastogenic vs. Osteogenic Markers") +
  theme_classic()


# Comparing Lab Data (Eight Weeks) to Public Data (Sixteen Weeks) ----
public_abundance.path <- file.path("path/to/abundance.tsv")

p_Txi_gene <- tximport(public_abundance.path,
                     type = "kallisto",
                     tx2gene = tx.mouse,
                     txOut = FALSE,
                     countsFromAbundance = "lengthScaledTPM", # Automatically perform TPM normalization
                     ignoreTxVersion = TRUE,
                     ignoreAfterBar = TRUE)

summary(p_Txi_gene)

p_log2.tpm <- log2(p_Txi_gene$abundance + 1)
colnames(p_log2.tpm) <- "Abundance"

# Filtering out 0s
p_log2.tpm.df <- as.data.frame(p_log2.tpm)
p_log2.tpm.df.filtered <- p_log2.tpm.df %>%
  dplyr::filter(Abundance != 0)

# Summary Stats & Distribution Histogram
p_log2.tpm.df.filtered.matrix <- as.matrix(p_log2.tpm.df.filtered)

p_log2.tpm.stats <- transform(p_log2.tpm.df.filtered.matrix,
                            AVG = rowMeans(p_log2.tpm.df.filtered.matrix))

head(p_log2.tpm.stats)

PD01_distribution.histo <- ggplot(p_log2.tpm.stats, aes(x = AVG)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "black") +
  theme_classic() +
  labs(x = "Average of Log2(TPM + 1)", 
       y = "Count", 
       title = "Gene Expression Distribution",
       caption = paste("Produced on:", Sys.time()))

# Osteoclastogenic vs. osteogenic violin plot
p_osteogenic.genes <- p_log2.tpm.df.filtered  %>%
  dplyr::filter(grepl("^Runx2|^Sp7|^Col1a1|\\bSparc\\b|^Bglap2|^Spp1|^Alpl|^Dmp1|\\bSost\\b|^Mepe", 
                      rownames(p_log2.tpm.df.filtered), 
                      ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::mutate(group = "Osteogenic")

p_osteoclastogenic.genes <- p_log2.tpm.df.filtered  %>%
  dplyr::filter(grepl("^Nfatc1|^Acp5|^Mmp9|^Ctsk|\\bItgb3\\b|^Cd68|^Egfr|^Sema5a", 
                      rownames(p_log2.tpm.df.filtered), 
                      ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::mutate(group = "Osteoclastogenic")

p_osteogenic.vs.osteoclastogenic <- dplyr::bind_rows(p_osteogenic.genes, p_osteoclastogenic.genes)
p_osteogenic.vs.osteoclastogenic.df <- as_tibble(p_osteogenic.vs.osteoclastogenic)

# Comparing gene groups on a violin plot
p.violin <- ggplot(p_osteogenic.vs.osteoclastogenic.df) +
  aes(x = group, y = Abundance, fill = group) +
  geom_violin(trim = FALSE) +
  geom_boxplot(
    width = 0.15, 
    fill = "white", 
    color = "black", 
    outlier.shape = NA,
    alpha = 0.8) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.7) +
  geom_text_repel(
    aes(label = GeneID),
    size = 3.5,                  # Adjust font size
    box.padding = 0.35,          # Space around each label
    point.padding = 0.3,         # Space around each point
    max.overlaps = Inf,          # Ensures every gene gets a label
    segment.color = "grey50",    # Color of the tiny line pointing to the dot
    segment.size = 0.3) +
  labs(x = "Group of Genes", y = "log2(TPM + 1) Expression", 
       title = "Osteoclastogenic vs. Osteogenic Markers",
       caption = paste("Generated on:", Sys.time())) +
  theme_classic()

# Comparing Lab Data (Sixteen Weeks) to Public Data (Sixteen Weeks) ----
MM02.path <- file.path("path/to/MM02/abundance.tsv") # MM02 representing the sixteen age group

# Importing kallisto data
MM02_Tx2gene <- tximport(MM02.path,
                     type = "kallisto",
                     tx2gene = tx.mouse,
                     txOut = FALSE,
                     countsFromAbundance = "lengthScaledTPM",
                     ignoreTxVersion = TRUE,
                     ignoreAfterBar = TRUE)

log2.tpm.2 <- log2(MM02_Tx2gene$abundance + 1)
colnames(log2.tpm.2) <- "Abundance"

# Filtering 0s
log2.tpm.df.2 <- as.data.frame(log2.tpm.2)
log2.tpm.df.filtered.2 <- log2.tpm.df.2 %>%
  dplyr::filter(Abundance != 0)

log2.tpm.df.filtered.matrix.2 <- as.matrix(log2.tpm.df.filtered.2)

log2.tpm.stats.2 <- transform(log2.tpm.df.filtered.matrix.2,
                            AVG = rowMeans(log2.tpm.df.filtered.matrix.2))
# Summary stats + distribution histogram
head(log2.tpm.stats)

MM02_distribution.histo <- ggplot(log2.tpm.stats.2, aes(x = AVG)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "black") +
  theme_classic() +
  labs(x = "Average of Log2(TPM + 1)", 
       y = "Count", 
       title = "Gene Expression Distribution",
       caption = paste("Produced on:", Sys.time()))

# Osteoclastogenic vs. osteoclast genes + violin plot

osteogenic.genes.2 <- log2.tpm.df.filtered.2  %>%
  dplyr::filter(grepl("^Runx2|^Sp7|^Col1a1|\\bSparc\\b|^Bglap2|^Spp1|^Alpl|^Dmp1|\\bSost\\b|^Mepe", 
                      rownames(log2.tpm.df.filtered.2), 
                      ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::mutate(group = "Osteogenic")

osteoclastogenic.genes.2 <- log2.tpm.df.filtered.2  %>%
  dplyr::filter(grepl("^Nfatc1|^Acp5|^Mmp9|^Ctsk|\\bItgb3\\b|^Cd68|^Egfr|^Sema5a", 
                      rownames(log2.tpm.df.filtered.2), 
                      ignore.case = TRUE)) %>%
  tibble::rownames_to_column(var = "GeneID") %>%
  dplyr::mutate(group = "Osteoclastogenic")

osteogenic.vs.osteoclastogenic.2 <- dplyr::bind_rows(osteogenic.genes.2, osteoclastogenic.genes.2)
osteogenic.vs.osteoclastogenic.df.2 <- as_tibble(osteogenic.vs.osteoclastogenic.2)

# Violin Plot
MM02.violin <- ggplot(osteogenic.vs.osteoclastogenic.df.2) +
  aes(x = group, y = Abundance, fill = group) +
  geom_violin(trim = FALSE) +
  geom_boxplot(
    width = 0.15, 
    fill = "white", 
    color = "black", 
    outlier.shape = NA,
    alpha = 0.8) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.7) +
  geom_text_repel(
    aes(label = GeneID),
    size = 3.5,                  # Adjust font size
    box.padding = 0.35,          # Space around each label
    point.padding = 0.3,         # Space around each point
    max.overlaps = Inf,          # Ensures every gene gets a label
    segment.color = "grey50",    # Color of the tiny line pointing to the dot
    segment.size = 0.3) +
  labs(x = "Group of Genes", y = "log2(TPM + 1) Expression", 
       title = "Osteoclastogenic vs. Osteogenic Markers", 
       caption = paste("Generated on:", Sys.time())) +
  theme_classic()

# Combine MM02 and PD01 data frames by GeneID ----
merged_samples <- inner_join( # Matches rows between the two datasets and perserves the matched rows
  log2.tpm.df.filtered.2 %>% 
    tibble::rownames_to_column("GeneID"),
  p_log2.tpm.df.filtered %>% 
    tibble::rownames_to_column("GeneID"),
  by = "GeneID",
  suffix = c("_LabData", "_PublicData")
)

# Scatter plot and pearson linear model fit -----
lab.vs.public <- ggplot(merged_samples, aes(x = Abundance_PublicData, y = Abundance_LabData, 
                                            label = GeneID)) +
  geom_point(color = "black", size = 1) +
  geom_smooth(method = "lm", color = "blue") +
  theme_classic() +
  labs(
    x = "Public Dataset Log2(TPM + 1)",
    y = "Our Sample Log2(TPM + 1)",
    title = "Lab Data vs. Public Data",
    caption = paste("Produced on:", Sys.time()))

ggplotly(lab.vs.public)

# Combining violin plots of all the samples -----
# Creating separate dataframes to join together
df.MM01 <- log2.tpm.df.filtered %>%
  tibble::rownames_to_column("geneID")

df.PD01 <- log2.tpm.df.filtered.p %>%
  tibble::rownames_to_column("geneID")

df.MM02 <- log2.tpm.df.filtered.2 %>%
  tibble::rownames_to_column("geneID")

# Joining all samples together using the inner_join() function
all_joined <- df.MM01 %>% 
  inner_join(
    df.PD01, by = "geneID",
    suffix = c("_MM01", "_PD01")) %>%
  inner_join(
    df.MM02, by = "geneID")

all_joined <- all_joined %>% 
  dplyr::rename(Abundance_MM02 = Abundance) # Renaming column to Abundance_MM02

all_joined.longer <- pivot_longer(all_joined, cols = c("Abundance_MM01", "Abundance_PD01", "Abundance_MM02"))

# Filtering out for particular genes
genes_of_interest <- c("Runx2", "Sp7", "Col1a1", "Sparc", "Bglap2", "Spp1", "Alpl", "Dmp1", "Sost", "Mepe",
                       "Nfatc1", "Acp5", "Mmp9", "Ctsk", "Itgb3", "Cd68", "Egfr", "Sema5a")

all_joined.longer.filtered <- all_joined.longer %>%
  dplyr::filter(geneID %in% genes_of_interest)

# Violin plot
all.violin <- ggplot(all_joined.longer.filtered) +
  aes(x = name, y = value, fill = name) +
  geom_violin(trim = FALSE) +
  geom_boxplot(
    width = 0.15, 
    fill = "white", 
    color = "black", 
    outlier.shape = NA,
    alpha = 0.8) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.7) +
  geom_text_repel(
    aes(label = geneID),
    size = 3.5,                  # Adjust font size
    box.padding = 0.35,          # Space around each label
    point.padding = 0.3,         # Space around each point
    max.overlaps = Inf,          # Ensures every gene gets a label
    segment.color = "grey50",    # Color of the tiny line pointing to the dot
    segment.size = 0.3) +
  labs(x = "Sample", y = "log2(TPM + 1) Expression", 
       title = "Between Sample Comparison of Osteoclastogenic and Osteogenic Gene Markers", 
       caption = paste("Generated on:", Sys.time())) +
  theme_classic()


# Combining histogram distribution plots of all samples ----

stats.df.MM01 <- log2.tpm.stats %>%
  tibble::rownames_to_column("geneID") %>%
  dplyr::select(geneID, AVG)
stats.df.PD01 <- p_log2.tpm.stats %>%
  tibble::rownames_to_column("geneID") %>%
  dplyr::select(geneID, AVG)
stats.df.MM02 <- log2.tpm.stats.2 %>%
  tibble::rownames_to_column("geneID") %>%
  dplyr::select(geneID, AVG)

stats_joined <- inner_join(
  stats.df.MM01, stats.df.PD01, 
  by = "geneID", 
  suffix = c("_MM01", "_PD01")) %>%
inner_join(
    stats.df.MM02,
    by = "geneID"
  )

stats_joined <- stats_joined %>%
  dplyr::rename(AVG_MM02 = AVG)

stats_joined.longer <- pivot_longer(stats_joined, cols = c("AVG_MM01", "AVG_PD01", "AVG_MM02"))

# Distribution Histogram
all_histo <- ggplot(stats_joined.longer, aes(x = value)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "black") +
  theme_classic() +
  facet_wrap(~name) +
  labs(x = "Average of Log2(TPM + 1)", y = "Count", 
       title = "Average Gene Expression Distribution Across All Samples",
       caption = paste("Produced on:", Sys.time()))
  
# Density plot -----
all_joined.longer <- dplyr::rename(all_joined.longer, Abundance = value) # Renaming column
  
all_density <- ggplot(all_joined.longer, aes(x = Abundance)) +
    geom_density(fill = "#7586d1", color = "blue", alpha = 0.7) +
    facet_wrap(~name) +
    labs(
      title = "Distributions of Each Sample",
      x = "log2(TPM + 1)",
      y = "Density",
      caption = paste("Produced on:", Sys.time()))
      
# Calculating Log2FC and creating an MA plot -----
      
logFC <- inner_join(df.MM02, df.MM01, by = "geneID",
                    suffix = c("_MM02", "_MM01")) %>%
        dplyr::mutate(LogFC = Abundance_MM02 - Abundance_MM01)

logFC <- dplyr::arrange(logFC, desc(LogFC))

logFC <- dplyr::mutate(logFC,
  expression_status = case_when(
  LogFC >= 2 ~ "Upregulated", 
  LogFC <= -2 ~ "Downregulated",
  LogFC < 2 & LogFC > -2 ~ "Same")
  )

logFC.filtered <- logFC %>%
  dplyr::filter(geneID %in% genes_of_interest)

logFC <- dplyr::mutate(logFC, AVG = (Abundance_MM02 + Abundance_MM01)/2)
logFC.filtered <- dplyr::mutate(logFC.filtered, AVG = (Abundance_MM02 + Abundance_MM01)/2)

MA_plot <- ggplot(logFC, aes(x = AVG, y = LogFC, color = expression_status, label = geneID)) +
  geom_point(size = 1) +
  scale_color_manual(values = c(
    "Upregulated" = "#3498db",
    "Downregulated" = "#e74c3c",
    "Same" = "#9fa9ab"           
  )) +
  geom_hline(yintercept = 0, color = "black", linetype = "dashed") + # Baseline
  labs(
    x = "Mean of Log2(TPM + 1)",
    y = "Log2 Fold Change",
    title = "16 Weeks vs 8 Weeks Expression",
    caption = paste("Produced on:", Sys.time())
  ) +
  geom_text_repel(data = logFC.filtered,
    aes(label = geneID),
    color = "black",
    size = 3.5,   
    box.padding = 1,         
    point.padding = 0.3,        
    max.overlaps = Inf,          
    segment.size = 0.3,
    fontface = "bold",
    segment.color = "black",
    segment.linewidth = 0.5,
    min.segment.length = 0) +
  theme_classic()

ggplotly(MA_plot)

    
# Looking for RAS/MAPK genes in all datasets ----
ras_genes <- c("Hras", "Nras", "Kras", "Mapk1", "Mapk3", "Mapk14", "Mapk12", 
               "Mapk13", "Mapk6", "Mapk7", "Mapk8", "Mapk9", "Nf1", "Mapk10", "Mapk11", "Mapk15", "Mapk4")

ras_genes.dataset <- df.MM01 %>%
  dplyr::filter(geneID %in% ras_genes)

# ras_genes.dataset <- df.MM01 %>%
#   dplyr::filter(grepl("^Hras|^Nras|^Kras|^Mapk", rownames(log2.tpm.df.filtered), 
#                       ignore.case = TRUE))

ras_genes.dataset.2 <- df.MM02 %>%
  dplyr::filter(geneID %in% ras_genes)

# ras_genes.dataset.2 <- df.MM02 %>%
#    dplyr::filter(grepl("^Hras|^Nras|^Kras|^Mapk", rownames(log2.tpm.df.filtered), 
#                        ignore.case = TRUE))

ras_genes.dataset.p <- df.PD01 %>%
  dplyr::filter(geneID %in% ras_genes)

# ras_genes.dataset.p <- df.PD01 %>%
#    dplyr::filter(grepl("^Hras|^Nras|^Kras|^Mapk", rownames(log2.tpm.df.filtered), 
#                        ignore.case = TRUE))

ras_joined <- inner_join(ras_genes.dataset, ras_genes.dataset.p,
                        by = "geneID", suffix = c("_MM01", "_PD01")) %>%
              inner_join(ras_genes.dataset.2, by = "geneID") %>%
              dplyr::rename(Abundance_MM02 = Abundance)

ras_joined.longer <- pivot_longer(ras_joined, cols = c("Abundance_MM01", "Abundance_PD01", "Abundance_MM02"))

ras.violin.all <- ggplot(ras_joined.longer) +
  aes(x = name, y = value, fill = name) +
  geom_violin(trim = FALSE) +
  geom_boxplot(
    width = 0.15, 
    fill = "white", 
    color = "black", 
    outlier.shape = NA,
    alpha = 0.8) +
  geom_jitter(width = 0.08, size = 2, alpha = 0.7) +
  geom_text_repel(
    aes(label = geneID),
    size = 3.5,                  # Adjust font size
    box.padding = 0.35,          # Space around each label
    point.padding = 0.3,         # Space around each point
    max.overlaps = Inf,          # Ensures every gene gets a label
    segment.color = "grey50",    # Color of the tiny line pointing to the dot
    segment.size = 0.3) +
  labs(x = "Sample", y = "log2(TPM + 1) Expression", 
       title = "Between Sample Comparison of RAS & MAPK Genes", 
       caption = paste("Generated on:", Sys.time())) +
  theme_classic()




# Bar Plots depicting RAS/MAPK expression for each dataset----
ras.bar.MM01 <- ggplot(ras_genes.dataset) +
  aes(x = geneID, y = Abundance, fill = geneID) +
  geom_bar(stat = "identity") +
  labs(x = "GeneID", y = "log2(TPM + 1) Expression", 
       title = "Intra Sample Gene Comparison of RAS/MAPK Genes (MM01)", 
       caption = paste("Generated on:", Sys.time())) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  coord_flip()

ras.bar.MM02 <- ggplot(ras_genes.dataset.2) +
  aes(x = geneID, y = Abundance, fill = geneID) +
  geom_bar(stat = "identity") +
  labs(x = "GeneID", y = "log2(TPM + 1) Expression", 
       title = "Intra Sample Gene Comparison of RAS/MAPK Genes (MM02)", 
       caption = paste("Generated on:", Sys.time())) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  coord_flip()

ras.bar.PD01 <- ggplot(ras_genes.dataset.p) +
  aes(x = geneID, y = Abundance, fill = geneID) +
  geom_bar(stat = "identity") +
  labs(x = "GeneID", y = "log2(TPM + 1) Expression", 
       title = "Intra Sample Gene Comparison of RAS/MAPK Genes (PD01)", 
       caption = paste("Generated on:", Sys.time())) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  coord_flip()

# Patchwork R package to combine plots
ras.bar.MM01 / ras.bar.MM02 / ras.bar.PD01 + (ras.violin.all + all.violin)

# Creating a DGE List----
counts <- all_gene$counts
counts <- as.data.frame(counts)
counts <- counts %>%
  dplyr::filter(V1 >= 1, V2 >= 1)
dgeList <- DGEList(counts, group = design$age)
colnames(dgeList) <- design$age
log2_cpm <- cpm(dgeList, log=TRUE)

log2_cpm.df <- as_tibble(log2_cpm, rownames = "geneID")
log2_cpm.df
colnames(log2_cpm.df) <- c("geneID", design$sample)

log2_cpm.df.pivot <- pivot_longer(log2_cpm.df,
                                  cols = MM01:MM02,
                                  names_to = "samples",
                                  values_to = "expression")
# Violin Plot
ggplot(log2_cpm.df.pivot) +
  aes(x = samples, y = expression, fill=samples) +
  geom_violin(trim = FALSE, show.legend = FALSE) +
  stat_summary(fun = "median",
               geom = "point",
               shape = 95,
               size = 10,
               color = "black") +
  labs(y = "log2 expression", x = "sample",
       title = "log2 Counts per million (CPM)",
       subtitle = "unfiltered, normalized") +
  theme_classic()
coord_flip()

# PCA analysis----
pca_results <- prcomp(t(log2_cpm), scale=F, retx=T)

# Screeplot
screeplot(pca_results)

# Finding percent varience
percent_varience <- pca_results$sdev^2
percentage <- round(percent_varience/sum(percent_varience)*100, 1)

pca_results.df <- as_tibble(pca_results$x)

# Plotting percent PC1 vs PC2
ggplot(pca_results.df) +
  aes(label=slabels, x=PC1, y=PC2, color = age) +
  geom_point(size=4) +
  geom_label() +
  stat_ellipse()
labs(x = paste0("PC1 (", percentage[1], "%)"),
     y = paste0("PC2 (", percentage[2], "%)")) +
  labs(title = "PCA Plot") +
  coord_fixed() +
  theme_classic()

# Pseudo Biological Coefficient of Variation Method ----
bcv <- 0.2 # Pseudo BCV: This tells us that the biological replicates vary at a 20% dispersion from the mean.
# Since we don't have biological replicates, we have no average, so we cannot calculate bcv, hence the "pseudo" one

# Exact test comparing second group (16wk) vs first group (8wk)
exact_test <- exactTest(dgeList, pair=c("eight", "sixteen"), dispersion = bcv^2) # Calculates p value
results <- topTags(exact_test, n = Inf)$table
results$geneID <- rownames(results)

results <- results %>%
  mutate(diffexpressed = case_when(
    logFC > 2 & PValue < 0.05 ~ "UP",
    logFC < -2 & PValue < 0.05 ~ "DOWN",
    TRUE ~ "NEITHER"
  ))

volcano <- ggplot(results) +
  aes(x = logFC, y = -log10(PValue), color = diffexpressed, text = paste("Symbol:", geneID)) +
  scale_color_manual(values = c("DOWN" = "skyblue", "NO" = "grey", "UP" = "orange")) +
  geom_point(size = 1) +
  geom_hline(yintercept = -log10(0.01), linetype="longdash") +
  geom_vline(xintercept = 1, linetype="longdash", color = "orange") +
  geom_vline(xintercept = -1, linetype="longdash", color = "skyblue") +
  labs(x = "logFC", y = "-log10(Pvalue)", title = "Volcano Plot", caption = "Fixed BCV = 0.2")

ggplotly(volcano)