library(readr)
library(tidyverse)
library(dplyr)
probe_path <- file.path("path/to/your/folder")
probe_set <- read_csv(probe_path, "/Visium_Mouse_Transcriptome_Probe_Set_v2.1.0_GRCm39-2024-A.csv",
                      comment = "#", col_names = c('gene_id', 'probe_seq', 'probe_id', 'included', 
                                                   'region', 'gene_name'))
bed_path <- file.path("path/to/your/folder")
bed_file <- read_tsv(bed_path, '/Visium_Mouse_Transcriptome_Probe_Set_v2.1.0_GRCm39-2024-A.bed')

bed_file.df <- as_tibble(bed_file) %>%
  setNames(c('chr', 'chr_start', 'chr_end', 'gene_id', 'score', 'strand', 'exon_start', 
             'exon_end', 'itemRGB', 'blockCount', 'blockSizes', 'blockStarts')) %>%
  rename(probe_id = gene_id)

probe_set.df <- as_tibble(probe_set[2:nrow(probe_set), ])

combined_set.df <- inner_join(probe_set.df, bed_file.df, by = "probe_id")

gtf_anno <- combined_set.df %>%
  dplyr::select(chr, exon_start, exon_end, score, strand, gene_id, gene_name) %>%
  dplyr::filter(exon_start != 0, exon_end != 0) %>%
  dplyr::filter(exon_start != exon_end) %>%
  dplyr::mutate(start = exon_start + 1, end = exon_end) %>%
  dplyr::mutate(source = 'custom', .after = 'chr') %>%
  dplyr::mutate(feature = 'exon', .after = 'source') %>%
  dplyr::mutate(frame = '.', .after = 'strand') %>%
  dplyr::select(chr, source, feature, start, end, score, strand, frame, gene_id, gene_name)

gtf_anno <- gtf_anno %>%
  dplyr::group_by(gene_id) %>%
  dplyr::mutate(transcript_id = paste0(gene_id, ".", dplyr::row_number())) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    attributes = paste0(
      'gene_id "', gene_id, '"; ',
      'transcript_id "', transcript_id, '"; ',
      'gene_name "', gene_name, '";')) %>%
  dplyr::select(chr, source, feature, start, end, score, strand, frame, attributes)


header_lines_4_gtf <- c(
  "# GTF Custom Annotation File",
  paste0("# Generated on: ", Sys.Date()),
  "# Source: Merged 10x Genomics probe set BED and reference CSV",
  "# =======================================",
  "10x Genomics Metadata:",
  "#panel_name=Visium Mouse Transcriptome Probe Set v2.1.0",
  "#panel_type=predesigned",
  "#reference_genome=GRCm39",
  "#reference_version=2024-A"
)

writeLines(header_lines_4_gtf, con = "custom.GRCm39.probe_set.fa")

write_delim(
  gtf_anno, 
  file = "custom.GRCm39_probe.annotation.gtf", 
  delim = "\t", 
  col_names = FALSE, 
  quote = "none",
  append = TRUE
)

fasta_ref <- combined_set.df %>%
  dplyr::select(probe_seq, probe_id) %>%
  dplyr::transmute(probe_set = paste0(">", probe_id, "\n", probe_seq)) %>%
  pull(probe_set)

fasta_ref <- as_tibble(fasta_ref)

writeLines(fasta_ref, con = "custom.GRCm39.probe_set.fa")

header_lines_4_fa <- c(
  "# Custom FASTA File",
  "# Created by: Sadek Nabil",
  "# Collaborator: Angel Dario Cabrera Pereira",
  paste0("# Generated on: ", Sys.Date()),
  "# Source: 10x Genomics probe set reference CSV",
  "# =======================================",
  "10x Genomics Metadata:",
  "#panel_name=Visium Mouse Transcriptome Probe Set v2.1.0",
  "#panel_type=predesigned",
  "#reference_genome=GRCm39",
  "#reference_version=2024-A"
)

writeLines(header_lines_4_fa, con = "custom.GRCm39.probe_set.fa")

write_delim(
  fasta_ref, 
  file = "custom.GRCm39.probe_set.fa", 
  delim = "\t", 
  col_names = FALSE, 
  quote = "none",
  append = TRUE
)





