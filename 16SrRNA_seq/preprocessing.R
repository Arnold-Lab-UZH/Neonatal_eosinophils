library(dada2)
library(Biostrings)
library(tidyverse)   # load after Biostrings, otherwise slice() and desc() are masked

# run from the repository folder
# setwd("path/to/repository")

# ASVs were inferred on the complete sequencing runs. Both pacbio runs and the illumina run
# also contained samples from other projects, which are not part of this upload, so running
# this on the uploaded reads only gives very similar but not identical ASV tables.
# The ASV tables used for the paper are in data/.

meta <- read_tsv("metadata/samples.tsv", show_col_types = FALSE)

silva_train <- "db/silva_nr99_v138.2_toSpecies_trainset.fa.gz"   # SILVA 138.2 (DADA2 formatted, to species)
blast_bin <- "C:/Program Files/NCBI/blast-2.17.0+/bin"
dir.create("work", showWarnings = FALSE)

write_fasta <- function(seqs, file) {
  writeLines(c(rbind(paste0(">ASV_", seq_along(seqs)), seqs)), file)
}


#### PacBio run 1 (P7 - adult) ####
# HiFi reads, primers already removed by the sequencing provider (CleanData)

fn1 <- file.path("raw_reads/pacbio", meta$read_file_1[meta$run == "pacbio_run1"])
names(fn1) <- meta$sample_id[meta$run == "pacbio_run1"]
filt1 <- file.path("work/filtered_run1", paste0(names(fn1), "_filt.fastq.gz"))
names(filt1) <- names(fn1)

out1 <- filterAndTrim(fn1, filt1, maxN = 0, maxEE = 2, minLen = 1000, maxLen = 1700,
                      truncQ = 0, rm.phix = FALSE, compress = TRUE, multithread = TRUE)
err1 <- learnErrors(filt1, multithread = TRUE)
dada1 <- dada(filt1, err = err1, multithread = TRUE)
seqtab1 <- makeSequenceTable(dada1)
seqtab1 <- removeBimeraDenovo(seqtab1, method = "consensus", multithread = TRUE, verbose = TRUE)

getN <- function(x) sum(getUniques(x))
track1 <- cbind(out1, sapply(dada1, getN), rowSums(seqtab1))
colnames(track1) <- c("input", "filtered", "denoised", "nonchim")
write.csv(track1, "work/run1_track.csv")

tab1 <- t(seqtab1)
seqs1 <- rownames(tab1)
rownames(tab1) <- seq_len(nrow(tab1))
write.csv(tab1, "work/run1_counts_all.csv")
write_fasta(seqs1, "work/run1_asvs.fasta")

tax1 <- assignTaxonomy(seqtab1, silva_train, multithread = TRUE)
write.csv(tax1, "work/run1_taxonomy_silva138.2.csv")


#### PacBio run 2 (P1, iDTR P14, mCat P14) ####

fn2 <- file.path("raw_reads/pacbio", meta$read_file_1[meta$run == "pacbio_run2"])
names(fn2) <- meta$sample_id[meta$run == "pacbio_run2"]
filt2 <- file.path("work/filtered_run2", paste0(names(fn2), "_filt.fastq.gz"))
names(filt2) <- names(fn2)

out2 <- filterAndTrim(fn2, filt2, maxN = 0, maxEE = 5, minLen = 1200, maxLen = 1700,
                      truncQ = 0, rm.phix = FALSE, compress = TRUE, multithread = TRUE)
err2 <- learnErrors(filt2, nbases = 1e8, multithread = TRUE)
dada2_run2 <- dada(filt2, err = err2, pool = "pseudo", multithread = TRUE)
seqtab2 <- makeSequenceTable(dada2_run2)
seqtab2 <- removeBimeraDenovo(seqtab2, method = "consensus", multithread = TRUE, verbose = TRUE)

track2 <- cbind(out2, sapply(dada2_run2, getN), rowSums(seqtab2))
colnames(track2) <- c("input", "filtered", "denoised", "nonchim")
write.csv(track2, "work/run2_track.csv")

tab2 <- t(seqtab2)
seqs2 <- rownames(tab2)
rownames(tab2) <- seq_len(nrow(tab2))
write.csv(tab2, "work/run2_counts_all.csv")
write_fasta(seqs2, "work/run2_asvs.fasta")

tax2 <- assignTaxonomy(seqtab2, silva_train, multithread = TRUE)
write.csv(tax2, "work/run2_taxonomy_silva138.2.csv")


#### Illumina (adult iDTR, V3-V4, 2x250) ####

ill <- meta %>% filter(run == "illumina")
fnF <- file.path("raw_reads/illumina", ill$read_file_1)
fnR <- file.path("raw_reads/illumina", ill$read_file_2)
filtF <- file.path("work/filtered_illumina", paste0(ill$sample_id, "_F_filt.fastq.gz"))
filtR <- file.path("work/filtered_illumina", paste0(ill$sample_id, "_R_filt.fastq.gz"))
names(filtF) <- ill$sample_id
names(filtR) <- ill$sample_id

out3 <- filterAndTrim(fnF, filtF, fnR, filtR, truncLen = c(220, 220), maxN = 0, maxEE = c(2, 2),
                      truncQ = 0, rm.phix = TRUE, compress = TRUE, multithread = FALSE)
errF <- learnErrors(filtF, multithread = TRUE)
errR <- learnErrors(filtR, multithread = TRUE)
dadaF <- dada(filtF, err = errF, multithread = TRUE, pool = "pseudo")
dadaR <- dada(filtR, err = errR, multithread = TRUE, pool = "pseudo")
merged <- mergePairs(dadaF, filtF, dadaR, filtR, verbose = TRUE)
seqtab3 <- makeSequenceTable(merged)
seqtab3 <- removeBimeraDenovo(seqtab3, method = "consensus", multithread = TRUE, verbose = TRUE)

track3 <- cbind(out3, sapply(dadaF, getN), sapply(dadaR, getN), sapply(merged, getN), rowSums(seqtab3))
colnames(track3) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
write.csv(track3, "work/illumina_track.csv")

seqs3 <- getSequences(seqtab3)
tab3 <- t(seqtab3)
rownames(tab3) <- paste0("ASV_", seq_along(seqs3))
write_csv(as.data.frame(tab3) %>% rownames_to_column("#NAME"), "work/illumina_counts_all.csv")
write_fasta(seqs3, "work/illumina_asvs.fasta")

tax3 <- assignTaxonomy(seqtab3, silva_train, multithread = TRUE)
write_csv(cbind(sequence = seqs3, as.data.frame(tax3)), "work/illumina_taxonomy_silva138.2.csv")


#### BLAST of genus-only ASVs against SILVA 138.2 ####
# ASVs with a genus but no species were blasted (>=98% identity, 100% query coverage, 5 targets)

genus_only <- function(tax_file, fasta_out, map_out) {
  tx <- read_csv(tax_file, show_col_types = FALSE) %>% rename_with(~ "sequence", 1)
  g <- tx %>% mutate(original_index = row_number()) %>%
    filter(!is.na(Genus) & Genus != "", is.na(Species) | Species == "") %>%
    mutate(ASV_label = paste0("ASV_", row_number()))
  s <- DNAStringSet(g$sequence)
  names(s) <- g$ASV_label
  writeXStringSet(s, fasta_out)
  write_csv(g %>% select(ASV_label, original_index, Genus), map_out)
}
genus_only("work/run1_taxonomy_silva138.2.csv", "work/run1_genus_only.fasta", "work/run1_genus_only_map.csv")
genus_only("work/run2_taxonomy_silva138.2.csv", "work/run2_genus_only.fasta", "work/run2_genus_only_map.csv")
genus_only("work/illumina_taxonomy_silva138.2.csv", "work/illumina_genus_only.fasta", "work/illumina_genus_only_map.csv")

# databases from the SILVA 138.2 training set (uncompressed fasta)
# run 1: headers used as they are
system2(file.path(blast_bin, "makeblastdb"), c("-in", "db/silva_nr99_v138.2_toSpecies_trainset.fa",
                                               "-dbtype", "nucl", "-out", "db/silva138.2_db"))
# run 2 / illumina: short ids (BLAST+ 2.17 limits the id length), taxonomy kept in the title
silva <- readDNAStringSet("db/silva_nr99_v138.2_toSpecies_trainset.fa")
names(silva) <- paste0("SEQ", seq_along(silva), " ", names(silva))
writeXStringSet(silva, "db/silva_nr99_v138.2_toSpecies_trainset_clean.fa")
system2(file.path(blast_bin, "makeblastdb"), c("-in", "db/silva_nr99_v138.2_toSpecies_trainset_clean.fa",
                                               "-dbtype", "nucl", "-out", "db/silva138.2_clean_db", "-parse_seqids"))

run_blast <- function(query, db, out) {
  system2(file.path(blast_bin, "blastn"), c("-query", query, "-db", db,
                                            "-outfmt", shQuote("6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle"),
                                            "-perc_identity", "98", "-qcov_hsp_perc", "100", "-max_target_seqs", "5", "-out", out))
}
run_blast("work/run1_genus_only.fasta", "db/silva138.2_db", "work/run1_blast.tsv")
run_blast("work/run2_genus_only.fasta", "db/silva138.2_clean_db", "work/run2_blast.tsv")
run_blast("work/illumina_genus_only.fasta", "db/silva138.2_clean_db", "work/illumina_blast.tsv")

# run 1: best hit per ASV
add_species_run1 <- function(tax_file, blast_file, map_file) {
  tx <- read_csv(tax_file, show_col_types = FALSE)
  taxa <- tx %>% mutate(`#TAXONOMY` = as.character(row_number())) %>% select(`#TAXONOMY`, everything(), -1)
  map <- read_csv(map_file, show_col_types = FALSE)
  bl <- read_tsv(blast_file, col_names = FALSE, show_col_types = FALSE)[, 1:3]
  colnames(bl) <- c("ASVnr", "taxa", "Percent_identity")
  bl <- bl %>% left_join(map %>% select(ASV_label, original_index), by = c("ASVnr" = "ASV_label")) %>%
    mutate(ASVnr = as.character(original_index)) %>% select(-original_index) %>%
    group_by(ASVnr) %>% slice_max(order_by = Percent_identity, n = 1, with_ties = FALSE) %>% ungroup() %>%
    separate(taxa, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), sep = ";", fill = "right")
  taxa %>% left_join(bl %>% select(ASVnr, Species_blasted = Species), by = c("#TAXONOMY" = "ASVnr")) %>%
    mutate(Species = if_else(is.na(Species) & !is.na(Species_blasted), Species_blasted, Species)) %>%
    select(-Species_blasted)
}

# run 2 and illumina: among hits within 0.5% of the best identity, prefer one with a species name
add_species <- function(tax_file, blast_file, map_file) {
  taxa <- read_csv(tax_file, show_col_types = FALSE) %>% rename_with(~ "sequence", 1) %>%
    mutate(`#TAXONOMY` = as.character(row_number())) %>% select(`#TAXONOMY`, everything(), -sequence)
  map <- read_csv(map_file, show_col_types = FALSE)
  bl <- read_tsv(blast_file, show_col_types = FALSE,
                 col_names = c("ASVnr", "sseqid", "Percent_identity", "length", "mismatch", "gapopen",
                               "qstart", "qend", "sstart", "send", "evalue", "bitscore", "taxa")) %>%
    select(ASVnr, taxa, Percent_identity) %>%
    mutate(has_species = str_count(taxa, ";") >= 7) %>%
    group_by(ASVnr) %>%
    mutate(max_pident = max(Percent_identity)) %>%
    filter(Percent_identity >= max_pident - 0.5) %>%
    arrange(desc(has_species), desc(Percent_identity)) %>%
    slice(1) %>% ungroup() %>%
    left_join(map %>% select(ASV_label, original_index), by = c("ASVnr" = "ASV_label")) %>%
    mutate(ASVnr = as.character(original_index)) %>% select(-original_index) %>%
    separate(taxa, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), sep = ";", fill = "right")
  taxa %>% left_join(bl %>% select(ASVnr, Species_blasted = Species), by = c("#TAXONOMY" = "ASVnr")) %>%
    mutate(Species = if_else(is.na(Species) & !is.na(Species_blasted), Species_blasted, Species)) %>%
    select(-Species_blasted)
}

write_csv(add_species_run1("work/run1_taxonomy_silva138.2.csv", "work/run1_blast.tsv", "work/run1_genus_only_map.csv"),
          "data/run1_taxonomy.csv")
write_csv(add_species("work/run2_taxonomy_silva138.2.csv", "work/run2_blast.tsv", "work/run2_genus_only_map.csv"),
          "data/run2_taxonomy.csv")
write_csv(add_species("work/illumina_taxonomy_silva138.2.csv", "work/illumina_blast.tsv", "work/illumina_genus_only_map.csv"),
          "data/illumina_taxonomy.csv")


#### count tables (samples of this study) + fasta ####

keep_samples <- function(file, ids, out) {
  x <- read_csv(file, show_col_types = FALSE)
  names(x)[1] <- "#NAME"
  write_csv(x[, c(1, which(names(x) %in% ids))], out)
}
keep_samples("work/run1_counts_all.csv", meta$sample_id[meta$run == "pacbio_run1"], "data/run1_counts.csv")
keep_samples("work/run2_counts_all.csv", meta$sample_id[meta$run == "pacbio_run2"], "data/run2_counts.csv")
keep_samples("work/illumina_counts_all.csv", meta$sample_id[meta$run == "illumina"], "data/illumina_counts.csv")
file.copy("work/run1_asvs.fasta", "data/run1_asvs.fasta", overwrite = TRUE)
file.copy("work/run2_asvs.fasta", "data/run2_asvs.fasta", overwrite = TRUE)
file.copy("work/illumina_asvs.fasta", "data/illumina_asvs.fasta", overwrite = TRUE)


#### match ASVs of the two pacbio runs by sequence (for the time course) ####

read_fasta_df <- function(path) {
  raw <- readLines(path)
  h <- grep("^>", raw)
  ids <- sub("^>", "", raw[h])
  seqs <- vapply(seq_along(h), function(i) {
    e <- if (i < length(h)) h[i + 1] - 1 else length(raw)
    paste(raw[(h[i] + 1):e], collapse = "")
  }, character(1))
  tibble(asv_id = as.integer(sub("^ASV_", "", ids)), sequence = seqs)
}

cw <- read_fasta_df("data/run2_asvs.fasta") %>% rename(dc96_asv = asv_id) %>%
  left_join(read_fasta_df("data/run1_asvs.fasta") %>% rename(dc89_asv = asv_id), by = "sequence") %>%
  mutate(unified_id = if_else(!is.na(dc89_asv), paste0("dc89_", dc89_asv), paste0("dc96only_", dc96_asv)))
sum(!is.na(cw$dc89_asv))   # 490 of 1006
write_csv(cw, "data/asv_crosswalk_run1_run2.csv")
