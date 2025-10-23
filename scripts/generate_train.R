library(readr)
library(dplyr)
library(rtracklayer)
library(Biostrings)
library(gkmSVM)
library(BSgenome.Hsapiens.UCSC.hg38.masked)
library(Matrix)
library(progress)

genome <- BSgenome.Hsapiens.UCSC.hg38.masked

create_train_dataset_ibis_pbm_sequences <- function(
    train_paths,
    id,
    negative_multiplicity,
    base_seed = 42,
    do_reverse_complement = TRUE,
    add_reverse_complement = TRUE) {
  set.seed(base_seed)
  positives_finalized_path <- paste0(id, "_positives_tmp.fa")
  negatives_finalized_path <- paste0(id, "_negatives_tmp.fa")
  outputBedFN <- paste0(id, "_negSet.bed")
  outputPosFastaFN <- paste0(id, "_posSet.fa")
  outputNegFastaFN <- paste0(id, "_negSet.fa")
  for (train_path in train_paths) {
    peaks <- vroom::vroom(train_path)
    peaks <- peaks[-nrow(peaks), ]

    if (train_path == train_paths[1]) {
      gr <- GRanges(
        seqnames = peaks$`#CHROM`,
        ranges = IRanges(
          start = as.numeric(peaks$abs_summit) - 17,
          end = as.numeric(peaks$abs_summit) + 17
        )
      )
    } else {
      gr_tmp <- GRanges(
        seqnames = peaks$`#CHROM`,
        ranges = IRanges(
          start = as.numeric(peaks$abs_summit) - 17,
          end = as.numeric(peaks$abs_summit) + 17
        )
      )
      gr <- c(gr, gr_tmp)
    }
  }

  export(gr, paste0(id, "_tmp.bed"))

  genNullSeqs(
    paste0(id, "_tmp.bed"),
    xfold = negative_multiplicity,
    repeat_match_tol = 0.1,
    GC_match_tol = 0.1,
    length_match_tol = 0.0,
    batchsize = max(c(3, negative_multiplicity)) * 5 * length(gr),
    nMaxTrials = 20,
    genome = BSgenome.Hsapiens.UCSC.hg38.masked,
    outputBedFN = outputBedFN,
    outputPosFastaFN = outputPosFastaFN,
    outputNegFastaFN = outputNegFastaFN
  )

  positives_finalized <- readDNAStringSet(outputPosFastaFN)
  negatives_finalized <- readDNAStringSet(outputNegFastaFN)

  if (do_reverse_complement) {
    if (add_reverse_complement) {
      positives_finalized <- c(positives_finalized, reverseComplement(positives_finalized))
      negatives_finalized <- c(negatives_finalized, reverseComplement(negatives_finalized))
    } else {
      positives_finalized <- reverseComplement(positives_finalized)
      negatives_finalized <- reverseComplement(negatives_finalized)
    }
  }
  positives_finalized <- unique(positives_finalized)
  negatives_finalized <- unique(negatives_finalized)
  negatives_finalized <- negatives_finalized[!(negatives_finalized %in% positives_finalized)]

  writeXStringSet(positives_finalized, positives_finalized_path)
  writeXStringSet(negatives_finalized, negatives_finalized_path)
}


create_train_features <- function(positives_finalized_path, negatives_finalized_path, id) {
  positives_finalized <- readDNAStringSet(positives_finalized_path)
  negatives_finalized <- readDNAStringSet(negatives_finalized_path)

  positives_finalized <- unique(positives_finalized)
  negatives_finalized <- unique(negatives_finalized)
  negatives_finalized <- negatives_finalized[!(negatives_finalized %in% positives_finalized)]

  sequence_features_positive_3 <- as(oligonucleotideFrequency(positives_finalized, 3), "dgCMatrix")
  sequence_features_positive_4 <- as(oligonucleotideFrequency(positives_finalized, 4), "dgCMatrix")
  sequence_features_positive_5 <- as(oligonucleotideFrequency(positives_finalized, 5), "dgCMatrix")
  sequence_features_positive_6 <- as(oligonucleotideFrequency(positives_finalized, 6), "dgCMatrix")
  sequence_features_positive_7 <- as(oligonucleotideFrequency(positives_finalized, 7), "dgCMatrix")
  sequence_features_negative_3 <- as(oligonucleotideFrequency(negatives_finalized, 3), "dgCMatrix")
  sequence_features_negative_4 <- as(oligonucleotideFrequency(negatives_finalized, 4), "dgCMatrix")
  sequence_features_negative_5 <- as(oligonucleotideFrequency(negatives_finalized, 5), "dgCMatrix")
  sequence_features_negative_6 <- as(oligonucleotideFrequency(negatives_finalized, 6), "dgCMatrix")
  sequence_features_negative_7 <- as(oligonucleotideFrequency(negatives_finalized, 7), "dgCMatrix")


  X_positive <- cbind(sequence_features_positive_3, sequence_features_positive_4, sequence_features_positive_5, sequence_features_positive_6, sequence_features_positive_7)
  X_negative <- cbind(sequence_features_negative_3, sequence_features_negative_4, sequence_features_negative_5, sequence_features_negative_6, sequence_features_negative_7)

  y <- c(rep(1, nrow(X_positive)), rep(0, nrow(X_negative)))

  X_combined <- rbind(X_positive, X_negative)
  X_combined <- cbind(X_combined, y)


  out_path <- paste0(id, ".txt")
  col_path <- paste0(id, "colnames.txt")
  row_path <- paste0(id, "rownames.txt")

  write(colnames(X_combined), file = col_path)
  write(rownames(X_combined), file = row_path)
  writeMM(X_combined, file = out_path)
}

create_train_features_batched <- function(positives_finalized_path, negatives_finalized_path, id, batch_size = 1000) {
  # Function to process a batch of sequences and extract features
  process_batch <- function(sequences) {
    sequence_features_3 <- as(oligonucleotideFrequency(sequences, 3), "dgCMatrix")
    sequence_features_4 <- as(oligonucleotideFrequency(sequences, 4), "dgCMatrix")
    sequence_features_5 <- as(oligonucleotideFrequency(sequences, 5), "dgCMatrix")
    sequence_features_6 <- as(oligonucleotideFrequency(sequences, 6), "dgCMatrix")
    sequence_features_7 <- as(oligonucleotideFrequency(sequences, 7), "dgCMatrix")

    cbind(sequence_features_3, sequence_features_4, sequence_features_5, sequence_features_6, sequence_features_7)
  }

  # Function to process sequences from a file in batches
  process_file_in_batches <- function(file_path, positives_finalized) {
    sequences <- readDNAStringSet(file_path)
    sequences <- unique(sequences)

    if (!is.null(positives_finalized)) {
      sequences <- sequences[!(sequences %in% positives_finalized)]
    }

    total_sequences <- length(sequences)
    all_features <- list()
    for (i in seq(1, total_sequences, by = batch_size)) {
      batch_sequences <- sequences[i:min(i + batch_size - 1, total_sequences)]
      batch_features <- process_batch(batch_sequences)
      all_features[[length(all_features) + 1]] <- batch_features
    }

    do.call(rbind, all_features)
  }

  # Process positive sequences
  positives_finalized <- readDNAStringSet(positives_finalized_path)
  positives_finalized <- unique(positives_finalized)
  positives_features <- process_file_in_batches(positives_finalized_path, NULL)

  # Process negative sequences
  negatives_features <- process_file_in_batches(negatives_finalized_path, positives_finalized)

  # Combine features and labels
  y <- c(rep(1, nrow(positives_features)), rep(0, nrow(negatives_features)))
  X_combined <- rbind(positives_features, negatives_features)
  X_combined <- cbind(X_combined, y)

  # Write output
  out_path <- paste0("data/generated_train/", paste0(id, ".txt"))
  col_path <- paste0("data/generated_train/", paste0(id, "colnames.txt"))
  row_path <- paste0("data/generated_train/", paste0(id, "rownames.txt"))

  write(colnames(X_combined), file = col_path)
  write(rownames(X_combined), file = row_path)
  writeMM(X_combined, file = out_path)
}


create_train_dataset_ibis_sms_sequences <- function(
    train_paths,
    id,
    negative_multiplicity,
    base_seed = 42,
    do_reverse_complement = TRUE,
    add_reverse_complement = TRUE) {
  set.seed(base_seed)
  positives_finalized_path <- paste0(id, "_positives_tmp.fa")
  negatives_finalized_path <- paste0(id, "_negatives_tmp.fa")
  outputBedFN <- paste0(id, "_negSet.bed")
  outputPosFastaFN <- paste0(id, "_posSet.fa")
  outputNegFastaFN <- paste0(id, "_negSet.fa")
  for (train_path in train_paths) {
    peaks <- vroom::vroom(train_path)
    peaks <- peaks[-nrow(peaks), ]

    if (train_path == train_paths[1]) {
      gr <- GRanges(
        seqnames = peaks$`#CHROM`,
        ranges = IRanges(
          start = as.numeric(peaks$abs_summit) - 20,
          end = as.numeric(peaks$abs_summit) + 19
        )
      )
    } else {
      gr_tmp <- GRanges(
        seqnames = peaks$`#CHROM`,
        ranges = IRanges(
          start = as.numeric(peaks$abs_summit) - 20,
          end = as.numeric(peaks$abs_summit) + 19
        )
      )
      gr <- c(gr, gr_tmp)
    }
  }

  export(gr, paste0(id, "_tmp.bed"))

  genNullSeqs(
    paste0(id, "_tmp.bed"),
    xfold = negative_multiplicity,
    repeat_match_tol = 0.1,
    GC_match_tol = 0.1,
    length_match_tol = 0.0,
    batchsize = max(c(3, negative_multiplicity)) * 5 * length(gr),
    nMaxTrials = 20,
    genome = BSgenome.Hsapiens.UCSC.hg38.masked,
    outputBedFN = outputBedFN,
    outputPosFastaFN = outputPosFastaFN,
    outputNegFastaFN = outputNegFastaFN
  )

  positives_finalized <- readDNAStringSet(outputPosFastaFN)
  negatives_finalized <- readDNAStringSet(outputNegFastaFN)

  if (do_reverse_complement) {
    if (add_reverse_complement) {
      positives_finalized <- c(positives_finalized, reverseComplement(positives_finalized))
      negatives_finalized <- c(negatives_finalized, reverseComplement(negatives_finalized))
    } else {
      positives_finalized <- reverseComplement(positives_finalized)
      negatives_finalized <- reverseComplement(negatives_finalized)
    }
  }
  positives_finalized <- unique(positives_finalized)
  negatives_finalized <- unique(negatives_finalized)
  negatives_finalized <- negatives_finalized[!(negatives_finalized %in% positives_finalized)]

  writeXStringSet(positives_finalized, positives_finalized_path)
  writeXStringSet(negatives_finalized, negatives_finalized_path)
}

create_train_dataset_ibis_hts_sequences <- function(
    train_paths,
    id,
    negative_multiplicity,
    base_seed = 42,
    do_reverse_complement = TRUE,
    add_reverse_complement = TRUE) {
  set.seed(base_seed)
  positives_finalized_path <- paste0(id, "_positives_tmp.fa")
  negatives_finalized_path <- paste0(id, "_negatives_tmp.fa")
  outputBedFN <- paste0(id, "_negSet.bed")
  outputPosFastaFN <- paste0(id, "_posSet.fa")
  outputNegFastaFN <- paste0(id, "_negSet.fa")
  for (train_path in train_paths) {
    peaks <- vroom::vroom(train_path)
    peaks <- peaks[-nrow(peaks), ]

    if (train_path == train_paths[1]) {
      gr <- GRanges(
        seqnames = peaks$`#CHROM`,
        ranges = IRanges(
          start = as.numeric(peaks$abs_summit) - 20,
          end = as.numeric(peaks$abs_summit) + 19
        )
      )
    } else {
      gr_tmp <- GRanges(
        seqnames = peaks$`#CHROM`,
        ranges = IRanges(
          start = as.numeric(peaks$abs_summit) - 20,
          end = as.numeric(peaks$abs_summit) + 19
        )
      )
      gr <- c(gr, gr_tmp)
    }
  }

  export(gr, paste0(id, "_tmp.bed"))

  genNullSeqs(
    paste0(id, "_tmp.bed"),
    xfold = negative_multiplicity,
    repeat_match_tol = 0.1,
    GC_match_tol = 0.1,
    length_match_tol = 0.0,
    batchsize = max(c(3, negative_multiplicity)) * 5 * length(gr),
    nMaxTrials = 20,
    genome = BSgenome.Hsapiens.UCSC.hg38.masked,
    outputBedFN = outputBedFN,
    outputPosFastaFN = outputPosFastaFN,
    outputNegFastaFN = outputNegFastaFN
  )

  positives_finalized <- readDNAStringSet(outputPosFastaFN)
  negatives_finalized <- readDNAStringSet(outputNegFastaFN)

  if (do_reverse_complement) {
    if (add_reverse_complement) {
      positives_finalized <- c(positives_finalized, reverseComplement(positives_finalized))
      negatives_finalized <- c(negatives_finalized, reverseComplement(negatives_finalized))
    } else {
      positives_finalized <- reverseComplement(positives_finalized)
      negatives_finalized <- reverseComplement(negatives_finalized)
    }
  }
  positives_finalized <- unique(positives_finalized)
  negatives_finalized <- unique(negatives_finalized)
  negatives_finalized <- negatives_finalized[!(negatives_finalized %in% positives_finalized)]

  writeXStringSet(positives_finalized, positives_finalized_path)
  writeXStringSet(negatives_finalized, negatives_finalized_path)
}


BASE_SEED <- 42

for (tf_name in c(
  c("CAMTA1", "PRDM13", "ZNF251", "ZNF367", "ZNF493", "ZNF648", "ZNF395"),
  c("USF3", "ZBED5"),
  c("SALL3", "ZNF20", "ZNF518B"),
  c("LEUTX", "MYF6")
)) {
  id <- paste0("hts_", tf_name, "_train_")
  if (tf_name == "CAMTA1") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/CAMTA1/YWK_B_AffSeq_G3_CAMTA1.C4.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/CAMTA1/YWK_D_AffSeq_G3_CAMTA1.C4.peaks",
        "data/IBIS.train_data.Final.v2/CHS/CAMTA1/THC_0249.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "LEUTX") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/LEUTX/YWK_D_AffSeq_B7_LEUTX.C4.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/LEUTX/YWP_B_AffSeq_H3_LEUTX-FL.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/LEUTX/YWP_B_AffSeq_H3_LEUTX-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/LEUTX/THC_0312.Rep-DIANA_0293.peaks",
        "data/IBIS.train_data.Final.v2/CHS/LEUTX/THC_0312.Rep-MICHELLE_0314.peaks",
        "data/IBIS.train_data.Final.v2/CHS/LEUTX/THC_0455.Rep-DIANA_0293.peaks"
      ),
      id = id,
      # Highest mult. is PBM
      negative_multiplicity = 10,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "MYF6") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/MYF6/YWK_D_AffSeq_B12_MYF6.C4.peaks",
        "data/IBIS.train_data.Final.v2/CHS/MYF6/THC_0721.peaks"
      ),
      id = id,
      # Highest mult. is PBM
      negative_multiplicity = 10,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "PRDM13") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/PRDM13/YWK_D_AffSeq_F1_PRDM13.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/PRDM13/YWH_B_AffSeq_B05_PRDM13_DBD.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/PRDM13/YWP_B_AffSeq_C12_PRDM13-DBD.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/PRDM13/YWP_B_AffSeq_C12_PRDM13-DBD.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/PRDM13/YWP_B_AffSeq_C12_PRDM13-DBD.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/PRDM13/YWQ_B_AffSeq_G8_PRDM13-FL.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/PRDM13/YWQ_B_AffSeq_G8_PRDM13-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/PRDM13/THC_0223.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "SALL3") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWE_B_AffSeq_B02_SALL3.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWF_B_AffSeq_B02_SALL3.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWK_B_AffSeq_A1_SALL3.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWK_D_AffSeq_A1_SALL3.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWK_D_AffSeq_H6_SALL3.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWP_B_AffSeq_B10_SALL3-DBD2.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWP_B_AffSeq_B10_SALL3-DBD2.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWQ_B_AffSeq_C6_SALL3-DBD1.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/SALL3/YWQ_B_AffSeq_C6_SALL3-DBD1.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/SALL3/THC_0314.Rep-DIANA_0293.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "USF3") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/USF3/YWL_B_AffSeq_G10_USF3.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/USF3/YWL_B_AffSeq_G10_USF3.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/USF3/YWL_B_AffSeq_G10_USF3.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/USF3/YWL_B_AffSeq_G10_USF3.C4.peaks",
        "data/IBIS.train_data.Final.v2/CHS/USF3/THC_0757.peaks"
      ),
      id = id,
      # Highest mult. is PBM
      negative_multiplicity = 10,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZBED5") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZBED5/YWO_B_AffSeq_A1_ZBED5-FL.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZBED5/YWO_B_AffSeq_A1_ZBED5-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZBED5/YWO_B_AffSeq_A1_ZBED5-FL.C4.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZBED5/THC_0278.peaks"
      ),
      id = id,
      # Highest mult. is PBM
      negative_multiplicity = 10,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZNF20") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZNF20/YWR_B_AffSeq_B1_ZNF20-FL.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF20/YWR_B_AffSeq_B1_ZNF20-FL.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF20/YWR_B_AffSeq_B1_ZNF20-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF20/THC_0341.Rep-DIANA_0293.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF20/THC_0341.Rep-MICHELLE_0314.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF20/THC_0395.Rep-DIANA_0293.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZNF251") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZNF251/YWR_B_AffSeq_A3_ZNF251-FL.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF251/YWR_B_AffSeq_A3_ZNF251-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF251/THC_0300.Rep-DIANA_0293.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF251/THC_0445.Rep-DIANA_0293.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF251/THC_0445.Rep-MICHELLE_0314.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZNF367") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZNF367/YWR_B_AffSeq_E5_ZNF367-FL.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF367/YWR_B_AffSeq_E5_ZNF367-FL.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF367/YWR_B_AffSeq_E5_ZNF367-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF367/THC_0046.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZNF493") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZNF493/YWR_B_AffSeq_H7_ZNF493-FL.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF493/YWR_B_AffSeq_H7_ZNF493-FL.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF493/YWR_B_AffSeq_H7_ZNF493-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF493/THC_0334.Rep-DIANA_0293.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF493/THC_0334.Rep-MICHELLE_0314.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF493/THC_0389.Rep-MICHELLE_0314.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZNF518B") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZNF518B/YWN_B_AffSeq_H1_ZNF518B.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF518B/YWN_B_AffSeq_H1_ZNF518B.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF518B/YWN_B_AffSeq_H1_ZNF518B.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF518B/YWN_B_AffSeq_H1_ZNF518B.C4.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF518B/YWR_B_AffSeq_C9_ZNF518B-DBD.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF518B/YWR_B_AffSeq_C9_ZNF518B-DBD.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF518B/THC_0669.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZNF648") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZNF648/YWL_B_AffSeq_D10_ZNF648.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF648/YWL_B_AffSeq_D10_ZNF648.C3.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF648/YWL_B_AffSeq_D10_ZNF648.C4.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF648/THC_0775.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }

  if (tf_name == "ZNF395") {
    create_train_dataset_ibis_sms_sequences(
      train_paths = c(
        "data/IBIS.train_data.Final.v2/GHTS/ZNF395/YWH_B_AffSeq_B11_ZNF395.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF395/YWK_B_AffSeq_A6_ZNF395.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF395/YWK_D_AffSeq_A6_ZNF395.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF395/YWR_B_AffSeq_H5_ZNF395-FL.C1.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF395/YWR_B_AffSeq_H5_ZNF395-FL.C2.peaks",
        "data/IBIS.train_data.Final.v2/GHTS/ZNF395/YWR_B_AffSeq_H5_ZNF395-FL.C3.peaks",
        "data/IBIS.train_data.Final.v2/CHS/ZNF395/THC_0294.Rep-DIANA_0293.peaks"
      ),
      id = id,
      # Highest mult. is SMS
      negative_multiplicity = 2.5,
      base_seed = BASE_SEED,
      do_reverse_complement = TRUE,
      add_reverse_complement = TRUE
    )
  }



  if (tf_name %in% c("CAMTA1", "PRDM13", "ZNF251", "ZNF367", "ZNF493", "ZNF648", "ZNF395", "SALL3", "ZNF20", "ZNF518B")) {
    negatives_finalized <- readDNAStringSet(paste0(id, "_negatives_tmp.fa"))

    writeXStringSet(negatives_finalized, paste0("sms_", tf_name, "_train_", "_negatives_tmp.fa"))

    negatives_finalized <- readDNAStringSet(paste0(id, "_negatives_tmp.fa"))

    negatives_finalized <- DNAStringSet(sample(negatives_finalized, round(length(negatives_finalized) * 0.4)))

    writeXStringSet(negatives_finalized, paste0("hts_", tf_name, "_train_", "_negatives_tmp.fa"))

    id_hts <- paste0("hts_", tf_name, "_train_")
    id_sms <- paste0("sms_", tf_name, "_train_")

    positives_finalized_path <- paste0(id_hts, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id_hts, "_negatives_tmp.fa")
    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_hts)

    positives_finalized_path <- paste0(id_hts, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id_sms, "_negatives_tmp.fa")
    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_sms)
  }

  if (tf_name %in% c("USF3", "ZBED5", "MYF6")) {
    positives_finalized <- readDNAStringSet(paste0(id, "_positives_tmp.fa"))
    negatives_finalized <- readDNAStringSet(paste0(id, "_negatives_tmp.fa"))

    positives_finalized <- DNAStringSet(substr(positives_finalized, 4, nchar(positives_finalized) - 2))
    negatives_finalized <- DNAStringSet(substr(negatives_finalized, 4, nchar(negatives_finalized) - 2))

    writeXStringSet(positives_finalized, paste0("pbm_", tf_name, "_train_", "_positives_tmp.fa"))
    writeXStringSet(negatives_finalized, paste0("pbm_", tf_name, "_train_", "_negatives_tmp.fa"))

    negatives_finalized <- readDNAStringSet(paste0(id, "_negatives_tmp.fa"))
    negatives_finalized <- DNAStringSet(sample(negatives_finalized, round(length(negatives_finalized) * 0.25)))

    writeXStringSet(negatives_finalized, paste0("sms_", tf_name, "_train_", "_negatives_tmp.fa"))

    negatives_finalized <- readDNAStringSet(paste0(id, "_negatives_tmp.fa"))

    negatives_finalized <- DNAStringSet(sample(negatives_finalized, round(length(negatives_finalized) * 0.1)))

    writeXStringSet(negatives_finalized, paste0("hts_", tf_name, "_train_", "_negatives_tmp.fa"))

    id_hts <- paste0("hts_", tf_name, "_train_")
    id_pbm <- paste0("pbm_", tf_name, "_train_")
    id_sms <- paste0("sms_", tf_name, "_train_")

    positives_finalized_path <- paste0(id_hts, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id_hts, "_negatives_tmp.fa")
    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_hts)

    positives_finalized_path <- paste0(id_hts, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id_sms, "_negatives_tmp.fa")
    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_sms)

    positives_finalized_path <- paste0(id_pbm, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id_pbm, "_negatives_tmp.fa")
    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_pbm)
  }

  if (tf_name %in% c()) {
    id_hts <- paste0("hts_", tf_name, "_train_")
    positives_finalized_path <- paste0(id, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id, "_negatives_tmp.fa")

    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_hts)
  }

  if (tf_name %in% c("LEUTX")) {
    positives_finalized <- readDNAStringSet(paste0(id, "_positives_tmp.fa"))
    negatives_finalized <- readDNAStringSet(paste0(id, "_negatives_tmp.fa"))

    positives_finalized <- DNAStringSet(substr(positives_finalized, 4, nchar(positives_finalized) - 2))
    negatives_finalized <- DNAStringSet(substr(negatives_finalized, 4, nchar(negatives_finalized) - 2))

    writeXStringSet(positives_finalized, paste0("pbm_", tf_name, "_train_", "_positives_tmp.fa"))
    writeXStringSet(negatives_finalized, paste0("pbm_", tf_name, "_train_", "_negatives_tmp.fa"))

    negatives_finalized <- readDNAStringSet(paste0(id, "_negatives_tmp.fa"))

    negatives_finalized <- DNAStringSet(sample(negatives_finalized, round(length(negatives_finalized) * 0.1)))

    writeXStringSet(negatives_finalized, paste0("hts_", tf_name, "_train_", "_negatives_tmp.fa"))

    id_hts <- paste0("hts_", tf_name, "_train_")
    id_pbm <- paste0("pbm_", tf_name, "_train_")

    positives_finalized_path <- paste0(id_hts, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id_hts, "_negatives_tmp.fa")
    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_hts)

    positives_finalized_path <- paste0(id_pbm, "_positives_tmp.fa")
    negatives_finalized_path <- paste0(id_pbm, "_negatives_tmp.fa")
    create_train_features_batched(positives_finalized_path = positives_finalized_path, negatives_finalized_path = negatives_finalized_path, id_pbm)
  }
  BASE_SEED <- BASE_SEED + 1
}
