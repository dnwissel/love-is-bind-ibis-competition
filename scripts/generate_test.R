library(Biostrings)
library(Matrix)
library(progress)

#### Test Set Construction Functions ####
create_test_dataset_ibis_pbm <- function(input_path, output_path) {
  sequences <- readDNAStringSet(input_path)
  sequences <- DNAStringSet(substr(sequences, 26, nchar(sequences)))
  names(sequences) <- sapply(strsplit(names(sequences), " "), function(x) x[[1]])

  sequence_features_3 <- as(oligonucleotideFrequency(sequences, 3), "dgCMatrix")
  sequence_features_4 <- as(oligonucleotideFrequency(sequences, 4), "dgCMatrix")
  sequence_features_5 <- as(oligonucleotideFrequency(sequences, 5), "dgCMatrix")
  sequence_features_6 <- as(oligonucleotideFrequency(sequences, 6), "dgCMatrix")
  sequence_features_7 <- as(oligonucleotideFrequency(sequences, 7), "dgCMatrix")

  X <- cbind(sequence_features_3, sequence_features_4, sequence_features_5, sequence_features_6, sequence_features_7)

  write(colnames(X), file = "data/generated_test/PBM_test_colnames.txt")
  write( asequences, file = "data/generated_test/PBM_test_rownames.txt")
  writeMM(X, file = "data/generated_test/PBM_test.txt")

}


create_test_dataset_ibis_sms_batched <- function(input_path, output_path, batch_size = 1000) {
  sequences <- readDNAStringSet(input_path)
  total_sequences <- length(sequences)
  num_batches <- ceiling(total_sequences / batch_size)

  final_features <- NULL
  sequence_names <- NULL
  column_names <- NULL

  # Initialize progress bar
  pb <- progress_bar$new(
    format = "  Processing [:bar] :percent ETA: :eta",
    total = num_batches,
    width = 60
  )

  for (batch_num in 1:num_batches) {
    start_idx <- (batch_num - 1) * batch_size + 1
    end_idx <- min(batch_num * batch_size, total_sequences)

    batch_sequences <- sequences[start_idx:end_idx]

    sequence_features_3 <- as(oligonucleotideFrequency(batch_sequences, 3), "dgCMatrix")
    sequence_features_4 <- as(oligonucleotideFrequency(batch_sequences, 4), "dgCMatrix")
    sequence_features_5 <- as(oligonucleotideFrequency(batch_sequences, 5), "dgCMatrix")
    sequence_features_6 <- as(oligonucleotideFrequency(batch_sequences, 6), "dgCMatrix")
    sequence_features_7 <- as(oligonucleotideFrequency(batch_sequences, 7), "dgCMatrix")

    batch_features <- cbind(sequence_features_3, sequence_features_4, sequence_features_5, sequence_features_6, sequence_features_7)

    if (is.null(final_features)) {
      final_features <- batch_features
      column_names <- colnames(batch_features) # Initialize column names
    } else {
      final_features <- rbind(final_features, batch_features)
    }

    sequence_names <- c(sequence_names, names(batch_sequences))

    # Update progress bar
    pb$tick()
  }

  colnames(final_features) <- column_names # Use the initialized column names
  rownames(final_features) <- sequence_names

  write(colnames(final_features), file = "data/generated_test/SMS_test_colnames.txt")
  write(sequence_names, file = "data/generated_test/SMS_test_rownames.txt")
  writeMM(final_features, file = "data/generated_test/SMS_test.txt")

  print("Features Constructed and Written")
}

create_test_dataset_ibis_hts_batched <- function(input_path, output_path, batch_size = 1000) {
  sequences <- readDNAStringSet(input_path)
  total_sequences <- length(sequences)
  num_batches <- ceiling(total_sequences / batch_size)

  final_features_list <- vector("list", num_batches)
  sequence_names <- character(total_sequences)
  column_names <- NULL

  # Initialize progress bar
  pb <- progress_bar$new(
    format = "  Processing [:bar] :percent ETA: :eta",
    total = num_batches,
    width = 60
  )

  for (batch_num in 1:num_batches) {
    start_idx <- (batch_num - 1) * batch_size + 1
    end_idx <- min(batch_num * batch_size, total_sequences)

    batch_sequences <- sequences[start_idx:end_idx]

    sequence_features_3 <- as(oligonucleotideFrequency(batch_sequences, 3), "dgCMatrix")
    sequence_features_4 <- as(oligonucleotideFrequency(batch_sequences, 4), "dgCMatrix")
    sequence_features_5 <- as(oligonucleotideFrequency(batch_sequences, 5), "dgCMatrix")
    sequence_features_6 <- as(oligonucleotideFrequency(batch_sequences, 6), "dgCMatrix")
    sequence_features_7 <- as(oligonucleotideFrequency(batch_sequences, 7), "dgCMatrix")

    batch_features <- cbind(sequence_features_3, sequence_features_4, sequence_features_5, sequence_features_6, sequence_features_7)

    if (is.null(column_names)) {
      column_names <- colnames(batch_features)
    }

    final_features_list[[batch_num]] <- batch_features
    sequence_names[start_idx:end_idx] <- names(batch_sequences)

    # Update progress bar
    pb$tick()
  }

  # Combine the list of sparse matrices into a single sparse matrix
  final_features <- do.call(rbind, final_features_list)
  colnames(final_features) <- column_names
  rownames(final_features) <- sequence_names

  write(colnames(final_features), file = "data/generated_test/HTS_test_colnames.txt")
  write(sequence_names, file = "data/generated_test/HTS_test_rownames.txt")
  writeMM(final_features, file = "data/generated_test/HTS_test.txt")

  print("Features Constructed and Written")
}

create_test_dataset_ibis_pbm(input_path = "data/IBIS.test_data.Leaderboard.v3/PBM_participants.fasta", output_path = NA)
create_test_dataset_ibis_sms_batched(input_path = "data/IBIS.test_data.Leaderboard.v3/SMS_participants.fasta", output_path = NA)
create_test_dataset_ibis_hts_batched(input_path = "data/IBIS.test_data.Leaderboard.v3/HTS_participants.fasta", output_path = NA)
