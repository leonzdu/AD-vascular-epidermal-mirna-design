suppressPackageStartupMessages({
  library(torch)
  library(coro)
  library(Biostrings)
  library(biomaRt)
  library(dplyr)
})

set.seed(123)
torch_manual_seed(123)
options(timeout = 600)
dir.create("outputs", showWarnings = FALSE)

max_len <- 120L
hidden_dim <- 64L
latent_dim <- 16L

Encoder <- nn_module(
  "Encoder",
  initialize = function() {
    self$emb <- nn_embedding(6L, hidden_dim, padding_idx = 1L)
    self$conv <- nn_conv1d(hidden_dim, hidden_dim, kernel_size = 5, padding = 2)
    self$lin <- nn_linear(max_len * hidden_dim, latent_dim * 2L)
  },
  forward = function(x) {
    h <- torch_relu(self$conv(self$emb(x)$permute(c(1, 3, 2))))
    stats <- self$lin(h$flatten(start_dim = 2))
    list(stats[, 1:latent_dim], stats[, (latent_dim + 1):(2 * latent_dim)])
  }
)

Decoder <- nn_module(
  "Decoder",
  initialize = function() {
    self$lin <- nn_linear(latent_dim, max_len * hidden_dim)
    self$dconv <- nn_conv_transpose1d(hidden_dim, 5L, kernel_size = 5, padding = 2)
  },
  forward = function(z) {
    h <- torch_relu(self$lin(z))$view(c(-1, hidden_dim, max_len))
    self$dconv(h)$permute(c(1, 3, 2))
  }
)

VAE <- nn_module(
  "VAE",
  initialize = function() {
    self$enc <- Encoder()
    self$dec <- Decoder()
  },
  forward = function(x) {
    stats <- self$enc(x)
    mu <- stats[[1]]
    logvar <- stats[[2]]
    z <- mu + torch_randn_like(mu) * (0.5 * logvar)$exp()
    list(self$dec(z), mu, logvar)
  }
)

model <- VAE()
if ("--train" %in% commandArgs(trailingOnly = TRUE)) {
  sequences <- toupper(as.character(readBStringSet("data/hsa-pre.fas")))
  sequences <- chartr("T", "U", sequences)
  mapping <- c(A = 2L, C = 3L, G = 4L, U = 5L)
  encoded <- do.call(rbind, lapply(sequences, function(sequence) {
    values <- unname(mapping[strsplit(sequence, "")[[1]]])
    values[is.na(values)] <- 1L
    values <- c(values, rep(1L, max(0, max_len - length(values))))
    values[seq_len(max_len)]
  }))
  x <- torch_tensor(encoded, dtype = torch_long())
  loader <- dataloader(tensor_dataset(x), batch_size = 64, shuffle = TRUE)
  optimizer <- optim_adam(model$parameters, lr = 1e-3)
  for (epoch in seq_len(20)) {
    model$train()
    total <- 0
    coro::loop(for (batch in loader) {
      input <- batch[[1]]
      optimizer$zero_grad()
      result <- model(input)
      reconstruction <- nnf_cross_entropy(
        result[[1]]$permute(c(1, 3, 2)), input,
        reduction = "sum", ignore_index = 1L
      )
      kl <- -0.5 * torch_sum(1 + result[[3]] - result[[2]]$pow(2) - result[[3]]$exp())
      loss <- reconstruction + 0.01 * kl
      loss$backward()
      optimizer$step()
      total <- total + loss$item()
    })
    cat(sprintf("Epoch %d/20: %.4f\n", epoch, total / nrow(encoded)))
  }
  torch_save(model$state_dict(), "outputs/vae_state_dict.pt")
} else {
  model$load_state_dict(torch_load("models/vae_state_dict.pt"))
}
model$eval()

precursors <- unlist(lapply(seq_len(40), function(i) {
  with_no_grad({
    logits <- model$dec(torch_randn(c(500L, latent_dim)))
    logits[, , 1] <- -Inf
    indices <- as.array(torch_argmax(logits, dim = 3)$cpu())
    apply(indices, 1, function(row) paste0(c("", "A", "C", "G", "U")[row], collapse = ""))
  })
}), use.names = FALSE)

candidates <- data.frame(precursor = precursors, mature = substring(precursors, 26, 45)) %>%
  filter(grepl("^[ACGU]+$", precursor), grepl("^[ACGU]{20,23}$", mature)) %>%
  distinct(mature, .keep_all = TRUE)

fold <- function(sequences) {
  executable <- Sys.which("RNAfold")
  if (!nzchar(executable)) stop("RNAfold must be available on PATH.")
  fasta <- tempfile(fileext = ".fa")
  on.exit(unlink(fasta))
  writeLines(as.vector(rbind(paste0(">candidate_", seq_along(sequences)), sequences)), fasta)
  output <- system2(executable, c("--noPS", shQuote(fasta)), stdout = TRUE, stderr = TRUE)
  status <- attr(output, "status")
  if (!is.null(status) && status != 0) stop(paste(output, collapse = "\n"))
  pattern <- "\\(\\s*(-?[0-9]+(?:\\.[0-9]+)?)\\s*\\)\\s*$"
  energies <- grep(pattern, output, value = TRUE, perl = TRUE)
  if (length(energies) != length(sequences)) stop("RNAfold output did not match the candidate count.")
  as.numeric(sub(paste0(".*", pattern), "\\1", energies, perl = TRUE))
}

candidates$MFE <- fold(candidates$precursor)
candidates <- candidates %>% filter(is.finite(MFE), MFE < -25)
if (nrow(candidates) == 0) stop("No candidates passed the structure filter.")

deg_file <- if (file.exists("outputs/all_celltypes_DEG.csv")) {
  "outputs/all_celltypes_DEG.csv"
} else {
  "results/all_celltypes_DEG.csv"
}
deg <- read.csv(deg_file, stringsAsFactors = FALSE)
genes <- deg %>%
  filter(method == "MAST", celltype %in% c("VEC", "Keratinocyte")) %>%
  group_by(celltype) %>%
  slice_max(abs(avg_log2FC), n = 200, with_ties = FALSE) %>%
  ungroup() %>%
  pull(gene) %>%
  unique()

ensembl <- useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", mirror = "useast")
utr <- getSequence(id = genes, type = "hgnc_symbol", seqType = "3utr", mart = ensembl)
gene_column <- intersect(c("hgnc_symbol", "external_gene_name", "gene_name"), names(utr))[1]
if (is.na(gene_column) || !"3utr" %in% names(utr)) stop("Ensembl did not return the expected UTR columns.")
utr <- data.frame(gene = utr[[gene_column]], sequence = toupper(utr[["3utr"]]))
utr <- utr[!is.na(utr$sequence) & grepl("^[ACGTUN]+$", utr$sequence), , drop = FALSE]
utr$sequence <- chartr("T", "U", utr$sequence)
utr <- unique(utr[nzchar(utr$gene) & nzchar(utr$sequence), , drop = FALSE])
if (nrow(utr) == 0) stop("No usable target UTRs were returned.")
sequences <- RNAStringSet(utr$sequence)
names(sequences) <- utr$gene
writeXStringSet(sequences, "outputs/top_genes_utrs.fa")

candidates$n_targets_overall <- vapply(candidates$mature, function(mature) {
  seed <- RNAString(substr(mature, 2, 8))
  motif <- as.character(reverseComplement(seed))
  as.integer(sum(vcountPattern(motif, sequences, fixed = TRUE) > 0))
}, integer(1))
candidates$score <- candidates$n_targets_overall
candidates <- candidates %>% arrange(desc(score), MFE)
write.csv(candidates, "outputs/miRNA_candidates.csv", row.names = FALSE)
write.csv(head(candidates, 20), "outputs/top20_transition_targeting_miRNAs.csv", row.names = FALSE)
