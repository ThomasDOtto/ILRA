#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
new_assembly  <- args[1]
prev_assembly <- args[2]
contigs_short <- args[3]
cores         <- args[4]

path <- dirname(new_assembly)
contigs_short <- unlist(strsplit(contigs_short, "|", fixed = TRUE))
contigs_short <- contigs_short[trimws(contigs_short) != ""]

setwd(path)
data <- read.table("Contigs_length.txt", header = FALSE, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
data <- data.frame(
  Contig = sub("[[:space:]].*$", "", trimws(as.character(data[[1]]))),
  Value  = suppressWarnings(as.numeric(data[[ncol(data)]])),
  stringsAsFactors = FALSE
)
data <- data[!is.na(data$Value), , drop = FALSE]

plot_dist <- function(df, pdf_lin, pdf_log) {
  if (nrow(df) == 0) return(invisible(NULL))
  Q1 <- quantile(df$Value, 0.25)
  Q3 <- quantile(df$Value, 0.75)
  df$Value_Kbp <- df$Value / 1000.0
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))
    p <- ggplot(df, aes(x = "", y = Value_Kbp)) +
      geom_violin(fill = "lightblue") +
      geom_boxplot(width = 0.1, fill = "white", color = "black") +
      annotate("text", x = 0.2, y = Q1 / 1000.0, label = paste("Q1:", round(Q1, 2), "bp"), hjust = 0) +
      annotate("text", x = 0.2, y = Q3 / 1000.0, label = paste("Q3:", round(Q3, 2), "bp"), hjust = 0) +
      theme_classic() +
      theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
      ggtitle(paste0(nrow(df), " contigs length distribution"))
    pdf(pdf_lin); print(p); invisible(dev.off())

    p2 <- ggplot(df, aes(x = "", y = log2(pmax(1e-6, Value_Kbp)))) +
      geom_violin(fill = "lightblue") +
      geom_boxplot(width = 0.1, fill = "white", color = "black") +
      annotate("text", x = 0.2, y = log2(max(1e-6, Q1 / 1000.0)), label = paste("Q1:", round(Q1, 2), "bp"), hjust = 0) +
      annotate("text", x = 0.2, y = log2(max(1e-6, Q3 / 1000.0)), label = paste("Q3:", round(Q3, 2), "bp"), hjust = 0) +
      theme_classic() +
      theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
      ggtitle(paste0(nrow(df), " contigs length distribution (log2 Kbp)"))
    pdf(pdf_log); print(p2); invisible(dev.off())
  } else {
    pdf(pdf_lin)
    boxplot(df$Value_Kbp, col = "lightblue", ylab = "Length (Kbp)", main = paste0(nrow(df), " contigs length distribution"))
    invisible(dev.off())
    pdf(pdf_log)
    boxplot(log2(pmax(1e-6, df$Value_Kbp)), col = "lightblue", ylab = "log2 Length (Kbp)", main = paste0(nrow(df), " contigs length distribution"))
    invisible(dev.off())
  }
}

print("Plotting contigs length distribution")
plot_dist(data, "Contig_length_distribution.pdf", "Contig_length_distribution_log2.pdf")

print("Plotting contigs length distribution after filtering")
data_filt <- data[!(data$Contig %in% contigs_short), , drop = FALSE]
plot_dist(data_filt, "Contig_length_distribution_after_filtering.pdf", "Contig_length_distribution_log2_after_filtering.pdf")

print("Aligning the discarded sequences to the filtered assembly to assess redundancy...")
if (length(contigs_short) > 0) {
  # Extract discarded contigs cleanly in R without shell string interpolation
  lines <- readLines(prev_assembly, warn = FALSE)
  keep <- FALSE
  seq_buf <- character(0)
  for (ln in lines) {
    if (startsWith(ln, ">")) {
      hdr <- sub("^>", "", strsplit(ln, "[[:space:]]+")[[1]][1])
      keep <- hdr %in% contigs_short
    } else if (keep) {
      seq_buf <- c(seq_buf, trimws(ln))
    }
  }
  concat_seq <- paste(seq_buf, collapse = "")
  if (nchar(concat_seq) >= 75) {
    starts <- seq(1, nchar(concat_seq), by = 75)
    chunks <- substring(concat_seq, starts, pmin(nchar(concat_seq), starts + 74))
    fa_out <- as.vector(rbind(paste0(">chunk_", seq_along(chunks)), chunks))
    writeLines(fa_out, "tmp_discarded_chunks.fasta")
    system2("bowtie2-build", args = c("--threads", as.character(cores), new_assembly, "tmp_bt2_idx"), stdout = "tmp_bt2.log", stderr = "tmp_bt2.log")
    cat("Bowtie2 alignment of the discarded contigs back to the filtered assembly:\n", file = "Contigs_length_stats.txt", append = TRUE)
    bt_out <- system2("bowtie2", args = c("-f", "-t", "-x", "tmp_bt2_idx", "-p", as.character(cores), "--very-sensitive", "-U", "tmp_discarded_chunks.fasta", "-S", "/dev/null"), stdout = TRUE, stderr = TRUE)
    cat(bt_out, file = "Contigs_length_stats.txt", sep = "\n", append = TRUE)
    unlink(Sys.glob("tmp_bt2*"))
    unlink("tmp_discarded_chunks.fasta")
  }
} else {
  print("No contigs were discarded. Skipping alignment.")
}
