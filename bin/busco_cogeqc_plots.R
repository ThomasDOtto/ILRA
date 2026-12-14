#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
path <- args[1]
if (is.na(path) || !dir.exists(path)) quit(status = 0)

setwd(path)
invisible(suppressWarnings(file.remove(list.files(path, pattern = "short_summary.json", recursive = TRUE, full.names = TRUE))))
all_summaries <- list.files(path, pattern = "^short_summary.*\\.txt$", recursive = TRUE, full.names = TRUE)
all_summaries <- all_summaries[!Sys.readlink(all_summaries) != ""]
non_auto <- grep("auto_lineage", all_summaries, invert = TRUE, value = TRUE)
if (length(non_auto) == 0) non_auto <- all_summaries

if (requireNamespace("cogeqc", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)) {
  for (f in non_auto) {
    tryCatch(
      ggplot2::ggsave(
        cogeqc::plot_busco(cogeqc::read_busco(dirname(f))),
        filename = paste0(basename(dirname(f)), "_", basename(dirname(dirname(f))), ".pdf")
      ),
      error = function(e) message("Warning: Could not generate cogeqc plot for ", f, ": ", e$message)
    )
  }
} else if (requireNamespace("ggplot2", quietly = TRUE) && length(non_auto) > 0) {
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))
  rows <- list()
  for (f in non_auto) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    m <- regmatches(txt, regexec("S:\\s*([0-9.]+)%\\s*,\\s*D:\\s*([0-9.]+)%\\s*\\]\\s*,\\s*F:\\s*([0-9.]+)%\\s*,\\s*M:\\s*([0-9.]+)%", txt))[[1]]
    if (length(m) == 5) {
      asm <- basename(dirname(dirname(f)))
      rows[[length(rows) + 1]] <- data.frame(
        Assembly = asm,
        Category = factor(c("Complete (Single)", "Complete (Duplicated)", "Fragmented", "Missing"),
                          levels = c("Missing", "Fragmented", "Complete (Duplicated)", "Complete (Single)")),
        Percent = as.numeric(m[2:5]),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) > 0) {
    df_b <- do.call(rbind, rows)
    p_b <- ggplot(df_b, aes(x = Assembly, y = Percent, fill = Category)) +
      geom_col(width = 0.6) +
      coord_flip() +
      scale_fill_manual(values = c(
        "Complete (Single)" = "#56B4E9",
        "Complete (Duplicated)" = "#3492C7",
        "Fragmented" = "#F0E442",
        "Missing" = "#F04442"
      )) +
      labs(title = "BUSCO Genome Completeness Comparison", x = "", y = "% BUSCOs") +
      theme_minimal(base_size = 11) +
      theme(legend.position = "bottom")
    ggsave(file.path(path, "busco_summary_comparison.pdf"), p_b, width = 8, height = 3.8)
  }
}

for (f in all_summaries) {
  parts <- strsplit(sub(paste0("^", path, "/"), "", f), "/")[[1]]
  top_name <- parts[1]
  run_dir <- basename(dirname(f))
  lineage <- sub("^run_", "", run_dir)
  target <- file.path(path, top_name, paste0("short_summary.specific.", lineage, ".", top_name, ".txt"))
  if (!file.exists(target)) {
    tryCatch(file.symlink(f, target), error = function(e) NULL)
  }
}
