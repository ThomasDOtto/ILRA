#!/usr/bin/env Rscript
# Render pipeline step timing Gantt chart (PDF + PNG) from provenance/step_times.tsv

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  quit(status = 0)
}
step_times_file <- args[1]
out_prefix      <- sub("\\.(pdf|png)$", "", args[2])

if (!file.exists(step_times_file) || file.info(step_times_file)$size == 0) {
  quit(status = 0)
}

st <- tryCatch(read.delim(step_times_file, header = TRUE, stringsAsFactors = FALSE), error = function(e) NULL)
if (is.null(st) || nrow(st) == 0 || !all(c("Step", "Label", "Start_Epoch", "End_Epoch") %in% colnames(st))) {
  quit(status = 0)
}

st$Start_Epoch <- as.numeric(st$Start_Epoch)
st$End_Epoch   <- as.numeric(st$End_Epoch)
st <- st[!is.na(st$Start_Epoch) & !is.na(st$End_Epoch), , drop = FALSE]
if (nrow(st) == 0) quit(status = 0)

st$Display <- paste0(st$Step, ": ", st$Label)
st$Duration_Sec <- pmax(1, st$End_Epoch - st$Start_Epoch)
st$Duration_Min <- st$Duration_Sec / 60.0
st$Start_Time <- as.POSIXct(st$Start_Epoch, origin = "1970-01-01")
st$End_Time   <- as.POSIXct(pmax(st$End_Epoch, st$Start_Epoch + 1), origin = "1970-01-01")
st <- st[order(st$Start_Epoch), , drop = FALSE]
st$Display <- factor(st$Display, levels = rev(unique(st$Display)))

total_sec <- max(st$End_Epoch) - min(st$Start_Epoch)
subtitle_txt <- if (total_sec >= 120) {
  sprintf("Total wall-clock: %.1f min (%d s)", total_sec / 60.0, round(total_sec))
} else {
  sprintf("Total wall-clock: %d s", round(total_sec))
}
st$Label_Txt <- ifelse(st$Duration_Sec >= 120,
                       sprintf("%.1f min", st$Duration_Min),
                       sprintf("%d s", round(st$Duration_Sec)))

if (requireNamespace("ggplot2", quietly = TRUE)) {
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))
  plot_h <- max(4.0, 1.5 + nrow(st) * 0.55)
  p <- ggplot(st, aes(y = Display)) +
    geom_segment(aes(x = Start_Time, xend = End_Time, yend = Display, color = Display), linewidth = 6) +
    geom_text(aes(x = Start_Time + (End_Time - Start_Time) / 2, label = Label_Txt),
              size = 3.0, color = "#1f2937", fontface = "bold") +
    labs(title = "ILRA Pipeline Step Timing", subtitle = subtitle_txt, x = "Wall-clock time", y = "") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, color = "grey35"))
  ggsave(paste0(out_prefix, ".pdf"), p, width = 9.5, height = plot_h)
  ggsave(paste0(out_prefix, ".png"), p, width = 9.5, height = plot_h, dpi = 150)
}
