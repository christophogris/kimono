# Plots and summary table of the benchmark results (benchmark_results.csv from run_benchmark.R).
#
# Run from the docs/ directory:
#   Rscript benchmark/plot_benchmark.R
# Writes benchmark/benchmark_comparison.png and benchmark/benchmark_summary.md

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
})

benchmark <- fread("benchmark/benchmark_results.csv")
benchmark[, scenario := factor(scenario, levels = c("linear", "nonlinear", "missing"))]
benchmark[, method := factor(method, levels = c("SGL", "SGL (stability)", "RF", "kNN + SGL", "kNN + RF",
                                                "ngMice + GALasso", "ngMice + SALasso"))]

base_plot <- function(y, label) {
  ggplot(benchmark, aes(x = method, y = .data[[y]], fill = method)) +
    geom_boxplot(show.legend = FALSE) +
    facet_grid(. ~ scenario, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = label) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

p_aupr <- base_plot("aupr", "AUPR") +
  geom_hline(yintercept = mean(benchmark$prevalence), linetype = "dashed", colour = "grey40") +
  ggtitle("Recovery of the true network (dashed: random ranking)")
p_runtime <- base_plot("runtime_s", "runtime [s] (log scale)") +
  scale_y_log10() +
  ggtitle("Runtime on one core (incl. imputation)")

ggsave("benchmark/benchmark_comparison.png", plot_grid(p_aupr, p_runtime, ncol = 1),
       width = 9, height = 10, dpi = 120, bg = "white")

summary_table <- benchmark[, .(AUPR = mean(aupr), AUROC = mean(auroc), precision = mean(precision, na.rm = TRUE),
                               recall = mean(recall), edges = mean(n_selected), runtime_s = median(runtime_s)),
                           by = .(scenario, method)][order(scenario, -AUPR)]
num <- c("AUPR", "AUROC", "precision", "recall")
summary_table[, (num) := lapply(.SD, sprintf, fmt = "%.2f"), .SDcols = num]
summary_table[, edges := sprintf("%.0f", edges)]
summary_table[, runtime_s := sprintf("%.1f", runtime_s)]

lines <- c(paste0("| ", paste(names(summary_table), collapse = " | "), " |"),
           paste0("|", paste(rep("---", ncol(summary_table)), collapse = "|"), "|"),
           apply(summary_table, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
writeLines(lines, "benchmark/benchmark_summary.md")
cat(lines, sep = "\n")
