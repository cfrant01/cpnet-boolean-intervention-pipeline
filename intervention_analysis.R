library(BoolNet)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript intervention_analysis.R <network.bnet>")
}

file_path <- args[1]

cat("\n============================\n")
cat("LOADING NETWORK\n")
cat("============================\n")

net <- loadNetwork(file_path)

cat("Loaded network:", file_path, "\n")

# -----------------------------
# SAFE gene extraction
# -----------------------------
genes <- net$genes

if (is.null(genes)) {
  stop("Could not extract genes from network.")
}

cat("Genes:", paste(genes, collapse = ", "), "\n")

# -----------------------------
# RESULT STORAGE
# -----------------------------
results <- data.frame(
  setting = character(),
  num_attractors = numeric(),
  stringsAsFactors = FALSE
)

# -----------------------------
# Helper function
# -----------------------------
compute_attr <- function(n) {
  getAttractors(
    n,
    type = "synchronous",
    method = "exhaustive"
  )
}

count_attr <- function(n) {
  a <- compute_attr(n)
  length(a$attractors)
}

# -----------------------------
# 1. BASELINE
# -----------------------------
cat("\n============================\n")
cat("BASELINE ATTRACTORS\n")
cat("============================\n")

baseline <- compute_attr(net)
print(baseline)

results <- rbind(results,
                 data.frame(setting = "baseline",
                            num_attractors = length(baseline$attractors)))

# -----------------------------
# 2. INTERVENTIONS
# -----------------------------
cat("\n============================\n")
cat("INTERVENTIONS\n")
cat("============================\n")

for (g in genes) {

  for (val in c(0, 1)) {

    label <- paste0(g, "=", val)

    cat("\n----------------------------\n")
    cat("Fixing:", label, "\n")
    cat("----------------------------\n")

    net_fixed <- fixGenes(net, g, val)

    attr_fixed <- compute_attr(net_fixed)

    print(attr_fixed)

    results <- rbind(results,
                     data.frame(setting = label,
                                num_attractors = length(attr_fixed$attractors)))
  }
}

# -----------------------------
# 3. SAVE RESULTS
# -----------------------------
write.csv(results,
          "attractor_results.csv",
          row.names = FALSE)

cat("\nSaved results to attractor_results.csv\n")

# -----------------------------
# 4. VISUALIZATION
# -----------------------------
cat("\nGenerating plot...\n")

p <- ggplot(results, aes(x = setting, y = num_attractors)) +
  geom_bar(stat = "identity") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "CP-net Intervention Analysis",
       x = "Intervention (fixed variable)",
       y = "Number of attractors")

print(p)

cat("\nDONE\n")