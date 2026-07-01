library(BoolNet)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript attractors.R <network.bnet>")
}

file_path <- args[1]

# -----------------------------
# Load .bnet file directly
# -----------------------------
net <- loadNetwork(file_path)

cat("\nLoaded network from:", file_path, "\n")

# -----------------------------
# Attractors (ASYNC - RANDOM)
# -----------------------------
cat("\nComputing asynchronous attractors (random)...\n")
num_genes <- length(net$genes)
n_states <- 2^num_genes
attr_async <- getAttractors(net,
                             type = "asynchronous",
                             method = "random",
                             startStates = n_states)

print(attr_async)

# -----------------------------
# Attractors (SYNC - EXHAUSTIVE)
# -----------------------------
cat("\nComputing synchronous attractors (exhaustive)...\n")

attr_sync <- getAttractors(net,
                            type = "synchronous",
                            method = "exhaustive")

print(attr_sync)

# -----------------------------
# Optional readable output
# -----------------------------
cat("\nDone.\n")