# Install required R packages for Networkgenes GO/KEGG enrichment analysis

options(repos = c(CRAN = "https://cloud.r-project.org"))
options(timeout = 1000)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

cran_pkgs <- c(
  "ggplot2", "dplyr", "stringr", "readr", "forcats", "tidyr"
)

bioc_pkgs <- c(
  "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi"
)

for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

message("Package check finished.")
