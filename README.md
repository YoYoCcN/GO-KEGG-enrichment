# Networkgenes GO/KEGG Enrichment Analysis

This repository provides a Chinese-annotated R workflow for GO and KEGG enrichment analysis of candidate genes from `Networkgenes.txt`.

## Features

- Reads candidate genes from `Networkgenes.txt`
- Cleans gene symbols and maps human gene symbols to ENTREZ IDs
- Performs GO Biological Process, Cellular Component, and Molecular Function enrichment
- Performs KEGG pathway enrichment
- Exports full and significant enrichment result tables
- Generates publication-style dotplots and barplots in PNG and PDF formats
- Provides detailed Chinese comments for beginners

## Repository structure

```text
Networkgenes_GO_KEGG_GitHub/
├── R/
│   └── run_Networkgenes_GO_KEGG_enrichment_Chinese_annotated.R
├── docs/
│   └── usage_CN.md
├── data/
│   ├── README.md
│   └── Networkgenes_example.txt
├── results/
│   └── .gitkeep
├── install_dependencies.R
├── README.md
├── README_CN.md
├── LICENSE
└── .gitignore
```

## Input file

The default input file is:

```text
Networkgenes.txt
```

The file should contain human gene symbols, preferably one gene per line, without a header.

Example:

```text
CXCR2
AKR1C1
PGR
GPRC5A
```

## How to run

1. Open `R/run_Networkgenes_GO_KEGG_enrichment_Chinese_annotated.R` in RStudio.
2. Modify `PROJECT_DIR` to the folder containing `Networkgenes.txt`.
3. Run the script with `Source`.
4. Check the output folder:

```text
Networkgenes_GO_KEGG_results
```

## Notes

GO/KEGG enrichment analysis identifies functional or pathway over-representation in a gene set. These results should be interpreted as functional prioritization evidence rather than causal proof.

## License

This repository is provided for noncommercial academic and research use only. Commercial use requires prior written permission from the author.
