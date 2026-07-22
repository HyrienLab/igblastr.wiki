## Introduction

We're going to analyze BCR sequences from KyDab, the Kymouse Antibody Database: <https://kydab.naturalantibody.com/>.
In Kymab’s Intelliselect Transgenic mouse (Kymouse), a complete set of human variable (V), diversity (D), and junction (J)
genes of the IGH locus as well as the V and J genes of the Igλ and Igκ loci were inserted at the sites of the endogenous
mouse loci.

Our goal will be to verify that all Kymouse BCR sequences get effectively assigned to human V(D)J genes.

## Prepare the query sequences

We're going to analyze the Kymouse heavy-chain BCR sequences from KyDab project
[Influenza #1 Project](https://kydab.naturalantibody.com/influenza-01). The 3,950
heavy-chain BCR sequences from this project are stored in the `Influenza-KV7015_heavy.fasta`
file included in `r Biocpkg("igblastr")`:
```{r}
library(igblastr)
fasta_file <- "Influenza-KV7015_heavy.fasta"
query <- system.file(package="igblastr", "extdata", "BCR", "KyDab", fasta_file)
```