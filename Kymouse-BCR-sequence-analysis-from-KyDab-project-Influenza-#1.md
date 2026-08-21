## 1. Introduction

We're going to analyze BCR sequences from KyDab, the Kymouse Antibody Database: <https://kydab.naturalantibody.com/>.
In Kymab’s Intelliselect Transgenic mouse (Kymouse), a complete set of human variable (V), diversity (D), and junction (J)
genes of the IGH locus as well as the V and J genes of the Igλ and Igκ loci were inserted at the sites of the endogenous
mouse loci.

Our goal is to verify that all Kymouse BCR sequences get effectively assigned to human V(D)J genes.


## 2. Prepare the query sequences

We're going to use **igblastr** to analyze the Kymouse heavy-chain BCR sequences from KyDab
project [Influenza #1 Project](https://kydab.naturalantibody.com/influenza-01). The 3,950
heavy-chain BCR sequences from this project are stored in the `Influenza-KV7015_heavy.fasta`
file included in the package:
```r
library(igblastr)
fasta_file <- "Influenza-KV7015_heavy.fasta"
query <- system.file(package="igblastr", "extdata", "BCR", "KyDab", fasta_file)
```


## 3. Create the hybrid germline database

For this analysis, we create a hybrid _germline database_ by combining _germline databases_
from human and mouse. Note that allele names are not unique across species, so we add suffixes
to the human and mouse allele names to avoid name clashes (e.g., `IGHV2-5*01_Hs` vs. `IGHV2-5*01_Mm`):
```r
db_name1 <- install_IMGT_germline_db("202614-2", "Homo_sapiens")
db_name2 <- install_IMGT_germline_db("202614-2", "Mus_musculus")
db_name <- "comb.IMGT-202614-2.human+mouse.IGH+IGK+IGL"
combine_germline_dbs(db_name, db_name1, db_name2, suffix1="_Hs", suffix2="_Mm")
```

Select the new hybrid _germline database_ as the database to use with `igblastn()`:
```r
use_germline_db(db_name)
```

Note that the Kymouse BCR sequences from KyDab project Influenza #1 are not long enough to reach
into the C regions so we're not using any C-region database for this analysis.


## 4. Call igblastn() on the query sequences

```r
AIRR_df <- igblastn(query, num_alignments_V=1, num_alignments_D=1, num_alignments_J=1)
```


## 5. A close look at columns `v_call`, `d_call`, and `j_call`

Let's verify that the Kymouse heavy-chain sequences align to human V, D, and J alleles:
```r
# extract_suffix() assumes suffixes of length 3, e.g. "_Hs"/"_Mm":
extract_suffix <- function(x) {nc <- nchar(x); factor(substr(x, nc-2, nc), levels=c("_Hs", "_Mm"))}

table(extract_suffix(AIRR_df$v_call))
#  _Hs  _Mm 
# 3950    0 

table(extract_suffix(AIRR_df$d_call))
#  _Hs  _Mm 
# 3638  206 

table(extract_suffix(AIRR_df$j_call))
#  _Hs  _Mm 
# 3950    0 
```

As expected, all Kymouse heavy-chain sequences align to human V and J alleles.
However, even though most also align to human D alleles, a small fraction (less than 6%) align to
mouse D alleles instead.

One possible explanation for this is that 206 Kymouse BCR sequences got somehow erroneously assigned to a mouse D allele because these alleles are too similar to an existing human D allele, so IgBLAST called the mouse D allele instead of the human D allele.


## 6. A close look at the nucleotide sequences of the called vs uncalled mouse D alleles

### Load the nucleotide sequences of the mouse D alleles

Note that the hybrid _germline database_ used for the analysis contains 48 human D alleles and 61 mouse D alleles: 
```r
table(extract_suffix(names(load_germline_sequences(db_name, region_types="D"))))
# _Hs _Mm 
#  48  61
```

Of the 61 mouse D alleles in the hybrid _germline database_, 24 are called by the 206 Kymouse BCR sequences:
```r
called_mouse_D_allele_names <- unique(grep("_Mm$", AIRR_df$d_call, value=TRUE))
length(called_mouse_D_allele_names)
# [1] 24
```
This leaves 37 mouse D alleles uncalled.

Let's load the nucleotide sequences of the called and uncalled mouse D alleles in two DNAStringSet objects:
```r
called_mouse_D_allele_names <- sub("_Mm", "", called_mouse_D_allele_names)
mouse_D_alleles <- load_germline_sequences(db_name2, region_types="D")
uncalled_mouse_D_allele_names <- setdiff(names(mouse_D_alleles), called_mouse_D_allele_names)

called_mouse_D_alleles <- mouse_D_alleles[called_mouse_D_allele_names]
called_mouse_D_alleles
# DNAStringSet object of length 24:
#      width seq                                              names               
#  [1]    17 GGCACAGCTCGGGCTAC                                IGHD3-1*01
#  [2]    17 GGGACAGCTAGGGCTGT                                IGHD3-3*01
#  [3]    11 CTAACTGGGAC                                      IGHD4-1*01
#  [4]    29 AGGCAGCTAGCCTCTGCAGTGCCACAACC                    IGHD6-1*01
#  [5]    17 TCTACTATGGTAACTAC                                IGHD2-1*01
#  ...   ... ...
# [20]    29 AGGCAGCTAGTCTCTGCAGTGCCACAACC                    IGHD6-2*01
# [21]    17 TCTACTATGATTACGAC                                IGHD2-4*01
# [22]    17 CCTACTATAGGTACGAC                                IGHD2-14*01
# [23]    17 CCTAGTATGGTAACTAC                                IGHD2-10*02
# [24]    10 GAATACCTAC                                       IGHD5-10*01

uncalled_mouse_D_alleles <- mouse_D_alleles[uncalled_mouse_D_allele_names]
uncalled_mouse_D_alleles
# DNAStringSet object of length 37:
#      width seq                                              names               
#  [1]    17 CCTAGTATGGTAACTAC                                IGHD2-11*01
#  [2]    17 CCTACTATGGTAACTAC                                IGHD2-11*02
#  [3]    26 CCTACTATAGTTACTATAGTTACGAC                       IGHD2-12*01
#  [4]    17 CCTACTATAGTTACGAC                                IGHD2-15*01
#  [5]    17 TCTATGATGGTTACTAC                                IGHD2-3*01
#  ...   ... ...
# [33]    29 AGGCAGCTAGCCTATGCAGTGCCACAACC                    IGHD6-6*01
# [34]    29 AGGCAGCTAGCCTCTGCAGTGCCACAACC                    IGHD6-7*01
# [35]    29 AGGCAGCTAGACTCTGCAGTGCCACAACC                    IGHD6-7*02
# [36]    29 AGGCAGCTAGCCTCTGCAGTGCCACAACC                    IGHD6-8*01
# [37]    29 AGGCAGCTAGCCTCTGCAGTGCCACAACC                    IGHD6-9*01
```

Question: How close are the 24 called mouse D alleles to the human D alleles? Do they tend to be closer than the 37 uncalled mouse D alleles?

### Compute the Levenshtein distance from each mouse D allele to its closest human D allele

Load the nucleotide sequences of the 48 human D alleles:
```r
human_D_alleles <- load_germline_sequences(db_name1, region_types="D")
```

Compute two Levenshtein distance matrices: one between the 24 called mouse D alleles and the human D alleles,
and one between the 37 uncalled mouse D alleles and the human D alleles:
```r
levmat1 <- adist(as.character(called_mouse_D_alleles), as.character(human_D_alleles))
levmat2 <- adist(as.character(uncalled_mouse_D_alleles), as.character(human_D_alleles))
```

Levenshtein distance from each mouse D allele to its closest human D allele:
```r
library(matrixStats)

## From each called mouse D allele to its closest human D allele:
lev1 <- rowMins(levmat1)
lev1
#   IGHD3-1*01   IGHD3-3*01   IGHD4-1*01   IGHD6-1*01   IGHD2-1*01 IGHD6-1-1*01 
#            6            6            2           14            4           14 
#   IGHD1-1*01  IGHD2-10*01   IGHD1-3*01   IGHD3-2*01   IGHD4-1*02   IGHD1-1*02 
#            8            5            9            7            3            7 
#   IGHD2-2*01   IGHD5-1*01   IGHD2-5*01   IGHD5-9*01  IGHD2-13*01   IGHD1-2*01 
#            5            7            4            8            3            7 
#  IGHD6-11*01   IGHD6-2*01   IGHD2-4*01  IGHD2-14*01  IGHD2-10*02  IGHD5-10*01 
#           14           14            6            6            6            7 

## From each uncalled mouse D allele to its closest human D allele:
lev2 <- rowMins(levmat2)
lev2
#  IGHD2-11*01  IGHD2-11*02  IGHD2-12*01  IGHD2-15*01   IGHD2-3*01   IGHD2-6*01 
#            6            5           12            6            5            4 
#   IGHD2-7*01   IGHD2-8*01   IGHD2-9*01   IGHD2-9*02   IGHD3-2*02 IGHD5-1-1*01 
#            5            4            6            6            7            7 
#  IGHD5-11*01  IGHD5-12*01  IGHD5-13*01  IGHD5-14*01  IGHD5-15*01   IGHD5-2*01 
#            7            7            7            7            7            7 
#   IGHD5-3*01   IGHD5-4*01   IGHD5-5*01   IGHD5-6*01   IGHD5-7*01   IGHD5-8*01 
#            7            7            6            7            7            7 
#   IGHD6-1*02  IGHD6-10*01  IGHD6-12*01 IGHD6-2-1*01 IGHD6-2-1*02   IGHD6-3*01 
#           15           14           14           14           15           14 
#   IGHD6-4*01   IGHD6-5*01   IGHD6-6*01   IGHD6-7*01   IGHD6-7*02   IGHD6-8*01 
#           15           14           14           14           14           14 
#   IGHD6-9*01 
#           14 
```

Average Levenshtein distance to the closest human D allele:
```r
## For the 24 called mouse D alleles:
mean(lev1)
# [1] 7.166667

## For the 37 uncalled mouse D alleles:
mean(lev2)
# [1] 9.216216
```

### Distribution of Levenshtein distance to closest human D allele for the 2 sets of mouse D alleles: called and uncalled

<img width="400" height="400" alt="dist_hist1" src="https://github.com/user-attachments/assets/462130b7-dce9-434d-8381-8ed1fa6de1b9" />

<img width="400" height="400" alt="dist_hist2" src="https://github.com/user-attachments/assets/db6010f9-8307-4ccf-a5f4-12fa38b7833c" />

The two plots above were obtained with:
```r
library(ggplot2)

maxcount <- max(table(lev1), table(lev2))
all_levels <- as.character(0:max(lev1, lev2))
d1 <- factor(lev1, levels=all_levels)
d2 <- factor(lev2, levels=all_levels)

plot_distance_hist <- function(d, maxcount, ytitle)
{
    stopifnot(is.factor(d))
    data <- data.frame(distance=d)
    ggplot(data, aes(x=distance)) +
        geom_bar(fill="steelblue", color="black") +
        coord_cartesian(ylim=c(0, maxcount+1)) +
        scale_x_discrete(limits=levels(d)) +
        labs(x= "Levenshtein distance to closest human D allele", y=ytitle)
}

plot_distance_hist(d1, maxcount, "number of CALLED mouse D alleles")
plot_distance_hist(d2, maxcount, "number of UNCALLED mouse D alleles")
```


## 7. Conclusion

It's not clear that the reason why 206 Kymouse BCR sequences got assigned to a mouse D allele is because these alleles are too similar to an existing human D allele.

Could it be that Kymouse actually still has some mouse D genes i.e. that not all D genes were actually replaced with human D genes when they engineered it?


## 8. igblast_info()/sessionInfo()

**igblast_info():**
```
> igblast_info()
igblast_root:        /home/hpages/.cache/R/igblastr/igblast_roots/1.22.0
igblast_build:       igblast 1.22.0, build Oct 11 2023 16:06:20
igblastn_version:    1.22.0
makeblastdb_version: 2.15.0+
OS/arch:             Linux/x86_64
igblast_organisms:   human, mouse, rabbit, rat, rhesus_monkey
```

**sessionInfo():**
```
> sessionInfo()
R version 4.6.0 (2026-04-24)
Platform: x86_64-pc-linux-gnu
Running under: Ubuntu 24.04.4 LTS

Matrix products: default
BLAS:   /home/hpages/R/R-4.6.0/lib/libRblas.so 
LAPACK: /home/hpages/R/R-4.6.0/lib/libRlapack.so;  LAPACK version 3.12.1

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
 [3] LC_TIME=en_GB              LC_COLLATE=en_US.UTF-8    
 [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
 [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
 [9] LC_ADDRESS=C               LC_TELEPHONE=C            
[11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

time zone: America/Los_Angeles
tzcode source: system (glibc)

attached base packages:
[1] stats4    stats     graphics  grDevices utils     datasets  methods  
[8] base     

other attached packages:
 [1] ggplot2_4.0.3        matrixStats_1.5.0    igblastr_1.3.14     
 [4] Biostrings_2.81.5    Seqinfo_1.3.0        XVector_0.53.0      
 [7] IRanges_2.47.2       S4Vectors_0.51.5     BiocGenerics_0.59.10
[10] generics_0.1.4       tibble_3.3.1        

loaded via a namespace (and not attached):
 [1] xml2_1.6.0          magrittr_2.0.5      grid_4.6.0         
 [4] RColorBrewer_1.1-3  fastmap_1.2.0       R.oo_1.27.1        
 [7] jsonlite_2.0.0      processx_3.9.0      R.utils_2.13.0     
[10] GenomeInfoDb_1.49.1 chromote_0.5.1      ps_1.9.3           
[13] promises_1.5.0      httr_1.4.8          rvest_1.0.5        
[16] UCSC.utils_1.9.0    scales_1.4.0        cli_3.6.6          
[19] rlang_1.3.0         crayon_1.5.3        R.methodsS3_1.8.2  
[22] withr_3.0.3         otel_0.2.0          tools_4.6.0        
[25] dplyr_1.2.1         curl_7.1.0          vctrs_0.7.3        
[28] R6_2.6.1            lifecycle_1.0.5     pkgconfig_2.0.3    
[31] pillar_1.11.1       later_1.4.8         gtable_0.3.6       
[34] glue_1.8.1          Rcpp_1.1.2          tidyselect_1.2.1   
[37] dichromat_2.0-0.1   farver_2.1.2        xtable_1.8-8       
[40] websocket_1.4.4     labeling_0.4.3      compiler_4.6.0     
[43] S7_0.2.2           
```
