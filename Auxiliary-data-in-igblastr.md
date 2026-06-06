## 1. Introduction

This document provides a brief overview of what the _auxiliary data_ is about in the context of IgBLAST/**igblastr**, why this data is important, and how the **igblastr** package handles it.

The `install_IMGT_germline_db()` function in the **igblastr** package creates and installs a blast database for germline V, D, and J gene sequences downloaded from IMGT.

All the germline databases below were installed by running:
```r
library(igblastr)
install_IMGT_germline_db("202614-2", "Homo_sapiens", overwrite=TRUE)
install_IMGT_germline_db("202614-2", "Mus_musculus", overwrite=TRUE)
install_IMGT_germline_db("202614-2", "Oryctolagus_cuniculus", overwrite=TRUE)
install_IMGT_germline_db("202614-2", "Rattus_norvegicus", overwrite=TRUE)
install_IMGT_germline_db("202614-2", "Macaca_mulatta", overwrite=TRUE)
```
R 4.6.0 and **igblastr** 1.3.6 (Bioconductor 3.24) were used. See `sessionInfo()` at the end of this document for the details.

Installing the 5 germline databases above should take less than a minute.

Use `list_germline_dbs()` to get the list of germline databases currently installed in **igblastr**'s persistent cache:
```r
list_germline_dbs()
#  db_name                                            V  D  J intdata auxdata
#  _OGRDB.human.IGH+IGK+IGL.202410                  342 31 23    TRUE    TRUE
#  _OGRDB.human.IGH+IGK+IGL.202410.src              354 33 24    TRUE    TRUE
#  _OGRDB.human.IGH+IGK+IGL.202605                  367 31 23    TRUE    TRUE
#  _OGRDB.human.IGH+IGK+IGL.202605.src              379 33 24    TRUE    TRUE
#  _OGRDB.mouse.CAST_EiJ.IGH+IGK+IGL.202603         184  9 22    TRUE    TRUE
#  _OGRDB.mouse.LEWES_EiJ.IGH+IGK+IGL.202603        169 11 22    TRUE    TRUE
#  _OGRDB.mouse.MSM_MsJ.IGH+IGK+IGL.202603          172  9 22    TRUE    TRUE
#  _OGRDB.mouse.NOD_ShiLtJ.IGH+IGK+IGL.202205       149  9 22    TRUE    TRUE
#  _OGRDB.mouse.PWD_PhJ.IGH+IGK+IGL.202410          184 10 22    TRUE    TRUE
#  _OGRDB.rhesus_monkey.IGH+IGK+IGL.202602         2294 72 39    TRUE    TRUE
#  IMGT-202614-2.Homo_sapiens.IGH+IGK+IGL           730 48 35    TRUE    TRUE
#  IMGT-202614-2.Macaca_mulatta.IGH+IGK+IGL         457 49 24    TRUE    TRUE
#  IMGT-202614-2.Mus_musculus.IGH+IGK+IGL           865 61 27    TRUE    TRUE
#  IMGT-202614-2.Oryctolagus_cuniculus.IGH+IGK+IGL  148 11 34    TRUE    TRUE
#  IMGT-202614-2.Rattus_norvegicus.IGH+IGK+IGL      403 37 15    TRUE    TRUE
```
Notes:
- The `_OGRDB.*` databases are _built-in_ databases i.e. they are shipped with the **igblastr** package and therefore always present.
- The `V`, `D`, and `J` columns indicate the number of germline gene alleles stored in the database for each germline gene region.
- The `intdata` and `auxdata` columns indicate whether a database includes its own annotations for the germline V alleles (`intdata`) and germline J alleles (`auxdata`). These annotations consist of reporting the coding frame start position and FWR/CDR boundaries on the V and J sequences. When analyzing BCR or TCR sequences with IgBLAST, the latter needs access to this information in order to annotate the former. In IgBLAST's terminology, the annotations for the germline V and J alleles are called _internal data_ and _auxiliary data_, respectively. As you can see, all the germline databases above include these annotations.

In the rest of this document, we will focus on the _auxiliary data_.


## 2. Auxiliary data

This is what the _auxiliary data_ looks like:
```r
load_auxdata("IMGT-202614-2.Rattus_norvegicus.IGH+IGK+IGL")
#    allele_name coding_frame_start chain_type cdr3_end extra_bps
# 1     IGHJ1*01                  1         JH       21         1
# 2     IGHJ2*01                  1         JH       15         1
# 3     IGHJ3*01                  2         JH       16         1
# 4     IGHJ4*01                  2         JH       19         1
# 5     IGKJ1*01                  1         JK        6         1
# 6   IGKJ2-1*01                  2         JK        7         1
# 7   IGKJ2-2*01                  2         JK        7         1
# 8   IGKJ2-3*01                  2         JK        7         1
# 9     IGKJ3*01                  1         JK       NA         1
# 10    IGKJ4*01                  1         JK        6         1
# 11    IGKJ5*01                  1         JK        6         1
# 12    IGLJ1*01                  1         JL        6         1
# 13    IGLJ2*01                  1         JL        6         1
# 14    IGLJ3*01                  1         JL        6         1
# 15    IGLJ4*01                  1         JL        6         1
```
The important columns are `coding_frame_start` and `cdr3_end`:
- `coding_frame_start` reports the 0-based position of the first nucleotide in the coding frame.
- `cdr3_end` reports the 0-based position of the last nucleotide in the CDR3 region. Having access to this information is critical because it means that the border between the third complementarity-determining region (CDR3) and the fourth framework region (FWR4) is known. In the rest of this document we'll refer to this border as the _CDR3/FWR4 junction_.

### Auxiliary data shipped with IgBLAST

IgBLAST itself provides its own _auxiliary data_ for 5 organisms: human, mouse, rabbit, rat, and rhesus monkey. We'll refer to these organisms as _IgBLAST organisms_. Note that this data consists of `*_gl.aux` files that are shipped with IgBLAST and included in a standard IgBLAST installation.

However, this data doesn't get updated on a regular basis by the NCBI folks, and can be incomplete or out-of-sync with the germline V and J alleles provided by IMGT. This is an important concern and is what motivated the inclusion of **igblastr**-generated _auxiliary data_ in the germline dbs created by `install_IMGT_germline_db()`.

### igblastr-generated auxiliary data

The _auxiliary data_ included in a germline database created with `install_IMGT_germline_db()` is generated as follow:

1. The `coding_frame_start` is obtained from the header lines in the IMGT FASTA files. See `?parse_imgt_fasta_headers` for more information.

2. Using the `coding_frame_start` information, the germline J allele sequences are translated to amino acid sequences.

3. To identify the CDR3/FWR4 junction:

   - First a motif-based approach is used: For human (and most organisms), the FWR4 is expected to start with the `WGXG` and `FGXG` motifs. If we find these motifs on a J allele sequence, then we know where the CDR3/FWR4 junction is. See `?compute_auxdata` for more information.

   - If we didn't find the `WGXG`/`FGXG` motifs in some alleles (unsolved alleles), then we try to identify the CDR3/FWR4 junction with `igblastr::infer_cdr3_ends_via_fwr4_comparisons()`. This is how it works:

     - For each unsolved allele, the function moves a sliding window of 10 amino acids along the allele sequence, and, for each window, it computes the Hamming distance between the sequence in the window and the set of known FWR4 sequences.

     - The "best window" is the window that minimizes this distance.

     - If the "best window" has no more than 2 mismatches with a known FWR4 sequence (Hamming distance <= 2), then it's considered to be the FWR4 of the unsolved allele.

     See `?infer_cdr3_ends_via_fwr4_comparisons` for more information.

4. Last but not least: the **igblastr**-generated _auxiliary data_ is compared with the _auxiliary data_ shipped with IgBLAST (for the J alleles that are annotated in both), and an error is raised if they disagree.

The 4 steps above are performed on-the-fly by `install_IMGT_germline_db()`.


## 3. A close look at some igblastr-generated auxiliary data

In this section we are going to take a close look at the **igblastr**-generated _auxiliary data_ included in the 5 IMGT germline databases that we installed earlier with `install_IMGT_germline_db()`. The function we will use for this is `print_J_alleles()`. See `?print_J_alleles` for more information.

Note that these databases are for _IgBLAST organisms_. This means that IgBLAST provides its own _auxiliary data_ for them. The `also_in_IgBLAST_auxdata` column displayed by `print_J_alleles()` indicates whether an allele is also annotated in the _auxiliary data_ shipped with IgBLAST or not.

### IMGT germline db for human

The 35 J alleles in `IMGT-202614-2.Homo_sapiens.IGH+IGK+IGL` are fully annotated (i.e. coding frame and CDR3/FWR4 junction are known):
```r
db_name <- "IMGT-202614-2.Homo_sapiens.IGH+IGK+IGL"
print_J_alleles(db_name, translate=TRUE)
```
<img width="640" height="664" alt="human_reduced2" src="https://github.com/user-attachments/assets/05394a8a-6481-4286-be6f-b8b047d8957c" />

Notes:
- 2 human J alleles from IMGT (`IGHJ5*04` and `IGKJ4*03`) are not annotated in the _auxiliary data_ shipped with IgBLAST.
- For these 2 alleles, the CDR3/FWR4 junction was identify with `igblastr::compute_auxdata()` (`WGXG`/`FGXG` motif search).

### IMGT germline db for mouse

The 27 J alleles in `IMGT-202614-2.Mus_musculus.IGH+IGK+IGL` are fully annotated:
```r
db_name <- "IMGT-202614-2.Mus_musculus.IGH+IGK+IGL"
print_J_alleles(db_name, translate=TRUE)
```
<img width="640" height="526" alt="mouse_reduced2" src="https://github.com/user-attachments/assets/5fb5161e-6f89-4854-941f-7f7f274a018f" />
<img width="570" height="541" alt="mouse_reduced4" src="https://github.com/user-attachments/assets/2d7a40e3-d7f0-405c-8c10-709ebbcdbc70" />


Notes:
- 3 mouse J alleles from IMGT (`IGLJ2P*01`, `IGLJ4*01_Mus_spretus`, and `IGLJ5*01_Mus_spretus`) are not annotated in the _auxiliary data_ shipped with IgBLAST.
- For `IGLJ4*01_Mus_spretus` and `IGLJ5*01_Mus_spretus`, the CDR3/FWR4 junction was identified with `igblastr::compute_auxdata()` (`WGXG`/`FGXG` motif search).
- For `IGLJ2P*01`, the CDR3/FWR4 junction was identified with `igblastr::infer_cdr3_ends_via_fwr4_comparisons()`. The function moves a sliding window of 10 amino acids along the allele sequence until it finds a match with one of the already known FWR4 in the set of J alleles. In this case there was a perfect match with the FWR4 of allele `IGLJ3P*01`.

### IMGT germline db for rabbit

The 34 J alleles in `IMGT-202614-2.Oryctolagus_cuniculus.IGH+IGK+IGL` are fully annotated:
```r
db_name <- "IMGT-202614-2.Oryctolagus_cuniculus.IGH+IGK+IGL"
print_J_alleles(db_name, translate=TRUE)
```
<img width="640" height="648" alt="rabbit_reduced2" src="https://github.com/user-attachments/assets/f5387192-29da-4058-b821-d8edf51a2367" />

Note that all 34 rabbit J alleles from IMGT are also annotated in the _auxiliary data_ shipped with IgBLAST.

### IMGT germline db for rat

14/15 J alleles in `IMGT-202614-2.Rattus_norvegicus.IGH+IGK+IGL` are fully annotated:
```r
db_name <- "IMGT-202614-2.Rattus_norvegicus.IGH+IGK+IGL"
print_J_alleles(db_name, translate=TRUE)
```
<img width="640" height="320" alt="rat_reduced2" src="https://github.com/user-attachments/assets/9c769d05-898e-49d6-a9e7-6d72e667e5d3" />

Notes:
- All 15 rat J alleles from IMGT are also annotated in the _auxiliary data_ shipped with IgBLAST. However, the annotations provided for `IGKJ3*01` are incomplete (the CDR3/FWR4 junction is not reported).
- The CDR3/FWR4 junction for `IGKJ3*01` could not be identified with `igblastr::compute_auxdata()` (`WGXG`/`FGXG` motif search), nor with `igblastr::infer_cdr3_ends_via_fwr4_comparisons()`.

### IMGT germline db for rhesus monkey

The 24 J alleles in `IMGT-202614-2.Macaca_mulatta.IGH+IGK+IGL` are fully annotated:
```r
db_name <- "IMGT-202614-2.Macaca_mulatta.IGH+IGK+IGL"
print_J_alleles(db_name, translate=TRUE)
```
<img width="640" height="467" alt="rhesus_monkey_reduced2" src="https://github.com/user-attachments/assets/bc1f75a5-a91a-49a5-91da-8887b376a66d" />

Note that all 24 rhesus monkey J alleles from IMGT are also annotated in the _auxiliary data_ shipped with IgBLAST.


## 4. sessionInfo()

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
[1] igblastr_1.3.6      Biostrings_2.81.2   Seqinfo_1.3.0      
[4] XVector_0.53.0      IRanges_2.47.2      S4Vectors_0.51.3   
[7] BiocGenerics_0.59.6 generics_0.1.4      tibble_3.3.1       

loaded via a namespace (and not attached):
 [1] crayon_1.5.3        vctrs_0.7.3         httr_1.4.8         
 [4] cli_3.6.6           rlang_1.2.0         UCSC.utils_1.9.0   
 [7] jsonlite_2.0.0      xtable_1.8-8        glue_1.8.1         
[10] GenomeInfoDb_1.49.1 lifecycle_1.0.5     compiler_4.6.0     
[13] rvest_1.0.5         pkgconfig_2.0.3     R.oo_1.27.1        
[16] R.utils_2.13.0      R6_2.6.1            pillar_1.11.1      
[19] curl_7.1.0          magrittr_2.0.5      R.methodsS3_1.8.2  
[22] tools_4.6.0         xml2_1.5.2         
```
