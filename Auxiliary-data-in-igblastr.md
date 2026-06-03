## Auxiliary data included in the germline dbs created with install_IMGT_germline_db()


All germline dbs were created with R 4.6.0 and igblastr 1.3.6, using IMGT release 202614-2.


### IMGT germline db for human

The 35 J alleles in `IMGT-202614-2.Homo_sapiens.IGH+IGK+IGL` are fully annotated (i.e. coding frame and CDR3/FWR4 junction are known):

<img width="700" height="781" alt="IMGT_human_J_alleles" src="https://github.com/user-attachments/assets/eb861e6a-6b4c-4357-9ea0-8abadbce70e3" />

Notes:
- 2 alleles (`IGHJ5*04` and `IGKJ4*03`) are not annotated in the auxiliary data shipped with IgBLAST.
- For these 2 alleles, the CDR3/FWR4 junction was determined with `igblastr::compute_auxdata()` (`WGXG`/`FGXG` motif search).

### IMGT germline db for mouse

The 27 J alleles in `IMGT-202614-2.Mus_musculus.IGH+IGK+IGL` are fully annotated:

<img width="700" height="629" alt="IMGT_mouse_J_alleles" src="https://github.com/user-attachments/assets/d3d2a5d7-a800-4c22-993b-29bdc529aa9c" />

Notes:
- 3 alleles (`IGLJ2P*01`, `IGLJ4*01_Mus_spretus`, and `IGLJ5*01_Mus_spretus`) are not annotated in the auxiliary data shipped with IgBLAST.
- For `IGLJ4*01_Mus_spretus` and `IGLJ5*01_Mus_spretus`, the CDR3/FWR4 junction was determined with `igblastr::compute_auxdata()` (`WGXG`/`FGXG` motif search).
- For `IGLJ2P*01`, the CDR3/FWR4 junction was determined with `igblastr::infer_cdr3_ends_via_fwr4_comparisons()`. The function moves a sliding window of 10 amino acids across the allele sequence until it finds a match with one of the already known FWR4 in the set of J alleles. In this case there was a perfect match with the FWR4 of allele `IGLJ3P*01`.


### IMGT germline db for rabbit

The 34 J alleles in `IMGT-202614-2.Oryctolagus_cuniculus.IGH+IGK+IGL` are fully annotated:

<img width="700" height="761" alt="IMGT_rabbit_J_alleles" src="https://github.com/user-attachments/assets/f766b038-a974-4132-b5b0-65343a28ea0b" />

Note that all 34 alleles are also annotated in the auxiliary data shipped with IgBLAST.


### IMGT germline db for rat

14/15 J alleles in `IMGT-202614-2.Rattus_norvegicus.IGH+IGK+IGL` are fully annotated:

<img width="700" height="408" alt="IMGT_rat_J_alleles" src="https://github.com/user-attachments/assets/be3706e0-a5b0-406a-ba96-8b58d170c54d" />

Notes:
- All 15 alleles are also annotated in the auxiliary data shipped with IgBLAST. However, the annotations provided for `IGKJ3*01` are incomplete (the CDR3/FWR4 junction is not reported).
- The CDR3/FWR4 junction for `IGKJ3*01` could not be determined with `igblastr::compute_auxdata()` (`WGXG`/`FGXG` motif search), nor with `igblastr::infer_cdr3_ends_via_fwr4_comparisons()`.


### IMGT germline db for rhesus monkey

The 24 J alleles in `IMGT-202614-2.Macaca_mulatta.IGH+IGK+IGL` are fully annotated:

<img width="700" height="575" alt="IMGT_rhesus_monkey_J_alleles" src="https://github.com/user-attachments/assets/54a143c5-704e-47ac-ac2f-6cd484832ac9" />

Note that all 24 alleles are also annotated in the auxiliary data shipped with IgBLAST.


### sessionInfo()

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
