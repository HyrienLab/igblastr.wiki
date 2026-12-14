## 1. Introduction

The `combine_germline_dbs()` function in **igblastr** merges two _germline reference libraries_ (germline databases), often from different species or strains such as humanized-mouse or xenograft models. 

Here, we demonstrate this workflow on 33,464 paired heavy- and light-chain BCR sequences (66,928 sequences total) from NCBI WGS projects KJBA01 and KJBB01:
- https://www.ncbi.nlm.nih.gov/Traces/wgs/KJBA01 (33,464 heavy-chain sequences)
- https://www.ncbi.nlm.nih.gov/Traces/wgs/KJBB01 (33,464 light-chain sequences)

These sequences came from Xie et al. (2025):
four humanized knock-in mouse strains expressing germline or near-germline precursors of four HIV-1 broadly neutralizing antibody (bnAb) classes targeting distinct epitopes on the envelope glycoprotein (Env) trimer—BG18 (V3-glycan), PCT64 (V2-apex), VRC01 (CD4-binding site), and 10E8 (membrane-proximal external region)—were engineered with pre-rearranged human heavy-chain sequences alongside either human knock-in or endogenous mouse light chains. B cells from all four strains were co-transferred at low precursor frequency into CD45.1 recipients primed with the cognate germline-targeting immunogens, and antigen-specific CD45.2 cells were recovered after germinal-center entry and affinity maturation. Single-cell B cell receptor (BCR) sequencing generated the paired heavy- and light-chain variable-region sequences deposited in GenBank (paired by record order across KJBA01 and KJBB01).

Below, we build a hybrid human–mouse germline library and use igblastn() to annotate these mixed-species BCR sequences.


## 2. Fetch the BCR sequences to annotate

```r
library(Biostrings)

fasta_files <- c(heavy="KJBA01.1.fsa_nt.gz", light="KJBB01.1.fsa_nt.gz")
fasta_urls <- paste0("https://sra-download.ncbi.nlm.nih.gov/traces/",
                     c("wgs04", "wgs01"), "/wgs_aux/KJ/",
                     c("BA/KJBA01/", "BB/KJBB01/"), fasta_files)

heavy_sequences <- readDNAStringSet(fasta_urls[[1]])
light_sequences <- readDNAStringSet(fasta_urls[[2]])

## 33464 heavy-chain sequences:
length(heavy_sequences)
# [1] 33464

## 33464 light-chain sequences:
length(light_sequences)
# [1] 33464
```


## 3. Analyze the BCR sequences with igblastr

### Load igblastr

```r
library(igblastr)
```

### Create the hybrid germline database

The **igblastr** package includes a set of preinstalled IgBLAST-compatible _germline databases_ for human,
mouse, rainbow trout, and rhesus monkey that were obtained from the OGRDB database (AIRR community):
```r
list_germline_dbs()
#  db_name                                       V  D  J intdata auxdata  
#  _OGRDB.human.IGH+IGK+IGL.202410             342 31 23    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202410.src         354 33 24    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202605             367 31 23    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202605.src         379 33 24    TRUE    TRUE  
#  _OGRDB.mouse.C57BL_6J.IGH+IGK+IGL.202410    196  8 22    TRUE    TRUE  
#  _OGRDB.mouse.CAST_EiJ.IGH+IGK+IGL.202603    184  9 22    TRUE    TRUE  
#  _OGRDB.mouse.LEWES_EiJ.IGH+IGK+IGL.202603   169 11 22    TRUE    TRUE  
#  _OGRDB.mouse.MSM_MsJ.IGH+IGK+IGL.202603     172  9 22    TRUE    TRUE  
#  _OGRDB.mouse.NOD_ShiLtJ.IGH+IGK+IGL.202205  149  9 22    TRUE    TRUE  
#  _OGRDB.mouse.PWD_PhJ.IGH+IGK+IGL.202410     184 10 22    TRUE    TRUE  
#  _OGRDB.rainbow_trout.IGH.202606              81 26 18    TRUE    TRUE  
#  _OGRDB.rhesus_monkey.IGH+IGK+IGL.202602    2294 72 39    TRUE    TRUE  
```

For this analysis, we create a hybrid _germline database_ by combining
_germline databases_ from human and mouse C57BL/6J. Since allele names are not
unique across species, we add suffixes to the human and mouse allele names
to distinguish homologous gene segment and allele names (e.g., `IGHV2-5*01_Hs` vs. `IGHV2-5*01_Mm`):
```r
db_name1 <- "_OGRDB.human.IGH+IGK+IGL.202605"
db_name2 <- "_OGRDB.mouse.C57BL_6J.IGH+IGK+IGL.202410"
db_name <- "comb.OGRDB.human+mouse.IGH+IGK+IGL"
combine_germline_dbs(db_name, db_name1, db_name2, suffix1="_Hs", suffix2="_Mm")
```

Select the new hybrid _germline database_ as the database to use
with `igblastn()`:
```r
use_germline_db(db_name)

list_germline_dbs()
#  db_name                                       V  D  J intdata auxdata  
#  _OGRDB.human.IGH+IGK+IGL.202410             342 31 23    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202410.src         354 33 24    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202605             367 31 23    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202605.src         379 33 24    TRUE    TRUE  
#  _OGRDB.mouse.C57BL_6J.IGH+IGK+IGL.202410    196  8 22    TRUE    TRUE  
#  _OGRDB.mouse.CAST_EiJ.IGH+IGK+IGL.202603    184  9 22    TRUE    TRUE  
#  _OGRDB.mouse.LEWES_EiJ.IGH+IGK+IGL.202603   169 11 22    TRUE    TRUE  
#  _OGRDB.mouse.MSM_MsJ.IGH+IGK+IGL.202603     172  9 22    TRUE    TRUE  
#  _OGRDB.mouse.NOD_ShiLtJ.IGH+IGK+IGL.202205  149  9 22    TRUE    TRUE  
#  _OGRDB.mouse.PWD_PhJ.IGH+IGK+IGL.202410     184 10 22    TRUE    TRUE  
#  _OGRDB.rainbow_trout.IGH.202606              81 26 18    TRUE    TRUE  
#  _OGRDB.rhesus_monkey.IGH+IGK+IGL.202602    2294 72 39    TRUE    TRUE  
#  comb.OGRDB.human+mouse.IGH+IGK+IGL          563 39 45    TRUE    TRUE *
```

Note that the BCR sequences from NCBI projects KJBA01 and KJBB01 are not long enough to reach into the C regions.
Consequently, we will not use any C-region database for this analysis.

### Restrict IgBLAST search to a subset of germline gene segments

The `igblastn` _standalone executable_ in standard IgBLAST allows restricting the search of
the _germline database_ to a set of user-supplied allele names. This feature is also available in **igblastr**
via the `germline_db_[VDJ]_seqidlist` arguments of the `igblastn()` function. Each of these arguments can take a list
of allele names supplied either as a character vector or as the path to a file containing one allele name per line.

We will use this functionality to restrict the annotation of the BCR sequences from project KJBA01 (heavy-chain sequences)
to the heavy-chain human gene segments IGHV1-2, IGHV3-15, and IGHV4-4, while keeping all heavy-chain mouse V gene segments in the search.

To do this, we first construct a character vector that contains the allele names associated with the
human gene segments IGHV1-2, IGHV3-15, and IGHV4-4, together with the mouse V allele names.

All V allele names in a germline db can be obtained with:
```r
all_V_allele_names <- names(load_germline_sequences(db_name, region_types="V"))

extract_suffix <- function(x) {nc <- nchar(x); factor(substr(x, nc-2, nc), levels=c("_Hs", "_Mm"))}

table(extract_suffix(all_V_allele_names))
# _Hs _Mm 
# 367 196
```

Before constructing a restriction list, we define the following helper function:
```r
## A simple helper function to select alleles that belong to the specified gene segments.
select_gene_segments <- function(allele_names, gene_segments)
{
    allele_names[allele2genesegment(allele_names) %in% gene_segments]
}
```

We next use this helper function to select the allele names associated with human gene segments IGHV1-2, IGHV3-15, and IGHV4-4:
```r
gene_segments_of_interest <- c("IGHV1-2", "IGHV3-15", "IGHV4-4")
restricted_V_allele_names <- select_gene_segments(all_V_allele_names, gene_segments_of_interest)
restricted_V_allele_names
#  [1] "IGHV1-2*02_Hs"  "IGHV1-2*04_Hs"  "IGHV1-2*05_Hs"  "IGHV1-2*06_Hs" 
#  [5] "IGHV1-2*07_Hs"  "IGHV3-15*01_Hs" "IGHV3-15*07_Hs" "IGHV4-4*01_Hs" 
#  [9] "IGHV4-4*02_Hs"  "IGHV4-4*03_Hs"  "IGHV4-4*07_Hs"  "IGHV4-4*08_Hs" 
# [13] "IGHV4-4*09_Hs"  "IGHV4-4*10_Hs"
```

Then we complete our restriction list by adding the mouse V allele names to it:
```r
restricted_V_allele_names <- c(restricted_V_allele_names, grep("_Mm$", all_V_allele_names, value=TRUE))
```

We will use `restricted_V_allele_names` in the next section when
annotating the heavy-chain sequences.

### Call igblastn() on the sequences to analyze

```r
## Analyse the heavy-chain sequences (takes about 90 s):
AIRR_heavy_df <- igblastn(heavy_sequences, germline_db_V_seqidlist=restricted_V_allele_names, num_alignments_V=1)

## Sanity check:
table(AIRR_heavy_df$locus)
#   IGH 
# 33464 

## Analyse the light-chain sequences (takes about 90 s):
AIRR_light_df <- igblastn(light_sequences, num_alignments_V=1)

## Sanity check:
table(AIRR_light_df$locus)
#   IGK   IGL 
# 32962   502 
```

N.B.: The timings above are on a Dell XPS 15 laptop with 20 cores and
32 GB of RAM running Linux Ubuntu 26.04.


## 4. Working with the AIRR-formatted tibble returned by igblastn()

### 4.1 About AIRR-formatted tibbles

`AIRR_heavy_df` and `AIRR_light_df` are both tibbles formatted according to the [Rearrangement Schema](https://docs.airr-community.org/en/latest/datarep/rearrangements.html) from the AIRR Standards Working Group.

Each tibble has one row per analyzed sequence and a set of standard columns:
```r
AIRR_heavy_df
## A tibble: 33,464 × 96
#    sequence_id    sequence sequence_aa locus stop_codon vj_in_frame v_frameshift
#    <chr>          <chr>    <chr>       <chr> <lgl>      <lgl>       <lgl>       
#  1 KJBA01000001.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  2 KJBA01000002.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  3 KJBA01000003.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  4 KJBA01000004.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  5 KJBA01000005.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  6 KJBA01000006.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  7 KJBA01000007.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  8 KJBA01000008.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
#  9 KJBA01000009.1 CAGGTGC… QVQLQESGPG… IGH   FALSE      TRUE        FALSE       
# 10 KJBA01000010.1 CAGGTGC… QVQLQGSGPG… IGH   FALSE      TRUE        FALSE       
# # ℹ 33,454 more rows
# # ℹ 89 more variables: productive <lgl>, rev_comp <lgl>, complete_vdj <lgl>,
# #   d_frame <lgl>, v_call <chr>, d_call <chr>, j_call <chr>,
# #   sequence_alignment <chr>, germline_alignment <chr>,
# #   sequence_alignment_aa <chr>, germline_alignment_aa <chr>,
# #   v_alignment_start <int>, v_alignment_end <int>, d_alignment_start <int>,
# #   d_alignment_end <int>, j_alignment_start <int>, j_alignment_end <int>, …
# # ℹ Use `print(n = ...)` to see more rows
```

They have so many columns that it would be beyond the scope of this document to cover them all.
In the next section, we will just show a simple example that illustrates the type of
data extraction that can be performed.

### 4.2 A simple example

Let's extract the V region from each heavy sequence. We'll need to access the following
columns in the `AIRR_heavy_df` tibble for that:
- `sequence`: the input sequences (nucleotides);
- `v_sequence_start`: the 1-based start position of the V region w.r.t. each input sequence;
- `v_sequence_end`: the 1-based end position of the V region w.r.t. each input sequence.

```r
V_regions <- with(AIRR_heavy_df, setNames(substr(sequence, v_sequence_start, v_sequence_end), sequence_id))
```

`V_regions` is a character vector of length 33464 that contains the nucleotide sequence
of the V region for each heavy sequence.

We can put the sequences in a DNAStringSet object from the **Biostrings** package with:
```r
DNAStringSet(V_regions)
# DNAStringSet object of length 33464:
#         width sequence                                      names               
#     [1]   294 CAGGTGCAGCTGCAGGAGTCG...GCCGTGTATTACTGTGCGAGA KJBA01000001.1
#     [2]   294 CAGGTGCAGCTGCAGGAGTCG...GCCGTGTATTATTGTGCGAGA KJBA01000002.1
#     [3]   294 CAGGTGCAGCTGCAGGAGTCG...GCCGTGTATTACTGTGCGAGA KJBA01000003.1
#     [4]   294 CAGGTGCAGCTGCAGGAGTCG...GCCGTGTATTACTGTGCGAGA KJBA01000004.1
#     [5]   294 CAGGTGCAGCTGCAGGAGTCG...GCCGTGTATTACTGTGCGAGA KJBA01000005.1
#     ...   ... ...
# [33460]   293 CAGGTGCAGCTGCAGGAGTCG...CGTGTATTACTGTGCGAGGGA KJBA01033460.1
# [33461]   293 CAGGTGCAGCTGCAGGAGTCG...CGTGTATTACTGTGCGAGGGA KJBA01033461.1
# [33462]   293 CAGGTGCAGCTGCAGGAGTCG...CGTGTATTACTGTGCGAGGGA KJBA01033462.1
# [33463]   293 CAGGTGCAGCTGCAGGAGTCG...CGTGTATTACTGTGCGAGGGA KJBA01033463.1
# [33464]   293 CAGGTGCAGCTGCAGGAGTCG...CGTGTATTACTGTGCGAGGGA KJBA01033464.1
```

Note that the above can also be obtained with `extract_sequence_region()`, a convenience function
provided by the **igblastr** package:
```r
V_regions <- extract_sequence_region(AIRR_heavy_df, region_type="V")  # equivalent to the above
DNAStringSet(V_regions)
```

`extract_sequence_region()` can also be used to extract the amino acid sequence of a region of interest:
```r
extract_sequence_region(AIRR_heavy_df, region_type="V", as.aa=TRUE)
# AAStringSet object of length 33464:
#         width seq
#     [1]    98 QVQLQESGPGLVKPSGTLSLTCAVSGGSISSR...VTISVDKSKNQFSLKLSSVTAADTAVYYCAR
#     [2]    98 QVQLQESGPGLVKPSGTLSLTCAVSGGSISSS...VTISVDKSKNQFSLKLSSVTAADTAVYYCAR
#     [3]    98 QVQLQESGPGLVKPSGTLSLTCAVSGGSISSS...VTISVDKSKNQFSLKLNSVTAADTAVYYCAR
#     [4]    98 QVQLQESGPGLVKPSGTLSLTCAVSGGSISSS...VSISVDKSKNQFSLKLSSVTAADTAVYYCAR
#     [5]    98 QVQLQESGPGLVKPSGTLSLTCAVSGDSINSS...VTISVDKSKNQFSLKLSSVTAADTAVYYCAR
#     ...   ... ...
# [33460]    97 QVQLQESGPGLVKPSETLSLTCPVSGGSISSY...VTISVDTSKNQFSLRLSSVTAADTAVYYCAR
# [33461]    97 QVQLQESGPGLLKPSETLSLTCTVSGGSISTY...VTISVDTSKNQFSLRLSSVTAADTAVYYCAR
# [33462]    97 QVQLQESGPGLVKPSETLSLTCTVSGGSISTY...VTISVDTSKNQFSLKLSSVTAADTAVYYCAR
# [33463]    97 QVQLQESGPGLVKPSETLSLTCTVSGGSISTY...VTISVDTSKNQFSLKLSSVTAADTAVYYCAR
# [33464]    97 QVQLQESGPGLVKPSETLSLTCTVSGGSISSY...VTISVDTSKNQFSLKLNSVTAADTAVYYCAR
```

See `?extract_sequence_region` for more information.

### 4.3 Visualize annotated sequences with igbrowser()

The `igbrowser()` function in **igblastr** can be used to display the annotated BCR sequences
returned by `igblastn()` in a browser.  For each sequence, the V, D, and J regions are shown
as well as the FWR1-4 and CDR1-3 regions.

For example, to display the first five annotated heavy sequences:
```r
igbrowser(AIRR_heavy_df[1:5, ])
```
<div style="overflow-x: auto; white-space: nowrap;">
<img width="2000px" height="250px" style="display: block; max-width: none;" alt="first_five_heavy_sequences_cropped" src="https://github.com/user-attachments/assets/bb4b4df9-e4a5-413c-a44b-e71757fd2c1d" />
</div>

And to display the first five annotated light sequences:
```r
igbrowser(AIRR_light_df[1:5, ])
```
<div style="overflow-x: auto; white-space: nowrap;">
<img width="2000px" height="250px" style="display: block; max-width: none;" alt="first_five_light_sequences_cropped" src="https://github.com/user-attachments/assets/3bde8c98-267c-4910-ad24-a0a99a4b6a01" />
</div>


### 4.4 A close look at columns `v_call`, `d_call`, and `j_call`

#### In `AIRR_heavy_df`

```r
table(extract_suffix(AIRR_heavy_df$v_call))
#   _Hs   _Mm 
# 33460     4 

table(extract_suffix(AIRR_heavy_df$d_call))
#   _Hs   _Mm 
# 32861    78

table(extract_suffix(AIRR_heavy_df$j_call))
#   _Hs   _Mm 
# 33462     2 

```
Almost all heavy chains map to human V and J genes. Most also map to human
D genes, with only a small fraction (about 0.2%) that map to mouse D genes
instead.

#### In `AIRR_light_df`

```r
table(extract_suffix(AIRR_light_df$v_call))
#   _Hs   _Mm 
#  6949 26515 

table(extract_suffix(AIRR_light_df$j_call))
#   _Hs   _Mm 
#  6947 26517
```

Only about 20% of light chains map to human V and J genes.

Now looking at the human/mouse assignment distribution per light-chain locus:
```r
table(AIRR_light_df$locus, extract_suffix(AIRR_light_df$v_call))
#         _Hs   _Mm
#   IGK  6949 26013
#   IGL     0   502
```
All lambda chains and ~79% of kappa chains map to mouse V genes.

```r
table(AIRR_light_df$locus, extract_suffix(AIRR_light_df$j_call))
#         _Hs   _Mm
#   IGK  6947 26015
#   IGL     0   502
```
All lambda chains and ~79% of kappa chains map to mouse J genes.

```r
table(v_call=extract_suffix(AIRR_light_df$v_call),
      j_call=extract_suffix(AIRR_light_df$j_call),
      AIRR_light_df$locus)
# , ,  = IGK
#
#       j_call
# v_call   _Hs   _Mm
#    _Hs  6946     3
#    _Mm     1 26012
#
# , ,  = IGL
#
#       j_call
# v_call   _Hs   _Mm
#    _Hs     0     0
#    _Mm     0   502
```
V- and J-gene assignments originated from the same species for each
light chain sequence (except for 4 kappa chain sequences).


## 5. Precursor classification and knock-in status

We can examine the BCR data set of Xie et al. (2025), introduced above, in
finer detail. Our aim is to assign a knock-in status to each of the 33,464
paired heavy/light-chain sequences. These sequences derive from engineered
naive B cells carrying a pre-recombined human VDJ heavy chain encoding a
bnAb precursor, which subsequently underwent affinity maturation.
Each knocked-in heavy chain belongs to one of four bnAb classes: BG18,
PCT64, VRC01, or 10E8. VRC01-class cells also carry a knocked-in human
light chain; PCT64-class cells may or may not (they are a mixture);
BG18- and 10E8-class cells retain the endogenous mouse light chain.
Xie et al. report that all animals were heterozygous for the knock-ins.
CLK09 mice, for example, therefore carry the human heavy and light chains
on one allele at each locus, retaining a wild-type IGH allele, a wild-type
IGK allele, and both IGL loci intact. We therefore define knock-in status
as the pair (bnAb class, light-chain organism) and determine it in two steps:
(1) assign each heavy chain to the bnAb class whose precursor sequence lies
at the smallest Levenshtein (edit) distance; and (2) assign the light-chain
organism from its V-gene call, obtained by aligning to a combined human and
mouse germline database with igblastr.

1. Precursor reference sequences (heavy chain only):

   Classes: BG18 (via BG18 igl), PCT64 (via PCT64 LMCA), VRC01 (via CLK09 gl), 10E8 (via HuGL18 gl)

   BG18_iGL_HC, PCT64_LMCA_HC, CLK09_gl_HC, and HuGL18_gl_CDR3 are provided in Figure S15 of Xie et al., 2025 supplement. 
   HuGL18_HC is provided by Supplemental Table 1 of Schiffner et al., 2024 ("Human Naive" tab, MPER-018).

   ```r
   ## Class "BG18":
   BG18_iGL_HC   <- "QVQLQESGPGLVKPSGTLSLTCAVSGGSISSSNWWSVRQPPGKGLEWIGEIYHSGSTNYNPSLKSRVTISVDKSKNQFSLKLSSVTAADTAVYYCARNAITIFGVVALGEYYYYGMDVWGQGTTVTVSS"
   ## Class "PCT64":
   PCT64_LMCA_HC <- "EVQLVESGGGLVKPGGSLRLSCAASGFTFSNAWMSWVRQAPGKGLEWVGRIKSKTDGGTTDYAAPVKGRFTISRDDSKNTLYLQMNSLKTEDTAVYYCTTGVETYDFWSGYDDHYYDYYFRDVWGKGTTVTVSS"
   ## Class "VRC01":
   CLK09_gl_HC   <- "QVQLVQSGAEVKKPGASVKVSCKASGYTFTGYYMHWVRQAPGQGLEWMGWINPNSGGTNYAQKFQGRVTMTRDTSISTAYMELSRLRSDDTAVYYCARVEGLWFGEKKTFDIWGQGTMVTVSS"
   ## Class "10E8":
   HuGL18_HC     <- "QVQLQESGPGLVKPSETLSLTCTVSGGSISSYYWSWIRQPPGKGLEWIGYIYYSGSTNYNPSLKSRVTISVDTSKNQFSLKLSSVTAADTAVYYCAREPPYYDFWSGLSMGVGAFDIWGQGTMVTVSS"
   ```

2. Levenshtein distances (heavy chain only):

   We're going to classify based on min Levenshtein distance to precursor
   reference sequences.

   Compute the matrix of Levenshtein distances:
   ```r
   precursor_ref_sequences <- c(
       BG18_iGL=BG18_iGL_HC,
       PCT64_LMCA=PCT64_LMCA_HC,
       CLK09_gl=CLK09_gl_HC,
       HuGL18=HuGL18_HC
   )

   levmat <- adist(AIRR_heavy_df$sequence_aa, precursor_ref_sequences)
   ```
   Note that the `stringdist()` function from package **stringdist**
   provides a more efficient alternative to `adist()`.

   `levmat` is a matrix with one row per heavy BCR sequence and one
   column per precursor reference sequence:
   ```r
   dim(levmat)
   # [1] 33464     4

   levmat[1:10, ]
   #       BG18_iGL PCT64_LMCA CLK09_gl HuGL18
   #  [1,]        3         62       72     28
   #  [2,]        2         62       73     30
   #  [3,]        2         61       74     30
   #  [4,]        5         64       75     31
   #  [5,]        4         62       73     31
   #  [6,]        2         62       73     30
   #  [7,]        2         62       72     30
   #  [8,]        7         61       74     31
   #  [9,]        4         61       73     31
   # [10,]        4         63       73     31
   ``` 

3. Classify heavy-chain BCR sequences from Xie et al. (2025) to their corresponding precursor classes:
   ```r
   ## We use `max.col()` to find the minimum position for each row of the 'levmat' matrix:
   min_idx <- max.col(-levmat, ties.method="first")

   ## Class with the SMALLEST full-length distance (among BG18/PCT64/VRC01/10E8 class precursors):
   min_lev <- colnames(levmat)[min_idx]

   table(min_lev)
   #   BG18_iGL   CLK09_gl     HuGL18 PCT64_LMCA
   #      17274       7432        107       8651

   ## Keep the winning distance value too:
   library(matrixStats)
   min_lev_value <- rowMins(levmat)
   ```
   Note that vectors `min_lev` and `min_lev_value` both have one element per analyzed sequence.

4. Construct the `precursor_classify` tibble:

   We start with the heavy-chain related columns:
   ```r
   precursor_classify <- AIRR_heavy_df[ , c("sequence_id", "sequence_aa")]
   precursor_classify$v_call_heavy <- AIRR_heavy_df$v_call
   precursor_classify$species_heavy <- ifelse(extract_suffix(AIRR_heavy_df$v_call) == "_Hs", "Human", "Mouse")
   precursor_classify$min_lev <- min_lev
   precursor_classify$min_lev_value <- min_lev_value
   ```

   Then we collect the light-chain info of interest:
   ```r
   light_info <- AIRR_light_df[ , "sequence_id"]
   light_info$v_call_light <- AIRR_light_df$v_call
   light_info$species_light <- ifelse(extract_suffix(AIRR_light_df$v_call) == "_Hs", "Human", "Mouse")
   ```

   Add light-chain info to `precursor_classify`:
   ```r
   ## Before we bind the two tibbles, we want to make sure that the rows on both sides form heavy/light pairs:
   Hkey <- sub("KJBA01", "", precursor_classify$sequence_id)
   Lkey <- sub("KJBB01", "", light_info$sequence_id)
   identical(Hkey, Lkey)
   # [1] TRUE

   library(dplyr)  # for bind_cols()
   precursor_classify <- bind_cols(precursor_classify, light_info[ , c("v_call_light", "species_light")])
   ```

**Summary and conclusion:**

```r
write.table(precursor_classify, file="precursor_classify.tsv", sep="\t", quote=FALSE, row.names=FALSE)

## Light-chain v_call species assignment for each classified precursor:
table(precursor_classify$min_lev, precursor_classify$species_light)
#            Human Mouse
# BG18_iGL       3 17271
# CLK09_gl    5931  1501
# HuGL18         1   106
# PCT64_LMCA  1014  7637
```

The distribution of light-chain species calls across precursor classes is broadly consistent with the design of the engineered mice described in Xie et al. (2025). BG18-class cells, which carry no human light-chain knock-in, are called mouse in 17,271 of 17,274 sequences (99.98%), placing an upper bound of ~0.02% on the false-human rate of the species caller. PCT64-class cells, a designed mixture of light-chain knock-in and non-knock-in animals, are called human in 1,014 of 8,651 sequences (11.7%). 

For the VRC01 class (CLK09_gl precursor), where all cells carry a human light-chain knock-in, 5,931 of 7,432 sequences (79.8%) yield a human light chain. We attribute the remaining 1,501 mouse calls to allelic inclusion rather than to failure of the knock-in. Because the antigen sort requires eOD-GT8 binding, and VRC01-class recognition depends on the human light chain, these cells almost certainly co-express both chains; the Genbank deposit retains one contig per chain, so the human partner is not visible. Escape from exclusion is more frequent at light-chain than at heavy-chain loci, and in the κ locus is largely a consequence of receptor editing (Casellas et al. (2007), Pelanda (2014)). Among the murine chains, lambda accounts for 27.8%, roughly sixfold higher than in the unselected murine repertoire, indicating that at least some of these rearrangements arose through receptor editing rather than a single stochastic endogenous rearrangement. This estimate is biased in two opposing directions. The knock-in cassette replaces the Jκ cluster of the targeted allele, leaving each cell with one rearrangement-competent kappa allele and raising lambda usage independently of selection. Conversely, the antigen sort requires a functional human light chain, so cells in which editing fully displaced the knock-in were excluded from the dataset; the observed lambda fraction therefore reflects only editing that failed to run to completion.


## 6. igblast_info()/sessionInfo()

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
R version 4.6.1 (2026-06-24)
Platform: x86_64-pc-linux-gnu
Running under: Ubuntu 26.04.1 LTS

Matrix products: default
BLAS:   /home/hpages/R/R-4.6.1/lib/libRblas.so 
LAPACK: /home/hpages/R/R-4.6.1/lib/libRlapack.so;  LAPACK version 3.12.1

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
 [1] dplyr_1.2.1         matrixStats_1.5.0   igblastr_1.4.3     
 [4] tibble_3.3.1        Biostrings_2.82.0   Seqinfo_1.4.0      
 [7] XVector_0.54.0      IRanges_2.48.0      S4Vectors_0.52.1   
[10] BiocGenerics_0.60.1 generics_0.1.4     

loaded via a namespace (and not attached):
 [1] crayon_1.5.3        vctrs_0.7.4         httr_1.4.9         
 [4] cli_3.6.6           rlang_1.3.0         UCSC.utils_1.10.0  
 [7] jsonlite_2.0.0      xtable_1.8-8        glue_1.8.1         
[10] GenomeInfoDb_1.50.0 lifecycle_1.0.5     compiler_4.6.1     
[13] rvest_1.0.5         pkgconfig_2.0.3     R.oo_1.27.1        
[16] R.utils_2.13.0      R6_2.6.1            tidyselect_1.2.1   
[19] pillar_1.11.1       curl_8.3.0          magrittr_2.0.5     
[22] R.methodsS3_1.8.2   tools_4.6.1         xml2_1.6.0         
```

## References

Xie Z, Wang X, Yan Y, Steichen JM, Ma KM, Cottrell CA, Melzi E, Bottermann M, Villavicencio PM, Rantalainen K, Schiffner T, Warner JE, Weldon SR, Prum T, Ellis-Pugh JR, Torres JL, Jackson AM, Flynn CT, Ozorowski G, Himansu S, Carfi A, Ward AB, Nair U, Schief WR, Batista FD. Simultaneous priming of HIV broadly neutralizing antibody precursors to multiple epitopes by germline-targeting mRNA-LNP immunogens in mouse models. Sci Immunol. 2025 Oct 17;10(112):eadu7961. doi: 10.1126/sciimmunol.adu7961. Epub 2025 Oct 17. PMID: 41105753; PMCID: PMC12784461

Schiffner, T., Phung, I., Ray, R. et al. Vaccination induces broadly neutralizing antibody precursors to HIV gp41. Nat Immunol 25, 1073–1082 (2024). https://doi.org/10.1038/s41590-024-01833-w

Casellas, R., Zhang, Q., Zheng, N. Y., Mathias, M. D., Smith, K., & Wilson, P. C. (2007). Igκ allelic inclusion is a consequence of receptor editing. The Journal of Experimental Medicine, 204(1), 153. https://doi.org/10.1084/jem.20061918

Pelanda R. Dual immunoglobulin light chain B cells: Trojan horses of autoimmunity? Curr Opin Immunol. 2014 Apr;27:53-9. doi: 10.1016/j.coi.2014.01.012. Epub 2014 Feb 15. PMID: 24549093; PMCID: PMC3972342.

