## 1. Introduction

The `combine_germline_dbs()` function in **igblastr** can be used to combine two
existing _germline databases_, typically (but not necessarily) from two different
organisms. This can be useful to analyze BCR sequences from a hybrid organism
like a humanized mouse.

To illustrate this, we're going to analyze BCR sequences from NCBI projects KJBA01 and KJBB01:
- https://www.ncbi.nlm.nih.gov/Traces/wgs/KJBA01 (33464 heavy chain sequences)
- https://www.ncbi.nlm.nih.gov/Traces/wgs/KJBB01 (33464 light chain sequences)

These sequences were generated in a previously described experiment (Xie et al., 2025), summarized as follows:
Germline or near-germline precursors of four HIV-1 broadly neutralizing antibody (bnAb) classes targeting distinct epitopes on the envelope glycoprotein (Env) trimer (BG18/V3-glycan, PCT64/V2-apex, VRC01/CD4bs, 10E8/MPER) were expressed from pre-rearranged heavy-chain knock-ins in four CD45.2 mouse strains (some with a light-chain knock-in, the remainder with endogenous mouse light chains). B cells from all four strains were co-transferred at low precursor frequency into CD45.1 recipients primed with the cognate germline-targeting immunogens, and antigen-specific CD45.2 cells were recovered after germinal-center entry and affinity maturation. Single-cell B cell receptor (BCR) sequencing generated the paired heavy- and light-chain variable-region sequences deposited in GenBank (KJBA01, heavy; KJBB01, light).

The question we'll try to answer below is which loci/genes have been replaced
with human loci/genes, if any.


## 2. Fetch the BCR sequences to analyze

```r
library(Biostrings)

fasta_files <- c(heavy="KJBA01.1.fsa_nt.gz", light="KJBB01.1.fsa_nt.gz")
fasta_urls <- paste0("https://sra-download.ncbi.nlm.nih.gov/traces/",
                     c("wgs04", "wgs01"), "/wgs_aux/KJ/",
                     c("BA/KJBA01/", "BB/KJBB01/"), fasta_files)

heavy_sequences <- readDNAStringSet(fasta_urls[[1]])
light_sequences <- readDNAStringSet(fasta_urls[[2]])

## 33464 heavy chain sequences:
length(heavy_sequences)
# [1] 33464

## 33464 light chain sequences:
length(light_sequences)
# [1] 33464
```


## 3. Analyze the BCR sequences with igblastr

### Load igblastr

```r
library(igblastr)
```

### Create the hybrid germline database

For this analysis, we create a hybrid _germline database_ by combining
_germline databases_ from human and mouse. Note that allele names are not
unique across species, so we add suffixes to the human and mouse allele names
to avoid name clashes (e.g., `IGHV2-5*01_Hs` vs. `IGHV2-5*01_Mm`):
```r
db_name1 <- install_IMGT_germline_db("202614-2", "Homo_sapiens")
db_name2 <- install_IMGT_germline_db("202614-2", "Mus_musculus")
db_name <- "comb.IMGT-202614-2.human+mouse.IGH+IGK+IGL"
combine_germline_dbs(db_name, db_name1, db_name2, suffix1="_Hs", suffix2="_Mm")
```

Select the new hybrid _germline database_ as the database to use
with `igblastn()`:
```r
use_germline_db(db_name)

list_germline_dbs()
#  db_name                                       V   D   J intdata auxdata  
#  _OGRDB.human.IGH+IGK+IGL.202410             342  31  23    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202410.src         354  33  24    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202605             367  31  23    TRUE    TRUE  
#  _OGRDB.human.IGH+IGK+IGL.202605.src         379  33  24    TRUE    TRUE  
#  _OGRDB.mouse.CAST_EiJ.IGH+IGK+IGL.202603    184   9  22    TRUE    TRUE  
#  _OGRDB.mouse.LEWES_EiJ.IGH+IGK+IGL.202603   169  11  22    TRUE    TRUE  
#  _OGRDB.mouse.MSM_MsJ.IGH+IGK+IGL.202603     172   9  22    TRUE    TRUE  
#  _OGRDB.mouse.NOD_ShiLtJ.IGH+IGK+IGL.202205  149   9  22    TRUE    TRUE  
#  _OGRDB.mouse.PWD_PhJ.IGH+IGK+IGL.202410     184  10  22    TRUE    TRUE  
#  _OGRDB.rainbow_trout.IGH.202606              81  26  18    TRUE    TRUE  
#  _OGRDB.rhesus_monkey.IGH+IGK+IGL.202602    2294  72  39    TRUE    TRUE  
#  IMGT-202614-2.Homo_sapiens.IGH+IGK+IGL      730  48  35    TRUE    TRUE  
#  IMGT-202614-2.Mus_musculus.IGH+IGK+IGL      865  61  27    TRUE    TRUE  
#  comb.IMGT-202614-2.human+mouse.IGH+IGK+IGL 1595 109  62    TRUE    TRUE *
```

Note that the BCR sequences from NCBI projects KJBA01 and KJBB01 are not long enough to reach into the C regions
so we're not using any C-region database for this analysis.

### Restrict IgBLAST search to a subset of germline genes

The `igblastn` _standalone executable_ in standard IgBLAST allows one to restrict the search of
the _germline database_ to a set of allele names supplied by the user. This feature is also available in **igblastr**
via the `germline_db_[VDJ]_seqidlist` arguments of the `igblastn()` function. Each of these arguments can take a list
of allele names supplied either as a character vector or as the path to a file containing one allele name per line.

We're going to use this feature to restrict the analysis of the BCR sequences from project KJBA01 (heavy chain sequences)
to human genes IGHV1-2, IGHV3-15, and IGHV4-4, while keeping all mouse V genes in the search.

_@Ollivier, @Mike: We need a sentence or two here to explain/motivate why we're doing this._

To achieve this, we first need to construct a character vector that contains all the allele names associated with
human genes IGHV1-2, IGHV3-15, and IGHV4-4, together with all the mouse V allele names.

All the V allele names in a germline db can be obtained with:
```r
all_V_allele_names <- names(load_germline_sequences(db_name, region_types="V"))

length(all_V_allele_names)
# [1] 1595

head(all_V_allele_names)
# [1] "IGHV1-18*01_Hs" "IGHV1-18*02_Hs" "IGHV1-18*03_Hs" "IGHV1-18*04_Hs"
# [5] "IGHV1-2*01_Hs"  "IGHV1-2*02_Hs" 

tail(all_V_allele_names)
# [1] "IGLV6*03_Mm"             "IGLV7*01_Mm"            
# [3] "IGLV7*02_Mm"             "IGLV8*01_Mus_spretus_Mm"
# [5] "IGLV8*01_Mm"             "IGLV8*02_Mm"            
```

To construct our restriction list, we use a regular expression that specifically matches the
allele names associated with human genes IGHV1-2, IGHV3-15, and IGHV4-4. This approach assumes
that all human V allele names are of the form `<GENE ID>*<ALLELE NUMBER>_Hs`:
```r
restricted_V_allele_names <- grep("^IGHV(1-2|3-15|4-4)\\*.*_Hs$", all_V_allele_names, value=TRUE)
restricted_V_allele_names
#  [1] "IGHV1-2*01_Hs"  "IGHV1-2*02_Hs"  "IGHV1-2*03_Hs"  "IGHV1-2*04_Hs" 
#  [5] "IGHV1-2*05_Hs"  "IGHV1-2*06_Hs"  "IGHV1-2*07_Hs"  "IGHV1-2*08_Hs" 
#  [9] "IGHV3-15*01_Hs" "IGHV3-15*02_Hs" "IGHV3-15*03_Hs" "IGHV3-15*04_Hs"
# [13] "IGHV3-15*05_Hs" "IGHV3-15*06_Hs" "IGHV3-15*07_Hs" "IGHV3-15*08_Hs"
# [17] "IGHV3-15*09_Hs" "IGHV4-4*01_Hs"  "IGHV4-4*02_Hs"  "IGHV4-4*03_Hs" 
# [21] "IGHV4-4*04_Hs"  "IGHV4-4*05_Hs"  "IGHV4-4*06_Hs"  "IGHV4-4*07_Hs" 
# [25] "IGHV4-4*08_Hs"  "IGHV4-4*09_Hs"  "IGHV4-4*10_Hs" 
```

Then we add all the mouse V allele names to the list:
```r
restricted_V_allele_names <- c(restricted_V_allele_names, grep("_Mm$", all_V_allele_names, value=TRUE))
```

We're going to use `restricted_V_allele_names` in the next section when we analyze the heavy chain
sequences.

### Call igblastn() on the sequences to analyze

```r
## Analyse the heavy chain sequences (takes about 3-4 min):
heavy_airr <- igblastn(heavy_sequences, germline_db_V_seqidlist=restricted_V_allele_names,
                       num_alignments_V=1, num_alignments_D=1, num_alignments_J=1)

## Sanity check:
table(heavy_airr$locus)
#   IGH 
# 33464 

## Analyse the light chain sequences (takes about 2-3 min):
light_airr <- igblastn(light_sequences, num_alignments_V=1, num_alignments_D=1, num_alignments_J=1)

## Sanity check:
table(light_airr$locus)
#   IGK   IGL 
# 32962   502 
```


## 4. Working with the AIRR-formatted tibble returned by igblastn()

### About AIRR-formatted tibbles

`heavy_airr` and `light_airr` are tibbles formatted according to the [Rearrangement Schema](https://docs.airr-community.org/en/latest/datarep/rearrangements.html) from the AIRR Standards Working Group.

Each tibble has one row per analyzed sequence and a set of standard columns:
```r
heavy_airr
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
So in the next section we'll just show a simple example that hopefully illustrates the kind of
data extraction that can be performed.

### A simple example

Let's extract the V region from each heavy sequence. We'll need to access the following
columns in the `heavy_airr` tibble for that:
- `sequence`: the input sequences (nucleotides);
- `v_sequence_start`: the 1-based start position of the V region w.r.t. each input sequence;
- `v_sequence_end`: the 1-based end position of the V region w.r.t. each input sequence.

```r
V_regions <- with(heavy_airr, substr(sequence, v_sequence_start, v_sequence_end))
```

`V_regions` is a character vector of length 33464 that contains the nucleotide sequence
of the V region for each heavy sequence.

We can put the sequences in a DNAStringSet object from the **Biostrings** package with:
```r
DNAStringSet(V_regions)
# DNAStringSet object of length 33464:
#         width seq
#     [1]   294 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGCGGACACGGCCGTGTATTACTGTGCGAGA
#     [2]   294 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGCGGACACGGCCGTGTATTATTGTGCGAGA
#     [3]   294 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGCGGACACGGCCGTGTATTACTGTGCGAGA
#     [4]   294 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGCGGACACGGCCGTGTATTACTGTGCGAGA
#     [5]   294 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGCGGACACGGCCGTGTATTACTGTGCGAGA
#     ...   ... ...
# [33460]   293 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGGACACGGCCGTGTATTACTGTGCGAGGGA
# [33461]   293 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGGACACGGCCGTGTATTACTGTGCGAGGGA
# [33462]   293 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGGACACGGCCGTGTATTACTGTGCGAGGGA
# [33463]   293 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGGACACGGCCGTGTATTACTGTGCGAGGGA
# [33464]   293 CAGGTGCAGCTGCAGGAGTCGGGCCCAGGACT...CGGACACGGCCGTGTATTACTGTGCGAGGGA
```

Note that the above can also be obtained with:
```r
V_regions <- extract_sequence_region(heavy_airr, region_type="V")  # equivalent to the above
DNAStringSet(V_regions)
```

`extract_sequence_region()` is a convenience function provided by **igblastr** to extract a region
of interest from a set of analyzed sequences.

It can also be used to extract the amino acid sequence of a region of interest:
```r
extract_sequence_region(heavy_airr, region_type="V", as.aa=TRUE)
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

### Visualize annotated sequences with igbrowser()

The `igbrowser()` function in **igblastr** can be used to display the annotated BCR sequences
returned by `igblastn()` in a browser.  For each sequence, the V, D, and J regions are shown
as well as the FWR1-4 and CDR1-3 regions.

For example, to display the first five annotated heavy sequences:
```r
igbrowser(heavy_airr[1:5, ])
```
<div style="overflow-x: auto; white-space: nowrap;">
<img width="2000px" height="250px" style="display: block; max-width: none;" alt="first_five_heavy_sequences_cropped" src="https://github.com/user-attachments/assets/bb4b4df9-e4a5-413c-a44b-e71757fd2c1d" />
</div>

And to display the first five annotated light sequences:
```r
igbrowser(light_airr[1:5, ])
```
<div style="overflow-x: auto; white-space: nowrap;">
<img width="2000px" height="250px" style="display: block; max-width: none;" alt="first_five_light_sequences_cropped" src="https://github.com/user-attachments/assets/3bde8c98-267c-4910-ad24-a0a99a4b6a01" />
</div>


## 5. A close look at columns `v_call`, `d_call`, and `j_call`

### In `heavy_airr`

```r
extract_suffix <- function(x) {nc <- nchar(x); factor(substr(x, nc-2, nc), levels=c("_Hs", "_Mm"))}

table(extract_suffix(heavy_airr$v_call))
#   _Hs   _Mm 
# 33460     4 

table(extract_suffix(heavy_airr$d_call))
#   _Hs   _Mm 
# 32701   421 

table(extract_suffix(heavy_airr$j_call))
#   _Hs   _Mm 
# 33462     2 

```
Almost all heavy-chain sequences align to human V and J alleles. Most also
align to human D alleles, with only a small fraction (about 1%) aligning to
mouse D alleles instead.

So do we really have enough evidence to support the claim that all IGH
genes in this mouse have been replaced with IGH genes from human?

### In `light_airr`

```r
table(extract_suffix(light_airr$v_call))
#   _Hs   _Mm 
#  6948 26516 

table(extract_suffix(light_airr$j_call))
#   _Hs   _Mm 
#  6947 26517
```

Only about 20% of light-chain sequences align to human V and J alleles.

Now looking at the human/mouse assignment distribution per light chain locus:
```r
table(light_airr$locus, extract_suffix(light_airr$v_call))
#         _Hs   _Mm
#   IGK  6948 26014
#   IGL     0   502

table(light_airr$locus, extract_suffix(light_airr$j_call))
#         _Hs   _Mm
#   IGK  6947 26015
#   IGL     0   502
```

What do we learn from this? That the IGL locus of this mouse was not engineered but
that its IGK locus was "partially" engineered?

### Precursor classification and knock-in status

We now examine the BCR data set of Xie et al. (2025), introduced above, in finer detail. Our aim is to assign a knock-in status to each of the 33,464 paired heavy/light-chain sequences. These sequences derive from engineered naive B cells carrying a pre-recombined human VDJ heavy chain encoding a bnAb precursor, which subsequently underwent affinity maturation. Each knocked-in heavy chain belongs to one of four bnAb classes: BG18, PCT64, VRC01, or 10E8. VRC01-class cells also carry a knocked-in human light chain; PCT64-class cells may or may not; BG18- and 10E8-class cells retain the endogenous mouse light chain. We therefore define knock-in status as the pair (bnAb class, light-chain organism) and determine it in two steps: (1) assign each heavy chain to the bnAb class whose precursor sequence lies at the smallest Levenshtein (edit) distance (the four precursor heavy-chain sequences are reported by Xie et al.); and (2) assign the light-chain organism from its V-gene call, obtained by aligning to a combined human and mouse germline database with igblastr.

```r
# precursor_classify.R

# Classify BCR sequences from Xie_Bastista_2025_multiple_epitope_priming_mouse
# to their corresponding precursor classes and identify their heavy- and light-chain 
# knock-in status.

# if (!require("BiocManager", quietly=TRUE))
#    install.packages("BiocManager")
#  BiocManager::install("igblastr")

library(igblastr)

# if (!has_igblast())
#   install_igblast()

# igblast_info()

list_germline_dbs()

db_name1 <- install_IMGT_germline_db("202614-2", "Homo_sapiens")              # drop in OGRDB HUMAN and C57 Black 6 Mouse here or keep as is
db_name2 <- install_IMGT_germline_db("202614-2", "Mus_musculus")              #  for continuity of previous example
db_name <- "comb.IMGT-202614-2.human+mouse.IGH+IGK+IGL"
combine_germline_dbs(db_name, db_name1, db_name2, suffix1="_Hs", suffix2="_Mm")

use_germline_db(db_name)

query <- "KJBA01.1.fsa_nt_heavy.fasta"

AIRR_heavy_df <- igblastn(query, num_alignments_V=1)    #...about 9 minutes

#--------------

# =============================================================================
# Classify AIRR sequences to germline precursors usign min Levenshtein distance
# Classes: BG18 (via BG18 igl), PCT64 (via PCT64 LMCA), VRC01 (via CLK09 gl), 10E8 (via HuGL18 gl)
# =============================================================================

# ---- Dependencies -----------------------------------------------------------
# install.packages(c("stringdist", "dplyr"))

library(stringdist)
library(dplyr)

# ---- 1. PRECURSOR REFERENCE SEQUENCES (heavy chain only)--------
#  BG18_iGL_HC, PCT64_LMCA_HC, CLK09_gl_HC, and HuGL18_gl_CDR3 are provided in Figure S15
#  in Xie_Bastista_2025 supplement. 
#  HuGL18_HC is provided by Supplemental Table 1 of Schiffner_Schief_2024 (Human Naive tab, MPER-018)

BG18_iGL_HC   <- "QVQLQESGPGLVKPSGTLSLTCAVSGGSISSSNWWSVRQPPGKGLEWIGEIYHSGSTNYNPSLKSRVTISVDKSKNQFSLKLSSVTAADTAVYYCARNAITIFGVVALGEYYYYGMDVWGQGTTVTVSS"  # -> class "BG18"
PCT64_LMCA_HC <- "EVQLVESGGGLVKPGGSLRLSCAASGFTFSNAWMSWVRQAPGKGLEWVGRIKSKTDGGTTDYAAPVKGRFTISRDDSKNTLYLQMNSLKTEDTAVYYCTTGVETYDFWSGYDDHYYDYYFRDVWGKGTTVTVSS"  # -> class "PCT64"
CLK09_gl_HC   <- "QVQLVQSGAEVKKPGASVKVSCKASGYTFTGYYMHWVRQAPGQGLEWMGWINPNSGGTNYAQKFQGRVTMTRDTSISTAYMELSRLRSDDTAVYYCARVEGLWFGEKKTFDIWGQGTMVTVSS"  # -> class "VRC01"
HuGL18_HC     <- "QVQLQESGPGLVKPSETLSLTCTVSGGSISSYYWSWIRQPPGKGLEWIGYIYYSGSTNYNPSLKSRVTISVDTSKNQFSLKLSSVTAADTAVYYCAREPPYYDFWSGLSMGVGAFDIWGQGTMVTVSS" #-- class "10E8"

#---- 1. BUILD PRECURSOR_SCORE_DF (heavy chain only)--------

id_cols <- intersect(
  c("sequence_id", "sequence_aa", "v_call"),
  colnames(AIRR_heavy_df)
)

precursor_score_df <- AIRR_heavy_df[, id_cols, drop = FALSE]

#add heavy-chain v call species column
precursor_score_df <- precursor_score_df %>%
  mutate(
    species_heavy = case_when(
      grepl("_Hs", v_call, fixed = TRUE) ~ "Human",
      grepl("_Mm", v_call, fixed = TRUE) ~ "Mouse",
      TRUE                               ~ NA_character_
    )
  )  %>%
  rename(v_call_heavy = v_call)

#---- 2. LEVENSHTEIN DISTANCES--------
# method = "lv" is the (unweighted) Levenshtein edit distance.
# Full-length heavy-chain comparisons use the sequence_aa column.
precursor_score_df$lev_BG18_iGL   <- stringdist(AIRR_heavy_df$sequence_aa, BG18_iGL_HC,   method = "lv")
precursor_score_df$lev_PCT64_LMCA <- stringdist(AIRR_heavy_df$sequence_aa, PCT64_LMCA_HC, method = "lv")
precursor_score_df$lev_CLK09_gl   <- stringdist(AIRR_heavy_df$sequence_aa, CLK09_gl_HC,   method = "lv")
precursor_score_df$lev_HuGL18     <- stringdist(AIRR_heavy_df$sequence_aa, HuGL18_HC, method = "lv")

#---- 3. CLASSIFICATION ------------------------------------------------------
# Map each full-length distance column to its class label.
full_cols   <- c(lev_BG18_iGL = "BG18_iGL", lev_PCT64_LMCA = "PCT64_LMCA", lev_CLK09_gl = "CLK09_gl", lev_HuGL18 = "HuGL18")
full_mat    <- as.matrix(precursor_score_df[, names(full_cols)])

# min_lev: class with the SMALLEST full-length distance (among BG18/PCT64/VRC01/10E8 class precursors).
min_idx                    <- max.col(-full_mat, ties.method = "first")  # argmin per row
precursor_score_df$min_lev <- unname(full_cols[min_idx])
# keep the winning distance value too.
precursor_score_df$min_lev_value <- full_mat[cbind(seq_len(nrow(full_mat)), min_idx)]

table(precursor_score_df$min_lev)

# ---- 4. LIGHT CHAIN -----------------------------------------------

query <- "KJBB01.1.fsa_nt_light.fasta"

AIRR_light_df <- igblastn(query, num_alignments_V=1)  #...about 9 minutes

# merge v_call from AIRR_light with precursor_score dataframe by prefix-stripped sequence_id

strip5 <- function(x) substring(x, 6)

precursor_score_with_light_df <- precursor_score_df %>%
  mutate(.key = strip5(sequence_id)) %>%
  left_join(
    AIRR_light_df %>%
      transmute(.key = strip5(sequence_id), v_call_light = v_call),
    by = ".key"
  ) %>%
  mutate(
    light_chain_species = case_when(
      grepl("_Hs$", v_call_light) ~ "Human",
      grepl("_Mm$", v_call_light) ~ "Mouse",
      TRUE                        ~ NA_character_
    )
  ) %>%
  select(-.key)


#---- 5. SUMMARY--------

write.table(precursor_score_with_light_df, file = "precursor_classify.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# light-chain v_call species assignment for each classified precursor
table(precursor_score_with_light_df$min_lev, precursor_score_with_light_df$light_chain_species, useNA = "ifany")
```
This yields:
```r
             Human Mouse
  BG18_iGL       2 17272
  CLK09_gl    5931  1501
  HuGL18         1   106
  PCT64_LMCA  1014  7637
```

The distribution of light-chain species calls across precursor classes is broadly consistent with the design of the engineered mice described in Xie et al. (2025). BG18-class cells, which carry no human light-chain knock-in, are called mouse in 17,272 of 17,274 sequences (99.99%), placing an upper bound of ~0.01% on the false-human rate of the species caller. PCT64-class cells, a designed mixture of light-chain knock-in and non-knock-in animals, are called human in 1,014 of 8,651 sequences (11.7%). For the VRC01 class (CLK09_gl precursor), where all cells carry a human light-chain knock-in, 5,931 of 7,432 sequences (79.8%) yield a human light chain. We attribute the remaining 1,501 mouse calls to incomplete allelic exclusion. The knock-in is present on only one of the two chromosomes, so preferential expression of the human light chain depends on the pre-rearranged transgene being transcribed before the endogenous locus completes V–J recombination; the endogenous allele occasionally wins this kinetic race. Escape from exclusion is well documented to be more frequent at light-chain than at heavy-chain loci [cite?].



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
[1] igblastr_1.3.16      Biostrings_2.81.5    Seqinfo_1.3.0       
[4] XVector_0.53.0       IRanges_2.47.2       S4Vectors_0.51.5    
[7] BiocGenerics_0.59.10 generics_0.1.4       tibble_3.3.1        

loaded via a namespace (and not attached):
 [1] jsonlite_2.0.0      compiler_4.6.0      crayon_1.5.3       
 [4] promises_1.5.0      Rcpp_1.1.2          xml2_1.6.0         
 [7] later_1.4.8         fastmap_1.2.0       R6_2.6.1           
[10] curl_7.1.0          GenomeInfoDb_1.49.1 pillar_1.11.1      
[13] R.utils_2.13.0      rlang_1.3.0         websocket_1.4.4    
[16] otel_0.2.0          cli_3.6.6           magrittr_2.0.5     
[19] ps_1.9.3            rvest_1.0.5         processx_3.9.0     
[22] xtable_1.8-8        lifecycle_1.0.5     chromote_0.5.1     
[25] R.methodsS3_1.8.2   R.oo_1.27.1         vctrs_0.7.3        
[28] glue_1.8.1          httr_1.4.8          UCSC.utils_1.9.0   
[31] tools_4.6.0         pkgconfig_2.0.3    
```

## References

Xie Z, Wang X, Yan Y, Steichen JM, Ma KM, Cottrell CA, Melzi E, Bottermann M, Villavicencio PM, Rantalainen K, Schiffner T, Warner JE, Weldon SR, Prum T, Ellis-Pugh JR, Torres JL, Jackson AM, Flynn CT, Ozorowski G, Himansu S, Carfi A, Ward AB, Nair U, Schief WR, Batista FD. Simultaneous priming of HIV broadly neutralizing antibody precursors to multiple epitopes by germline-targeting mRNA-LNP immunogens in mouse models. Sci Immunol. 2025 Oct 17;10(112):eadu7961. doi: 10.1126/sciimmunol.adu7961. Epub 2025 Oct 17. PMID: 41105753; PMCID: PMC12784461

Schiffner, T., Phung, I., Ray, R. et al. Vaccination induces broadly neutralizing antibody precursors to HIV gp41. Nat Immunol 25, 1073–1082 (2024). https://doi.org/10.1038/s41590-024-01833-w

