## Prompt to claude.ai (free plan), on Nov 18, 2026

Provide a side by side comparison of igblastr (https://github.com/HyrienLab/igblastr) vs IgBLAST.jl (https://github.com/mashu/IgBLAST.jl). Things to look at: features, ease of use, quality of documentation, and reproducibility of results.


## Claude's answer

I read both READMEs, the igblastr Bioconductor vignette, and the Julia General registry entry for IgBLAST.jl. I didn't read the source, run either tool, or open IgBLAST.jl's Documenter site (mashu.github.io/IgBLAST.jl), so the documentation ratings below are partly inferred.

Both are wrappers around NCBI's `igblastn` binary, not reimplementations. They should give the same alignments for the same IgBLAST version, database and parameters. What differs is everything around the binary.

### Side-by-side comparison

| | **igblastr** (R/Bioconductor) | **IgBLAST.jl** (Julia) |
|---|---|---|
| **Maturity** | 312 commits, in Bioconductor, citable with a DOI, 5 stars. | 37 commits, registered at v0.0.9 (Aug 2026), 3 stars. |
| **IgBLAST install** | `install_igblast()` downloads NCBI's pre-compiled build. Alternatively, point `IGBLAST_ROOT` at an existing install. | Installed automatically on first `using IgBLAST`, via Julia artifacts (v1.22.0). |
| **Platforms** | Linux, Windows, Intel Mac and Apple Silicon, per the vignette. | Linux x86_64 and macOS x86_64 only. Apple Silicon is unsupported (Rosetta may work) and Windows is not yet supported. |
| **Germline databases** | Preinstalled OGRDB databases (human, mouse, rainbow trout, rhesus monkey). It can also install IMGT/V-QUEST releases by release ID, and custom databases from your own FASTA. | You supply V/D/J FASTA files yourself. There is no built-in database download or management. |
| **Internal and aux data** | Generates them automatically for V and J alleles, which helps for organisms IgBLAST doesn't support natively. | The aux file is optional and you pass your own. |
| **Query types** | `igblastn()` for nucleotides. | IgBLASTn and IgBLASTp, via multiple dispatch. |
| **Constant regions** | Preinstalled IMGT C-region databases, selectable with `use_c_region_db()`. | Not mentioned in the README. |
| **Post-processing** | Result parsing utilities, `percent_mutation()`, `igbrowser()` for browser visualization, and OAS download and prep helpers. Output is AIRR-style. | None documented. It runs IgBLAST and writes a TSV. Gzip input and output is handled on the Julia side. |
| **Performance helpers** | Not documented in what I read. | `command()` exposes the raw NCBI command for clean timing, and `num_threads` is supported. |
| **Dependencies** | R/Bioconductor. | Julia, with a small dependency tree (16 packages). |

### Ease of use

**igblastr** has a longer setup: install IgBLAST, install and select a germline database, optionally select a C-region database, then call `igblastn()`. In return, it handles the fiddly parts (building BLAST databases, generating annotations) and has a state model (`list_germline_dbs()`, `use_germline_db()`). That suits R users who want to start from "human, IMGT release X".

**IgBLAST.jl** is much simpler and more explicit. After `Pkg.add`, you build `VDJGermlines` from three FASTA files and call `prepare(...) do ig; ig("query.fasta", "output.tsv") end`. The BLAST databases are temporary and cleaned up when the block exits. This is tidy for scripted pipelines, but you must source and format the germline FASTAs and know which `organism` and `domain_system` parameters to use.

### Documentation

- **igblastr:** This is the stronger of the two. It has a full vignette with worked examples, man pages, a NEWS file, an issue tracker and Bioconductor build reports. The README is candid about a known bug (see below).
- **IgBLAST.jl:** The README is clear and has working examples, a platform table and a licensing note. A Documenter site exists, but I didn't evaluate it. It has no vignette-style tutorial, and nothing I saw covers where to get germline FASTAs or how results should be interpreted downstream.

### Reproducibility

- **igblastr:** The database names include the source and release, such as `_OGRDB.human.IGH+IGK+IGL.202605`, and IMGT releases are selectable by ID. That is good for recording provenance. Bioconductor versioning and the DOI also help. There are two caveats:
  - `install_igblast()` pulls NCBI's "LATEST" build, so the IgBLAST version isn't pinned unless you manage it.
  - The README warns that Bioconductor 3.22's frozen version (1.0.23) generates incorrect internal data for rhesus monkey and other IMGT organisms. Check your version if you're using IMGT databases.
- **IgBLAST.jl:** The IgBLAST version is pinned through `Artifacts.toml`, so results are tied to v1.22.0 by default. Together with Julia's Project and Manifest files, that is a solid reproducibility story. Database provenance is entirely on you, though, because the package keeps no record of which germline release you used. The package is also at 0.0.x, and v0.0.9 included an API overhaul, so expect breaking changes.

### Which to choose

- **igblastr:** Choose it for an R/Bioconductor workflow, for non-model organisms, when you want managed IMGT/OGRDB databases, or when you want parsing and visualization included.
- **IgBLAST.jl:** Choose it for a Julia pipeline on Linux or Intel Mac, where you already have curated germline FASTAs and want a thin, pinned, scriptable wrapper.

### Sources

- igblastr: https://github.com/HyrienLab/igblastr and https://bioconductor.org/packages/igblastr
- IgBLAST.jl: https://github.com/mashu/IgBLAST.jl