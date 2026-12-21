## First install and load BiocManager

```r
if (!require("BiocManager", quietly=TRUE))
    install.packages("BiocManager")

library(BiocManager)
```

Loading **BiocManager** should display a message that indicates the version of Bioconductor that you are using.

## Use BiocManager to install igblastr

### If you are using Bioconductor >= 3.23

```r
BiocManager::install("igblastr")
```

This will download and install the latest version of the package from the Bioconductor software repository.

Note that Bioconductor 3.24 was released on November 25, 2026 and is the most recent release. It requires R 4.6.
See <https://bioconductor.org/about/release-announcements/>

### If you are using Bioconductor 3.22 (requires R 4.5)

Please do NOT install **igblastr** from the Bioconductor 3.22 software repository!

Instead, install the package directly from GitHub with:
```r
if (!require("remotes", quietly=TRUE))
    BiocManager::install("remotes")

BiocManager::install("HyrienLab/igblastr@RELEASE_3_24")
```

Here is why:

Bioconductor 3.22 was frozen in April 2026 with the version of **igblastr** included in it being
frozen permanently at 1.0.23. Unfortunately, the `install_IMGT_germline_db()` function included
in this version of **igblastr** is known to generate incorrect internal data for Macaca mulatta
(rhesus monkey) and other IMGT organisms. See <https://github.com/HyrienLab/igblastr/issues/11>
for the details.

This issue has been adressed in the latest version of the package, which the command above
will install.

Alternatively, we strongly recommend that you update your installation to the latest Bioconductor
version (BioC 3.24, requires R 4.6). This will let you install the package with `BiocManager::install("igblastr")`
and keep your installation up-to-date by running `BiocManager::install()` on a regular basis.

### If you are using Bioconductor 3.21 (requires R 4.5)

You need to install **igblastr** directly from GitHub (usually discouraged):
```r
if (!require("remotes", quietly=TRUE))
    BiocManager::install("remotes")

BiocManager::install("HyrienLab/igblastr@RELEASE_3_24")
```
This will install the latest version of the package.

The reason for installing directly from GitHub is because the package was only added to Bioconductor >= 3.22
so cannot be installed from the Bioconductor 3.21 software repository.

Alternatively, like for Bioconductor 3.22 users, we strongly recommend that you update your installation
to Bioconductor 3.24. See above.