# chevreulProcess 1.7.2

* The human annotation (EnsDb.Hsapiens.v86) is loaded only when it is needed,
  so the package loads faster.
* megadepth is now suggested rather than required. It is needed only to
  convert bam files to bigwig.
* Dropped the unused tidyr dependency.

# chevreulProcess 1.7.1

## Changes that affect results

* `sce_de()` no longer rescales log2 fold changes. Earlier versions reported
  `avg_log2FC` about 1.44 times too large (#1).
* `add_percent_mito()` counts only genes starting with `MT-` (any case).
  Earlier versions also counted genes such as MTOR and MTHFR (#2).

## Bug fixes

* `update_project_db()` keeps projects already in the database (#3).
* `sce_process()` accepts `legacy_settings` (#4).
* Converting human gene symbols to mouse works again (#5).
* Subsetting cells by an uploaded csv works again (#6).
* `sce_de()` offers `binom` in place of the unsupported `bimod` (#7).
* `find_all_markers()` works when only one clustering is present (#8).

# 2024-03-05: Readying for Bioc submission
# 2023-07-27: Updating chevreul with more detailed function documentation
# 2023-06-22: renamed package from seuratTools to chevreul
