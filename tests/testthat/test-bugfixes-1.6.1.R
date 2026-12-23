clustered <- small_example_dataset
colData(clustered)[["gene_snn_res.0.6"]] <-
    factor(rep(1:2, length.out = ncol(clustered)))

test_that("sce_de reports scran log2 fold changes unchanged", {
    de <- sce_de(clustered, 1, 2, resolution = 0.6, tests = "t")[["t"]]
    expected <- scran::findMarkers(
        clustered, groups = clustered[["gene_snn_res.0.6"]])[[1]]
    expect_equal(de$avg_log2FC, expected[de$symbol, "summary.logFC"])
})

test_that("sce_de runs every test it offers", {
    for (test in eval(formals(sce_de)$tests)) {
        de <- sce_de(clustered, 1, 2, resolution = 0.6, tests = test)
        expect_named(de, test)
    }
})

test_that("add_percent_mito counts only mitochondrial genes", {
    counts <- matrix(1, nrow = 4, ncol = 3, dimnames = list(
        c("MT-CO1", "MTOR", "MTHFR", "NRL"), paste0("cell", 1:3)))
    object <- SingleCellExperiment(assays = list(counts = counts))
    expect_equal(
        add_percent_mito(object)$subsets_Mito_percent, rep(25, 3))
    rownames(object)[1] <- "mt-Co1"
    expect_equal(
        add_percent_mito(object)$subsets_Mito_percent, rep(25, 3))
})

test_that("update_project_db keeps projects already in the database", {
    root <- withr::local_tempdir()
    projects <- file.path(root, c("a_proj", "b_proj"))
    for (project in projects) {
        dir.create(project)
        file.create(file.path(project, "x.here"))
    }
    create_project_db(root)
    append_to_project_db(projects[1], root)
    update_project_db(projects[2], root)
    expect_setequal(read_project_db(root)$project_name, basename(projects))
})

test_that("sce_process accepts legacy_settings", {
    processed <- sce_process(small_example_dataset, legacy_settings = FALSE)
    expect_s4_class(processed, "SingleCellExperiment")
    expect_true("Phase" %in% colnames(colData(processed)))
})

test_that("convert_human_sce_to_mouse renames genes", {
    converted <- convert_human_sce_to_mouse(tiny_sce)
    expect_equal(dim(converted), dim(tiny_sce))
    expect_true("Nrl" %in% rownames(converted))
    expect_equal(
        rownames(converted)[rownames(tiny_sce) == "NRL"], "Nrl")
})

test_that("subset_by_colData keeps listed cells and their metadata", {
    cells <- colnames(small_example_dataset)[c(20, 3, 7)]
    kept <- small_example_dataset[, sort(c(20, 3, 7))]
    csv <- withr::local_tempfile()
    writeLines(cells, csv)
    subset <- subset_by_colData(csv, small_example_dataset)
    expect_equal(colnames(subset), colnames(kept))
    expect_equal(colData(subset), colData(kept))
    writeLines(c("sample_id", cells), csv)
    expect_equal(colnames(subset_by_colData(csv, small_example_dataset)),
                 colnames(kept))
})

test_that("find_all_markers handles a single clustering", {
    object <- small_example_dataset
    snn <- grepl("_snn_res", colnames(colData(object)))
    colData(object) <- colData(object)[, !snn]
    metadata(object)$markers <- NULL
    object[["gene_snn_res.0.6"]] <- clustered[["gene_snn_res.0.6"]]
    object <- find_all_markers(object)
    expect_named(metadata(object)$markers, "gene_snn_res.0.6")
})
