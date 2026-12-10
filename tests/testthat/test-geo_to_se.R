# Tests for geo_to_se(). Offline tests mock the two functions that touch the
# network (.read_remote_tsv and .geo_coldata). The one live test downloads a
# small Series and only runs when GEYSER_NETWORK_TESTS=true.

# ---- Fixtures in NCBI file layout --------------------------------------------

fake_counts <- function() {
  data.frame(GeneID = c(1, 2, 3, 4),
             GSM1 = c(10, 0, 0, 5), GSM2 = c(20, 1, 0, 6),
             GSM3 = c(30, 2, 0, 7), GSM4 = c(40, 3, 0, 8),
             check.names = FALSE)
}

# Same values scaled, but rows reversed and columns shuffled, to test alignment
fake_norm <- function(scale) {
  cnt <- fake_counts()
  df <- cnt[4:1, c("GeneID", "GSM3", "GSM1", "GSM4", "GSM2")]
  df[, -1] <- df[, -1] * scale
  df
}

fake_annot <- function() {
  data.frame(GeneID = c(1, 2, 3),          # gene 4 deliberately absent
             Symbol = c("RHO", "RPE65", "ABCA4"),
             Description = c("rhodopsin", "retinoid isomerohydrolase", "ABC transporter"),
             GeneType = "protein-coding",
             EnsemblGeneID = c("ENSG00000163914", "ENSG00000116745", "ENSG00000198691"),
             GOFunction = "long GO text")
}

fake_pdata <- function() {
  data.frame(
    title = paste("sample", c(4, 2, 1, 3, 5)),
    geo_accession = c("GSM4", "GSM2", "GSM1", "GSM3", "GSM5"),   # shuffled + extra
    source_name_ch1 = "eye",
    characteristics_ch1 = "cell type: RPE",
    `cell type:ch1` = c("Retina", "RPE", "RPE", "Retina", "RPE"),
    `treatment:ch1` = c("b", "b", "a", "a", "a"),
    `organism:ch1` = "Homo sapiens",                              # constant
    `age (yrs):ch1` = c("70", "71", "72", "73", "74"),            # all unique
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

# Mock downloads by URL; record which URLs were requested
mock_ncbi <- function(env = parent.frame()) {
  requested <- character(0)
  local_mocked_bindings(
    .read_remote_tsv = function(url, ...) {
      requested <<- c(requested, url)
      if (grepl("annot", url)) return(fake_annot())
      if (grepl("_TPM_", url)) return(fake_norm(100))
      if (grepl("_FPKM_", url)) return(fake_norm(1000))
      fake_counts()
    },
    .geo_coldata = function(gse, samples) .clean_pdata(fake_pdata(), samples),
    .env = env
  )
  function() requested
}

# ---- URL construction ----------------------------------------------------------

test_that(".ncbi_urls matches the real NCBI FTP layout", {
  u <- .ncbi_urls("GSE115828", "GRCh38.p13", c("counts", "TPM", "FPKM"))
  base <- "https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/"
  expect_identical(names(u), c("counts", "TPM", "FPKM", "annotation"))
  expect_identical(unname(u), c(
    paste0(base, "GSE115nnn/GSE115828_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
    paste0(base, "GSE115nnn/GSE115828_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz"),
    paste0(base, "GSE115nnn/GSE115828_norm_counts_FPKM_GRCh38.p13_NCBI.tsv.gz"),
    paste0(base, "annot/Human.GRCh38.p13.annot.tsv.gz")
  ))
})

test_that(".ncbi_urls builds GEO stub folders for short accessions", {
  expect_match(.ncbi_urls("GSE1234", "GRCh38.p13", "counts")[["counts"]], "/GSE1nnn/GSE1234_")
  expect_match(.ncbi_urls("GSE123", "GRCh38.p13", "counts")[["counts"]], "/GSEnnn/GSE123_")
})

test_that(".ncbi_urls uses the Mouse annotation for GRCm builds", {
  u <- .ncbi_urls("GSE100001", "GRCm39", "counts")
  expect_match(u[["annotation"]], "/annot/Mouse\\.GRCm39\\.annot\\.tsv\\.gz$")
})

# ---- geo_to_se (offline) ---------------------------------------------------------

test_that("geo_to_se rejects malformed accessions", {
  expect_error(geo_to_se("SRP151763"))
  expect_error(geo_to_se("GSE"))
})

test_that("geo_to_se returns a SummarizedExperiment with aligned assays", {
  mock_ncbi()
  se <- geo_to_se("GSE115828")

  expect_s4_class(se, "SummarizedExperiment")
  expect_identical(SummarizedExperiment::assayNames(se), c("counts", "TPM", "FPKM"))
  expect_identical(colnames(se), paste0("GSM", 1:4))
  expect_type(SummarizedExperiment::assay(se, "counts"), "integer")

  # TPM/FPKM fixtures were shuffled; after alignment they equal scaled counts
  cnt <- SummarizedExperiment::assay(se, "counts")
  expect_equal(unname(SummarizedExperiment::assay(se, "TPM")), unname(cnt) * 100)
  expect_equal(unname(SummarizedExperiment::assay(se, "FPKM")), unname(cnt) * 1000)
})

test_that("geo_to_se drops genes with zero counts in every sample", {
  mock_ncbi()
  se <- geo_to_se("GSE115828")
  expect_identical(rownames(se), c("1", "2", "4"))
})

test_that("geo_to_se only downloads requested assays (counts always)", {
  requested <- mock_ncbi()
  se <- geo_to_se("GSE115828", assays = "TPM")
  expect_identical(SummarizedExperiment::assayNames(se), c("counts", "TPM"))
  expect_false(any(grepl("_FPKM_", requested())))
  expect_true(any(grepl("_raw_counts_", requested())))
})

test_that("rowData holds selected annotation columns matched by GeneID", {
  mock_ncbi()
  rd <- SummarizedExperiment::rowData(geo_to_se("GSE115828"))
  expect_identical(colnames(rd), c("Symbol", "Description", "GeneType", "EnsemblGeneID"))
  expect_identical(rd["1", "Symbol"], "RHO")
  expect_true(is.na(rd["4", "Symbol"]))          # gene missing from annotation
})

test_that("colData is cleaned, ordered, and safe for geyser", {
  mock_ncbi()
  cd <- SummarizedExperiment::colData(geo_to_se("GSE115828"))
  expect_identical(rownames(cd), paste0("GSM", 1:4))
  expect_identical(cd$geo_accession, paste0("GSM", 1:4))
  expect_true(all(grepl("^[a-z][a-z0-9_]*$", colnames(cd))))   # syntactic, snake_case
  expect_false(any(grepl("^[0-9]", colnames(cd))))              # geyser requirement
})

test_that("metadata records the source and an embedded geyser_config", {
  mock_ncbi()
  meta <- S4Vectors::metadata(geo_to_se("GSE115828"))
  expect_identical(meta$gse, "GSE115828")
  expect_identical(meta$genome_build, "GRCh38.p13")
  expect_named(meta$file_urls, c("counts", "TPM", "FPKM", "annotation"))

  cfg <- meta$geyser_config
  expect_identical(cfg$feature_col, "Symbol")
  expect_identical(cfg$slot, "TPM")
  expect_identical(cfg$groupings, c("cell_type", "treatment"))
  expect_identical(cfg$color_by, "cell_type")
})

test_that("geyser_config falls back to counts when TPM is not loaded", {
  mock_ncbi()
  cfg <- S4Vectors::metadata(geo_to_se("GSE115828", assays = "counts"))$geyser_config
  expect_identical(cfg$slot, "counts")
})

# ---- Helpers ---------------------------------------------------------------------

test_that(".clean_pdata keeps title and informative :ch1 columns only", {
  pd <- .clean_pdata(fake_pdata(), paste0("GSM", 1:4))
  # source_name_ch1 / characteristics_ch1 dropped; constant organism dropped
  expect_identical(colnames(pd), c("geo_accession", "title", "cell_type",
                                   "treatment", "age_yrs"))
  expect_identical(pd$title, paste("sample", 1:4))
})

test_that(".clean_pdata fills geo_accession for samples without metadata", {
  pd <- .clean_pdata(fake_pdata(), c("GSM1", "GSM9"))
  expect_identical(pd$geo_accession, c("GSM1", "GSM9"))
  expect_true(is.na(pd["GSM9", "title"]))
})

test_that(".guess_groupings picks grouping-like columns, fewest levels first", {
  df <- data.frame(geo_accession = paste0("GSM", 1:6),
                   title = letters[1:6],
                   id = as.character(1:6),                   # all unique: excluded
                   batch = c(1, 1, 2, 2, 3, 3),
                   sex = c("F", "M", "F", "M", "F", "M"),
                   constant = "x")                           # one level: excluded
  expect_identical(.guess_groupings(df), c("sex", "batch"))
  expect_identical(.guess_groupings(df, max_n = 1), "sex")
  expect_identical(.guess_groupings(df[, c("geo_accession", "title")]), character(0))
})

# ---- Live network test (opt-in) ---------------------------------------------------

test_that("geo_to_se downloads a real Series from NCBI", {
  skip_on_cran()
  skip_on_bioc()
  skip_if_not(identical(Sys.getenv("GEYSER_NETWORK_TESTS"), "true"),
              "Set GEYSER_NETWORK_TESTS=true to run network tests")
  skip_if_offline("ftp.ncbi.nlm.nih.gov")

  se <- geo_to_se("GSE164073", assays = "counts")   # 18 samples, small files
  expect_s4_class(se, "SummarizedExperiment")
  expect_true(all(grepl("^GSM", colnames(se))))
  expect_true("Symbol" %in% colnames(SummarizedExperiment::rowData(se)))
  expect_gt(nrow(se), 10000)
})
