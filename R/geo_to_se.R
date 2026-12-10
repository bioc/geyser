#' Build a geyser-ready SummarizedExperiment from NCBI-generated GEO RNA-seq counts
#'
#' @description
#' Downloads the NCBI-generated RNA-seq matrices for a GEO Series (raw counts,
#' and optionally TPM / FPKM), the NCBI gene annotation, and the GEO sample
#' metadata, and returns a \code{SummarizedExperiment} that opens in
#' \code{geyser()} pre-configured (Symbol as feature, TPM as assay).
#' See \url{https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html}.
#'
#' Files are read from the NCBI FTP site, e.g.
#' \preformatted{
#' https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE115nnn/GSE115828_raw_counts_GRCh38.p13_NCBI.tsv.gz
#' https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE115nnn/GSE115828_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz
#' https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/Human.GRCh38.p13.annot.tsv.gz
#' }
#'
#' @param gse Character. GEO Series accession, e.g. "GSE115828".
#' @param build Character. Genome build used in the NCBI file names.
#' @param assays Character. Any of "counts", "TPM", "FPKM" ("counts" is always loaded).
#' @param annotation_columns Character. NCBI annotation columns to keep in rowData.
#'
#' @return A \code{SummarizedExperiment}.
#'
#' @export
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom S4Vectors DataFrame metadata<-
#' @importFrom utils download.file read.delim head
#'
#' @examples
#' if (interactive()) {
#'   se <- geo_to_se("GSE115828")
#'   geyser(se, "GSE115828")
#' }
geo_to_se <- function(gse,
                      build = "GRCh38.p13",
                      assays = c("counts", "TPM", "FPKM"),
                      annotation_columns = c("Symbol", "Description", "GeneType",
                                             "EnsemblGeneID")) {
  stopifnot(grepl("^GSE[0-9]+$", gse))
  assays <- unique(c("counts", match.arg(assays, several.ok = TRUE)))
  urls <- .ncbi_urls(gse, build, assays)
  
  # ---- Assays -----------------------------------------------------------------
  mats <- lapply(urls[assays], function(u) {
    df <- .read_remote_tsv(u)
    m <- as.matrix(df[, -1])
    rownames(m) <- as.character(df$GeneID)
    m
  })
  for (a in setdiff(assays, "counts")) {
    mats[[a]] <- mats[[a]][rownames(mats$counts), colnames(mats$counts)]
  }
  storage.mode(mats$counts) <- "integer"
  keep <- rowSums(mats$counts) > 0                 # drop genes never detected
  mats <- lapply(mats, function(m) m[keep, , drop = FALSE])
  
  # ---- rowData ----------------------------------------------------------------
  annot <- .read_remote_tsv(urls[["annotation"]], quote = "")
  annot <- annot[match(rownames(mats$counts), annot$GeneID),
                 intersect(annotation_columns, colnames(annot)), drop = FALSE]
  rownames(annot) <- rownames(mats$counts)
  
  # ---- colData ----------------------------------------------------------------
  col_df <- .geo_coldata(gse, colnames(mats$counts))
  
  # ---- Assemble ---------------------------------------------------------------
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = mats,
    rowData = S4Vectors::DataFrame(annot, check.names = FALSE),
    colData = S4Vectors::DataFrame(col_df, check.names = FALSE)
  )
  groupings <- .guess_groupings(col_df)
  S4Vectors::metadata(se) <- list(
    source = "NCBI-generated RNA-seq counts (GEO, BETA)",
    gse = gse,
    genome_build = build,
    file_urls = as.list(urls),
    retrieved = as.character(Sys.Date()),
    note = "Rows are NCBI Gene IDs; 'counts' are raw, use TPM/FPKM to compare samples.",
    geyser_config = Filter(Negate(is.null), list(
      feature_col = "Symbol",
      slot = if ("TPM" %in% assays) "TPM" else "counts",
      groupings = if (length(groupings)) groupings,
      color_by = if (length(groupings)) groupings[1]
    ))
  )
  se
}

# ---- Internal helpers --------------------------------------------------------

# Named vector of NCBI FTP URLs: requested assays + "annotation"
.ncbi_urls <- function(gse, build, assays) {
  ftp <- "https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/"
  stub <- sub("[0-9]{1,3}$", "nnn", gse)          # GSE115828 -> GSE115nnn
  organism <- if (grepl("^GRCm", build)) "Mouse" else "Human"
  file_names <- c(counts = sprintf("%s_raw_counts_%s_NCBI.tsv.gz", gse, build),
                  TPM    = sprintf("%s_norm_counts_TPM_%s_NCBI.tsv.gz", gse, build),
                  FPKM   = sprintf("%s_norm_counts_FPKM_%s_NCBI.tsv.gz", gse, build))
  urls <- c(paste0(ftp, stub, "/", file_names[assays]),
            paste0(ftp, "annot/", organism, ".", build, ".annot.tsv.gz"))
  names(urls) <- c(assays, "annotation")
  urls
}

# Download a .tsv.gz to a temp file and read it (read.delim handles gzip)
.read_remote_tsv <- function(url, ...) {
  tmp <- tempfile(fileext = ".tsv.gz")
  on.exit(unlink(tmp))
  utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
  utils::read.delim(tmp, check.names = FALSE, stringsAsFactors = FALSE, ...)
}

# GEO sample metadata via GEOquery (falls back to geo_accession only)
.geo_coldata <- function(gse, samples) {
  if (!requireNamespace("GEOquery", quietly = TRUE)) {
    warning("Install GEOquery for sample metadata.", call. = FALSE)
    return(data.frame(geo_accession = samples, row.names = samples))
  }
  esets <- GEOquery::getGEO(gse, GSEMatrix = TRUE, getGPL = FALSE)
  pd <- dplyr::bind_rows(lapply(esets, Biobase::pData))  # >1 platform -> >1 eset
  .clean_pdata(pd, samples)
}

# Reduce GEOquery pData to informative columns, in `samples` order.
# Keeps title + the parsed characteristics columns GEOquery names "<key>:ch1",
# drops constant columns, and makes names snake_case (safe for Shiny input IDs).
.clean_pdata <- function(pd, samples) {
  pd <- as.data.frame(pd)
  pd <- pd[, c("geo_accession", "title", grep(":ch1$", colnames(pd), value = TRUE)),
           drop = FALSE]
  pd <- pd[match(samples, pd$geo_accession), , drop = FALSE]
  pd$geo_accession <- samples
  rownames(pd) <- samples
  
  n_lvls <- vapply(pd, function(x) length(unique(x)), integer(1))
  pd <- pd[, n_lvls > 1 | colnames(pd) %in% c("geo_accession", "title"), drop = FALSE]
  colnames(pd) <- make.unique(gsub("^_|_$", "", tolower(
    gsub("[^A-Za-z0-9]+", "_", sub(":ch1$", "", colnames(pd))))))
  pd
}

# Up to two columns that actually split samples into groups (2..n-1 levels)
.guess_groupings <- function(df, max_n = 2) {
  cand <- setdiff(colnames(df), c("geo_accession", "title"))
  n_lvls <- vapply(df[cand], function(x) length(unique(x)), integer(1))
  ok <- n_lvls >= 2 & n_lvls < nrow(df)
  utils::head(cand[ok][order(n_lvls[ok])], max_n)
}


#' Map an SRA study (SRP) to its GEO Series and Sample accessions
#'
#' @description
#' Queries the ENA Portal API for every run in an SRA study and returns the
#' SRA accessions alongside their submitter aliases. For studies submitted
#' through GEO, ENA stores the GEO accessions as these aliases: the GEO Series
#' (GSE) in \code{study_alias} and the GEO Sample (GSM) in
#' \code{experiment_alias} and/or \code{sample_alias}. Use the GSE with
#' \code{\link{geo_to_se}} and the GSMs to match its columns.
#'
#' @details
#' Studies that were submitted directly to SRA, ENA or dbGaP (not through GEO)
#' have no GEO accessions; their alias columns hold other submitter
#' identifiers. Check that a value starts with "GSE" or "GSM" before using it.
#' There is one row per run (SRR), so an experiment sequenced across several
#' runs appears more than once.
#'
#' Requires internet access to \url{https://www.ebi.ac.uk/ena/portal/api/}.
#'
#' @param srp Character. A single SRA study accession, e.g. "SRP151763".
#'
#' @return A \code{data.frame} with one row per run and columns:
#' \describe{
#'   \item{run_accession}{SRA run (SRR).}
#'   \item{secondary_study_accession}{SRA study (SRP).}
#'   \item{study_alias}{Submitter study alias; the GSE for GEO submissions.}
#'   \item{experiment_accession}{SRA experiment (SRX).}
#'   \item{experiment_alias}{Submitter experiment alias; usually the GSM for GEO submissions.}
#'   \item{secondary_sample_accession}{SRA sample (SRS).}
#'   \item{sample_alias}{Submitter sample alias; often the GSM for GEO submissions.}
#' }
#' Column order follows the ENA response.
#'
#' @seealso \code{\link{geo_to_se}}
#'
#' @export
#' @importFrom utils read.delim
#'
#' @examples
#' if (interactive()) {
#'   map <- srp_to_geo("SRP151763")
#'   unique(map$study_alias)          # GSE accession(s)
#'   head(map$experiment_alias)       # GSM accessions
#' }
srp_to_geo <- function(srp) {
  url <- paste0("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=", srp,
                "&result=read_run&format=tsv&fields=",
                "secondary_study_accession,study_alias,experiment_accession,",
                "experiment_alias,secondary_sample_accession,sample_alias,run_accession")
  read.delim(url, stringsAsFactors = FALSE)
}
