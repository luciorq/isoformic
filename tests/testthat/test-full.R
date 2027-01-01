# Full-data tests: real references and external tools. They run only with
# `ISOFORMIC_FULL=true` (see `skip_if_not_full()` in helper-fixtures.R). What
# the user has already is used, and a server that is needed and cannot be
# reached skips the test.

testthat::test_that("GENCODE downloads and prepares into an annotation directory", {
  skip_if_not_full()
  withr::local_options(isoformic.reference_mirrors = user_dirs$cache)
  out <- withr::local_tempdir()
  # The release the package targets (the default of download_reference())
  gff <- skip_if_unreachable(download_reference(
    file_type = "gff",
    output_path = out
  ))
  testthat::expect_true(fs::file_exists(gff))
  annot_dir <- suppressMessages(prepare_isoformic_annotation(
    gff,
    output_path = out
  ))
  testthat::expect_true(is_annotation_dir(annot_dir))
  tx <- read_parquet(fs::path(annot_dir, "annot_data_transcripts.parquet"))
  testthat::expect_gt(nrow(tx), 200000L)
  testthat::expect_true(all(
    c("protein_coding", "retained_intron", "nonsense_mediated_decay") %in%
      tx$transcript_type
  ))
})

testthat::test_that("the servers have the files that the package names", {
  skip_if_not_full()
  testthat::local_mocked_bindings(
    fetch_reference = function(target, ...) target$url
  )
  out <- withr::local_tempdir()
  urls <- vapply(
    known_requests(),
    function(request) {
      do.call(download_reference, c(request, list(output_path = out)))
    },
    character(1L)
  )
  there <- vapply(urls, url_exists, logical(1L))
  testthat::expect_identical(unname(urls[there %in% FALSE]), character())
  testthat::skip_if(
    anyNA(there),
    paste("No answer for", toString(urls[is.na(there)]))
  )
})

testthat::test_that("the release of the package has the frozen files", {
  skip_if_not_full()
  files <- frozen_datasets()$file
  there <- vapply(
    paste0(frozen_release_base("frozen-data"), files),
    url_exists,
    logical(1L)
  )
  # Without them every user builds them from the files of other servers: see
  # "Publish a new version" in data-raw/README.md
  testthat::expect_identical(unname(files[there %in% FALSE]), character())
  testthat::skip_if(anyNA(there), "No answer of GitHub")
})

testthat::test_that("Salmon indexes and quantifies the example transcripts", {
  skip_if_not_full()
  testthat::skip_if_not_installed("condathis")
  testthat::skip_on_os("windows")
  # Salmon of the user, or else installed into the directory of the tests
  if (fs::dir_exists(fs::path(user_dirs$condathis, "envs", "salmon-env"))) {
    withr::local_envvar(
      R_USER_DATA_DIR = fs::path_dir(fs::path_dir(
        user_dirs$condathis
      ))
    )
  }
  installed <- tryCatch(check_env_installed(), error = function(cnd) cnd)
  if (!isTRUE(installed)) {
    channel <- "https://conda.anaconda.org/bioconda/noarch/repodata.json.zst"
    testthat::skip_if_not(isTRUE(url_exists(channel)), "No answer of Bioconda")
    rlang::cnd_signal(installed)
  }
  extdata <- fs::path_package("isoformic", "extdata")
  fasta <- fs::path(extdata, "example_transcripts.fa.gz")
  root <- withr::local_tempdir()

  # Simulate 200 single-end 76 bp reads from each transcript
  fa_lines <- readLines(gzfile(fasta))
  headers <- grepl("^>", fa_lines)
  seqs <- vapply(
    split(fa_lines[!headers], cumsum(headers)[!headers]),
    paste,
    character(1L),
    collapse = ""
  )
  seqs <- seqs[nchar(seqs) >= 100L]
  withr::local_seed(1L)
  reads <- unlist(lapply(seqs, function(s) {
    starts <- sample.int(nchar(s) - 75L, 200L, replace = TRUE)
    substring(s, starts, starts + 75L)
  }))
  fastq <- fs::path(root, "sample.fastq")
  writeLines(
    paste0(
      "@r",
      seq_along(reads),
      "\n",
      reads,
      "\n+\n",
      strrep("I", 76L)
    ),
    fastq
  )

  index <- fs::path(root, "salmon_index")
  suppressMessages(salmon_index(
    fasta_path = fasta,
    index_path = index,
    is_gencode = TRUE,
    num_threads = 2
  ))
  testthat::expect_true(fs::dir_exists(index))

  # Decoy-aware index with a small synthetic decoy (gzipped)
  decoy <- fs::path(root, "decoy.fa.gz")
  decoy_con <- gzfile(decoy, "w")
  writeLines(
    c(
      ">chrDecoy synthetic",
      paste(sample(c("A", "C", "G", "T"), 2000L, replace = TRUE), collapse = "")
    ),
    decoy_con
  )
  close(decoy_con)
  decoy_index <- fs::path(root, "salmon_index_decoy")
  suppressMessages(salmon_index(
    fasta_path = fasta,
    index_path = decoy_index,
    is_gencode = TRUE,
    decoy_fasta = decoy,
    num_threads = 2
  ))
  testthat::expect_true(fs::dir_exists(decoy_index))
  # Salmon records the decoys it indexed
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    decoy_info <- jsonlite::read_json(fs::path(decoy_index, "info.json"))
    testthat::expect_identical(as.integer(decoy_info$num_decoys), 1L)
  }

  quant <- fs::path(root, "sample_quant")
  suppressMessages(salmon_quant(
    input_r1 = fastq,
    index_path = index,
    output_dir = quant,
    num_threads = 2,
    num_gibbs = 5
  ))
  testthat::expect_true(fs::file_exists(fs::path(quant, "quant.sf")))

  annot_dir <- suppressMessages(prepare_isoformic_annotation(
    fs::path(extdata, "example.gff3.gz"),
    output_path = root
  ))
  iso <- suppressMessages(read_salmon(
    c(sample = quant),
    annot_path = annot_dir,
    inferential = TRUE
  ))
  testthat::expect_equal(col_names(iso), "sample")
  testthat::expect_gt(sum(tx_assay(iso, "counts")), 0.9 * length(reads))
})
