# Bytes of a file, whole and cut
read_bytes <- function(path) {
  readBin(path, what = "raw", n = file.size(path))
}

write_gzip <- function(path, lines, envir = parent.frame()) {
  con <- gzfile(path, open = "w")
  writeLines(lines, con)
  close(con)
  read_bytes(path)
}

is_cut <- function(bytes) {
  path <- withr::local_tempfile(fileext = ".gz")
  writeBin(bytes, path)
  is_cut_gzip(path)
}

testthat::test_that("a gzip file that is cut or damaged is found", {
  withr::local_seed(1L)
  path <- withr::local_tempfile(fileext = ".gz")
  lines <- paste("line", sample(1e6, 20000L))
  one <- write_gzip(path, lines)
  small <- write_gzip(path, "x")
  empty <- write_gzip(path, character())
  # As `cat a.gz b.gz` gives
  files <- list(one, small, empty, c(one, small), c(small, one, empty, one))
  for (bytes in files) {
    testthat::expect_false(is_cut(bytes))
    # Filled up with zeros, as `gzip -t` accepts it
    for (zeros in c(1L, 3L, 512L)) {
      testthat::expect_false(is_cut(c(bytes, raw(zeros))))
    }
    # The sizes are in the last four bytes, after a checksum
    n <- length(bytes)
    for (end in unique(pmax(c(n - c(1L, 4L, 8L, 9L), n %/% c(2L, 3L)), 11L))) {
      testthat::expect_true(is_cut(utils::head(bytes, end)))
    }
  }
  for (end in 2:12) {
    testthat::expect_true(is_cut(utils::head(one, end)))
  }
  # The size of the content ends with zeros too, one byte of them or more
  for (n in c(1L, 200L, 256L, 70000L)) {
    bytes <- write_gzip(path, strrep("x", n - 1L))
    testthat::expect_false(is_cut(c(bytes, raw(600L))))
    testthat::expect_true(is_cut(c(utils::head(bytes, -9L), raw(600L))))
  }
  damaged <- one
  damaged[[5000L]] <- xor(damaged[[5000L]], as.raw(1L))
  testthat::expect_true(is_cut(damaged))
  # The size of each part is found wherever the header of the next one lies
  # in the chunks that are read
  size <- sum(nchar(lines) + 1)
  writeBin(c(one, small, one), path)
  testthat::expect_identical(gzip_content_size(path), 2 * size + 2)
  testthat::expect_identical(gzip_inner_sizes(path), c(size, 2))
  testthat::expect_identical(gzip_last_sizes(path)[[1L]], size)
  writeBin(c(small, empty, small, small), path)
  for (chunk in 13:90) {
    testthat::expect_identical(gzip_inner_sizes(path, chunk), c(2, 0, 2))
  }
  writeBin(one, path)
  testthat::expect_identical(gzip_inner_sizes(path), numeric())
  # Data that look like a header, in a file with more than one part
  header <- as.raw(c(0x1f, 0x8b, 0x08, 0, 1, 2, 3, 4, 0, 3))
  stored <- function(bytes) {
    path <- withr::local_tempfile(fileext = ".gz")
    con <- gzfile(path, open = "wb", compression = 0L)
    writeBin(bytes, con)
    close(con)
    read_bytes(path)
  }
  like_one <- c(stored(c(as.raw(1:50), header, as.raw(1:50))), small)
  writeBin(like_one, path)
  testthat::expect_length(gzip_inner_sizes(path), 2L)
  testthat::expect_false(is_cut(like_one))
  testthat::expect_true(is_cut(utils::head(like_one, -4L)))
})

testthat::test_that("a file of bgzip is known by its last part", {
  # A block of bgzip has its length in the header
  block <- function(text) {
    path <- withr::local_tempfile(fileext = ".gz")
    bytes <- write_gzip(path, text)
    body <- bytes[-(1:10)]
    size <- length(body) + 18L - 1L
    c(
      as.raw(c(0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0)),
      charToRaw("BC"),
      as.raw(c(0x02, 0, size %% 256, size %/% 256)),
      body
    )
  }
  blocks <- c(block("##gff-version 3"), block("chr1"), block("chr2"))
  whole <- c(blocks, bgzip_end())
  testthat::expect_length(bgzip_end(), 28L)
  testthat::expect_false(is_cut(whole))
  testthat::expect_false(is_cut(blocks))
  for (cut in c(1L, 10L, 27L, 40L)) {
    testthat::expect_true(is_cut(utils::head(whole, -cut)))
  }
  # With its end, but without the middle: zeros, or a damaged byte
  second <- length(block("##gff-version 3")) + seq_along(block("chr1"))
  for (damage in list(second, second[20L])) {
    bytes <- whole
    bytes[damage] <- as.raw(0L)
    testthat::expect_true(is_cut(bytes))
  }

  # Cut between two blocks, or written by a program that leaves the mark out
  path <- withr::local_tempfile(fileext = ".gff3.gz")
  writeBin(blocks, path)
  testthat::expect_warning(
    assert_complete_file(path),
    "may not be complete",
    class = "isoformic_no_bgzip_end"
  )
  writeBin(whole, path)
  testthat::expect_silent(assert_complete_file(path))
  write_gzip(path, "chr1")
  testthat::expect_silent(assert_complete_file(path))
})

testthat::test_that("a zstd file that is cut is found", {
  # Written by zstd 1.5: "line 1" to "line 60" with a checksum, and 300000
  # times "a" in several blocks without one
  hex <- list(
    lines = paste0(
      "28b52ffd04688d020092c40c0fc0b701b6fc6716d9dd3b252b2ace0d602cf1ac",
      "e8ee54e259d1dda1c4b3a2bbf3c4b3a2bbe3c4b3a2bbd3c4b3a21b348832483b",
      "a810e86e06e0d71012e70318d376ebae45518fad6de55905520a20b7f21e"
    ),
    blocks = paste0(
      "28b52ffda0e09304005400001061610100fbff39c00202001061039f0461"
    )
  )
  is_cut <- function(bytes) {
    path <- withr::local_tempfile(fileext = ".zst")
    writeBin(bytes, path)
    is_cut_zstd(path)
  }
  to_raw <- function(hex) {
    at <- seq(1L, nchar(hex), by = 2L)
    as.raw(strtoi(substring(hex, at, at + 1L), base = 16L))
  }
  # A frame of another program, of three bytes
  skipped <- as.raw(c(0x53, 0x2a, 0x4d, 0x18, 3, 0, 0, 0, 1, 2, 3))
  lines <- to_raw(hex[["lines"]])
  blocks <- to_raw(hex[["blocks"]])
  for (whole in list(lines, blocks, c(lines, skipped, blocks), skipped)) {
    testthat::expect_false(is_cut(whole))
    for (n in unique(round(seq(5, length(whole) - 1L, length.out = 40L)))) {
      # A file can end after a frame
      ends <- identical(whole[seq_len(n)], lines) ||
        identical(whole[seq_len(n)], c(lines, skipped))
      testthat::expect_identical(is_cut(whole[seq_len(n)]), !ends)
    }
  }
  testthat::expect_true(is_cut(c(lines, as.raw(1:9))))
  testthat::expect_false(is_cut(charToRaw("not compressed")))

  path <- withr::local_tempfile(fileext = ".gff3.zst")
  writeBin(utils::head(lines, -20L), path)
  testthat::expect_error(
    prepare_isoformic_annotation(path),
    class = "isoformic_incomplete_file"
  )
})

testthat::test_that("the compression of a file is told by its content", {
  dir <- withr::local_tempdir()
  lines <- readLines(testthat::test_path("testdata", "mini.gff"))
  write_as <- function(name, open) {
    path <- as.character(fs::path(dir, name))
    con <- open(path)
    writeLines(lines, con)
    close(con)
    path
  }
  plain <- function(path) file(path, "w")
  gzip <- function(path) gzfile(path, "w")
  n_tx <- function(path) {
    annot <- suppressMessages(prepare_isoformic_annotation(
      path,
      output_path = withr::local_tempdir()
    ))
    parquet_nrow(annot_file_path(annot, "transcripts"))
  }
  n <- n_tx(write_as("a.gff3", plain))
  testthat::expect_gt(n, 0L)
  # Decompressed by a browser that kept the name, and the other way round
  testthat::expect_identical(n_tx(write_as("b.gff3.gz", plain)), n)
  testthat::expect_identical(n_tx(write_as("c.gff3", gzip)), n)
  testthat::expect_identical(n_tx(write_as("d.gff3.bgz", gzip)), n)

  other <- c(
    bzip2 = write_as("e.gff3.bz2", function(path) {
      bzfile(path, "w", compression = 1L)
    }),
    xz = write_as("f.gff3.xz", function(path) xzfile(path, "w"))
  )
  for (kind in names(other)) {
    testthat::expect_identical(file_compression(other[[kind]]), kind)
    testthat::expect_error(
      n_tx(other[[kind]]),
      kind,
      class = "isoformic_unsupported_compression"
    )
  }
  first_bytes <- function(...) {
    path <- as.character(fs::path(dir, "bytes"))
    writeBin(as.raw(c(...)), path)
    file_compression(path)
  }
  testthat::expect_identical(first_bytes(0x50, 0x4b, 3, 4, 20, 0), "zip")
  testthat::expect_identical(first_bytes(0x50, 0x2a, 0x4d, 0x18, 4), "zstd")
  testthat::expect_identical(first_bytes(0x1f), "none")
  testthat::expect_identical(first_bytes(), "none")
})

testthat::test_that("a file without genes is not an annotation", {
  dir <- withr::local_tempdir()
  path <- as.character(fs::path(dir, "x.gff3"))
  lines <- readLines(testthat::test_path("testdata", "mini.gff"))
  for (content in list(character(), lines[startsWith(lines, "#")])) {
    writeLines(content, path)
    testthat::expect_error(
      suppressMessages(prepare_isoformic_annotation(path, output_path = dir)),
      class = "isoformic_empty_annotation"
    )
  }
  # A copy that ended before it began
  path <- as.character(fs::path(dir, "x.gff3.gz"))
  for (bytes in list(raw(), as.raw(0x1f))) {
    writeBin(bytes, path)
    testthat::expect_error(
      suppressMessages(prepare_isoformic_annotation(path, output_path = dir)),
      class = "isoformic_incomplete_file"
    )
  }
  testthat::expect_length(fs::dir_ls(dir, all = TRUE), 2L)
})

testthat::test_that("a cut file is an error and not a part of an annotation", {
  ext <- function(file) {
    read_bytes(system.file("extdata", file, package = "isoformic"))
  }
  dir <- withr::local_tempdir()
  write_cut <- function(bytes, name) {
    path <- as.character(fs::path(dir, name))
    writeBin(utils::head(bytes, round(0.9 * length(bytes))), path)
    path
  }
  gff <- write_cut(ext("example.gff3.gz"), "cut.gff3.gz")
  fasta <- write_cut(ext("example_transcripts.fa.gz"), "cut.fa.gz")
  table <- write_cut(
    write_gzip(
      withr::local_tempfile(fileext = ".gz"),
      c("id,value", paste0(seq_len(5000L), ",", stats::runif(5000L)))
    ),
    "cut.csv.gz"
  )
  text <- function(lines) {
    write_gzip(withr::local_tempfile(fileext = ".gz"), lines)
  }
  gmt <- write_cut(
    text(paste0("set", 1:200, "\thttp\tgene", 1:200)),
    "cut.gmt.gz"
  )
  quant <- write_cut(
    text(c(
      "Name\tLength\tEffectiveLength\tTPM\tNumReads",
      paste0("tx", 1:500, "\t100\t50\t1\t", 1:500)
    )),
    "quant.sf.gz"
  )
  # Salmon directories, whole but for one file
  salmon <- salmon_uncertainty_fixture()$dirs
  cut_in_place <- function(path) {
    bytes <- read_bytes(path)
    writeBin(utils::head(bytes, -12L), path)
    fs::path_dir(fs::path_dir(path))
  }
  classes <- cut_in_place(
    fs::path(salmon[[1L]], "aux_info", "eq_classes.txt.gz")
  )
  names <- fs::path_dir(cut_in_place(
    fs::path(salmon[[2L]], "aux_info", "bootstrap", "names.tsv.gz")
  ))
  for (call in list(
    function() prepare_isoformic_annotation(gff, output_path = dir),
    function() make_tx_to_gene(gff, output_path = dir),
    function() make_tx_to_gene(fasta),
    function() read_tabular(table),
    function() {
      stream_fasta(fasta, keep = function(name) TRUE, on_record = list)
    },
    function() write_salmon_gentrome(fasta, fasta, dir),
    function() read_gmt(gmt),
    function() read_polya_gff(gff),
    function() read_bootstrap_dir(names),
    function() read_eq_classes(classes),
    function() eq_sample_support(duckdb_connect(), classes),
    function() read_salmon(quant, annot_path = dir)
  )) {
    testthat::expect_error(
      suppressMessages(call()),
      "is not complete",
      class = "isoformic_incomplete_file"
    )
  }
  # Nothing is left that the next call would take for an annotation
  testthat::expect_setequal(
    as.character(fs::path_file(fs::dir_ls(dir, all = TRUE))),
    c("cut.gff3.gz", "cut.fa.gz", "cut.csv.gz", "cut.gmt.gz", "quant.sf.gz")
  )
  # A file that is not compressed is read as it is
  plain <- as.character(fs::path(dir, "plain.gz"))
  writeLines(c(">a", "ACGT"), plain)
  testthat::expect_true(assert_complete_file(plain))
})
