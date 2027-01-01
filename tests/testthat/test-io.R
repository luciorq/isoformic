testthat::test_that("write_isoformic can overwrite the directory it was read from", {
  iso <- example_isoformic()
  dir <- withr::local_tempdir()
  out <- file.path(dir, "exp")
  iso <- write_isoformic(iso, out, copy_annotation = TRUE)
  again <- read_isoformic(out)
  # Same directory, with and without copying the annotation
  testthat::expect_no_error(
    again <- write_isoformic(again, overwrite = TRUE, copy_annotation = TRUE)
  )
  testthat::expect_no_error(
    again <- write_isoformic(again, overwrite = TRUE)
  )
  back <- read_isoformic(out)
  testthat::expect_identical(dim(back), dim(iso))
  testthat::expect_true(fs::dir_exists(fs::path(out, "annotation")))
  testthat::expect_length(fs::dir_ls(dir), 1L)
})

testthat::test_that("write_isoformic refuses to delete other directories", {
  iso <- example_isoformic()
  dir <- withr::local_tempdir()
  writeLines("keep me", file.path(dir, "notes.txt"))
  testthat::expect_error(
    write_isoformic(iso, dir, overwrite = TRUE),
    class = "isoformic_not_experiment_dir"
  )
  testthat::expect_true(file.exists(file.path(dir, "notes.txt")))
})

# Inferential replicates of the example object: draws for the first half of
# the transcripts, moments for all of them, as read_inferential_replicates()
# records them
example_inf_reps <- function(iso, n_draws = 3L) {
  counts <- tx_assay(iso, "counts")
  kept <- counts[seq_len(nrow(counts) %/% 2L), , drop = FALSE]
  withr::with_seed(1L, {
    reps <- lapply(seq_len(n_draws), function(k) {
      kept * stats::runif(length(kept), 0.5, 1.5)
    })
    mom_mean <- counts * stats::runif(length(counts), 0.9, 1.1)
  })
  attr(reps, "samp_type") <- "gibbs"
  attr(reps, "moments") <- list(
    mean = mom_mean,
    var = mom_mean * 0.25,
    n = as.integer(n_draws)
  )
  reps
}

testthat::test_that("write_isoformic and read_isoformic round-trip the inferential replicates", {
  iso <- example_isoformic()
  iso@metadata$inf_reps <- example_inf_reps(iso)
  out <- fs::path(withr::local_tempdir(), "exp")
  iso <- write_isoformic(iso, out, copy_annotation = TRUE)
  testthat::expect_true(all(fs::file_exists(fs::path(
    out,
    "inf_reps",
    c("draw_0001.parquet", "draw_0002.parquet", "draw_0003.parquet")
  ))))
  testthat::expect_true(all(fs::file_exists(fs::path(
    out,
    "inf_reps",
    "moments",
    c("mean.parquet", "var.parquet")
  ))))
  # One wide table per draw: transcript_id and one column per sample
  draw <- read_parquet(fs::path(out, "inf_reps", "draw_0002.parquet"))
  testthat::expect_identical(
    colnames(draw),
    c("transcript_id", colnames(iso@metadata$inf_reps[[2L]]))
  )
  back <- read_isoformic(out)
  testthat::expect_identical(back@metadata$inf_reps, iso@metadata$inf_reps)
  # The keys that describe the replicates do not stay in the metadata
  testthat::expect_false(any(
    c("inf_reps_n_draws", "inf_reps_samp_type", "inf_reps_moments_n") %in%
      names(back@metadata)
  ))
  testthat::expect_identical(
    setdiff(names(back@metadata), "inf_reps"),
    setdiff(names(iso@metadata), "inf_reps")
  )
  # Writing the object read back gives the same replicates again
  again <- fs::path(withr::local_tempdir(), "exp")
  write_isoformic(back, again)
  testthat::expect_identical(
    read_isoformic(again)@metadata$inf_reps,
    iso@metadata$inf_reps
  )
})

testthat::test_that("subsets keep their inferential replicates on disk", {
  iso <- example_isoformic()
  iso@metadata$inf_reps <- example_inf_reps(iso)
  tx <- rownames(iso@metadata$inf_reps[[1L]])
  samples <- col_data(iso)$sample_id
  sub <- iso[tx[seq(1L, length(tx), by = 3L)], samples[c(5L, 1L, 9L, 2L)]]
  # The subset shares the draws: only the selected rows and columns are
  # written, and they read back as plain matrices of those
  kept <- inf_reps_materialize(sub@metadata$inf_reps)
  testthat::expect_identical(colnames(kept[[1L]]), samples[c(5L, 1L, 9L, 2L)])
  testthat::expect_identical(rownames(kept[[1L]]), tx[seq(1L, length(tx), 3L)])
  out <- fs::path(withr::local_tempdir(), "sub")
  write_isoformic(sub, out)
  draw <- read_parquet(fs::path(out, "inf_reps", "draw_0001.parquet"))
  testthat::expect_identical(draw$transcript_id, rownames(kept[[1L]]))
  testthat::expect_identical(
    colnames(draw),
    c("transcript_id", samples[c(5L, 1L, 9L, 2L)])
  )
  back <- read_isoformic(out)@metadata$inf_reps
  testthat::expect_identical(back, kept)
  testthat::expect_null(attr(back, "selection"))
  testthat::expect_identical(
    colnames(attr(back, "moments")$mean),
    samples[c(5L, 1L, 9L, 2L)]
  )
  # A subset of the read subset gives what a subset of the parent gives
  inner <- tx[seq(1L, length(tx), by = 6L)]
  testthat::expect_identical(
    inf_reps_materialize(
      read_isoformic(out)[inner, samples[c(9L, 5L)]]@metadata$inf_reps
    ),
    inf_reps_materialize(sub[inner, samples[c(9L, 5L)]]@metadata$inf_reps)
  )
})

testthat::test_that("replicate moments without draws round-trip", {
  iso <- example_isoformic()
  iso@metadata$inf_reps <- example_inf_reps(iso)
  # Zero-row draws that keep their moments
  draws <- iso@metadata$inf_reps
  reps <- lapply(draws, function(m) m[0L, , drop = FALSE])
  attributes(reps) <- attributes(draws)
  testthat::expect_false(is.null(attr(reps, "moments")))
  iso@metadata$inf_reps <- reps
  out <- fs::path(withr::local_tempdir(), "moments_only")
  write_isoformic(iso, out)
  testthat::expect_identical(read_isoformic(out)@metadata$inf_reps, reps)
  # A subset of transcripts without draws keeps zero-row draws and moments
  iso@metadata$inf_reps <- draws
  no_draws <- setdiff(rownames(tx_assay(iso)), rownames(draws[[1L]]))
  sub <- iso[no_draws, ]
  sub_reps <- sub@metadata$inf_reps
  testthat::expect_identical(nrow(sub_reps[[1L]]), 0L)
  testthat::expect_false(is.null(attr(sub_reps, "moments")))
  out_sub <- fs::path(withr::local_tempdir(), "no_draws")
  write_isoformic(sub, out_sub)
  testthat::expect_identical(
    read_isoformic(out_sub)@metadata$inf_reps,
    sub_reps
  )
})

testthat::test_that("replicates without attributes and of integer counts round-trip", {
  iso <- example_isoformic()
  counts <- tx_assay(iso, "counts")
  reps <- lapply(1:2, function(k) {
    m <- round(counts) + k
    storage.mode(m) <- "integer"
    m
  })
  iso@metadata$inf_reps <- reps
  out <- fs::path(withr::local_tempdir(), "plain")
  write_isoformic(iso, out)
  back <- read_isoformic(out)@metadata$inf_reps
  testthat::expect_identical(back, reps)
  testthat::expect_null(attr(back, "samp_type"))
  testthat::expect_null(attr(back, "moments"))
})

testthat::test_that("objects and directories without replicates read without them", {
  iso <- example_isoformic()
  iso@metadata$note <- "kept"
  out <- fs::path(withr::local_tempdir(), "none")
  write_isoformic(iso, out)
  testthat::expect_false(fs::dir_exists(fs::path(out, "inf_reps")))
  back <- read_isoformic(out)
  testthat::expect_null(back@metadata$inf_reps)
  testthat::expect_identical(back@metadata$note, "kept")
  # A directory of an earlier version (the bundled example) has no
  # inf_reps/ and keeps its metadata as it is
  bundled <- system.file("extdata", "example_experiment", package = "isoformic")
  testthat::expect_false(fs::dir_exists(fs::path(bundled, "inf_reps")))
  old <- read_isoformic(bundled, annot_path = iso@annot_path)
  testthat::expect_null(old@metadata$inf_reps)
})

testthat::test_that("replicates that cannot be written are dropped with a warning", {
  iso <- example_isoformic()
  iso@metadata$inf_reps <- list(as.data.frame(tx_assay(iso, "counts")))
  out <- fs::path(withr::local_tempdir(), "bad")
  testthat::expect_warning(
    write_isoformic(iso, out),
    class = "isoformic_inf_reps_not_written"
  )
  testthat::expect_false(fs::dir_exists(fs::path(out, "inf_reps")))
  testthat::expect_null(read_isoformic(out)@metadata$inf_reps)
})

testthat::test_that("read_isoformic reports a missing draw file", {
  iso <- example_isoformic()
  iso@metadata$inf_reps <- example_inf_reps(iso, n_draws = 2L)
  out <- fs::path(withr::local_tempdir(), "broken")
  write_isoformic(iso, out)
  fs::file_delete(fs::path(out, "inf_reps", "draw_0002.parquet"))
  testthat::expect_error(
    read_isoformic(out),
    class = "isoformic_invalid_experiment_dir"
  )
})

testthat::test_that("metadata entries named like the replicate keys stay without replicates", {
  iso <- example_isoformic()
  iso@metadata$inf_reps_n_draws <- "mine"
  out <- fs::path(withr::local_tempdir(), "collide_none")
  write_isoformic(iso, out)
  testthat::expect_identical(
    read_isoformic(out)@metadata$inf_reps_n_draws,
    "mine"
  )
  # With replicates the key describes them, and the user entry is replaced
  iso@metadata$inf_reps <- example_inf_reps(iso, n_draws = 2L)
  out <- fs::path(withr::local_tempdir(), "collide_reps")
  testthat::expect_warning(
    write_isoformic(iso, out),
    class = "isoformic_metadata_replaced"
  )
  back <- read_isoformic(out)@metadata
  testthat::expect_null(back$inf_reps_n_draws)
  testthat::expect_identical(back$inf_reps, iso@metadata$inf_reps)
})

testthat::test_that("the storage mode of the moments round-trips", {
  iso <- example_isoformic()
  reps <- example_inf_reps(iso, n_draws = 2L)
  mom <- attr(reps, "moments")
  storage.mode(mom$mean) <- "integer"
  mom$n <- 2
  attr(reps, "moments") <- mom
  iso@metadata$inf_reps <- reps
  out <- fs::path(withr::local_tempdir(), "mom_types")
  write_isoformic(iso, out)
  back <- read_isoformic(out)@metadata$inf_reps
  testthat::expect_identical(back, reps)
  testthat::expect_type(attr(back, "moments")$mean, "integer")
  testthat::expect_type(attr(back, "moments")$n, "double")
  testthat::expect_identical(encode_moments_n(30L), "30")
  testthat::expect_identical(decode_moments_n(encode_moments_n(30L)), 30L)
  for (n in c(30, 2.5, 1e20, NaN, NA_real_)) {
    testthat::expect_identical(decode_moments_n(encode_moments_n(n)), n)
  }
  testthat::expect_identical(
    decode_moments_n(encode_moments_n(NA_integer_)),
    NA_integer_
  )
})

testthat::test_that("properties of the replicates that are not written give a warning", {
  iso <- example_isoformic()
  base <- example_inf_reps(iso, n_draws = 2L)
  named <- base
  names(named) <- c("a", "b")
  extra <- base
  attr(extra, "foo") <- "bar"
  dn_names <- base
  names(dimnames(dn_names[[1L]])) <- c("transcript", "sample")
  for (reps in list(named, extra, dn_names)) {
    iso@metadata$inf_reps <- reps
    out <- fs::path(withr::local_tempdir(), "changed")
    testthat::expect_warning(
      write_isoformic(iso, out),
      class = "isoformic_inf_reps_changed"
    )
    back <- read_isoformic(out)@metadata$inf_reps
    testthat::expect_identical(back, base)
  }
  # The replicates of the package's readers give no warning
  iso@metadata$inf_reps <- base
  out <- fs::path(withr::local_tempdir(), "unchanged")
  testthat::expect_no_warning(write_isoformic(iso, out))
})

testthat::test_that("small draws do not pay for a full collection each", {
  iso <- example_isoformic()
  m <- tx_assay(iso, "counts")[1:2, ]
  reps <- rep(list(m), 60L)
  iso@metadata$inf_reps <- reps
  out <- fs::path(withr::local_tempdir(), "many")
  gc_calls <- new.env(parent = emptyenv())
  gc_calls$n <- 0L
  testthat::local_mocked_bindings(
    full_gc = function() {
      gc_calls$n <- gc_calls$n + 1L
    }
  )
  write_isoformic(iso, out)
  testthat::expect_identical(read_isoformic(out)@metadata$inf_reps, reps)
  testthat::expect_identical(gc_calls$n, 0L)
})

testthat::test_that("gc_pacer collects once the cells reach the threshold", {
  gc_calls <- new.env(parent = emptyenv())
  gc_calls$n <- 0L
  testthat::local_mocked_bindings(
    full_gc = function() {
      gc_calls$n <- gc_calls$n + 1L
    }
  )
  collect <- gc_pacer(threshold = 100)
  for (k in 1:9) {
    collect(10)
  }
  testthat::expect_identical(gc_calls$n, 0L)
  collect(10)
  testthat::expect_identical(gc_calls$n, 1L)
  collect(1000)
  testthat::expect_identical(gc_calls$n, 2L)
  testthat::expect_identical(matrix_cells(matrix(0, 3, 4)), 15)
})

testthat::test_that("print shows data_path relative to the working directory", {
  iso <- example_isoformic()
  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  iso <- write_isoformic(iso, fs::path(dir, "data", "exp"))
  testthat::expect_true(fs::is_absolute_path(iso@data_path))
  testthat::expect_output(print(iso), "on disk    : data/exp", fixed = TRUE)
  outside <- withr::local_tempdir()
  withr::local_dir(outside)
  testthat::expect_output(
    print(iso),
    paste0("on disk    : ", iso@data_path),
    fixed = TRUE
  )
})

testthat::test_that("factor levels and the order of the assays are kept on disk", {
  iso <- mini_experiment()
  table <- col_data(iso)
  # The reference of the contrasts is not the group of the first sample
  table$condition <- factor(table$condition, levels = c("b", "a", "none"))
  table$dose <- factor(
    c("low", "high", NA, "low"),
    levels = c("low", "high"),
    ordered = TRUE
  )
  col_data(iso) <- table
  iso@assays <- list(tpm = mini_assay(), counts = mini_assay() * 2)
  iso@gene_assays <- list(
    z = rowsum(mini_assay(), c("gene1", "gene1", "gene2")),
    a = rowsum(mini_assay(), c("gene1", "gene1", "gene2"))
  )
  iso@gsea <- list(
    second = data.frame(pathway = "p"),
    first = data.frame(pathway = "q")
  )
  path <- fs::path(withr::local_tempdir(), "exp")
  suppressMessages(write_isoformic(iso, path))
  back <- read_isoformic(path)
  testthat::expect_identical(col_data(back), col_data(iso))
  testthat::expect_identical(assay_names(back), c("tpm", "counts"))
  testthat::expect_identical(tx_assay(back), tx_assay(iso))
  testthat::expect_named(back@gene_assays, c("z", "a"))
  testthat::expect_named(back@gsea, c("second", "first"))

  # Values that are not levels, in a file edited by hand, are kept
  file <- fs::path(path, "col_data.parquet")
  edited <- read_parquet(file)
  edited$condition[[1L]] <- "c"
  write_parquet(edited, file)
  testthat::expect_identical(
    col_data(read_isoformic(path))$condition,
    edited$condition
  )

  # A directory written by an earlier version has neither
  fs::file_delete(fs::path(path, "col_data_levels.parquet"))
  info <- read_parquet(fs::path(path, "experiment.parquet"))
  write_parquet(
    info[!grepl("_[0-9]+$", info$key), ],
    fs::path(path, "experiment.parquet")
  )
  old <- read_isoformic(path)
  testthat::expect_type(col_data(old)$condition, "character")
  testthat::expect_identical(assay_names(old), c("counts", "tpm"))
})

testthat::test_that("an experiment is not lost when its path is a link or is spelled in another way", {
  testthat::skip_on_os("windows")
  root <- withr::local_tempdir()
  real <- as.character(fs::path(root, "run_1"))
  link <- as.character(fs::path(root, "latest"))
  iso <- mini_experiment()
  suppressMessages(write_isoformic(iso, real, copy_annotation = TRUE))
  fs::link_create(real, link)
  note <- function(path) read_isoformic(path)@metadata$note

  # Read through the link and saved back
  again <- read_isoformic(link)
  again@metadata$note <- "through the link"
  again <- suppressMessages(write_isoformic(again, overwrite = TRUE))
  testthat::expect_true(unname(fs::is_link(link)))
  testthat::expect_identical(again@data_path, link)
  testthat::expect_identical(note(real), "through the link")
  testthat::expect_identical(note(link), "through the link")

  # Read through the link and saved to the directory: the annotation inside it
  # is the only copy
  again@metadata$note <- "to the directory"
  suppressMessages(write_isoformic(again, real, overwrite = TRUE))
  testthat::expect_identical(note(real), "to the directory")
  testthat::expect_true(is_annotation_dir(fs::path(real, "annotation")))

  # The same through the home directory
  withr::local_envvar(HOME = root)
  home <- read_isoformic("~/run_1")
  home@metadata$note <- "home"
  suppressMessages(write_isoformic(home, real, overwrite = TRUE))
  testthat::expect_identical(note(real), "home")
  testthat::expect_true(is_annotation_dir(fs::path(real, "annotation")))
  testthat::expect_setequal(as.character(fs::dir_ls(root)), c(real, link))
})

testthat::test_that("the old experiment stays when the new one cannot be put in its place", {
  path <- as.character(fs::path(withr::local_tempdir(), "exp"))
  iso <- mini_experiment()
  iso@metadata$note <- "old"
  suppressMessages(write_isoformic(iso, path))
  move <- move_directory
  testthat::local_mocked_bindings(
    move_directory = function(from, to) {
      if (grepl("exp[.]unfinished-[^/]*$", from)) {
        stop("cannot move", call. = FALSE)
      }
      move(from, to)
    }
  )
  iso@metadata$note <- "new"
  testthat::expect_error(
    suppressMessages(write_isoformic(iso, path, overwrite = TRUE)),
    "cannot move"
  )
  testthat::expect_identical(read_isoformic(path)@metadata$note, "old")
  testthat::expect_length(fs::dir_ls(fs::path_dir(path)), 1L)
})

testthat::test_that("the old directory is never taken for an unfinished one", {
  path <- as.character(fs::path(withr::local_tempdir(), "exp"))
  fs::dir_create(path)
  seen <- new.env(parent = emptyenv())
  rename <- rename_directory
  testthat::local_mocked_bindings(
    rename_directory = function(from, to) {
      seen$moved <- c(seen$moved, to)
      rename(from, to)
    }
  )
  replace_directory(path, function(dir) NULL)
  testthat::expect_match(seen$moved[[1L]], "exp[.]replaced-")
  testthat::expect_no_match(seen$moved[[1L]], "unfinished", fixed = TRUE)
  testthat::expect_identical(seen$moved[[2L]], path)
})

testthat::test_that("an experiment that another session wrote in the meantime is kept", {
  path <- as.character(fs::path(withr::local_tempdir(), "exp"))
  iso <- mini_experiment()
  iso@metadata$note <- "slow"
  write <- write_experiment_files
  # The other session writes while the files of this one are written
  testthat::local_mocked_bindings(
    write_experiment_files = function(self, dir, annot_path) {
      if (identical(self@metadata$note, "slow")) {
        other <- self
        other@metadata$note <- "fast"
        suppressMessages(write_isoformic(other, path, copy_annotation = TRUE))
      }
      write(self, dir, annot_path)
    }
  )
  testthat::expect_error(
    suppressMessages(write_isoformic(iso, path)),
    class = "isoformic_dir_exists"
  )
  testthat::expect_identical(read_isoformic(path)@metadata$note, "fast")
  testthat::expect_length(fs::dir_ls(fs::path_dir(path)), 1L)
  # A directory is never moved into another one
  from <- fs::dir_create(fs::path(fs::path_dir(path), "from"))
  testthat::expect_error(
    move_directory(from, path),
    class = "isoformic_directory_not_moved"
  )
  testthat::expect_true(unname(fs::dir_exists(from)))
})

testthat::test_that("assays and results with any name come back", {
  iso <- mini_experiment()
  name <- c("TPM/all", "TPM.", "TPM", "tpm", ".hidden", "50%", "a b", "x:y")
  name <- c(name, "x*[1]", "NES..KO.")
  iso@assays <- stats::setNames(
    lapply(seq_along(name), function(i) mini_assay() * i),
    name
  )
  iso@gsea <- list(
    `KO/WT` = data.frame(pathway = "p"),
    `.tmp` = data.frame(pathway = "q")
  )
  path <- fs::path(withr::local_tempdir(), "exp")
  suppressMessages(write_isoformic(iso, path))
  back <- read_isoformic(path)
  testthat::expect_identical(back@assays, iso@assays)
  testthat::expect_named(back@gsea, c("KO/WT", ".tmp"))
  testthat::expect_identical(back@gsea[["KO/WT"]]$pathway, "p")
  # Also without a name
  iso@gsea <- unname(iso@gsea)
  suppressMessages(write_isoformic(iso, path, overwrite = TRUE))
  testthat::expect_identical(
    lapply(unname(read_isoformic(path)@gsea), function(x) x$pathway),
    list("p", "q")
  )
  # One file for each of them also where case does not count, and usual names
  # are the names of the files
  files <- as.character(fs::path_file(fs::dir_ls(fs::path(path, "assays"))))
  testthat::expect_length(unique(tolower(files)), length(name))
  testthat::expect_true(all(c("TPM.parquet", "a b.parquet") %in% files))
  testthat::expect_identical(
    list_file_names(c("counts", "", "KO/WT", "Counts", ".x")),
    c("counts", "%", "KO%2FWT", "Counts%4", "%2Ex")
  )
  # Names of devices on Windows, also with an extension
  testthat::expect_identical(
    list_file_names(c("CON", "aux.1", "control", "com10")),
    c("%43ON", "%61ux.1", "control", "com10")
  )
})

testthat::test_that("the files of an earlier version get all their names back", {
  iso <- mini_experiment()
  path <- withr::local_tempdir()
  suppressMessages(write_isoformic(iso, path, overwrite = TRUE))
  info <- kv_to_list(read_parquet(fs::path(path, "experiment.parquet")))
  info <- info[!grepl("^(assay|gene_assay|gsea)_", names(info))]
  write_parquet(list_to_kv(info), fs::path(path, "experiment.parquet"))
  # It wrote the names as they are: in directories, and hidden
  write_parquet(data.frame(a = 1), fs::path(path, "gsea", "KO/WT.parquet"))
  write_parquet(data.frame(a = 2), fs::path(path, "gsea", ".raw.parquet"))
  write_parquet(data.frame(a = 3), fs::path(path, "gsea", "up..parquet"))
  assay <- as.character(fs::path(path, "assays", "counts.parquet"))
  fs::dir_create(fs::path(path, "assays", "TPM"))
  fs::file_copy(assay, fs::path(path, "assays", "TPM", "all.parquet"))
  fs::file_copy(assay, fs::path(path, "assays", ".log.parquet"))
  # macOS writes these next to each file on the disks of other systems
  writeLines("Mac OS X", fs::path(path, "gsea", "._up..parquet"))
  writeLines("Mac OS X", fs::path(path, "assays", "._counts.parquet"))
  for (i in 1:2) {
    back <- suppressMessages(read_isoformic(path))
    testthat::expect_setequal(names(back@gsea), c("KO/WT", ".raw", "up."))
    testthat::expect_identical(back@gsea[["KO/WT"]]$a, 1)
    testthat::expect_identical(back@gsea[["up."]]$a, 3)
    # Those that were not found come last: the default is the same
    testthat::expect_named(
      back@assays,
      c("abundance", "counts", ".log", "TPM/all")
    )
    suppressMessages(write_isoformic(back, path, overwrite = TRUE))
  }
})

testthat::test_that("a directory with hidden files is not empty", {
  path <- withr::local_tempdir()
  writeLines("TOKEN=1", fs::path(path, ".Renviron"))
  testthat::expect_error(
    write_isoformic(mini_experiment(), path),
    class = "isoformic_dir_exists"
  )
  testthat::expect_error(
    write_isoformic(mini_experiment(), path, overwrite = TRUE),
    class = "isoformic_not_experiment_dir"
  )
  testthat::expect_identical(
    as.character(fs::path_file(fs::dir_ls(path, all = TRUE))),
    ".Renviron"
  )
  # A file is not replaced either
  file <- fs::path(path, ".Renviron")
  for (overwrite in c(FALSE, TRUE)) {
    testthat::expect_error(
      write_isoformic(mini_experiment(), file, overwrite = overwrite),
      class = "isoformic_not_experiment_dir"
    )
  }
  testthat::expect_identical(readLines(file), "TOKEN=1")
  # What only keeps an empty directory does not count
  fs::file_move(file, fs::path(path, ".gitkeep"))
  suppressMessages(write_isoformic(mini_experiment(), path))
  testthat::expect_identical(
    read_isoformic(path)@assays,
    mini_experiment()@assays
  )
})

testthat::test_that("the error about a missing annotation names its own path", {
  iso <- mini_experiment()
  gone <- as.character(fs::dir_copy(
    iso@annot_path,
    fs::path(withr::local_tempdir(), "gone")
  ))
  iso@annot_path <- gone
  fs::dir_delete(gone)
  path <- fs::path(withr::local_tempdir(), "exp")
  err <- testthat::expect_error(
    suppressMessages(write_isoformic(iso, path)),
    class = "isoformic_annot_path_dont_exist"
  )
  testthat::expect_match(conditionMessage(err), gone, fixed = TRUE)
  # The data are saved all the same
  back <- read_isoformic(path, annot_path = mini_annotation())
  testthat::expect_identical(back@assays, iso@assays)
})

testthat::test_that("an annotation anywhere inside the experiment is kept", {
  root <- withr::local_tempdir()
  for (place in c("annotation", "gencode", ".")) {
    path <- as.character(fs::path(root, paste0("exp", nchar(place))))
    iso <- mini_experiment()
    suppressMessages(write_isoformic(iso, path))
    inside <- as.character(fs::path_norm(fs::path(path, place)))
    fs::dir_create(inside)
    files <- fs::dir_ls(iso@annot_path)
    fs::file_copy(files, inside)
    iso <- read_isoformic(path, annot_path = inside)
    again <- suppressMessages(write_isoformic(iso, overwrite = TRUE))
    testthat::expect_true(is_annotation_dir(again@annot_path))
    back <- read_isoformic(path)
    testthat::expect_identical(
      back@annot_data_transcripts,
      again@annot_data_transcripts
    )
    testthat::expect_identical(
      back@annot_path,
      as.character(fs::path(path, "annotation"))
    )
  }
})

# A mount point at `path`: nothing is renamed into it or out of it, and with
# `parent = FALSE` the user cannot write next to it
local_mount_point <- function(path, parent, envir = parent.frame()) {
  in_mount <- function(x) {
    x <- as.character(x)
    x == path || startsWith(x, paste0(path, "/"))
  }
  rename <- rename_path
  make <- can_make
  testthat::local_mocked_bindings(
    rename_path = function(from, to) {
      identical(as.character(from), path) ||
        in_mount(from) != in_mount(to) ||
        return(rename(from, to))
      FALSE
    },
    can_make = function(path) (parent || in_mount(path)) && make(path),
    .env = envir
  )
}

testthat::test_that("the files of a mount point are replaced", {
  # As `write_isoformic()` sees it: temporary directories have links on macOS
  root <- as.character(fs::path_real(withr::local_tempdir()))
  path <- as.character(fs::path(root, "exp"))
  content <- function(dir) {
    as.character(fs::path_file(fs::dir_ls(dir, all = TRUE)))
  }
  for (parent in c(TRUE, FALSE)) {
    local_mount_point(path, parent)
    # An empty directory, and one with an older experiment in it
    fs::dir_create(path)
    for (note in c("first", "second")) {
      iso <- mini_experiment()
      iso@metadata$note <- note
      suppressMessages(write_isoformic(
        iso,
        path,
        overwrite = note == "second",
        copy_annotation = TRUE
      ))
      back <- read_isoformic(path)
      testthat::expect_identical(back@metadata$note, note)
      testthat::expect_identical(back@assays, iso@assays)
      testthat::expect_true(is_annotation_dir(back@annot_path))
      testthat::expect_identical(content(root), "exp")
      testthat::expect_length(grep("isoformic|hidden", content(path)), 0L)
      writeLines("x", fs::path(path, ".hidden"))
    }
    # Not without being asked to, and not when it is something else
    testthat::expect_error(
      write_isoformic(iso, path),
      class = "isoformic_dir_exists"
    )
    fs::file_delete(fs::path(path, "experiment.parquet"))
    testthat::expect_error(
      write_isoformic(iso, path, overwrite = TRUE),
      class = "isoformic_not_experiment_dir"
    )
    testthat::expect_true(fs::file_exists(fs::path(path, ".hidden")))
    fs::dir_delete(path)
  }
})

testthat::test_that("a failure on a mount point leaves an experiment", {
  root <- as.character(fs::path_real(withr::local_tempdir()))
  old <- mini_experiment()
  old@metadata$note <- "old"
  new <- mini_experiment()
  new@metadata$note <- "new"
  no_space <- function(...) stop("no space left", call. = FALSE)
  put <- put_entry
  for (parent in c(TRUE, FALSE)) {
    path <- as.character(fs::path(root, paste0("exp-", parent)))
    suppressMessages(write_isoformic(old, path))
    local_mount_point(path, parent)
    write_new <- function(...) {
      suppressMessages(write_isoformic(new, path, overwrite = TRUE, ...))
    }
    # The old files are there until all the new ones are
    testthat::with_mocked_bindings(
      testthat::expect_error(write_new(), "no space left"),
      copy_directory = no_space,
      write_parquet = if (parent) write_parquet else no_space
    )
    testthat::expect_identical(read_isoformic(path)@metadata$note, "old")
    testthat::expect_length(fs::dir_ls(root, all = TRUE), 1L)
    testthat::expect_length(
      fs::dir_ls(path, all = TRUE, regexp = "[.]isoformic"),
      0L
    )

    # Then the new ones are kept, and the error says where
    seen <- new.env(parent = emptyenv())
    seen$n <- 0L
    err <- testthat::with_mocked_bindings(
      testthat::expect_error(
        write_new(copy_annotation = TRUE),
        class = "isoformic_directory_not_replaced"
      ),
      put_entry = function(from, to) {
        seen$n <- seen$n + 1L
        if (seen$n == 3L) no_space() else put(from, to)
      }
    )
    # It is not an experiment without all its files
    testthat::expect_false(
      fs::file_exists(fs::path(path, "experiment.parquet"))
    )
    kept <- fs::dir_ls(path, all = TRUE, regexp = "[.]isoformic[.]new-")
    testthat::expect_length(kept, 1L)
    testthat::expect_match(
      gsub("\\s", "", conditionMessage(err)),
      as.character(fs::path_file(kept)),
      fixed = TRUE
    )
    fs::file_move(fs::dir_ls(path), kept)
    testthat::expect_identical(read_isoformic(kept)@metadata$note, "new")
    fs::dir_delete(path)
  }
})

testthat::test_that("a directory behind a link in the old experiment is not touched", {
  testthat::skip_on_os("windows")
  root <- as.character(fs::path_real(withr::local_tempdir()))
  shared <- as.character(fs::path(root, "shared"))
  fs::dir_copy(mini_annotation(), shared)
  files <- fs::dir_ls(shared)
  reads <- as.character(fs::dir_create(fs::path(root, "reads")))
  writeLines("ACGT", fs::path(reads, "run1.fq"))
  for (where in c("directory", "mount point")) {
    path <- as.character(fs::path(root, where))
    iso <- mini_experiment()
    suppressMessages(write_isoformic(iso, path))
    fs::link_create(shared, fs::path(path, "annotation"))
    fs::link_create(reads, fs::path(path, "raw"))
    fs::link_create("nothing", fs::path(path, "broken"))
    if (where == "mount point") {
      local_mount_point(path, parent = TRUE)
    }
    iso <- read_isoformic(path, annot_path = fs::path(path, "annotation"))
    suppressMessages(write_isoformic(iso, path, overwrite = TRUE))
    testthat::expect_identical(fs::dir_ls(shared), files)
    testthat::expect_true(fs::file_exists(fs::path(reads, "run1.fq")))
    testthat::expect_true(is_annotation_dir(read_isoformic(path)@annot_path))
  }
})

testthat::test_that("an annotation is copied with the files behind its links", {
  testthat::skip_on_os("windows")
  root <- withr::local_tempdir()
  fs::dir_create(fs::path(root, c("parts", "annot")))
  files <- fs::dir_ls(mini_annotation())
  fs::file_copy(files, fs::path(root, "parts"))
  fs::link_create(
    fs::path("..", "parts", fs::path_file(files)),
    fs::path(root, "annot", fs::path_file(files))
  )
  fs::link_create("nothing", fs::path(root, "annot", "broken"))
  iso <- mini_experiment()
  iso@annot_path <- as.character(fs::path(root, "annot"))
  path <- fs::path(root, "deep", "er", "exp")
  suppressMessages(write_isoformic(iso, path, copy_annotation = TRUE))
  fs::dir_delete(fs::path(root, c("annot", "parts")))
  copied <- fs::dir_ls(fs::path(path, "annotation"))
  testthat::expect_setequal(fs::path_file(copied), fs::path_file(files))
  testthat::expect_false(any(fs::is_link(copied)))
  testthat::expect_identical(read_isoformic(path)@assays, iso@assays)
})

testthat::test_that("a directory that cannot be listed is not taken for an empty one", {
  testthat::skip_on_os("windows")
  path <- as.character(fs::path(withr::local_tempdir(), "exp"))
  suppressMessages(write_isoformic(mini_experiment(), path))
  fs::file_chmod(path, "000")
  withr::defer(fs::file_chmod(path, "700"))
  testthat::skip_if(file.access(path, 4L) == 0L, "The user can read it")
  for (overwrite in c(FALSE, TRUE)) {
    testthat::expect_error(
      suppressMessages(write_isoformic(
        mini_experiment(),
        path,
        overwrite = overwrite
      )),
      "permission denied"
    )
  }
  testthat::expect_length(fs::dir_ls(fs::path_dir(path), all = TRUE), 1L)
})

testthat::test_that("a link to an experiment that does not exist yet is followed", {
  testthat::skip_on_os("windows")
  root <- withr::local_tempdir()
  fs::dir_create(fs::path(root, c("big", "here")))
  link <- fs::path(root, "here", "exp")
  # Relative to the directory of the link
  fs::link_create("../big/exp", link)
  for (i in 1:2) {
    suppressMessages(write_isoformic(
      mini_experiment(),
      link,
      overwrite = i == 2
    ))
    testthat::expect_true(fs::is_link(link))
    testthat::expect_true(fs::file_exists(
      fs::path(root, "big", "exp", "experiment.parquet")
    ))
    testthat::expect_identical(
      as.character(fs::path_file(fs::dir_ls(
        fs::path(root, "big"),
        all = TRUE
      ))),
      "exp"
    )
  }
})
