# Persistence and conversion --------------------------------------------------

#' Save and Restore IsoformicExperiment Objects as Parquet
#'
#' @description
#' `write_isoformic()` writes an [IsoformicExperiment] to a directory of
#' Parquet files and `read_isoformic()` restores it. The layout is:
#'
#' ```
#' <path>/
#'   experiment.parquet        key/value: experiment_name, annot_path,
#'                             isoformic_version, written_at, and the order
#'                             of the assays and enrichment results
#'   col_data.parquet          sample metadata
#'   col_data_levels.parquet   levels of the factor columns of col_data
#'   metadata.parquet          key/value: scalar entries of `metadata`
#'   tx_type_palette.parquet   transcript_type, color
#'   assays/<name>.parquet     transcript_id + one column per sample
#'   gene_assays/<name>.parquet  only explicitly set gene assays
#'   dea/det.parquet, dea/deg.parquet, dea/cutoffs.parquet
#'   dea/uncertainty.parquet, dea/ambiguity.parquet, dea/confidence.parquet
#'   gsea/<name>.parquet       list columns joined with ";"
#'   inf_reps/draw_0001.parquet, ...  one draw: transcript_id + samples
#'   inf_reps/moments/mean.parquet, var.parquet  replicate moments
#'   annotation/               copy of the annotation directory (optional)
#' ```
#'
#' Each file is written only when the object holds that part. Entries of
#' `metadata` that are not single values are dropped with a warning.
#'
#' The inferential replicates (`self@metadata$inf_reps`, see
#' [read_inferential_replicates()] and [add_uncertainty()]) are written to
#' `inf_reps/`: one Parquet file per draw (`draw_0001.parquet`, ...) with
#' `transcript_id` and one column per sample, and, when the replicates have
#' a `moments` attribute, its `mean` and `var` matrices in
#' `inf_reps/moments/`. Their number, their type (the `samp_type`
#' attribute) and the number of draws behind the moments are recorded in
#' `metadata.parquet` under the keys `inf_reps_n_draws`,
#' `inf_reps_samp_type` and `inf_reps_moments_n`; when replicates are
#' written, these keys replace entries of `metadata` with those names, with
#' a warning. One draw is written, and read, at a time, so memory holds the
#' replicates and a single draw on top of them. The replicates of a subset
#' (`x[i, j]` shares the draws of `x` and records a `selection`, see
#' [IsoformicExperiment]) are written as the selected transcripts and
#' samples only, and the moments as the selected samples. `read_isoformic()`
#' restores the list of matrices with its `samp_type` and `moments`
#' attributes, as they were (including the storage mode of the matrices and
#' of `n`); for a subset, as plain matrices of the selected draws, without
#' the `selection`. Only
#' these are kept: names of the draws, other attributes of the list or of
#' the matrices and names of their dimnames are dropped, with a warning.
#' Replicates that are not numeric matrices with transcript and sample
#' names are not written, with a warning. Directories written by earlier
#' versions have no `inf_reps/` and are read without replicates. Use
#' `add_uncertainty(keep_draws = FALSE)`, or remove `metadata$inf_reps`, to
#' save an object without its replicates.
#'
#' With `copy_annotation = TRUE` the annotation directory is copied inside
#' the experiment directory so that the result is self-contained and
#' portable. The cached ORF table (`annot_data_orfs.parquet`) is left out
#' of the copy and computed again when needed. An annotation that lies
#' inside the directory being replaced is always copied, and so is an
#' annotation directory under [tempdir()] (such as the private copy made by
#' [example_isoformic()]) when `path` is not under [tempdir()] itself: the
#' temporary directory is removed when the R session ends. A message says
#' so. Otherwise
#' `annot_path` is stored as an absolute path and must still exist when the
#' object is read back (it can be overridden with the `annot_path` argument
#' of `read_isoformic()`). Without that argument, `read_isoformic()` uses
#' an `annotation/` directory inside `path` whenever there is one.
#'
#' The new directory is built next to `path` and moved in place at the end,
#' so a failed write leaves an existing experiment as it was. With
#' `overwrite = TRUE`, a non-empty `path` is replaced only when it holds an
#' `experiment.parquet` file. When `path` is a symbolic link, the directory
#' behind it is replaced and the link stays. A mount point, such as the volume
#' of a container, cannot be replaced itself: the old files in it are deleted
#' when all the new ones are there, so it needs room for both.
#'
#' @param self An [IsoformicExperiment].
#' @param path Directory to write to or read from. For `write_isoformic()`
#'   defaults to the object's `data_path`, or to
#'   `get_isoformic_cache("experiments", experiment_name)`.
#' @param overwrite Logical, replace an existing directory.
#' @param copy_annotation Logical, copy the annotation directory inside
#'   `path`.
#' @param annot_path Optional annotation directory overriding the stored
#'   one when reading.
#' @param ... Not used; reserved for methods.
#'
#' @returns `write_isoformic()` returns the object with `data_path` set,
#'   invisibly. `read_isoformic()` returns an [IsoformicExperiment].
#'
#' @examples
#' iso <- example_isoformic()
#' dir <- file.path(tempdir(), "iso_example")
#' iso <- write_isoformic(iso, dir, overwrite = TRUE, copy_annotation = TRUE)
#' list.files(dir, recursive = TRUE)
#' iso2 <- read_isoformic(dir)
#' identical(tx_assay(iso), tx_assay(iso2))
#'
#' @name isoformic-io
#' @rdname isoformic-io
NULL

#' @rdname isoformic-io
#' @export
write_isoformic <- S7::new_generic(
  "write_isoformic",
  "self",
  function(self, path = NULL, overwrite = FALSE, copy_annotation = FALSE, ...) {
    S7::S7_dispatch()
  }
)

S7::method(write_isoformic, IsoformicExperiment) <- function(
  self,
  path = NULL,
  overwrite = FALSE,
  copy_annotation = FALSE,
  ...
) {
  if (is.null(path)) {
    path <- self@data_path %||%
      get_isoformic_cache("experiments", self@experiment_name)
  }
  check_string(path)
  path <- as.character(fs::path_abs(fs::path_expand(path)))
  # The directory itself is replaced, not a symbolic link to it
  final_path <- real_path(path)
  check_replaceable(final_path, overwrite)
  replace_directory(final_path, function(dir) {
    annot_path <- store_annotation(
      self@annot_path,
      c(path, final_path),
      dir,
      copy_annotation
    )
    write_experiment_files(self, dir, annot_path)
    # Another session can have written an experiment there in the meantime
    check_replaceable(final_path, overwrite)
  })
  # An annotation that was inside the old directory is now the copy
  copy <- as.character(fs::path(path, "annotation"))
  if (
    !is.null(self@annot_path) &&
      !is_annotation_dir(self@annot_path) &&
      is_annotation_dir(copy)
  ) {
    self@annot_path <- copy
  }
  self@data_path <- path
  invisible(self)
}

#' Abort unless an experiment can be written to `path`
#' @keywords internal
#' @noRd
check_replaceable <- function(path, overwrite, call = rlang::caller_env()) {
  is_file <- file.exists(path) && !dir.exists(path)
  # Not `list.files()`, for which a directory that it cannot read is empty
  content <- if (dir.exists(path)) {
    as.character(fs::path_file(fs::dir_ls(path, all = TRUE)))
  }
  # These keep an empty directory in a repository, or come from macOS
  content <- setdiff(content, c(".gitkeep", ".keep", ".DS_Store"))
  # And these are written at this moment (see `replace_directory()`)
  content <- content[!is_unfinished(content)]
  if (!is_file && !length(content)) {
    return(invisible(path))
  }
  if (!is_file && !isTRUE(overwrite)) {
    cli::cli_abort(
      message = c(
        x = "Directory {.path {path}} already exists and is not empty.",
        i = "Use {.code overwrite = TRUE} to replace it."
      ),
      class = "isoformic_dir_exists",
      call = call
    )
  }
  if (!fs::file_exists(fs::path(path, "experiment.parquet"))) {
    cli::cli_abort(
      message = c(
        x = "{.path {path}} is not an isoformic experiment directory.",
        i = "Refusing to delete it; remove it yourself or choose another {.arg path}."
      ),
      class = "isoformic_not_experiment_dir",
      call = call
    )
  }
  invisible(path)
}

#' Write a directory and put it in the place of another one
#'
#' The new directory is built next to the old one, so that the data being
#' replaced (including an annotation copied inside it) is still there while it
#' is written. The old one is moved aside and deleted only when the new one is
#' in its place: a call that fails or is interrupted leaves the old one.
#'
#' The parent of a mount point often belongs to another user. The new directory
#' is then built inside the old one.
#' @param path The directory, without symbolic links (see `real_path()`).
#' @param write Function of a directory that writes the files in it.
#' @keywords internal
#' @noRd
replace_directory <- function(path, write) {
  building <- unfinished_path(path)
  if (dir.exists(path) && !can_make(building)) {
    building <- unfinished_path(inside_of(path))
  }
  is_inside <- startsWith(building, paste0(path, "/"))
  id <- sub("^.*-", "", building)
  # Not a name that `unfinished_path()` cleans up: if the session is killed
  # between the two moves, this is the only copy
  old <- paste0(path, ".replaced-", id)
  on.exit(
    {
      if (fs::dir_exists(old) && !fs::dir_exists(path)) {
        move_directory(old, path)
      }
      if (fs::dir_exists(building)) fs::dir_delete(building)
    },
    add = TRUE
  )
  fs::dir_create(building)
  write(building)
  if (is_inside || (fs::dir_exists(path) && !rename_directory(path, old))) {
    return(replace_content(path, building))
  }
  move_directory(building, path)
  if (fs::dir_exists(old)) {
    rlang::try_fetch(
      fs::dir_delete(old),
      error = function(cnd) {
        cli::cli_warn(
          c(
            "!" = "{.path {path}} is written, but the old one could not be deleted from {.path {old}}."
          ),
          parent = cnd
        )
      }
    )
  }
  invisible(path)
}

#' Can a directory be made with this path?
#'
#' It is there afterwards. Only an attempt tells: the permissions are not all
#' that decides.
#' @keywords internal
#' @noRd
can_make <- function(path) {
  dir.create(path, showWarnings = FALSE)
}

#' Path in a directory for what is not one of its files yet
#' @keywords internal
#' @noRd
inside_of <- function(path) {
  paste0(path, "/.isoformic")
}

#' Replace what is in a directory that cannot be renamed
#'
#' Such as a mount point (the volume of a container) or a directory of a
#' container image. All the new files are put into a directory in `path` first,
#' so a full disk leaves what was there. Then the old ones are deleted and the
#' new ones moved up, and the last one to come is the one that makes the
#' directory an experiment. If that fails, the error says where the new files
#' are, in a directory that `unfinished_path()` does not clean up.
#' @param path The directory.
#' @param building The new directory, complete, in `path` or next to it.
#' @keywords internal
#' @noRd
replace_content <- function(path, building) {
  if (!startsWith(building, paste0(path, "/"))) {
    part <- unfinished_path(inside_of(path))
    on.exit(if (fs::dir_exists(part)) fs::dir_delete(part), add = TRUE)
    rlang::try_fetch(
      copy_directory(building, part),
      error = function(cnd) {
        cli::cli_abort(
          message = c(
            x = "Could not write to {.path {path}}.",
            i = "What was there is still there."
          ),
          class = "isoformic_directory_not_replaced",
          parent = cnd
        )
      }
    )
    building <- part
  }
  new <- paste0(inside_of(path), ".new-", sub("^.*-", "", building))
  move_directory(building, new)
  at <- new
  rlang::try_fetch(
    {
      last <- "experiment.parquet"
      old <- fs::dir_ls(path, all = TRUE)
      names <- as.character(fs::path_file(old))
      old <- old[names != fs::path_file(new) & !is_unfinished(names)]
      for (entry in old[order(fs::path_file(old) != last)]) {
        delete_entry(entry)
      }
      entries <- as.character(fs::path_file(fs::dir_ls(new, all = TRUE)))
      for (entry in c(setdiff(entries, last), intersect(entries, last))) {
        put_entry(fs::path(new, entry), fs::path(path, entry))
        at <- c(new, path)
      }
    },
    error = function(cnd) {
      cli::cli_abort(
        message = c(
          x = "Could not replace the files of {.path {path}}.",
          i = "What was written is in {.path {at}}."
        ),
        class = "isoformic_directory_not_replaced",
        parent = cnd
      )
    }
  )
  fs::dir_delete(new)
  invisible(path)
}

#' Delete a file, a directory or a link, and not what the link points to
#'
#' `fs::file_delete()` empties a directory behind a link.
#' @keywords internal
#' @noRd
delete_entry <- function(path) {
  if (fs::is_link(path)) fs::link_delete(path) else fs::file_delete(path)
}

#' Move a file or a directory, or copy it where it cannot be moved
#'
#' The layers of a container image can refuse to rename a directory.
#' @keywords internal
#' @noRd
put_entry <- function(from, to) {
  if (!rename_path(from, to)) {
    copy <- if (fs::is_dir(from)) fs::dir_copy else fs::file_copy
    copy(from, to)
  }
  invisible(to)
}

#' Rename a directory, or fail when there is one with the new name
#'
#' `fs::file_move()` would move it into that directory.
#' @returns `rename_directory()` returns `FALSE` when it cannot be renamed.
#' @keywords internal
#' @noRd
rename_directory <- function(from, to) {
  !dir.exists(to) && rename_path(from, to)
}

rename_path <- function(from, to) {
  suppressWarnings(file.rename(from, to))
}

move_directory <- function(from, to) {
  if (!rename_directory(from, to)) {
    cli::cli_abort(
      message = c(
        x = "Could not move {.path {from}} to {.path {to}}.",
        i = "Another session may be writing there."
      ),
      class = "isoformic_directory_not_moved"
    )
  }
  invisible(to)
}

#' Write the files of an experiment to `path`, a new directory
#' @keywords internal
#' @noRd
write_experiment_files <- function(self, path, annot_path) {
  write_parquet(
    list_to_kv(c(
      list(
        experiment_name = self@experiment_name,
        annot_path = annot_path,
        isoformic_version = as.character(utils::packageVersion("isoformic")),
        written_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
      ),
      order_to_kv("assay", self@assays),
      order_to_kv("gene_assay", prop_raw(self, "gene_assays")),
      order_to_kv("gsea", self@gsea)
    )),
    fs::path(path, "experiment.parquet")
  )
  if (!is.null(self@col_data)) {
    write_parquet(self@col_data, fs::path(path, "col_data.parquet"))
    levels_table <- factor_levels_table(self@col_data)
    if (nrow(levels_table)) {
      write_parquet(levels_table, fs::path(path, "col_data_levels.parquet"))
    }
  }
  write_experiment_metadata(self, path)
  pal <- self@tx_type_palette
  write_parquet(
    tibble::tibble(transcript_type = names(pal), color = unname(pal)),
    fs::path(path, "tx_type_palette.parquet")
  )
  write_assay_dir(self@assays, fs::path(path, "assays"), "transcript_id")
  write_assay_dir(
    prop_raw(self, "gene_assays"),
    fs::path(path, "gene_assays"),
    "gene_id"
  )
  dea <- self@dea
  for (nm in intersect(
    c("det", "deg", uncertainty_table_names()),
    names(dea)
  )) {
    write_parquet(dea[[nm]], fs::path(path, "dea", nm, ext = "parquet"))
  }
  if (!is.null(dea[["cutoffs"]])) {
    write_parquet(
      list_to_kv(dea[["cutoffs"]]),
      fs::path(path, "dea", "cutoffs.parquet")
    )
  }
  gsea_files <- list_file_names(rlang::names2(self@gsea))
  for (i in seq_along(self@gsea)) {
    write_parquet(
      flatten_list_columns(self@gsea[[i]]),
      fs::path(path, "gsea", paste0(gsea_files[[i]], ".parquet"))
    )
  }
  invisible(path)
}

#' Write the metadata of an experiment and its inferential replicates
#'
#' The replicates go to `inf_reps/`, one file per draw; their type, number and
#' moments count go to `metadata.parquet`.
#' @keywords internal
#' @noRd
write_experiment_metadata <- function(self, path) {
  meta <- self@metadata
  # Read as the draws of the object: the selection of a subset applies
  # even when list operations dropped its attribute
  reps <- object_inf_reps(self, meta[["inf_reps"]])
  meta[["inf_reps"]] <- NULL
  reps_meta <- write_inf_reps(reps, fs::path(path, "inf_reps"))
  rm(reps)
  if (length(reps_meta)) {
    replaced <- intersect(names(meta), inf_reps_keys())
    if (length(replaced)) {
      cli::cli_warn(
        message = c(
          "!" = paste0(
            "The {.code metadata} {cli::qty(length(replaced))}entr{?y/ies} ",
            "{.val {replaced}} {cli::qty(length(replaced))}",
            "{?is/are} replaced by the description of the inferential ",
            "replicates."
          )
        ),
        class = "isoformic_metadata_replaced"
      )
    }
    meta[inf_reps_keys()] <- NULL
    meta <- c(meta, reps_meta)
  }
  if (length(meta)) {
    write_parquet(list_to_kv(meta), fs::path(path, "metadata.parquet"))
  }
  invisible(path)
}

#' Names of a list, in order, as key/value entries
#'
#' The elements are written to one file each, and files have no order: the
#' first assay, for example, is the default one. They cannot have every name
#' either (see `list_file_names()`). `in_stored_order()` gives the elements
#' read back the names and the order of the entries; those without an entry
#' (directories of earlier versions have none) come last, as they are.
#' @keywords internal
#' @noRd
order_to_kv <- function(what, x) {
  out <- as.list(rlang::names2(x))
  names(out) <- sprintf("%s_%d", what, seq_along(out))
  out
}

#' @keywords internal
#' @noRd
in_stored_order <- function(x, info, what) {
  keys <- grep(paste0("^", what, "_[0-9]+$"), names(info), value = TRUE)
  keys <- keys[order(as.integer(sub("^.*_", "", keys)))]
  stored <- as.character(unlist(info[keys], use.names = FALSE))
  files <- list_file_names(stored)
  found <- files %in% names(x)
  others <- setdiff(names(x), files)
  out <- x[c(files[found], others)]
  names(out) <- c(stored[found], others)
  out
}

#' Names of the files of the elements of a list
#'
#' Those of the elements, except for what a file name cannot have on some
#' system (`KO/WT`, a dot at the start, `CON` on Windows), which is written as
#' in a URL, and for names that differ only in case (`TPM`, `tpm`), which are
#' one file on macOS and Windows.
#' @keywords internal
#' @noRd
list_file_names <- function(names) {
  encode <- function(name) {
    if (!nzchar(name)) {
      return("%")
    }
    chars <- strsplit(name, "", fixed = TRUE)[[1L]]
    bad <- grepl('[[:cntrl:]/\\\\:*?"<>|%]', chars)
    device <- "^([.]|(con|prn|aux|nul|com[0-9]|lpt[0-9])([.]|$))"
    bad[1L] <- bad[1L] || grepl(device, name, ignore.case = TRUE)
    chars[bad] <- sprintf("%%%02X", vapply(chars[bad], utf8ToInt, integer(1L)))
    paste(chars, collapse = "")
  }
  files <- vapply(as.character(names), encode, character(1L), USE.NAMES = FALSE)
  again <- which(duplicated(tolower(files)))
  files[again] <- paste0(files[again], "%", again)
  files
}

#' Levels of the factor columns of a table, one row per level
#'
#' Parquet keeps a factor as text. The order of the levels is the reference of
#' the group contrasts, so without them a contrast can change its sign.
#' `restore_factors()` makes the columns factors again.
#' @keywords internal
#' @noRd
factor_levels_table <- function(table) {
  factors <- as.list(table)[vapply(table, is.factor, logical(1L))]
  rows <- lapply(names(factors), function(name) {
    values <- factors[[name]]
    tibble::tibble(
      column = name,
      level = levels(values),
      ordered = is.ordered(values)
    )
  })
  empty <- tibble::tibble(
    column = character(),
    level = character(),
    ordered = logical()
  )
  dplyr::bind_rows(empty, rows)
}

#' @keywords internal
#' @noRd
restore_factors <- function(table, levels_table) {
  for (column in intersect(unique(levels_table$column), names(table))) {
    rows <- levels_table$column == column
    values <- as.character(table[[column]])
    # A file edited by hand can have other values: they would become missing
    if (all(is.na(values) | values %in% levels_table$level[rows])) {
      table[[column]] <- factor(
        values,
        levels = levels_table$level[rows],
        ordered = levels_table$ordered[rows][[1L]]
      )
    }
  }
  table
}

#' Copy the annotation into an experiment directory when it must be
#'
#' The annotation is copied with `copy_annotation = TRUE`, and always when it
#' lies inside the directory being replaced (it would be lost). Returns the
#' annotation path to record: `"annotation"` for a copy, the path otherwise.
#' @param final_path The directory being replaced: as it was given, and with
#'   its symbolic links resolved (the last one).
#' @keywords internal
#' @noRd
store_annotation <- function(annot_path, final_path, path, copy_annotation) {
  if (is.null(annot_path)) {
    return("")
  }
  # One directory can be spelled in several ways
  spellings <- c(
    as.character(fs::path_abs(fs::path_expand(annot_path))),
    real_path(annot_path)
  )
  annot_inside <- any(vapply(
    final_path,
    function(dir) any(startsWith(paste0(spellings, "/"), paste0(dir, "/"))),
    logical(1L)
  ))
  is_experiment <- any(spellings %in% final_path)
  final_path <- final_path[[length(final_path)]]
  # An annotation in the session temporary directory is removed when the
  # session ends: copy it unless the experiment is written there as well
  annot_temporary <- !isTRUE(copy_annotation) &&
    !annot_inside &&
    fs::dir_exists(annot_path) &&
    in_session_tempdir(annot_path) &&
    !in_session_tempdir(final_path)
  if (!isTRUE(copy_annotation) && !annot_inside && !annot_temporary) {
    return(annot_path)
  }
  if (annot_temporary) {
    cli::cli_inform(
      message = c(
        i = paste0(
          "The annotation directory is in the temporary directory of this ",
          "R session; it is copied into the experiment directory so that ",
          "the experiment can be read in a later session."
        )
      ),
      class = "isoformic_annotation_copied"
    )
  }
  copy <- fs::path(path, "annotation")
  if (is_experiment) {
    # The tables are next to those of the experiment: only they are copied
    files <- fs::path(annot_path, annot_file_names())
    fs::dir_create(copy)
    fs::file_copy(files[fs::file_exists(files)], copy)
  } else {
    copy_directory(annot_path, copy)
  }
  # The stored ORF table is not valid for the copy (it is keyed by the file
  # times of the annotation): it is computed again when it is needed
  copied_orfs <- fs::path(path, "annotation", "annot_data_orfs.parquet")
  if (fs::file_exists(copied_orfs)) {
    fs::file_delete(copied_orfs)
  }
  "annotation"
}

#' Copy a directory, and the files that its links point to
#'
#' `fs::dir_copy()` copies a link as a link, which has no meaning in another
#' directory or on another computer. Links to nothing are left out.
#' @keywords internal
#' @noRd
copy_directory <- function(from, to) {
  fs::dir_create(to)
  entries <- as.character(fs::dir_ls(from, all = TRUE))
  for (entry in entries[file.exists(entries)]) {
    # Not `file.copy()`, which does not say why it failed
    copy <- if (dir.exists(entry)) fs::dir_copy else fs::file_copy
    copy(entry, fs::path(to, fs::path_file(entry)))
  }
  invisible(to)
}

#' Is a path under the temporary directory of the R session?
#'
#' [tempdir()] is removed when the R session ends, so an annotation stored
#' there cannot be referenced by an experiment written elsewhere.
#' @keywords internal
#' @noRd
in_session_tempdir <- function(path) {
  startsWith(real_path(path), paste0(real_path(session_tempdir()), "/"))
}

#' The session temporary directory (a function so tests can replace it)
#' @keywords internal
#' @noRd
session_tempdir <- function() {
  tempdir()
}

write_assay_dir <- function(assays, dir, id_col, collect = gc_pacer()) {
  if (!length(assays)) {
    return(invisible(NULL))
  }
  fs::dir_create(dir)
  files <- list_file_names(rlang::names2(assays))
  for (i in seq_along(assays)) {
    m <- assays[[i]]
    write_parquet(
      matrix_to_table(m, id_col),
      fs::path(dir, paste0(files[[i]], ".parquet"))
    )
    # Free the tables of the matrices written so far once they add up: the
    # tables of many matrices (assays, or the draws of the inferential
    # replicates) otherwise pile up before R collects them, about one copy
    # of the draws at 295,000 transcripts x 12 samples x 25 draws
    collect(matrix_cells(m))
    rm(m)
  }
  invisible(NULL)
}

#' Number of cells of a matrix and of its row names
#' @keywords internal
#' @noRd
matrix_cells <- function(m) {
  d <- dim(m)
  if (length(d) != 2L) {
    return(as.double(length(m)))
  }
  as.double(d[[1L]]) * (as.double(d[[2L]]) + 1)
}

#' Run a full garbage collection once enough data has gone through
#'
#' Returns a function that takes the number of cells just written or read
#' and calls `gc()` when the cells since the last collection reach
#' `threshold` (2 million cells, about 16 MB of doubles). A large matrix is
#' followed by a collection, as before, so that the tables of large draws
#' do not pile up, while small matrices, such as hundreds of small draws,
#' do not pay for a full collection each (about 0.1 s).
#' @keywords internal
#' @noRd
gc_pacer <- function(threshold = 2e6) {
  state <- new.env(parent = emptyenv())
  state$pending <- 0
  function(cells) {
    state$pending <- state$pending + cells
    if (state$pending >= threshold) {
      state$pending <- 0
      full_gc()
    }
    invisible(NULL)
  }
}

#' A full garbage collection (a function so tests can count the calls)
#' @keywords internal
#' @noRd
full_gc <- function() {
  invisible(gc())
}

matrix_to_table <- function(m, id_col) {
  # A matrix without rows has no row names: R drops empty dimnames
  if (
    !is.matrix(m) ||
      (is.null(rownames(m)) && nrow(m) > 0L) ||
      is.null(colnames(m))
  ) {
    df <- as.data.frame(m, stringsAsFactors = FALSE, optional = TRUE)
    df <- cbind(
      stats::setNames(
        data.frame(rownames(m), stringsAsFactors = FALSE),
        id_col
      ),
      df
    )
    rownames(df) <- NULL
    return(df)
  }
  # One vector per column and nothing else: `as.data.frame()` allocates four
  # per column. The offsets are doubles, so they do not overflow.
  n <- nrow(m)
  rows <- seq_len(n)
  cols <- lapply(seq_len(ncol(m)), function(j) m[(j - 1) * n + rows])
  names(cols) <- colnames(m)
  df <- c(stats::setNames(list(rownames(m) %||% character()), id_col), cols)
  attr(df, "row.names") <- .set_row_names(n)
  class(df) <- "data.frame"
  df
}

table_to_matrix <- function(df, id_col, keep_type = FALSE) {
  ids <- as.character(df[[id_col]])
  values <- df[, setdiff(colnames(df), id_col), drop = FALSE]
  # Integer columns stay integer with `keep_type`; a table without rows
  # would otherwise give a logical matrix
  integer_cols <- isTRUE(keep_type) &&
    length(values) > 0L &&
    all(vapply(values, is.integer, logical(1L)))
  m <- as.matrix(values)
  rm(values)
  storage.mode(m) <- if (integer_cols) "integer" else "double"
  rownames(m) <- ids
  m
}

read_assay_dir <- function(dir, id_col, keep_type = FALSE) {
  if (!fs::dir_exists(dir)) {
    return(list())
  }
  lapply(list_element_files(dir), function(f) {
    table_to_matrix(read_parquet(f), id_col, keep_type = keep_type)
  })
}

#' Files of the elements of a list, by the names that they were written with
#'
#' An earlier version wrote an element called `KO/WT` to `KO/WT.parquet`, and
#' one with a dot at the start to a hidden file.
#' @returns The paths, named without the directory and the extension. Those that
#'   the earlier version did not find come last, so the default assay is the
#'   same.
#' @keywords internal
#' @noRd
list_element_files <- function(dir) {
  files <- fs::dir_ls(
    dir,
    recurse = TRUE,
    all = TRUE,
    type = c("file", "symlink")
  )
  names <- as.character(fs::path_rel(files, dir))
  # macOS adds `._x.parquet` to `x.parquet` on the disks of other systems
  is_element <- endsWith(names, ".parquet") & !grepl("(^|/)[.]_", names)
  files <- as.character(files[is_element])
  # Not `fs::path_ext_remove()`, which takes a dot at the end of a name too
  names <- sub("[.]parquet$", "", names[is_element])
  was_lost <- grepl("^[.]|/", names)
  stats::setNames(files, names)[order(was_lost)]
}

#' Keys of metadata.parquet that describe the stored inferential replicates
#' @keywords internal
#' @noRd
inf_reps_keys <- function() {
  c("inf_reps_n_draws", "inf_reps_samp_type", "inf_reps_moments_n")
}

#' File name of draw `k` of `n` (zero-padded so that the files sort in order)
#' @keywords internal
#' @noRd
inf_reps_file <- function(k, n) {
  width <- max(4L, nchar(as.character(n)))
  sprintf(paste0("draw_%0", width, "d.parquet"), k)
}

#' Can the inferential replicates be written as wide Parquet files?
#'
#' Every draw must be a numeric matrix with sample names (and transcript
#' names when it has rows); the moments, when present, a list with the
#' `mean` and `var` matrices, named the same way, and a single `n`.
#' @keywords internal
#' @noRd
inf_reps_writable <- function(reps) {
  named_matrix <- function(m) {
    is.matrix(m) &&
      is.numeric(m) &&
      !is.null(colnames(m)) &&
      (nrow(m) == 0L || !is.null(rownames(m)))
  }
  if (!is.list(reps) || !all(vapply(reps, named_matrix, logical(1L)))) {
    return(FALSE)
  }
  samp_type <- attr(reps, "samp_type", exact = TRUE)
  if (
    !is.null(samp_type) && !(is.character(samp_type) && length(samp_type) == 1L)
  ) {
    return(FALSE)
  }
  mom <- attr(reps, "moments", exact = TRUE)
  is.null(mom) ||
    (is.list(mom) &&
      identical(names(mom), c("mean", "var", "n")) &&
      named_matrix(mom$mean) &&
      named_matrix(mom$var) &&
      is.numeric(mom$n) &&
      length(mom$n) == 1L)
}

#' Write the inferential replicates as one wide Parquet file per draw
#'
#' `dir/draw_0001.parquet`, ... hold `transcript_id` and one column per
#' sample; `dir/moments/mean.parquet` and `dir/moments/var.parquet` the
#' moments, when the replicates have them. One draw is converted at a time,
#' and the long table of all the draws is never built. Returns the entries
#' to record in metadata.parquet (none when there is nothing to write).
#' @keywords internal
#' @noRd
write_inf_reps <- function(reps, dir) {
  if (is.null(reps)) {
    return(list())
  }
  if (!inf_reps_writable(reps)) {
    cli::cli_warn(
      message = c(
        "!" = "The inferential replicates are not written.",
        i = paste0(
          "{.code metadata$inf_reps} must be a list of numeric matrices ",
          "with transcript and sample names, as returned by ",
          "{.fn read_inferential_replicates}."
        )
      ),
      class = "isoformic_inf_reps_not_written"
    )
    return(list())
  }
  lost <- inf_reps_lost(reps)
  if (length(lost)) {
    cli::cli_warn(
      message = c(
        "!" = "Some properties of the inferential replicates are not written.",
        i = "Not kept: {lost}.",
        i = paste0(
          "Only the draws (values and dimnames), the {.field samp_type} ",
          "attribute and the {.field moments} attribute are written."
        )
      ),
      class = "isoformic_inf_reps_changed"
    )
  }
  fs::dir_create(dir)
  n <- length(reps)
  # One draw at a time, with the selection of a subset applied (a copy of
  # the selected rows and columns of that draw only; none without one)
  read_draw <- inf_reps_reader(reps)
  files <- fs::path_ext_remove(inf_reps_file(seq_len(n), n))
  collect <- gc_pacer()
  for (k in seq_len(n)) {
    write_assay_dir(
      stats::setNames(list(read_draw(k)), files[[k]]),
      dir,
      "transcript_id",
      collect = collect
    )
  }
  out <- list(inf_reps_n_draws = n)
  samp_type <- attr(reps, "samp_type", exact = TRUE)
  if (!is.null(samp_type)) {
    out$inf_reps_samp_type <- samp_type
  }
  mom <- inf_reps_moments(reps)
  if (!is.null(mom)) {
    write_assay_dir(
      list(mean = mom$mean, var = mom$var),
      fs::path(dir, "moments"),
      "transcript_id"
    )
    out$inf_reps_moments_n <- encode_moments_n(mom$n)
  }
  out
}

#' Properties of the inferential replicates that write_inf_reps() drops
#'
#' Returns a description of each one present: names of the draws, other
#' attributes of the list, attributes of the draws or the moments matrices
#' other than `dim` and `dimnames`, and names of their dimnames.
#' @keywords internal
#' @noRd
inf_reps_lost <- function(reps) {
  lost <- character()
  if (!is.null(names(reps))) {
    lost <- c(lost, "the names of the draws")
  }
  # The selection of a subset is applied when the draws are written
  extra <- setdiff(
    names(attributes(reps)),
    c("names", "samp_type", "moments", "selection")
  )
  if (length(extra)) {
    lost <- c(lost, paste0("the list attributes ", toString(extra)))
  }
  mom <- attr(reps, "moments", exact = TRUE)
  mats <- c(as.list(reps), if (!is.null(mom)) list(mom$mean, mom$var))
  matrix_extra <- function(m) {
    length(setdiff(names(attributes(m)), c("dim", "dimnames"))) > 0L ||
      !is.null(names(dimnames(m)))
  }
  if (any(vapply(mats, matrix_extra, logical(1L)))) {
    lost <- c(
      lost,
      "attributes of the matrices other than dim and dimnames (or names of their dimnames)"
    )
  }
  if (!is.null(mom) && length(setdiff(names(attributes(mom)), "names"))) {
    lost <- c(lost, "attributes of the moments list")
  }
  lost
}

#' Encode and decode the number of draws behind the moments
#'
#' metadata.parquet stores text; a double `n` gets a decimal point (or is
#' written in full precision) so that it reads back as a double, an integer
#' `n` reads back as an integer.
#' @keywords internal
#' @noRd
encode_moments_n <- function(n) {
  if (is.integer(n)) {
    return(as.character(n))
  }
  out <- sprintf("%.17g", as.double(n))
  if (grepl("^-?[0-9]+$", out)) {
    out <- paste0(out, ".0")
  }
  out
}

decode_moments_n <- function(x) {
  x <- as.character(x)
  if (is.na(x) || grepl("^-?[0-9]+$", x)) {
    return(as.integer(x))
  }
  suppressWarnings(as.double(x))
}

#' Read the inferential replicates written by `write_inf_reps()`
#'
#' One draw is read at a time. Draws with the same dimnames as the previous
#' one share its dimnames, as the draws of `read_inferential_replicates()`
#' do.
#' @keywords internal
#' @noRd
read_inf_reps <- function(dir, metadata) {
  n <- suppressWarnings(as.integer(metadata[["inf_reps_n_draws"]]))
  if (length(n) != 1L || is.na(n) || n < 0L) {
    cli::cli_abort(
      message = c(
        x = paste0(
          "{.path {dir}} holds inferential replicates but ",
          "{.file metadata.parquet} has no valid {.field inf_reps_n_draws}."
        )
      ),
      class = "isoformic_invalid_experiment_dir"
    )
  }
  reps <- vector("list", n)
  last_dn <- NULL
  collect <- gc_pacer()
  for (k in seq_len(n)) {
    f <- fs::path(dir, inf_reps_file(k, n))
    if (!fs::file_exists(f)) {
      cli::cli_abort(
        message = c(x = "Inferential replicate file {.path {f}} is missing."),
        class = "isoformic_invalid_experiment_dir"
      )
    }
    m <- table_to_matrix(read_parquet(f), "transcript_id", keep_type = TRUE)
    if (identical(dimnames(m), last_dn)) {
      dimnames(m) <- last_dn
    } else {
      last_dn <- dimnames(m)
    }
    reps[[k]] <- m
    collect(matrix_cells(m))
    rm(m)
  }
  samp_type <- metadata[["inf_reps_samp_type"]]
  if (!is.null(samp_type)) {
    attr(reps, "samp_type") <- samp_type
  }
  mom_n <- metadata[["inf_reps_moments_n"]]
  if (!is.null(mom_n)) {
    mom <- read_assay_dir(
      fs::path(dir, "moments"),
      "transcript_id",
      keep_type = TRUE
    )
    if (!all(c("mean", "var") %in% names(mom))) {
      cli::cli_abort(
        message = c(
          x = "The moments of the inferential replicates in {.path {dir}} are incomplete."
        ),
        class = "isoformic_invalid_experiment_dir"
      )
    }
    attr(reps, "moments") <- list(
      mean = mom$mean,
      var = mom$var,
      n = decode_moments_n(mom_n)
    )
  }
  reps
}

flatten_list_columns <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  is_list <- vapply(df, is.list, logical(1L))
  df[is_list] <- lapply(df[is_list], function(col) {
    vapply(
      col,
      function(v) paste(as.character(v), collapse = ";"),
      character(1L)
    )
  })
  df
}

#' @rdname isoformic-io
#' @export
read_isoformic <- function(path, annot_path = NULL) {
  assert_dir_exists(path)
  path <- as.character(fs::path_abs(fs::path_expand(path)))
  exp_file <- fs::path(path, "experiment.parquet")
  if (!fs::file_exists(exp_file)) {
    cli::cli_abort(
      message = c(
        x = "{.path {path}} is not an IsoformicExperiment directory (no {.file experiment.parquet})."
      ),
      class = "isoformic_invalid_experiment_dir"
    )
  }
  info <- kv_to_list(read_parquet(exp_file))
  if (is.null(annot_path)) {
    stored <- info[["annot_path"]] %||% ""
    if (
      identical(stored, "annotation") ||
        is_annotation_dir(fs::path(path, "annotation"))
    ) {
      annot_path <- as.character(fs::path(path, "annotation"))
    } else if (nzchar(stored)) {
      annot_path <- stored
    }
  }
  col_data_file <- fs::path(path, "col_data.parquet")
  col_data <- if (fs::file_exists(col_data_file)) {
    read_parquet(col_data_file)
  } else {
    NULL
  }
  levels_file <- fs::path(path, "col_data_levels.parquet")
  if (fs::file_exists(levels_file)) {
    col_data <- restore_factors(col_data, read_parquet(levels_file))
  }
  meta_file <- fs::path(path, "metadata.parquet")
  metadata <- if (fs::file_exists(meta_file)) {
    kv_to_list(read_parquet(meta_file))
  } else {
    list()
  }
  # Directories written before the replicates were saved have no inf_reps/
  reps_dir <- fs::path(path, "inf_reps")
  if (fs::dir_exists(reps_dir)) {
    reps <- read_inf_reps(reps_dir, metadata)
    metadata[inf_reps_keys()] <- NULL
    metadata["inf_reps"] <- list(reps)
    rm(reps)
  }
  pal_file <- fs::path(path, "tx_type_palette.parquet")
  palette <- NULL
  if (fs::file_exists(pal_file)) {
    pal <- read_parquet(pal_file)
    palette <- stats::setNames(pal$color, pal$transcript_type)
  }
  dea <- list()
  for (nm in c("det", "deg", uncertainty_table_names())) {
    f <- fs::path(path, "dea", nm, ext = "parquet")
    if (fs::file_exists(f)) {
      dea[[nm]] <- read_parquet(f)
    }
  }
  # Fold-change tables written by earlier development versions carry the
  # removed confidence class: derive the current columns; nothing is written
  conf <- dea[["confidence"]]
  if (!is.null(conf) && !"unstable" %in% colnames(conf)) {
    min_agreement <- suppressWarnings(
      as.numeric(metadata[["uncertainty_min_agreement"]])
    )
    if (length(min_agreement) != 1L || is.na(min_agreement)) {
      min_agreement <- uncertainty_defaults()$min_agreement
    }
    dea[["confidence"]] <- upgrade_confidence_table(conf, min_agreement)
    cli::cli_inform(
      message = c(
        i = paste0(
          "The stored fold-change table was written by an earlier ",
          "development version; its confidence class was removed and ",
          "{.field unstable} derived from {.field sign_agreement}."
        )
      ),
      class = "isoformic_legacy_confidence"
    )
  }
  rm(conf)
  cut_file <- fs::path(path, "dea", "cutoffs.parquet")
  if (fs::file_exists(cut_file)) {
    raw <- kv_to_list(read_parquet(cut_file))
    dea[["cutoffs"]] <- list(
      log2fc = as.numeric(raw$log2fc),
      pvalue = as.numeric(raw$pvalue),
      use_fdr = as.logical(raw$use_fdr)
    )
  }
  gsea <- list()
  gsea_dir <- fs::path(path, "gsea")
  if (fs::dir_exists(gsea_dir)) {
    gsea <- lapply(list_element_files(gsea_dir), read_parquet)
    gsea <- in_stored_order(gsea, info, "gsea")
  }
  IsoformicExperiment(
    experiment_name = info[["experiment_name"]],
    annot_path = annot_path,
    assays = in_stored_order(
      read_assay_dir(fs::path(path, "assays"), "transcript_id"),
      info,
      "assay"
    ),
    col_data = col_data,
    gene_assays = in_stored_order(
      read_assay_dir(fs::path(path, "gene_assays"), "gene_id"),
      info,
      "gene_assay"
    ),
    dea = dea,
    gsea = gsea,
    metadata = metadata,
    data_path = path,
    tx_type_palette = palette
  )
}

# Conversion ------------------------------------------------------------------

#' Convert Between IsoformicExperiment and SummarizedExperiment
#'
#' @description
#' `as_isoformic()` builds an [IsoformicExperiment] from a
#' `SummarizedExperiment` (for example the output of `tximeta`), from a
#' `tximport` list (`abundance`, `counts`, `length`) or from a named list of
#' matrices. `as_summarized_experiment()` does the reverse at the transcript
#' or gene level, which is convenient for running Bioconductor tools such as
#' `DESeq2` or `fishpond` on the stored assays (a `counts` assay is placed
#' first, as those tools expect). The `metadata` of the result holds
#' `experiment_name`, `annot_path` and the object's `metadata` without the
#' inferential replicates.
#'
#' @param x A `SummarizedExperiment`, a `tximport` list or a named list of
#'   matrices. An [IsoformicExperiment] is returned as it is.
#' @param annot_path Annotation directory or GFF3/GTF file.
#' @param col_data Sample metadata; taken from `colData(x)` when `x` is a
#'   `SummarizedExperiment`.
#' @param experiment_name Optional experiment name.
#' @param ignore_after_bar Logical, truncate GENCODE `|`-separated
#'   transcript IDs.
#' @param drop_unannotated Logical, drop transcripts absent from the
#'   annotation instead of failing.
#' @param self An [IsoformicExperiment].
#' @param level `"transcript"` (default) or `"gene"`.
#' @param ... Not used; reserved for methods.
#'
#' @returns `as_isoformic()` returns an [IsoformicExperiment];
#'   `as_summarized_experiment()` returns a `SummarizedExperiment`.
#'
#' @examples
#' iso <- example_isoformic()
#' txi <- list(
#'   abundance = tx_assay(iso, "abundance"),
#'   counts = tx_assay(iso, "counts")
#' )
#' annot <- system.file("extdata", "example_experiment", "annotation", package = "isoformic")
#' iso2 <- as_isoformic(txi, annot_path = annot, col_data = col_data(iso))
#' iso2
#'
#' # Loading the SummarizedExperiment namespace takes several seconds
#' if (interactive() && requireNamespace("SummarizedExperiment", quietly = TRUE)) {
#'   se <- as_summarized_experiment(iso, level = "gene")
#'   se
#' }
#'
#' @name isoformic-conversion
#' @rdname isoformic-conversion
NULL

#' @rdname isoformic-conversion
#' @export
as_isoformic <- function(
  x,
  annot_path,
  col_data = NULL,
  experiment_name = NULL,
  ignore_after_bar = TRUE,
  drop_unannotated = FALSE
) {
  rlang::check_required(x)
  if (S7::S7_inherits(x, IsoformicExperiment)) {
    return(x)
  }
  rlang::check_required(annot_path)
  if (inherits(x, "SummarizedExperiment")) {
    rlang::check_installed("SummarizedExperiment")
    assays <- as.list(SummarizedExperiment::assays(x))
    assays <- lapply(assays, function(m) {
      m <- as.matrix(m)
      if (is.null(rownames(m))) {
        rownames(m) <- rownames(x)
      }
      if (is.null(colnames(m))) {
        colnames(m) <- colnames(x)
      }
      m
    })
    if (is.null(col_data)) {
      col_data <- as.data.frame(SummarizedExperiment::colData(x))
      if (!"sample_id" %in% colnames(col_data)) {
        col_data <- cbind(sample_id = colnames(x), col_data)
      }
      col_data$files <- NULL
    }
  } else if (is.list(x) && !is.data.frame(x)) {
    assays <- x[vapply(
      x,
      function(v) is.matrix(v) || is.data.frame(v),
      logical(1L)
    )]
    if (!length(assays)) {
      cli::cli_abort(
        message = c(
          x = "{.arg x} must contain at least one matrix (e.g. {.field abundance})."
        ),
        class = "isoformic_invalid_assays"
      )
    }
  } else {
    cli::cli_abort(
      message = c(
        x = "Cannot convert an object of class {.cls {class(x)}} to {.cls IsoformicExperiment}."
      ),
      class = "isoformic_convert_error"
    )
  }
  assays <- standardize_assays(assays)
  if (isTRUE(ignore_after_bar) && length(assays)) {
    # The assays share their row names; they are renamed, which copies them,
    # only when an ID has a bar
    ids <- rownames(assays[[1L]])
    if (any(grepl("|", ids, fixed = TRUE))) {
      ids <- sub("\\|.*$", "", ids)
      assays <- lapply(assays, function(m) {
        rownames(m) <- ids
        m
      })
    }
  }
  annot_dir <- resolve_annot_path(annot_path)
  if (isTRUE(drop_unannotated)) {
    assays <- drop_unannotated_rows(assays, annot_dir)
  }
  IsoformicExperiment(
    experiment_name = experiment_name,
    annot_path = annot_dir,
    assays = assays,
    col_data = col_data
  )
}

#' @rdname isoformic-conversion
#' @export
as_summarized_experiment <- S7::new_generic(
  "as_summarized_experiment",
  "self",
  function(self, level = c("transcript", "gene"), ...) {
    S7::S7_dispatch()
  }
)

S7::method(as_summarized_experiment, IsoformicExperiment) <- function(
  self,
  level = c("transcript", "gene"),
  ...
) {
  rlang::check_installed("SummarizedExperiment")
  level <- rlang::arg_match(level)
  if (identical(level, "transcript")) {
    assays <- self@assays
    row_df <- as.data.frame(row_data(self))
    rownames(row_df) <- row_df$transcript_id
  } else {
    assays <- self@gene_assays
    row_df <- as.data.frame(gene_data(self))
    rownames(row_df) <- row_df$gene_id
    # `strand` is a reserved column name in Bioconductor row ranges
    names(row_df)[names(row_df) == "strand"] <- "gene_strand"
  }
  col_df <- as.data.frame(self@col_data)
  rownames(col_df) <- col_df$sample_id
  col_df <- col_df[colnames(assays[[1L]]), , drop = FALSE]
  # Bioconductor tools (DESeq2) expect `counts` to be the first assay
  assays <- assays[order(names(assays) != "counts")]
  # The inferential replicates stay in the object: in the metadata of the
  # result they would be written with every saved or serialised copy of it
  meta <- self@metadata
  meta[["inf_reps"]] <- NULL
  SummarizedExperiment::SummarizedExperiment(
    assays = assays,
    rowData = row_df,
    colData = col_df,
    metadata = c(
      list(
        experiment_name = self@experiment_name,
        annot_path = self@annot_path
      ),
      meta
    )
  )
}

#' Example IsoformicExperiment
#'
#' Loads a small [IsoformicExperiment] bundled with the package: transcript
#' abundances (TPM) and demonstration counts (TPM x 20, rounded) for the
#' isoforms of 69 genes from a preeclampsia placenta RNA-seq study (25
#' samples), GENCODE v50 annotation and transcript sequences for those
#' genes, and transcript- and gene-level differential expression results.
#' It is used throughout the documentation and is suitable for trying every
#' method of the class in well under a second.
#'
#' @details
#' The annotation directory of the bundled experiment is copied on every call
#' into a new directory under [tempdir()], and the returned object points
#' there (`iso@annot_path`). Functions that store tables in the
#' annotation directory, such as [extract_transcript_sequences()],
#' [transcript_orfs()], [add_appris()], [add_riboseq_orfs()] or
#' [add_nmd_exons()], therefore change only that private copy: the installed
#' package is never modified, two calls never see each other's changes, and
#' the copy is removed with the temporary directory when the R session ends.
#' [write_isoformic()] copies such a temporary annotation into an experiment
#' directory outside [tempdir()], so an object saved there can be read again
#' in a later session.
#'
#' @returns An [IsoformicExperiment] whose annotation directory is a private
#'   temporary copy of the bundled one.
#'
#' @examples
#' iso <- example_isoformic()
#' iso
#'
#' @export
example_isoformic <- function() {
  path <- system.file("extdata", "example_experiment", package = "isoformic")
  if (!nzchar(path)) {
    cli::cli_abort(
      message = c(
        x = "The example experiment is not available in this installation."
      ),
      class = "isoformic_missing_example"
    )
  }
  iso <- read_isoformic(
    path,
    annot_path = private_annotation_copy(fs::path(path, "annotation"))
  )
  iso@data_path <- NULL
  iso
}

#' Copy a bundled annotation directory to a new writable temporary directory
#'
#' Bundled data lives inside the installed package, which can be read-only
#' and must never be modified: the copy gives the caller a directory that
#' functions storing tables in the annotation can write to.
#' @keywords internal
#' @noRd
private_annotation_copy <- function(source) {
  dest <- fs::path(
    fs::file_temp(pattern = "isoformic_example_", tmp_dir = tempdir()),
    "annotation"
  )
  fs::dir_copy(source, dest)
  # Installed files can be read-only; the new directories are not
  files <- fs::dir_ls(dest, recurse = TRUE, type = "file")
  if (length(files) > 0L) {
    fs::file_chmod(files, "u+w")
  }
  as.character(fs::path_real(dest))
}
