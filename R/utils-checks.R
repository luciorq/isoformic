#' Assert That a File Path Exists
#'
#' @param path Character string with the path to check.
#' @param arg Name of the argument being checked, used in the error message.
#'
#' @keywords internal
#' @noRd
assert_file_exists <- function(path, arg = rlang::caller_arg(path)) {
  if (!rlang::is_string(path) || !isTRUE(fs::file_exists(path))) {
    cli::cli_abort(
      message = c(
        x = "{.arg {arg}} must be the path to an existing file.",
        i = "Received: {.path {path}}."
      ),
      class = "isoformic_annot_file_dont_exist"
    )
  }
  return(invisible(TRUE))
}

#' Assert That a Directory Exists
#' @keywords internal
#' @noRd
assert_dir_exists <- function(path, arg = rlang::caller_arg(path)) {
  if (!rlang::is_string(path) || !isTRUE(fs::dir_exists(path))) {
    cli::cli_abort(
      message = c(
        x = "{.arg {arg}} must be the path to an existing directory.",
        i = "Received: {.path {path}}."
      ),
      class = "isoformic_dir_dont_exist"
    )
  }
  return(invisible(TRUE))
}

#' Check Whether Optional Dependencies Are Installed
#'
#' Iterates over packages and checks whether they are installed.
#' In a non-interactive session it returns `TRUE` or `FALSE`.
#' In an interactive session it prompts the user to install missing packages
#' and returns `TRUE` if the installation succeeded.
#'
#' @keywords internal
#' @noRd
check_installed <- function(pkgs) {
  missing_pkgs <- pkgs[!vapply(pkgs, rlang::is_installed, logical(1L))]
  if (identical(length(missing_pkgs), 0L)) {
    return(invisible(TRUE))
  }
  return_res <- FALSE
  if (rlang::is_interactive()) {
    return_res <- rlang::try_fetch(
      expr = {
        rlang::check_installed(
          pkg = missing_pkgs,
          call = rlang::caller_env(n = 2L)
        )
        TRUE
      },
      error = function(cnd) FALSE
    )
  }
  return(invisible(return_res))
}

#' Coerce to a Scalar String or Abort
#' @keywords internal
#' @noRd
check_string <- function(x, arg = rlang::caller_arg(x), allow_null = FALSE) {
  if (is.null(x) && isTRUE(allow_null)) {
    return(invisible(NULL))
  }
  if (!rlang::is_string(x)) {
    cli::cli_abort(
      message = c(x = "{.arg {arg}} must be a single character string."),
      class = "isoformic_not_string"
    )
  }
  return(invisible(x))
}

#' Check a Scalar Numeric Threshold or Abort
#'
#' Accepts a single, non-missing number between `lower` and `upper`.
#' @keywords internal
#' @noRd
check_threshold <- function(
  x,
  lower = 0,
  upper = Inf,
  allow_null = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (is.null(x) && isTRUE(allow_null)) {
    return(invisible(NULL))
  }
  ok <- (rlang::is_scalar_double(x) || rlang::is_scalar_integer(x)) &&
    !is.na(x) &&
    x >= lower &&
    x <= upper
  if (!isTRUE(ok)) {
    cli::cli_abort(
      message = c(
        x = "{.arg {arg}} must be a single number between {lower} and {upper}."
      ),
      class = "isoformic_invalid_argument",
      call = call
    )
  }
  return(invisible(x))
}

#' Assert That a Compressed File Is Complete
#'
#' R and DuckDB read a file that ends halfway as if it were complete, so an
#' interrupted copy or download gives a part of an annotation without an
#' error. A file that is not compressed has no end that could be missing.
#'
#' A file of `bgzip` that is cut between two of its blocks has only lost its
#' end mark. That is a warning, as in `samtools`, because some programs do not
#' write the mark.
#' @keywords internal
#' @noRd
assert_complete_file <- function(path, call = rlang::caller_env()) {
  is_named <- grepl("\\.(b?gz|zst)$", path, ignore.case = TRUE)
  is_cut <- switch(
    file_compression(path),
    gzip = is_cut_gzip(path),
    zstd = is_cut_zstd(path),
    # Cut before it says what it is
    is_named && file.size(path) < 4
  )
  if (is_cut) {
    cli::cli_abort(
      message = c(
        x = "{.path {path}} is not complete, or damaged.",
        i = "Delete it, and copy or download it again."
      ),
      class = "isoformic_incomplete_file",
      call = call
    )
  }
  if (is_bgzip_file(path) && !has_bgzip_end(path)) {
    cli::cli_warn(
      message = c(
        "!" = "{.path {path}} has no end mark of {.code bgzip}: it may not be complete.",
        i = "Copy or download it again, unless the program that wrote it leaves the mark out."
      ),
      class = "isoformic_no_bgzip_end"
    )
  }
  return(invisible(TRUE))
}

#' Compression of a file, by its first bytes
#'
#' Not by its name: a browser can decompress `x.gff3.gz` and keep the name.
#' @returns `"gzip"`, `"zstd"`, `"bzip2"`, `"xz"`, `"zip"` or `"none"`.
#' @keywords internal
#' @noRd
file_compression <- function(path) {
  bytes <- readBin(path, what = "raw", n = 6L)
  # A zstd file can begin with a frame that is to be skipped (see
  # `is_cut_zstd()`); the first byte of those can be any of 0x50 to 0x5f
  if (identical(bytes[2:4], as.raw(c(0x2a, 0x4d, 0x18)))) {
    return("zstd")
  }
  # The fourth byte is the level of the compression
  if (identical(bytes[-4L], charToRaw("BZh1A"))) {
    return("bzip2")
  }
  first <- list(
    gzip = c(0x1f, 0x8b),
    zstd = c(0x28, 0xb5, 0x2f, 0xfd),
    xz = c(0xfd, 0x37, 0x7a, 0x58, 0x5a, 0x00),
    zip = c(0x50, 0x4b, 0x03, 0x04)
  )
  is_it <- vapply(
    first,
    function(x) identical(utils::head(bytes, length(x)), as.raw(x)),
    logical(1L)
  )
  if (any(is_it)) names(first)[is_it] else "none"
}

#' @keywords internal
#' @noRd
is_gzip_file <- function(path) {
  identical(file_compression(path), "gzip")
}

#' Is a file in the format of `bgzip`, gzip in blocks?
#'
#' The header of each block has a field `BC` with the length of the block.
#' @keywords internal
#' @noRd
is_bgzip_file <- function(path) {
  header <- readBin(path, what = "raw", n = 14L)
  length(header) == 14L &&
    identical(header[1:4], as.raw(c(0x1f, 0x8b, 0x08, 0x04))) &&
    identical(header[13:14], charToRaw("BC"))
}

#' Does a file end with the mark that `bgzip` writes?
#' @keywords internal
#' @noRd
has_bgzip_end <- function(path) {
  identical(file_tail(path, 28L), bgzip_end())
}

#' Does a gzip file end before its content does?
#'
#' Every part of a gzip file ends with the size of its content, modulo 2^32,
#' so a complete file gives as many bytes as its parts say. Most files have one
#' part; `cat a.gz b.gz` gives one for each file and `bgzip` one for every 64
#' kB. The end of the file alone says little: a program that downloads over
#' several connections can write it first, and R stops reading without a word
#' where the zeros of the missing part begin.
#' @returns `FALSE` also for a file that is not a gzip file.
#' @keywords internal
#' @noRd
is_cut_gzip <- function(path) {
  if (!is_gzip_file(path)) {
    return(FALSE)
  }
  size <- tryCatch(
    gzip_content_size(path),
    # What R says about damaged data, and about a file without its end
    warning = function(cnd) cnd,
    error = function(cnd) cnd
  )
  if (rlang::is_condition(size)) {
    if (is_time_limit(size)) {
      rlang::cnd_signal(size)
    }
    return(TRUE)
  }
  last <- gzip_last_sizes(path)
  if ((size %% 2^32) %in% last) {
    return(FALSE)
  }
  inner <- gzip_inner_sizes(path)
  too_much <- (sum(inner) + last - size) %% 2^32
  # One of them can come from data that look like a header
  !any(too_much %in% c(0, inner))
}

#' Size of the decompressed content of a gzip file
#' @keywords internal
#' @noRd
gzip_content_size <- function(path) {
  con <- gzfile(path, open = "rb")
  withr::defer(close(con))
  size <- 0
  repeat {
    bytes <- length(readBin(con, what = "raw", n = 2^24))
    if (!bytes) {
      return(size)
    }
    size <- size + bytes
  }
}

#' Content sizes that the last part of a gzip file can have recorded
#'
#' The size is in the last four bytes. Some programs fill a file up with zeros,
#' which do not count, and the size ends with zeros itself when it is below 16
#' MB: then there are several places where it can be.
#' @keywords internal
#' @noRd
gzip_last_sizes <- function(path) {
  size <- file.size(path)
  con <- file(path, open = "rb")
  withr::defer(close(con))
  # Position of the last byte that is not zero
  used <- size
  repeat {
    from <- max(used - 2^20, 0)
    seek(con, from)
    at <- which(readBin(con, what = "raw", n = used - from) != as.raw(0L))
    used <- from + max(at, 0L)
    if (length(at) || from == 0) {
      break
    }
  }
  ends <- unique(pmin(c(size, used + 0:3), size))
  vapply(
    ends,
    function(end) {
      seek(con, max(end - 4, 0))
      bytes_to_number(readBin(con, what = "raw", n = 4L))
    },
    numeric(1L)
  )
}

#' Content sizes of the parts of a gzip file, without the last one
#'
#' The size is in the four bytes before the header of the next part. The header
#' is found by its constant bytes, which compressed data have by chance once in
#' 2 * 10^11 bytes: in one of 200 files of 1 GB.
#' @param chunk Bytes that are read at a time.
#' @keywords internal
#' @noRd
gzip_inner_sizes <- function(path, chunk = 2^22) {
  con <- file(path, open = "rb")
  withr::defer(close(con))
  magic <- as.raw(c(0x1f, 0x8b, 0x08))
  sizes <- list()
  kept <- raw()
  repeat {
    new <- readBin(con, what = "raw", n = chunk)
    if (!length(new)) {
      break
    }
    bytes <- c(kept, new)
    at <- grepRaw(magic, bytes, fixed = TRUE, all = TRUE)
    at <- at[at > 4L & at + 9L <= length(bytes)]
    value <- function(offset) as.integer(bytes[at + offset])
    # Flags without the reserved ones, and the levels and systems there are
    at <- at[
      value(3L) < 32L &
        value(8L) %in% c(0L, 2L, 4L) &
        value(9L) %in% c(0:13, 255L)
    ]
    size <- 0
    for (i in 1:4) {
      size <- size + as.numeric(bytes[at - 5L + i]) * 256^(i - 1)
    }
    sizes <- c(sizes, list(size))
    # A header that lies across two chunks: with the next one, the four bytes
    # of the size and the first nine of the header are there
    kept <- utils::tail(bytes, 13L)
  }
  as.numeric(unlist(sizes))
}

#' Does a zstd file end before its content does?
#'
#' Every frame of the file says which of its blocks is the last one, so only the
#' headers are read (RFC 8878 has the format).
#' @returns `FALSE` also for a file that is not a zstd file.
#' @keywords internal
#' @noRd
is_cut_zstd <- function(path) {
  size <- file.size(path)
  con <- file(path, open = "rb")
  withr::defer(close(con))
  number <- function(at, n) {
    seek(con, at)
    bytes_to_number(readBin(con, what = "raw", n = n))
  }
  at <- 0
  while (at < size) {
    magic <- number(at, 4L)
    # A frame of another program, with its length
    if (magic >= 0x184D2A50 && magic <= 0x184D2A5F) {
      at <- at + 8 + number(at + 4, 4L)
      next
    }
    if (magic != 0xFD2FB528) {
      return(at > 0)
    }
    flags <- as.integer(number(at + 4, 1L))
    one_segment <- bitwAnd(flags, 32L) > 0L
    fields <- c(
      window = if (one_segment) 0 else 1,
      dictionary = c(0, 1, 2, 4)[[bitwAnd(flags, 3L) + 1L]],
      content_size = c(one_segment, 2, 4, 8)[[flags %/% 64L + 1L]]
    )
    at <- at + 5 + sum(fields)
    repeat {
      if (at + 3 > size) {
        return(TRUE)
      }
      block <- number(at, 3L)
      # One byte stands for a block of the same bytes
      repeated <- (block %/% 2) %% 4 == 1
      at <- at + 3 + if (repeated) 1 else block %/% 8
      if (block %% 2 == 1) {
        break
      }
    }
    # A checksum
    if (bitwAnd(flags, 4L) > 0L) {
      at <- at + 4
    }
  }
  at > size
}

#' The empty part that `bgzip` ends a file with
#' @keywords internal
#' @noRd
bgzip_end <- function() {
  hex <- "1f8b08040000000000ff0600424302001b0003000000000000000000"
  at <- seq(1L, nchar(hex), by = 2L)
  as.raw(strtoi(substring(hex, at, at + 1L), base = 16L))
}

#' Last bytes of a file
#' @keywords internal
#' @noRd
file_tail <- function(path, n) {
  con <- file(path, open = "rb")
  withr::defer(close(con))
  seek(con, max(file.size(path) - n, 0))
  readBin(con, what = "raw", n = n)
}

#' Number stored in four bytes, the lowest first
#' @keywords internal
#' @noRd
bytes_to_number <- function(bytes) {
  sum(as.numeric(bytes) * 256^(seq_along(bytes) - 1))
}
