# Upload the frozen datasets that the `frozen-data` GitHub release does not
# have. `fetch_frozen_data()` downloads them from there; a file that is missing
# there is built by every user from the files of other servers (3.6 GB for
# GTEx).
#
# Usage: Rscript data-raw/publish_frozen_data.R --check    # only list them
#        Rscript data-raw/publish_frozen_data.R            # just publish-frozen-data
#
# The files come from `get_isoformic_cache("frozen")` (see
# build_frozen_data.R) or from the package (`inst/extdata/frozen/`), and must
# have the MD5 of the registry. A file that the release has already is not
# replaced: after a change of its content under the same name, run
# `gh release upload frozen-data <file> --clobber`.
# Needs the GitHub command line tool `gh`, logged in.

pkgload::load_all(quiet = TRUE)

tag <- "frozen-data"
only_check <- "--check" %in% commandArgs(trailingOnly = TRUE)

gh <- function(...) {
  out <- system2("gh", shQuote(c(...)), stdout = TRUE)
  if (!is.null(attr(out, "status"))) {
    stop("`gh ", paste(..., collapse = " "), "` failed", call. = FALSE)
  }
  out
}

repo <- "luciorq/isoformic"
published <- gh(
  "release",
  "view",
  tag,
  "--repo",
  repo,
  "--json",
  "assets",
  "--jq",
  ".assets[].name"
)
registry <- frozen_datasets()
missing <- registry[!registry$file %in% published, ]
if (!nrow(missing)) {
  message("The release has all ", nrow(registry), " files.")
  quit(status = 0L)
}

files <- as.character(get_isoformic_cache("frozen", missing$file))
shipped <- as.character(fs::path_package("isoformic", "extdata", "frozen"))
files <- ifelse(
  file.exists(files),
  files,
  file.path(shipped, missing$file)
)
missing$size <- paste(round(file.size(files) / 1e6, 1), "MB")
missing$ready <- (unname(tools::md5sum(files)) == missing$md5) %in% TRUE
print(as.data.frame(missing[c("name", "file", "size", "ready")]))
if (!all(missing$ready)) {
  stop(
    "Build the files that are not ready first: ",
    "Rscript data-raw/build_frozen_data.R <name>",
    call. = FALSE
  )
}
if (!only_check) {
  gh("release", "upload", tag, files, "--repo", repo)
  message("Uploaded ", length(files), " files.")
}
