#' Download Reference Annotations and Sequences
#'
#' @description
#' Downloads annotation (GFF3/GTF) and sequence (transcript or genome FASTA)
#' files from the main public providers:
#'
#' * `"gencode"` (default): any GENCODE release for human (GRCh38) or mouse
#'   (GRCm39), including future releases.
#' * `"ensembl"`: any Ensembl release, for any species of any division
#'   (`vertebrates`, `plants`, `metazoa`, `fungi`, `protists`).
#' * `"ncbi"`: any NCBI assembly by accession (for example
#'   `GCF_009914755.1` for T2T-CHM13v2.0, `GCF_000001405.40` for GRCh38.p14).
#' * `"t2t"`: shorthand for `reference = "ncbi", accession = "GCF_009914755.1"`
#'   (telomere-to-telomere T2T-CHM13v2.0).
#' * `"mane"`: MANE (Matched Annotation from NCBI and EMBL-EBI) releases, the
#'   canonical transcript per protein-coding gene, in Ensembl or RefSeq
#'   coordinates and identifiers.
#' * `"fantom"`: the FANTOM CAT transcriptome assembly (Hon et al. 2017;
#'   GRCh37/hg19) at one of its levels (`version = "lv3_robust"` by
#'   default; `"lv1_raw"`, `"lv2_permissive"`, `"lv4_stringent"`), GTF
#'   only. FANTOM6 analyses use the lv3 robust catalog. The companion ID
#'   mapping, gene information and CAGE cluster tables come from
#'   [download_fantom_cat_tables()].
#'
#' The names of the files are known for GENCODE, for human and mouse in Ensembl
#' (with an explicit `version`), for the NCBI assemblies GRCh38, GRCm39 and
#' T2T-CHM13, for MANE (with an explicit `version`) and for FANTOM CAT. Such a
#' file is used when it is in `output_path`, without contacting the server, and
#' asked for directly when it is not. An annotation in `output_path` that is the
#' only one of its Ensembl release and species, and any file that is the only one
#' of its NCBI accession, are used in the same way. For `region = "all"`, the
#' Ensembl annotation must be the `chr_patch_hapl_scaff` file for that: whether a
#' species has one is only in the listing.
#'
#' For every other file, and when there is none with the known name (a new
#' genome patch, such as `GRCh38.p15`), the function lists the directory on the
#' server and picks the matching file, so new releases work without a package
#' update. When a GENCODE genome cannot be got (the server is down, or there is
#' no connection) and exactly one in `output_path` is of the release's assembly,
#' that one is used with a message. Requests for the current Ensembl or MANE
#' release always need the listing.
#'
#' Ensembl gives its FASTA files the same name in every recent release, so they
#' are saved with the release in the name
#' (`Homo_sapiens.GRCh38.116.cdna.all.fa.gz`), as older releases have it.
#'
#' Only the server of the provider is contacted. To depend on it less, name
#' directories and base URLs in `options(isoformic.reference_mirrors = )`.
#' They are asked first, for a file with the name that it is saved with: one in
#' a directory (a shared folder of a cluster without internet access) is used
#' where it is.
#'
#' Any other file reachable by URL (for example the T2T consortium Liftoff GFF3
#' files) can be cached the same way with [download_reference_url()], and HPRC
#' per-haplotype annotations with [download_hprc_annotation()].
#'
#' A busy server refuses connections, sometimes for most of a minute. A
#' connection that fails, and the answer of a busy server (HTTP 5xx, 408, 425
#' and 429), are tried again with increasing waits, for up to two minutes to
#' download a file and one minute to list a directory. A server that sends
#' nothing for a minute is given up. A transfer that is cut, or that goes
#' silent, goes on where it ended when the server can send the rest of the
#' file, and starts again when it cannot (after `timeout_limit` when it goes
#' silent). A `.gz` file is read to its end after the download: one that was cut
#' or damaged, and a web page in its place, are not kept.
#'
#' The server of EBI (GENCODE, and the Ensembl divisions without the
#' vertebrates) is known to refuse https connections while it answers over http,
#' so it is asked over http when https fails (not for a certificate that is not
#' accepted).
#'
#' The programs of `method = "wget"` and `"curl"` are run once, because they do
#' not tell R why they failed, and only after the directory was listed. Both
#' give up a request after a minute of silence; `wget` then repeats it by
#' itself, 20 times in all by default. Arguments in
#' `options(download.file.extra = )` replace those of the package.
#'
#' @param version Release version. GENCODE: the release number (`"50"`,
#'   `50`, or `"M39"` / `"39"` for mouse); `NULL` (default) uses `"50"` for
#'   human and `"M39"` for mouse. Ensembl: the release number (`"116"`);
#'   `NULL` uses the current release. MANE: `"1.5"`; `NULL` uses the current
#'   release. FANTOM: the level (`NULL` uses `"lv3_robust"`). NCBI: ignored
#'   (the accession identifies the assembly version); T2T: `NULL` or
#'   `"2.0"`.
#' @param reference One of `"gencode"`, `"ensembl"`, `"ncbi"`, `"t2t"`,
#'   `"mane"`, `"fantom"`.
#' @param organism `"human"` (default) or `"mouse"`. For Ensembl it sets the
#'   default `species` (`homo_sapiens` / `mus_musculus`).
#' @param file_type `"gff"` (default), `"gtf"`, `"fasta"` (transcript
#'   sequences; for Ensembl the `cdna.all` file), `"ncrna_fasta"` (Ensembl
#'   non-coding transcript sequences), `"genome_fasta"` (genome sequence;
#'   not provided by MANE) or `"polya"` (GENCODE manually annotated poly(A)
#'   sites and signals, `polyAs.gff3.gz`; see [polya_sites()]).
#' @param region Annotation flavour: `"all"` (default; reference chromosomes,
#'   patches, haplotypes and scaffolds), `"chr"` (reference chromosomes only)
#'   or `"primary"` (primary assembly). For `file_type = "genome_fasta"`,
#'   `"primary"` selects the primary assembly genome and the other values the
#'   full patched / toplevel genome. Ignored for NCBI, T2T, MANE and
#'   FANTOM.
#' @param species Ensembl species name in lower snake case
#'   (`"homo_sapiens"`, `"arabidopsis_thaliana"`). Defaults from `organism`.
#' @param division Ensembl division: `"vertebrates"` (default, the main
#'   Ensembl site), `"plants"`, `"metazoa"`, `"fungi"` or `"protists"`.
#' @param accession NCBI assembly accession (`GCF_...` or `GCA_...`),
#'   required for `reference = "ncbi"`.
#' @param mane_source Identifier space of MANE files: `"ensembl"` (default)
#'   or `"refseq"`.
#' @param output_path Directory where the file is saved. Defaults to
#'   `":cache:"`, the package cache (see [get_isoformic_cache()]).
#' @param timeout_limit Maximum time in seconds for each attempt of the
#'   download (`wget` has no such limit); a failed download is not started
#'   again after this time. `options("timeout")` is used when it is larger.
#'   Defaults to `3600`.
#' @param method Method used by [utils::download.file()]. Defaults to
#'   `"auto"`.
#'
#' @returns The full path to the downloaded (or already present) file.
#'
#' @section Errors:
#' The function fails early with a specific condition class:
#' * `isoformic_download_reference_no_internet_error`: no connection and no
#'   matching file in `output_path`.
#' * `isoformic_download_reference_release_not_found_error`: the release
#'   (or species, assembly) directory does not exist; for GENCODE the
#'   message lists the latest available releases.
#' * `isoformic_download_reference_connection_error` (also of class
#'   `isoformic_download_reference_error`): the server did not answer, or
#'   refused the connection, in every attempt to list the directory or to
#'   download the file. Nothing is known about the release, so try again
#'   later.
#' * `isoformic_download_reference_file_not_found_error`: the release exists
#'   but has no file of the requested type; the message lists the candidate
#'   files found.
#' * `isoformic_download_reference_error`: the transfer failed or produced
#'   an empty file (partial files are removed).
#'
#' @section Matching annotation and sequences:
#' Salmon indices must be built from the transcript FASTA of the same
#' provider and release as the annotation directory, so that transcript IDs
#' match: GENCODE FASTA headers are `|`-separated (handled by
#' `ignore_after_bar`), Ensembl `cdna.all` headers carry the versioned
#' transcript ID first, NCBI `rna.fna` headers carry the RefSeq accession,
#' and MANE provides both identifier spaces. NCBI updates the annotation of an
#' assembly without changing the names of its files: download the annotation
#' and the sequences together, into a new `output_path` when older ones are in
#' the cache. For lifted annotations (T2T
#' consortium Liftoff, HPRC CAT) extract the FASTA from the assembly with
#' `gffread -w transcripts.fa -g assembly.fa annotation.gff3`.
#'
#' @examples
#' \dontrun{
#' # GENCODE
#' gff_file <- download_reference(version = "50", file_type = "gff")
#' gtf_file <- download_reference(version = "50", file_type = "gtf", region = "chr")
#' gff_file_mouse <- download_reference(version = "M39", organism = "mouse")
#' genome_file <- download_reference(version = "50", file_type = "genome_fasta")
#'
#' # Ensembl: current human release, Arabidopsis from Ensembl Plants
#' ens_gff <- download_reference(reference = "ensembl")
#' ens_cdna <- download_reference(reference = "ensembl", file_type = "fasta")
#' ath_gff <- download_reference(
#'   reference = "ensembl", division = "plants", species = "arabidopsis_thaliana"
#' )
#'
#' # NCBI assemblies by accession, and the T2T-CHM13v2.0 shorthand
#' t2t_gff <- download_reference(reference = "t2t", file_type = "gff")
#' t2t_fasta <- download_reference(reference = "t2t", file_type = "fasta")
#' grch38_gff <- download_reference(reference = "ncbi", accession = "GCF_000001405.40")
#'
#' # MANE canonical transcripts (Ensembl identifiers)
#' mane_gff <- download_reference(reference = "mane", file_type = "gff")
#' c(gff_file, gtf_file, gff_file_mouse, genome_file, ens_gff, ens_cdna,
#'   ath_gff, t2t_gff, t2t_fasta, grch38_gff, mane_gff)
#' }
#'
#' @export
download_reference <- function(
  version = NULL,
  reference = c("gencode", "ensembl", "ncbi", "t2t", "mane", "fantom"),
  organism = c("human", "mouse"),
  file_type = c("gff", "gtf", "fasta", "ncrna_fasta", "genome_fasta", "polya"),
  region = c("all", "chr", "primary"),
  species = NULL,
  division = c("vertebrates", "plants", "metazoa", "fungi", "protists"),
  accession = NULL,
  mane_source = c("ensembl", "refseq"),
  output_path = ":cache:",
  timeout_limit = 3600,
  method = "auto"
) {
  reference <- tolower(reference)
  reference <- rlang::arg_match(
    reference,
    values = c("gencode", "ensembl", "ncbi", "t2t", "mane", "fantom")
  )
  organism <- tolower(organism)
  organism <- rlang::arg_match(organism)
  file_type <- tolower(file_type)
  file_type <- rlang::arg_match(file_type)
  region <- tolower(region)
  region <- rlang::arg_match(region)
  division <- tolower(division)
  division <- rlang::arg_match(division)
  mane_source <- tolower(mane_source)
  mane_source <- rlang::arg_match(mane_source)
  if (identical(file_type, "polya") && !identical(reference, "gencode")) {
    cli::cli_abort(
      message = c(
        x = "Poly(A) site annotations ({.val polya}) are only distributed by GENCODE.",
        i = "Use {.code reference = \"gencode\"}, or the PolyASite atlas ({.code fetch_frozen_data(\"polyasite\")})."
      ),
      class = "isoformic_download_reference_file_not_found_error"
    )
  }

  if (identical(output_path, ":cache:")) {
    output_path <- get_isoformic_cache()
  }
  check_string(output_path)

  resolve <- function(unlisted) {
    switch(
      reference,
      gencode = resolve_gencode_file(
        version,
        organism,
        file_type,
        region,
        cache_dir = output_path,
        unlisted = unlisted
      ),
      ensembl = resolve_ensembl_file(
        version = version,
        species = species %||%
          switch(organism, human = "homo_sapiens", mouse = "mus_musculus"),
        division = division,
        file_type = file_type,
        region = region,
        cache_dir = output_path,
        unlisted = unlisted
      ),
      ncbi = resolve_ncbi_file(
        accession,
        file_type,
        cache_dir = output_path,
        unlisted = unlisted
      ),
      t2t = {
        check_t2t_request(version, organism)
        resolve_ncbi_file(
          "GCF_009914755.1",
          file_type,
          cache_dir = output_path,
          unlisted = unlisted
        )
      },
      mane = resolve_mane_file(
        version,
        mane_source,
        file_type,
        cache_dir = output_path,
        unlisted = unlisted
      ),
      fantom = resolve_fantom_file(
        version,
        file_type,
        cache_dir = output_path,
        unlisted = unlisted
      )
    )
  }
  not_mirrored <- NULL
  download <- function(target) {
    mirrored <- !identical(target$file, not_mirrored)
    fetch_reference(target, output_path, timeout_limit, method, mirrored)
  }
  target <- resolve(unlisted = TRUE)
  if (isTRUE(target$unlisted) && !is_repeated(method)) {
    # These programs do not say that a file is not there, so the directory is
    # listed first, but not for a mirror
    from_mirror <- mirrored_reference(
      target$file,
      output_path,
      timeout_limit,
      method
    )
    if (!is.null(from_mirror)) {
      return(from_mirror)
    }
    not_mirrored <- target$file
    target <- resolve(unlisted = FALSE)
  }
  if (!isTRUE(target$unlisted)) {
    return(download(target))
  }
  path <- tryCatch(
    download(target),
    isoformic_download_reference_error = function(cnd) cnd
  )
  if (!rlang::is_condition(path)) {
    return(path)
  }
  if (isTRUE(path$status %in% c(404L, 410L))) {
    # The listing tells what there is instead
    return(download(resolve(unlisted = FALSE)))
  }
  cached <- if (!is.null(target$stand_in)) {
    cached_fallback(output_path, target$stand_in, target$url)
  }
  if (is.null(cached)) {
    rlang::cnd_signal(path)
  }
  cached$path
}

#' Download the FANTOM CAT Companion Tables
#'
#' Fetches, for one FANTOM CAT level, the ID mapping table (transcript to
#' CAGE cluster), the gene information table and the CAGE cluster BED file,
#' which [add_fantom_cat_tables()] joins into an annotation directory.
#'
#' @param level FANTOM CAT level: `"lv3_robust"` (default), `"lv1_raw"`,
#'   `"lv2_permissive"` or `"lv4_stringent"`.
#' @param tables Which tables to download: any of `"id_mapping"`,
#'   `"gene_info"` and `"cage_clusters"` (default all three).
#' @inheritParams download_reference
#'
#' @returns A named character vector of file paths (`id_mapping`,
#'   `gene_info`, `cage_clusters`).
#'
#' @examples
#' \dontrun{
#' tables <- download_fantom_cat_tables("lv3_robust")
#' tables
#' }
#'
#' @export
download_fantom_cat_tables <- function(
  level = c("lv3_robust", "lv4_stringent", "lv2_permissive", "lv1_raw"),
  tables = c("id_mapping", "gene_info", "cage_clusters"),
  output_path = ":cache:",
  timeout_limit = 3600,
  method = "auto"
) {
  level <- rlang::arg_match(level)
  tables <- rlang::arg_match(tables, multiple = TRUE)
  base <- fantom_cat_base_url(level)
  suffix <- c(
    id_mapping = ".info_table.ID_mapping.tsv.gz",
    gene_info = ".info_table.gene.tsv.gz",
    cage_clusters = ".CAGE_cluster.bed.gz"
  )
  files <- vapply(
    tables,
    function(t) {
      download_reference_url(
        url = paste0(base, "FANTOM_CAT.", level, suffix[[t]]),
        output_path = output_path,
        timeout_limit = timeout_limit,
        method = method
      )
    },
    character(1L)
  )
  names(files) <- tables
  files
}

fantom_cat_base_url <- function(level) {
  paste0(
    "https://fantom.gsc.riken.jp/5/suppl/Hon_et_al_2016/data/assembly/",
    level,
    "/"
  )
}

#' Resolve a FANTOM CAT GTF file
#' @keywords internal
#' @noRd
resolve_fantom_file <- function(
  version,
  file_type,
  cache_dir,
  unlisted = TRUE
) {
  level <- version %||% "lv3_robust"
  levels <- c("lv1_raw", "lv2_permissive", "lv3_robust", "lv4_stringent")
  if (!level %in% levels) {
    cli::cli_abort(
      message = c(
        x = "FANTOM CAT level {.val {level}} is not valid.",
        i = "Use one of {.val {levels}} as {.arg version}."
      ),
      class = "isoformic_download_reference_unsupported_version_error"
    )
  }
  if (!identical(file_type, "gtf")) {
    cli::cli_abort(
      message = c(
        x = "FANTOM CAT is distributed as GTF only; use {.code file_type = \"gtf\"}.",
        i = "Transcript sequences must be extracted from the hg19 genome with gffread."
      ),
      class = "isoformic_download_reference_file_not_found_error"
    )
  }
  dir_url <- fantom_cat_base_url(level)
  file <- paste0("FANTOM_CAT.", level, ".gtf.gz")
  target <- known_target(file, dir_url, cache_dir, unlisted)
  if (!is.null(target)) {
    return(target)
  }
  files <- list_remote_dir(dir_url)
  target <- unlisted_target(files, file, dir_url)
  if (!is.null(target)) {
    return(target)
  }
  if (!is_listing(files)) {
    abort_release_not_found(
      paste0("FANTOM CAT ", level),
      dir_url,
      listing = files
    )
  }
  pick_remote_file(
    files = files,
    pattern = literal_pattern(file),
    kind_pattern = kind_pattern("gtf"),
    what = paste0("FANTOM CAT ", level, " GTF"),
    dir_url = dir_url
  )
}

#' Download Any Reference File by URL
#'
#' Caches a file from an arbitrary URL in the same way as
#' [download_reference()] (no re-download when present, partial files
#' removed on failure). Useful for annotations without a provider layout,
#' such as the T2T consortium Liftoff files or CHESS releases.
#'
#' @param url URL of the file.
#' @param output_path Directory where the file is saved; `":cache:"` (the
#'   default) is the package cache.
#' @param file_name File name to use; defaults to the last part of the URL. A
#'   file with this name in `output_path` is taken to be the file of the URL,
#'   also without a connection. Give a name to a file that shares its own with
#'   another one, for example the annotation releases of one NCBI assembly.
#' @inheritParams download_reference
#'
#' @returns The full path to the file.
#'
#' @examples
#' \dontrun{
#' liftoff <- download_reference_url(paste0(
#'   "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/",
#'   "assemblies/annotation/chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz"
#' ))
#' annot <- prepare_isoformic_annotation(liftoff)
#' annot
#' }
#'
#' @export
download_reference_url <- function(
  url,
  output_path = ":cache:",
  file_name = NULL,
  timeout_limit = 3600,
  method = "auto"
) {
  check_string(url)
  if (!grepl("^(https?|ftp)://", url)) {
    cli::cli_abort(
      message = c(
        x = "{.arg url} must start with http://, https:// or ftp://."
      ),
      class = "isoformic_download_reference_error"
    )
  }
  if (identical(output_path, ":cache:")) {
    output_path <- get_isoformic_cache()
  }
  file_name <- file_name %||% fs::path_file(sub("[?#].*$", "", url))
  check_string(file_name)
  path <- local_reference(file_name, output_path)
  if (!is.null(path)) {
    cli::cli_inform(c(
      i = "{.path {path}} already exists and is taken to be the file of {.url {url}}."
    ))
    return(path)
  }
  fetch_reference(
    list(url = url, file = file_name),
    output_path,
    timeout_limit,
    method
  )
}

#' Download HPRC Per-Haplotype CAT Annotations
#'
#' Downloads the Human Pangenome Reference Consortium year-1 CAT/Liftoff
#' gene annotations of an assembled sample, one GFF3 per haplotype, lifted
#' from GENCODE v38 onto the sample's own assembly in CHM13 or GRCh38
#' coordinates. The files keep GENCODE identifiers in `source_gene` /
#' `source_transcript`, so [merge_annotations()] and [haplotype_summary()]
#' can compare haplotypes.
#'
#' @param sample HPRC sample ID, for example `"HG00438"` or `"HG002"`.
#' @param haplotype Haplotype numbers to download, `1`, `2` or `c(1, 2)`
#'   (default).
#' @param assembly Coordinate space of the CAT run: `"chm13"` (default) or
#'   `"hg38"`.
#' @inheritParams download_reference
#'
#' @returns A named character vector of file paths (names `hap1`, `hap2`),
#'   ready for [merge_annotations()].
#'
#' @examples
#' \dontrun{
#' files <- download_hprc_annotation("HG00438")
#' merged <- merge_annotations(files, annot_name = "HG00438_chm13")
#' merged
#' }
#'
#' @export
download_hprc_annotation <- function(
  sample,
  haplotype = c(1L, 2L),
  assembly = c("chm13", "hg38"),
  output_path = ":cache:",
  timeout_limit = 3600,
  method = "auto"
) {
  check_string(sample)
  assembly <- rlang::arg_match(assembly)
  haplotype <- as.integer(haplotype)
  if (!length(haplotype) || !all(haplotype %in% c(1L, 2L))) {
    cli::cli_abort(
      message = c(x = "{.arg haplotype} must be 1, 2 or c(1, 2)."),
      class = "isoformic_invalid_haplotypes"
    )
  }
  files <- vapply(
    haplotype,
    function(h) {
      download_reference_url(
        url = hprc_cat_url(sample, h, assembly),
        output_path = output_path,
        timeout_limit = timeout_limit,
        method = method
      )
    },
    character(1L)
  )
  names(files) <- paste0("hap", haplotype)
  files
}

hprc_cat_url <- function(sample, haplotype, assembly) {
  paste0(
    "https://s3-us-west-2.amazonaws.com/human-pangenomics/submissions/",
    "FC7E9302-5A35-4A4F-9D4A-B3E957118E36--Y1_CAT_ANNOTATION_GENCODE38/",
    sample,
    ".",
    haplotype,
    ".",
    assembly,
    ".gff3.gz"
  )
}

#' Validate the T2T-CHM13 shorthand (human only, version 2.0)
#' @keywords internal
#' @noRd
check_t2t_request <- function(version, organism) {
  if (!identical(organism, "human")) {
    cli::cli_abort(
      message = c(
        x = "T2T-CHM13 references are only available for {.val human}."
      ),
      class = "isoformic_download_reference_unsupported_version_error"
    )
  }
  if (!is.null(version) && !as.character(version) %in% c("2.0", "2", "v2.0")) {
    cli::cli_abort(
      message = c(
        x = "T2T-CHM13 version {.val {version}} is not supported.",
        i = paste0(
          "Only T2T-CHM13v2.0 ({.val GCF_009914755.1}) is available; ",
          "use {.code reference = \"ncbi\"} with another accession."
        )
      ),
      class = "isoformic_download_reference_unsupported_version_error"
    )
  }
  invisible(TRUE)
}

# Resolution of remote files --------------------------------------------------

gencode_base_url <- function(organism) {
  switch(
    organism,
    human = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/",
    mouse = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/"
  )
}

#' Normalise a GENCODE version string (`50`, `"50"`, `"M39"`, `"39"`)
#' @keywords internal
#' @noRd
normalize_gencode_version <- function(version, organism) {
  if (is.null(version)) {
    version <- if (identical(organism, "mouse")) "M39" else "50"
  }
  version <- toupper(trimws(as.character(version)))
  version <- sub("^(RELEASE_|V)", "", version)
  if (!grepl("^M?[0-9]+$", version)) {
    cli::cli_abort(
      message = c(
        x = "{.arg version} must be a GENCODE release number such as {.val 50} or {.val M39}.",
        i = "Received: {.val {version}}."
      ),
      class = "isoformic_download_reference_unsupported_version_error"
    )
  }
  if (identical(organism, "mouse") && !startsWith(version, "M")) {
    version <- paste0("M", version)
  }
  if (identical(organism, "human") && startsWith(version, "M")) {
    cli::cli_abort(
      message = c(
        x = "Version {.val {version}} looks like a mouse release but {.arg organism} is {.val human}.",
        i = "Use {.code organism = \"mouse\"} for GENCODE M releases."
      ),
      class = "isoformic_download_reference_unsupported_version_error"
    )
  }
  version
}

#' Abort because a remote directory could not be listed
#'
#' `listing` is what `list_remote_dir()` returned: when the server could
#' not be reached, the error says so, because nothing is known about the
#' release.
#' @param plain Path of a cached annotation that is the right one when the
#'   species has no patches, which only the listing tells.
#' @keywords internal
#' @noRd
abort_release_not_found <- function(
  what,
  url,
  releases = character(),
  listing = NULL,
  plain = NULL
) {
  reason <- attr(listing, "failure", exact = TRUE)
  hint <- if (!is.null(plain)) {
    "For a species without patches, {.code region = \"primary\"} uses {.path {plain}}."
  }
  if (is_unknown_host(reason)) {
    abort_no_connection(url, reason, hint = hint)
  }
  if (!is.null(reason)) {
    cli::cli_abort(
      message = c(
        x = "Could not list {.url {url}} to look for {what}.",
        i = "Reason: {reason}",
        i = "The server may be busy or down: try again later.",
        i = hint
      ),
      class = c(
        "isoformic_download_reference_connection_error",
        "isoformic_download_reference_error"
      )
    )
  }
  cli::cli_abort(
    message = c(
      x = "{what} was not found at {.url {url}}.",
      i = if (length(releases)) {
        "Latest available releases: {.val {utils::tail(releases, 5)}}."
      } else {
        "Check the name/version."
      }
    ),
    class = "isoformic_download_reference_release_not_found_error"
  )
}

#' @keywords internal
#' @noRd
release_label <- function(version) {
  if (is.null(version)) "current release" else paste("release", version)
}

#' Pick the file matching `pattern` in a listing or abort with the candidates
#' @keywords internal
#' @noRd
pick_remote_file <- function(files, pattern, kind_pattern, what, dir_url) {
  matches <- grep(pattern, files, value = TRUE)
  if (!length(matches)) {
    candidates <- grep(kind_pattern, files, value = TRUE)
    cli::cli_abort(
      message = c(
        x = "No file for {what} found in {.url {dir_url}}.",
        i = "Expected a file matching {.code {pattern}}.",
        i = if (length(candidates)) {
          "Files of that kind in the directory: {.val {candidates}}."
        } else {
          "The directory has no file of that kind."
        }
      ),
      class = "isoformic_download_reference_file_not_found_error"
    )
  }
  file <- matches[[1L]]
  list(url = paste0(dir_url, file), file = file)
}

kind_pattern <- function(file_type) {
  switch(
    file_type,
    gff = "\\.gff3?\\.gz$",
    gtf = "\\.gtf\\.gz$",
    fasta = "(transcripts|cdna|rna)[^/]*\\.(fa|fna)\\.gz$",
    ncrna_fasta = "ncrna[^/]*\\.fa\\.gz$",
    genome_fasta = "(genome|dna|genomic)[^/]*\\.(fa|fna)\\.gz$",
    polya = "polyAs\\.gff3\\.gz$"
  )
}

#' Find the GENCODE file for a release
#'
#' Annotation, transcript and poly(A) file names are determined by the
#' release, so a file already in `cache_dir` is used without listing the
#' release directory, and a file that is not there is downloaded also when
#' the directory cannot be listed. Genome file names carry the assembly patch,
#' so they are found by listing, with the one cached genome of the release's
#' assembly as fallback when the listing fails (unless the listing of all
#' releases works and does not include the release).
#'
#' @keywords internal
#' @noRd
resolve_gencode_file <- function(
  version,
  organism,
  file_type,
  region,
  cache_dir,
  unlisted = TRUE
) {
  version <- normalize_gencode_version(version, organism)
  if (identical(file_type, "ncrna_fasta")) {
    cli::cli_abort(
      message = c(
        x = "GENCODE has no separate ncRNA FASTA; {.val fasta} contains all transcripts.",
        i = "Use {.code file_type = \"fasta\"}."
      ),
      class = "isoformic_download_reference_file_not_found_error"
    )
  }
  base_url <- gencode_base_url(organism)
  release_url <- paste0(base_url, "release_", version, "/")
  known <- gencode_file_name(version, file_type, region, organism)
  target <- known_target(known, release_url, cache_dir, unlisted)
  # One with another patch can stand in when the server cannot be reached
  genome_pattern <- if (identical(file_type, "genome_fasta")) {
    gencode_file_pattern(
      version,
      file_type,
      region,
      assembly_re = gencode_assembly(version, organism)
    )
  }
  if (!is.null(target)) {
    target$stand_in <- genome_pattern
    return(target)
  }
  files <- list_remote_dir(release_url)
  target <- unlisted_target(files, known, release_url)
  if (!is.null(target)) {
    return(target)
  }
  if (!is_listing(files)) {
    # The releases are for the error of a missing one and for the check of a
    # cached genome: a server that did not answer is asked only once for them
    available <- if (is.null(files)) {
      list_remote_dir(base_url)
    } else if (
      identical(file_type, "genome_fasta") &&
        !is_timeout(attr(files, "failure", exact = TRUE))
    ) {
      list_remote_dir(base_url, max_seconds = 1)
    }
    releases <- sort_releases(grep(
      "^release_",
      available %||% character(),
      value = TRUE
    ))
    # A cached genome stands in only when the release may exist: when the
    # base directory was listed, the release must be in it
    release_listed <- !is_listing(available) ||
      paste0("release_", version) %in% available
    if (!is.null(genome_pattern) && release_listed) {
      cached <- cached_fallback(cache_dir, genome_pattern, release_url)
      if (!is.null(cached)) {
        return(cached)
      }
    }
    abort_release_not_found(
      paste0("GENCODE release ", version, " for ", organism),
      release_url,
      releases,
      listing = files
    )
  }
  pick_remote_file(
    files = files,
    pattern = gencode_file_pattern(version, file_type, region),
    kind_pattern = kind_pattern(file_type),
    what = paste0("GENCODE ", version, " ", file_type, " (", region, ")"),
    dir_url = release_url
  )
}

#' Genome assembly of a GENCODE release (without its patch)
#'
#' Human releases up to 19 are on GRCh37 and later ones on GRCh38; mouse
#' releases up to M25 are on GRCm38 and later ones on GRCm39.
#'
#' @keywords internal
#' @noRd
gencode_assembly <- function(version, organism) {
  number <- as.integer(sub("^M", "", version))
  if (identical(organism, "mouse")) {
    if (number <= 25L) "GRCm38" else "GRCm39"
  } else {
    if (number <= 19L) "GRCh37" else "GRCh38"
  }
}

#' Expected GENCODE file name, or `NULL` when the name is not determined
#'
#' `NULL` for the genome of a release whose patch is not known: its name has the
#' assembly with the patch (`GRCh38.p14`).
#'
#' @keywords internal
#' @noRd
gencode_file_name <- function(version, file_type, region, organism) {
  annot_prefix <- switch(
    region,
    all = "chr_patch_hapl_scaff.",
    chr = "",
    primary = "primary_assembly."
  )
  switch(
    file_type,
    gff = paste0("gencode.v", version, ".", annot_prefix, "annotation.gff3.gz"),
    gtf = paste0("gencode.v", version, ".", annot_prefix, "annotation.gtf.gz"),
    fasta = paste0("gencode.v", version, ".transcripts.fa.gz"),
    polya = paste0("gencode.v", version, ".polyAs.gff3.gz"),
    genome_fasta = gencode_genome_name(version, region, organism)
  )
}

#' Name of the genome FASTA of a GENCODE release
#'
#' As on the server for the releases up to 50 and M39. The name does not have
#' the release, so a cached file says nothing about one that may not exist.
#' @returns `NULL` for the other releases, and for those without this file.
#' @keywords internal
#' @noRd
gencode_genome_name <- function(version, region, organism) {
  is_mouse <- identical(organism, "mouse")
  number <- as.integer(sub("^M", "", version))
  if (number > if (is_mouse) 39L else 50L) {
    return(NULL)
  }
  assembly <- gencode_assembly(version, organism)
  if (identical(region, "primary")) {
    if (number < if (is_mouse) 5L else 22L) {
      return(NULL)
    }
    return(paste0(assembly, ".primary_assembly.genome.fa.gz"))
  }
  # The first release with each patch
  first <- if (is_mouse) {
    c(.p2 = 2L, .p3 = 3L, .p4 = 6L, .p5 = 12L, .p6 = 17L, 26L)
  } else {
    c(
      .p13 = 19L,
      20L,
      .p2 = 22L,
      .p3 = 23L,
      .p5 = 24L,
      .p7 = 25L,
      .p10 = 26L,
      .p12 = 28L,
      .p13 = 32L,
      .p14 = 44L
    )
  }
  at <- findInterval(number, first)
  if (at == 0L) {
    return(NULL)
  }
  paste0(assembly, names(first)[[at]], ".genome.fa.gz")
}

#' Regular expression of the expected GENCODE file name
#'
#' `assembly_re` restricts the assembly part of genome FASTA names (for
#' example `"GRCh38"`), used to pick a cached genome of one assembly.
#'
#' @keywords internal
#' @noRd
gencode_file_pattern <- function(
  version,
  file_type,
  region,
  assembly_re = "[A-Za-z0-9]+"
) {
  if (identical(file_type, "genome_fasta")) {
    if (identical(region, "primary")) {
      return(paste0(
        "^",
        assembly_re,
        "\\.primary_assembly\\.genome\\.fa\\.gz$"
      ))
    }
    return(paste0("^", assembly_re, "(\\.p[0-9]+)?\\.genome\\.fa\\.gz$"))
  }
  # The names of these files do not depend on the organism
  literal_pattern(gencode_file_name(version, file_type, region, "human"))
}

#' Anchored regular expression matching one literal file name
#'
#' Reference file names contain no regular expression metacharacters other
#' than dots.
#'
#' @keywords internal
#' @noRd
literal_pattern <- function(file) {
  paste0("^", gsub(".", "\\.", file, fixed = TRUE), "$")
}

#' Sort GENCODE release directory names by release number
#'
#' Legacy names such as `release_3d` carry a letter suffix; those sort by
#' number first and suffix second.
#'
#' @keywords internal
#' @noRd
sort_releases <- function(x) {
  x <- grep("^release_M?[0-9]+[a-z]?$", x, value = TRUE)
  num <- as.numeric(sub("^release_M?([0-9]+)[a-z]?$", "\\1", x))
  suffix <- sub("^release_M?[0-9]+", "", x)
  x[order(num, suffix)]
}

#' URL of the Ensembl directory that holds a file type of a species
#'
#' `species` is lower case; `version = NULL` is the current release.
#' @keywords internal
#' @noRd
ensembl_dir_url <- function(version, species, division, file_type) {
  kind_dir <- switch(
    file_type,
    gff = "gff3",
    gtf = "gtf",
    fasta = "fasta",
    ncrna_fasta = "fasta",
    genome_fasta = "fasta"
  )
  sub_dir <- switch(
    file_type,
    fasta = "cdna/",
    ncrna_fasta = "ncrna/",
    genome_fasta = "dna/",
    ""
  )
  if (identical(division, "vertebrates")) {
    base <- "https://ftp.ensembl.org/pub/"
    current <- paste0("current_", kind_dir, "/")
  } else {
    base <- paste0("https://ftp.ebi.ac.uk/ensemblgenomes/pub/", division, "/")
    current <- paste0("current/", kind_dir, "/")
  }
  release_dir <- if (is.null(version)) {
    current
  } else {
    paste0("release-", as.character(version), "/", kind_dir, "/")
  }
  paste0(base, release_dir, species, "/", sub_dir)
}

#' Find an Ensembl file (any division, species and release)
#'
#' The file names have the name of the assembly, which is known for the
#' releases of human and mouse (`ensembl_file_name()`). The files of other
#' species, and those of the current release, are found by listing. The files
#' of a release do not change, so a cached annotation of an explicit release is
#' used without asking: for `region = "all"` only the `chr_patch_hapl_scaff`
#' one, because without the listing a plain one cannot be told apart from the
#' `region = "primary"` file of a species with patches. A cached FASTA stands in
#' only when the listing fails: its name can have a number of the assembly
#' where the release is (`BDGP6.46`, saved by an earlier version).
#'
#' The FASTA files have the same name in every recent release, so the release
#' is added to the name they are saved with. That of the current release comes
#' from its annotation (`ensembl_current_release()`).
#'
#' @keywords internal
#' @noRd
resolve_ensembl_file <- function(
  version,
  species,
  division,
  file_type,
  region,
  cache_dir,
  unlisted = TRUE
) {
  check_string(species)
  species <- tolower(species)
  is_fasta <- !file_type %in% c("gff", "gtf")
  if (is_fasta && is.null(version)) {
    version <- ensembl_current_release(species, division)
  }
  dir_url <- ensembl_dir_url(version, species, division, file_type)
  known <- if (!is.null(version) && identical(division, "vertebrates")) {
    ensembl_file_name(version, species, file_type, region)
  }
  saved <- if (is_fasta) ensembl_saved_name(known, version) else known
  target <- known_target(known, dir_url, cache_dir, unlisted, saved = saved)
  if (!is.null(target)) {
    return(target)
  }
  is_all <- identical(region, "all")
  cached <- function(region, ...) {
    cached_ensembl_file(
      cache_dir,
      dir_url,
      species,
      version,
      file_type,
      region,
      ...
    )
  }
  found <- if (!is_fasta) cached(region, patches = is_all)
  if (!is.null(found)) {
    return(found)
  }
  files <- list_remote_dir(dir_url)
  target <- unlisted_target(files, known, dir_url, saved = saved)
  if (!is.null(target)) {
    return(target)
  }
  if (!is_listing(files)) {
    found <- if (is_fasta) cached(region, failed = TRUE)
    if (!is.null(found)) {
      return(found)
    }
    plain <- if (is_all && !is_fasta) cached("primary")
    abort_release_not_found(
      paste("Ensembl", division, release_label(version), "for", species),
      dir_url,
      listing = files,
      plain = plain$path
    )
  }
  res <- pick_ensembl_file(files, species, file_type, region, dir_url)
  if (is_fasta) {
    res$file <- ensembl_saved_name(res$file, version)
  }
  res
}

#' Cached file of an Ensembl species and release
#' @param patches,failed See `ensembl_file_pattern()` and `cached_fallback()`.
#' @returns A target, or `NULL` when there is none, or more than one.
#' @keywords internal
#' @noRd
cached_ensembl_file <- function(
  cache_dir,
  dir_url,
  species,
  version,
  file_type,
  region,
  patches = FALSE,
  failed = FALSE
) {
  if (is.null(version)) {
    return(NULL)
  }
  species_file <- paste0(
    toupper(substr(species, 1L, 1L)),
    substr(species, 2L, nchar(species))
  )
  pattern <- ensembl_file_pattern(
    file_type,
    region,
    species_re = paste0("^", species_file, "\\.[^/]+?"),
    release_re = as.character(version),
    patches = patches,
    saved = TRUE
  )
  cached_fallback(cache_dir, pattern, dir_url, failed = failed)
}

#' Pick an Ensembl file from the listing of its directory
#' @keywords internal
#' @noRd
pick_ensembl_file <- function(files, species, file_type, region, dir_url) {
  pattern <- ensembl_file_pattern(file_type, region)
  files <- files[
    !grepl(
      "\\.chromosome\\.|\\.abinitio\\.|\\.primary_assembly\\.gff|\\.dna_(rm|sm)\\.",
      files
    )
  ]
  # Prefer the full chr_patch_hapl_scaff file for `region = "all"` when present
  if (identical(region, "all") && file_type %in% c("gff", "gtf")) {
    full <- grep(pattern, files, value = TRUE)
    full <- grep("chr_patch_hapl_scaff", full, value = TRUE, fixed = TRUE)
    if (length(full)) {
      return(list(url = paste0(dir_url, full[[1L]]), file = full[[1L]]))
    }
  }
  pick_remote_file(
    files = files,
    pattern = pattern,
    kind_pattern = kind_pattern(file_type),
    what = paste0("Ensembl ", species, " ", file_type, " (", region, ")"),
    dir_url = dir_url
  )
}

#' Name that an Ensembl FASTA file is saved with: with its release
#'
#' Up to release 75 the files have it already (31 in the other divisions).
#' @keywords internal
#' @noRd
ensembl_saved_name <- function(file, version) {
  named <- paste0("\\.", version, "\\.(cdna|ncrna|dna)\\.")
  if (is.null(file) || grepl(named, file)) {
    return(file)
  }
  sub("\\.(cdna|ncrna|dna)\\.", paste0(".", version, ".\\1."), file)
}

#' Name of an Ensembl file of human or mouse
#'
#' As on the server for the releases since 85. Some earlier ones have fewer
#' files: when the file is not there, the directory is listed.
#' @returns `NULL` for the other species.
#' @keywords internal
#' @noRd
ensembl_file_name <- function(version, species, file_type, region) {
  version <- suppressWarnings(as.integer(version))
  if (is.na(version)) {
    return(NULL)
  }
  genome <- switch(
    species,
    homo_sapiens = paste0(
      "Homo_sapiens.",
      if (version >= 76L) "GRCh38" else "GRCh37"
    ),
    mus_musculus = paste0(
      "Mus_musculus.",
      if (version >= 103L) "GRCm39" else "GRCm38"
    )
  )
  if (is.null(genome)) {
    return(NULL)
  }
  parts <- switch(
    region,
    # The mouse assembly in use has no patches
    all = if (endsWith(genome, "GRCm39")) "" else ".chr_patch_hapl_scaff",
    chr = ".chr",
    primary = ""
  )
  release <- if (version <= 75L) paste0(".", version) else ""
  switch(
    file_type,
    gff = paste0(genome, ".", version, parts, ".gff3.gz"),
    gtf = paste0(genome, ".", version, parts, ".gtf.gz"),
    fasta = paste0(genome, release, ".cdna.all.fa.gz"),
    ncrna_fasta = paste0(genome, release, ".ncrna.fa.gz"),
    genome_fasta = paste0(
      genome,
      release,
      ".dna.",
      if (identical(region, "primary")) "primary_assembly" else "toplevel",
      ".fa.gz"
    )
  )
}

#' Number of the current Ensembl release
#'
#' Read from the name of the annotation of a species, because the directories
#' of the current release do not say which one it is.
#' @keywords internal
#' @noRd
ensembl_current_release <- function(species, division) {
  dir_url <- ensembl_dir_url(NULL, species, division, "gff")
  files <- list_remote_dir(dir_url)
  what <- paste0("the current Ensembl ", division, " release of ", species)
  if (!is_listing(files)) {
    abort_release_not_found(what, dir_url, listing = files)
  }
  # The file of the whole genome has the shortest name: those of its parts
  # (`.116.chromosome.1.gff3.gz`) have more after the release
  annotation <- pick_remote_file(
    files = files[order(nchar(files))],
    pattern = ensembl_file_pattern("gff", "primary"),
    kind_pattern = kind_pattern("gff"),
    what = what,
    dir_url = dir_url
  )
  sub("^.*\\.([0-9]+)\\.gff3\\.gz$", "\\1", annotation$file)
}

#' File name pattern of an Ensembl file type and region
#'
#' `species_re` and `release_re` default to any species and any release; a
#' cached fallback restricts them to the requested ones. With `patches =
#' TRUE` the `region = "all"` annotation must be a `chr_patch_hapl_scaff`
#' file. `saved = TRUE` gives the pattern of the saved FASTA files, which have
#' the release in the name; the annotations have it on the server too.
#'
#' @keywords internal
#' @noRd
ensembl_file_pattern <- function(
  file_type,
  region,
  species_re = "^[A-Z][a-z0-9_]+\\.[^/]+?",
  release_re = "[0-9]+",
  patches = FALSE,
  saved = FALSE
) {
  patch_re <- if (patches) {
    "\\.chr_patch_hapl_scaff"
  } else {
    "(\\.chr_patch_hapl_scaff)?"
  }
  fasta_re <- if (saved) paste0(species_re, "\\.", release_re) else species_re
  switch(
    file_type,
    gff = switch(
      region,
      all = paste0(
        species_re,
        "\\.",
        release_re,
        patch_re,
        "\\.gff3\\.gz$"
      ),
      chr = paste0(species_re, "\\.", release_re, "\\.chr\\.gff3\\.gz$"),
      primary = paste0(species_re, "\\.", release_re, "\\.gff3\\.gz$")
    ),
    gtf = switch(
      region,
      all = paste0(
        species_re,
        "\\.",
        release_re,
        patch_re,
        "\\.gtf\\.gz$"
      ),
      chr = paste0(species_re, "\\.", release_re, "\\.chr\\.gtf\\.gz$"),
      primary = paste0(species_re, "\\.", release_re, "\\.gtf\\.gz$")
    ),
    fasta = paste0(fasta_re, "\\.cdna\\.all\\.fa\\.gz$"),
    ncrna_fasta = paste0(fasta_re, "\\.ncrna\\.fa\\.gz$"),
    genome_fasta = if (identical(region, "primary")) {
      paste0(fasta_re, "\\.dna\\.primary_assembly\\.fa\\.gz$")
    } else {
      paste0(fasta_re, "\\.dna\\.toplevel\\.fa\\.gz$")
    }
  )
}

#' Find a file of an NCBI assembly by accession
#'
#' File names carry the assembly name, which the accession does not give. It is
#' known for the assemblies of human and mouse (`ncbi_assembly_name()`), and
#' found by listing for the others. The assembly of an accession never changes,
#' so a cached file of that accession is used without asking.
#'
#' @keywords internal
#' @noRd
resolve_ncbi_file <- function(
  accession,
  file_type,
  cache_dir,
  unlisted = TRUE
) {
  check_string(accession)
  accession <- toupper(trimws(accession))
  if (!grepl("^GC[AF]_[0-9]{9}\\.[0-9]+$", accession)) {
    cli::cli_abort(
      message = c(
        x = "{.arg accession} must be an NCBI assembly accession such as {.val GCF_009914755.1}."
      ),
      class = "isoformic_download_reference_unsupported_version_error"
    )
  }
  if (identical(file_type, "ncrna_fasta")) {
    cli::cli_abort(
      message = c(
        x = "NCBI assemblies have no separate ncRNA FASTA; {.val fasta} ({.file _rna.fna.gz}) contains all transcripts."
      ),
      class = "isoformic_download_reference_file_not_found_error"
    )
  }
  digits <- sub("^GC[AF]_([0-9]{9})\\..*$", "\\1", accession)
  prefix <- sub("_.*$", "", accession)
  parent_url <- paste0(
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/",
    prefix,
    "/",
    substr(digits, 1, 3),
    "/",
    substr(digits, 4, 6),
    "/",
    substr(digits, 7, 9),
    "/"
  )
  suffix <- switch(
    file_type,
    gff = "_genomic\\.gff\\.gz$",
    gtf = "_genomic\\.gtf\\.gz$",
    fasta = "_rna\\.fna\\.gz$",
    genome_fasta = "_genomic\\.fna\\.gz$"
  )
  known_dir <- ncbi_assembly_name(accession)
  known_url <- paste0(parent_url, known_dir, "/")
  known <- if (!is.null(known_dir)) {
    paste0(
      known_dir,
      gsub("\\.", ".", sub("$", "", suffix, fixed = TRUE), fixed = TRUE)
    )
  }
  target <- known_target(known, known_url, cache_dir, unlisted)
  if (!is.null(target)) {
    return(target)
  }
  cached <- cached_fallback(
    cache_dir,
    paste0(
      "^",
      gsub(".", "\\.", accession, fixed = TRUE),
      "_(?:(?!_(cds|rna)_from_genomic).)+",
      suffix
    ),
    parent_url,
    failed = FALSE
  )
  if (!is.null(cached)) {
    # The directory has the name of the file without its suffix
    cached_dir <- sub(suffix, "", cached$file)
    cached$url <- paste0(parent_url, cached_dir, "/", cached$file)
    return(cached)
  }
  dirs <- list_remote_dir(parent_url)
  target <- unlisted_target(dirs, known, known_url)
  if (!is.null(target)) {
    return(target)
  }
  assembly_dir <- grep(
    paste0("^", gsub(".", "\\.", accession, fixed = TRUE), "_"),
    dirs %||% character(),
    value = TRUE
  )
  if (!length(assembly_dir)) {
    abort_release_not_found(
      paste0("NCBI assembly ", accession),
      parent_url,
      grep("^GC", dirs %||% character(), value = TRUE),
      listing = dirs
    )
  }
  assembly_dir <- assembly_dir[[1L]]
  dir_url <- paste0(parent_url, assembly_dir, "/")
  files <- list_remote_dir(dir_url)
  if (!is_listing(files)) {
    abort_release_not_found(
      paste0("NCBI assembly ", accession),
      dir_url,
      listing = files
    )
  }
  pick_remote_file(
    files = files,
    pattern = paste0("^", gsub(".", "\\.", assembly_dir, fixed = TRUE), suffix),
    kind_pattern = kind_pattern(file_type),
    what = paste0("NCBI ", accession, " ", file_type),
    dir_url = dir_url
  )
}

#' Directory of an NCBI assembly: its accession and name
#' @returns `NULL` when the name is not known.
#' @keywords internal
#' @noRd
ncbi_assembly_name <- function(accession) {
  name <- switch(
    accession,
    GCF_009914755.1 = ,
    GCA_009914755.4 = "T2T-CHM13v2.0",
    GCF_000001405.40 = ,
    GCA_000001405.29 = "GRCh38.p14",
    GCF_000001405.39 = "GRCh38.p13",
    GCF_000001635.27 = ,
    GCA_000001635.9 = "GRCm39",
    GCF_000001635.26 = "GRCm38.p6"
  )
  if (!is.null(name)) paste0(accession, "_", name)
}

#' Find a MANE release file
#'
#' With an explicit `version` the file name is determined, so a cached file
#' is used without listing; the current release is always listed.
#'
#' @keywords internal
#' @noRd
resolve_mane_file <- function(
  version,
  mane_source,
  file_type,
  cache_dir,
  unlisted = TRUE
) {
  if (identical(file_type, "genome_fasta")) {
    cli::cli_abort(
      message = c(
        x = "MANE does not distribute genome sequences.",
        i = "Use {.code reference = \"gencode\"} or {.code reference = \"ncbi\"} for the GRCh38 genome."
      ),
      class = "isoformic_download_reference_file_not_found_error"
    )
  }
  if (identical(file_type, "ncrna_fasta")) {
    cli::cli_abort(
      message = c(
        x = "MANE only covers protein-coding transcripts; use {.code file_type = \"fasta\"}."
      ),
      class = "isoformic_download_reference_file_not_found_error"
    )
  }
  base <- "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/"
  release_dir <- if (is.null(version)) {
    "current/"
  } else {
    paste0("release_", sub("^v", "", as.character(version)), "/")
  }
  dir_url <- paste0(base, release_dir)
  known <- if (!is.null(version)) {
    paste0(
      "MANE.GRCh38.v",
      sub("^v", "", as.character(version)),
      ".",
      mane_source,
      switch(
        file_type,
        gff = "_genomic.gff.gz",
        gtf = "_genomic.gtf.gz",
        fasta = "_rna.fna.gz"
      )
    )
  }
  target <- known_target(known, dir_url, cache_dir, unlisted)
  if (!is.null(target)) {
    return(target)
  }
  files <- list_remote_dir(dir_url)
  target <- unlisted_target(files, known, dir_url)
  if (!is.null(target)) {
    return(target)
  }
  if (!is_listing(files)) {
    available <- if (is.null(files)) list_remote_dir(base)
    releases <- grep("^release_", available %||% character(), value = TRUE)
    abort_release_not_found(
      paste("MANE", release_label(version)),
      dir_url,
      releases,
      listing = files
    )
  }
  suffix <- switch(
    file_type,
    gff = "_genomic\\.gff\\.gz$",
    gtf = "_genomic\\.gtf\\.gz$",
    fasta = "_rna\\.fna\\.gz$"
  )
  pick_remote_file(
    files = files,
    pattern = paste0("^MANE\\.GRCh38\\.v[0-9.]+\\.", mane_source, suffix),
    kind_pattern = kind_pattern(file_type),
    what = paste0("MANE ", mane_source, " ", file_type),
    dir_url = dir_url
  )
}

# Network helpers -------------------------------------------------------------

#' Did a request fail because the name of the server was not found?
#'
#' Without a connection no name is. This is how the request itself tells: a
#' check of the connection would depend on other servers.
#' @keywords internal
#' @noRd
is_unknown_host <- function(reason) {
  isTRUE(grepl("resolve (host|proxy)", reason))
}

#' Abort because the name of a server was not found
#' @keywords internal
#' @noRd
abort_no_connection <- function(
  url,
  reason,
  hint = NULL,
  call = rlang::caller_env()
) {
  cli::cli_abort(
    message = c(
      x = "No internet connection available: the server of {.url {url}} was not found.",
      i = "Reason: {reason}",
      i = "If other servers are found, check the name in the URL.",
      i = hint
    ),
    class = c(
      "isoformic_download_reference_no_internet_error",
      "isoformic_download_reference_error"
    ),
    call = call
  )
}

#' Seconds to wait before each new attempt of a failed request
#'
#' A busy public server refuses every connection for some time. On 2026-12-31
#' EBI refused 37% of 169 connections in nine minutes, for up to 47 seconds
#' in a row: attempts over 15 seconds would have failed 13% of the time, over
#' one minute 3%, and over two minutes 0.3%. The tests set the waits to zero.
#' @keywords internal
#' @noRd
the_network <- new.env(parent = emptyenv())
the_network$waits <- c(1, 2, 4, 8, 15, 30, 60)
# Seconds after which a listing and a server that does not answer are given up
the_network$no_answer <- 60
# The same when there is another mirror. After this time there are also no new
# attempts when a proxy refuses the request
the_network$hurry <- 15
# And when the name of the server is not found, as without a connection
the_network$unknown_host <- 3
# An attempt that takes this long to fail was not refused, it got no answer
the_network$slow <- 5
# Time of a connection that the next one can go on from. While bytes arrive,
# `utils::download.file()` ignores Ctrl-C until its end
the_network$part_time <- 30
# Bytes that are asked for again when it does, to see that they are the same
the_network$overlap <- 4096
# Time of a request for the headers, which cannot be interrupted
the_network$headers <- 5

#' URLs of a file on one server, in the order in which they are asked
#'
#' EBI refuses connections over https for some time while the same server
#' answers over http: 38 of 126 were refused on 2027-01-01, and none of the
#' 126 over http at the same moments. Only the connection differs, the files are
#' the same.
#' @keywords internal
#' @noRd
server_urls <- function(url) {
  if (startsWith(url, "https://ftp.ebi.ac.uk/")) {
    url <- c(url, sub("^https", "http", url))
  }
  url
}

#' Seconds in which a server has to answer
#'
#' Less when there is another URL of the server to ask next.
#' @keywords internal
#' @noRd
answer_time <- function(url) {
  if (length(server_urls(url)) > 1L) {
    the_network$hurry
  } else {
    the_network$no_answer
  }
}

#' HTTP error status named by the messages of a failed request, or `NA`
#'
#' R reports it as `HTTP status was '404 Not Found'`, translated in other
#' languages, so only the quoted number is matched. The URL is removed
#' first, and a port (`host:443`) or a number after a space (a time in
#' seconds) is not a status.
#' @keywords internal
#' @noRd
http_error_status <- function(messages, url) {
  text <- gsub(url, "", paste(messages, collapse = " "), fixed = TRUE)
  match <- regmatches(text, regexpr("[^0-9A-Za-z :][45][0-9]{2} ", text))
  if (!length(match)) {
    return(NA_integer_)
  }
  as.integer(gsub("[^0-9]", "", match))
}

#' Can a failed request work when it is sent again?
#'
#' True for a failed connection (no `status`) and for the answers of a busy
#' server: HTTP 5xx, 408, 425 and 429, or FTP 4xx (FTP uses 5xx for a file
#' that does not exist). Not for a file that cannot be written, for a
#' certificate that is not accepted, for a proxy that wants a password, for an
#' address that is not one, nor for a web page instead of a file.
#' @keywords internal
#' @noRd
is_transient_failure <- function(status, url, reason = "") {
  if (!grepl("^(https?|ftp)://", url)) {
    return(FALSE)
  }
  if (is.na(status)) {
    # The texts of libcurl are not translated
    lasting <- c(
      "certificate",
      "SSL CA cert",
      "CONNECT tunnel failed, response 4",
      # The same of libcurl before 8
      "HTTP code 4[0-9]{2} from proxy after CONNECT",
      "bad/illegal format|Malformed input",
      "not a gzip file",
      "is damaged"
    )
    # Except those of the certificate checks of Windows: 60 is for a server
    # that is not trusted, 77 for the file of the trusted ones
    return(
      !grepl(paste(lasting, collapse = "|"), reason) &&
        !is_disk_error(reason) &&
        !curl_error_code(reason) %in% c(51L, 60L, 77L)
    )
  }
  if (startsWith(url, "ftp://")) {
    return(status < 500L)
  }
  status >= 500L || status %in% c(408L, 425L, 429L)
}

#' Could what came not be written?
#' @keywords internal
#' @noRd
is_disk_error <- function(reason) {
  grepl("[Ww]riting (output|received data)", reason)
}

#' Number of the error of libcurl in a message of [curlGetHeaders()], or `NA`
#' @keywords internal
#' @noRd
curl_error_code <- function(reason) {
  # `libcurl error code 60:\n\t...`, with other words in other languages
  number <- regexpr("[0-9]+(?= ?:?\n\t)", reason, perl = TRUE)
  found <- regmatches(reason, number)
  if (length(found)) as.integer(found) else NA_integer_
}

#' Run a request, again after a wait when it fails for a passing reason
#'
#' A time limit of the caller (`setTimeLimit()`) is not a failure of the
#' request: its error goes on to the caller. R has switched that limit off by
#' then, so a new attempt would have none.
#'
#' @param request Function of a URL that sends the request and signals an error
#'   when it fails.
#' @param url Where to send it. When the server has another URL for the same
#'   (see `server_urls()`), both are asked before each wait.
#' @param max_seconds The request is not sent again after this time, or
#'   earlier (see `request_limit()`). A server that does not answer is given up
#'   after one minute of silence.
#' @param retry `FALSE` to ask only once.
#' @param received Function that gives the bytes received so far. The attempts
#'   are counted again when one of them got more: a server that cuts a long
#'   transfer now and then is not one that fails.
#' @param patience As `max_seconds`, until something was received.
#' @returns A list with the `value` of `request()`, or with the `reason`
#'   (text), the HTTP or FTP `status`, whether the failure is `transient`,
#'   the number of `tries` and the condition (`cnd`) of the last failure.
#' @keywords internal
#' @noRd
send_request <- function(
  request,
  url,
  max_seconds,
  retry = TRUE,
  received = function() 0,
  patience = Inf
) {
  urls <- if (retry) server_urls(url) else url
  n <- length(urls)
  waits <- if (retry) the_network$waits else numeric()
  attempts <- n * (length(waits) + 1L)
  started <- Sys.time()
  silent_since <- NULL
  reached <- FALSE
  most <- received()
  tries <- i <- 0L
  repeat {
    i <- i + 1L
    tries <- tries + 1L
    sent <- Sys.time()
    asked <- urls[[(i - 1L) %% n + 1L]]
    res <- send_once(request, asked)
    if (is.null(res$cnd)) {
      return(res)
    }
    res$tries <- tries
    goes_on <- received() > most
    if (goes_on) {
      most <- received()
      i <- (i - 1L) %% n + 1L
    }
    # Counted from the first of the attempts without an answer, not from the
    # start: the server can have sent data for an hour before
    silent <- !goes_on && got_no_answer(res$reason, seconds_since(sent))
    silent_since <- if (silent) silent_since %||% sent
    reached <- reached || !is_unknown_host(res$reason)
    limit <- request_limit(res$reason, reached, max_seconds)
    limit <- min(limit, if (most > 0) Inf else patience)
    left <- limit - seconds_since(started)
    if (!is.null(silent_since)) {
      left <- min(left, the_network$no_answer - seconds_since(silent_since))
    }
    # Every URL is asked once, also after a minute of silence of another one
    is_over <- left <= 0 && tries >= n
    if (!res$transient || is_over || i == attempts) {
      res$transient <- res$transient && retry
      return(res)
    }
    if (i %% n) {
      cli::cli_inform(c(
        "!" = "Request to {.url {asked}} failed: {res$reason}",
        i = "Trying {.url {urls[[i %% n + 1L]]}}."
      ))
      next
    }
    wait <- min(waits[[i %/% n]], left)
    cli::cli_inform(c(
      "!" = "Request to {.url {asked}} failed: {res$reason}",
      i = "Trying again in {ceiling(wait)} second{?s} (attempt {tries + 1})."
    ))
    wait_seconds(wait)
  }
}

#' Time in which a failed request is sent again, in seconds
#'
#' Little when the name of the server is not found and when a proxy refuses.
#' The first counts only until an attempt gets further: a network that is lost
#' during a transfer can come back.
#' @param reached Did an attempt get further?
#' @keywords internal
#' @noRd
request_limit <- function(reason, reached, max_seconds) {
  limit <- if (!reached) {
    the_network$unknown_host
  } else if (is_proxy_error(reason)) {
    the_network$hurry
  } else {
    Inf
  }
  min(max_seconds, limit)
}

#' Wait in short steps
#'
#' R looks at the time limits of the caller when `Sys.sleep()` ends, and only
#' every sixth time.
#' @keywords internal
#' @noRd
wait_seconds <- function(seconds) {
  started <- Sys.time()
  repeat {
    left <- seconds - seconds_since(started)
    if (left <= 0) {
      break
    }
    Sys.sleep(min(0.1, left))
  }
}

#' Did a proxy refuse the request?
#'
#' It can have found the server busy (503) or ask for a password (407). R does
#' not name this status in every message.
#' @keywords internal
#' @noRd
is_proxy_error <- function(reason) {
  # The last one is of libcurl before 8
  texts <- c(
    "response code said error",
    "CONNECT tunnel failed",
    "from proxy after CONNECT"
  )
  grepl(paste(texts, collapse = "|"), reason)
}

#' Send a request once, and read why it failed
#'
#' Warnings of a request that works are signalled; those of one that fails are
#' part of the reason, because R names the cause (the HTTP status) in a
#' warning before the error.
#' @keywords internal
#' @noRd
send_once <- function(request, url) {
  seen <- new.env(parent = emptyenv())
  seen$warnings <- list()
  # The condition is looked at afterwards: a time limit that R notices while a
  # handler runs would be lost (also with `rlang::try_fetch()`)
  res <- tryCatch(
    list(
      value = withCallingHandlers(
        request(url),
        warning = function(cnd) {
          seen$warnings <- c(seen$warnings, list(cnd))
          rlang::cnd_muffle(cnd)
        }
      )
    ),
    error = function(cnd) list(cnd = cnd)
  )
  if (!is.null(res$cnd) && is_time_limit(res$cnd)) {
    rlang::cnd_signal(res$cnd)
  }
  if (is.null(res$cnd)) {
    for (cnd in seen$warnings) {
      rlang::cnd_signal(cnd)
    }
    return(res)
  }
  messages <- unique(vapply(
    c(seen$warnings, list(res$cnd)),
    conditionMessage,
    character(1L)
  ))
  res$reason <- paste(messages, collapse = "; ")
  res$status <- http_error_status(messages, url)
  res$transient <- is_transient_failure(res$status, url, res$reason)
  res
}

#' Did a failed request end without any answer of the server?
#'
#' R has the same text for a refused connection, and names the `timeout`
#' option also when the system gave up earlier: the time tells them apart.
#' @keywords internal
#' @noRd
got_no_answer <- function(reason, seconds) {
  seconds >= the_network$slow &&
    (is_timeout(reason) || grepl("connect to server", reason, fixed = TRUE))
}

#' Did a request end at its time limit?
#' @keywords internal
#' @noRd
is_timeout <- function(reason) {
  # The first texts are of libcurl
  texts <- c(
    "Timeout was reached",
    "timed out after",
    r_message_pattern("URL '%s': Timeout of %d seconds was reached")
  )
  grepl(paste(texts, collapse = "|"), reason)
}

#' Is this the error of a time limit, `setTimeLimit()` or that of the session?
#' @keywords internal
#' @noRd
is_time_limit <- function(cnd) {
  texts <- c(
    "reached elapsed time limit",
    "reached CPU time limit",
    "reached session elapsed time limit",
    "reached session CPU time limit"
  )
  any(vapply(
    texts,
    function(text) grepl(r_message_pattern(text), conditionMessage(cnd)),
    logical(1L)
  ))
}

#' Regular expression of a message of R, in the language of the session
#'
#' R translates its own messages (those of libcurl are always in English).
#' @param text The message in English, as in the source of R.
#' @keywords internal
#' @noRd
r_message_pattern <- function(text) {
  text <- gettext(text, domain = "R")
  parts <- strsplit(text, "%([0-9]+[$])?[0-9.]*[a-z]")[[1L]]
  parts <- gsub("([][{}()+*^$|?.\\\\])", "\\\\\\1", parts)
  paste(parts, collapse = ".*")
}

#' @keywords internal
#' @noRd
seconds_since <- function(time) {
  as.numeric(difftime(Sys.time(), time, units = "secs"))
}

#' List the entries of a remote directory served as an HTML index
#'
#' Returns the file and directory names (without trailing slashes) found in
#' the `href` attributes of the index page, or `NULL` when the directory
#' does not exist (a 404 for a release that does not exist). When the server
#' does not answer or refuses the request, also after new attempts, the
#' result is an empty vector with the reason in the attribute `failure`: see
#' `is_listing()`.
#'
#' @keywords internal
#' @noRd
list_remote_dir <- function(url, max_seconds = the_network$no_answer) {
  page <- withr::local_tempfile(pattern = "listing")
  res <- send_request(
    function(url) {
      # A small page: not the time of the option, which is that of a genome
      transfer(url, page, "libcurl", answer_time(url), quiet = TRUE)
      # What is not ASCII is not the name of a file that is looked for
      iconv(readLines(page, warn = FALSE), "latin1", "ASCII", sub = "?")
    },
    url = url,
    max_seconds = max_seconds
  )
  if (!is.null(res$cnd)) {
    missing_dir <- res$status %in%
      c(404L, 410L) ||
      !grepl("^(https?|ftp)://", url)
    if (missing_dir) {
      return(NULL)
    }
    return(structure(character(), failure = res$reason))
  }
  hrefs <- regmatches(res$value, gregexpr('href="[^"]+"', res$value))
  hrefs <- unlist(hrefs, use.names = FALSE)
  hrefs <- sub('^href="', "", sub('"$', "", hrefs))
  hrefs <- hrefs[!grepl("^(\\?|/|\\.\\./|#|http)", hrefs)]
  hrefs <- sub("/$", "", hrefs)
  unique(hrefs[nzchar(hrefs)])
}

#' Did `list_remote_dir()` return the content of the directory?
#'
#' `FALSE` when the directory does not exist (`NULL`) and when the server
#' could not be reached (the attribute `failure`).
#' @keywords internal
#' @noRd
is_listing <- function(files) {
  !is.null(files) && is.null(attr(files, "failure", exact = TRUE))
}

#' Directories and URLs that are asked before the provider of a file
#' @keywords internal
#' @noRd
reference_mirrors <- function() {
  mirrors <- getOption("isoformic.reference_mirrors") %||% character()
  if (!is.character(mirrors) || anyNA(mirrors) || !all(nzchar(mirrors))) {
    cli::cli_abort(
      message = c(
        x = "The option {.code isoformic.reference_mirrors} must be a character vector of directories and URLs."
      ),
      class = "isoformic_invalid_option"
    )
  }
  is_url <- grepl("^(https?|ftp|file)://", mirrors)
  list(
    urls = sub("/*$", "/", mirrors[is_url]),
    dirs = as.character(fs::path_expand(mirrors[!is_url]))
  )
}

#' Path of a reference file that is there already
#'
#' In `output_path`, or in a directory of `reference_mirrors()`.
#' @returns `NULL` when it is in none of them.
#' @keywords internal
#' @noRd
local_reference <- function(file, output_path) {
  paths <- as.character(fs::path(
    c(output_path, reference_mirrors()$dirs),
    file
  ))
  found <- paths[is_readable_file(paths)]
  if (length(found)) found[[1L]]
}

#' Is there a file with something in it that can be read?
#'
#' In a shared folder there can be files that only their owner can read. Only
#' an attempt tells: [file.access()] can be wrong for the folders of a network.
#' @keywords internal
#' @noRd
is_readable_file <- function(path) {
  reads <- function(path) {
    tryCatch(
      length(readBin(path, what = "raw", n = 1L)) == 1L,
      error = function(cnd) FALSE,
      warning = function(cnd) FALSE
    )
  }
  vapply(as.character(path), reads, logical(1L), USE.NAMES = FALSE)
}

#' Target of a file whose name is known
#'
#' `file` is its name on the server and `saved` the one it is saved with.
#' @param unlisted Can the file be asked for without listing its directory?
#' @returns A list with the `url`, the name to save it with (`file`) and either
#'   the `path` of a file that is there already or `unlisted = TRUE`. `NULL`
#'   when the directory must be listed.
#' @keywords internal
#' @noRd
known_target <- function(file, dir_url, output_path, unlisted, saved = file) {
  if (is.null(file)) {
    return(NULL)
  }
  target <- list(url = paste0(dir_url, file), file = saved)
  target$path <- local_reference(saved, output_path)
  if (is.null(target$path)) {
    if (!unlisted) {
      return(NULL)
    }
    target$unlisted <- TRUE
  }
  target
}

#' Target of a file whose name is known, when its directory was not listed
#'
#' For the programs `curl` and `wget`, which can work where R cannot: behind a
#' proxy with a certificate of its own, for example. `NULL` when the
#' directory was listed or does not exist, when the name is not known, and when
#' the server did not answer.
#' @keywords internal
#' @noRd
unlisted_target <- function(files, file, dir_url, saved = file) {
  reason <- attr(files, "failure", exact = TRUE)
  if (
    is.null(file) ||
      is.null(reason) ||
      is_unknown_host(reason) ||
      is_timeout(reason)
  ) {
    return(NULL)
  }
  cli::cli_inform(c(
    "!" = "Could not list {.url {dir_url}}: trying the file itself.",
    i = "Reason: {reason}"
  ))
  list(url = paste0(dir_url, file), file = saved)
}

#' Cached files whose names match a regular expression (Perl syntax)
#' @keywords internal
#' @noRd
cached_reference_files <- function(cache_dir, pattern) {
  # None when there is no such directory, or when it cannot be listed
  files <- list.files(cache_dir, all.files = TRUE)
  files <- grep(pattern, files, value = TRUE, perl = TRUE)
  files[is_readable_file(file.path(cache_dir, files))]
}

#' Target of the one cached file matching `pattern`
#'
#' Returns `NULL` when no file or more than one file matches, so that an
#' ambiguous cache never silently picks a file. The directories of
#' `reference_mirrors()` are looked at after `cache_dir`.
#'
#' @param failed Is it used because the server cannot be reached? Only a file
#'   that is certainly the one that was asked for is used without trying.
#' @keywords internal
#' @noRd
cached_fallback <- function(cache_dir, pattern, dir_url, failed = TRUE) {
  for (dir in c(cache_dir, reference_mirrors()$dirs)) {
    matches <- cached_reference_files(dir, pattern)
    if (identical(length(matches), 1L)) {
      path <- as.character(fs::path(dir, matches))
      if (failed) {
        cli::cli_inform(c(
          "!" = "Could not get {.url {dir_url}}.",
          i = "Using the cached {.path {path}}."
        ))
      }
      return(list(url = paste0(dir_url, matches), file = matches, path = path))
    }
  }
  NULL
}

#' Arguments for the programs `curl` and `wget`
#'
#' R passes them no time limit, and `curl` saves the error page of a server as
#' the file and does not follow redirects unless it is told. Both give up a
#' request after a time of silence; `curl` also stops at the time limit.
#' `wget` repeats a request by itself and goes on with a transfer that was cut.
#' The short option is the one that BusyBox has too.
#' @param silence Seconds after which a server that sends nothing is given up.
#' @keywords internal
#' @noRd
download_program_args <- function(
  method,
  time_limit,
  silence = the_network$no_answer
) {
  # Not `paste()`, which writes 100000 as 1e+05
  seconds <- function(x) sprintf("%.0f", ceiling(x))
  silence <- seconds(min(time_limit, silence))
  switch(
    method,
    curl = c(
      "--fail",
      "--location",
      if (is.finite(time_limit)) paste("--max-time", seconds(time_limit)),
      paste("--connect-timeout", silence),
      paste("--speed-limit 1 --speed-time", silence)
    ),
    wget = paste("-T", silence),
    NULL
  )
}

#' Method of `utils::download.file()`: for `"auto"`, that of the option
#' @keywords internal
#' @noRd
download_method <- function(method) {
  if (identical(method, "auto")) {
    method <- getOption("download.file.method", "auto")
  }
  method
}

#' Is a failed download started again with this method?
#'
#' The programs `wget` and `curl` do not tell R why they failed, and the
#' method `"internal"` is only for files.
#' @keywords internal
#' @noRd
is_repeated <- function(method) {
  download_method(method) %in% c("auto", "libcurl", "wininet")
}

#' Get a file, or a part of it, over one connection
#'
#' All the transfers go through here: R can interrupt this function, and not
#' the connections of [url()] while they wait.
#' @param seconds Time of the transfer, the only limit that R has.
#' @returns The status of `utils::download.file()`. What came before an error
#'   stays in the file (from R 4.3.3 to the development version of 2026-11).
#' @keywords internal
#' @noRd
transfer <- function(
  url,
  path,
  method,
  seconds,
  headers = NULL,
  silence = the_network$no_answer,
  quiet = !rlang::is_interactive()
) {
  # R takes a limit that is not an integer for none at all
  withr::local_options(list(timeout = ceiling(min(seconds, 2e6))))
  is_file <- startsWith(url, "file:")
  utils::download.file(
    url = url,
    destfile = path,
    method = if (is_file) "internal" else method,
    # Not "ab", which makes R crash since 4.5 (segmentation fault in the method
    # "libcurl"; not in 4.3.3)
    mode = "wb",
    quiet = quiet,
    headers = headers,
    # The arguments of the user come last, so they win
    extra = c(
      download_program_args(method, seconds, silence),
      getOption("download.file.extra")
    )
  )
}

#' Get a file in one transfer
#'
#' The time limit of R is that of the whole transfer, so a server that accepts
#' the connection and sends nothing would hold it for an hour. The first
#' attempt has the time in which a server has to answer. When something came but
#' not all, the second has all the time.
#' @param answer Seconds in which the server has to send something.
#' @keywords internal
#' @noRd
get_whole <- function(url, path, method, seconds, answer) {
  in_steps <- method %in%
    c("auto", "libcurl") &&
    answer < seconds &&
    grepl("^(https?|ftp)://", url)
  if (in_steps) {
    res <- send_once(function(url) transfer(url, path, method, answer), url)
    if (is.null(res$cnd)) {
      return(res$value)
    }
    if (!is_timeout(res$reason) || file_bytes(path) == 0) {
      stop(res$reason, call. = FALSE)
    }
    cli::cli_inform(c(
      i = "Not complete after {ceiling(answer)} seconds: starting again with more time."
    ))
  }
  transfer(url, path, method, seconds, silence = answer)
}

#' Get a file, or what is missing of it, in parts
#'
#' EBI cuts long transfers now and then, and a connection can die without a
#' word (another wireless network, for example). A genome that always starts
#' again may then never be complete. Here every connection has a short time and
#' goes on where the one before ended, which is also when Ctrl-C is noticed.
#'
#' The server is told which version of the file is meant (`If-Range`), and some
#' bytes are asked for again. They tell whether a part is what was asked for: a
#' proxy can drop the request for a part, and the server then sends the file
#' from its start.
#' @param path The first part of the file, which can be empty.
#' @param file What `remote_file()` returned.
#' @param seconds Time for all the parts together.
#' @returns Was the file put together from several parts? `NA`, without the
#'   file, when the parts do not fit: it must then be got in one transfer.
#' @keywords internal
#' @noRd
get_parts <- function(url, path, file, method, seconds) {
  started <- Sys.time()
  rest <- paste0(path, "-rest")
  withr::defer(delete_path(rest))
  have <- file_bytes(path)
  joined <- have > 0
  if (joined && have < file$size) {
    cli::cli_inform(c(
      i = "Going on after {format(fs::as_fs_bytes(have))} of {format(fs::as_fs_bytes(file$size))}."
    ))
  }
  while (have < file$size) {
    left <- seconds - seconds_since(started)
    if (left <= 0) {
      stop("the transfer timed out after ", seconds, " seconds", call. = FALSE)
    }
    again <- min(have, the_network$overlap)
    headers <- c(
      Range = sprintf("bytes=%.0f-", have - again),
      `If-Range` = file$date
    )
    res <- send_once(
      function(url) {
        transfer(
          url,
          if (have > 0) rest else path,
          method,
          min(left, the_network$part_time),
          headers = if (have > 0) headers
        )
      },
      url
    )
    before <- have
    fits <- !isTRUE(res$status == 416L) && add_rest(rest, path, again)
    have <- file_bytes(path)
    # Nothing new without an error: the file ends before its size
    if (!fits || have > file$size || (have == before && is.null(res$cnd))) {
      break
    }
    if (have == before || !(is.null(res$cnd) || is_timeout(res$reason))) {
      stop(res$reason %||% "the transfer was cut", call. = FALSE)
    }
    joined <- joined || have < file$size
  }
  if (have != file$size) {
    delete_path(path)
    return(NA)
  }
  joined
}

#' Append the next part of a file, when it is one
#' @param again Number of bytes at its start that the file has already.
#' @returns `FALSE` when these bytes are others.
#' @keywords internal
#' @noRd
add_rest <- function(rest, path, again) {
  size <- file_bytes(rest)
  if (size == 0) {
    return(TRUE)
  }
  from <- file(rest, open = "rb")
  withr::defer({
    close(from)
    delete_path(rest)
  })
  first <- readBin(from, what = "raw", n = again)
  if (!identical(first, utils::head(file_tail(path, again), length(first)))) {
    return(FALSE)
  }
  have <- file_bytes(path)
  to <- file(path, open = "ab")
  # R only warns when the disk is full
  suppressWarnings({
    repeat {
      bytes <- readBin(from, what = "raw", n = 2^22)
      if (!length(bytes)) {
        break
      }
      writeBin(bytes, to)
    }
    close(to)
  })
  if (file_bytes(path) != have + max(size - again, 0)) {
    stop("Failed writing received data to disk", call. = FALSE)
  }
  TRUE
}

#' Size and date of a file on a server that can send a part of it
#' @param since `NULL` also when the file was changed after this time: the parts
#'   are asked for one after the other, and must be of one file.
#' @returns A list with the `size` and the `date` as the server writes it, or
#'   `NULL` when the server does not say.
#' @keywords internal
#' @noRd
remote_file <- function(url, seconds, since) {
  headers <- remote_headers(url, seconds)
  if (!identical(attr(headers, "status", exact = TRUE), 200L)) {
    return(NULL)
  }
  # A name in a header can be in any encoding
  lines <- trimws(iconv(headers, "latin1", "ASCII", sub = "?"))
  # Only the last answer, after the redirects
  lines <- lines[
    cumsum(startsWith(lines, "HTTP/")) == sum(startsWith(lines, "HTTP/"))
  ]
  field <- function(name) {
    found <- lines[startsWith(tolower(lines), paste0(name, ":"))]
    if (length(found)) trimws(sub("^[^:]*:", "", found[[1L]])) else ""
  }
  date <- field("last-modified")
  size <- suppressWarnings(as.numeric(field("content-length")))
  in_parts <- identical(tolower(field("accept-ranges")), "bytes") &&
    isTRUE(http_time(date) < since) &&
    isTRUE(size > 0)
  if (in_parts) list(size = size, date = date)
}

#' Headers of a file on a server
#'
#' R cannot interrupt this request, so it is short. Some servers and firewalls
#' do not answer a request for the headers only, so its failure says something
#' about the file only when there was no connection.
#' @returns `NULL` when the server did not answer.
#' @keywords internal
#' @noRd
remote_headers <- function(url, seconds) {
  limit <- ceiling(min(seconds, the_network$headers))
  headers <- tryCatch(
    curlGetHeaders(url, timeout = limit),
    error = function(cnd) cnd
  )
  if (!rlang::is_error(headers)) {
    return(headers)
  }
  if (is_unconnected(conditionMessage(headers)) || is_time_limit(headers)) {
    rlang::cnd_signal(headers)
  }
  NULL
}

#' Did a request fail before the server could read it?
#' @keywords internal
#' @noRd
is_unconnected <- function(reason) {
  # The texts of libcurl are not translated
  grepl(
    "connect to |resolve (host|proxy)|CONNECT|certificate|SSL",
    reason
  ) ||
    isTRUE(curl_error_code(reason) %in% c(5:7, 35L, 51L, 60L, 77L))
}

#' Time of an HTTP header (`"Tue, 09 Jun 2026 12:55:38 GMT"`)
#'
#' Not `"%b"`, which is the name of the month in the language of the session.
#' @keywords internal
#' @noRd
http_time <- function(text) {
  parts <- strsplit(text, " ", fixed = TRUE)[[1L]]
  month <- match(parts[3L], month.abb)
  as.POSIXct(
    paste(parts[4L], month, parts[2L], parts[5L]),
    format = "%Y %m %d %H:%M:%S",
    tz = "GMT"
  )
}

#' Size of a file in bytes, 0 when there is none
#' @keywords internal
#' @noRd
file_bytes <- function(path) {
  size <- file.size(path)
  if (is.na(size)) 0 else size
}

#' Signal an error when a downloaded file is not what it should be
#'
#' A transfer that is cut is an error of `utils::download.file()` only when the
#' server told the length, and a web page (of a proxy that wants a login, for
#' example) is a file like any other.
#' @param name Name that the file gets.
#' @param joined Was it put together from parts? `NA` when its size is not
#'   known.
#' @keywords internal
#' @noRd
check_download <- function(status, path, name, joined = NA) {
  size <- file_bytes(path)
  if (!identical(as.integer(status), 0L) || size == 0) {
    stop(
      "the download did not complete (status ",
      status,
      ", ",
      size,
      " bytes)",
      call. = FALSE
    )
  }
  if (!grepl("\\.b?gz$", name, ignore.case = TRUE)) {
    return(invisible(TRUE))
  }
  is_gzip <- is_gzip_file(path)
  if (is_gzip && !is_cut_gzip(path)) {
    return(invisible(TRUE))
  }
  if (isTRUE(joined)) {
    # The next attempt is from the start
    delete_path(path)
    stop("the parts of the file do not fit", call. = FALSE)
  }
  if (!is_gzip) {
    stop("what the server sent is not a gzip file", call. = FALSE)
  }
  if (isFALSE(joined)) {
    stop("the file on the server is damaged", call. = FALSE)
  }
  stop("the transfer was cut", call. = FALSE)
}

#' Can a file be asked for in parts?
#'
#' With the method that R uses by default, which has the same library for the
#' headers, and over http.
#' @keywords internal
#' @noRd
in_parts <- function(url, method) {
  download_method(method) %in%
    c("auto", "libcurl") &&
    grepl("^https?://", url)
}

#' Get a reference file: the one that is there, or from a mirror or its provider
#'
#' @param target A list with the `url` and the name (`file`), and the `path`
#'   when the file is there already.
#' @param mirrored Can one of the mirrors have it?
#' @keywords internal
#' @noRd
fetch_reference <- function(
  target,
  output_path,
  timeout_limit,
  method,
  mirrored = TRUE
) {
  path <- target$path %||% local_reference(target$file, output_path)
  if (!is.null(path)) {
    cli::cli_inform(c(i = "{.path {path}} already exists."))
    return(path)
  }
  from_mirror <- if (mirrored) {
    mirrored_reference(target$file, output_path, timeout_limit, method)
  }
  from_mirror %||%
    download_reference_file(
      target$url,
      as.character(fs::path(output_path, target$file)),
      timeout_limit = timeout_limit,
      method = method
    )
}

#' Download a reference file from the first URL of `reference_mirrors()`
#' @returns The path, or `NULL` when none of them has it.
#' @keywords internal
#' @noRd
mirrored_reference <- function(file, output_path, timeout_limit, method) {
  for (mirror in reference_mirrors()$urls) {
    found <- tryCatch(
      download_reference_file(
        paste0(mirror, file),
        as.character(fs::path(output_path, file)),
        timeout_limit = timeout_limit,
        method = method,
        patience = the_network$hurry
      ),
      isoformic_download_reference_error = function(cnd) NULL
    )
    if (!is.null(found)) {
      return(found)
    }
  }
  NULL
}

#' Time limit of a transfer
#'
#' The option of R is used when it is larger. It can also be `NA`, which R takes
#' for its default.
#' @keywords internal
#' @noRd
transfer_limit <- function(timeout_limit) {
  option <- suppressWarnings(as.numeric(getOption("timeout", 60)))
  max(option, timeout_limit, 1, na.rm = TRUE)
}

#' Download a reference file unless it is already cached
#'
#' Downloads to a temporary file next to the destination and renames it on
#' success (`unfinished_path()`), so an interrupted transfer never leaves a
#' truncated file behind that would be mistaken for a complete download.
#'
#' @param patience For a caller that has another place to get the file from:
#'   seconds after which a server that does not answer is given up, and a failed
#'   download is not started again when nothing came.
#' @keywords internal
#' @noRd
download_reference_file <- function(
  download_url,
  full_output_path,
  timeout_limit = 3600,
  method = "auto",
  patience = Inf
) {
  fs::dir_create(fs::path_dir(full_output_path))
  if (is_readable_file(full_output_path)) {
    cli::cli_inform(c(i = "{.path {full_output_path}} already exists."))
    return(full_output_path)
  }
  # Behind a link, when what it points to is not there yet
  final_path <- real_path(full_output_path)
  part_path <- unfinished_path(final_path)
  withr::defer(delete_path(part_path))
  # A directory that cannot be written is not a failure of the server, nor is
  # something else with the name of the file
  is_empty <- !dir.exists(final_path) && isTRUE(file.size(final_path) == 0)
  is_other <- file.exists(final_path) && !is_empty
  if (is_other || !file.create(part_path, showWarnings = FALSE)) {
    cli::cli_abort(
      message = c(x = "Cannot write to {.path {full_output_path}}."),
      class = "isoformic_download_reference_error"
    )
  }
  cli::cli_inform(c(i = "Downloading {.url {download_url}}."))
  method <- download_method(method)
  time_limit <- transfer_limit(timeout_limit)
  started <- Sys.time()
  # What the server says about the file, which is asked for only once
  seen <- new.env(parent = emptyenv())
  seen$in_parts <- in_parts(download_url, method)
  res <- send_request(
    function(url) {
      # A server that does not answer is given up sooner than a transfer
      answer <- min(time_limit, patience, answer_time(url))
      if (seen$in_parts && is.null(seen$file)) {
        sent <- Sys.time()
        seen$file <- remote_file(url, answer, since = started)
        answer <- max(1, answer - seconds_since(sent))
      }
      if (seen$in_parts && !is.null(seen$file)) {
        joined <- get_parts(url, part_path, seen$file, method, time_limit)
        # When the parts do not fit, all that follows is in one transfer
        seen$in_parts <- isFALSE(joined)
        if (!is.na(joined)) {
          check_download(0L, part_path, full_output_path, joined = joined)
          return(invisible())
        }
      }
      status <- get_whole(url, part_path, method, time_limit, answer)
      check_download(status, part_path, full_output_path)
    },
    url = download_url,
    max_seconds = time_limit,
    retry = is_repeated(method),
    # Without parts the next attempt starts again
    received = function() {
      if (seen$in_parts && !is.null(seen$file)) file_bytes(part_path) else 0
    },
    patience = patience
  )
  if (!is.null(res$cnd)) {
    if (!is_repeated(method) && is.infinite(patience)) {
      res$reason <- program_failure(download_url, res$reason)
    }
    abort_download(download_url, res)
  }
  # Another session can have been faster. Its file is as complete as this one,
  # and Windows cannot replace a file that is open
  if (!is_readable_file(final_path)) {
    fs::file_move(part_path, final_path)
  }
  cli::cli_inform(c(v = "{.path {full_output_path}} successfully downloaded."))
  full_output_path
}

#' Why `curl` or `wget` failed: they do not tell R
#' @returns What R says when the server is not found, or else `reason`.
#' @keywords internal
#' @noRd
program_failure <- function(url, reason) {
  tryCatch(
    {
      remote_headers(url, the_network$headers)
      reason
    },
    error = function(cnd) {
      if (is_unknown_host(conditionMessage(cnd))) {
        reason <- conditionMessage(cnd)
      }
      reason
    }
  )
}

#' Abort because a file could not be downloaded
#' @param res What `send_request()` returned.
#' @keywords internal
#' @noRd
abort_download <- function(url, res, call = rlang::caller_env()) {
  reason <- res$reason
  if (is_unknown_host(reason)) {
    abort_no_connection(url, reason, call = call)
  }
  cut <- grepl(
    r_message_pattern("downloaded length %0.f != reported length %0.f"),
    reason
  )
  too_slow <- startsWith(reason, "the transfer timed out") ||
    (cut && is_timeout(reason))
  cli::cli_abort(
    message = c(
      x = "Failed to download {.url {url}} ({res$tries} attempt{?s}).",
      i = "Reason: {reason}",
      i = if (too_slow) {
        paste0(
          "The time was over before the file was complete: give it more with ",
          "{.arg timeout_limit} or {.code options(timeout = )}."
        )
      } else if (is_disk_error(reason)) {
        "There is no room for the file: look at the disk and at your quota."
      } else if (is_proxy_error(reason)) {
        "A proxy refused the request: check its settings, or try again later."
      } else if (res$transient) {
        "The server may be busy or down: try again later."
      } else {
        "Check the URL in a browser (the file may have moved) and the connection."
      }
    ),
    class = c(
      if (res$transient && !too_slow) {
        "isoformic_download_reference_connection_error"
      },
      "isoformic_download_reference_error"
    ),
    parent = res$cnd,
    status = res$status,
    call = call
  )
}
