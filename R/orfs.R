# ORF projection and sequence-based NMD features -----------------------------
#
# Annotation-only productivity calls depend on the CDS the annotator wrote.
# Novel transcripts (StringTie, SQANTI, FANTOM CAT, HPRC CAT) mostly have no
# CDS. With transcript sequences (see extract_transcript_sequences()) the
# canonical start codon of each gene is projected onto every isoform and
# translated through, so ORFs, premature stops, frameshifts and uORFs are
# computed rather than read.

#' Open Reading Frames of Transcripts from Their Sequences
#'
#' @description
#' Computes, for every assayed transcript (every transcript of the
#' annotation when `self` is a path), an open reading frame (ORF) and the
#' sequence-level features that decide whether it is productive. Requires
#' transcript sequences in the annotation directory (see
#' [extract_transcript_sequences()]). The ORF of each transcript comes from
#' the first applicable source (`orf_source`):
#'
#' 1. `"annotation"`: a complete annotated CDS. Its stop codon is added when
#'    the annotation excludes it (as GENCODE does) and the ORF is re-read
#'    from the annotated start codon to the first in-frame stop, so a CDS
#'    that does not match the sequence is corrected
#'    (`annotation_cds_agrees = FALSE`). Transcripts tagged `seleno`,
#'    `ribosomal_slippage` or `non_ATG_start` keep the annotated CDS.
#' 2. `"projected"`: the start codon of the gene's canonical isoform lies in
#'    an exon of the transcript and reads `ATG` there; translation proceeds
#'    from that position to the first in-frame stop (the ORFanage approach).
#'    This is what rescues novel isoforms without CDS.
#' 3. `"annotation_partial"`: an annotated CDS flagged incomplete
#'    (`cds_start_NF` / `cds_end_NF`) whose start could not be projected; the
#'    annotated span is kept, and when its 3' end is known the NMD rule still
#'    applies (GENCODE annotates many NMD transcripts this way).
#' 4. `"longest"`: none of the above; the longest `ATG`-to-stop ORF of at
#'    least `min_orf_length` nt is used and `coding_probability` tells
#'    whether it is believable.
#' 5. `"none"`: no ORF of at least `min_orf_length` nt.
#'
#' From the ORF the function derives the stop codon (`NA` when translation
#' runs into the transcript end, a non-stop decay substrate), the UTR
#' lengths, uORFs in the 5' UTR (`n_uorf`, complete upstream ORFs;
#' `n_overlapping_uorf`, out-of-frame upstream ORFs overlapping the main
#' start), the genomic coordinates of start and stop, whether start and stop
#' are shared with the canonical isoform and whether the reading frame at the
#' stop codon is in frame with the canonical ORF (`frame_vs_canonical`), and
#' the NMD class:
#'
#' * `"ptc"`: the stop lies more than `nmd_rule` nt upstream of the last
#'   exon-exon junction (the 50-nt rule), NMD predicted.
#' * `"ptc_start_proximal"`: same, but the ORF is shorter than
#'   `start_proximal` nt; still called unproductive, with the note that such
#'   transcripts can escape NMD by translation re-initiation.
#' * `"non_stop"`: no in-frame stop codon.
#' * `"long_3utr"`: no premature stop, but a 3' UTR longer than `long_utr3`
#'   nt (default `Inf`, so the flag is off unless asked for).
#' * `"none"`: no NMD feature.
#' * `NA`: no stop codon in a transcript whose 3' end is annotated as
#'   incomplete (`cds_end_NF` / `mRNA_end_NF`, column `end_incomplete`), so
#'   nothing can be said.
#'
#' `coding_potential()` scores every transcript's longest ORF with the
#' Fickett TESTCODE statistic and an in-frame hexamer usage score, combined
#' with the ORF length and the fraction of the transcript the ORF covers by
#' a logistic model trained on GENCODE 50 human coding versus lncRNA
#' transcripts (see `data-raw/build_coding_model.R` and
#' [build_coding_model()]); `coding_probability` above `coding_cutoff`
#' (0.364, the CPAT human cutoff) is called coding.
#'
#' @section Stored ORF table:
#' The analysis takes minutes for a whole GENCODE release, so the rows
#' computed are written to `annot_data_orfs.parquet` in the annotation
#' directory and read back by later calls, sessions and objects that use the
#' same annotation. A stored row is used when the canonical isoform of the
#' gene, among the transcripts of the call, is the one it was computed with,
#' so the result is the same with and without the table. A gene with a
#' transcript that has no such row is computed whole, and its rows are stored
#' when its canonical isoform is the one of the whole annotation. The table
#' is computed again when the transcripts, exons or sequences of the
#' annotation, `min_orf_length`, the coding potential model
#' ([build_coding_model()]) or the package version change. It is not
#' written into a read-only directory or the example annotation of the
#' installed package, and `options(isoformic.orf_cache = FALSE)` turns it
#' off. The warning about sequences that differ in length from their exons is
#' given when the rows are computed, not when they are read back.
#'
#' @param self An [IsoformicExperiment] or an annotation directory path.
#' @param gene_name Optional genes (names or IDs) to restrict the result to.
#' @param min_orf_length Minimum ORF length in nt, stop codon included
#'   (default 90, i.e. 29 amino acids).
#' @param nmd_rule Distance (nt) from the stop codon to the last junction
#'   above which NMD is predicted; default 50.
#' @param start_proximal ORF length (nt) below which a premature stop is
#'   classed `ptc_start_proximal` instead of `ptc`; default 150.
#' @param long_utr3 3' UTR length (nt) above which `long_3utr` is flagged;
#'   default `Inf`.
#' @param ... Not used; reserved for methods.
#'
#' @returns `transcript_orfs()` returns a tibble with one row per
#'   transcript: `transcript_id`, `transcript_name`, `gene_id`, `gene_name`,
#'   `has_sequence`, `orf_source`, `annotation_cds_agrees`, `orf_tx_start`
#'   and `orf_tx_end` (ORF span in transcript coordinates, stop codon
#'   included), `orf_length`, `protein_length`, `start_codon`, `stop_codon`,
#'   `orf_genomic_start`, `orf_genomic_end`, `utr5_length`, `utr3_length`,
#'   `stop_to_last_junction`, `nmd_class`, `end_incomplete`, `n_uorf`,
#'   `n_overlapping_uorf`, `canonical_transcript_id`,
#'   `start_same_as_canonical`, `stop_same_as_canonical`,
#'   `frame_vs_canonical` (`"in_frame"`, `"frameshift"` or
#'   `"novel_sequence"` when the stop lies outside the canonical isoform),
#'   and the coding potential columns `longest_orf_length`, `orf_coverage`,
#'   `fickett_score`, `hexamer_score` and `coding_probability`.
#'   `coding_potential()` returns `transcript_id`, `transcript_name`,
#'   `gene_id`, `gene_name`, the five coding potential columns and
#'   `is_coding`.
#'
#' @examples
#' iso <- example_isoformic()
#' orfs <- transcript_orfs(iso, gene_name = "RBPJ")
#' orfs[, c("transcript_name", "orf_source", "orf_length", "nmd_class", "coding_probability")]
#'
#' @seealso [transcript_productivity()], [transcript_features()]
#' @name transcript_orfs
#' @rdname transcript_orfs
#' @export
transcript_orfs <- S7::new_generic(
  "transcript_orfs",
  "self",
  function(
    self,
    gene_name = NULL,
    min_orf_length = 90L,
    nmd_rule = 50,
    start_proximal = 150,
    long_utr3 = Inf,
    ...
  ) {
    S7::S7_dispatch()
  }
)

S7::method(transcript_orfs, IsoformicExperiment) <- function(
  self,
  gene_name = NULL,
  min_orf_length = 90L,
  nmd_rule = 50,
  start_proximal = 150,
  long_utr3 = Inf,
  ...
) {
  signature <- paste(
    annot_full_signature(self),
    annot_signature(self@annot_path, "sequences"),
    coding_model_signature(),
    rlang::hash(row_names(self)),
    min_orf_length,
    nmd_rule,
    start_proximal,
    long_utr3
  )
  res <- object_cache_fetch(self, "transcript_orfs", signature, function() {
    stored_transcript_orfs(
      annot_dir = self@annot_path,
      transcripts = row_data(self),
      exons = function() self@annot_data_exons,
      annotation = function() self@annot_data_transcripts,
      min_orf_length = min_orf_length,
      nmd_rule = nmd_rule,
      start_proximal = start_proximal,
      long_utr3 = long_utr3
    )
  })
  filter_genes(res, gene_name)
}

S7::method(transcript_orfs, S7::class_character) <- function(
  self,
  gene_name = NULL,
  min_orf_length = 90L,
  nmd_rule = 50,
  start_proximal = 150,
  long_utr3 = Inf,
  ...
) {
  annot_dir <- annotation_dir_of(self)
  # Only the transcripts and exons of the selected genes are read
  annot <- annotation_of_genes(annot_dir, gene_name)
  res <- stored_transcript_orfs(
    annot_dir = annot_dir,
    transcripts = annot$transcripts,
    exons = annot$exons,
    annotation = function() annot$annotation,
    min_orf_length = min_orf_length,
    nmd_rule = nmd_rule,
    start_proximal = start_proximal,
    long_utr3 = long_utr3
  )
  filter_genes(res, gene_name)
}

stop_codons <- function() {
  c("TAA", "TAG", "TGA")
}

# ORF table of the annotation directory ---------------------------------------
#
# The ORF analysis is the slowest step of the productivity calls (minutes for
# a whole GENCODE release), and its result depends only on the annotation and
# on `min_orf_length`. The rows computed are therefore kept in
# `annot_data_orfs.parquet` in the annotation directory and read back by
# later calls, sessions and objects.

#' Version of the stored ORF table
#'
#' Increase it when `compute_transcript_orfs()` or one of its helpers changes,
#' so that the stored tables are computed again.
#' @keywords internal
#' @noRd
orf_table_version <- function() {
  2L
}

#' Signature of the inputs the stored ORF table depends on
#'
#' Size and modification time of the transcripts, exons and sequences tables,
#' the coding potential model in use (see [build_coding_model()]), the
#' package version and `min_orf_length`. The path is left out, so that a
#' moved directory keeps its table; a copy that does not keep the
#' modification times computes it again.
#' @keywords internal
#' @noRd
orf_table_signature <- function(annot_dir, min_orf_length) {
  files <- fs::path(
    annot_dir,
    annot_file_names()[c("transcripts", "exons", "sequences")]
  )
  info <- fs::file_info(files, follow = TRUE)
  rlang::hash(list(
    orf_table_version(),
    coding_model(),
    hexamer_table(),
    as.character(utils::packageVersion("isoformic")),
    as.numeric(info$size),
    format(as.numeric(info$modification_time), digits = 17),
    as.numeric(min_orf_length)
  ))
}

#' May the ORF table be written to this annotation directory?
#'
#' Not when `options(isoformic.orf_cache = FALSE)`, not into a directory that
#' cannot be written to and never into the files of an installed package.
#' @keywords internal
#' @noRd
orf_table_writable <- function(annot_dir) {
  if (!isTRUE(getOption("isoformic.orf_cache", TRUE))) {
    return(FALSE)
  }
  if (!isTRUE(unname(fs::file_access(annot_dir, mode = "write")))) {
    return(FALSE)
  }
  pkg_dir <- system.file(package = "isoformic")
  !nzchar(pkg_dir) ||
    !isTRUE(fs::path_has_parent(
      fs::path_real(annot_dir),
      fs::path_real(pkg_dir)
    ))
}

#' Read the stored ORF table, `NULL` when absent, unreadable or out of date
#' @keywords internal
#' @noRd
read_orf_table <- function(annot_dir, signature) {
  file <- annot_file_path(annot_dir, "orfs")
  if (!isTRUE(fs::file_exists(file))) {
    return(NULL)
  }
  stored <- tryCatch(read_parquet(file), error = function(cnd) NULL)
  if (
    is.null(stored) ||
      !nrow(stored) ||
      !all(c("table_signature", "transcript_id") %in% colnames(stored)) ||
      !identical(stored$table_signature[[1L]], signature)
  ) {
    return(NULL)
  }
  stored$table_signature <- NULL
  stored
}

#' Write the ORF table next to the other annotation tables
#'
#' Written to a temporary file of the same directory and renamed, so that a
#' reader never sees half a table. A failure to write is not an error: the
#' table is only a cache.
#' @keywords internal
#' @noRd
write_orf_table <- function(annot_dir, table, signature) {
  file <- annot_file_path(annot_dir, "orfs")
  tmp <- fs::file_temp(
    pattern = "annot_data_orfs_",
    tmp_dir = annot_dir,
    ext = "parquet"
  )
  # Also on an interrupt; nothing is left to delete after the rename
  on.exit(
    if (isTRUE(fs::file_exists(tmp))) try(fs::file_delete(tmp), silent = TRUE),
    add = TRUE
  )
  table$table_signature <- rep(signature, nrow(table))
  ok <- tryCatch(
    {
      write_parquet(table, as.character(tmp))
      fs::file_move(tmp, file)
      TRUE
    },
    error = function(cnd) FALSE
  )
  invisible(ok)
}

#' ORFs of a transcript table, from the stored table where it has them
#'
#' A stored row is used when the canonical isoform of the gene is the one the
#' row was computed with: an ORF depends on the transcript itself and on the
#' canonical isoform of its gene, and on nothing else. The genes with a
#' missing row, or with another canonical isoform among `transcripts`, are
#' computed, and those computed with the canonical isoform of the whole
#' annotation (`annotation`, a function giving its transcripts) are added to
#' the stored ones. The NMD class is cheap
#' and depends on `nmd_rule`, `start_proximal` and `long_utr3`, so it is
#' always derived again. `exons` and `annotation` are functions, called only
#' when something must be computed.
#' @keywords internal
#' @noRd
stored_transcript_orfs <- function(
  annot_dir,
  transcripts,
  exons,
  annotation,
  min_orf_length = 90L,
  nmd_rule = 50,
  start_proximal = 150,
  long_utr3 = Inf
) {
  compute <- function(tx) {
    compute_transcript_orfs(
      transcripts = tx,
      exons = exons(),
      sequences = transcript_sequences(
        annot_dir,
        transcript_id = tx$transcript_id
      ),
      min_orf_length = min_orf_length,
      nmd_rule = nmd_rule,
      start_proximal = start_proximal,
      long_utr3 = long_utr3
    )
  }
  # The names come from the genes table, which the stored rows do not follow
  finish <- function(res) {
    res$transcript_name <- if ("transcript_name" %in% colnames(transcripts)) {
      transcripts$transcript_name
    } else {
      transcripts$transcript_id
    }
    res$gene_id <- transcripts$gene_id
    res$gene_name <- if ("gene_name" %in% colnames(transcripts)) {
      transcripts$gene_name
    } else {
      transcripts$gene_id
    }
    res$nmd_class <- orf_nmd_class(
      res,
      nmd_rule = nmd_rule,
      start_proximal = start_proximal,
      long_utr3 = long_utr3
    )
    res
  }
  ids <- transcripts$transcript_id
  if (
    !isTRUE(getOption("isoformic.orf_cache", TRUE)) ||
      !length(ids) ||
      anyNA(ids) ||
      anyDuplicated(ids) > 0L
  ) {
    return(compute(transcripts))
  }
  signature <- orf_table_signature(annot_dir, min_orf_length)
  stored <- read_orf_table(annot_dir, signature)
  if (is.null(stored)) {
    todo <- rep(TRUE, length(ids))
  } else {
    canonical <- unname(canonical_transcripts(transcripts)[transcripts$gene_id])
    hit <- match(ids, stored$transcript_id)
    valid <- (stored$canonical_transcript_id[hit] == canonical) %in% TRUE
    todo <- !valid | transcripts$gene_id %in% transcripts$gene_id[!valid]
  }
  if (any(todo)) {
    fresh <- compute(transcripts[todo, ])
    if (!is.null(stored) && !identical(colnames(stored), colnames(fresh))) {
      stored <- NULL
      if (!all(todo)) {
        fresh <- compute(transcripts)
        todo <- rep(TRUE, length(ids))
      }
    }
    res <- if (all(todo)) {
      fresh
    } else {
      both <- dplyr::bind_rows(stored[hit[!todo], ], fresh)
      both[match(ids, both$transcript_id), ]
    }
    if (orf_table_writable(annot_dir)) {
      # Only the rows of the canonical isoform of the whole annotation are
      # kept: a subset that lacks it would otherwise replace the rows that
      # every other object reads.
      of_annotation <- unname(canonical_transcripts(annotation())[
        fresh$gene_id
      ])
      keep <- fresh[
        (fresh$canonical_transcript_id == of_annotation) %in% TRUE,
      ]
      if (!nrow(keep)) {
        return(finish(res))
      }
      if (!is.null(stored)) {
        keep <- dplyr::bind_rows(
          stored[!stored$transcript_id %in% keep$transcript_id, ],
          keep
        )
      }
      write_orf_table(annot_dir, keep, signature)
    }
  } else {
    res <- stored[hit, ]
  }
  finish(res)
}

#' NMD class of the rows of an ORF table
#' @keywords internal
#' @noRd
orf_nmd_class <- function(orfs, nmd_rule, start_proximal, long_utr3) {
  has_orf <- orfs$orf_source != "none"
  nmd_class <- rep(NA_character_, length(orfs$orf_source))
  nmd_class[has_orf] <- "none"
  nmd_class[has_orf & is.na(orfs$stop_codon)] <- "non_stop"
  # A missing stop codon in a transcript whose 3' end is annotated as
  # incomplete (cds_end_NF / mRNA_end_NF) is not evidence of non-stop decay
  nmd_class[
    has_orf & is.na(orfs$stop_codon) & orfs$end_incomplete
  ] <- NA_character_
  ptc <- has_orf &
    !is.na(orfs$stop_to_last_junction) &
    orfs$stop_to_last_junction > nmd_rule
  nmd_class[ptc & orfs$orf_length < start_proximal] <- "ptc_start_proximal"
  nmd_class[ptc & orfs$orf_length >= start_proximal] <- "ptc"
  nmd_class[
    has_orf &
      nmd_class == "none" &
      !is.na(orfs$utr3_length) &
      orfs$utr3_length > long_utr3
  ] <- "long_3utr"
  nmd_class
}

#' Compute ORFs and sequence features for a transcript table
#' @keywords internal
#' @noRd
compute_transcript_orfs <- function(
  transcripts,
  exons,
  sequences,
  min_orf_length = 90L,
  nmd_rule = 50,
  start_proximal = 150,
  long_utr3 = Inf
) {
  tx <- transcripts
  n <- nrow(tx)
  for (col in c("cds_start", "cds_end", "cds_length")) {
    if (!col %in% colnames(tx)) {
      tx[[col]] <- NA_integer_
    }
  }
  if (!"strand" %in% colnames(tx)) {
    strand_by_tx <- exons[
      !duplicated(exons$transcript_id),
      c("transcript_id", "strand")
    ]
    tx <- dplyr::left_join(tx, strand_by_tx, by = "transcript_id")
  }
  seq <- sequences$sequence[match(tx$transcript_id, sequences$transcript_id)]
  seq[is.na(seq)] <- ""
  seq_len <- nchar(seq)
  has_seq <- seq_len > 0L

  ex <- exon_cum_table(exons, tx)
  tx_len <- stats::setNames(
    as.vector(rowsum(ex$ex_len, ex$transcript_id)),
    sort(unique(ex$transcript_id))
  )
  tx_length <- unname(tx_len[tx$transcript_id])
  is_last <- !duplicated(ex$transcript_id, fromLast = TRUE)
  last_len <- stats::setNames(ex$ex_len[is_last], ex$transcript_id[is_last])
  last_junction <- tx_length - unname(last_len[tx$transcript_id])
  n_exons <- unname(stats::setNames(
    ex$idx_in_tx[is_last],
    ex$transcript_id[is_last]
  )[
    tx$transcript_id
  ])
  length_mismatch <- has_seq & !is.na(tx_length) & seq_len != tx_length
  if (any(length_mismatch)) {
    cli::cli_warn(c(
      "!" = paste0(
        "{sum(length_mismatch)} transcript{?s} {?has/have} a sequence length ",
        "differing from the exon length; {?its/their} ORF{?s} {?is/are} skipped."
      )
    ))
    seq[length_mismatch] <- ""
    has_seq <- nzchar(seq)
  }

  # 1. Annotated complete CDS -----------------------------------------------
  tags <- if ("tags" %in% colnames(tx)) tx$tags else rep(NA_character_, n)
  tags[is.na(tags)] <- ""
  has_cds <- !is.na(tx$cds_length) & tx$cds_length > 0
  cds_complete <- has_cds & !grepl("cds_(start|end)_NF", tags)
  minus <- tx$strand == "-"
  cds_first_g <- ifelse(minus, tx$cds_end, tx$cds_start)
  cds_last_g <- ifelse(minus, tx$cds_start, tx$cds_end)
  # One DuckDB connection for the coordinate conversions below
  con <- duckdb_connect()
  cds_tx <- genomic_to_transcript_coord(
    ex,
    tx$transcript_id,
    cds_first_g,
    cds_last_g,
    con = con
  )
  orf_start <- rep(NA_real_, n)
  orf_end <- rep(NA_real_, n)
  orf_source <- rep("none", n)
  ann_ok <- has_seq & cds_complete & !is.na(cds_tx$first) & !is.na(cds_tx$last)
  orf_start[ann_ok] <- cds_tx$first[ann_ok]
  orf_end[ann_ok] <- cds_tx$last[ann_ok]
  orf_source[ann_ok] <- "annotation"
  # GENCODE excludes the stop codon from the CDS: extend when the next codon is a stop
  codon_at <- function(s, p) substring(s, p, p + 2L)
  ends_with_stop <- ann_ok & codon_at(seq, orf_end - 2) %in% stop_codons()
  next_is_stop <- ann_ok &
    !ends_with_stop &
    codon_at(seq, orf_end + 1) %in% stop_codons()
  orf_end[next_is_stop] <- orf_end[next_is_stop] + 3
  # The sequence is the ground truth: translate from the annotated start and
  # take the first in-frame stop, unless the annotation documents a reason
  # for a non-standard ORF (selenocysteine, ribosomal slippage, non-ATG start)
  stops <- find_stop_positions(seq)
  trusted <- grepl("seleno|ribosomal_slippage|non_ATG_start", tags)
  retranslate <- ann_ok & !trusted & codon_at(seq, orf_start) == "ATG"
  ann_end <- first_inframe_stop(stops, ifelse(retranslate, orf_start, NA_real_))
  annotation_cds_agrees <- rep(NA, n)
  annotation_cds_agrees[ann_ok] <- TRUE
  disagree <- retranslate & !is.na(ann_end) & ann_end != orf_end
  annotation_cds_agrees[disagree] <- FALSE
  orf_end[disagree] <- ann_end[disagree]

  # 2. Projection of the canonical start codon -----------------------------
  canonical <- canonical_transcripts(tx)
  canonical_id <- unname(canonical[tx$gene_id])
  can_idx <- match(canonical_id, tx$transcript_id)
  can_start_g <- cds_first_g[can_idx]
  can_start_g[!(cds_complete[can_idx] %in% TRUE)] <- NA_real_
  need <- has_seq & orf_source == "none" & !is.na(can_start_g)
  proj_pos <- rep(NA_real_, n)
  proj_pos[need] <- genomic_to_transcript_pos(
    ex,
    tx$transcript_id[need],
    can_start_g[need],
    con = con
  )
  proj_ok <- !is.na(proj_pos) & codon_at(seq, proj_pos) == "ATG"
  proj_end <- first_inframe_stop(stops, proj_pos)
  proj_end_eff <- ifelse(
    is.na(proj_end),
    proj_pos + floor((seq_len - proj_pos + 1) / 3) * 3 - 1,
    proj_end
  )
  proj_use <- proj_ok & (proj_end_eff - proj_pos + 1) >= min_orf_length
  orf_start[proj_use] <- proj_pos[proj_use]
  orf_end[proj_use] <- proj_end_eff[proj_use]
  orf_source[proj_use] <- "projected"

  # 3. Incomplete annotated CDS (cds_start_NF / cds_end_NF): the annotated
  #    span is kept as a partial ORF; a known stop codon still allows the NMD rule
  partial <- has_seq &
    orf_source == "none" &
    has_cds &
    !cds_complete &
    !is.na(cds_tx$first) &
    !is.na(cds_tx$last)
  orf_start[partial] <- cds_tx$first[partial]
  orf_end[partial] <- cds_tx$last[partial]
  orf_source[partial] <- "annotation_partial"
  partial_next_stop <- partial &
    !(codon_at(seq, orf_end - 2) %in% stop_codons()) &
    codon_at(seq, orf_end + 1) %in% stop_codons()
  orf_end[partial_next_stop] <- orf_end[partial_next_stop] + 3

  # 4. Longest ORF (also the basis of the coding potential) ----------------
  longest <- longest_orfs(seq, stops, min_orf_length = min_orf_length)
  use_longest <- has_seq & orf_source == "none" & !is.na(longest$start)
  orf_start[use_longest] <- longest$start[use_longest]
  orf_end[use_longest] <- longest$end[use_longest]
  orf_source[use_longest] <- "longest"

  # Derived features --------------------------------------------------------
  has_orf <- orf_source != "none"
  stop_codon <- ifelse(has_orf, codon_at(seq, orf_end - 2), NA_character_)
  stop_codon[!stop_codon %in% stop_codons()] <- NA_character_
  start_codon <- ifelse(has_orf, codon_at(seq, orf_start), NA_character_)
  orf_length <- ifelse(has_orf, orf_end - orf_start + 1, NA_real_)
  protein_length <- ifelse(
    has_orf,
    floor((orf_length - ifelse(is.na(stop_codon), 0, 3)) / 3),
    NA_real_
  )
  utr5_length <- ifelse(has_orf, orf_start - 1, NA_real_)
  utr3_length <- ifelse(has_orf, tx_length - orf_end, NA_real_)
  stop_to_last_junction <- ifelse(
    has_orf & n_exons > 1L & !is.na(stop_codon),
    last_junction - orf_end,
    NA_real_
  )
  end_incomplete <- grepl("cds_end_NF|mRNA_end_NF", tags)
  nmd_class <- orf_nmd_class(
    list(
      orf_source = orf_source,
      stop_codon = stop_codon,
      end_incomplete = end_incomplete,
      stop_to_last_junction = stop_to_last_junction,
      orf_length = orf_length,
      utr3_length = utr3_length
    ),
    nmd_rule = nmd_rule,
    start_proximal = start_proximal,
    long_utr3 = long_utr3
  )

  uorfs <- count_uorfs(seq, stops, orf_start)

  orf_start_g <- transcript_to_genomic_coord(
    ex,
    tx$transcript_id,
    orf_start,
    con = con
  )
  stop_first <- ifelse(is.na(stop_codon), NA_real_, orf_end - 2)
  orf_stop_g <- transcript_to_genomic_coord(
    ex,
    tx$transcript_id,
    stop_first,
    con = con
  )
  orf_end_g <- transcript_to_genomic_coord(
    ex,
    tx$transcript_id,
    orf_end,
    con = con
  )
  can_orf_start_g <- orf_start_g[can_idx]
  can_stop_g <- orf_stop_g[can_idx]
  start_same <- ifelse(
    has_orf & !is.na(can_orf_start_g),
    orf_start_g == can_orf_start_g,
    NA
  )
  stop_same <- ifelse(
    has_orf & !is.na(can_stop_g) & !is.na(orf_stop_g),
    orf_stop_g == can_stop_g,
    NA
  )
  # Frame of this ORF's stop codon within the canonical transcript
  can_stop_tx <- genomic_to_transcript_pos(
    ex,
    canonical_id,
    orf_stop_g,
    con = con
  )
  can_orf_start_tx <- orf_start[can_idx]
  frame_vs_canonical <- rep(NA_character_, n)
  ok_frame <- has_orf & !is.na(can_stop_tx) & !is.na(can_orf_start_tx)
  frame_vs_canonical[ok_frame] <- ifelse(
    (can_stop_tx[ok_frame] - can_orf_start_tx[ok_frame]) %% 3 == 0,
    "in_frame",
    "frameshift"
  )
  novel <- has_orf & !is.na(can_orf_start_tx) & is.na(can_stop_tx)
  frame_vs_canonical[novel] <- "novel_sequence"
  frame_vs_canonical[
    has_orf & (tx$transcript_id == canonical_id) %in% TRUE
  ] <- "in_frame"

  potential <- coding_potential_scores(seq, longest)

  tibble::tibble(
    transcript_id = tx$transcript_id,
    transcript_name = if ("transcript_name" %in% colnames(tx)) {
      tx$transcript_name
    } else {
      tx$transcript_id
    },
    gene_id = tx$gene_id,
    gene_name = if ("gene_name" %in% colnames(tx)) tx$gene_name else tx$gene_id,
    has_sequence = has_seq,
    orf_source = orf_source,
    annotation_cds_agrees = annotation_cds_agrees,
    orf_tx_start = orf_start,
    orf_tx_end = orf_end,
    orf_length = orf_length,
    protein_length = protein_length,
    start_codon = start_codon,
    stop_codon = stop_codon,
    orf_genomic_start = orf_start_g,
    orf_genomic_end = orf_end_g,
    utr5_length = utr5_length,
    utr3_length = utr3_length,
    stop_to_last_junction = stop_to_last_junction,
    nmd_class = nmd_class,
    end_incomplete = end_incomplete,
    n_uorf = uorfs$n_uorf,
    n_overlapping_uorf = uorfs$n_overlapping_uorf,
    canonical_transcript_id = canonical_id,
    start_same_as_canonical = start_same,
    stop_same_as_canonical = stop_same,
    frame_vs_canonical = frame_vs_canonical,
    longest_orf_length = longest$length,
    orf_coverage = potential$orf_coverage,
    fickett_score = potential$fickett_score,
    hexamer_score = potential$hexamer_score,
    coding_probability = potential$coding_probability
  )
}

#' Positions of all stop codons (any frame) in each sequence
#'
#' Stop codons never overlap each other, so a single non-overlapping regex
#' scan finds them all.
#'
#' @keywords internal
#' @noRd
find_stop_positions <- function(seq) {
  res <- gregexpr("TAA|TAG|TGA", seq, perl = TRUE)
  lapply(res, function(m) {
    m <- as.integer(m)
    m[m > 0L]
  })
}

#' First stop codon in frame with and downstream of `start` (position of its
#' first base plus 2, i.e. the last base of the ORF), `NA` when none
#' @keywords internal
#' @noRd
first_inframe_stop <- function(stops, start) {
  out <- rep(NA_real_, length(start))
  idx <- which(!is.na(start))
  for (i in idx) {
    s <- stops[[i]]
    s <- s[s > start[[i]] & (s - start[[i]]) %% 3 == 0]
    if (length(s)) {
      out[[i]] <- s[[1L]] + 2
    }
  }
  out
}

#' Longest ATG-to-stop ORF per sequence
#'
#' Returns `start`, `end` (last base of the stop codon, or of the last full
#' codon when the ORF is open-ended) and `length`; `NA` when no ORF reaches
#' `min_orf_length`. Open-ended ORFs (no in-frame stop) are considered.
#'
#' @keywords internal
#' @noRd
longest_orfs <- function(seq, stops, min_orf_length = 90L) {
  n <- length(seq)
  out <- list(
    start = rep(NA_real_, n),
    end = rep(NA_real_, n),
    length = rep(NA_real_, n)
  )
  atgs <- gregexpr("ATG", seq, fixed = TRUE)
  seq_len <- nchar(seq)
  for (i in seq_len(n)) {
    a <- as.integer(atgs[[i]])
    a <- a[a > 0L]
    if (!length(a)) {
      next
    }
    s <- stops[[i]]
    # ATGs ordered by frame (0, 1, 2), then by position, as the ties of the
    # longest ORF are broken; a stop codon and an ATG never start at the same
    # base, so the next stop of the same frame is the first larger key
    frame <- a %% 3L
    ord <- order(frame, a)
    a <- a[ord]
    frame <- frame[ord]
    span <- seq_len[[i]] + 3
    s_key <- sort(s %% 3L * span + s)
    nxt_idx <- findInterval(frame * span + a, s_key) + 1L
    nxt_key <- s_key[nxt_idx]
    # Open-ended (no in-frame stop) when there is no larger key or the next
    # one is a stop of another frame
    open <- is.na(nxt_key) | nxt_key %/% span != frame
    end <- nxt_key - frame * span + 2
    end[open] <- a[open] + floor((seq_len[[i]] - a[open] + 1) / 3) * 3 - 1
    # Keep only the first ATG of each ORF (same stop => same ORF)
    keep <- !duplicated(end)
    len <- end[keep] - a[keep] + 1
    j <- which.max(len)
    if (len[[j]] > 0 && len[[j]] >= min_orf_length) {
      out$start[[i]] <- a[keep][[j]]
      out$end[[i]] <- end[keep][[j]]
      out$length[[i]] <- len[[j]]
    }
  }
  out
}

#' Count uORFs in the 5' UTR upstream of `orf_start`
#'
#' A uORF is an ATG upstream of the main start with an in-frame stop that
#' ends before the main start; an overlapping uORF is an out-of-frame
#' upstream ATG whose first in-frame stop lies at or after the main start.
#' In-frame upstream ATGs without an intervening stop are N-terminal
#' extensions and are not counted.
#'
#' @keywords internal
#' @noRd
count_uorfs <- function(seq, stops, orf_start, min_uorf_length = 9L) {
  n <- length(seq)
  n_uorf <- rep(NA_integer_, n)
  n_over <- rep(NA_integer_, n)
  idx <- which(!is.na(orf_start) & orf_start > 1)
  utr <- substring(seq[idx], 1L, orf_start[idx] - 1)
  atgs <- gregexpr("ATG", utr, fixed = TRUE)
  for (k in seq_along(idx)) {
    i <- idx[[k]]
    a <- as.integer(atgs[[k]])
    a <- a[a > 0L]
    if (!length(a)) {
      n_uorf[[i]] <- 0L
      n_over[[i]] <- 0L
      next
    }
    s <- stops[[i]]
    p <- orf_start[[i]]
    # Last base of the first in-frame stop after each ATG, frame by frame
    stop_end <- rep(NA_real_, length(a))
    a_frame <- a %% 3L
    s_frame <- s %% 3L
    for (f in unique(a_frame)) {
      in_f <- which(a_frame == f)
      sf <- s[s_frame == f]
      nxt <- findInterval(a[in_f], sf) + 1L
      found <- nxt <= length(sf)
      stop_end[in_f[found]] <- sf[nxt[found]] + 2
    }
    complete <- !is.na(stop_end) &
      stop_end < p &
      (stop_end - a + 1) >= min_uorf_length
    in_frame <- (p - a) %% 3 == 0
    overlapping <- !in_frame & (is.na(stop_end) | stop_end >= p)
    n_uorf[[i]] <- sum(complete)
    n_over[[i]] <- sum(overlapping)
  }
  list(n_uorf = n_uorf, n_overlapping_uorf = n_over)
}

# Coding potential -----------------------------------------------------------

#' @rdname transcript_orfs
#' @param coding_cutoff Coding probability above which a transcript is called
#'   coding (default 0.364).
#' @export
coding_potential <- S7::new_generic(
  "coding_potential",
  "self",
  function(
    self,
    gene_name = NULL,
    min_orf_length = 90L,
    coding_cutoff = 0.364,
    ...
  ) {
    S7::S7_dispatch()
  }
)

S7::method(coding_potential, IsoformicExperiment) <- function(
  self,
  gene_name = NULL,
  min_orf_length = 90L,
  coding_cutoff = 0.364,
  ...
) {
  orfs <- transcript_orfs(
    self,
    gene_name = gene_name,
    min_orf_length = min_orf_length
  )
  select_coding_cols(orfs, coding_cutoff)
}

S7::method(coding_potential, S7::class_character) <- function(
  self,
  gene_name = NULL,
  min_orf_length = 90L,
  coding_cutoff = 0.364,
  ...
) {
  orfs <- transcript_orfs(
    self,
    gene_name = gene_name,
    min_orf_length = min_orf_length
  )
  select_coding_cols(orfs, coding_cutoff)
}

select_coding_cols <- function(orfs, coding_cutoff) {
  res <- orfs[, c(
    "transcript_id",
    "transcript_name",
    "gene_id",
    "gene_name",
    "longest_orf_length",
    "orf_coverage",
    "fickett_score",
    "hexamer_score",
    "coding_probability"
  )]
  res$is_coding <- !is.na(res$coding_probability) &
    res$coding_probability > coding_cutoff
  res
}

#' Coding potential scores of sequences given their longest ORFs
#' @keywords internal
#' @noRd
coding_potential_scores <- function(seq, longest) {
  seq_len <- nchar(seq)
  raw <- coding_potential_scores_raw(seq, longest)
  fickett <- raw$fickett_score
  hexamer <- raw$hexamer_score
  coverage <- raw$orf_coverage
  orf_len <- ifelse(is.na(longest$length), 0, longest$length)
  model <- coding_model()
  eta <- model$intercept +
    model$log_orf_length * log1p(orf_len) +
    model$orf_coverage * coverage +
    model$fickett_score * fickett +
    model$hexamer_score * hexamer
  prob <- 1 / (1 + exp(-eta))
  prob[seq_len == 0L] <- NA_real_
  fickett[seq_len == 0L] <- NA_real_
  hexamer[seq_len == 0L] <- NA_real_
  coverage[seq_len == 0L] <- NA_real_
  list(
    orf_coverage = coverage,
    fickett_score = fickett,
    hexamer_score = hexamer,
    coding_probability = prob
  )
}

#' Fickett TESTCODE score (Fickett 1982), as implemented in CPAT
#'
#' Combines the position asymmetry of each base over the three codon
#' positions with the base composition, through the published lookup tables.
#'
#' @keywords internal
#' @noRd
fickett_score <- function(seq) {
  position_prob <- list(
    A = c(0.94, 0.68, 0.84, 0.93, 0.58, 0.68, 0.45, 0.34, 0.20, 0.22),
    C = c(0.80, 0.70, 0.70, 0.81, 0.66, 0.48, 0.51, 0.33, 0.30, 0.23),
    G = c(0.90, 0.88, 0.74, 0.64, 0.53, 0.48, 0.27, 0.16, 0.08, 0.08),
    T = c(0.97, 0.97, 0.91, 0.68, 0.69, 0.44, 0.54, 0.20, 0.09, 0.09)
  )
  position_weight <- c(A = 0.26, C = 0.18, G = 0.31, T = 0.33)
  position_para <- c(1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3, 1.2, 1.1, 0.0)
  content_prob <- list(
    A = c(0.28, 0.49, 0.44, 0.55, 0.62, 0.49, 0.54, 0.52, 0.36, 0.51),
    C = c(0.82, 0.64, 0.51, 0.64, 0.59, 0.59, 0.56, 0.49, 0.26, 0.36),
    G = c(0.40, 0.54, 0.47, 0.64, 0.64, 0.73, 0.41, 0.41, 0.33, 0.29),
    T = c(0.28, 0.24, 0.39, 0.40, 0.55, 0.75, 0.56, 0.69, 0.51, 0.58)
  )
  content_weight <- c(A = 0.11, C = 0.12, G = 0.15, T = 0.14)
  content_para <- c(0.33, 0.31, 0.29, 0.27, 0.25, 0.23, 0.21, 0.17, 0.17, 0)
  bases <- c("A", "C", "G", "T")
  lookup <- function(value, para, prob) {
    i <- which(value >= para)[1L]
    if (is.na(i)) prob[[length(prob)]] else prob[[i]]
  }
  # Bin of each character (by code point): 1 to 4 for A, C, G and T; any
  # other character falls outside the 12 bins (4 bases times 3 codon
  # positions) and is not counted
  base_bin <- rep(13L, 256L)
  base_bin[utf8ToInt("ACGT")] <- 1:4
  vapply(
    seq,
    function(s) {
      n <- nchar(s)
      if (n < 3L) {
        return(0)
      }
      # Code points, not bytes, so that positions match nchar(); a code
      # point above 255 indexes past base_bin and gives NA, not counted
      codes <- utf8ToInt(enc2utf8(s))
      bins <- base_bin[codes] + rep_len(c(0L, 4L, 8L), length(codes))
      # Rows are the bases, columns the codon positions
      counts <- matrix(tabulate(bins, 12L), nrow = 4L)
      score <- 0
      for (k in seq_along(bases)) {
        b <- bases[[k]]
        asym <- max(counts[k, ]) / (min(counts[k, ]) + 1)
        comp <- sum(counts[k, ]) / n
        score <- score +
          lookup(asym, position_para, position_prob[[b]]) *
            position_weight[[b]] +
          lookup(comp, content_para, content_prob[[b]]) * content_weight[[b]]
      }
      score
    },
    numeric(1L),
    USE.NAMES = FALSE
  )
}

#' Mean in-frame hexamer log-odds (coding vs non-coding) of ORF sequences
#' @keywords internal
#' @noRd
hexamer_score <- function(orf_seq) {
  # Log-odds indexed by the hexamer read as a base-4 number (A = 0, C = 1,
  # G = 2, T = 3, first base most significant) plus 1; a hexamer with any
  # other character, or missing from the table, gets NA and is left out
  bases <- c("A", "C", "G", "T")
  grid <- expand.grid(rep(list(bases), 6L), stringsAsFactors = FALSE)
  log_odds <- unname(hexamer_table()[do.call(paste0, rev(grid))])
  base_code <- rep(NA_integer_, 256L)
  base_code[utf8ToInt("ACGT")] <- 0:3
  weights <- 4L^(5:0)
  vapply(
    orf_seq,
    function(s) {
      n <- nchar(s)
      if (n < 6L) {
        return(0)
      }
      # Code points, not bytes, so that positions match nchar(); a code
      # point above 255 indexes past base_code and gives NA
      code <- base_code[utf8ToInt(enc2utf8(s))]
      starts <- seq.int(1L, n - 5L, by = 3L)
      idx <- 1L
      for (k in 0:5) {
        idx <- idx + weights[[k + 1L]] * code[starts + k]
      }
      v <- log_odds[idx]
      v <- v[!is.na(v)]
      if (length(v)) mean(v) else 0
    },
    numeric(1L),
    USE.NAMES = FALSE
  )
}

#' Frozen hexamer log-odds table (shipped in inst/extdata/coding_model)
#' @keywords internal
#' @noRd
hexamer_table <- function() {
  if (is.null(the_coding_model$hexamers)) {
    path <- system.file(
      "extdata",
      "coding_model",
      "hexamer_logodds.parquet",
      package = "isoformic"
    )
    tbl <- read_parquet(path)
    the_coding_model$hexamers <- stats::setNames(tbl$log_odds, tbl$hexamer)
  }
  the_coding_model$hexamers
}

#' The coding potential model in use in this session
#'
#' The shipped one, read when it is needed, or that of `build_coding_model()`.
#' It is not in `annotation_cache`, because `clear_cache()` empties that.
#' @keywords internal
#' @noRd
the_coding_model <- new.env(parent = emptyenv())

#' Frozen logistic model coefficients (shipped in inst/extdata/coding_model)
#' @keywords internal
#' @noRd
coding_model <- function() {
  if (is.null(the_coding_model$coefficients)) {
    path <- system.file(
      "extdata",
      "coding_model",
      "coding_model_coefficients.parquet",
      package = "isoformic"
    )
    tbl <- read_parquet(path)
    the_coding_model$coefficients <- as.list(stats::setNames(
      tbl$estimate,
      tbl$term
    ))
  }
  the_coding_model$coefficients
}

#' Signature of the coding potential model in use
#'
#' The model can change in a session (see [build_coding_model()]), and the
#' results that depend on it with it.
#' @keywords internal
#' @noRd
coding_model_signature <- function() {
  rlang::hash(list(coding_model(), hexamer_table()))
}

#' Train the Coding Potential Model
#'
#' Builds the hexamer log-odds table and the logistic regression used by
#' [coding_potential()] from a set of coding ORF sequences and non-coding
#' transcript sequences, and writes both as Parquet files. The shipped model
#' was trained on GENCODE 50 human protein-coding CDS versus lncRNA
#' transcripts by `data-raw/build_coding_model.R`; rerun that script to
#' refresh it for a new GENCODE release or another organism.
#'
#' The new model replaces the shipped one for the rest of the R session: start
#' a new session to use the shipped one again. When the training fails, the
#' model in use stays and no file is written.
#'
#' @param coding_cds Character vector of CDS sequences (start to stop codon),
#'   used to build the hexamer table.
#' @param coding Character vector of full-length coding transcript
#'   sequences (mRNAs), the positive class of the logistic model.
#' @param noncoding Character vector of non-coding transcript sequences, the
#'   negative class (and the hexamer background).
#' @param output_dir Directory receiving `hexamer_logodds.parquet` and
#'   `coding_model_coefficients.parquet`.
#' @param min_orf_length Minimum ORF length used when scoring the training
#'   sequences.
#' @param pseudocount Pseudocount added to hexamer counts.
#'
#' @returns A list with the hexamer table, the fitted `glm` and the training
#'   accuracy, invisibly.
#'
#' @examples
#' \dontrun{
#' build_coding_model(cds_sequences, mrna_sequences, lncrna_sequences, output_dir = "coding_model")
#' }
#'
#' @export
build_coding_model <- function(
  coding_cds,
  coding,
  noncoding,
  output_dir,
  min_orf_length = 90L,
  pseudocount = 1
) {
  check_string(output_dir)
  fs::dir_create(output_dir)
  coding_cds <- toupper(coding_cds)
  coding <- toupper(coding)
  noncoding <- toupper(noncoding)
  hex_counts <- function(seqs, step) {
    counts <- integer()
    for (s in seqs) {
      n <- nchar(s)
      if (n < 6L) {
        next
      }
      starts <- seq.int(1L, n - 5L, by = step)
      hex <- substring(s, starts, starts + 5L)
      tab <- table(hex)
      counts[names(tab)] <- ifelse(
        is.na(counts[names(tab)]),
        0L,
        counts[names(tab)]
      ) +
        as.integer(tab)
    }
    counts
  }
  all_hex <- do.call(
    paste0,
    expand.grid(rep(list(c("A", "C", "G", "T")), 6L), stringsAsFactors = FALSE)
  )
  cod <- hex_counts(coding_cds, step = 3L)
  non <- hex_counts(noncoding, step = 1L)
  cod_v <- ifelse(is.na(cod[all_hex]), 0, cod[all_hex]) + pseudocount
  non_v <- ifelse(is.na(non[all_hex]), 0, non[all_hex]) + pseudocount
  log_odds <- log(cod_v / sum(cod_v)) - log(non_v / sum(non_v))
  hex_tbl <- tibble::tibble(hexamer = all_hex, log_odds = unname(log_odds))
  # The features are scored with the new hexamers; both parts of the model go
  # back to what they were unless the fit works
  previous <- as.list(the_coding_model)
  trained <- FALSE
  on.exit(
    if (!trained) {
      rm(list = ls(the_coding_model), envir = the_coding_model)
      list2env(previous, envir = the_coding_model)
    },
    add = TRUE
  )
  the_coding_model$hexamers <- stats::setNames(
    hex_tbl$log_odds,
    hex_tbl$hexamer
  )
  features <- function(seqs) {
    stops <- find_stop_positions(seqs)
    longest <- longest_orfs(seqs, stops, min_orf_length = min_orf_length)
    sc <- coding_potential_scores_raw(seqs, longest)
    tibble::tibble(
      log_orf_length = log1p(ifelse(is.na(longest$length), 0, longest$length)),
      orf_coverage = sc$orf_coverage,
      fickett_score = sc$fickett_score,
      hexamer_score = sc$hexamer_score
    )
  }
  train <- dplyr::bind_rows(features(coding), features(noncoding))
  train$coding <- rep(c(1L, 0L), c(length(coding), length(noncoding)))
  fit <- stats::glm(
    coding ~ log_orf_length + orf_coverage + fickett_score + hexamer_score,
    data = train,
    family = stats::binomial()
  )
  coefs <- stats::coef(fit)
  names(coefs)[names(coefs) == "(Intercept)"] <- "intercept"
  coef_tbl <- tibble::tibble(term = names(coefs), estimate = unname(coefs))
  write_parquet(hex_tbl, fs::path(output_dir, "hexamer_logodds.parquet"))
  write_parquet(
    coef_tbl,
    fs::path(output_dir, "coding_model_coefficients.parquet")
  )
  the_coding_model$coefficients <- as.list(coefs)
  trained <- TRUE
  pred <- stats::predict(fit, type = "response") > 0.5
  accuracy <- mean(pred == (train$coding == 1L))
  cli::cli_inform(c(
    v = "Coding model written to {.path {output_dir}} (training accuracy {round(accuracy, 3)})."
  ))
  invisible(list(hexamers = hex_tbl, model = fit, accuracy = accuracy))
}

#' Raw coding potential features without the logistic model
#' @keywords internal
#' @noRd
coding_potential_scores_raw <- function(seq, longest) {
  seq_len <- nchar(seq)
  has_orf <- !is.na(longest$start)
  orf_seq <- rep("", length(seq))
  orf_seq[has_orf] <- substring(
    seq[has_orf],
    longest$start[has_orf],
    longest$end[has_orf]
  )
  list(
    orf_coverage = ifelse(has_orf, longest$length / seq_len, 0),
    fickett_score = fickett_score(ifelse(has_orf, orf_seq, seq)),
    hexamer_score = hexamer_score(orf_seq)
  )
}
