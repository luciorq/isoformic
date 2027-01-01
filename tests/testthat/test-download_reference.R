# All network access is mocked: `list_remote_dir()` returns canned listings, no
# server sends parts of a file (`remote_file()`), and `utils::download.file()`
# finds the files of these listings and no others, and writes a small gzip file.

gencode_human_listing <- c(
  "GRCh38.p14.genome.fa.gz",
  "GRCh38.primary_assembly.genome.fa.gz",
  "gencode.v50.annotation.gff3.gz",
  "gencode.v50.annotation.gtf.gz",
  "gencode.v50.basic.annotation.gff3.gz",
  "gencode.v50.chr_patch_hapl_scaff.annotation.gff3.gz",
  "gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz",
  "gencode.v50.primary_assembly.annotation.gff3.gz",
  "gencode.v50.pc_transcripts.fa.gz",
  "gencode.v50.transcripts.fa.gz"
)

mock_listing <- function(listings) {
  function(url, ...) {
    for (nm in names(listings)) {
      if (identical(url, nm)) {
        return(listings[[nm]])
      }
    }
    NULL
  }
}

mock_download_ok <- function(url, destfile, ..., text = "content") {
  con <- gzfile(destfile, open = "w")
  on.exit(close(con))
  writeLines(text, con)
  0L
}

# As `utils::download.file()` fails: with a warning that names the status, and an
# error
stop_as_url <- function(url, reason) {
  warning("cannot open URL '", url, "': ", reason)
  stop("cannot open URL '", url, "'", call. = FALSE)
}

mock_answer <- function(listings) {
  function(url, ...) {
    dir <- sub("^http:", "https:", paste0(dirname(url), "/"))
    files <- listings[[dir]]
    if (length(listings) && !basename(url) %in% files) {
      stop_as_url(url, "HTTP status was '404 Not Found'")
    }
    invisible(TRUE)
  }
}

# Attempts of a request that keeps failing
all_attempts <- function() {
  length(the_network$waits) + 1L
}

# New attempts of a failed request start at once
local_no_waits <- function(envir = parent.frame()) {
  waits <- the_network$waits
  the_network$waits <- numeric(length(waits))
  withr::defer(assign("waits", waits, envir = the_network), envir = envir)
}

# Every request fails for the same reason, without an HTTP status
local_server_down <- function(
  reason = "status was 'Could not connect to server'",
  envir = parent.frame()
) {
  testthat::local_mocked_bindings(
    list_remote_dir = function(...) structure(character(), failure = reason),
    remote_headers = function(url, ...) stop_as_url(url, reason),
    transfer = function(url, ...) stop_as_url(url, reason),
    .env = envir
  )
}

local_offline <- function(envir = parent.frame()) {
  local_no_waits(envir = envir)
  local_server_down("status was 'Could not resolve hostname'", envir = envir)
}

local_download_mocks <- function(
  listings,
  download = mock_download_ok,
  envir = parent.frame()
) {
  local_no_waits(envir = envir)
  answer <- mock_answer(listings)
  testthat::local_mocked_bindings(
    list_remote_dir = mock_listing(listings),
    remote_headers = function(...) NULL,
    .env = envir
  )
  testthat::local_mocked_bindings(
    download.file = function(url, ...) {
      answer(url)
      download(url, ...)
    },
    .package = "utils",
    .env = envir
  )
}


testthat::test_that("download_reference aborts without internet", {
  local_offline()
  testthat::expect_error(
    suppressMessages(download_reference(output_path = withr::local_tempdir())),
    class = "isoformic_download_reference_no_internet_error"
  )
})

testthat::test_that("download_reference discovers GENCODE files from the release listing", {
  local_download_mocks(rlang::list2(
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/" = gencode_human_listing
  ))
  out <- withr::local_tempdir()
  # The "Downloading" message comes first and is not under test
  suppressMessages(testthat::expect_message(
    res <- download_reference(version = 50, output_path = out),
    "successfully downloaded"
  ))
  testthat::expect_equal(
    fs::path_file(res),
    "gencode.v50.chr_patch_hapl_scaff.annotation.gff3.gz"
  )
  testthat::expect_true(fs::file_exists(res))
  testthat::expect_length(fs::dir_ls(out), 1L)

  testthat::expect_message(
    download_reference(version = "50", output_path = out),
    "already exists"
  )

  res_chr <- suppressMessages(download_reference(
    version = "50",
    file_type = "gtf",
    region = "chr",
    output_path = out
  ))
  testthat::expect_equal(
    fs::path_file(res_chr),
    "gencode.v50.annotation.gtf.gz"
  )
  res_pri <- suppressMessages(download_reference(
    version = "50",
    file_type = "gff",
    region = "primary",
    output_path = out
  ))
  testthat::expect_equal(
    fs::path_file(res_pri),
    "gencode.v50.primary_assembly.annotation.gff3.gz"
  )
  res_fa <- suppressMessages(download_reference(
    version = "50",
    file_type = "fasta",
    output_path = out
  ))
  testthat::expect_equal(fs::path_file(res_fa), "gencode.v50.transcripts.fa.gz")
  res_genome <- suppressMessages(download_reference(
    version = "50",
    file_type = "genome_fasta",
    output_path = out
  ))
  testthat::expect_equal(fs::path_file(res_genome), "GRCh38.p14.genome.fa.gz")
  res_genome_pri <- suppressMessages(download_reference(
    version = "50",
    file_type = "genome_fasta",
    region = "primary",
    output_path = out
  ))
  testthat::expect_equal(
    fs::path_file(res_genome_pri),
    "GRCh38.primary_assembly.genome.fa.gz"
  )
})

testthat::test_that("future releases and genome patches work without hardcoded names", {
  listing <- c(
    "GRCh38.p16.genome.fa.gz",
    "gencode.v57.chr_patch_hapl_scaff.annotation.gff3.gz",
    "gencode.v57.transcripts.fa.gz"
  )
  local_download_mocks(rlang::list2(
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_57/" = listing
  ))
  out <- withr::local_tempdir()
  res <- suppressMessages(download_reference(
    version = "57",
    file_type = "genome_fasta",
    output_path = out
  ))
  testthat::expect_equal(fs::path_file(res), "GRCh38.p16.genome.fa.gz")
  res_gff <- suppressMessages(download_reference(
    version = "v57",
    output_path = out
  ))
  testthat::expect_match(
    res_gff,
    "gencode.v57.chr_patch_hapl_scaff.annotation.gff3.gz$"
  )
})

testthat::test_that("mouse versions are normalised to M releases", {
  listing <- c(
    "GRCm39.genome.fa.gz",
    "gencode.vM39.chr_patch_hapl_scaff.annotation.gff3.gz"
  )
  local_download_mocks(rlang::list2(
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/" = listing
  ))
  out <- withr::local_tempdir()
  res <- suppressMessages(download_reference(
    version = "39",
    organism = "mouse",
    output_path = out
  ))
  testthat::expect_match(
    res,
    "gencode.vM39.chr_patch_hapl_scaff.annotation.gff3.gz$"
  )
  res2 <- suppressMessages(download_reference(
    version = "M39",
    organism = "mouse",
    file_type = "genome_fasta",
    output_path = out
  ))
  testthat::expect_match(res2, "GRCm39.genome.fa.gz$")
  testthat::expect_error(
    suppressMessages(download_reference(
      version = "M39",
      organism = "human",
      output_path = out
    )),
    class = "isoformic_download_reference_unsupported_version_error"
  )
  testthat::expect_error(
    suppressMessages(download_reference(version = "latest", output_path = out)),
    class = "isoformic_download_reference_unsupported_version_error"
  )
})

testthat::test_that("missing releases and files give specific errors", {
  local_download_mocks(rlang::list2(
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/" = c(
      "release_47",
      "release_48",
      "release_50",
      "release_50",
      "latest_release"
    ),
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/" = gencode_human_listing
  ))
  out <- withr::local_tempdir()
  err <- testthat::expect_error(
    suppressMessages(download_reference(version = "999", output_path = out)),
    class = "isoformic_download_reference_release_not_found_error"
  )
  testthat::expect_match(conditionMessage(err), "release_50")
  err2 <- testthat::expect_error(
    suppressMessages(download_reference(
      version = "50",
      file_type = "gtf",
      region = "primary",
      output_path = out
    )),
    class = "isoformic_download_reference_file_not_found_error"
  )
  testthat::expect_match(
    conditionMessage(err2),
    "gencode.v50.annotation.gtf.gz"
  )
})

testthat::test_that("failed or empty downloads are reported and leave no partial file", {
  local_download_mocks(
    rlang::list2(
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/" = gencode_human_listing
    ),
    download = function(url, destfile, ...) {
      stop("connection reset", call. = FALSE)
    }
  )
  out <- withr::local_tempdir()
  err <- testthat::expect_error(
    suppressMessages(download_reference(version = "50", output_path = out)),
    class = "isoformic_download_reference_error"
  )
  testthat::expect_match(conditionMessage(err), "connection reset")
  testthat::expect_length(fs::dir_ls(out), 0L)

  local_download_mocks(
    rlang::list2(
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/" = gencode_human_listing
    ),
    download = function(url, destfile, ...) {
      file.create(destfile)
      0L
    }
  )
  testthat::expect_error(
    suppressMessages(download_reference(version = "50", output_path = out)),
    class = "isoformic_download_reference_error"
  )
  testthat::expect_length(fs::dir_ls(out), 0L)
})

testthat::test_that("download_reference resolves T2T-CHM13 (NCBI RefSeq) files", {
  listing <- paste0(
    "GCF_009914755.1_T2T-CHM13v2.0",
    c(
      "_genomic.gff.gz",
      "_genomic.gtf.gz",
      "_rna.fna.gz",
      "_genomic.fna.gz",
      "_protein.faa.gz"
    )
  )
  captured <- new.env(parent = emptyenv())
  captured$value <- NULL
  local_download_mocks(
    rlang::list2(
      "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/" = "GCF_009914755.1_T2T-CHM13v2.0",
      "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/" = listing
    ),
    download = function(url, destfile, ...) {
      captured$value <- url
      mock_download_ok(url, destfile)
    }
  )
  out <- withr::local_tempdir()
  res <- suppressMessages(download_reference(
    reference = "t2t",
    file_type = "gff",
    output_path = out
  ))
  testthat::expect_match(
    captured$value,
    "GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz$"
  )
  testthat::expect_match(res, "_genomic.gff.gz$")
  suppressMessages(download_reference(
    reference = "t2t",
    file_type = "fasta",
    output_path = out
  ))
  testthat::expect_match(captured$value, "_rna.fna.gz$")
  suppressMessages(download_reference(
    reference = "t2t",
    file_type = "genome_fasta",
    output_path = out
  ))
  testthat::expect_match(captured$value, "_genomic.fna.gz$")
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "t2t",
      organism = "mouse",
      output_path = out
    )),
    class = "isoformic_download_reference_unsupported_version_error"
  )
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "t2t",
      version = "1.1",
      output_path = out
    )),
    class = "isoformic_download_reference_unsupported_version_error"
  )
})

testthat::test_that("list_remote_dir parses HTML indexes and returns NULL on failure", {
  html <- c(
    "<html><body><a href=\"../\">..</a>",
    "<a href=\"release_50/\">release_50/</a>",
    "<a href=\"gencode.v50.transcripts.fa.gz\">gencode.v50.transcripts.fa.gz</a>",
    "<a href=\"?C=N;O=D\">Name</a></body></html>"
  )
  tmp <- withr::local_tempfile(lines = html, fileext = ".html")
  res <- list_remote_dir(paste0("file://", tmp))
  testthat::expect_equal(res, c("release_50", "gencode.v50.transcripts.fa.gz"))
  testthat::expect_null(list_remote_dir("file:///no/such/dir/index.html"))
})

testthat::test_that("download_reference resolves Ensembl, NCBI accession and MANE files", {
  ens_dir <- "https://ftp.ensembl.org/pub/current_gff3/homo_sapiens/"
  ens_rel <- "https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/"
  plants <- "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/"
  plants_gff <- paste0(plants, "current/gff3/arabidopsis_thaliana/")
  plants_cdna <- paste0(plants, "release-62/fasta/arabidopsis_thaliana/cdna/")
  ncbi_parent <- "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/"
  ncbi_dir <- paste0(ncbi_parent, "GCF_000001405.40_GRCh38.p14/")
  mane_cur <- "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/"
  captured <- new.env(parent = emptyenv())
  captured$value <- NULL
  local_download_mocks(
    rlang::list2(
      !!ens_dir := c(
        "Homo_sapiens.GRCh38.116.abinitio.gff3.gz",
        "Homo_sapiens.GRCh38.116.chr.gff3.gz",
        "Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gff3.gz",
        "Homo_sapiens.GRCh38.116.chromosome.1.gff3.gz",
        "Homo_sapiens.GRCh38.116.gff3.gz"
      ),
      !!ens_rel := c(
        "Homo_sapiens.GRCh38.116.chr.gtf.gz",
        "Homo_sapiens.GRCh38.116.gtf.gz"
      ),
      !!plants_gff := c(
        "Arabidopsis_thaliana.TAIR10.62.chromosome.1.gff3.gz",
        "Arabidopsis_thaliana.TAIR10.62.gff3.gz"
      ),
      !!plants_cdna := c(
        "Arabidopsis_thaliana.TAIR10.cdna.abinitio.fa.gz",
        "Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz"
      ),
      !!ncbi_parent := c(
        "GCF_000001405.39_GRCh38.p13",
        "GCF_000001405.40_GRCh38.p14"
      ),
      !!ncbi_dir := paste0(
        "GCF_000001405.40_GRCh38.p14",
        c("_genomic.gff.gz", "_rna.fna.gz", "_genomic.fna.gz")
      ),
      !!mane_cur := c(
        "MANE.GRCh38.v1.5.ensembl_genomic.gff.gz",
        "MANE.GRCh38.v1.5.refseq_genomic.gff.gz",
        "MANE.GRCh38.v1.5.ensembl_rna.fna.gz"
      )
    ),
    download = function(url, destfile, ...) {
      captured$value <- url
      mock_download_ok(url, destfile)
    }
  )
  out <- withr::local_tempdir()
  suppressMessages(download_reference(reference = "ensembl", output_path = out))
  testthat::expect_match(
    captured$value,
    "Homo_sapiens.GRCh38.116.chr_patch_hapl_scaff.gff3.gz$"
  )
  suppressMessages(download_reference(
    reference = "ensembl",
    region = "primary",
    output_path = out
  ))
  testthat::expect_match(captured$value, "/Homo_sapiens.GRCh38.116.gff3.gz$")
  suppressMessages(download_reference(
    reference = "ensembl",
    region = "chr",
    output_path = out
  ))
  testthat::expect_match(captured$value, "116.chr.gff3.gz$")
  suppressMessages(download_reference(
    reference = "ensembl",
    version = 116,
    file_type = "gtf",
    region = "primary",
    output_path = out
  ))
  testthat::expect_match(
    captured$value,
    "release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz$"
  )
  res <- suppressMessages(download_reference(
    reference = "ensembl",
    division = "plants",
    species = "arabidopsis_thaliana",
    file_type = "fasta",
    output_path = out
  ))
  testthat::expect_identical(
    captured$value,
    paste0(plants_cdna, "Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz")
  )
  testthat::expect_identical(
    as.character(fs::path_file(res)),
    "Arabidopsis_thaliana.TAIR10.62.cdna.all.fa.gz"
  )
  suppressMessages(download_reference(
    reference = "ncbi",
    accession = "GCF_000001405.40",
    output_path = out
  ))
  testthat::expect_match(
    captured$value,
    "GCF_000001405.40_GRCh38.p14_genomic.gff.gz$"
  )
  suppressMessages(download_reference(
    reference = "ncbi",
    accession = "gcf_000001405.40",
    file_type = "fasta",
    output_path = out
  ))
  testthat::expect_match(captured$value, "_rna.fna.gz$")
  suppressMessages(download_reference(reference = "mane", output_path = out))
  testthat::expect_match(
    captured$value,
    "MANE.GRCh38.v1.5.ensembl_genomic.gff.gz$"
  )
  suppressMessages(download_reference(
    reference = "mane",
    mane_source = "refseq",
    output_path = out
  ))
  testthat::expect_match(captured$value, "refseq_genomic.gff.gz$")
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "mane",
      file_type = "genome_fasta",
      output_path = out
    )),
    class = "isoformic_download_reference_file_not_found_error"
  )
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "ncbi",
      accession = "GCF_123",
      output_path = out
    )),
    class = "isoformic_download_reference_unsupported_version_error"
  )
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "ncbi",
      accession = "GCF_000001405.99",
      output_path = out
    )),
    class = "isoformic_download_reference_release_not_found_error"
  )
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "ensembl",
      species = "nope_nope",
      output_path = out
    )),
    class = "isoformic_download_reference_release_not_found_error"
  )
  testthat::expect_error(
    suppressMessages(download_reference(
      version = "50",
      file_type = "ncrna_fasta",
      output_path = out
    )),
    class = "isoformic_download_reference_file_not_found_error"
  )
})

testthat::test_that("download_reference_url and download_hprc_annotation cache arbitrary files", {
  captured <- new.env(parent = emptyenv())
  captured$value <- character()
  local_download_mocks(
    rlang::list2(),
    download = function(url, destfile, ...) {
      captured$value <- c(captured$value, url)
      mock_download_ok(url, destfile)
    }
  )
  out <- withr::local_tempdir()
  res <- suppressMessages(download_reference_url(
    "https://example.invalid/annot/chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz?x=1",
    output_path = out
  ))
  testthat::expect_equal(
    fs::path_file(res),
    "chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz"
  )
  testthat::expect_error(
    suppressMessages(download_reference_url("not a url", output_path = out)),
    class = "isoformic_download_reference_error"
  )

  files <- suppressMessages(download_hprc_annotation(
    "HG00438",
    output_path = out
  ))
  testthat::expect_named(files, c("hap1", "hap2"))
  testthat::expect_match(captured$value[2], "HG00438.1.chm13.gff3.gz$")
  testthat::expect_match(captured$value[3], "HG00438.2.chm13.gff3.gz$")
  one <- suppressMessages(download_hprc_annotation(
    "HG002",
    haplotype = 2,
    assembly = "hg38",
    output_path = out
  ))
  testthat::expect_match(captured$value[4], "HG002.2.hg38.gff3.gz$")
  testthat::expect_named(one, "hap2")
  testthat::expect_error(
    suppressMessages(download_hprc_annotation(
      "HG002",
      haplotype = 3,
      output_path = out
    )),
    class = "isoformic_invalid_haplotypes"
  )
})

testthat::test_that("download_reference resolves FANTOM CAT files and companion tables", {
  lv3 <- "https://fantom.gsc.riken.jp/5/suppl/Hon_et_al_2016/data/assembly/lv3_robust/"
  captured <- new.env(parent = emptyenv())
  captured$value <- character()
  local_download_mocks(
    rlang::list2(
      !!lv3 := paste0(
        "FANTOM_CAT.lv3_robust",
        c(
          ".gtf.gz",
          ".bed.gz",
          ".info_table.ID_mapping.tsv.gz",
          ".info_table.gene.tsv.gz",
          ".CAGE_cluster.bed.gz"
        )
      )
    ),
    download = function(url, destfile, ...) {
      captured$value <- c(captured$value, url)
      mock_download_ok(url, destfile)
    }
  )
  out <- withr::local_tempdir()
  res <- suppressMessages(download_reference(
    reference = "fantom",
    file_type = "gtf",
    output_path = out
  ))
  testthat::expect_match(res, "FANTOM_CAT.lv3_robust.gtf.gz$")
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "fantom",
      file_type = "gff",
      output_path = out
    )),
    class = "isoformic_download_reference_file_not_found_error"
  )
  testthat::expect_error(
    suppressMessages(download_reference(
      reference = "fantom",
      version = "lv9",
      file_type = "gtf",
      output_path = out
    )),
    class = "isoformic_download_reference_unsupported_version_error"
  )
  tables <- suppressMessages(download_fantom_cat_tables(
    "lv3_robust",
    output_path = out
  ))
  testthat::expect_named(tables, c("id_mapping", "gene_info", "cage_clusters"))
  testthat::expect_match(captured$value[2], "info_table.ID_mapping.tsv.gz$")
  testthat::expect_match(captured$value[4], "CAGE_cluster.bed.gz$")
})

# Cache first and cached fallback ---------------------------------------------

# A server that cannot be reached, with a record of what it was asked for
local_failed_server <- function(
  reason = "status was 'Could not connect to server'",
  envir = parent.frame()
) {
  local_no_waits(envir = envir)
  calls <- new.env(parent = emptyenv())
  calls$listed <- calls$files <- NULL
  testthat::local_mocked_bindings(
    list_remote_dir = function(url, ...) {
      calls$listed <- c(calls$listed, url)
      structure(character(), failure = reason)
    },
    # The first request for a file
    remote_file = function(url, ...) {
      calls$files <- c(calls$files, url)
      stop_as_url(url, reason)
    },
    .env = envir
  )
  calls
}

local_cache_dir <- function(files, envir = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = envir)
  for (f in files) {
    writeLines("cached", fs::path(dir, f))
  }
  dir
}

testthat::test_that("a file with a known name is used without asking a server", {
  calls <- local_failed_server()
  requests <- known_requests()
  out <- local_cache_dir(names(requests))
  for (file in names(requests)) {
    for (method in c("auto", "curl")) {
      testthat::expect_message(
        res <- do.call(
          download_reference,
          c(requests[[file]], list(output_path = out, method = method))
        ),
        "already exists"
      )
      testthat::expect_identical(res, as.character(fs::path(out, file)))
    }
  }
  testthat::expect_length(c(calls$listed, calls$files), 0L)
})

testthat::test_that("a file with a known name is asked for without a listing", {
  calls <- local_failed_server()
  requests <- known_requests()
  out <- withr::local_tempdir()
  for (file in names(requests)) {
    err <- testthat::expect_error(
      suppressMessages(do.call(
        download_reference,
        c(requests[[file]], list(output_path = out))
      )),
      class = "isoformic_download_reference_connection_error"
    )
    testthat::expect_s3_class(err, "isoformic_download_reference_error")
    testthat::expect_match(conditionMessage(err), "Could not connect to server")
  }
  testthat::expect_length(calls$listed, 0L)
  # With all the attempts, by the name on the server: that of the Ensembl
  # FASTA files does not have the release
  asked <- table(fs::path_file(unique(calls$files)))
  testthat::expect_length(calls$files, all_attempts() * sum(asked))
  # EBI is asked over http too
  testthat::expect_identical(
    names(asked)[asked > 1L],
    grep("^gencode|genome[.]fa[.]gz$", names(asked), value = TRUE)
  )
  testthat::expect_setequal(
    names(asked),
    sub("[.]116[.](cdna|ncrna|dna)", ".\\1", names(requests))
  )
  testthat::expect_length(fs::dir_ls(out), 0L)

  # The names of the other files are only in the listing
  for (request in list(
    list(version = "51", file_type = "genome_fasta"),
    list(reference = "ensembl"),
    list(reference = "ensembl", file_type = "fasta"),
    list(reference = "ensembl", version = 116, species = "danio_rerio"),
    list(reference = "ncbi", accession = "GCF_000002035.6"),
    list(reference = "mane")
  )) {
    calls$files <- character()
    testthat::expect_error(
      suppressMessages(do.call(
        download_reference,
        c(request, list(output_path = out))
      )),
      "Could not list[\\s\\S]*Could not connect to server",
      perl = TRUE,
      class = "isoformic_download_reference_connection_error"
    )
    testthat::expect_length(calls$files, 0L)
  }
})

testthat::test_that("the names of genomes are those of the releases", {
  genome <- function(version, region = "all") {
    organism <- if (startsWith(version, "M")) "mouse" else "human"
    gencode_file_name(version, "genome_fasta", region, organism)
  }
  # As listed by the server
  names <- c(
    "19" = "GRCh37.p13",
    "20" = "GRCh38",
    "21" = "GRCh38",
    "22" = "GRCh38.p2",
    "27" = "GRCh38.p10",
    "31" = "GRCh38.p12",
    "32" = "GRCh38.p13",
    "43" = "GRCh38.p13",
    "44" = "GRCh38.p14",
    "50" = "GRCh38.p14",
    "M2" = "GRCm38.p2",
    "M5" = "GRCm38.p3",
    "M25" = "GRCm38.p6",
    "M26" = "GRCm39",
    "M39" = "GRCm39"
  )
  for (version in names(names)) {
    testthat::expect_identical(
      genome(version),
      paste0(names[[version]], ".genome.fa.gz")
    )
  }
  testthat::expect_identical(
    genome("22", "primary"),
    "GRCh38.primary_assembly.genome.fa.gz"
  )
  testthat::expect_identical(
    genome("M5", "primary"),
    "GRCm38.primary_assembly.genome.fa.gz"
  )
  # Not known: a later release, and releases without the file
  for (version in c("18", "51", "M1", "M40")) {
    testthat::expect_null(genome(version))
  }
  testthat::expect_null(genome("21", "primary"))
  testthat::expect_null(genome("M4", "primary"))

  # Ensembl before the current assemblies
  testthat::expect_identical(
    ensembl_file_name("75", "homo_sapiens", "genome_fasta", "primary"),
    "Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz"
  )
  testthat::expect_identical(
    ensembl_file_name(102, "mus_musculus", "gff", "all"),
    "Mus_musculus.GRCm38.102.chr_patch_hapl_scaff.gff3.gz"
  )
  testthat::expect_null(ensembl_file_name("x", "homo_sapiens", "gff", "all"))
})

testthat::test_that("without a connection cached files are used and missing ones say so", {
  local_failed_server("status was 'Could not resolve hostname'")
  out <- local_cache_dir("gencode.v50.chr_patch_hapl_scaff.annotation.gff3.gz")
  res <- suppressMessages(download_reference(version = "50", output_path = out))
  testthat::expect_true(fs::file_exists(res))
  for (request in list(
    list(version = "50", file_type = "gtf"),
    list(reference = "mane"),
    list(version = "50", file_type = "gtf", method = "curl")
  )) {
    err <- testthat::expect_error(
      suppressMessages(do.call(
        download_reference,
        c(request, list(output_path = out))
      )),
      class = "isoformic_download_reference_no_internet_error"
    )
    testthat::expect_s3_class(err, "isoformic_download_reference_error")
    testthat::expect_match(conditionMessage(err), "No internet connection")
  }
})

testthat::test_that("the one cached genome of the assembly stands in for a missing one", {
  local_failed_server()
  out <- local_cache_dir(c("GRCh38.p13.genome.fa.gz", "GRCm39.genome.fa.gz"))
  get <- function(version, ..., mouse = FALSE) {
    download_reference(
      version = version,
      organism = if (mouse) "mouse" else "human",
      file_type = "genome_fasta",
      output_path = out,
      ...
    )
  }
  # Of release 50 and of one whose genome is not known
  for (version in c("50", "51")) {
    suppressMessages(testthat::expect_message(
      res <- get(version),
      "Using the cached"
    ))
    testthat::expect_equal(fs::path_file(res), "GRCh38.p13.genome.fa.gz")
  }
  # Not that of another assembly or region
  for (request in list(
    list("19"),
    list("M20", mouse = TRUE),
    list("50", region = "primary")
  )) {
    testthat::expect_error(
      suppressMessages(do.call(get, request)),
      class = "isoformic_download_reference_connection_error"
    )
  }
  testthat::expect_identical(gencode_assembly("19", "human"), "GRCh37")
  testthat::expect_identical(gencode_assembly("20", "human"), "GRCh38")
  testthat::expect_identical(gencode_assembly("M25", "mouse"), "GRCm38")
  testthat::expect_identical(gencode_assembly("M26", "mouse"), "GRCm39")
  # Two cached patches are ambiguous
  writeLines("cached", fs::path(out, "GRCh38.p12.genome.fa.gz"))
  testthat::expect_error(
    suppressMessages(get("50")),
    class = "isoformic_download_reference_connection_error"
  )
  # The file itself is not
  writeLines("cached", fs::path(out, "GRCh38.p14.genome.fa.gz"))
  res <- suppressMessages(get("50"))
  testthat::expect_equal(fs::path_file(res), "GRCh38.p14.genome.fa.gz")
})

testthat::test_that("a cached genome does not stand in for a release that does not exist", {
  base <- "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
  local_download_mocks(stats::setNames(
    list(c("release_49", "release_50", "latest_release")),
    base
  ))
  out <- local_cache_dir("GRCh38.p14.genome.fa.gz")
  testthat::expect_error(
    suppressMessages(download_reference(
      version = "99",
      file_type = "genome_fasta",
      output_path = out
    )),
    "release_50",
    class = "isoformic_download_reference_release_not_found_error"
  )
})

testthat::test_that("directories of reference mirrors are used without a server", {
  calls <- local_failed_server()
  requests <- known_requests()
  shared <- local_cache_dir(c(
    names(requests),
    "annotation.gff3.gz",
    "Danio_rerio.GRCz11.116.chr_patch_hapl_scaff.gff3.gz"
  ))
  out <- withr::local_tempdir()
  withr::local_options(
    isoformic.reference_mirrors = c(fs::path(out, "none"), shared)
  )
  for (file in names(requests)) {
    res <- suppressMessages(do.call(
      download_reference,
      c(requests[[file]], list(output_path = out))
    ))
    testthat::expect_identical(res, as.character(fs::path(shared, file)))
  }
  res <- suppressMessages(download_reference_url(
    "https://host.invalid/annotation.gff3.gz",
    output_path = out
  ))
  testthat::expect_identical(fs::path_dir(res), as.character(fs::path(shared)))
  testthat::expect_length(c(calls$listed, calls$files), 0L)
  # A name that is only in the listing of the server
  res <- suppressMessages(download_reference(
    reference = "ensembl",
    version = 116,
    species = "danio_rerio",
    output_path = out
  ))
  testthat::expect_identical(fs::path_dir(res), as.character(fs::path(shared)))
  testthat::expect_length(fs::dir_ls(out), 0L)

  # The own directory comes first
  own <- fs::path(out, "gencode.v50.chr_patch_hapl_scaff.annotation.gff3.gz")
  writeLines("own", own)
  res <- suppressMessages(download_reference(output_path = out))
  testthat::expect_identical(res, as.character(own))
  withr::local_options(isoformic.reference_mirrors = NA_character_)
  testthat::expect_error(
    download_reference(output_path = out),
    class = "isoformic_invalid_option"
  )
})

testthat::test_that("the URLs of reference mirrors are asked before the provider", {
  seen <- new.env(parent = emptyenv())
  local_download_mocks(list(), download = function(url, destfile, ...) {
    seen$urls <- c(seen$urls, url)
    seen$seconds <- c(seen$seconds, getOption("timeout"))
    if (!startsWith(url, seen$works)) {
      stop_as_url(url, "HTTP status was '404 Not Found'")
    }
    mock_download_ok(url, destfile)
  })
  withr::local_options(
    isoformic.reference_mirrors = c(
      "https://a.invalid/refs",
      "https://b.invalid/"
    )
  )
  get <- function(works, method = "auto") {
    seen$works <- works
    seen$urls <- seen$seconds <- NULL
    out <- withr::local_tempdir()
    res <- suppressMessages(download_reference(
      file_type = "fasta",
      output_path = out,
      method = method
    ))
    testthat::expect_identical(
      as.character(fs::path_file(res)),
      "gencode.v50.transcripts.fa.gz"
    )
    sub("^https://([^/]+)/.*$", "\\1", seen$urls)
  }
  testthat::expect_identical(get("https://a.invalid"), "a.invalid")
  testthat::expect_identical(
    seen$urls,
    paste0(
      "https://a.invalid/refs/",
      "gencode.v50.transcripts.fa.gz"
    )
  )
  testthat::expect_identical(
    get("https://b.invalid"),
    c("a.invalid", "b.invalid")
  )
  testthat::expect_identical(
    get("https://ftp.ebi.ac.uk"),
    c("a.invalid", "b.invalid", "ftp.ebi.ac.uk")
  )
  # One that does not answer is left sooner when there is another URL
  testthat::expect_identical(seen$seconds, rep(the_network$hurry, 3L))
  testthat::expect_identical(answer_time("https://ftp.ebi.ac.uk/x"), 15)
  for (url in c("http://ftp.ebi.ac.uk/x", "https://ftp.ensembl.org/x")) {
    testthat::expect_identical(answer_time(url), 60)
  }

  # With the programs the provider is listed first, but after the mirrors
  testthat::local_mocked_bindings(
    list_remote_dir = function(url, ...) {
      seen$urls <- c(seen$urls, "https://listed/")
      "gencode.v50.transcripts.fa.gz"
    }
  )
  testthat::expect_identical(get("https://a.invalid", "curl"), "a.invalid")
  testthat::expect_identical(
    get("https://ftp.ebi.ac.uk", "curl"),
    c("a.invalid", "b.invalid", "listed", "ftp.ebi.ac.uk")
  )
})

testthat::test_that("a file in a shared folder that cannot be read is not used", {
  local_download_mocks(list())
  name <- "gencode.v50.transcripts.fa.gz"
  get <- function(shared, out = withr::local_tempdir()) {
    withr::local_options(isoformic.reference_mirrors = shared)
    path <- suppressMessages(download_reference(
      file_type = "fasta",
      output_path = out
    ))
    testthat::expect_identical(path, as.character(fs::path(out, name)))
    testthat::expect_identical(readLines(path), "content")
  }
  # A directory with its name, and an empty file
  shared <- withr::local_tempdir()
  fs::dir_create(fs::path(shared, name))
  get(shared)
  shared <- withr::local_tempdir()
  fs::file_create(fs::path(shared, name))
  get(shared)
  # An empty file is no file here either
  out <- withr::local_tempdir()
  fs::file_create(fs::path(out, name))
  get(character(), out)
  out <- withr::local_tempdir()
  fs::dir_create(fs::path(out, name))
  testthat::expect_error(
    suppressMessages(download_reference(
      file_type = "fasta",
      output_path = out
    )),
    "Cannot write",
    class = "isoformic_download_reference_error"
  )

  testthat::skip_on_os("windows")
  # A file, or the folder, of somebody else
  shared <- local_cache_dir(name)
  for (what in c(fs::path(shared, name), shared)) {
    fs::file_chmod(what, "000")
    withr::defer(fs::file_chmod(what, "700"))
    testthat::skip_if(file.access(what, 4L) == 0L, "The user can read it")
    get(shared)
    testthat::expect_identical(
      cached_reference_files(shared, "fa"),
      character()
    )
    fs::file_chmod(what, "700")
  }
  testthat::expect_identical(cached_reference_files(shared, "fa"), name)

  # A link to a file that is not there yet is followed
  out <- withr::local_tempdir()
  big <- withr::local_tempdir()
  fs::link_create(fs::path(big, "x.fa.gz"), fs::path(out, name))
  get(character(), out)
  testthat::expect_true(fs::is_link(fs::path(out, name)))
  testthat::expect_true(fs::file_exists(fs::path(big, "x.fa.gz")))
})

testthat::test_that("a program that fails without a connection says so", {
  local_download_mocks(list(), download = function(...) {
    stop("'curl' call had nonzero exit status", call. = FALSE)
  })
  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    remote_headers = function(...) {
      if (!is.null(seen$reason)) stop(seen$reason, call. = FALSE)
    }
  )
  get <- function(class) {
    testthat::expect_error(
      suppressMessages(download_reference_url(
        "https://host.invalid/x.gz",
        output_path = withr::local_tempdir(),
        method = "curl"
      )),
      class = class
    )
  }
  err <- get("isoformic_download_reference_error")
  testthat::expect_match(conditionMessage(err), "nonzero exit status")
  seen$reason <- "libcurl error code 7:\n\tCould not connect to server"
  err <- get("isoformic_download_reference_error")
  testthat::expect_match(conditionMessage(err), "nonzero exit status")
  seen$reason <- "libcurl error code 6:\n\tCould not resolve host: host.invalid"
  get("isoformic_download_reference_no_internet_error")
})

testthat::test_that("the Ensembl FASTA files of two releases are kept apart", {
  base <- "https://ftp.ensembl.org/pub/"
  cdna <- "Homo_sapiens.GRCh38.cdna.all.fa.gz"
  dna <- c(
    "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz",
    "Homo_sapiens.GRCh38.dna.toplevel.fa.gz"
  )
  listings <- list()
  for (release in c("115", "116")) {
    dir <- paste0(base, "release-", release, "/fasta/homo_sapiens/")
    listings[[paste0(dir, "cdna/")]] <- cdna
    listings[[paste0(dir, "ncrna/")]] <- "Homo_sapiens.GRCh38.ncrna.fa.gz"
    listings[[paste0(dir, "dna/")]] <- dna
  }
  listings[[paste0(base, "release-75/fasta/homo_sapiens/cdna/")]] <-
    "Homo_sapiens.GRCh37.75.cdna.all.fa.gz"
  # The files of the parts of a genome come first in some listings
  listings[[paste0(base, "current_gff3/homo_sapiens/")]] <- c(
    "Homo_sapiens.GRCh38.116.chromosome.1.gff3.gz",
    "Homo_sapiens.GRCh38.116.primary_assembly.2.gff3.gz",
    "Homo_sapiens.GRCh38.116.gff3.gz",
    "Homo_sapiens.GRCh38.116.chr.gff3.gz"
  )
  local_download_mocks(
    listings,
    download = function(url, destfile, ...) {
      mock_download_ok(url, destfile, text = url)
    }
  )
  out <- withr::local_tempdir()
  get <- function(...) {
    suppressMessages(download_reference(
      reference = "ensembl",
      output_path = out,
      ...
    ))
  }
  old <- get(version = 115, file_type = "fasta")
  new <- get(version = 116, file_type = "fasta")
  testthat::expect_match(readLines(old), "/release-115/")
  testthat::expect_match(readLines(new), "/release-116/")
  testthat::expect_identical(
    as.character(fs::path_file(c(old, new))),
    paste0("Homo_sapiens.GRCh38.", c("115", "116"), ".cdna.all.fa.gz")
  )
  # The current release is the one that its annotation names
  testthat::expect_identical(get(file_type = "fasta"), new)
  # Up to release 75 the names have the release already
  old <- get(version = 75, file_type = "fasta")
  testthat::expect_identical(
    as.character(fs::path_file(old)),
    "Homo_sapiens.GRCh37.75.cdna.all.fa.gz"
  )
  testthat::expect_identical(
    as.character(fs::path_file(c(
      get(file_type = "ncrna_fasta"),
      get(file_type = "genome_fasta"),
      get(file_type = "genome_fasta", region = "primary")
    ))),
    paste0(
      "Homo_sapiens.GRCh38.116.",
      c("ncrna", "dna.toplevel", "dna.primary_assembly"),
      ".fa.gz"
    )
  )
})

testthat::test_that("the cached file of an explicit Ensembl release is used without a server", {
  calls <- local_failed_server()
  out <- local_cache_dir(c(
    "Danio_rerio.GRCz11.116.gff3.gz",
    "Danio_rerio.GRCz11.116.chr_patch_hapl_scaff.gff3.gz",
    "Danio_rerio.GRCz11.116.chr.gtf.gz",
    "Danio_rerio.GRCz11.115.gff3.gz",
    "Danio_rerio.GRCz11.115.gtf.gz",
    "Danio_rerio.GRCz11.cdna.all.fa.gz"
  ))
  get <- function(...) {
    path <- download_reference(
      reference = "ensembl",
      species = "danio_rerio",
      output_path = out,
      ...
    )
    as.character(fs::path_file(path))
  }
  testthat::expect_message(res <- get(version = 116), "already exists")
  testthat::expect_identical(
    res,
    "Danio_rerio.GRCz11.116.chr_patch_hapl_scaff.gff3.gz"
  )
  testthat::expect_identical(
    suppressMessages(get(version = "116", region = "primary")),
    "Danio_rerio.GRCz11.116.gff3.gz"
  )
  testthat::expect_identical(
    suppressMessages(get(version = 116, file_type = "gtf", region = "chr")),
    "Danio_rerio.GRCz11.116.chr.gtf.gz"
  )
  testthat::expect_null(c(calls$listed, calls$files))
  failed <- function(...) {
    testthat::expect_error(
      suppressMessages(get(...)),
      class = "isoformic_download_reference_connection_error"
    )
  }
  # A plain annotation may be the region = "primary" file of a species with
  # patches, so it never stands in for region = "all"
  for (type in c("gff", "gtf")) {
    failed(version = 115, file_type = type)
  }
  # The current release always needs the listing
  failed()
  # A FASTA without the release in its name can be of any release
  failed(version = 116, file_type = "fasta")
  writeLines("x", fs::path(out, "Danio_rerio.GRCz11.116.cdna.all.fa.gz"))
  testthat::expect_identical(
    suppressMessages(get(version = 116, file_type = "fasta")),
    "Danio_rerio.GRCz11.116.cdna.all.fa.gz"
  )
  failed(version = 115, file_type = "fasta")
  failed(file_type = "fasta")
  # The plain annotation is the right one for a species without patches
  err <- failed(version = 115)
  testthat::expect_match(
    gsub("\\s+", " ", conditionMessage(err)),
    "without patches.*GRCz11[.]115[.]gff3[.]gz"
  )
})

testthat::test_that("a FASTA is not taken for the one of another release", {
  # Of release 110, as earlier versions saved it
  name <- "Drosophila_melanogaster.BDGP6.46.cdna.all.fa.gz"
  out <- local_cache_dir(name)
  dir <- "https://ftp.ebi.ac.uk/ensemblgenomes/pub/metazoa/release-46/fasta/"
  local_download_mocks(stats::setNames(
    list("Drosophila_melanogaster.BDGP6.28.cdna.all.fa.gz"),
    paste0(dir, "drosophila_melanogaster/cdna/")
  ))
  path <- suppressMessages(download_reference(
    reference = "ensembl",
    division = "metazoa",
    species = "drosophila_melanogaster",
    version = 46,
    file_type = "fasta",
    output_path = out
  ))
  testthat::expect_identical(
    as.character(fs::path_file(path)),
    "Drosophila_melanogaster.BDGP6.28.46.cdna.all.fa.gz"
  )
})

testthat::test_that("the cached file of an NCBI accession is used without a server", {
  calls <- local_failed_server()
  dir <- "GCF_000002035.6_GRCz11"
  out <- local_cache_dir(paste0(
    dir,
    c(
      "_genomic.fna.gz",
      "_cds_from_genomic.fna.gz",
      "_rna_from_genomic.fna.gz"
    )
  ))
  testthat::expect_silent(
    res <- resolve_ncbi_file("GCF_000002035.6", "genome_fasta", out)
  )
  testthat::expect_null(c(calls$listed, calls$files))
  testthat::expect_identical(
    res$path,
    as.character(fs::path(out, paste0(dir, "_genomic.fna.gz")))
  )
  testthat::expect_identical(
    res$url,
    paste0(
      "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/035/",
      dir,
      "/",
      dir,
      "_genomic.fna.gz"
    )
  )
  testthat::expect_error(
    suppressMessages(resolve_ncbi_file("GCF_000002035.6", "gff", out)),
    class = "isoformic_download_reference_connection_error"
  )
})

testthat::test_that("cached symbolic links to files are used", {
  testthat::skip_on_os("windows")
  local_failed_server()
  store <- local_cache_dir(c(
    "GRCh38.p13.genome.fa.gz",
    "gencode.v50.transcripts.fa.gz"
  ))
  out <- withr::local_tempdir()
  for (f in fs::path_file(fs::dir_ls(store))) {
    fs::link_create(fs::path(store, f), fs::path(out, f))
  }
  # A dangling link is not a cached file
  fs::link_create(
    fs::path(store, "missing.fa.gz"),
    fs::path(out, "GRCh38.p14.genome.fa.gz")
  )
  for (type in c("genome_fasta", "fasta")) {
    res <- suppressMessages(download_reference(
      file_type = type,
      output_path = out
    ))
    testthat::expect_identical(readLines(res), "cached")
  }
})

# New attempts and unreachable servers ----------------------------------------

testthat::test_that("http_error_status reads the status and not other numbers", {
  url <- "https://host.invalid/release_404/file 500 .gz"
  testthat::expect_identical(
    http_error_status(
      paste0("cannot open URL '", url, "': HTTP status was '404 Not Found'"),
      url
    ),
    404L
  )
  testthat::expect_identical(
    # As in the Russian translation of R, with the reason of the error after it
    http_error_status(
      c(
        paste0(
          "\u043d\u0435 \u043c\u043e\u0433\u0443 URL ",
          url,
          ": \u0441\u0442\u0430\u0442\u0443\u0441 HTTP '503 Service Unavailable'"
        ),
        "cannot open the connection"
      ),
      url
    ),
    503L
  )
  for (message in c(
    "Failed to connect to host.invalid port 443 after 78 ms",
    "SSL_ERROR_SYSCALL in connection to host.invalid:443 ",
    "Timeout of 500 seconds was reached",
    paste0("download from '", url, "' failed")
  )) {
    testthat::expect_identical(http_error_status(message, url), NA_integer_)
  }
})

testthat::test_that("a download that fails for a passing reason is tried again", {
  seen <- new.env(parent = emptyenv())
  seen$tries <- 0L
  local_download_mocks(
    rlang::list2(
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/" = gencode_human_listing
    ),
    download = function(url, destfile, ...) {
      seen$tries <- seen$tries + 1L
      if (seen$tries == 1L) {
        writeLines("partial", destfile)
        warning("URL: status was 'Could not connect to server'")
        stop("download failed", call. = FALSE)
      }
      if (seen$tries == 2L) {
        return(1L)
      }
      mock_download_ok(url, destfile)
    }
  )
  out <- withr::local_tempdir()
  messages <- testthat::capture_messages(
    testthat::expect_no_warning(
      res <- download_reference(version = "50", output_path = out)
    )
  )
  testthat::expect_identical(seen$tries, 3L)
  testthat::expect_identical(readLines(res), "content")
  testthat::expect_length(fs::dir_ls(out), 1L)
  testthat::expect_match(
    paste(messages, collapse = ""),
    "Could not connect to server[\\s\\S]*Trying <http:[\\s\\S]*attempt 3\\)",
    perl = TRUE
  )
})

testthat::test_that("a missing file is not tried again and a busy server is, up to the limit", {
  seen <- new.env(parent = emptyenv())
  seen$tries <- 0L
  status <- "404 Not Found"
  local_download_mocks(
    list(),
    download = function(url, destfile, ...) {
      seen$tries <- seen$tries + 1L
      warning("cannot open URL '", url, "': HTTP status was '", status, "'")
      stop("cannot open URL '", url, "'", call. = FALSE)
    }
  )
  out <- withr::local_tempdir()
  get <- function(...) {
    suppressMessages(download_reference_url(
      "https://host.invalid/annotation.gff3.gz",
      output_path = out,
      ...
    ))
  }
  err <- testthat::expect_error(
    testthat::expect_no_warning(get()),
    class = "isoformic_download_reference_error"
  )
  testthat::expect_identical(seen$tries, 1L)
  testthat::expect_match(conditionMessage(err), "404 Not Found")
  testthat::expect_match(conditionMessage(err), "may have moved")

  seen$tries <- 0L
  status <- "503 Service Unavailable"
  err <- testthat::expect_error(
    get(),
    class = "isoformic_download_reference_error"
  )
  testthat::expect_identical(seen$tries, all_attempts())
  testthat::expect_match(
    conditionMessage(err),
    paste(all_attempts(), "attempts")
  )
  testthat::expect_match(conditionMessage(err), "try again later")

  # No new attempt after the time limit of the call
  seen$tries <- 0L
  testthat::local_mocked_bindings(transfer_limit = function(...) 0)
  testthat::expect_error(
    get(),
    class = "isoformic_download_reference_error"
  )
  testthat::expect_identical(seen$tries, 1L)
  testthat::expect_length(fs::dir_ls(out), 0L)
})

testthat::test_that("the attempts outlast a server that is busy for a minute", {
  starts <- cumsum(c(0, the_network$waits))
  testthat::expect_identical(max(starts), 120)
  # The limits of a listing and of a mirror are the time of an attempt
  testthat::expect_true(the_network$no_answer %in% starts)
  testthat::expect_true(the_network$hurry %in% starts)
})

testthat::test_that("warnings of a request that works are kept", {
  testthat::expect_warning(
    res <- send_request(
      function(url) {
        warning("downloaded length 1 != reported length 2")
        "value"
      },
      url = "https://host.invalid/",
      max_seconds = 10
    ),
    "reported length"
  )
  testthat::expect_identical(res$value, "value")
})

testthat::test_that("the programs are told to fail and to give up", {
  curl <- paste(download_program_args("curl", 3600), collapse = " ")
  testthat::expect_match(curl, "--fail --location --max-time 3600 ")
  testthat::expect_match(curl, "--connect-timeout 60 ")
  testthat::expect_match(curl, "--speed-limit 1 --speed-time 60$")
  # A shorter limit of the caller is that of the silence too
  curl <- paste(download_program_args("curl", 4.5), collapse = " ")
  testthat::expect_match(curl, "--max-time 5 --connect-timeout 5 .* 5$")
  testthat::expect_match(
    download_program_args("curl", 1e5),
    "--max-time 100000",
    all = FALSE
  )
  testthat::expect_no_match(download_program_args("curl", Inf), "max-time")
  # wget has its own number of attempts
  testthat::expect_identical(download_program_args("wget", 3600), "-T 60")
  testthat::expect_null(download_program_args("libcurl", 3600))
})

testthat::test_that("a time limit of the caller ends the call", {
  local_no_waits()
  tries <- new.env(parent = emptyenv())
  tries$n <- 0L
  limited <- function(url) {
    tries$n <- tries$n + 1L
    setTimeLimit(elapsed = 0.2, transient = TRUE)
    on.exit(setTimeLimit())
    for (i in 1:500) {
      Sys.sleep(0.01)
    }
  }
  testthat::expect_error(
    send_request(limited, url = "https://host.invalid/", max_seconds = 3600),
    "reached elapsed time limit"
  )
  testthat::expect_identical(tries$n, 1L)
})

testthat::test_that("the messages of R are recognised in every language", {
  # As R formats them
  timeout <- function() {
    sprintf(
      gettext("URL '%s': Timeout of %d seconds was reached", domain = "R"),
      "https://host.invalid/a+b(1).gz",
      3600L
    )
  }
  languages <- list.dirs(
    R.home("library/translations"),
    full.names = FALSE,
    recursive = FALSE
  )
  languages <- unique(c("C", "de", "fr", "ru", "zh_CN", languages))
  for (language in languages) {
    withr::with_language(language, {
      testthat::expect_true(got_no_answer(timeout(), 133), info = language)
      testthat::expect_true(
        is_time_limit(simpleError(gettext(
          "reached elapsed time limit",
          domain = "R"
        ))),
        info = language
      )
    }) |>
      suppressWarnings()
  }
  testthat::expect_false(got_no_answer(timeout(), 0.1))
  testthat::expect_false(got_no_answer("Transferred a partial file", 133))
  testthat::expect_false(is_time_limit(simpleError("cannot open URL")))
  testthat::expect_identical(r_message_pattern("a (b) %s."), "a \\(b\\) .*\\.")
  testthat::expect_identical(r_message_pattern("%1$d of %0.f."), ".* of .*\\.")
})

testthat::test_that("a file that another session finished first is kept", {
  out <- withr::local_tempdir()
  target <- as.character(fs::path(out, "genes.gtf.gz"))
  local_download_mocks(
    list(),
    download = function(url, destfile, ...) {
      writeLines("first", target)
      mock_download_ok(url, destfile)
    }
  )
  res <- suppressMessages(download_reference_file(
    "https://host.invalid/x",
    target
  ))
  testthat::expect_identical(readLines(res), "first")
  testthat::expect_length(fs::dir_ls(out), 1L)
})

testthat::test_that("without a connection a file is given up soon", {
  calls <- local_failed_server("status was 'Could not resolve hostname'")
  limit <- the_network$unknown_host
  withr::defer(assign("unknown_host", limit, envir = the_network))
  the_network$unknown_host <- 0
  out <- withr::local_tempdir()
  url <- "https://host.invalid/annotation.gff3.gz"
  get <- function() {
    suppressMessages(download_reference_url(url, output_path = out))
  }
  testthat::expect_error(
    get(),
    class = "isoformic_download_reference_no_internet_error"
  )
  testthat::expect_length(calls$files, 1L)
  # A file that is there is used, as with download_reference()
  writeLines("cached", fs::path(out, "annotation.gff3.gz"))
  testthat::expect_identical(readLines(get()), "cached")
  hprc <- fs::path(out, paste0("HG00438.", 1:2, ".chm13.gff3.gz"))
  invisible(lapply(hprc, function(file) writeLines("cached", file)))
  testthat::expect_identical(
    suppressMessages(download_hprc_annotation("HG00438", output_path = out)),
    c(hap1 = as.character(hprc[[1L]]), hap2 = as.character(hprc[[2L]]))
  )
  testthat::expect_length(calls$files, 1L)
})

testthat::test_that("a network that is lost during a transfer can come back", {
  local_no_waits()
  limit <- the_network$unknown_host
  withr::defer(assign("unknown_host", limit, envir = the_network))
  the_network$unknown_host <- 0
  sent <- new.env(parent = emptyenv())
  request <- function(reasons) {
    sent$n <- 0L
    suppressMessages(send_request(
      function(url) {
        sent$n <- sent$n + 1L
        if (sent$n <= length(reasons)) {
          stop(reasons[[sent$n]], call. = FALSE)
        }
        "value"
      },
      url = "https://host.invalid/",
      max_seconds = 3600
    ))
  }
  cut <- "Transferred a partial file"
  unknown <- "status was 'Could not resolve hostname'"
  refused <- "status was 'Could not connect to server'"
  testthat::expect_identical(request(c(cut, unknown, refused))$value, "value")
  # It never worked
  testthat::expect_identical(request(unknown)$tries, 1L)
})

testthat::test_that("EBI is asked over http when it refuses https", {
  ebi <- "https://ftp.ebi.ac.uk/pub/databases/gencode/x.gz"
  http <- "http://ftp.ebi.ac.uk/pub/databases/gencode/x.gz"
  testthat::expect_identical(server_urls(ebi), c(ebi, http))
  for (url in c(
    http,
    "https://ftp.ensembl.org/pub/x.gz",
    "https://host.invalid/https://ftp.ebi.ac.uk/x.gz"
  )) {
    testthat::expect_identical(server_urls(url), url)
  }
  seen <- new.env(parent = emptyenv())
  local_download_mocks(list(), download = function(url, destfile, ...) {
    seen$urls <- c(seen$urls, url)
    if (length(seen$urls) < seen$works) {
      stop_as_url(url, seen$reason)
    }
    mock_download_ok(url, destfile)
  })
  get <- function(works, reason) {
    seen$urls <- NULL
    seen$works <- works
    seen$reason <- reason
    suppressMessages(download_reference_url(
      ebi,
      output_path = withr::local_tempdir(),
      file_name = "x.gz"
    ))
    seen$urls
  }
  refused <- "status was 'Could not connect to server'"
  testthat::expect_identical(get(1L, refused), ebi)
  testthat::expect_identical(get(2L, refused), c(ebi, http))
  testthat::expect_identical(get(5L, refused), c(ebi, http, ebi, http, ebi))
  # A certificate that is not accepted is no reason to go on without one
  testthat::expect_error(
    get(2L, "status was 'SSL peer certificate or SSH remote key was not OK'"),
    class = "isoformic_download_reference_error"
  )
  testthat::expect_identical(seen$urls, ebi)

  # There is no wait before the other URL is asked
  waits <- the_network$waits
  withr::defer(assign("waits", waits, envir = the_network))
  the_network$waits <- c(30, 30)
  started <- Sys.time()
  testthat::expect_identical(get(2L, refused), c(ebi, http))
  testthat::expect_lt(seconds_since(started), 15)

  # Also when https took all the time, and not for the programs: they do not
  # say that a certificate was the reason
  asked <- new.env(parent = emptyenv())
  ask <- function(...) {
    asked$urls <- NULL
    res <- suppressMessages(send_request(
      function(url) {
        asked$urls <- c(asked$urls, url)
        stop("no", call. = FALSE)
      },
      url = ebi,
      ...
    ))
    testthat::expect_identical(res$tries, length(asked$urls))
    asked$urls
  }
  testthat::expect_identical(ask(max_seconds = 0), c(ebi, http))
  testthat::expect_identical(ask(max_seconds = 60, retry = FALSE), ebi)
})

# Bytes that the parts have in common, easy to count with
local_overlap <- function(bytes, envir = parent.frame()) {
  overlap <- the_network$overlap
  the_network$overlap <- bytes
  withr::defer(assign("overlap", overlap, envir = the_network), envir = envir)
}

testthat::test_that("a file is put together from the parts that a server sends", {
  local_overlap(100)
  file <- system.file("extdata", "example.gff3.gz", package = "isoformic")
  whole <- readBin(file, what = "raw", n = file.size(file))
  n <- length(whole)
  seen <- new.env(parent = emptyenv())
  seen$frame <- environment()
  local_download_mocks(
    list(),
    download = function(url, destfile, mode, headers = NULL, ...) {
      # R crashes with `mode = "ab"`
      testthat::expect_identical(mode, "wb")
      at <- as.numeric(gsub("bytes=|-$", "", headers[["Range"]] %||% "0"))
      testthat::expect_identical(
        headers[["If-Range"]],
        if (at > 0) "the date"
      )
      seen$asked <- c(seen$asked, at)
      sent <- seen$send(at)
      writeBin(if (is.list(sent)) sent$bytes else sent, destfile)
      if (is.list(sent)) {
        stop("Transferred a partial file", call. = FALSE)
      }
      0L
    }
  )
  one_transfer <- get_whole
  testthat::local_mocked_bindings(
    get_whole = function(...) {
      seen$whole <- seen$whole + 1L
      one_transfer(...)
    },
    remote_file = function(...) {
      seen$headers <- seen$headers + 1L
      list(size = seen$size, date = "the date")
    }
  )
  # `send` gives what the server sends from a position on, `whole` is the
  # number of times that the file is asked for in one transfer
  get <- function(send, size = n, whole = 0L) {
    seen$asked <- NULL
    seen$send <- send
    seen$size <- size
    seen$whole <- seen$headers <- 0L
    out <- withr::local_tempdir(.local_envir = seen$frame)
    path <- suppressMessages(download_reference_url(
      "https://host.invalid/genes.gff3.gz",
      output_path = out
    ))
    testthat::expect_identical(
      unname(tools::md5sum(path)),
      unname(tools::md5sum(file))
    )
    testthat::expect_length(fs::dir_ls(out, all = TRUE), 1L)
    testthat::expect_identical(seen$whole, whole)
    testthat::expect_identical(seen$headers, 1L)
    seen$asked
  }
  from <- function(at, size = Inf) {
    utils::head(utils::tail(whole, n - at), size)
  }
  testthat::expect_identical(get(from), 0)
  # A connection that ends early is not a failed attempt. Each one asks for the
  # last 100 bytes again
  parts <- get(function(at) from(at, 3000))
  testthat::expect_identical(parts, seq(0, n - 101, by = 2900))
  testthat::expect_gt(length(parts), all_attempts())

  # What came before a transfer was cut is not asked for again
  cut <- get(function(at) {
    if (at < 20000) list(bytes = from(at, 9000)) else from(at)
  })
  testthat::expect_identical(cut, c(0, 8900, 17800, 26700))

  # Refused in between: the attempts are counted again when there was more
  asked <- get(function(at) {
    times <- sum(seen$asked == at)
    if (times < 4L) {
      stop("Could not connect to server", call. = FALSE)
    }
    from(at, 10000)
  })
  testthat::expect_identical(
    as.integer(table(asked)),
    rep(4L, length(seq(0, n - 101, by = 9900)))
  )
  testthat::expect_gt(length(asked), all_attempts())

  # The first connection gives 1000 bytes, and `send` what comes then
  then <- function(send, ...) {
    get(
      function(at) {
        if (at == 0) {
          return(from(0, if (length(seen$asked) == 1L) 1000 else Inf))
        }
        send(at)
      },
      whole = 1L,
      ...
    )
  }
  # A proxy that drops the request for a part, other bytes from the first one
  # or from a later one on, and a file that is shorter now
  others <- list(
    function(at) whole,
    function(at) from(0, 1000),
    function(at) rep(as.raw(1L), n - at),
    function(at) c(from(at, 200), rep(as.raw(1L), n - at - 200)),
    function(at) {
      stop("HTTP status was '416 Range Not Satisfiable'", call. = FALSE)
    }
  )
  for (send in others) {
    testthat::expect_identical(then(send), c(0, 900, 0))
  }

  # A size in the headers that is not that of the file
  for (size in c(1000, n - 1)) {
    testthat::expect_identical(get(from, size = size, whole = 1L), c(0, 0))
  }
  testthat::expect_identical(
    get(from, size = n + 1, whole = 1L),
    c(0, n - 100, 0)
  )

  # Nothing comes
  testthat::expect_error(
    get(function(at) raw()),
    "did not complete",
    class = "isoformic_download_reference_connection_error"
  )
})

testthat::test_that("the parts of two versions of a file are not joined", {
  local_overlap(100)
  lines <- function(version) paste(version, seq_len(2000L))
  seen <- new.env(parent = emptyenv())
  # The file is replaced after the first connection. A server that knows
  # `If-Range` then sends the new one from its start
  for (knows in c(TRUE, FALSE)) {
    seen$tries <- 0L
    local_download_mocks(
      list(),
      download = function(url, destfile, headers = NULL, ...) {
        seen$tries <- seen$tries + 1L
        now <- charToRaw(paste(lines("new"), collapse = "\n"))
        if (seen$tries == 1L) {
          now <- charToRaw(paste(lines("old"), collapse = "\n"))[1:9000]
        } else if (!is.null(headers) && !knows) {
          at <- as.numeric(gsub("bytes=|-$", "", headers[["Range"]]))
          now <- utils::tail(now, length(now) - at)
        }
        writeBin(now, destfile)
        0L
      }
    )
    size <- nchar(paste(lines("new"), collapse = "\n"))
    testthat::local_mocked_bindings(
      remote_file = function(...) list(size = size, date = "the date")
    )
    path <- suppressMessages(download_reference_url(
      "https://host.invalid/table.txt",
      output_path = withr::local_tempdir()
    ))
    testthat::expect_identical(readLines(path, warn = FALSE), lines("new"))
  }
})

testthat::test_that("the parts of a file end with the time of the download", {
  local_overlap(2)
  path <- withr::local_tempfile()
  writeBin(raw(10L), path)
  limit <- the_network$part_time
  withr::defer(assign("part_time", limit, envir = the_network))
  the_network$part_time <- 7
  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    transfer = function(url, path, method, seconds, ...) {
      seen$seconds <- c(seen$seconds, seconds)
      # Ten more bytes of the file, and then its time is over
      writeBin(raw(12L), path)
      stop("URL 'x': Timeout was reached", call. = FALSE)
    }
  )
  parts <- function(seconds) {
    suppressMessages(get_parts(
      "https://host.invalid/x",
      path,
      list(size = 50, date = ""),
      "auto",
      seconds
    ))
  }
  # The next connection goes on, until all the time is over
  testthat::expect_true(parts(100))
  testthat::expect_identical(seen$seconds, rep(7, 4L))
  writeBin(raw(10L), path)
  testthat::expect_error(parts(0), "timed out after 0 seconds")
  # Without more of the file it is a failure
  testthat::local_mocked_bindings(
    transfer = function(...) stop("Timeout was reached", call. = FALSE)
  )
  testthat::expect_error(parts(100), "Timeout was reached")

  # With which servers and methods
  testthat::expect_true(in_parts("https://host.invalid/x", "auto"))
  testthat::expect_true(in_parts("http://host.invalid/x", "libcurl"))
  testthat::expect_false(in_parts("ftp://host.invalid/x", "auto"))
  testthat::expect_false(in_parts("file:///x", "auto"))
  testthat::expect_false(in_parts("https://host.invalid/x", "wget"))
  withr::local_options(download.file.method = "wininet")
  testthat::expect_false(in_parts("https://host.invalid/x", "auto"))
})

testthat::test_that("a full disk is noticed when a part is appended", {
  dir <- withr::local_tempdir()
  path <- as.character(fs::path(dir, "x"))
  rest <- as.character(fs::path(dir, "x-rest"))
  write <- function(first, second) {
    writeBin(as.raw(first), path)
    writeBin(as.raw(second), rest)
  }
  write(1:10, 9:20)
  testthat::expect_true(add_rest(rest, path, 2L))
  testthat::expect_identical(readBin(path, "raw", 99L), as.raw(1:20))
  testthat::expect_false(file.exists(rest))
  # Less than what is asked for again, and other bytes
  write(1:10, 9)
  testthat::expect_true(add_rest(rest, path, 2L))
  testthat::expect_identical(readBin(path, "raw", 99L), as.raw(1:10))
  write(1:10, 8:20)
  testthat::expect_false(add_rest(rest, path, 2L))
  # No such file, when the connection was refused
  testthat::expect_true(add_rest(rest, path, 2L))
  testthat::expect_false(is_transient_failure(
    NA_integer_,
    "https://host.invalid/x",
    "Failed writing received data to disk"
  ))
  # A device of Linux that is always full
  testthat::skip_if_not(file.exists("/dev/full"))
  write(1:10, 9:20)
  testthat::expect_error(
    # That it is not a regular file
    suppressWarnings(add_rest(rest, "/dev/full", 0L)),
    "Failed writing received"
  )
})

testthat::test_that("only a failed connection counts when the headers do not come", {
  # A request that cannot be interrupted has a short time
  testthat::expect_lte(the_network$headers, 5)
  # Nothing listens on this port
  testthat::expect_error(remote_headers("http://127.0.0.1:1/x", 5))
  unconnected <- c(
    "libcurl error code 5:\n\tCould not resolve proxy: proxy.host.invalid",
    "libcurl error code 6:\n\tCould not resolve host: host.invalid",
    "libcurl error code 7:\n\tFailed to connect to host.invalid port 443 after 0 ms: Connection refused",
    "libcurl error code 7:\n\tCONNECT tunnel failed, response 407",
    "libcurl error code 35:\n\tOpenSSL SSL_connect: SSL_ERROR_SYSCALL in connection to host.invalid:443",
    "libcurl error code 60:\n\tSSL certificate problem: unable to get local issuer certificate"
  )
  for (reason in unconnected) {
    testthat::expect_true(is_unconnected(reason))
  }
  # The file itself can be there: the server does not know or let pass such a
  # request
  unanswered <- c(
    "libcurl error code 28:\n\tOperation timed out after 5001 milliseconds with 0 bytes received",
    "libcurl error code 52:\n\tEmpty reply from server",
    "libcurl error code 56:\n\tRecv failure: Connection reset by peer"
  )
  for (reason in unanswered) {
    testthat::expect_false(is_unconnected(reason))
  }
  testthat::local_mocked_bindings(remote_headers = function(...) NULL)
  testthat::expect_null(remote_file("https://host.invalid/x", 60, Sys.time()))

  # The text of Windows is translated, the number is not
  refused <- "libcurl error code 60:\n\tschannel: SEC_E_UNTRUSTED_ROOT (0x80090325) - Die Zertifikatkette ..."
  testthat::expect_identical(curl_error_code(refused), 60L)
  for (words in c("libcurl Fehlercode 60:", "code d'erreur libcurl 60 :")) {
    other <- sub("libcurl error code 60:", words, refused, fixed = TRUE)
    testthat::expect_identical(curl_error_code(other), 60L)
  }
  testthat::expect_true(is_unconnected(refused))
  testthat::expect_identical(curl_error_code("no number 60"), NA_integer_)
  passing <- function(reason) {
    is_transient_failure(NA_integer_, "https://host.invalid/x", reason)
  }
  testthat::expect_false(passing(refused))
  testthat::expect_true(passing(unanswered[[2L]]))
  # Before version 8, libcurl had another text for the same
  old <- "Received HTTP code 407 from proxy after CONNECT"
  testthat::expect_false(passing(old))
  testthat::expect_true(passing(sub("407", "503", old, fixed = TRUE)))
  testthat::expect_true(is_proxy_error(old))
  testthat::expect_false(passing("URL using bad/illegal format or missing URL"))
})

testthat::test_that("the size of a file is known when the server sends parts of it", {
  answer <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    remote_headers = function(...) {
      structure(answer$lines, status = answer$status)
    }
  )
  answer$status <- 200L
  good <- c(
    "HTTP/1.1 302 Found\r\n",
    "Content-Length: 5\r\n",
    "\r\n",
    "HTTP/2 200\r\n",
    "last-modified: Tue, 09 Jun 2026 12:55:38 GMT\r\n",
    "Accept-Ranges: bytes\r\n",
    "content-length: 845635028\r\n",
    # In another encoding
    "content-disposition: attachment; filename=r\xe9sum\xe9.gz\r\n",
    "\r\n"
  )
  ask <- function(lines, since = as.POSIXct("2027-01-01", tz = "GMT")) {
    answer$lines <- lines
    remote_file("https://host.invalid/x", 60, since)
  }
  testthat::expect_identical(
    ask(good),
    list(size = 845635028, date = "Tue, 09 Jun 2026 12:55:38 GMT")
  )
  # Changed since the transfer began, and what a server may not say
  testthat::expect_null(
    ask(good, since = as.POSIXct("2026-06-09 12:00:00", tz = "GMT"))
  )
  for (line in 5:7) {
    testthat::expect_null(ask(good[-line]))
  }
  for (change in list(c("bytes", "none"), c("845635028", "0"))) {
    testthat::expect_null(
      ask(sub(change[[1L]], change[[2L]], good, fixed = TRUE, useBytes = TRUE))
    )
  }
  answer$status <- 403L
  testthat::expect_null(ask(good))

  for (language in c("C", "de_DE.UTF-8", "fr_FR.UTF-8")) {
    suppressWarnings(withr::with_locale(
      c(LC_TIME = language),
      testthat::expect_identical(
        format(http_time("Sun, 06 Dec 2026 01:02:03 GMT"), "%Y%m%d %H%M%S"),
        "20261206 010203"
      )
    ))
  }
  testthat::expect_true(is.na(http_time("")))
})

testthat::test_that("the waits end with the time of the request and of the caller", {
  waits <- the_network$waits
  withr::defer(assign("waits", waits, envir = the_network))
  refuse <- function(max_seconds) {
    suppressMessages(send_request(
      function(url) stop("Empty reply from server", call. = FALSE),
      url = "https://host.invalid/",
      max_seconds = max_seconds
    ))
  }
  # The second wait is cut short, and its attempt is the last one
  the_network$waits <- c(0.1, 30, 30)
  started <- Sys.time()
  testthat::expect_identical(refuse(0.5)$tries, 3L)
  testthat::expect_lt(seconds_since(started), 15)
  started <- Sys.time()
  testthat::expect_error(
    {
      setTimeLimit(elapsed = 0.5, transient = TRUE)
      withr::defer(setTimeLimit())
      refuse(3600)
    },
    "reached elapsed time limit"
  )
  setTimeLimit()
  testthat::expect_lt(seconds_since(started), 15)
})

testthat::test_that("a listing that fails is not an empty or a missing directory", {
  local_no_waits()
  # Nothing listens on this port, so the connection is refused
  messages <- testthat::capture_messages({
    files <- list_remote_dir("http://127.0.0.1:1/release_50/")
  })
  n <- all_attempts()
  testthat::expect_length(messages, n - 1L)
  testthat::expect_match(messages[[n - 1L]], paste("attempt", n))
  testthat::expect_identical(as.character(files), character())
  testthat::expect_type(attr(files, "failure"), "character")
  testthat::expect_false(is_listing(files))
  testthat::expect_false(is_listing(NULL))
  testthat::expect_true(is_listing(character()))
})

testthat::test_that("a server that sends nothing is given up before a slow one", {
  local_no_waits()
  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    remote_headers = function(...) NULL,
    transfer = function(url, path, method, seconds, ...) {
      seen$seconds <- c(seen$seconds, ceiling(seconds))
      if (seen$sends) {
        mock_download_ok(url, path)
      }
      if (seen$sends && seconds > 60) {
        return(0L)
      }
      stop_as_url(url, "Timeout was reached")
    }
  )
  # The limits of the attempts, for a server that sends nothing within a minute
  # or not all of the file
  limits <- function(
    sends,
    method = "auto",
    url = "https://host.invalid/",
    ...
  ) {
    seen$sends <- sends
    seen$seconds <- NULL
    try(
      suppressMessages(download_reference_file(
        paste0(url, "x.gz"),
        as.character(fs::path(withr::local_tempdir(), "x.gz")),
        method = method,
        ...
      )),
      silent = TRUE
    )
    seen$seconds
  }
  testthat::expect_identical(limits(FALSE), rep(60, all_attempts()))
  testthat::expect_identical(
    limits(FALSE, patience = 15),
    rep(15, all_attempts())
  )
  testthat::expect_identical(limits(TRUE), c(60, 3600))
  testthat::expect_identical(
    limits(TRUE, url = "ftp://host.invalid/"),
    c(60, 3600)
  )
  # Files, and the programs, which have a limit of their own
  testthat::expect_identical(limits(TRUE, method = "curl"), 3600)
  testthat::expect_identical(limits(TRUE, url = "file:///"), 3600)
})

testthat::test_that("the time limit of a transfer is one that R knows", {
  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    download.file = function(...) {
      seen$timeout <- getOption("timeout")
      0L
    },
    .package = "utils"
  )
  limit <- function(seconds) {
    transfer("https://host.invalid/x", "x", "auto", seconds)
    seen$timeout
  }
  testthat::expect_identical(limit(4.2), 5)
  testthat::expect_identical(limit(Inf), 2e6)
  withr::local_options(timeout = 60)
  testthat::expect_identical(transfer_limit(3600), 3600)
  testthat::expect_identical(transfer_limit(0), 60)
  withr::local_options(timeout = 7200)
  testthat::expect_identical(transfer_limit(3600), 7200)
  for (option in list(NA, "none", NULL)) {
    withr::local_options(timeout = option)
    testthat::expect_identical(transfer_limit(3600), 3600)
  }
})

testthat::test_that("a mirror that sends is not left after its time to answer", {
  local_no_waits()
  seen <- new.env(parent = emptyenv())
  tries <- function(bytes) {
    seen$bytes <- 0
    res <- suppressMessages(send_request(
      function(url) {
        seen$bytes <- seen$bytes + bytes
        stop("Transferred a partial file", call. = FALSE)
      },
      url = "https://host.invalid/",
      max_seconds = if (bytes) 0.2 else 60,
      patience = 0,
      received = function() seen$bytes
    ))
    res$tries
  }
  testthat::expect_identical(tries(0), 1L)
  testthat::expect_gt(tries(1), 1L)
})

testthat::test_that("with curl and wget the directory is listed first", {
  seen <- new.env(parent = emptyenv())
  local_download_mocks(list())
  testthat::local_mocked_bindings(
    list_remote_dir = function(url, ...) {
      seen$listed <- c(seen$listed, url)
      structure(character(), failure = seen$reason)
    }
  )
  out <- withr::local_tempdir()
  requests <- list(
    list(version = "49"),
    list(reference = "ensembl", version = 115, file_type = "fasta"),
    list(reference = "t2t"),
    list(reference = "mane", version = "1.5"),
    list(reference = "fantom", file_type = "gtf")
  )
  get <- function(request, method) {
    suppressMessages(do.call(
      download_reference,
      c(request, list(output_path = out, method = method))
    ))
  }
  # The programs can work where R does not, but not without a server
  seen$reason <- "'SSL peer certificate or SSH remote key was not OK'"
  for (request in requests) {
    res <- get(request, "wget")
    testthat::expect_identical(readLines(res), "content")
  }
  testthat::expect_identical(
    as.character(fs::path_file(get(requests[[2L]], "curl"))),
    "Homo_sapiens.GRCh38.115.cdna.all.fa.gz"
  )
  testthat::expect_length(seen$listed, length(requests))
  fs::file_delete(fs::dir_ls(out))
  for (reason in c("Timeout was reached", "Could not resolve hostname")) {
    seen$reason <- reason
    for (request in requests) {
      testthat::expect_error(
        get(request, "curl"),
        class = "isoformic_download_reference_error"
      )
    }
  }
  testthat::expect_length(fs::dir_ls(out), 0L)
})

testthat::test_that("a file that is not there is looked up in the listing", {
  base <- "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
  local_download_mocks(stats::setNames(
    list(
      c("release_49", "release_50"),
      c("gencode.v50.annotation.gff3.gz", "GRCh38.p15.genome.fa.gz")
    ),
    c(base, paste0(base, "release_50/"))
  ))
  out <- withr::local_tempdir()
  get <- function(...) {
    suppressMessages(download_reference(output_path = out, ...))
  }
  err <- testthat::expect_error(
    get(version = "999"),
    class = "isoformic_download_reference_release_not_found_error"
  )
  testthat::expect_match(conditionMessage(err), "release_50")
  err <- testthat::expect_error(
    get(version = "50", region = "primary"),
    class = "isoformic_download_reference_file_not_found_error"
  )
  testthat::expect_match(
    conditionMessage(err),
    "gencode.v50.annotation.gff3.gz"
  )
  res <- get(version = "50", file_type = "genome_fasta")
  testthat::expect_match(res, "GRCh38.p15.genome.fa.gz$")
  # A URL of the user has only the error
  testthat::expect_error(
    suppressMessages(download_reference_url(
      "https://host.invalid/x.gz",
      output_path = out
    )),
    "404 Not Found",
    class = "isoformic_download_reference_error"
  )
  testthat::expect_length(fs::dir_ls(out), 1L)
})

testthat::test_that("a web page and a cut file are not kept", {
  sent <- new.env(parent = emptyenv())
  sent$n <- 0L
  local_download_mocks(
    list(),
    download = function(url, destfile, ...) {
      sent$n <- sent$n + 1L
      writeBin(sent$bytes, destfile)
      0L
    }
  )
  out <- withr::local_tempdir()
  get <- function(file) {
    sent$n <- 0L
    suppressMessages(download_reference_url(
      paste0("https://host.invalid/", file),
      output_path = out
    ))
  }
  sent$bytes <- charToRaw("<!doctype html><title>Log in</title>")
  testthat::expect_error(
    get("genes.gff3.gz"),
    "not a gzip file",
    class = "isoformic_download_reference_error"
  )
  # It would be the same page again
  testthat::expect_identical(sent$n, 1L)
  whole <- system.file("extdata", "example.gff3.gz", package = "isoformic")
  whole <- readBin(whole, what = "raw", n = file.size(whole))
  sent$bytes <- utils::head(whole, -1000L)
  testthat::expect_error(
    get("genes.gff3.gz"),
    "transfer was cut",
    class = "isoformic_download_reference_connection_error"
  )
  testthat::expect_identical(sent$n, all_attempts())
  testthat::expect_length(fs::dir_ls(out, all = TRUE), 0L)
  sent$bytes <- whole
  testthat::expect_identical(
    unname(tools::md5sum(get("genes.gff3.gz"))),
    unname(tools::md5sum(
      system.file("extdata", "example.gff3.gz", package = "isoformic")
    ))
  )
  # Other files are not looked into
  sent$bytes <- charToRaw("text")
  testthat::expect_identical(
    readLines(get("notes.txt"), warn = FALSE),
    "text"
  )
})

testthat::test_that("the error of a download says what to do", {
  reasons <- new.env(parent = emptyenv())
  local_download_mocks(
    list(),
    download = function(url, destfile, ...) {
      for (reason in reasons$text) {
        warning(reason)
      }
      stop("cannot open URL", call. = FALSE)
    }
  )
  # As R formats them, in the language of the session
  cut <- sprintf(
    gettext(
      "downloaded length %0.f != reported length %0.f",
      domain = "R"
    ),
    65072,
    185904
  )
  timeout <- sprintf(
    gettext("URL '%s': Timeout of %d seconds was reached", domain = "R"),
    "https://host.invalid/x.gz",
    70L
  )
  get <- function(...) {
    reasons$text <- c(...)
    err <- testthat::expect_error(
      suppressMessages(download_reference_url(
        "https://host.invalid/x.gz",
        output_path = withr::local_tempdir(),
        timeout_limit = 0
      )),
      class = "isoformic_download_reference_error"
    )
    list(
      text = gsub("\\s+", " ", conditionMessage(err)),
      busy = inherits(err, "isoformic_download_reference_connection_error")
    )
  }
  slow <- get(cut, timeout)
  testthat::expect_match(slow$text, "give it more with `timeout_limit`")
  testthat::expect_false(slow$busy)
  for (reason in c(cut, timeout)) {
    other <- get(reason)
    testthat::expect_match(other$text, "busy or down")
    testthat::expect_true(other$busy)
  }
  proxy <- get("status was 'HTTP response code said error'")
  testthat::expect_match(proxy$text, "A proxy refused")
  certificate <- get(
    "status was 'SSL peer certificate or SSH remote key was not OK'"
  )
  testthat::expect_match(certificate$text, "and the connection")
  testthat::expect_false(certificate$busy)
  disk <- get("status was 'Failed writing received data to disk/application'")
  testthat::expect_match(disk$text, "no room for the file")
  testthat::expect_false(disk$busy)
})

testthat::test_that("only failures that can pass are tried again", {
  http <- "https://host.invalid/x"
  ftp <- "ftp://host.invalid/x"
  passing <- function(status, url) is_transient_failure(status, url)
  for (status in c(NA, 408L, 425L, 429L, 500L, 503L)) {
    testthat::expect_true(passing(status, http))
  }
  for (status in c(400L, 401L, 403L, 404L, 410L)) {
    testthat::expect_false(passing(status, http))
  }
  # FTP: 4xx is a busy server and 550 a missing file
  testthat::expect_true(passing(421L, ftp))
  testthat::expect_true(passing(NA_integer_, ftp))
  testthat::expect_false(passing(550L, ftp))
  testthat::expect_false(passing(NA_integer_, "file:///tmp/x"))
  for (reason in c(
    "Failed writing received data to disk/application",
    "SSL peer certificate or SSH remote key was not OK",
    "Problem with the SSL CA cert (path? access rights?)"
  )) {
    testthat::expect_false(is_transient_failure(NA_integer_, http, reason))
  }
  testthat::expect_true(
    is_transient_failure(NA_integer_, http, "SSL connect error")
  )
  # A proxy that refuses is not insisted on
  local_no_waits()
  hurry <- the_network$hurry
  withr::defer(assign("hurry", hurry, envir = the_network))
  the_network$hurry <- 0
  res <- send_request(
    function(url) stop("'HTTP response code said error'", call. = FALSE),
    url = http,
    max_seconds = 3600
  )
  testthat::expect_identical(res$tries, 1L)
})

testthat::test_that("a listing separates a missing directory from a failed request", {
  answer <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    send_request = function(...) {
      list(cnd = simpleError("x"), status = answer$status, reason = "why")
    }
  )
  for (status in c(404L, 410L)) {
    answer$status <- status
    testthat::expect_null(list_remote_dir("https://host.invalid/"))
  }
  for (status in c(NA, 403L, 429L, 503L)) {
    answer$status <- status
    files <- list_remote_dir("https://host.invalid/")
    testthat::expect_identical(attr(files, "failure"), "why")
  }
})

testthat::test_that("local failures and external programs are not tried again", {
  seen <- new.env(parent = emptyenv())
  seen$tries <- 0L
  seen$extra <- NULL
  local_download_mocks(
    list(),
    download = function(url, destfile, ..., extra) {
      seen$tries <- seen$tries + 1L
      seen$extra <- extra
      warning("call had nonzero exit status")
      22L
    }
  )
  out <- withr::local_tempdir()
  get <- function(...) {
    suppressMessages(download_reference_url(
      "https://host.invalid/annotation.gff3.gz",
      output_path = out,
      ...
    ))
  }
  withr::local_options(download.file.extra = "--silent")
  err <- testthat::expect_error(
    get(method = "curl"),
    class = "isoformic_download_reference_error"
  )
  testthat::expect_identical(seen$tries, 1L)
  testthat::expect_identical(
    seen$extra,
    c(download_program_args("curl", 3600), "--silent")
  )
  testthat::expect_no_match(conditionMessage(err), "busy")
  # The method that "auto" stands for
  withr::local_options(download.file.method = "wget")
  testthat::expect_error(get(), class = "isoformic_download_reference_error")
  testthat::expect_identical(seen$tries, 2L)
  testthat::expect_identical(seen$extra, c("-T 60", "--silent"))

  # A path that cannot be written: the server is not asked
  locked <- fs::dir_create(fs::path(out, "locked"))
  Sys.chmod(locked, "0500")
  withr::defer(Sys.chmod(locked, "0700"))
  # Windows and root write there all the same
  testthat::skip_if(unname(file.access(locked, 2L)) == 0L)
  testthat::expect_error(
    download_reference_file(
      "https://host.invalid/annotation.gff3.gz",
      as.character(fs::path(locked, "annotation.gff3.gz"))
    ),
    "Cannot write",
    class = "isoformic_download_reference_error"
  )
  testthat::expect_identical(seen$tries, 2L)
})

testthat::test_that("two sessions that download the same file do not share its parts", {
  out <- withr::local_tempdir()
  target <- as.character(fs::path(out, "genes.gtf.gz"))
  other <- paste0(target, ".unfinished-isoformic-07e4")
  killed <- paste0(target, ".unfinished-isoformic-dead")
  writeLines("half of another session", other)
  writeLines("left behind", killed)
  Sys.setFileTime(killed, Sys.time() - 2 * 24 * 60 * 60)
  local_download_mocks(
    list(),
    download = function(url, destfile, ...) {
      testthat::expect_false(destfile %in% c(other, killed))
      mock_download_ok(url, destfile)
    }
  )
  suppressMessages(download_reference_file("https://host.invalid/x", target))
  testthat::expect_identical(readLines(target), "content")
  testthat::expect_identical(readLines(other), "half of another session")
  testthat::expect_setequal(as.character(fs::dir_ls(out)), c(target, other))
})

testthat::test_that("a server that does not answer is given up after the limit", {
  local_no_waits()
  limits <- mget(c("no_answer", "unknown_host", "slow"), envir = the_network)
  withr::defer(list2env(limits, envir = the_network))
  tries <- function(reason) {
    res <- suppressMessages(send_request(
      function(url) stop(reason, call. = FALSE),
      url = "https://host.invalid/",
      max_seconds = 3600
    ))
    res$tries
  }
  silent <- c(
    "URL 'https://host.invalid/': status was 'Could not connect to server'",
    "URL 'https://host.invalid/': status was 'Timeout was reached'",
    "URL 'https://host.invalid/': Timeout of 3600 seconds was reached"
  )
  for (reason in silent) {
    testthat::expect_identical(tries(reason), all_attempts())
  }
  # Refused at once is not the same as no answer
  the_network$no_answer <- 0
  for (reason in silent) {
    testthat::expect_identical(tries(reason), all_attempts())
  }
  the_network$slow <- 0
  for (reason in silent) {
    testthat::expect_identical(tries(reason), 1L)
  }
  # The silence is counted from the first attempt without an answer: a server
  # that sent data before is asked again
  the_network$no_answer <- 0.2
  sent <- new.env(parent = emptyenv())
  sent$n <- 0L
  res <- suppressMessages(send_request(
    function(url) {
      sent$n <- sent$n + 1L
      if (sent$n == 1L) {
        Sys.sleep(0.3)
        stop("Transferred a partial file", call. = FALSE)
      }
      if (sent$n == 2L) {
        stop(silent[[1L]], call. = FALSE)
      }
      "value"
    },
    url = "https://host.invalid/",
    max_seconds = 3600
  ))
  testthat::expect_identical(res$value, "value")
  the_network$no_answer <- 0
  # A host name that is not known
  unknown <- "status was 'Could not resolve hostname'"
  testthat::expect_identical(tries(unknown), all_attempts())
  the_network$unknown_host <- 0
  testthat::expect_identical(tries(unknown), 1L)
  # A transfer that was cut has its whole time limit
  testthat::expect_identical(
    tries("Transferred a partial file"),
    all_attempts()
  )
})
