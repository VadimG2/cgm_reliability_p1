# Step 0: obtain the raw CGMacros CSV files and verify them.
#
# Order of sources:
#   1. data/raw/CGMacros already present            -> only verify checksums
#   2. data/cgmacros.zip (submitted with project)   -> extract CSV files, verify
#   3. otherwise download the official PhysioNet archive (~657 MB, CC BY-NC-SA 4.0),
#      verify its SHA-256, extract only the CSV files, verify each file.
# Raw files are made read-only after extraction. Nothing in data/ is committed to Git.

suppressPackageStartupMessages({ library(yaml); library(digest) })
cfg <- yaml::read_yaml("config/config.yaml")$data

sha256_file <- function(path) digest::digest(file = path, algo = "sha256")

expected <- read.table(cfg$checksums, col.names = c("sha256", "file"), stringsAsFactors = FALSE)
raw_root <- dirname(cfg$raw_dir)                      # data/raw

verify <- function() {
  paths <- file.path(raw_root, expected$file)
  if (!all(file.exists(paths))) return(FALSE)
  got <- vapply(paths, sha256_file, "")
  bad <- expected$file[got != expected$sha256]
  if (length(bad)) stop("Checksum mismatch for: ", paste(bad, collapse = ", "))
  TRUE
}

extract_csv <- function(zip) {
  inside <- utils::unzip(zip, list = TRUE)$Name
  want <- inside[grepl("^CGMacros/.*\\.csv$", inside)]
  utils::unzip(zip, files = want, exdir = raw_root)
}

if (verify()) {
  message("Raw data present and verified (", nrow(expected), " files).")
} else {
  dir.create(raw_root, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(cfg$local_zip)) {
    message("Extracting CSV files from ", cfg$local_zip)
    extract_csv(cfg$local_zip)
  } else {
    dest <- file.path(raw_root, "CGMacros_dateshifted365.zip")
    if (!file.exists(dest)) {
      message("Downloading the official archive from PhysioNet (~657 MB) ...")
      options(timeout = max(3600, getOption("timeout")))
      utils::download.file(cfg$physionet_zip_url, dest, mode = "wb")
    }
    if (sha256_file(dest) != cfg$physionet_zip_sha256) stop("SHA-256 of the downloaded archive does not match.")
    extract_csv(dest)
    unlink(dest)                                      # keep only the CSV files
  }
  stopifnot(verify())
  Sys.chmod(list.files(raw_root, recursive = TRUE, full.names = TRUE), mode = "0444")
  message("Raw data extracted and verified (", nrow(expected), " files).")
}
