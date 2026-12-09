# Usage: Rscript --vanilla R/setup.R (from any directory). All paths resolve to this repository:
# data/, results/ and .R-library/ are created next to R/.
script <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
if (length(script)) setwd(dirname(dirname(normalizePath(script[1]))))
stopifnot(file.exists("R/cohort.R"))  # repository root
dir.create("results", showWarnings = FALSE)
started <- proc.time()[3]
options(timeout = 600)
root <- normalizePath(".")
lib <- file.path(root, ".R-library")
repo <- file.path(lib, "package-cache")  # pinned source tarballs, restored by this script
src <- file.path(repo, "src", "contrib")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
dir.create(src, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
manifest <- file.path(root, "R", "packages.csv")

# Cache exact sources so subsequent installs use the same package versions.
required <- c("ricu", "grf", "comorbidity", "ggplot2")
locked <- if (file.exists(manifest)) read.csv(manifest) else NULL
if (!all(required %in% locked$package)) {
  cran <- "https://cloud.r-project.org"
  available <- available.packages(repos = cran, type = "source")
  deps <- unlist(tools::package_dependencies(required, available, recursive = TRUE))
  packages <- setdiff(intersect(c(required, deps), rownames(available)), locked$package)
  downloaded <- download.packages(packages, src, repos = cran, type = "source")
  stopifnot(setequal(packages, downloaded[, 1]))
  files <- basename(downloaded[, 2])
  added <- data.frame(package = downloaded[, 1],
                       version = available[downloaded[, 1], "Version"],
                       file = files,
                       md5 = unname(tools::md5sum(file.path(src, files))))
  write.csv(rbind(locked, added), manifest, row.names = FALSE)
}
locked <- read.csv(manifest)
# Restore missing pinned sources, without silently updating versions.
for (i in which(!file.exists(file.path(src, locked$file)))) {
  urls <- c(paste0("https://cloud.r-project.org/src/contrib/", locked$file[i]),
            paste0("https://cloud.r-project.org/src/contrib/Archive/", locked$package[i], "/", locked$file[i]))
  dest <- file.path(src, locked$file[i])
  restored <- FALSE
  for (url in urls) {
    ok <- tryCatch({download.file(url, dest, quiet = TRUE); TRUE},
                   error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && isTRUE(unname(tools::md5sum(dest)) == locked$md5[i])) { restored <- TRUE; break }
    if (file.exists(dest)) unlink(dest)
  }
  if (!restored) stop("Could not restore pinned source ", locked$file[i], " from CRAN or its archive; check network access.")
}
stopifnot(identical(unname(tools::md5sum(file.path(src, locked$file))), locked$md5))
tools::write_PACKAGES(src, type = "source")
installed <- installed.packages(lib.loc = lib)
needed <- locked$package[!vapply(seq_len(nrow(locked)), function(i) {
  p <- locked$package[i]
  p %in% rownames(installed) && installed[p, "Version"] == locked$version[i]
}, logical(1))]
if (length(needed)) {
  install.packages(needed, lib = lib, repos = paste0("file://", repo),
                   type = "source", Ncpus = 2L)
}
installed <- installed.packages(lib.loc = lib)
stopifnot(all(locked$package %in% rownames(installed)),
          all(installed[locked$package, "Version"] == locked$version))
Sys.setenv(RICU_DATA_PATH = file.path(root, "data"), RICU_SRC_LOAD = "miiv")
library(ricu)
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
# These hashes were verified against PhysioNet's MIMIC-IV 2.2 manifest.
tables <- c("admissions", "patients", "icustays", "omr", "diagnoses_icd")
raw <- c("hosp/admissions.csv.gz", "hosp/patients.csv.gz", "icu/icustays.csv.gz",
         "hosp/omr.csv.gz", "hosp/diagnoses_icd.csv.gz")
expected <- c("a68685e2ce8742eb98ed9ed20c9f40a4f97549bbc27f330e2131a5aed37142a1",
              "067cb98b9e8ce510781f3da69efff5f02b5a98d47d3431fe8784a9ea55aad5f3",
              "b7d37536d4ce6f68feb3c5a89068bec34c5f03a573162df02bd57aec53b87c7d",
              "155c3c533debf42834a4b5d8ee9443952b3d4f7c87200c06517d5083ceb636ae",
              "4e54d1a43f685ecca4d53577b006a49f85d9be3c51b56a7c8cb77851c7b3ca8d")
paths <- file.path("data/miiv", raw)
checksum <- function(p) {
  if (!file.exists(p)) return(NA_character_)
  con <- file(p, "rb"); on.exit(close(con))
  as.character(openssl::sha256(con))
}
actual <- vapply(paths, checksum, character(1))
needed <- tables[is.na(actual) | actual != expected]
cfg <- load_src_cfg("miiv")[[1]]
if (length(needed)) {
  if (any(!nzchar(Sys.getenv(c("RICU_PHYSIONET_USER", "RICU_PHYSIONET_PASS")))))
    stop("Set RICU_PHYSIONET_USER and RICU_PHYSIONET_PASS locally; credentials are required for missing or invalid data files.")
  download_src(cfg, tables = needed, force = TRUE)
  actual <- vapply(paths, checksum, character(1))
}
stopifnot(all(actual == expected))
to_import <- union(needed, tables[!src_tbl_avail("miiv", tables)])
if (length(to_import)) import_src(cfg, tables = to_import, force = TRUE)
attach_src("miiv")
stopifnot(all(src_tbl_avail("miiv", tables)))
write.csv(data.frame(source = "https://physionet.org/files/mimiciv/2.2", table = tables,
                     file = raw, sha256 = actual, bytes = file.info(paths)$size),
          "results/data-provenance.csv", row.names = FALSE)
cat("All five MIMIC-IV 2.2 tables verified; no download needed for verified files.\n")
cat("Setup elapsed seconds:", proc.time()[3] - started, "\n")
