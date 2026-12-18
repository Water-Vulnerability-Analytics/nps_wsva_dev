# Write the golden files for the cases baselined on THIS repo
# (`baseline = "nps_wsva_dev"` in golden_cases.R): functions whose method the
# team changed on purpose, so the old code in nps_water_vulnerability can't be
# their reference any more. make_golden.R skips them and makes the rest.
#
# Run from the repo root, in a fresh R session, after make_golden.R has written
# golden/inputs.rds (both scripts use the same inputs):
#   WAVA_DATA_DIR="/path/to/shared/data" Rscript tests/testthat/fixtures/make_golden_current.R
#
# It sources this repo's setup.R (as test-golden.R does), runs each of those
# cases with golden_run(), and writes golden/<id>.rds, plus
# golden/golden_info_current.txt (the commit, whether the tree had changes, the
# data folder) and golden/golden_env_current.csv (R and package versions,
# checksums of the data files the cases read), which test-golden.R compares
# against when one of these cases fails.
#
# Everything is written to a temporary folder first, and golden/ is changed
# only if every case ran.
#
# Only rerun on purpose: when the team changes one of these methods again, or
# the data they read changes and the team agreed. Never to make a failing test
# pass.

fixtures <- normalizePath(file.path("tests", "testthat", "fixtures"),
                          mustWork = TRUE)
golden_dir <- file.path(fixtures, "golden")
inputs_file <- file.path(golden_dir, "inputs.rds")
if (!file.exists(inputs_file)) {
  stop("no ", inputs_file, "; run tests/testthat/fixtures/make_golden.R first")
}

source("setup.R")

# The same run settings as make_golden.R and test-golden.R
Sys.setlocale("LC_COLLATE", "C")
options(arrow.use_threads = FALSE)

source(file.path(fixtures, "golden_cases.R"))

current_cases <- Filter(function(case) golden_baseline(case) == "nps_wsva_dev",
                        golden_cases)
if (length(current_cases) == 0) stop("no cases with baseline = \"nps_wsva_dev\"")

# Every case must be able to run: a missing file stops here, not halfway
reads <- unique(unlist(lapply(current_cases, function(case) case$reads)))
missing <- reads[!file.exists(npswavacore::wava_data_path(reads))]
if (length(missing) > 0) {
  stop("not in the data folder \"", npswavacore::wava_data_dir(), "\": ",
       paste(missing, collapse = ", "))
}

inputs <- readRDS(inputs_file)

git <- function(...) system2("git", c(...), stdout = TRUE)
commit <- git("rev-parse", "--short", "HEAD")
dirty <- length(git("status", "--porcelain", "--", "src", "tests")) > 0

out_dir <- tempfile("golden_current_")
dir.create(out_dir)

info <- c(
  paste("Written:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  paste0("Code: nps_wsva_dev ", commit,
         if (dirty) " (with uncommitted changes in src/ or tests/)" else ""),
  paste("Data folder:", npswavacore::wava_data_dir()),
  paste("Run settings: LC_COLLATE =", Sys.getlocale("LC_COLLATE"),
        "and options(arrow.use_threads = FALSE), as in test-golden.R"),
  paste("R:", R.version.string),
  "Package versions and data file checksums: golden_env_current.csv",
  ""
)

for (case in current_cases) {
  message("Running ", case$id)
  warns <- character()
  value <- withCallingHandlers(
    golden_run(case, inputs),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    error = function(e) {
      message(case$id, " failed, so golden/ was not changed")
    }
  )
  saveRDS(value, file.path(out_dir, paste0(case$id, ".rds")))
  warn_text <- if (length(warns) > 0) {
    paste0(": ", paste(unique(warns), collapse = " | "))
  } else {
    ""
  }
  info <- c(info, sprintf("%s: %s, %d rows, %d warning(s)%s",
                          case$id, class(value)[1], NROW(value),
                          length(warns), warn_text))
}

writeLines(info, file.path(out_dir, "golden_info_current.txt"))

packages <- sort(loadedNamespaces())
env <- rbind(
  data.frame(item = "R", name = "R", value = as.character(getRversion())),
  data.frame(item = "package", name = packages,
             value = vapply(packages, function(p) {
               as.character(utils::packageVersion(p))
             }, character(1))),
  data.frame(item = "data file", name = reads,
             value = vapply(npswavacore::wava_data_path(reads),
                            golden_checksum, character(1), USE.NAMES = FALSE))
)
utils::write.csv(env, file.path(out_dir, "golden_env_current.csv"),
                 row.names = FALSE)

# Every case ran: copy the new files over the old ones
copied <- file.copy(list.files(out_dir, full.names = TRUE), golden_dir,
                    overwrite = TRUE)
if (!all(copied)) stop("could not copy the golden files into ", golden_dir)
message("Golden files for ", length(current_cases), " case(s) written to ",
        golden_dir)
