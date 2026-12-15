#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# FMT_test_pipeline.R -- end-to-end test on the synthetic example inputs
#   FMT_PYTHON=$(which python3) Rscript tests/FMT_test_pipeline.R
# ---------------------------------------------------------------------------
fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(fa)) normalizePath(file.path(dirname(sub("^--file=", "", fa[1])), "..")) else normalizePath(".")
setwd(root)

rscript <- file.path(R.home("bin"), "Rscript")
py <- Sys.getenv("FMT_PYTHON", "python3")
fail <- 0
ok <- function(cond, msg) { cat(if (isTRUE(cond)) "  PASS  " else "  FAIL  ", msg, "\n", sep = "")
  if (!isTRUE(cond)) fail <<- fail + 1 }

# synthetic inputs are generated at test time, never committed
st_gen <- system2(py, "data/example/make_example.py", stdout = TRUE, stderr = TRUE)
if (!is.null(attr(st_gen, "status")) && attr(st_gen, "status") != 0) stop("example generation failed")

tmp <- tempfile("fmt_v92_"); dir.create(tmp, recursive = TRUE)
cfg <- yaml::read_yaml("config/config.yml")
cfg$paths$out_dir <- file.path(tmp, "out")
cfg_path <- file.path(tmp, "config.yml"); yaml::write_yaml(cfg, cfg_path)

st <- system2(rscript, c("scripts/FMT_run_all.R", cfg_path),
              stdout = file.path(tmp, "stdout.log"), stderr = file.path(tmp, "stderr.log"),
              env = c(paste0("FMT_PYTHON=", py), paste0("FMT_PROJECT_ROOT=", root)))
ok(st == 0, "pipeline exits 0")
if (st != 0) cat(readLines(file.path(tmp, "stderr.log")), sep = "\n")

final <- file.path(tmp, "out", "panels", cfg$panels$out)
ok(file.exists(final), paste("final PDF exists:", cfg$panels$out))
if (file.exists(final)) {
  code <- sprintf("import fitz;d=fitz.open(r'%s');p=d[0];print(p.rect.width,p.rect.height)", final)
  sz <- as.numeric(strsplit(system2(py, c("-c", shQuote(code)), stdout = TRUE)[1], " ")[[1]])
  ok(abs(sz[1] - 841.89) < 0.5 && abs(sz[2] - 595.28) < 0.5,
     sprintf("A4 landscape page size (%.1f x %.1f pt)", sz[1], sz[2]))
}
for (f in c(cfg$panels$a, cfg$panels$b, cfg$panels$c, cfg$panels$d)) {
  ok(file.exists(file.path(tmp, "out", "panels", f)), paste("panel exists:", f))
}

# negative: a missing metadata file must fail loudly
bad <- yaml::read_yaml("config/config.yml")
bad$paths$metadata <- "data/example/does_not_exist.xlsx"
bad$paths$out_dir <- file.path(tmp, "out_bad")
badp <- file.path(tmp, "bad.yml"); yaml::write_yaml(bad, badp)
st2 <- system2(rscript, c("scripts/FMT_run_all.R", badp),
               stdout = file.path(tmp, "bad_out.log"), stderr = file.path(tmp, "bad_err.log"),
               env = c(paste0("FMT_PYTHON=", py), paste0("FMT_PROJECT_ROOT=", root)))
ok(st2 != 0, "missing input causes non-zero exit")

cat(sprintf("\n%d failure(s)\n", fail))
if (fail > 0) quit(status = 1)
