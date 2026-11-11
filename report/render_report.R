#!/usr/bin/env Rscript
# Render the RT-qPCR primer design QC report into a run's output folder.
#
#   Rscript report/render_report.R <output_dir> [output_html]
#
# Called automatically at the end of a run (report.render: true); run it by
# hand to re-render after editing report.Rmd.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript report/render_report.R <output_dir> [output_html]")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))

out_dir <- normalizePath(args[1], mustWork = TRUE)
output_html <- if (length(args) >= 2) args[2] else file.path(out_dir, "QC_report.html")

if (!rmarkdown::pandoc_available()) {
  # Outside the conda env pandoc is usually only shipped with RStudio/Quarto.
  candidates <- c(
    Sys.getenv("RSTUDIO_PANDOC"),
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
    "C:/Program Files/RStudio/bin/quarto/bin/tools",
    "C:/Program Files/RStudio/bin/pandoc",
    file.path(Sys.getenv("LOCALAPPDATA"), "Pandoc"),
    "/usr/lib/rstudio/bin/quarto/bin/tools",
    "/usr/local/bin"
  )
  for (cand in candidates) {
    exe <- file.path(cand, if (.Platform$OS.type == "windows") "pandoc.exe" else "pandoc")
    if (nzchar(cand) && file.exists(exe)) {
      Sys.setenv(RSTUDIO_PANDOC = cand)
      break
    }
  }
}
if (!rmarkdown::pandoc_available()) stop("pandoc not found; activate the rtqpcr-primers conda env")

# Knit intermediates go to a temp dir so the output folder only gains the HTML.
work <- file.path(tempdir(), "rtqpcr_report")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
rmarkdown::render(
  file.path(here, "report.Rmd"),
  output_file = basename(output_html),
  output_dir = dirname(normalizePath(output_html, mustWork = FALSE)),
  intermediates_dir = work,
  knit_root_dir = work,
  params = list(out_dir = out_dir),
  envir = new.env(),
  quiet = TRUE
)
cat("report:", output_html, "\n")
