#!/usr/bin/env Rscript
# Render the pre-mRNA primer design QC report into a run's output folder.
#
#   Rscript premrna_designer/report/render_premrna_report.R <output_dir>
#
# Called automatically at the end of a run (report.render: true).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript premrna_designer/report/render_premrna_report.R <output_dir>")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
out_dir <- normalizePath(args[1], mustWork = TRUE)

if (!rmarkdown::pandoc_available()) {
  # Outside the conda env pandoc is usually only shipped with RStudio/Quarto.
  candidates <- c(
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
    "C:/Program Files/RStudio/bin/quarto/bin/tools",
    "C:/Program Files/RStudio/bin/pandoc",
    file.path(Sys.getenv("LOCALAPPDATA"), "Pandoc"),
    "/usr/lib/rstudio/bin/quarto/bin/tools",
    "/usr/local/bin"
  )
  for (cand in candidates) {
    if (file.exists(file.path(cand, if (.Platform$OS.type == "windows") "pandoc.exe" else "pandoc"))) {
      rmarkdown::find_pandoc(cache = FALSE, dir = cand)
      break
    }
  }
}
if (!rmarkdown::pandoc_available()) stop("pandoc not found; activate the rtqpcr-primers conda env")

work <- file.path(tempdir(), "premrna_report")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
rmarkdown::render(
  file.path(here, "premrna_report.Rmd"),
  output_file = "premRNA_QC_report.html", output_dir = out_dir,
  intermediates_dir = work, knit_root_dir = work,
  params = list(out_dir = out_dir), envir = new.env(), quiet = TRUE
)
