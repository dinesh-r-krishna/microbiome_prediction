##############################################################################
# revision_export_figures.R
#
# Purpose:
#   Re-exports all revision figures from PDF to PNG (300 dpi) and
#   TIFF (300 dpi, LZW compression) for journal submission.
#
# Run from the repository root directory.
#
# Inputs:  figures/revision/*.pdf
# Outputs: figures/revision/png/*.png
#          figures/revision/tiff/*.tiff
#
# Note: This script was added during manuscript revision and does not
#       modify any original analysis scripts or results.
##############################################################################

fig_dir  <- "figures/revision"
png_dir  <- file.path(fig_dir, "png")
tiff_dir <- file.path(fig_dir, "tiff")
dir.create(png_dir,  showWarnings=FALSE, recursive=TRUE)
dir.create(tiff_dir, showWarnings=FALSE, recursive=TRUE)


# ── Check for required packages ───────────────────────────────────────────
needed <- c("pdftools", "png")
for (pkg in needed) {
  if (!requireNamespace(pkg, quietly=TRUE)) {
    message("Installing: ", pkg)
    install.packages(pkg)
  }
}
library(pdftools)

# ── Find all PDFs ─────────────────────────────────────────────────────────
pdfs <- list.files(fig_dir, pattern="\\.pdf$", full.names=TRUE)
cat(sprintf("Found %d PDF files.\n", length(pdfs)))

# ── Convert each PDF ─────────────────────────────────────────────────────
dpi <- 300   # publication quality

for (pdf_path in pdfs) {
  stem <- tools::file_path_sans_ext(basename(pdf_path))
  cat(sprintf("\nProcessing: %s\n", basename(pdf_path)))

  # pdftools::pdf_render_page returns a raw raster array
  tryCatch({
    # Page 1 only (all our figures are single-page PDFs)
    raster_raw <- pdftools::pdf_render_page(pdf_path, page=1, dpi=dpi, numeric=FALSE)

    # ── Save as PNG ───────────────────────────────────────────────────────
    png_out <- file.path(png_dir, paste0(stem, ".png"))
    png::writePNG(raster_raw, target=png_out)
    png_kb <- round(file.info(png_out)$size / 1024, 1)
    cat(sprintf("  PNG:  %s  (%s KB)\n", basename(png_out), png_kb))

    # ── Save as TIFF ──────────────────────────────────────────────────────
    tiff_out <- file.path(tiff_dir, paste0(stem, ".tiff"))
    # Use grDevices to write TIFF (no extra package needed)
    tiff(filename=tiff_out,
         width=dim(raster_raw)[2], height=dim(raster_raw)[1],
         units="px", res=dpi, compression="lzw")
    grid::grid.raster(raster_raw)
    dev.off()
    tiff_kb <- round(file.info(tiff_out)$size / 1024, 1)
    cat(sprintf("  TIFF: %s  (%s KB)\n", basename(tiff_out), tiff_kb))

  }, error=function(e) {
    cat(sprintf("  ERROR for %s: %s\n", basename(pdf_path), conditionMessage(e)))
  })
}

# ── Summary ───────────────────────────────────────────────────────────────
cat("\n=== DONE ===\n")
png_files  <- list.files(png_dir,  pattern="\\.png$")
tiff_files <- list.files(tiff_dir, pattern="\\.tiff$")
cat(sprintf("PNG  files created:  %d  -> %s\n", length(png_files),  png_dir))
cat(sprintf("TIFF files created:  %d  -> %s\n", length(tiff_files), tiff_dir))

if (length(png_files) < length(pdfs)) {
  cat("\nMissing PNGs (check errors above):\n")
  expected <- tools::file_path_sans_ext(basename(pdfs))
  got      <- tools::file_path_sans_ext(png_files)
  cat(paste(" -", setdiff(expected, got), collapse="\n"), "\n")
}
