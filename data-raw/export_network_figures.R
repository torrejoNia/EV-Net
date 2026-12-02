# Export the signalling-path networks of the use-case tutorials as SVG, PDF and PNG.
#
# The tutorials draw the networks with DiagrammeR, which renders them in the browser
# (an HTML widget), so knitting does not produce image files. This script takes the
# Graphviz description of each network from the knitted tutorial (.md), renders it
# in headless Google Chrome (no Graphviz, V8 or librsvg needed) and saves
#   vignettes/figures/use_case_<n>-network.svg / .pdf (vector) / .png (300 dpi)
# (layered layout), or use_case_<n>-network-tutorial-layout.* with NETWORK_LAYOUT=tutorial
#
# Run from the root of the repository after knitting the tutorials:
#   Rscript data-raw/export_network_figures.R
#   NETWORK_LAYOUT=tutorial Rscript data-raw/export_network_figures.R
# Needs Google Chrome or Chromium (set CHROME to its path if it is not google-chrome).

chrome <- Sys.getenv("CHROME", "google-chrome")
# Layout: "dot" (layered: EV cargo at the top, target genes at the bottom; compact) or
# "tutorial" (the fixed node positions used in the tutorials)
layout <- Sys.getenv("NETWORK_LAYOUT", "dot")
tutorials <- c(use_case_1 = "vignettes/Use_case_1_Effect_of_gut_EVs_in_KC_TabulaMurisAtlas.md",
               use_case_3 = "vignettes/Use_case_3_Effect_of_MLP29_EVs_on_fibroblasts.md",
               use_case_4 = "vignettes/Use_case_4_Effect_of_M1_macrophage_EVs_on_melanoma_cells.md")
out_dir <- "vignettes/figures"
suffix <- if (layout == "dot") "-network" else "-network-tutorial-layout"
tmp <- tempfile("networks"); dir.create(tmp)

run_chrome <- function(...) {
  system2(chrome, c("--headless=new", "--disable-gpu", "--hide-scrollbars", "--no-first-run",
                    "--virtual-time-budget=20000", ...), stdout = TRUE, stderr = FALSE)
}

for (uc in names(tutorials)) {
  md <- paste(readLines(tutorials[[uc]], warn = FALSE), collapse = "\n")
  json <- regmatches(md, regexpr('(?<=data-for="htmlwidget-)[^"]+">\\{"x":\\{"diagram".*?</script>', md, perl = TRUE))
  if (length(json) == 0) { message(uc, ": no network found"); next }
  json <- sub("^[^>]+>", "", sub("</script>$", "", json))
  diagram <- jsonlite::fromJSON(json)$x$diagram
  if (layout == "dot") {
    diagram <- sub('layout = "neato"', 'layout = "dot", rankdir = "TB", nodesep = "0.35", ranksep = "0.6"', diagram, fixed = TRUE)
    diagram <- gsub(', pos = "[^"]*"', "", diagram)
  }

  # 1. Render the Graphviz description in Chrome and keep the SVG it produces
  html <- file.path(tmp, paste0(uc, ".html"))
  htmlwidgets::saveWidget(DiagrammeR::grViz(diagram), html, selfcontained = FALSE, libdir = file.path(tmp, "lib"))
  dom <- paste(run_chrome("--dump-dom", paste0("file://", html)), collapse = "\n")
  svg <- regmatches(dom, regexpr("<svg[^>]*>.*?</svg>", dom))
  if (length(svg) == 0) stop(uc, ": Chrome did not render the network")
  # The widget replaces Graphviz's width and height with a 100% style; restore the size
  # from the viewBox (in points) and keep a single set of namespace declarations
  vb <- as.numeric(strsplit(sub('.*viewBox="([^"]+)".*', "\\1", substr(svg, 1, 1000)), " ")[[1]])
  w <- vb[3]; h <- vb[4]
  open_tag <- regmatches(svg, regexpr("<svg[^>]*>", svg))
  new_tag <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="%gpt" height="%gpt" viewBox="%s">',
                     w, h, paste(vb, collapse = " "))
  svg <- sub(open_tag, new_tag, svg, fixed = TRUE)
  svg_file <- file.path(out_dir, paste0(uc, suffix, ".svg"))
  writeLines(c('<?xml version="1.0" encoding="UTF-8"?>', svg), svg_file)

  # 2. PDF (vector) and PNG (300 dpi) from the SVG
  page <- file.path(tmp, paste0(uc, "_page.html"))
  writeLines(c("<html><head><style>",
               sprintf("@page { size: %.1fpt %.1fpt; margin: 0 } html, body { margin: 0; padding: 0; background: white }", w, h),
               "</style></head><body>", svg, "</body></html>"), page)
  pdf_file <- file.path(out_dir, paste0(uc, suffix, ".pdf"))
  run_chrome("--no-pdf-header-footer", paste0("--print-to-pdf=", normalizePath(pdf_file, mustWork = FALSE)), paste0("file://", page))
  png_file <- file.path(out_dir, paste0(uc, suffix, ".png"))
  scale <- 300 / 72
  run_chrome(sprintf("--window-size=%d,%d", ceiling(w * 96 / 72), ceiling(h * 96 / 72)),
             sprintf("--force-device-scale-factor=%.3f", scale * 72 / 96),
             paste0("--screenshot=", normalizePath(png_file, mustWork = FALSE)), paste0("file://", page))
  message(uc, ": ", basename(svg_file), ", ", basename(pdf_file), ", ", basename(png_file),
          sprintf(" (%.0f x %.0f pt)", w, h))
}
