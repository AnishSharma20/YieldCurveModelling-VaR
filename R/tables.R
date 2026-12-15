# Format results for the paper's LaTeX tables

fmt <- function(x, d) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
fmt_p <- function(p) ifelse(is.na(p), "--", ifelse(p < 0.001, "$<$0.001", formatC(p, format = "f", digits = 3)))
signed <- function(x, d = 1) ifelse(is.na(x), "--", ifelse(x > 0, paste0("+", fmt(x, d)), ifelse(x < 0, paste0("$-$", fmt(-x, d)), fmt(0, d))))
signed_int <- function(x) ifelse(x > 0, paste0("+", x), ifelse(x < 0, paste0("$-$", -x), "0"))

star <- function(p) ifelse(!is.na(p) & p < 0.05, "\\sig", "")
tick <- function(x) ifelse(x, "\\inmcs", "")
counts <- function(...) paste(c(...), collapse = "/")

row <- function(...) paste0("    ", paste(c(...), collapse = " & "), " \\\\")
indent <- function(label, ...) row(paste0("\\TabIndent ", label), ...)
group <- function(n, title) sprintf("    \\TabGroup{%d}{%s}", n, title)
panel_head <- function(n, title) sprintf("    \\TabPanel{%d}{%s}", n, title)

# Save the table with its caption, label and note
write_table <- function(file, caption, label, blocks, note, setup = "\\TabSetup") {
  lines <- c("\\begin{table}[H]", paste0("  ", setup), sprintf("  \\caption{%s}", caption), sprintf("  \\label{%s}", label))

  for (k in seq_along(blocks)) {
    if (k > 1) lines <- c(lines, "", "  \\bigskip", "")
    lines <- c(lines, blocks[[k]])
  }
  writeLines(c(lines, "  \\begin{TabNote}", paste0("  ", note), "  \\end{TabNote}", "\\end{table}"), file.path(TABLE_DIR, file))
  invisible(file)
}

# Build one table panel from the column headings and data rows
tabular <- function(spec, header, body, panel = NULL) c(
  sprintf("  \\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}%s@{}}", spec),
  if (!is.null(panel)) panel, "    \\toprule", header, "    \\midrule", body, "    \\bottomrule", "  \\end{tabular*}")
