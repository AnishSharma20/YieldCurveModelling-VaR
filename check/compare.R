# Compare each table with the version in the paper
# Run: Rscript check/compare.R

suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("VAR_ROOT", ".")
PAPER <- file.path(ROOT, "check", "paper_tables"); OURS <- file.path(ROOT, "output", "tables")

# Split each data row into cells and skip the headings and notes
cells_of <- function(file) {
  x <- readLines(file, warn = FALSE)
  x <- x[!grepl("^\\s*%", x)]
  x <- gsub("%.*$", "", x)

  note <- grep("begin\\{TabNote\\}", x); if (length(note)) x <- x[seq_len(note[1] - 1)]
  x <- x[grepl("\\\\\\\\", x) & grepl("&", x) & !grepl("multicolumn|cmidrule|toprule|Model &|Maturity &|Forecast &|Timing &|Comparison &|Specification &|Loss series &|Members &|Decay &|\\$h\\$ &", x)]
  rows <- lapply(x, function(r) { r <- sub("\\\\\\\\.*$", "", r); trimws(strsplit(r, "&", fixed = TRUE)[[1]]) })
  rbindlist(lapply(seq_along(rows), function(i) data.table(row = i, col = seq_along(rows[[i]]), cell = rows[[i]])))
}

normalise <- function(s) {
  marks <- paste0(if (grepl("textbf", s)) "B" else "", if (grepl("dagger", s)) "D" else "", if (grepl("\\\\sig|\\^\\{\\*\\}", s)) "S" else "", if (grepl("inmcs|checkmark", s)) "M" else "")
  v <- gsub("\\\\textbf\\{([^}]*)\\}", "\\1", s); v <- gsub("\\$\\^\\{\\\\dagger\\}\\$|\\\\sig|\\\\inmcs|\\\\TabIndent|\\$|\\\\,|\\{,\\}", "", v)
  v <- gsub("\\\\citet\\{[^}]*\\}", "", v); v <- gsub("\\s+", " ", trimws(v)); v <- gsub("^-$", "--", v)
  v <- gsub("<", "<", v, fixed = TRUE)
  paste0(v, if (nzchar(marks)) paste0(" [", marks, "]") else "")
}

known <- fread(file.path(ROOT, "check", "known_differences.csv"), colClasses = "character")
files <- sort(list.files(PAPER, pattern = "\\.tex$"))

res <- rbindlist(lapply(files, function(f) {
  ours <- file.path(OURS, f)
  if (!file.exists(ours)) return(data.table(table = f, status = "MISSING", n_cells = NA_integer_, n_diff = NA_integer_, first_diff = ""))

  a <- cells_of(file.path(PAPER, f)); b <- cells_of(ours)
  a[, v := vapply(cell, normalise, "")]; b[, v := vapply(cell, normalise, "")]
  m <- merge(a[, .(row, col, paper = v)], b[, .(row, col, ours = v)], by = c("row", "col"), all = TRUE)
  d <- m[is.na(paper) | is.na(ours) | paper != ours]

  k <- known[table == f]
  documented <- nrow(d) > 0 && nrow(d) == nrow(k) && all(paste(d$row, d$col, d$paper, d$ours) %in% paste(k$row, k$col, k$paper, k$ours))
  data.table(table = f, status = if (nrow(d) == 0) "OK" else if (documented) "OK (documented)" else "DIFF", n_cells = nrow(a), n_diff = nrow(d),
    first_diff = if (nrow(d)) sprintf("row %d col %d: paper '%s' ours '%s'", d$row[1], d$col[1], d$paper[1], d$ours[1]) else "")
}))

fwrite(res, file.path(ROOT, "check", "comparison.csv"))
print(res[, .(table, status, n_cells, n_diff, first_diff = substr(first_diff, 1, 110))])
cat(sprintf("\n%d of %d tables identical to the paper, %d with documented rounding differences\n", sum(res$status == "OK"), nrow(res), sum(res$status == "OK (documented)")))
if (!all(res$status %in% c("OK", "OK (documented)")) && !identical(Sys.getenv("COMPARE_NO_STOP"), "1")) stop("tables differ from the paper")
