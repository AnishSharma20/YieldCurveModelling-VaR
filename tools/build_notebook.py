# Builds paper.ipynb from the R code and the generated tables.
# Run: python3 tools/build_notebook.py  (Python 3.10+, after Rscript run_all.R)

import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def md(text):
    return {"cell_type": "markdown", "metadata": {}, "source": text.strip("\n").splitlines(keepends=True)}


def code(text):
    return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
            "source": text.strip("\n").splitlines(keepends=True)}


TABLE_DIR = ROOT / "output" / "tables"

# Each number is tied to a file, so moving a table cannot renumber its references.
SECTIONS = [
    ("s5_1_replication.R", "5.1  Timing and scale in the EWMA benchmark", {
        "1": "tab_replication_scale.tex",
        "A1": "P1_scale-timing-hits-w4000-lower.tex",
        "A2": "P1_scale-timing-hits-w4000-upper.tex",
        "A3": "P1_specification-correction-2019.tex",
        "A4": "P1_specification-correction-2025.tex",
        "A5": "P1_scale-timing-score-w4000.tex",
    }),

    ("s5_2_volatility_models.R", "5.2  Modelling factor volatility", {
        "2": "tab_vol_model_screen.tex",
        "B1": "P1_volmodels-std-hits-lockstep-w4000-2025-aligned-lower.tex",
        "B2": "P1_volmodels-std-hits-lockstep-w4000-2025-aligned-upper.tex",
    }),

    ("s5_3_correlations.R", "5.3  Correlations between factors", {
        "3": "tab_corr_main.tex", "C1": "tab_app_rearrange.tex", "C2": "tab_app_corr_diag.tex",
        "C3": "tab_app_corr_hits_lower.tex", "C4": "tab_app_corr_hits_upper.tex",
    }),

    ("s5_4_combination.R", "5.4  Combining forecasts", {
        "4": "tab_comb.tex", "5": "tab_comb_tail.tex", "6": "tab_comb_subsets.tex",
        "D1": "tab_app_2019.tex", "D2": "tab_app_comb_subsets_2019.tex",
        "D3": "tab_app_comb_offset.tex", "D4": "tab_app_comb_maturity.tex",
    }),

    ("s5_5_components.R", "5.5  Three or six principal components", {
        "7": "tab_pca.tex", "E1": "tab_app_pca_coverage.tex",
    }),

    ("s5_6_caviar.R", "5.6  Comparing PCA forecasts with CAViaR", {
        "8": "tab_caviar.tex", "F1": "tab_app_caviar_all.tex",
        "F2": "tab_app_caviar_loss_corr.tex", "F3": "tab_app_comb_caviar.tex",
    }),

    ("s5_7_portfolio.R", "5.7  Portfolio Value-at-Risk", {
        "9": "tab_portfolio_direct.tex", "10": "tab_capital_charges.tex", "G1": "tab_app_hs_sweep.tex",
    }),

    ("app_h_i.R", "Appendices H and I  Coverage tests and yield changes", {
        "H1": "tab_app_dq.tex", "I1": "tab_app_bp_maturity.tex", "I2": "tab_app_bp_maturity_detail.tex",
    }),

]


def table_references():
    refs = {"sec:method-capital": "4.6.4"}

    for _, _, tables in SECTIONS:
        for number, filename in tables.items():
            labels = re.findall(r"\\label\{([^}]+)\}", (TABLE_DIR / filename).read_text())
            if len(labels) != 1 or labels[0] in refs or number in refs.values():
                raise ValueError(f"Missing or duplicate table label or number in {filename}")
            refs[labels[0]] = number

    return refs


REFS = table_references()


def clean_cell(c):
    c = c.strip()
    # Direct lookup makes an unknown label a build error.
    c = re.sub(r"~?\\ref\{([^}]*)\}", lambda m: (" " if m[0].startswith("~") else "") + REFS[m[1]], c)

    c = c.replace(r"\citep{chernozhukov2010}", "(Chernozhukov et al., 2010)")
    c = c.replace(r"$\ln 0.5/\ln\phi$", "ln(0.5) / ln(φ)").replace(r"$\phi$", "φ")
    c = c.replace(r"\times ", "× ").replace("10^{-4}", "10⁻⁴")
    c = c.replace("$^{*}$", "\\*").replace("\\checkmark{}", "✓")
    c = re.sub(r"\\TabIndent\s*", "&nbsp;&nbsp;", c)

    # Resolve the braces in subscripts before stripping the surrounding bold command.
    c = re.sub(r"\$p_\{(?:\\mathrm\{)?(UC|CC|DM)\}?\}\$", r"p_\1", c)
    c = re.sub(r"\\textbf\{([^}]*)\}", r"**\1**", c)
    c = c.replace("$^{\\dagger}$", "†").replace("\\sig", "\\*").replace("\\inmcs", "✓")

    c = c.replace("$<$", "<").replace("$-$", "−").replace("{,}", ",").replace("\\,", " ")
    c = c.replace("\\%", "%").replace("\\ ", " ").replace("--", "–")
    c = re.sub(r"\\citet\{[^}]*\}", "Pimentel et al. (2022)", c)

    c = re.sub(r"\$\\rho_\{(\d+)\}\$", r"ρ\1", c)
    c = re.sub(r"\$\\lambda=([0-9.]+)\$", r"λ = \1", c)
    c = re.sub(r"\$([^$]*)\$", r"\1", c)
    return c


def column_names(head):
    """Flatten grouped LaTeX headers so each Markdown column keeps its meaning."""
    rows = []

    for line in head.splitlines():
        if "&" not in line or r"\\" not in line:
            continue
        row = []
        for item in line.split(r"\\")[0].split("&"):
            span = re.fullmatch(r"\\multicolumn\{(\d+)\}\{c\}\{(.*)\}", item.strip())

            if span:
                row.extend([clean_cell(span[2])] * int(span[1]))
            else:
                row.append(clean_cell(item))
        rows.append(row)

    names = []
    for column in zip(*rows, strict=True):
        if column[0] == "Quantile (%)":
            names.append(column[-1] + "%")
        else:
            names.append(" ".join(filter(None, column)) or "Tail")

    return names


def tex_to_markdown(number, filename):
    text = (TABLE_DIR / filename).read_text()
    caption = re.search(r"\\caption\{(.*)\}", text)[1]
    note = re.search(r"\\begin\{TabNote\}\s*(.*?)\s*\\end\{TabNote\}", text, re.S)[1]
    out = [f"**Table {number}. {clean_cell(caption)}**", ""]

    for block in re.findall(r"\\begin\{tabular\*?\}.*?\\end\{tabular\*?\}", text, re.S):
        panel = re.search(r"\\TabPanel\{\d+\}\{([^}]*)\}", block)
        if panel:
            out += [f"**{clean_cell(panel[1])}**", ""]

        head, body = block.split(r"\midrule", 1)
        header = column_names(head)
        ncol = len(header)
        out.append("| " + " | ".join(header) + " |")
        out.append("|---|" + "---:|" * (ncol - 1))

        for line in body.splitlines():
            group = re.search(r"\\TabGroup\{\d+\}\{(.*)\}", line)
            subgroup = re.search(r"\\TabItalic\{([^}]+)\}", line)

            if group or subgroup:
                label = clean_cell((group or subgroup)[1])
                title = f"**{label}**" if group else f"*{label}*"
                out.append("| " + title + " |" * ncol)

            elif "&" in line and r"\\" in line:
                row = [clean_cell(c) for c in line.split(r"\\")[0].split("&")]
                if len(row) != ncol:
                    raise ValueError(f"{filename} has {len(row)} cells under {ncol} headers")
                out.append("| " + " | ".join(row) + " |")

        out.append("")
    out.append(clean_cell(note))
    return "\n".join(out)


def r_blocks(path):
    # Keep the preamble if it defines objects, even when there are no headings.
    for block in re.split(r"(?m)(?=^# ---- )", path.read_text()):
        if any(line.strip() and not line.lstrip().startswith("#") for line in block.splitlines()):
            yield block.strip("\n")


cells = [md("""
# Forecasting Value-at-Risk for US Treasury Yields Using Principal Components and Quantile Regression

Anish Deep Sharma, Philip Jenkins and Andrea Engelstad. Project thesis, TIØ4550, NTNU. Supervised by Morten Risstad.

The analysis uses the forecasts stored in `data/`. Run `Rscript run_all.R` to generate the 33 tables
and compare them with the paper. The notebook displays the tables saved in `output/tables/`.
""")]

for title, sources in [
    ("A  The forecasting model", ["R/forecasting.R"]),
    ("B  Evaluation", ["R/settings.R", "R/evaluation.R", "R/portfolio.R", "analysis/00_common.R"]),
]:
    cells.append(md(f"## {title}"))
    for source in sources:
        cells.extend(code(block) for block in r_blocks(ROOT / source))

with (ROOT / "check" / "comparison.csv").open() as file:
    checks = {r["table"]: r["status"] for r in csv.DictReader(file)}

for script, title, tables in SECTIONS:
    cells.append(md(f"## {title}\n\n`analysis/{script}`"))
    cells.extend(code(block) for block in r_blocks(ROOT / "analysis" / script))
    results = [f"{n} ({checks[f]})" for n, f in tables.items()]
    cells.append(md("**Saved table checks**  " + ", ".join(results)))
    for number, filename in tables.items():
        cells.append(md(tex_to_markdown(number, filename)))


for i, c in enumerate(cells):
    c["id"] = f"cell-{i:03d}"

nb = {"cells": cells, "metadata": {"kernelspec": {"display_name": "R", "language": "R", "name": "ir"},
      "language_info": {"name": "R"}}, "nbformat": 4, "nbformat_minor": 5}
(ROOT / "paper.ipynb").write_text(json.dumps(nb, indent=1, ensure_ascii=False))
print("paper.ipynb:", len(cells), "cells")
