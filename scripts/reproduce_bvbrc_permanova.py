#!/usr/bin/env python3
"""Reproduce the BV-BRC subsystem Jaccard PERMANOVA (Results, Fig. S8a) directly from Table S10.

Reads the 211 x 619 binary BV-BRC subsystem presence-absence matrix from Sheet 'Table S10' of
Supplementary_Tables_S1_to_S15.xlsx, runs marginal PERMANOVA (vegan::adonis2 on binary Jaccard
distances: d ~ site_norm + habitat, by = 'margin', permutations = 999, seed = 42), writes
analyses-ibex/10_comment_analyses/bvbrc_permanova.tsv, and verifies the manuscript values
(microhabitat R^2 = 0.096, site R^2 = 0.025, both P = 0.001).
"""
from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
from pathlib import Path
import openpyxl

ROOT = Path(__file__).resolve().parent.parent
XLSX = ROOT / "Supplementary_Tables_S1_to_S15.xlsx"
OUT_TSV = ROOT / "analyses-ibex" / "10_comment_analyses" / "bvbrc_permanova.tsv"


def main() -> int:
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
    ws = wb["Table S10"]
    rows = list(ws.iter_rows(min_row=3, values_only=True))
    wb.close()
    headers = [str(c) if c is not None else "" for c in rows[0]]
    data_rows = [r for r in rows[1:] if r and r[0] is not None]
    assert len(data_rows) == 211, f"Expected 211 genomes in Table S10, got {len(data_rows)}"

    idx_site = headers.index("site_norm")
    idx_hab = headers.index("habitat")
    sub_start = 14
    sub_cols = headers[sub_start:]
    assert len(sub_cols) == 619, f"Expected 619 BV-BRC subsystems, got {len(sub_cols)}"

    with tempfile.TemporaryDirectory() as td:
        mat_csv = Path(td) / "mat.csv"
        meta_csv = Path(td) / "meta.csv"
        res_tsv = Path(td) / "res.tsv"

        with mat_csv.open("w", newline="") as fm, meta_csv.open("w", newline="") as fmeta:
            wm = csv.writer(fm)
            wmeta = csv.writer(fmeta)
            wm.writerow([f"S{i}" for i in range(len(sub_cols))])
            wmeta.writerow(["site_norm", "habitat"])
            for r in data_rows:
                wmeta.writerow([str(r[idx_site]).strip(), str(r[idx_hab]).strip()])
                vals = []
                for v in r[sub_start : sub_start + len(sub_cols)]:
                    try:
                        vals.append(1 if float(v or 0) > 0 else 0)
                    except (TypeError, ValueError):
                        vals.append(0)
                wm.writerow(vals)

        r_script = f"""
suppressPackageStartupMessages(library(vegan))
mat <- read.csv("{mat_csv}")
meta <- read.csv("{meta_csv}")
d <- vegdist(mat, method = "jaccard", binary = TRUE)
set.seed(42)
fit <- adonis2(d ~ site_norm + habitat, data = meta, permutations = 999, by = "margin")
df <- data.frame(
  term = rownames(fit),
  df = fit$Df,
  sum_of_sqs = fit$SumOfSqs,
  R2 = fit$R2,
  F = fit$F,
  p_value = fit$`Pr(>F)`,
  stringsAsFactors = FALSE
)
write.table(df, file = "{res_tsv}", sep = "\\t", quote = FALSE, row.names = FALSE)
"""
        proc = subprocess.run(["Rscript", "-e", r_script], capture_output=True, text=True)
        if proc.returncode != 0:
            sys.stderr.write(proc.stderr)
            return proc.returncode

        OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
        OUT_TSV.write_text(res_tsv.read_text())

    with OUT_TSV.open() as fh:
        res = {r["term"]: r for r in csv.DictReader(fh, delimiter="\t")}

    r2_hab = float(res["habitat"]["R2"])
    p_hab = float(res["habitat"]["p_value"])
    r2_site = float(res["site_norm"]["R2"])
    p_site = float(res["site_norm"]["p_value"])
    assert round(r2_hab, 3) == 0.096 and p_hab == 0.001, (r2_hab, p_hab)
    assert round(r2_site, 3) == 0.025 and p_site == 0.001, (r2_site, p_site)
    print(
        f"BV-BRC Jaccard PERMANOVA reproduced from Table S10 (n=211, 619 subsystems): "
        f"microhabitat R2={r2_hab:.5f} (P={p_hab:.3f}), site R2={r2_site:.5f} (P={p_site:.3f})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
