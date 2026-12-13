# Validation for the Tiannyu revision, 13 December 2026

The seven targeted checks in `scripts/check_tiannyu_revision.py` and the full
`run_all_checks.sh` suite passed on IBEX (Slurm job 57783417, exit 0).

The suite verified the 211 genome assemblies, 211 protein sets and 210 metabolic
models against their recorded checksums; RAK-PR concordance; manuscript numbers;
regression, pangenome and metabolic outputs; all 16 workbook sheets; and the
A–G reproduction checks. Existing explained differences in parts A–C remain
recorded in their comparison reports. F/G validate the archived auxiliary tables,
not manuscript passages removed before this revision. Their previously prepared
check updates were retained, making that scope explicit in the suite output.

The targeted checks cover the multi-member GCF denominator, Sox Fisher test,
Figure 2 outlier, sample names and temperature, the 21 ORF labels, full circular
replicon coordinates, and corrected enrichment protocol statements.

The clean manuscript, clean supplement and both marked-up review copies compiled
without undefined references or duplicate labels. Overleaf's default main.tex is
a review wrapper; this repository retains the clean main.tex. The review comparison
uses the manuscript immediately before addressing Tiannyu's comments, rather than
an older repository commit with unrelated differences.

The revision regenerates figures and summaries from archived analysis outputs;
it does not rerun the entire assembly/annotation/modeling workflow. The Makefile's
complete reconstruction chain has not been rerun end-to-end. Python packages used
for the revision are recorded in `requirements-revision.txt`.

The tested working copy is on IBEX at:
`/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/publish-20261213/package`.

The original 836-family clustering record, precise trace-salt forms, two inherited
raster-panel palettes and the aquatic public deposit remain outstanding. They are
not represented as resolved by these checks. No response email was sent.
