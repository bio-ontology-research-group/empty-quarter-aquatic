# Site-specific locations used by the scripts in analyses-ibex/ (all were absolute paths on the
# KAUST IBEX cluster in the original runs). Copy this file, edit the values for your system and
# `source` it before submitting or running any script in this directory.
# Slurm account: export SBATCH_ACCOUNT=<your-account>. Log files go to ./logs/ of the submission
# directory (mkdir -p logs before sbatch).

# Roots of the original data trees (original: the project and scratch areas of the study).
export IBEX_PROJECT=/path/to/project            # holds EmptyQuarter_Data/ (assemblies, raw data)
export IBEX_SCRATCH=/path/to/scratch            # holds EmptyQuarter_Data/ (processed results)
# Working trees below those roots (original: <root>/<user>/metagenomics/...).
export EQ_METAGENOMICS_SCRATCH=$IBEX_SCRATCH/metagenomics   # databases/, 06_phage/, 06_aquatic_scavenging/
export EQ_METAGENOMICS_PROJECT=$IBEX_PROJECT/metagenomics   # copy of the above on project storage
export EQ_WORK_DIR=$EQ_METAGENOMICS_SCRATCH/07_aquatic_paper # per-analysis working directory (00_crosswalk, 02_salinity, ...)
export EQ_RAKPR_DIR=/path/to/rakpr-eqmgc        # RAK-PR pipeline directory (inputs.tsv, results/annotation/eggnog)
export CONDA_ROOT=/path/to/miniconda3           # conda installation providing the named environments
# Optional tool locations.
export GTDBTK_REFERENCE=/path/to/gtdb-tk-reference   # GTDB-Tk reference data (contains release226/skani/database)
export CCTYPER_DB=/path/to/cctyper/db                # CRISPRCasTyper database
# export SKANI=/path/to/skani                        # defaults to skani on PATH
