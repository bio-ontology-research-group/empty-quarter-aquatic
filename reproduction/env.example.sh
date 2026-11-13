# Site-specific locations used by the scripts in reproduction/{A_genomes,B_comparative,C_models}/scripts
# (all were absolute paths on the KAUST IBEX cluster in the original runs). Copy this file to env.sh,
# edit the values for your system and `source` it before running or submitting any script there.
# Scripts stop with a clear message when a variable they need is unset.
#
# Slurm: export SBATCH_ACCOUNT=<your-account>. #SBATCH --output lines are relative (logs/...) and cannot
# expand variables; submit from a directory that has a logs/ sub-directory (mkdir -p logs) or override on the
# command line, e.g.  sbatch --chdir="$B_WORK" -o "$B_WORK/logs/%x_%j.out" <script>.sbatch
# Temporary files: scripts set TMPDIR below their own work directory ($B_WORK/tmp, $C_WORK/tmp, ...);
# never use /tmp.  Values in comments are documentation only (the 2026-11-11 run on KAUST IBEX).

# ---- shared ---------------------------------------------------------------------------------------------
# Package root: the repository root holding data/, provenance/ and analyses-ibex/ (default: parent of reproduction/).
export PKG_ROOT="${PKG_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
# conda installation providing the named environments (checkm2, drep, genomad-env, defensefinder, gapseq-env, ...).
export CONDA_ROOT=/path/to/miniconda3
# GTDB-Tk reference data (same name as in analyses-ibex/env.example.sh; contains release226/skani/database).
export GTDBTK_REFERENCE=/path/to/gtdb-tk-reference
export GTDBTK_DATA_PATH=$GTDBTK_REFERENCE/release226   # release 226 data; `module load gtdb-tk/2.5.2` also sets it
# Roots of the original data trees (as in analyses-ibex/env.example.sh); only part C (dark matter) needs IBEX_SCRATCH.
export IBEX_SCRATCH=/path/to/scratch                   # holds EmptyQuarter_Data/
# EQ_METAGENOMICS_SCRATCH and EQ_WORK_DIR are exported by 05_darkmatter_rerun.sbatch from $C_WORK (not set here).
# Short directory for tools that open AF_UNIX sockets under TMPDIR (path limit 107 characters).
export SHORT_TMP_ROOT=${SHORT_TMP_ROOT:-$HOME/.rtmp}   # part A (GTDB-Tk, CheckM2, dRep); default is this value
# export SHORT_TMPDIR=/path/to/short/tmp               # part B (10_phylogeny, 30_pangenome); default $B_WORK/tmp

# ---- part A: genomes ------------------------------------------------------------------------------------
export GENOME_DIR=$PKG_ROOT/data/genomes               # the 211 gzipped assemblies of the package
export REPRO_A_WORK=$PWD/A_genomes_work                # intermediates (several GB)
export REPRO_SHARED=$REPRO_A_WORK/shared               # tables published for the other parts
export CHECKM2DB=/path/to/CheckM2_database/uniref100.KO.1.dmnd   # CheckM2 database v3
export KOFAM_PROFILE_DIR=/path/to/kofam_profiles/profiles         # K*.hmm and prokaryote.hal (KofamScan layout)
export KOFAM_KO_LIST=/path/to/kofam_ko_list.tsv                   # ko_list with adaptive thresholds
export MOD_KOFAMSCAN=kofamscan/1.0a                    # Lmod module names; leave empty if tools are on PATH
export MOD_PRODIGAL=prodigal/2.6.3
export MOD_HMMER=hmmer/3.3.2
export MOD_GTDBTK=gtdb-tk/2.5.2
export MOD_BARRNAP=barrnap/0.9
export MOD_PROKKA=prokka/1.14.6
export TARGET_HMM=$PKG_ROOT/analyses-ibex/10_comment_analyses/target.hmm
export TARGET_THRESH=$PKG_ROOT/analyses-ibex/10_comment_analyses/ko_thresh.tsv
export NEW_TARGET_THRESH=$PKG_ROOT/analyses-ibex/12_phylo_trait/scripts/new_ko_thresh.tsv
export PFAM_RUBISCO_HMM=$REPRO_A_WORK/db/rubisco_pfam.hmm         # PF02788, PF00016, PF00101, hmmpressed
# Optional (part A): GENOME_FILES_TSV (default $GENOME_DIR/../genome_files.tsv), STAGE_DEPENDENCY (afterok:<jobid>
# for run_all.sh), and for 00_fill_inputs_from_cluster.sbatch (needs access to the original cluster files):
# export ORIG_ASSEMBLY_LIST=/path/to/assembly_list.tsv ; FILL_DEST=<dir> ; FILL_EXT=.fa.gz

# ---- part B: comparative --------------------------------------------------------------------------------
export B_WORK=$PWD/B_work                              # bulky intermediates; on a cluster file system
export B_RESULTS=$PKG_ROOT/reproduction/B_comparative/results   # small tables, rebuilt trees
export GENOMAD_DB=/path/to/genomad_db                  # geNomad database v1.9
export CCTYPER_DB=/path/to/cctyper_db                  # CRISPRCasTyper database
export SKANI_DB=$GTDBTK_DATA_PATH/skani/database       # skani sketch of the GTDB R226 species representatives
export R_LIBS=/path/to/r-library                       # holds ape, caper, phylolm, phangorn
export SHORT_TMPDIR=$B_WORK/t
# Optional (part B): CONTENT_SHA (sha256/basename list for 00_stage_inputs.sh and 01_alt_map.sh); for
# 51_replicon.sbatch: READS_MR60_2, READS_MR60_28, READS_60WR1, RAKPR_MR60_2, RAKPR_MR60_28, KOFAM_PROFILES,
# KOFAM_KOLIST (see the usage line of that script).

# ---- part C: models -------------------------------------------------------------------------------------
export C_WORK=/path/to/repro/C_models                  # inputs/, rebuilt/, results/, logs/, tmp/ are created below it
export EQ_TOOLS=/path/to/tools                         # holds gapsmith/bin/gapsmith, gapsmith/data_merged, cobra-venv/
export EQ_ORIG_MODELS=/path/to/06_aquatic_scavenging/gapsmith_models   # ORIGINAL gapsmith output, one dir per genome
export EQ_SMETANA_ENV=/path/to/09_metabolic_complementarity/micromamba/envs/metabolism   # smetana 1.2.1, reframed 1.6.0
export EQ_GENOME_META=/path/to/final_metadata/metadata_new.tsv        # GTDB class per genome (metadata_new.tsv)
export EQ_STRUCT_ORIG=/path/to/assemblies/analysis_result            # original structural-annotation output
export FOLDSEEK_BIN=/path/to/foldseek                  # Foldseek 10.941cd33
export PROSTT5_WEIGHTS=/path/to/prostt5/weights
export AFDB50_DB=/path/to/afdb50/afdb50                # AFDB50 target database prefix
export ORIG_CROSSWALK=/path/to/09_metabolic_complementarity/crosswalk.tsv   # crosswalk of the original SMETANA run
export PKG_09=/path/to/package/analyses-ibex/09_metabolic_complementarity   # package copies of the scripts
export ORIG_00_CROSSWALK=/path/to/00_crosswalk/crosswalk.tsv
export PKG_11=/path/to/package/analyses-ibex/11_darkmatter_context/scripts
# SCAV_RUN is exported by 03_fba_rerun.sbatch for the original_fba/*.py scripts (not set here).
# Optional (part C): PKG_SEQ_DIR (sequence DB of the bioconda gapseq-1.4.0 package), GAPSMITH_BIN, GAPSMITH_DATA,
# COBRA_PY, REBUILD_SET, SEQ_DIR, FOLDSEEK_MODULE (foldseek/10-941cd33), MMSEQS_MODULE (mmseqs2/13.4).

# --- Parts D (taxonomic profiles), E (biosynthetic gene clusters), F (structural annotation) ---
# Run on KAUST Shaheen III with Singularity images; any Slurm cluster with Singularity works.
export AQ_ROOT=/path/to/aquatic-repro          # inputs/, db/, sw/images/, scripts/pkg/ (read-only for jobs)
export AQ_WORK=/path/to/scratch/aquatic-repro  # job outputs
# export AQ_SCRIPTS=$AQ_ROOT/scripts/pkg       # location of reproduction/{D_profiles,E_bgc,F_structure}
# export BRACKEN_READ_LENGTH=300 BRACKEN_THRESHOLD=10 CHUNK_SIZE=4000 PROSTT5_PARALLEL=8
