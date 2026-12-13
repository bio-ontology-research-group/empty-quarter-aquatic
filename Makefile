# Water-system paper: rebuild the analyses from the genome files with one command.
#
#   cp reproduction/env.example.sh reproduction/env.sh    # set the paths of your site once
#   make                  every part below, in order, then the figures and the checks
#   make check            only the checks on the files in this package (minutes, no cluster)
#   make A B              single parts
#
# Each cluster step is submitted with `sbatch --wait`, so make returns when the step has finished and a
# second `make` continues after the last finished part (stamp files in .make/).
#
# Inputs: data/genomes (211 genome files), the reads of the 9 enrichment metagenomes and the 8 amplicon
# libraries (locations in reproduction/env.sh), the reference databases named there.
# `make genomes CATALOGUE=/path/to/release` first replaces the isolate genome files by those of a RAK-PR
# catalogue release (same culture names).
#
# State (24 Nov 2026): the order below is that of the re-execution of 11 to 13 November; the chain as a whole
# has not been run from this Makefile yet. Known limits of a rebuild from other assemblies:
#   - several scripts name genomes and contigs of this catalogue (211 array tasks; the replicon contigs of
#     MR60-2, MR60-28, EQ60_MAG03; the five halophile genera) and need these names updated;
#   - parts B and C also compare with the archived results; without them use FORWARD=1 (skips comparisons);
#   - the numbers in the manuscript are typed in the text; `make check` reports every one that differs.
SHELL   := /bin/bash
ENV     := reproduction/env.sh
SB      := sbatch --wait --parsable --export=ALL $(SBATCH_OPTS)
RUN      = set -euo pipefail; source $(ENV);
S       := .make
NGEN     = $$(($$(wc -l < data/genome_files.tsv) - 1))
FORWARD ?= 0

.PHONY: all check figures clean-stamps genomes
all: $(S)/A $(S)/B $(S)/C $(S)/D $(S)/E $(S)/F $(S)/G figures check

$(S)/.dir: ; mkdir -p $(S) && touch $@
$(ENV): ; @echo "copy reproduction/env.example.sh to $(ENV) and set the paths"; exit 1

genomes:
	@test -n "$(CATALOGUE)" || { echo "set CATALOGUE=/path/to/release"; exit 1; }
	python3 scripts/genomes_from_catalogue.py --catalogue $(CATALOGUE) --package .

# A: gene prediction, KOfam, CheckM2, GTDB-Tk, dRep, Prokka, trait tables
$(S)/A: $(ENV) $(S)/.dir
	$(RUN) A=reproduction/A_genomes/scripts; L=$$REPRO_A_WORK/logs; mkdir -p $$L; \
	 $(SB) -o $$L/%x_%j.out $$A/01_stage.sbatch; \
	 $(SB) -o $$L/%x_%j.out $$A/02_checkm2.sbatch & $(SB) -o $$L/%x_%j.out $$A/03_gtdbtk.sbatch & \
	 $(SB) -o $$L/%x_%A_%a.out --array=1-$(NGEN)%60 $$A/05_genes_markers.sbatch & \
	 $(SB) -o $$L/%x_%A_%a.out --array=1-$(NGEN)%50 $$A/07_prokka.sbatch & wait; \
	 $(SB) -o $$L/%x_%j.out $$A/04_drep.sbatch & $(SB) -o $$L/%x_%A_%a.out --array=1-$(NGEN)%50 $$A/06_kofamscan.sbatch & wait; \
	 $(SB) -o $$L/%x_%j.out $$A/08_collect.sbatch
	touch $@

# B: phylogeny, trait regression, pangenomes, reference similarity, mobile elements, replicon
$(S)/B: $(S)/A
	$(RUN) B=$$PWD/reproduction/B_comparative/scripts; mkdir -p $$B_WORK/logs; bash $$B/00_stage_inputs.sh; \
	 for s in 10_phylogeny 30_pangenome 40_endemicity 51_replicon; do $(SB) --chdir=$$B_WORK -o $$B_WORK/logs/%x_%j.out $$B/$$s.sbatch & done; \
	 $(SB) --chdir=$$B_WORK -o $$B_WORK/logs/%x_%A_%a.out --array=0-$$(( $(NGEN) - 1 ))%40 $$B/50_genomad_mobilome.sbatch & wait; \
	 $(SB) --chdir=$$B_WORK -o $$B_WORK/logs/%x_%j.out $$B/20_regression_ibex.sbatch; \
	 $(SB) --chdir=$$B_WORK -o $$B_WORK/logs/%x_%j.out $$B/60_summaries.sbatch; \
	 if [ $(FORWARD) = 0 ]; then bash $$B/run_local.sh; fi
	touch $@

# C: genome-scale models, flux tests, cross-feeding
$(S)/C: $(S)/A
	$(RUN) C=$$PWD/reproduction/C_models/scripts; mkdir -p $$C_WORK/logs; cd $$C_WORK; \
	 $(SB) -o logs/%x_%A_%a.out --array=1-$(NGEN)%40 $$C/01_gapsmith_rebuild.sbatch; \
	 $(SB) -o logs/%x_%j.out $$C/03_fba_rerun.sbatch rebuilt & $(SB) -o logs/%x_%j.out $$C/04_smetana_rerun.sbatch rebuilt & wait; \
	 $(SB) -o logs/%x_%A_%a.out --array=1-3 $$C/04b_smetana_detailed_only.sbatch rebuilt; \
	 $(SB) -o logs/%x_%j.out $$C/05_darkmatter_rerun.sbatch rebuilt
	touch $@

# D: read profiles of the enrichment metagenomes, amplicons, genus inventories, statistics
$(S)/D: $(ENV) $(S)/.dir
	$(RUN) D=$$PWD/reproduction/D_profiles/scripts; mkdir -p $$AQ_WORK/logs; cd $$AQ_WORK; \
	 $(SB) -o logs/%x_%A_%a.out --array=1-9 $$D/10_kraken_bracken.sbatch & $(SB) -o logs/%x_%j.out $$D/21_genus_map.sbatch & \
	 $(SB) -o logs/%x_%j.out $$D/30_ampliseq.sbatch & wait; $(SB) -o logs/%x_%j.out $$D/35_asv_tree.sbatch
	cd reproduction/D_profiles && python3 scripts/30_es_genus_table.py && python3 scripts/40_genus_inventories.py && \
	 Rscript scripts/50_permanova.R && python3 scripts/65_composition_chemistry.py && Rscript scripts/70_diversity.R && \
	 python3 scripts/75_figure_s3.py && python3 scripts/60_figures.py
	touch $@

# E: biosynthetic gene clusters
$(S)/E: $(ENV) $(S)/.dir
	$(RUN) E=$$PWD/reproduction/E_bgc/scripts; mkdir -p $$AQ_WORK/logs; cd $$AQ_WORK; \
	 $(SB) -o logs/%x_%j.out $$E/10_antismash.sbatch; $(SB) -o logs/%x_%j.out $$E/20_bigscape.sbatch
	cd reproduction/E_bgc && python3 scripts/30_region_summary.py && python3 scripts/40_gcf_summary.py && python3 scripts/50_gcf_figure.py
	touch $@

# F: protein families and structure search (about 39,000 core hours)
$(S)/F: $(ENV) $(S)/.dir
	$(RUN) F=$$PWD/reproduction/F_structure/scripts; mkdir -p $$AQ_WORK/logs; cd $$AQ_WORK; export NTASK=$${NTASK:-21}; \
	 $(SB) -o logs/%x_%j.out $$F/10_cluster.sbatch; \
	 $(SB) -o logs/%x_%A_%a.out --array=0-$$((NTASK-1)) $$F/20_prostt5_search.sbatch; $(SB) -o logs/%x_%j.out $$F/31_summarize.sbatch
	cd reproduction/F_structure && python3 scripts/40_table_s14.py
	touch $@

# G: candidate protein families
$(S)/G: $(S)/C
	$(RUN) G=$$PWD/reproduction/G_candidate_families/scripts; cd $$AQ_WORK; $(SB) -o logs/%x_%j.out $$G/10_prokka_npfam_mcl.sbatch
	cd reproduction/G_candidate_families && python3 scripts/05_gap_themes.py && python3 scripts/30_context.py
	touch $@

figures:
	python3 scripts/generate_clean_figures.py
	python3 scripts/revise_tiannyu_outputs.py "$(CURDIR)"

check:
	bash run_all_checks.sh

clean-stamps: ; rm -rf $(S)
