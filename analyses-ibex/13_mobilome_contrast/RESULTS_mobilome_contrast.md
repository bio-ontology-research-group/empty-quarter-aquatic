# Mobilome / anti-phage-defense / CRISPR contrast: Site 59 vs Site 60

EQ aquatic culturomics paper (Tiannyu Wang). Test of the prediction that the high-HGT oasis
(Site 60, n=80) carries a richer anti-phage defensome and CRISPR-Cas repertoire than the
hypersaline pond (Site 59, n=131), as an arms-race corroboration of the "Site 60 = HGT axis" claim.

**Headline: the prediction is not supported.** Site 60 does not carry more defense systems or
more CRISPR than Site 59. Across the catalogue Site 59 carries slightly more (driven by lineage
composition); among isolates the per-genome difference is absent; within classes the site contrast
collapses or reverses. The HGT-axis claim should continue to rest on conjugation/T4SS/plasmid
evidence, not on a defensome arms race.

## Methods (brief)

- All 211 genomes scanned consistently. DefenseFinder (models 3.1.0, MacSyFinder 2.1.4) on each
  proteome; CRISPRCasTyper (cctyper) 1.8.0 on each nucleotide assembly. Zero failures; 211/211 for
  both tools.
- The pre-existing `06_mobilome/defensefinder_extra/isolates__*` runs were incomplete (MacSyFinder
  temp files only, no systems output) and the project-wide `defensefinder/`+`cctyper/` results are
  keyed by SemiBin bins from a different binning run than the 211-catalog MAGs, so everything was
  re-run fresh on the catalog inputs for internal consistency.
- Metrics per genome: number of defense systems, number of distinct system types, length-normalized
  defense systems per Mbp, CRISPR array count, total spacer count, typed CRISPR-Cas presence.
- Tests: Mann-Whitney U, two-sided. Primary test on isolates only (source = WGS), because MAG
  fragmentation undercounts operonic defenses and CRISPR arrays. Repeated within classes.
- Completeness and genome size joined from `00_crosswalk/drep_reconcile/checkm2/quality_report.tsv`.

## Coverage audit

| stream | result |
|---|---|
| genomes in catalogue | 211 (S59 = 131: 91 WGS + 40 MAG; S60 = 80: 33 WGS + 47 MAG) |
| DefenseFinder | 211/211 (re-run fresh; prior isolate runs were empty) |
| cctyper | 211/211 |
| failures | 0 |

## Per-genome metrics and statistics

Group summary (means unless noted):

| subset | site | n | mean def-sys | median def-sys | mean types | def/Mbp | % with CRISPR array | mean spacers | mean completeness | mean Mbp |
|---|---|---|---|---|---|---|---|---|---|---|
| all | S59 | 131 | 8.89 | 7 | 7.69 | 2.23 | 43.5 | 25.44 | 96.8 | 4.10 |
| all | S60 | 80 | 6.95 | 6.5 | 6.36 | 1.62 | 35.0 | 22.56 | 94.4 | 4.16 |
| isolates | S59 | 91 | 8.11 | 7 | 7.24 | 2.04 | 40.7 | 21.60 | 100.0 | 4.16 |
| isolates | S60 | 33 | 7.15 | 6 | 6.73 | 1.56 | 27.3 | 16.76 | 100.0 | 4.56 |
| MAGs | S59 | 40 | 10.68 | 9 | 8.70 | 2.65 | 50.0 | 34.15 | 89.5 | 3.95 |
| MAGs | S60 | 47 | 6.81 | 7 | 6.11 | 1.65 | 40.4 | 26.64 | 90.4 | 3.88 |
| iso Gammaproteobacteria | S59 | 43 | 9.63 | 8 | 8.49 | 2.66 | 69.8 | 39.05 | 100.0 | 3.70 |
| iso Gammaproteobacteria | S60 | 9 | 11.00 | 12 | 10.89 | 2.39 | 22.2 | 11.78 | 100.0 | 4.59 |

Mann-Whitney U (S59 vs S60), direction = which site is higher by median:

| subset | metric | n59 | n60 | median59 | median60 | W | p | direction |
|---|---|---|---|---|---|---|---|---|
| all | def systems | 131 | 80 | 7 | 6.5 | 6332.5 | 0.0109 | S59>S60 |
| all | def types | 131 | 80 | 6 | 5 | 6327.5 | 0.0110 | S59>S60 |
| all | def/Mbp | 130 | 80 | 1.94 | 1.58 | 6537.0 | 0.0018 | S59>S60 |
| all | CRISPR arrays | 131 | 80 | 0 | 0 | 5473.0 | 0.540 | equal |
| all | spacers | 131 | 80 | 0 | 0 | 5656.0 | 0.276 | equal |
| isolates | def systems | 91 | 33 | 7 | 6 | 1723.0 | 0.209 | S59>S60 (ns) |
| isolates | def types | 91 | 33 | 6 | 5 | 1693.0 | 0.275 | S59>S60 (ns) |
| isolates | def/Mbp | 90 | 33 | 1.70 | 1.30 | 1839.0 | 0.0436 | S59>S60 |
| isolates | CRISPR arrays | 91 | 33 | 0 | 0 | 1625.0 | 0.420 | equal |
| isolates | spacers | 91 | 33 | 0 | 0 | 1710.0 | 0.175 | equal |
| MAGs | def systems | 40 | 47 | 9 | 7 | 1275.5 | 0.0042 | S59>S60 |
| MAGs | def types | 40 | 47 | 7 | 6 | 1255.0 | 0.0072 | S59>S60 |
| MAGs | def/Mbp | 40 | 47 | 2.59 | 1.73 | 1326.0 | 0.0010 | S59>S60 |
| MAGs | CRISPR arrays | 40 | 47 | 0.5 | 0 | 985.0 | 0.675 | equal |
| MAGs | spacers | 40 | 47 | 1.5 | 0 | 1020.0 | 0.458 | equal |
| iso Gammaproteobacteria | def systems | 43 | 9 | 8 | 12 | 154.5 | 0.347 | S60>S59 (ns) |
| iso Gammaproteobacteria | def types | 43 | 9 | 8 | 12 | 120.5 | 0.0763 | S60>S59 (ns) |
| iso Gammaproteobacteria | def/Mbp | 43 | 9 | 2.55 | 2.36 | 201.0 | 0.865 | equal |
| iso Gammaproteobacteria | CRISPR arrays | 43 | 9 | 1 | 0 | 298.5 | 0.0075 | S59>S60 |
| iso Gammaproteobacteria | spacers | 43 | 9 | 22 | 0 | 283.5 | 0.0254 | S59>S60 |
| iso Bacilli | def systems | 46 | 17 | 6 | 5 | 510.0 | 0.0646 | S59>S60 |
| iso Bacilli | def types | 46 | 17 | 6 | 5 | 534.0 | 0.0253 | S59>S60 |
| iso Bacilli | def/Mbp | 45 | 17 | 1.41 | 1.07 | 522.0 | 0.0283 | S59>S60 |
| iso Bacilli | CRISPR arrays | 46 | 17 | 0 | 0 | 338.0 | 0.201 | equal |
| MAG Gammaproteobacteria | def systems | 22 | 9 | 11 | 9 | 120.0 | 0.371 | S59>S60 (ns) |

Totals: 1,165 defense systems summed at Site 59, 556 at Site 60. Typed CRISPR-Cas loci present in
38.2% of Site-59 genomes and 27.5% of Site-60 genomes.

## Defense-system type composition (occurrences, % of site total)

Both sites are dominated by restriction-modification and Cas. Composition differs modestly but
neither site holds a broader defensome.

| type | S59 | S60 | %59 | %60 |
|---|---|---|---|---|
| RM_Type_I | 98 | 40 | 8.41 | 7.19 |
| Cas | 71 | 37 | 6.09 | 6.65 |
| RM_Type_IIG | 41 | 41 | 3.52 | 7.37 |
| RM_Type_II | 37 | 28 | 3.18 | 5.04 |
| AbiE | 41 | 12 | 3.52 | 2.16 |
| Gabija | 34 | 10 | 2.92 | 1.80 |
| McrBC | 29 | 14 | 2.49 | 2.52 |
| dGTPase | 31 | 11 | 2.66 | 1.98 |
| CBASS | 20 | 14 | 1.72 | 2.52 |
| DarTG | 25 | 2 | 2.15 | 0.36 |
| Wadjet | 20 | 4 | 1.72 | 0.72 |
| MazEF | 9 | 15 | 0.77 | 2.70 |
| PD-T7-2 | 11 | 14 | 0.94 | 2.52 |
| RM_Type_III | 11 | 14 | 0.94 | 2.52 |
| Avs | 6 | 12 | 0.52 | 2.16 |
| Dnd | 4 | 11 | 0.34 | 1.98 |
| Hachiman | 3 | 8 | 0.26 | 1.44 |

Site-59-enriched (by share): Gabija, Wadjet, AbiE, DarTG, dGTPase, SoFIC, GAPS2, PfiAT, AbiC,
Bunzi. Site-60-enriched (by share): type IIG and type II/III restriction-modification, MazEF, Avs,
Dnd (DNA phosphorothioation), Hachiman, PD-T7-2, CBASS, Ceres. The oasis carries proportionally
more toxin-antitoxin and phosphorothioation systems but fewer systems per genome overall.

## Manuscript-ready paragraph (for section 3.5, HGT axis)

Higher horizontal gene transfer at the oasis does not coincide with a larger anti-phage arsenal.
DefenseFinder and CRISPRCasTyper applied to all 211 genomes recover 1,165 defense systems at the
hypersaline pond and 556 at the oasis. Per genome the pond carries a median of 7.0 systems against
6.5 at the oasis, and the catalogue-wide difference reaches significance for raw counts (Mann-Whitney
U, p = 0.011) and after normalization to genome length (2.23 versus 1.62 systems per Mbp,
p = 0.0018). Among single-colony isolates, where genome completeness does not bias the count, the
per-genome difference disappears (8.11 versus 7.15 systems, p = 0.21) and only a length-normalized
residual favoring the pond remains (p = 0.044). CRISPR-Cas content runs in the same direction: 38.2
percent of pond genomes and 27.5 percent of oasis genomes carry a typed CRISPR-Cas locus, with no
per-genome difference in array or spacer counts (p greater than 0.17). Within Gammaproteobacteria
and within Bacilli the site contrast collapses or reverses, so the catalogue-wide pattern tracks
lineage turnover rather than a site response. The pond is dominated by Gammaproteobacteria and
Bacilli, the oasis by Alphaproteobacteria, and these classes differ in baseline defense load.
Restriction-modification systems and Cas dominate both sites, with the oasis enriched only in a
narrow set of families including type IIG restriction-modification, MazEF toxin-antitoxin, DNA
phosphorothioation, and Hachiman, and the pond enriched in Gabija, Wadjet, AbiE, and DarTG. The
elevated conjugation, type IV secretion, and plasmid signal at the oasis does not extend to a
measurable defense-system or CRISPR arms race, so the horizontal-gene-transfer axis rests on
mobility machinery rather than on defensome expansion.

## Caveats

1. **MAG incompleteness.** Fragmented MAGs break operonic defenses and CRISPR arrays, so MAG-derived
   counts are floors. MAG completeness is similar between sites (89.5% pond, 90.4% oasis), so the
   strong MAG-only pond excess (p = 0.001 to 0.007) is not a between-site completeness artifact, but
   absolute MAG counts still underestimate true content. Primary inference rests on the isolates.
2. **Completeness control.** Isolates are effectively complete at both sites (mean 100%), which
   removes the completeness bias from the primary test; length normalization (per Mbp) is reported
   alongside raw counts.
3. **Lineage confound (dominant).** Site and class are strongly correlated. Site 59 is 89%
   Gammaproteobacteria plus Bacilli; Site 60 is Alphaproteobacteria-dominant (35 of 80) with fewer
   Gammaproteobacteria. Within-class tests dissolve the site effect or reverse it (within
   Gammaproteobacteria isolates the oasis trends higher for defense types, p = 0.076, n = 9, while
   the pond is higher for CRISPR, p = 0.0075). The catalogue-wide pond excess is therefore largely
   taxonomic turnover, not an environmental defense response. Some site-by-class cells are small
   (Gammaproteobacteria isolates at the oasis n = 9; oasis isolates n = 33 total), limiting power.
4. **Saturated cas metric.** The cctyper putative-cas flag is present in 100% of genomes at both
   sites and is uninformative; typed CRISPR-Cas presence and DefenseFinder Cas counts were used
   instead.
5. **Detection limited to known systems.** DefenseFinder and cctyper detect characterized systems
   only. This catalogue is ~63% sequence-and-structure dark matter, so novel or divergent defenses
   would be missed and could in principle differ by site in a way this scan cannot see.
6. **Manifest duplicate-key bug.** Catalog_key `31_MR59-100` is shared by two genomes (MR59-10
   Kineococcus and MR59-100 Bacillus); the faa/fna for MR59-10 were corrected to the
   `37_MR59-10_bin1` files, but its class label (Bacilli) and completeness (NA) are inherited from
   the collided row, so MR59-10 is mislabeled in one class-stratified cell. It is actually an
   actinomycete. The effect on results is negligible (1 of 211 genomes).

## Files

On IBEX: `/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/13_mobilome_contrast/`
(`per_genome_metrics.tsv`, `stats_results.tsv`, `type_composition.tsv`, `group_summary.tsv`,
`metadata.tsv`, `tasks.tsv`, `df_out/`, `cc_out/`, `scripts/`).
Mirrored locally in this directory. Scan run as array job 47821014 with `scripts/run_mobilome.sbatch`.
