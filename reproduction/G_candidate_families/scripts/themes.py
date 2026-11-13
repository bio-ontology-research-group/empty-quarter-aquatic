"""Keyword sets shared by the gap-theme and gene-context steps (unchanged from the first analysis,
analyses-ibex/11_darkmatter_context/scripts/dm_context.py)."""
import re
THEMES = {
    "osmolyte": ["ECTOINE", "BETAINE", "CHOLINE-BETAINE", "GLYCINEBETAINE", "TREHALOSE", "GLUCOSYLGLYCEROL", "PROLINE", "OSMOPROT",
                 "TAURINE-TRANS", "DMSP", "SUCROSE-SYN", "GLUTAMATE-SYN", "GLUTAMATE-DEG"],
    "sulfur": ["SULF", "SULPH", "THIOSULF", "SOX", "DESULFON", "DISSULF", "FESULFOX", "TAURINEDEG", "TOLSULFDEG", "DMSP", "CYSTEINE",
               "METHIONINE-DEG", "ASSIM-SULFRED"],
    "carbon_fixation": ["CALVIN", "CBB", "RUBISCO", "CO2", "REDUCTIVE-TCA", "WOOD-LJUNGDAHL", "3-HYDROXYPROPIONATE", "CARBON-FIX",
                        "RIBULOSE-BISPHOSPHATE"],
    "nitrogen": ["NITROGEN-FIX", "NIF", "N2FIX", "AMMONIA-ASSIM", "NITRATE-RED", "NITRITE", "DENITR", "NITRIF", "GLUTAMINE-SYN",
                 "NITROGEN-ASSIM"],
}
GENE_ANCHORS = {
    "osmolyte": ["ectA", "ectB", "ectC", "ectD", "betA", "betB", "betI", "betT", "proV", "proW", "proX", "opuA", "opuB", "opuC", "opuD",
                 "otsA", "otsB", "treS", "treY", "treZ", "ggpS", "ggpP", "ectoine", "glycine betaine", "trehalose", "osmoprotect",
                 "choline dehydrogenase", "compatible solute"],
    "sulfur": ["soxA", "soxB", "soxC", "soxX", "soxY", "soxZ", "dsrA", "dsrB", "aprA", "aprB", "sat", "cysD", "cysN", "cysC", "cysH",
               "cysI", "cysJ", "cysK", "cysM", "phsA", "ssuA", "ssuB", "ssuC", "ssuD", "ssuE", "tauA", "tauB", "tauC", "tauD", "sulfite",
               "thiosulfate", "sulfate adenylyl", "sulfur", "sulfonate", "alkanesulfonate", "sulfatase"],
    "carbon_fixation": ["cbbL", "cbbS", "cbbM", "rbcL", "rbcS", "prkB", "prk", "ribulose-bisphosphate", "ribulose bisphosphate",
                        "rubisco", "phosphoribulokinase", "carbon dioxide"],
    "nitrogen": ["nifH", "nifD", "nifK", "nifE", "nifN", "nifB", "nifA", "nifS", "nifU", "nifV", "narG", "narH", "narI", "napA", "napB",
                 "nirK", "nirS", "nirB", "nirD", "norB", "nosZ", "nasA", "nasB", "glnA", "gltB", "gltD", "nitrogenase",
                 "nitrate reductase", "nitrite reductase", "glutamine synthetase", "ammonium"],
}
def theme_of_pathway(pw):
    pwu = pw.upper().strip("|")
    for theme, kws in THEMES.items():
        if any(kw in pwu for kw in kws): return theme
    return None
def theme_of_gene(gene, product):
    text = (gene + " " + product).lower()
    for theme, anchors in GENE_ANCHORS.items():
        for a in anchors:
            al = a.lower()
            if (al in text) if " " in al else re.search(r"\b" + re.escape(al) + r"\b", text): return theme
    return None
