"""
pd_genes.py
-----------
Registry for the seven ClinGen-curated Parkinson's disease genes, so the same
pipeline (gnomAD -> AlphaMissense -> domains -> known-pathogenic) works for any
of them, not just LRRK2.

For each gene:
  uniprot     -> AlphaMissense / structure lookups
  ensembl     -> gnomAD variant fetch (fetch_gnomad_variants)
  inheritance -> AD (dominant), AR (recessive), or risk factor
  mechanism   -> why variants cause disease (matters for interpreting scores)
  known_pathogenic -> established pathogenic MISSENSE variants (validation set)
  notes       -> caveats the tool must respect

IMPORTANT CAVEATS baked into the notes:
  * GBA1 uses two numbering systems. Clinical literature uses "legacy" numbering
    (mature protein, minus the 39-aa signal peptide); AlphaMissense/UniProt use
    full-precursor numbering. So legacy N370S = N409S here, and L444P = L483P.
    Always feed the tool the precursor numbering.
  * PRKN, PINK1, PARK7 are recessive and frequently caused by copy-number
    deletions/duplications, which AlphaMissense cannot score. Missense is only
    part of their pathogenic spectrum.
"""

GENE_REGISTRY = {
    "LRRK2": {
        "uniprot": "Q5S007", "ensembl": "ENSG00000188906",
        "canonical_tx": "ENST00000298910", "length": 2527,
        "inheritance": "AD", "mechanism": "gain-of-function (increased kinase activity)",
        "known_pathogenic": {"N1437H", "R1441C", "R1441G", "R1441H",
                             "Y1699C", "G2019S", "I2020T"},
        "known_risk": {"G2385R", "R1628P"},  # common East Asian risk alleles
        "notes": "Most common monogenic cause. Variants cluster in ROC-COR / kinase. "
                 "G2385R/R1628P are common East Asian RISK alleles (not Mendelian).",
    },
    "SNCA": {
        "uniprot": "P37840", "ensembl": "ENSG00000145335",
        "canonical_tx": "ENST00000394991", "length": 140,
        "inheritance": "AD", "mechanism": "gain-of-function (aggregation-prone alpha-synuclein)",
        "known_pathogenic": {"A30P", "A30G", "E46K", "H50Q", "G51D", "A53T", "A53E", "A53V"},
        "notes": "Also causes disease via whole-gene duplication/triplication (dosage), "
                 "which is not a missense event.",
    },
    "VPS35": {
        "uniprot": "Q96QK1", "ensembl": "ENSG00000069329",
        "canonical_tx": "ENST00000299138", "length": 796,
        "inheritance": "AD", "mechanism": "retromer trafficking defect",
        "known_pathogenic": {"D620N"},
        "notes": "D620N is the one well-established pathogenic missense; others remain VUS.",
    },
    "GBA1": {
        "uniprot": "P04062", "ensembl": "ENSG00000177628",
        "canonical_tx": "ENST00000368373", "length": 536,
        "inheritance": "risk factor", "mechanism": "lysosomal glucocerebrosidase deficiency",
        "known_pathogenic": {"N409S", "L483P"},  # legacy N370S / L444P
        "known_risk": {"E365K", "T408M"},  # legacy E326K / T369M — common coding risk alleles
        "notes": "STRONGEST common genetic risk factor for PD (not fully penetrant). "
                 "NUMBERING: legacy N370S = N409S, L444P = L483P, E326K = E365K, "
                 "T369M = T408M (precursor numbering used here). Note: the African-ancestry "
                 "risk variant rs3115534 (c.1225-34C>A) is intronic and out of missense scope.",
    },
    "PRKN": {
        "uniprot": "O60260", "ensembl": "ENSG00000185345",
        "canonical_tx": "ENST00000366898", "length": 465,
        "inheritance": "AR", "mechanism": "loss-of-function E3 ubiquitin ligase (mitophagy)",
        "known_pathogenic": {"R42P", "K161N", "R275W", "C289G", "G430D", "C431F"},
        "notes": "Early-onset. Frequently caused by exon copy-number deletions/dups "
                 "(not missense). Usually needs two hits (recessive).",
    },
    "PINK1": {
        "uniprot": "Q9BXM7", "ensembl": "ENSG00000158828",
        "canonical_tx": "ENST00000321556", "length": 581,
        "inheritance": "AR", "mechanism": "loss-of-function kinase (mitophagy)",
        "known_pathogenic": {"G309D", "L347P", "E240K", "H271Q"},
        "notes": "Early-onset recessive. Also nonsense/frameshift LoF (e.g. Q456X).",
    },
    "PARK7": {  # DJ-1
        "uniprot": "Q99497", "ensembl": "ENSG00000116288",
        "canonical_tx": "ENST00000338639", "length": 189,
        "inheritance": "AR", "mechanism": "loss-of-function (oxidative-stress response)",
        "known_pathogenic": {"L166P", "M26I"},
        "notes": "Rare early-onset recessive. L166P destabilizes the protein.",
    },
}


def get(gene: str) -> dict:
    g = gene.upper()
    if g in GENE_REGISTRY:
        return GENE_REGISTRY[g]
    return RISK_GENES[g]


# ---------------------------------------------------------------------------
# Lysosomal RISK-gene tier (NOT the ClinGen Mendelian 7).
# These are GWAS / rare-variant-burden risk modifiers implicated in the
# "lysosomal genetic burden" of PD (Robak 2017; GP2). They raise risk rather
# than cause disease Mendelian-style. Identifiers are the standard ones —
# verify by searching the SYMBOL on gnomAD (it is symbol-searchable), which
# also resolves the canonical transcript. canonical_tx is left None on purpose:
# analyze_gene.py auto-detects the dominant transcript from the export.
# ---------------------------------------------------------------------------
RISK_GENES = {
    "SMPD1": {"uniprot": "P17405", "ensembl": "ENSG00000166311", "canonical_tx": None,
              "length": 631, "inheritance": "risk factor",
              "mechanism": "acid sphingomyelinase deficiency (sphingolipid/lysosomal)",
              "known_pathogenic": {"L302P"}, "tier": "lysosomal_risk",
              "notes": "PD risk; L302P enriched in Ashkenazi Jewish. Causes Niemann-Pick A/B when biallelic."},
    "SCARB2": {"uniprot": "Q14108", "ensembl": "ENSG00000138760", "canonical_tx": None,
               "length": 478, "inheritance": "risk factor",
               "mechanism": "LIMP-2 receptor that traffics GCase to the lysosome",
               "known_pathogenic": set(), "tier": "lysosomal_risk",
               "notes": "GWAS risk locus; loss impairs GCase delivery. Most risk signal is regulatory."},
    "TMEM175": {"uniprot": "Q9BSA9", "ensembl": "ENSG00000127419", "canonical_tx": None,
                "length": 504, "inheritance": "risk factor",
                "mechanism": "lysosomal ion channel; sets lysosomal pH / GCase activity",
                "known_pathogenic": {"M393T"}, "tier": "lysosomal_risk",
                "notes": "M393T is a COMMON risk allele (strong GWAS locus) that lowers GCase activity; Q65P also reported."},
    "CTSB": {"uniprot": "P07858", "ensembl": "ENSG00000164733", "canonical_tx": None,
             "length": 339, "inheritance": "risk factor",
             "mechanism": "cathepsin B lysosomal protease (degrades alpha-synuclein)",
             "known_pathogenic": set(), "tier": "lysosomal_risk",
             "notes": "GWAS risk locus; mostly common regulatory variants."},
    "GALC": {"uniprot": "P54803", "ensembl": "ENSG00000054983", "canonical_tx": None,
             "length": 685, "inheritance": "risk factor",
             "mechanism": "galactosylceramidase (ceramide metabolism, like GBA)",
             "known_pathogenic": set(), "tier": "lysosomal_risk",
             "notes": "GWAS risk locus; causes Krabbe disease when biallelic."},
    "ATP13A2": {"uniprot": "Q9NQ11", "ensembl": "ENSG00000159363", "canonical_tx": None,
                "length": 1180, "inheritance": "AR (also risk)",
                "mechanism": "lysosomal P5-type ATPase (polyamine/cation transport)",
                "known_pathogenic": set(), "tier": "lysosomal_risk",
                "notes": "PARK9: recessive causes Kufor-Rakeb parkinsonism (more Mendelian than the others)."},
}


# Linear domain maps (residue start, end, name) for annotation.
# LRRK2 is fully curated; GBA1 is coarse (signal peptide vs catalytic enzyme)
# because its true domains are discontinuous/interleaved. Genes without a map
# annotate as "not mapped" — add ranges here to build them out.
DOMAINS = {
    "LRRK2": [
        (1, 705, "ARM-ANK repeats"), (983, 1319, "LRR"),
        (1335, 1510, "ROC (GTPase)"), (1511, 1878, "COR"),
        (1879, 2138, "Kinase"), (2142, 2498, "WD40"),
    ],
    "SNCA": [
        (1, 60, "N-terminal amphipathic"), (61, 95, "NAC (aggregation) region"),
        (96, 140, "C-terminal acidic"),
    ],
    "GBA1": [
        (1, 39, "signal peptide"), (40, 536, "glucocerebrosidase (catalytic)"),
    ],
    "PRKN": [
        (1, 76, "Ubl"), (141, 225, "RING0"), (238, 293, "RING1"),
        (313, 377, "IBR"), (378, 410, "REP"), (418, 449, "RING2"),
    ],
    "PINK1": [
        (1, 34, "MTS"), (94, 110, "TM"), (156, 509, "Kinase"),
        (510, 581, "C-terminal"),
    ],
    "VPS35": [
        (1, 796, "\u03b1-solenoid (retromer cargo recognition)"),
    ],
    "PARK7": [
        (1, 189, "DJ-1 / ThiJ domain"),
    ],
}

# Key functional residues to highlight per gene (precursor numbering).
KEY_RESIDUES = {
    "GBA1": {274: "E274 (acid/base, legacy E235)", 379: "E379 (nucleophile, legacy E340)"},
    "PARK7": {106: "C106 (redox-sensitive cysteine, oxidative-stress sensor)"},
}


def domains(gene: str):
    return DOMAINS.get(gene.upper(), [])


def annotate_domain(gene: str, position: int) -> str:
    for start, end, name in domains(gene):
        if start <= position <= end:
            return name
    return "not mapped"


if __name__ == "__main__":
    print(f"{'gene':7} {'uniprot':9} {'ensembl':17} {'inherit':10} known-pathogenic")
    for g, c in GENE_REGISTRY.items():
        print(f"{g:7} {c['uniprot']:9} {c['ensembl']:17} {c['inheritance']:10} "
              f"{', '.join(sorted(c['known_pathogenic']))}")
