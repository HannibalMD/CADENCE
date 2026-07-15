"""
alphamissense_lookup.py
-----------------------
Variant-interpretation core for the PD variant tool.

Given a protein variant (e.g. LRRK2 G2019S), this module:
  1. Parses the variant into (ref_aa, position, alt_aa).
  2. Looks up the precomputed AlphaMissense pathogenicity score + class.
  3. Adds lightweight structural / domain context.
  4. Attaches known clinical status so the tool can FLAG divergence between
     AlphaMissense and the clinical ground truth (important for gain-of-function
     and common founder variants like G2019S).

DATA SOURCE (real run, needs network):
  AlphaMissense precomputed amino-acid substitutions table
  File: AlphaMissense_aa_substitutions.tsv.gz
  Columns: uniprot_id, protein_variant, am_pathogenicity, am_class
  Zenodo: https://doi.org/10.5281/zenodo.8208688
  (Also mirrored on Google Cloud Storage. The hg38 genomic table exists too,
   keyed by CHROM/POS/REF/ALT if you prefer coordinate lookups.)

The lookup streams the (large, gzipped) file line-by-line and matches on
uniprot_id + protein_variant, so it never loads the whole table into memory.
"""

from __future__ import annotations
import gzip
from dataclasses import dataclass, field, asdict
from typing import Optional
import re

# Official AlphaMissense class thresholds (am_pathogenicity, 0..1).
# The file already ships an `am_class` column; we replicate the cutoffs so the
# tool can classify any raw score consistently.
LIKELY_BENIGN_MAX = 0.34      # < 0.34  -> likely_benign
LIKELY_PATH_MIN = 0.564       # > 0.564 -> likely_pathogenic
# in between -> ambiguous

_VARIANT_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def parse_variant(variant: str) -> tuple[str, int, str]:
    """'G2019S' -> ('G', 2019, 'S'). Raises on malformed input."""
    m = _VARIANT_RE.match(variant.strip())
    if not m:
        raise ValueError(
            f"Variant {variant!r} is not a simple missense change "
            f"(expected e.g. 'G2019S'). AlphaMissense only covers missense."
        )
    ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
    return ref, pos, alt


def classify(score: float) -> str:
    if score < LIKELY_BENIGN_MAX:
        return "likely_benign"
    if score > LIKELY_PATH_MIN:
        return "likely_pathogenic"
    return "ambiguous"


def lookup_alphamissense(
    uniprot_id: str,
    variant: str,
    am_table_path: str = "AlphaMissense_aa_substitutions.tsv.gz",
) -> Optional[dict]:
    """
    Stream the AlphaMissense substitutions table and return the row matching
    (uniprot_id, variant). Returns None if not found (e.g. non-canonical
    transcript, non-missense, or coverage gap).
    """
    target = variant.strip()
    opener = gzip.open if am_table_path.endswith(".gz") else open
    with opener(am_table_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            u_id, prot_var, am_score, am_class = parts[0], parts[1], parts[2], parts[3]
            if u_id == uniprot_id and prot_var == target:
                score = float(am_score)
                return {
                    "score": score,
                    "class": am_class,               # from the file
                    "class_recomputed": classify(score),  # sanity check
                }
    return None


# --- Lightweight domain map (extend as you add genes) ------------------------
# Residue ranges are approximate domain boundaries for annotation/demo purposes.
LRRK2_DOMAINS = [
    (1, 705, "N-terminal / ARM-ANK repeats"),
    (983, 1319, "Leucine-rich repeats (LRR)"),
    (1335, 1510, "ROC (Ras-of-Complex GTPase) domain"),
    (1511, 1878, "COR (C-terminal of ROC) domain"),
    (1879, 2138, "Kinase domain"),
    (2142, 2498, "WD40 domain"),
]

# Curated ground-truth annotations. These are the "known answers" the tool
# holds up against the model prediction. Keep these sourced and minimal.
KNOWN_CLINICAL = {
    ("Q5S007", "G2019S"): {
        "clinvar": "Pathogenic",
        "mechanism": "gain-of-function (increased kinase activity)",
        "penetrance": "incomplete / age-dependent",
        "structural_note": (
            "G2019 is the glycine of the DYG motif (D2017-Y2018-G2019) in the "
            "kinase activation segment; G2019S is thought to stabilize the "
            "active kinase conformation rather than destabilize the fold."
        ),
        "population_note": (
            "Founder variant; relatively common in specific populations "
            "(e.g. Ashkenazi Jewish, North African Berber), reaching a large "
            "share of PD in those groups."
        ),
    }
}


def annotate_domain(domains, position: int) -> str:
    for start, end, name in domains:
        if start <= position <= end:
            return name
    return "outside annotated domains / linker"


@dataclass
class VariantReport:
    gene: str
    uniprot_id: str
    variant: str
    ref_aa: str
    position: int
    alt_aa: str
    protein_length: Optional[int]
    domain: str
    alphamissense: Optional[dict]
    known_clinical: Optional[dict]
    flags: list = field(default_factory=list)

    def to_dict(self):
        return asdict(self)


def build_report(
    gene: str,
    uniprot_id: str,
    variant: str,
    am_table_path: str = "AlphaMissense_aa_substitutions.tsv.gz",
    protein_length: Optional[int] = None,
    domains=None,
) -> VariantReport:
    ref, pos, alt = parse_variant(variant)
    domains = domains if domains is not None else LRRK2_DOMAINS
    am = lookup_alphamissense(uniprot_id, variant, am_table_path)
    clinical = KNOWN_CLINICAL.get((uniprot_id, variant))

    flags = []
    # The headline value of this tool: flag when the model and the clinic disagree.
    if am and clinical:
        am_path = am["class"] == "likely_pathogenic"
        clin_path = clinical.get("clinvar", "").lower().startswith("patho")
        if clin_path and not am_path:
            flags.append(
                "DIVERGENCE: clinically pathogenic but AlphaMissense does not "
                "call it likely_pathogenic. Expected for gain-of-function / "
                "common founder variants — AlphaMissense leans toward "
                "destabilizing loss-of-function and is informed by population "
                "frequency, so treat the score as supporting evidence, not truth."
            )
    if am is None:
        flags.append(
            "NO AlphaMissense record found (non-canonical transcript, coverage "
            "gap, or non-missense). Do not infer benign from absence."
        )

    return VariantReport(
        gene=gene,
        uniprot_id=uniprot_id,
        variant=variant,
        ref_aa=ref,
        position=pos,
        alt_aa=alt,
        protein_length=protein_length,
        domain=annotate_domain(domains, pos),
        alphamissense=am,
        known_clinical=clinical,
        flags=flags,
    )


if __name__ == "__main__":
    import json

    report = build_report(
        gene="LRRK2",
        uniprot_id="Q5S007",
        variant="G2019S",
        am_table_path="mock_am_substitutions.tsv",  # swap for the real .tsv.gz
        protein_length=2527,
    )
    print(json.dumps(report.to_dict(), indent=2))
