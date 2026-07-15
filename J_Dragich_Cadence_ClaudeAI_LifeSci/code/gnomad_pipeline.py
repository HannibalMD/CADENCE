"""
gnomad_pipeline.py
------------------
Pull LRRK2 variants from gnomAD, split them by consequence, and route them:

    missense  -> alphamissense_lookup.build_report()  (structural/pathogenicity)
    pLoF      -> lof_report()                          (LoF-aware, NO fake score)
    other     -> skipped (synonymous, intronic, UTR, etc.)

WHY THE SPLIT:
  AlphaMissense only scores MISSENSE substitutions. Loss-of-function variants
  (stop_gained, frameshift, splice_acceptor/donor, start/stop_lost) have no
  AlphaMissense prediction. For LRRK2 this is also biologically load-bearing:
  PD-causing LRRK2 variants are GAIN-of-function (increased kinase activity),
  so LoF variants are not the disease mechanism and LRRK2 is relatively
  LoF-tolerant. We annotate LoF variants but do NOT assign them a pathogenicity
  score, and we flag the gain-of-function mismatch.

NETWORK: the gnomAD query needs internet. Run this where you have it.
"""

from __future__ import annotations
import json
import urllib.request
import re
from typing import Optional

from alphamissense_lookup import (
    build_report, annotate_domain, LRRK2_DOMAINS, parse_variant,
)

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
LRRK2_GENE_ID = "ENSG00000188906"
# AlphaMissense uses one canonical transcript per gene. LRRK2 nomenclature is
# conventionally on ENST00000298910 (MANE Select) — align gnomAD's transcript
# to this so positions/HGVSp match the AlphaMissense table.
LRRK2_CANONICAL_TX = "ENST00000298910"

# gnomAD / LOFTEE predicted loss-of-function consequences.
PLOF_CONSEQUENCES = {
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
}

AA3TO1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*",
}
_HGVSP_RE = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})")


def hgvsp_to_short(hgvsp: str) -> Optional[str]:
    """'p.Gly2019Ser' -> 'G2019S'. Returns None if not a clean missense HGVSp."""
    if not hgvsp:
        return None
    m = _HGVSP_RE.search(hgvsp)
    if not m:
        return None
    ref, pos, alt = AA3TO1.get(m.group(1)), m.group(2), AA3TO1.get(m.group(3))
    if not ref or not alt or alt == "*":
        return None
    return f"{ref}{pos}{alt}"


# ---------------------------------------------------------------------------
# gnomAD fetch (GraphQL)
# ---------------------------------------------------------------------------
_VARIANTS_QUERY = """
query GeneVariants($geneId: String!, $dataset: DatasetId!) {
  gene(gene_id: $geneId, reference_genome: GRCh38) {
    variants(dataset: $dataset) {
      variant_id
      pos
      consequence
      hgvsp
      transcript_id
      exome { ac an af }
      genome { ac an af }
    }
  }
}
"""


def fetch_gnomad_variants(gene_id=LRRK2_GENE_ID, dataset="gnomad_r4") -> list[dict]:
    payload = json.dumps({
        "query": _VARIANTS_QUERY,
        "variables": {"geneId": gene_id, "dataset": dataset},
    }).encode()
    req = urllib.request.Request(
        GNOMAD_API, data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "pd-variant-tool"},
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        data = json.loads(resp.read())
    return data["data"]["gene"]["variants"] or []


# ---------------------------------------------------------------------------
# Routing
# ---------------------------------------------------------------------------
def route_consequence(consequence: str) -> str:
    if consequence == "missense_variant":
        return "missense"
    if consequence in PLOF_CONSEQUENCES:
        return "plof"
    return "other"


def lof_report(gene, uniprot_id, hgvsp, consequence, position, gnomad_meta) -> dict:
    """LoF handler: annotate, do NOT score. Flag the gain-of-function mismatch."""
    domain = annotate_domain(LRRK2_DOMAINS, position) if position else "unknown"
    return {
        "gene": gene,
        "uniprot_id": uniprot_id,
        "hgvsp": hgvsp,
        "consequence": consequence,
        "position": position,
        "domain": domain,
        "alphamissense": None,  # deliberately no score — AM does not cover LoF
        "route": "plof",
        "flags": [
            "LoF variant: NOT scored by AlphaMissense (missense-only model).",
            "LRRK2 disease mechanism is GAIN-of-function (increased kinase "
            "activity); LoF is not the PD mechanism and LRRK2 is relatively "
            "LoF-tolerant. Do NOT interpret as PD-causing on the basis of LoF.",
        ],
        "gnomad": gnomad_meta,
    }


def run_pipeline(
    variants: list[dict],
    uniprot_id="Q5S007",
    gene="LRRK2",
    am_table_path="AlphaMissense_aa_substitutions.tsv.gz",
    protein_length=2527,
    restrict_transcript: Optional[str] = LRRK2_CANONICAL_TX,
) -> dict:
    out = {"missense": [], "plof": [], "skipped_other": 0, "unparsed": []}
    for v in variants:
        if restrict_transcript and v.get("transcript_id") != restrict_transcript:
            continue
        csq = v.get("consequence") or ""
        route = route_consequence(csq)
        gnomad_meta = {
            "variant_id": v.get("variant_id"),
            "exome": v.get("exome"), "genome": v.get("genome"),
        }
        if route == "missense":
            short = hgvsp_to_short(v.get("hgvsp", ""))
            if not short:
                out["unparsed"].append(v.get("variant_id"))
                continue
            rep = build_report(
                gene=gene, uniprot_id=uniprot_id, variant=short,
                am_table_path=am_table_path, protein_length=protein_length,
            ).to_dict()
            rep["route"] = "missense"
            rep["consequence"] = csq
            rep["gnomad"] = gnomad_meta
            out["missense"].append(rep)
        elif route == "plof":
            out["plof"].append(lof_report(
                gene, uniprot_id, v.get("hgvsp"), csq, v.get("pos"), gnomad_meta,
            ))
        else:
            out["skipped_other"] += 1
    return out


if __name__ == "__main__":
    # Live run (needs network):
    #   variants = fetch_gnomad_variants(LRRK2_GENE_ID, "gnomad_r4")
    #   result = run_pipeline(variants)
    #
    # Offline demo below uses a tiny ILLUSTRATIVE variant set (not real gnomAD
    # records) just to prove routing + HGVSp parsing.
    demo_variants = [
        {"variant_id": "demo_missense_1", "pos": 2019, "consequence": "missense_variant",
         "hgvsp": "p.Gly2019Ser", "transcript_id": LRRK2_CANONICAL_TX,
         "exome": {"ac": 1, "an": 100000, "af": 1e-5}, "genome": None},
        {"variant_id": "demo_missense_2", "pos": 1441, "consequence": "missense_variant",
         "hgvsp": "p.Arg1441Cys", "transcript_id": LRRK2_CANONICAL_TX,
         "exome": {"ac": 2, "an": 100000, "af": 2e-5}, "genome": None},
        {"variant_id": "demo_lof_1", "pos": 1725, "consequence": "stop_gained",
         "hgvsp": "p.Arg1725Ter", "transcript_id": LRRK2_CANONICAL_TX,
         "exome": {"ac": 3, "an": 100000, "af": 3e-5}, "genome": None},
        {"variant_id": "demo_synonymous", "pos": 100, "consequence": "synonymous_variant",
         "hgvsp": "p.Leu100Leu", "transcript_id": LRRK2_CANONICAL_TX,
         "exome": {"ac": 50, "an": 100000, "af": 5e-4}, "genome": None},
    ]
    result = run_pipeline(demo_variants, am_table_path="mock_am_substitutions.tsv")
    print(json.dumps(result, indent=2))
