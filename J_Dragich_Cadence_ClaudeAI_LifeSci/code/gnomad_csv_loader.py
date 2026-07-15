"""
gnomad_csv_loader.py
--------------------
Adapt a gnomAD "Export variants to CSV" file into the variant-dict schema that
gnomad_pipeline.run_pipeline() expects, then run the pipeline (no network).

Handles the gnomAD v4 export columns, strips the transcript version suffix so
it matches the canonical transcript ID, and carries through the extra goodies
the export already contains (ClinVar class, REVEL/CADD/SIFT/PolyPhen, and
per-ancestry allele counts) for downstream comparison.
"""

from __future__ import annotations
import pandas as pd
from gnomad_pipeline import run_pipeline, LRRK2_CANONICAL_TX


# gnomAD export column -> our field
def _num(v):
    return None if pd.isna(v) else v


def load_gnomad_csv(path: str) -> list[dict]:
    df = pd.read_csv(path)
    variants = []
    for _, r in df.iterrows():
        tx = str(r.get("Transcript", "")).split(".")[0]  # ENST...298910.12 -> ENST...298910
        variants.append({
            "variant_id": r.get("gnomAD ID"),
            "pos": _num(r.get("Position")),
            "consequence": r.get("VEP Annotation"),
            "hgvsp": r.get("Protein Consequence"),
            "transcript_id": tx,
            "exome": {
                "ac": _num(r.get("Allele Count")),
                "an": _num(r.get("Allele Number")),
                "af": _num(r.get("Allele Frequency")),
            },
            "genome": None,
            # extras carried for downstream use / predictor comparison
            "extra": {
                "clinvar": r.get("ClinVar Germline Classification"),
                "revel": _num(r.get("revel_max")),
                "cadd": _num(r.get("cadd")),
                "sift": _num(r.get("sift_max")),
                "polyphen": _num(r.get("polyphen_max")),
                "ac_ashkenazi": _num(r.get("Allele Count Ashkenazi Jewish")),
                "ac_east_asian": _num(r.get("Allele Count East Asian")),
            },
        })
    return variants


def summarize(result: dict) -> str:
    lines = [
        f"  missense (-> AlphaMissense): {len(result['missense'])}",
        f"  pLoF (-> LoF handler):       {len(result['plof'])}",
        f"  other (skipped):             {result['skipped_other']}",
        f"  missense HGVSp unparsed:     {len(result['unparsed'])}",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    import sys
    path = sys.argv[1] if len(sys.argv) > 1 else "uploaded.csv"
    variants = load_gnomad_csv(path)
    print(f"Loaded {len(variants)} rows from export.\n")

    # consequence breakdown as seen by the router
    from collections import Counter
    print("Consequence breakdown:")
    for csq, n in Counter(v["consequence"] for v in variants).most_common():
        print(f"  {csq}: {n}")
    print()

    result = run_pipeline(
        variants,
        am_table_path="mock_am_substitutions.tsv",  # swap for real AM .tsv.gz
        restrict_transcript=LRRK2_CANONICAL_TX,
    )
    print("Pipeline routing:")
    print(summarize(result))
