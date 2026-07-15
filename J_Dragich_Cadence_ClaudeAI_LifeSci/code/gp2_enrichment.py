"""
gp2_enrichment.py
-----------------
Turn "common in the population" into "enriched in PD cases, by ancestry."

CADENCE scores variants against gnomAD *population* allele frequencies. This module
joins those with *PD-case* allele frequencies from the GP2 Genome Browser
(https://gp2.broadinstitute.org) and computes an enrichment ratio per ancestry:

    enrichment = case_AF (GP2) / population_AF (gnomAD)

An allele that is merely common has enrichment ~1; an allele that drives disease is
enriched (>1). This is the difference between "recruitable" and "recruitable AND
disease-relevant."

USAGE
    python3 gp2_enrichment.py gp2_case_frequencies.csv

INPUT (gp2_case_frequencies.csv) — one row per variant per ancestry, pulled from the
GP2 Genome Browser (search the gene, read the ancestry-stratified allele frequency):

    gene,variant,ancestry,case_af
    GBA1,E326K,European,0.021
    LRRK2,G2385R,East Asian,0.080
    ...

Population AF is read automatically from the per-gene *_missense_processed.csv files
(the gnomAD numbers CADENCE already produced). Output: gp2_enrichment.csv.
"""
from __future__ import annotations
import sys
import pandas as pd

OUT = "/mnt/user-data/outputs"
GENES = ["lrrk2", "gba1", "snca", "pink1", "prkn", "vps35", "park7"]


def population_freqs() -> dict:
    """variant (upper) -> (gene, gnomAD population allele_freq)."""
    pop = {}
    for g in GENES:
        try:
            df = pd.read_csv(f"{OUT}/{g}_missense_processed.csv")
        except FileNotFoundError:
            continue
        for _, r in df.iterrows():
            if pd.notna(r.get("allele_freq")):
                pop[str(r["variant"]).upper()] = (g.upper(), float(r["allele_freq"]))
    return pop


def enrich(case_csv: str) -> pd.DataFrame:
    case = pd.read_csv(case_csv)
    pop = population_freqs()
    rows = []
    for _, r in case.iterrows():
        v = str(r["variant"]).upper()
        gene, global_af = pop.get(v, (str(r.get("gene", "")).upper(), None))
        # Prefer an ancestry-matched gnomAD population AF if supplied; else fall back
        # to the global gnomAD AF (flagged, since it inflates ancestry-specific alleles).
        pop_af = float(r["pop_af"]) if pd.notna(r.get("pop_af")) else global_af
        matched = pd.notna(r.get("pop_af"))
        case_af = float(r["case_af"])
        ratio = (case_af / pop_af) if (pop_af and pop_af > 0) else float("nan")
        rows.append({
            "gene": gene, "variant": r["variant"], "ancestry": r["ancestry"],
            "pop_af": pop_af, "ancestry_matched": matched, "case_af_gp2": case_af,
            "enrichment": round(ratio, 2) if ratio == ratio else None,
            "case_enriched": (ratio >= 1.5) if ratio == ratio else None,
        })
    out = pd.DataFrame(rows).sort_values("enrichment", ascending=False, na_position="last")
    return out


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(0)
    out = enrich(sys.argv[1])
    out.to_csv(f"{OUT}/gp2_enrichment.csv", index=False)
    print("gnomAD population AF vs GP2 PD-case AF (enrichment = case / population)\n")
    print(out.to_string(index=False,
          formatters={"pop_af": lambda x: f"{x:.2e}" if pd.notna(x) else "NA",
                      "case_af_gp2": lambda x: f"{x:.2e}"}))
    print(f"\nwrote {OUT}/gp2_enrichment.csv")
