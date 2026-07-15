"""
analyze_gene.py
---------------
Process a gnomAD missense export for ANY gene in the PD registry.

    python3 analyze_gene.py GBA1 gnomAD_GBA1_export.csv
    python3 analyze_gene.py SNCA gnomAD_SNCA_export.csv

Adding a new gene = add an entry to pd_genes.py. No code changes here.
Writes: <gene>_missense_processed.csv  and prints a validation summary.
"""
from __future__ import annotations
import sys
import pandas as pd

import pd_genes
from gnomad_pipeline import hgvsp_to_short
from alphamissense_lookup import parse_variant

OUT = "/mnt/user-data/outputs"


def analyze(gene: str, csv_path: str) -> pd.DataFrame:
    gene = gene.upper()
    cfg = pd_genes.get(gene)
    tx = cfg.get("canonical_tx")
    known = cfg["known_pathogenic"]
    known_risk = cfg.get("known_risk", set())

    df = pd.read_csv(csv_path)
    df = df[df["VEP Annotation"] == "missense_variant"].copy()
    df["_tx"] = df["Transcript"].astype(str).str.split(".").str[0]
    # Fall back to the dominant transcript in the export if none is registered
    # or the registered one isn't present (robust for newly added risk genes).
    auto_tx = False
    if not tx or (df["_tx"] == tx).sum() == 0:
        if len(df):
            tx = df["_tx"].mode().iloc[0]
            auto_tx = True
    on_tx = (df["_tx"] == tx).sum()
    df = df[df["_tx"] == tx]

    rows, unparsed = [], 0
    for _, r in df.iterrows():
        short = hgvsp_to_short(str(r.get("Protein Consequence", "")))
        if not short:
            unparsed += 1
            continue
        _, pos, _ = parse_variant(short)
        rows.append({
            "gene": gene, "variant": short, "position": pos,
            "domain": pd_genes.annotate_domain(gene, pos),
            "known_pathogenic": short in known,
            "known_risk": short in known_risk,
            "alphamissense_score": None, "alphamissense_class": "PENDING",
            "revel": r.get("revel_max"), "cadd": r.get("cadd"),
            "polyphen": r.get("polyphen_max"), "sift": r.get("sift_max"),
            "clinvar": r.get("ClinVar Germline Classification"),
            "allele_freq": r.get("Allele Frequency"),
            "ac_total": r.get("Allele Count"),
            "gnomad_id": r.get("gnomAD ID"),
        })
    out = pd.DataFrame(rows)
    out.attrs.update(gene=gene, on_tx=int(on_tx), unparsed=unparsed, cfg=cfg,
                     tx=tx, auto_tx=auto_tx)
    return out


def report(out: pd.DataFrame):
    cfg = out.attrs["cfg"]
    gene = out.attrs["gene"]
    print("=" * 64)
    print(f"{gene}  |  {cfg['inheritance']}  |  {cfg['mechanism']}")
    print(f"UniProt {cfg['uniprot']}  Ensembl {cfg['ensembl']}  tx {out.attrs['tx']}"
          + ("  (auto-detected)" if out.attrs["auto_tx"] else ""))
    print("=" * 64)
    print(f"missense on canonical transcript: {len(out)}  (unparsed {out.attrs['unparsed']})")
    if len(out) == 0:
        print("No missense rows — check the export includes the Missense category.")
        return
    if out["revel"].notna().any():
        rev = out["revel"].dropna()
        print(f"REVEL: median {rev.median():.2f}  |  >0.75: {(rev>0.75).sum()} variants")
    found = out[out["known_pathogenic"]]
    print(f"\nknown-pathogenic found in gnomAD: {len(found)} of {len(cfg['known_pathogenic'])}")
    if len(found):
        cols = ["variant", "domain", "revel", "cadd", "polyphen", "clinvar", "allele_freq"]
        print(found[cols].to_string(index=False))
    missing = sorted(cfg["known_pathogenic"] - set(out["variant"]))
    if missing:
        print(f"\nknown-pathogenic NOT in this export (too rare / absent): {', '.join(missing)}")
    krisk = cfg.get("known_risk", set())
    if krisk:
        rfound = out[out["known_risk"]]
        print(f"\ncommon RISK alleles found: {len(rfound)} of {len(krisk)}")
        if len(rfound):
            print(rfound[["variant","domain","revel","polyphen","clinvar","allele_freq"]].to_string(index=False))
    kr = pd_genes.KEY_RESIDUES.get(gene)
    if kr:
        print(f"\nkey functional residues for {gene}: " +
              "; ".join(f"{p} {d}" for p, d in kr.items()))


if __name__ == "__main__":
    gene, path = sys.argv[1], sys.argv[2]
    out = analyze(gene, path)
    report(out)
    if len(out):
        dest = f"{OUT}/{gene.lower()}_missense_processed.csv"
        out.sort_values(["known_pathogenic", "revel"], ascending=[False, False]).to_csv(dest, index=False)
        print(f"\nwrote {dest}")
