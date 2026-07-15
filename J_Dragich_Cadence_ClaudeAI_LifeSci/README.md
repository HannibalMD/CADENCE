# CADENCE

**Common-Allele Discovery ENabling Cohort Enrichment**
Genetic prediction for Parkinson's disease trial enrollment.
Joanna M. Dragich, PhD and Claude AI.

CADENCE is a registry-driven pipeline that scores every missense variant in a Parkinson's disease
(PD) gene for predicted damage, maps it onto protein domains and AlphaFold structure, cross-checks it
against population frequency and known pathogenic/risk status, and links each gene to its mechanism,
biomarker, and therapeutic context. Its central finding: the common, ancestry-specific risk alleles
that clinical trials can actually recruit around are precisely the ones standard damage predictors
score as benign, so effective stratification must flag alleles by **frequency and known-risk status**,
not by predicted-damage score alone.

## What's here

**Report**
- `PD_gene_panel_report.md` — the full CADENCE report (background, data, findings, stratification,
  mechanism/biomarker/therapy, limitations, future work).

**Core pipeline**
- `pd_genes.py` — the gene registry (per-gene UniProt/Ensembl IDs, domains, known pathogenic and
  known-risk allele sets). Adding a gene is a registry entry, not a code change.
- `analyze_gene.py` — scores a gnomAD missense export for one gene.
  `python3 analyze_gene.py GENE gnomad_export.csv`  →  `GENE_missense_processed.csv`
- `plot_gene.py` — needle + REVEL/CADD scatter plots for a gene.
  `python3 plot_gene.py GENE GENE_missense_processed.csv`
- `gp2_enrichment.py` — joins gnomAD population frequency with GP2 PD-case frequency to compute
  ancestry-matched enrichment (case AF / population AF). See `gp2_case_frequencies_EXAMPLE.csv`.

**Interactive demo**
- `lrrk2_demo.html` — self-contained, single-file demo. Toggle across all seven genes: stat cards,
  variant search, needle plot, known-pathogenic table, REVEL-vs-CADD scatter, and a live 3D AlphaFold
  viewer (needs internet for the 3Dmol.js CDN).

**Processed data (gnomAD v4)**
- `*_missense_processed.csv` — per-gene scored variants (7 ClinGen PD genes: LRRK2, GBA1, SNCA, PINK1,
  PRKN, VPS35, PARK7), with `known_pathogenic` and `known_risk` flags.

**Key figures**
- `fig_stratification_freq_vs_revel.png` — the headline: recruitable alleles vs predicted damage.
- `common_risk_allele_stratification.csv` — trial-recruitable allele map ranked by frequency.
- `fig_blood_expression_panel.png`, `blood_panel_DE.csv` — SNCA blood expression (GEO GSE6613).
- `fig_*_needle.png`, `fig_*_scatter.png` — per-gene variant maps.

## Quick start

```bash
# score a gene from a gnomAD v4 missense CSV export
python3 analyze_gene.py GBA1 gnomAD_v4_GBA1_export.csv

# plot it
python3 plot_gene.py GBA1 gba1_missense_processed.csv

# add PD-case enrichment once GP2 frequencies are pulled
python3 gp2_enrichment.py gp2_case_frequencies.csv
```

Requires Python 3 with pandas, numpy, matplotlib, scipy.

## Data provenance

- Variant frequencies and predictor scores (REVEL, CADD, PolyPhen, SIFT): gnomAD v4.1 (GRCh38).
- Protein structures: AlphaFold Protein Structure Database.
- Clinical significance: ClinVar; gene–disease validity: ClinGen.
- Blood expression: GEO series GSE6613 (Affymetrix HG-U133A).
- PD-case allele frequencies (enrichment module): GP2 Genome Browser (gp2.broadinstitute.org).

Built for the Gladstone / Built with Claude: Life Sciences hackathon.

## Validation on real cohort data (PPMI)

Three analyses on the Parkinson's Progression Markers Initiative (PPMI) are built into the report:

1. **SAA positivity by cohort** (`fig_ppmi_saa_by_cohort.png`) — reproduces the α-synuclein SAA's
   performance in 3,565 baseline participants: 88.0% positive in PD, 8.1% in controls.
2. **SAA positivity by genetic subtype** (`fig_ppmi_saa_by_genotype.png`) — 1,227 PD patients:
   LRRK2-PD only 65% SAA-positive vs ~92% for GBA/sporadic (100% for SNCA).
3. **Common-allele case-enrichment** (`fig_ppmi_allele_enrichment.png`) — in de novo sporadic PD,
   GBA E326K (1.4x) and T369M (1.7x) are enriched over controls, whose frequencies match gnomAD.

PPMI analysis outputs: `ppmi_saa_by_cohort.csv`, `ppmi_saa_genotype_merged.csv`,
`ppmi_denovo_enrichment.csv`. PPMI data accessed via the LONI IDA under its data-use agreement;
only aggregate, de-identified results are included here.
