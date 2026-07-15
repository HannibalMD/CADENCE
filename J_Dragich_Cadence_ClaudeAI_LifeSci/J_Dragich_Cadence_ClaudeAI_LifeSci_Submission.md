# CADENCE — submission copy
Claude Life Sciences AI Challenge · Gladstone Institutes

## CADENCE (Common-Allele Discovery ENabling Cohort Enrichment)
Joanna M. Dragich, PhD and Claude AI

## Elevator pitch (one line)
CADENCE finds the common, ancestry-specific Parkinson's disease (PD) risk alleles that other
predictors miss, and shows they are enriched in real patients.

## Description (~160 words)
Parkinson's disease trials keep failing because they enroll biologically heterogeneous patients under
one clinical label. Genetics could stratify them, but the evidence is scattered across population
databases, protein-structure models, variant predictors, and the clinical literature. CADENCE
integrates these public sources into one pipeline: it scores every missense variant in a PD gene for
predicted damage (gnomAD v4), maps it onto AlphaFold structure, and cross-checks population frequency
and known pathogenic/risk status across all seven ClinGen-curated PD genes. Its central finding is
actionable: the common, ancestry-specific risk alleles trials can recruit around (GBA1 E326K, LRRK2
G2385R) are exactly the ones predictors call benign, so stratification must rank by frequency and
ancestry, not damage score. We confirmed this in PPMI: E326K and T369M are case-enriched in de novo PD,
and the paired alpha-synuclein SAA biomarker was 88% positive across 3,565 patients (only 65% in
LRRK2-PD). Built with Claude and Claude Code.

## Key results to highlight
- Recruitable common risk alleles (GBA1 E326K, LRRK2 G2385R) score benign by REVEL/PolyPhen.
- PPMI de novo PD: GBA1 E326K 1.4x and T369M 1.7x case-enriched over controls (controls match gnomAD).
- PPMI SAA: 88% positive in PD (n=3,565); LRRK2-PD only 65% vs ~92% GBA/sporadic (n=1,227).

## Links (fill in)
- Repo: ___
- Demo: lrrk2_demo.html (open in a browser with internet for the 3D viewer)
- Report: CADENCE_report.pdf
