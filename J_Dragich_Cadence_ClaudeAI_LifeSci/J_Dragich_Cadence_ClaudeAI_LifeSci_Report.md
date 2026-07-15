# CADENCE

**Joanna M. Dragich, PhD and Claude AI**

### Genetic prediction for Parkinson's disease trial enrollment

---

## Executive summary

Parkinson's disease (PD) trials keep failing partly because they enroll biologically heterogeneous
patients under one clinical label. Genetics could stratify them, but the evidence is scattered across
population databases, protein-structure models, variant predictors, and the clinical literature, with
no single resource that integrates them. **The goal of this project is to identify the common,
recruitable, ancestry-specific risk alleles a trial should enroll around, and to show they are
enriched in real patients.** Built with Claude and Claude Code, **CADENCE (Common-Allele
Discovery ENabling Cohort Enrichment)** integrates these public sources into one registry-driven
pipeline: it scores every missense variant in a PD gene for predicted damage (gnomAD v4 [1]; REVEL [3],
CADD [4]), maps it onto AlphaFold structure [2], and cross-checks population frequency and known
pathogenic/risk status (ClinVar [5], ClinGen [6]) across all seven ClinGen-curated PD genes with no
per-gene code.

CADENCE's central finding is directly actionable: the common, ancestry-specific risk alleles trials
can recruit around (*GBA1* E326K, *LRRK2* G2385R) are exactly the ones predictors classify as benign,
so stratification must rank by allele frequency and ancestry, not damage score. We validated this in
the Parkinson's Progression Markers Initiative (PPMI [7]): *GBA1* E326K and T369M are enriched in de
novo PD patients, and the paired α-synuclein seed-amplification (SAA) biomarker tracks genotype (88%
positive in PD overall but only 65% in *LRRK2*-PD [8]). CADENCE turns fragmented public data into
ancestry-aware, mechanism-matched patient stratification.

---

## Contents

1. The case for clinical-trial genetic stratification
2. The tool: data foundation and pipeline
3. The seven PD genes are not one category
4. Results: what the tool found across genes
5. Results: the common-allele stratification view
6. Results: biomarker validation in PPMI
7. Limitations and future work
   *Methods and References*

---

## 1. The case for clinical-trial genetic stratification

PD is defined clinically but is biologically heterogeneous: patients under one diagnosis carry
different genetic and environmental drivers. Trials that enroll by clinical diagnosis alone pool
distinct molecular subtypes, so a treatment effective in one subtype is washed out by non-responders,
a plausible contributor to the field's long run of negative results. Stratifying enrollment by genetic
subtype, and specifically by the *common, recruitable* alleles that define those subtypes, is a direct
lever on trial power. CADENCE is built to find those alleles.

---

## 2. The tool: data foundation and pipeline

CADENCE is registry-driven: each gene is a small entry (UniProt/Ensembl IDs, protein domains, and
known pathogenic/risk allele sets), so the same pipeline runs across every gene with no per-gene code.
For each gene it ingests gnomAD v4.1 [1] missense variants (807,162 individuals; GRCh38), scores
predicted damage from REVEL [3], CADD [4], PolyPhen and SIFT, maps each variant onto protein domains
and AlphaFold structure [2], and cross-checks clinical significance in ClinVar [5], gene-disease
validity from ClinGen [6], and curated pathogenic/risk allele sets (MDSGene [10]).

gnomAD is a *population reference*, not a case-control set, so common risk alleles surface at
appreciable frequency while rare penetrant alleles are absent, and it reports allele counts per
genetic-ancestry group, essential because several major PD alleles are founder- or ancestry-specific
(*LRRK2* G2019S in Ashkenazi and North-African populations; *LRRK2* G2385R in East Asians). gnomAD
supplies *population* frequencies; complementary *PD-case* frequencies, stratified by ancestry, come
from the GP2 Genome Browser [9] (Sections 5 and 6).

---

## 3. The seven PD genes are not one category

| Gene | Inheritance | Protein mechanism | Penetrance | PD frequency | Core cell biology |
|---|---|---|---|---|---|
| ***LRRK2*** | Dominant | Gain-of-function (↑ kinase activity) | Incomplete, age-dependent | Most common monogenic cause (founder populations) | Vesicle trafficking, autophagy–lysosome; Lewy pathology |
| ***SNCA*** | Dominant | Toxic gain-of-function (aggregation); also gene multiplication (dosage) | High | Rare | α-synuclein aggregation → Lewy bodies; impaired autophagic degradation |
| ***VPS35*** | Dominant | Retromer trafficking defect (mechanism debated) | Reduced | Very rare | Endosomal cargo sorting; impacts autophagy/mitophagy |
| ***GBA1*** | Risk factor (heterozygous; biallelic → Gaucher) | Loss of enzyme function (GCase deficiency) | Low (risk factor) | Strongest *common* genetic risk factor | Lysosomal glucocerebrosidase; impaired lysosomal degradation ↔ α-synuclein accumulation |
| ***PRKN*** | Recessive | Loss-of-function E3 ubiquitin ligase | High (biallelic) | Common cause of early-onset/recessive PD | Mitophagy (*PINK1*–Parkin); mitochondrial quality control; often Lewy-negative |
| ***PINK1*** | Recessive | Loss-of-function kinase | High (biallelic) | Second most common recessive | Mitophagy (upstream of Parkin) |
| ***PARK7*** | Recessive | Loss-of-function | High (biallelic) | Rare | Oxidative-stress/redox sensing; mitochondrial protection |

These genes span gain- and loss-of-function, dominant and recessive inheritance, and lysosomal versus
mitochondrial mechanisms, yet the registry-driven pipeline scores all seven through a single code
path, which is what lets the analysis below treat the whole panel uniformly.

---

## 4. Results: what the tool found across genes

Processing gnomAD missense variants per gene reveals a gradient in predicted-damage rate that mirrors
protein architecture:

| Gene | Missense variants | Median REVEL | % REVEL > 0.75 |
|---|---|---|---|
| *VPS35* | 603 | 0.31 | 5% |
| *LRRK2* | 3,260 | 0.18 | 6% |
| *PINK1* | 801 | 0.35 | 9% |
| *SNCA* | 147 | 0.54 | 18% |
| *PRKN* | 721 | 0.55 | 22% |
| *PARK7* | 268 | 0.58 | 31% |
| *GBA1* | 532 | 0.68 | 41% |

**Validation by absence.** The most penetrant alleles are simply not in the population database:
*VPS35* D620N, the gene's single established pathogenic variant, is absent from 730,000 gnomAD genomes,
as are *PARK7* L166P/M26I. Their absence is itself an interpretive signal, showing why frequency
belongs alongside the damage score, not downstream of it.

**Predictors miss the non-classical mechanisms.** Single scores reliably flag typical destabilizing
variants (*PINK1* kinase variant E240K, REVEL 0.89), but systematically under-call variants that act by
non-classical routes: allosteric gain-of-function (*LRRK2* R1441, REVEL 0.64–0.73), a biochemically
mild but clinically dominant risk allele (*GBA1* N409S, REVEL 0.67), and an intrinsically disordered
protein (*SNCA*). In each gene, the clinically important variant is not the highest-scoring one, which
is why the tool combines predictors with population frequency and known status.

---

## 5. Results: the common-allele stratification view

Genotype-stratified trials only work if the target allele is common enough to recruit. Ranking
variants by population frequency turns the same gnomAD data into a recruitment map, and the result is
the tool's core insight:

| Allele | Class | gnomAD AF | REVEL | PolyPhen | Population |
|---|---|---|---|---|---|
| *GBA1* E326K | common risk | 1.2% | 0.59 | 0.03 | European |
| *GBA1* T369M | common risk | 0.7% | 0.73 | 0.09 | European |
| *PRKN* R275W | Mendelian | 0.30% | 0.75 | 1.00 | pan-population |
| *GBA1* N409S | Mendelian | 0.20% | 0.67 | 0.19 | Ashkenazi/European |
| *LRRK2* R1628P | common risk | 0.10% | 0.55 | 0.97 | East Asian |
| *LRRK2* G2385R | common risk | 0.08% | 0.04 | 0.01 | East Asian |
| *LRRK2* G2019S | Mendelian | 0.04% | 0.97 | 1.00 | Ashkenazi/Berber |

The most recruitable variants are not the classic Mendelian mutations but common *risk* alleles
(*GBA1* E326K at 1.2%, *LRRK2* G2385R/R1628P in East Asians), and these are precisely the variants
predictors score as benign (G2385R REVEL 0.04, E326K PolyPhen 0.03). Plotting frequency against REVEL
shows an inverse relationship at the recruitable end: the more common and trial-relevant the allele,
the lower its predicted-damage score. A predictor-first tool discards them; a stratification tool flags
them by frequency and known-risk status, and CADENCE carries a dedicated `known_risk` tier for exactly
these alleles. (The African-ancestry *GBA1* variant rs3115534 is intronic, outside this missense view,
a reminder that equitable stratification also needs non-coding variants.)

![](fig_stratification_freq_vs_revel.png)

*Figure 1. Trial-recruitable alleles by frequency versus predicted damage. Common risk alleles (dark)
fall in the shaded recruitable-but-predictor-benign zone.*

**Case-enrichment confirmed in PPMI.** The argument is not merely that these alleles are common, but
that they are enriched in patients. Using PPMI [7] whole-genome genotypes and restricting to de novo
sporadic PD (225 patients enrolled with no genetic selection) versus healthy controls (194), the two
flagship common *GBA1* risk alleles are enriched in cases: E326K at 1.4-fold (1.8% versus 1.3%) and
T369M at 1.7-fold (1.3% versus 0.8%). The control frequencies match the gnomAD population values (1.2%
and 0.7%), and because cases were not ascertained on genotype, the enrichment is not a recruitment
artifact. Two patterns sharpen the ancestry argument: the large apparent enrichment of G2019S and
N370S in the full cohort is inflated by PPMI's deliberate recruitment of those carriers, and *LRRK2*
G2385R is entirely absent from this European-ancestry cohort, a concrete demonstration that
ancestry-specific alleles are invisible without ancestry-diverse data (GP2 [9]).

![](fig_ppmi_allele_enrichment.png)

*Figure 2. GBA1 E326K and T369M are enriched in de novo PD versus controls (PPMI); control frequencies
match gnomAD. Both are scored benign by predictors.*

---

## 6. Results: biomarker validation in PPMI

Genotype defines who to enroll; a *state* biomarker confirms the disease process is active. The
α-synuclein seed-amplification assay (SAA) detects misfolded, aggregation-prone α-synuclein and is
FDA-supported as a trial biomarker. Two PPMI analyses show why genotype and biomarker must be paired.

**SAA positivity by cohort.** Across 3,565 baseline PPMI participants, SAA positivity was 88.0% in PD
versus 8.1% in controls (91.9% specificity), with prodromal intermediate (57.6%) and the SWEDD group
low (18.3%, consistent with largely non-synucleinopathy parkinsonism), reproducing the assay's
published performance [8] directly in the data.

![](fig_ppmi_saa_by_cohort.png)

*Figure 3. α-synuclein SAA positivity by cohort in PPMI CSF (n=3,565).*

**SAA positivity by genetic subtype.** Downstream α-synuclein pathology is not uniform across
genotypes. In 1,227 PD patients with both SAA and genetic-consensus data, positivity was 92.4% in
*GBA1*-PD and 91.4% in sporadic PD, but only 65.0% in *LRRK2*-PD (100% in the small *SNCA* group).
Roughly one-third of *LRRK2* patients lack detectable α-synuclein seeding, the single most consequential
fact for trial design on this axis: an α-synuclein-targeted therapy tested in an unselected *LRRK2*
cohort would enroll a large fraction of patients whose disease is not, at least peripherally,
α-synuclein-driven.

![](fig_ppmi_saa_by_genotype.png)

*Figure 4. α-synuclein SAA positivity by genetic subtype in PPMI PD (n=1,227). LRRK2-PD is markedly
lower, so roughly a third lack detectable seeding.*

---

## 7. Limitations and future work

**Limitations.** CADENCE scores missense variants only; truncating, copy-number, and non-coding
variants (for example the African-ancestry *GBA1* rs3115534) are out of scope, which matters most for
the recessive genes where exon deletions dominate. The most severe pathogenic variants are often too
rare to appear in gnomAD. PPMI is European-weighted, so ancestry-specific alleles such as *LRRK2*
G2385R require ancestry-diverse cohorts. AlphaMissense integration is built but not yet populated.

**Future work.** Extend to the lysosomal risk-gene tier, already registered and ready for gnomAD pulls:

| Gene | UniProt | Ensembl | Role / notable allele |
|---|---|---|---|
| *SMPD1* | P17405 | ENSG00000166311 | acid sphingomyelinase; L302P (Ashkenazi) |
| *SCARB2* | Q14108 | ENSG00000138760 | traffics GCase to the lysosome |
| *TMEM175* | Q9BSA9 | ENSG00000127419 | lysosomal ion channel; common M393T risk allele |
| *CTSB* | P07858 | ENSG00000164733 | cathepsin B; degrades α-synuclein |
| *GALC* | P54803 | ENSG00000054983 | galactosylceramidase (ceramide metabolism) |
| *ATP13A2* | Q9NQ11 | ENSG00000159363 | *PARK9*; recessive Kufor-Rakeb parkinsonism |

Further steps: add ancestry-stratified PD-case frequencies from the GP2 Genome Browser [9] to compute
case-versus-population enrichment for every allele; populate AlphaMissense; pair common-allele genotype
with SAA status to define mechanism-matched trial groups; and add non-coding and structural variants
and individual exposure history.

---

### Methods and data provenance

Variant frequencies and predictor scores (REVEL, CADD, PolyPhen, SIFT) are from gnomAD v4.1 (GRCh38)
[1]; structures from the AlphaFold Protein Structure Database [2]; clinical significance from ClinVar
[5] and gene-disease validity from ClinGen [6]. Cohort validation uses PPMI CSF α-synuclein SAA results
and whole-genome genetic-consensus and PD-variant genotypes [7,8], accessed via the LONI Image and Data
Archive under its data-use agreement; only aggregate, de-identified results are reported. The pipeline
is registry-driven; adding a gene is a registry entry, not a code change.

Genes (UniProt / Ensembl): *LRRK2* Q5S007 / ENSG00000188906 · *GBA1* P04062 / ENSG00000177628 ·
*SNCA* P37840 / ENSG00000145335 · *PINK1* Q9BXM7 / ENSG00000158828 · *PRKN* O60260 / ENSG00000185345 ·
*VPS35* Q96QK1 / ENSG00000069329 · *PARK7* Q99497 / ENSG00000116288.

**Built with Claude and Claude Code** for the Gladstone / Built with Claude: Life Sciences hackathon.

### References

1. gnomAD. Karczewski KJ, et al. The mutational constraint spectrum quantified from variation in
   141,456 humans. *Nature* 2020. Data: gnomAD v4.1, https://gnomad.broadinstitute.org.
2. AlphaFold. Jumper J, et al. Highly accurate protein structure prediction with AlphaFold. *Nature*
   2021. Database: Varadi M, et al. *Nucleic Acids Res* 2022. https://alphafold.ebi.ac.uk.
3. REVEL. Ioannidis NM, et al. REVEL: an ensemble method for predicting the pathogenicity of rare
   missense variants. *Am J Hum Genet* 2016.
4. CADD. Rentzsch P, et al. CADD: predicting the deleteriousness of variants throughout the human
   genome. *Nucleic Acids Res* 2019.
5. ClinVar. Landrum MJ, et al. ClinVar: improving access to variant interpretations. *Nucleic Acids
   Res* 2018. https://www.ncbi.nlm.nih.gov/clinvar.
6. ClinGen. Rehm HL, et al. ClinGen: the Clinical Genome Resource. *N Engl J Med* 2015.
7. PPMI. Marek K, et al. The Parkinson Progression Marker Initiative (PPMI). *Prog Neurobiol* 2011.
   Data obtained via the LONI IDA (https://ida.loni.usc.edu; www.ppmi-info.org).
8. PPMI α-synuclein SAA. Siderowf A, et al. Assessment of heterogeneity among PPMI participants using
   α-synuclein seed amplification: a cross-sectional study. *Lancet Neurol* 2023.
9. GP2 / NeuroBooster Array. Bandres-Ciga S, et al. NeuroBooster Array: a genome-wide genotyping
   platform to study neurological disorders across diverse populations. *Mov Disord*
   2024;39(11):2039–2048. https://gp2.org; GP2 Genome Browser, https://gp2.broadinstitute.org.
10. MDSGene. Movement Disorder Society genetic mutation database. https://www.mdsgene.org.

*PPMI is a public-private partnership funded by The Michael J. Fox Foundation for Parkinson's Research
and funding partners. Data used in this report were obtained from the PPMI database.*
