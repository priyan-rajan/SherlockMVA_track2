# sherlockMVA Track 2 — Structure, molecular dynamics and drug search for *BUB1B*-related MVA

The goal of this study is to develop drug repurposing strategies for a single patient with mosaic variegated aneuploidy syndrome 1 (MVA1). WGS analysis revealed candidate compound heterozygous variants in *BUB1B*.
This document walks through everything done for Track 2, step by step.

---

## Contents

1. [Overview of the workflow](#1-overview-of-the-workflow)
2. [Step 1 — Variant interpretation and the reframe](#2-step-1--variant-interpretation-and-the-reframe)
3. [Step 2 — Structure preparation and docking-style analysis (pocket detection)](#3-step-2--structure-preparation-and-docking-style-analysis-pocket-detection)
4. [Step 3 — Molecular dynamics, WT vs N1002K](#4-step-3--molecular-dynamics-wt-vs-n1002k)
5. [Step 4 — Drug search (literature and regulatory scan)](#5-step-4--drug-search-literature-and-regulatory-scan)
6. [Step 5 — Reconciliation and claim verification](#6-step-5--reconciliation-and-claim-verification)
7. [Synthesis: the candidate ladder](#7-synthesis-the-candidate-ladder)
8. [Limitations](#8-limitations)
9. [Reproducibility and provenance](#9-reproducibility-and-provenance)

---

## 1. Biological mechanism involving BUB1B in eukaryotic cells


```
Variant call (WGS)
      │
      ▼
Step 1  Premature Termination Codon (PTC) / Nonsense mediated decay (NMD) analysis ──► reframe: N1002K is the child's ONLY source of BUBR1
      │
      ├──► Step 2  AlphaFold model → mutant → fpocket     "is there anything to bind?"      → NO
      │
      ├──► Step 3  OpenMM MD, WT vs N1002K (10.5 ns ×2)   "is the mutant destabilised?"     → YES, locally
      │
      └──► Step 4  PubMed + regulatory scan of drugs      "what can raise BUBR1 output?"    → readthrough first
                         │
                         ▼
               Step 5  verify every claim, correct errors
```

Steps 2 and 3 are packaged as one Nextflow pipeline (`2026-10-24_bub1b-pipeline-nextflow`) with two stages: structure/druggability (env `bubdock`) and MD (env `bubmd`).

## 2. Step 1 — Variant interpretation and the reframe

### Variants

| | |
|---|---|
| Gene / transcript | *BUB1B*, `NM_001211.6` = `ENST00000287598.11` (23 exons, + strand, CDS 3153 nt) |
| Allele 1 | `c.2210T>G p.Leu737Ter`, exon 17/23, stop-gained, likely pathogenic (PVS1) |
| Allele 2 | `c.3006T>G p.Asn1002Lys`, exon 23/23, missense, VUS (PM2_supporting) |
| Protein | UniProt `O60566` (BUB1B_HUMAN, 1050 aa); pseudokinase domain 766–1050 |
| Zygosity | Both `0/1`, PASS (AD 21,25 and 15,13). **Phasing was not established**, so the trans configuration is assumed, not proven. |

### Method

`scripts/ptc_context.py` pulls the MANE CDS and exon structure from the Ensembl REST API. For each allele it computes:

- the codon change (ref → alt) and stop class
- the −1…+5 nucleotide context
- the exon index
- the distance from the premature termination codon (PTC) to the last exon–exon junction
- an NMD prediction using the 50–55 nt rule
- the domain containing the missense residue

### Findings

- `c.2210T>G` converts `TTA` to **`TGA` (opal/UGA)**, in the context `GTTAAGT` (+4 = A, +5 = G).
- The PTC lies **747 nt upstream of the last exon–exon junction**, far beyond the 50–55 nt rule. It is a **predicted NMD substrate**, so allele 1 gives essentially no protein.
- **N1002K is therefore the child's only source of BUBR1.** It is the pivot of the case, not a bystander.
- Asn1002 sits **6 residues from the PLK1 site T1008**, inside the pseudokinase domain. That domain relays KARD phosphorylation, which recruits PP2A-B56 and drives checkpoint silencing and chromosome alignment (PMID 33207204).
- Known MVA1 missense variants cluster in the same domain (814, 844, 909, 921, 1012). All are annotated as compound heterozygous with a nonsense allele, which matches this patient's candidate architecture.

### The reframe

> This is a **single-hypomorphic-allele problem**, not a two-hit problem.

The only useful therapeutic direction is to **increase functional BUBR1 output**. That means either readthrough of the PTC allele or making the missense product better behaved.

**Quantitative target.** Graded BUBR1 knockdown in human cells (residual 77 / 58 / 14 / 10 / 8.5%; PMID 18932004) shows premature chromatid separation at every level, but aneuploidy only below about 50% residual BUBR1. This turns the proposal into arithmetic:

```
required readthrough = 50% − (measured BUBR1 in patient cells, % of control)
```

The patient's own residual BUBR1 has **not been measured**. It is the missing number.

---

## 3. Step 2 — Structure preparation and docking-style analysis (pocket detection)

**Question:** does N1002K create, or sit next to, a pocket a small molecule could occupy to stabilise the protein?

> **Important clarification.** No ligand-docking campaign (docking a compound library into BUBR1) was run, and this was deliberate. The chaperone, proteasome and checkpoint compounds under discussion act on their own protein targets, so docking them into BUBR1 would address the wrong target. The structural "docking" work is **pocket detection and druggability scoring with fpocket**, which asks whether anything exists to dock into.

### Methods

| Stage | Method / tool |
|---|---|
| Structure | AlphaFold DB model **AF-O60566-F1 (v6)**, with per-residue pLDDT |
| Regions | Full-length protein, and the C-terminal construct **750–1050** (pseudokinase domain plus flanking residues) |
| Mutant | WT to **N1002K** by PyMOL mutagenesis with local repack (`pymol-open-source 3.1.0`); residue identity verified |
| Pocket detection | **fpocket 4.2.3** on full-length, WT kinase region and N1002K kinase region |
| Ranking | Pockets parsed and ranked by druggability score, and flagged if they line residue 1002 |
| Other tools | openbabel 3.2.1, pdb-tools 2.7.0, biopython 1.88, Python 3.11, Nextflow 25.10.4 (env `bubdock`) |

The run produced **151 pocket rows** across the regions, including a 97-pocket full-length survey.

### Findings

| Observation | Result |
|---|---|
| Confidence at the site | Cα pLDDT at residue 1002 is **91.1**, so the site is well modelled and not a disordered artefact |
| Best pocket, all 97 full-length pockets | druggability **0.169** (pocket 9, 1514 Å³) |
| Best pocket, kinase region | **0.132** |
| Pocket lining residue 1002 | **0.005** in both WT and mutant (WT pocket 5 vs mutant pocket 6, 374.3 vs 374.4 Å³) |
| Effect of the mutation on pockets | **No new cavity.** WT and N1002K share the identical top pocket (0.132) |

For scale, scores of about 0.5 or higher are usually taken as ligandable. Nothing in BUBR1 comes close, which is consistent with a scaffold or protein–protein-interaction surface.

### What this means

- N1002K loosens packing and exposes a side chain (Step 3), but **leaves no cavity to fill**.
- This **rules out the "direct stabiliser" arm**: a chemical chaperone that binds N1002K and props it up is not realistic.
- It also rules out docking against BUBR1 at all.
- The strategy moves from a protein target to a **pathway** target: how much BUBR1 the cell makes, and how it copes with aneuploidy.

Reporting this as a negative result is intentional. It is the reason the submission does not propose a BUBR1-binding drug.

---

## 4. Step 3 — Molecular dynamics, WT vs N1002K

**Question:** is N1002K destabilising the pseudokinase domain, or is it a benign substitution?

### Methods

| Item | Setting |
|---|---|
| Systems | Pseudokinase region **750–1050** (301 residues, ~4.9k atoms), **WT vs N1002K** |
| Input | Extracted from AlphaFold AF-O60566-F1 (v6); mutant built by PyMOL mutagenesis with local repack; protonated and repaired with **pdbfixer** |
| Engine | **OpenMM** |
| Force field / solvent | **amber14-all** with **OBC2 (GBSA) implicit solvent** |
| Integration | 1.0 nm non-bonded cutoff, HBond constraints, **4 fs timestep using hydrogen mass repartitioning (HMR)**, Langevin thermostat at **300 K**, friction 1/ps |
| Protocol | Minimisation (2000 iterations), then 0.5 ns equilibration, then **10 ns production**, with frames every 100 ps |
| Sampling | **10.5 ns per system, 105 frames**. WT and mutant ran concurrently at 32 threads each |
| Analysis (`mdtraj`) | Backbone RMSD, Cα RMSF, heavy-atom packing (other residues' non-H atoms within 4.5 Å, per residue), SASA at residue 1002, DSSP helix/sheet occupancy. All values are means over the 105 frames. |

### Findings

| Quantity | WT | N1002K | Δ |
|---|---|---|---|
| Domain backbone RMSD (766–1050) | 2.62 Å | 2.62 Å | 0.00 |
| Variant-window RMSD (990–1015) | 0.85 Å | 1.49 Å | **+0.64 Å** |
| Variant-window RMSF (990–1015) | 0.97 Å | 1.48 Å | **+0.52 Å** |
| Packing contacts at residue 1002 | 85.2 | 69.4 | **−15.8** |
| SASA at residue 1002 (mean) | 32 Å² | 112 Å² | **+80 Å²** |
| SASA at residue 1002 (frame range) | 11–62 Å² | 73–163 Å² | **no overlap** |
| Helix occupancy (990–1015) | 0.79 | 0.76 | −0.03 |

**Verdict: N1002K causes local structural destabilisation without global unfolding.**

- The domain folds to the same global RMSD in both states, and secondary structure is preserved.
- The window around the variant becomes more mobile.
- The side chain loses about sixteen packing contacts and goes from buried to exposed on average.
- The signal was already present at 2.7 ns and persisted to 10.5 ns.
- The affected patch is contiguous and sits just N-terminal to the PLK1 site T1008.
- N1002K swaps an uncharged polar residue for a basic, positively charged one inside a hydrophobic helix in the C-lobe — classic recipe for local destabilization or an altered electrostatic surface near the activation-loop/substrate-binding side of the kinase.
- Being close to the PLK1-regulated T1008 means it could plausibly affect checkpoint kinase activation, not just folding.

The SASA ranges in the two states do not overlap across the 105 frames. This is why the difference in means can be trusted, even though individual frames vary widely.

### Interpretation

Local, partial destabilisation is what a **hypomorph** looks like. That is the property allele 2 needs for this genotype to be survivable. It fits the "single hypomorphic allele" framing from Step 1.

### Caveats

- One trajectory per state; no replicates.
- Implicit solvent.
- The KARD domain (<766) is not in the model, so inter-domain effects and PP2A-B56 interactions cannot be assessed.
- Part of the ΔSASA is simply the larger lysine side chain.
- This is not a ΔΔG.
- The decisive test is wet-lab: BUBR1 abundance and stability in patient cells.

---

## 5. Step 4 — Drug search (literature and regulatory scan)

**Goal:** replace model recall with verified evidence. Every shortlisted drug had its regulatory status checked, and every drug angle was anchored to a PubMed-verifiable mechanism.

### Methods

| Script | What it does |
|---|---|
| `scripts/ptc_context.py` | PTC/NMD analysis (Step 1) |
| `scripts/lit_scan.py` | Scripted PubMed scan (NCBI E-utilities) over **16 mechanism-anchored queries** covering 5 candidate angles and disease context. Pulls regulatory timelines for 6 named drugs from the Wikipedia REST API, and saves key abstracts. |

Outputs: `lit_scan.tsv` (queries, hit counts, top PMIDs), `regulatory_status.md`, `abstracts.md`.

### Findings by angle

**A. Codon readthrough (the mechanism fix).** UGA is the most readthrough-permissive stop class. Readthrough would give full-length, NMD-resistant BUBR1. It is the only lever upstream of all three defective arms (mitotic checkpoint complex, error correction, premature chromatid separation).

| Candidate | Fit for UGA | Status | Notes |
|---|---|---|---|
| **ELX-02** | Strongest | Phase 2, not approved | PTC-selective (PMID 32376628); modest, heterogeneous rescue across 206 patient organoids (PMID 42728176) |
| **Amlexanox** | Good | Approved (aphthous ulcers), discontinued in the US, oral in Japan | Readthrough plus NMD inhibition (UPF1) (PMID 28941771). Best approved fallback. |
| **2,6-Diaminopurine** | Best mechanistic match for UGA | Not an approved drug | UGA-specific, acts via FTSJ1 inhibition (PMID 32198346) |
| **Gentamicin** | Reads through all stops | Approved antibiotic | Paediatric precedent in 5 children (PMID 35234826). Ototoxic and nephrotoxic, so proof of principle only. |
| **Ataluren** | Weak | EU conditional approval, CHMP recommended non-renewal in 2024; FDA refused to file | UAA-biased; no effect at UGA in vivo (PMID 32343037). Included as a class member, not a lead. |

Two non-drug modalities in the same class are also noted:

- a **low-dose potentiator design**, where eRF3/GSPT1 degraders do not read through alone but potentiate aminoglycosides (PMID 42907672, 33764477)
- **engineered suppressor tRNA** delivered by LNP (PMID 42658930)

**B. Senolytics / SASP modulation (dasatinib + quercetin).** The supporting evidence is adjacent, not direct. The *Nature* 2011 result in BUBR1 progeroid mice used **genetic** clearance of p16^Ink4a-positive cells. No drug-senolytic study in BUBR1 mice exists. That gap is itself the cheapest bridge experiment. Dasatinib is FDA-approved; quercetin is not an approved drug; navitoclax is experimental.

**C. Proteasome / autophagy modulation.** Aneuploid cells depend on increased protein degradation (*Cancer Discov* 2024), so proteasome inhibition is selectively toxic to them. That is a **chemoprevention** or "purge aneuploid cells" strategy, not a fix for BUBR1. It is also non-specific, and chronic systemic use in a child is not deliverable because of neuro-, myelo- and cardiotoxicity. It is ranked last or kept as a second indication.

**D. BUBR1 acetylation–stability (NAD⁺ precursors, p300/CBP inhibition).** This acts on protein retention rather than synthesis, so it multiplies the readthrough lever instead of competing with it. There is mouse evidence in BUBR1-hypomorphic animals (PMID 24825348), though SIRT2 results are mixed (PMID 38009412). The catalytic p300/CBP tool compound is A-485 (PMID 28953875).

**Anti-targets.** MPS1, PLK1 and Aurora B inhibitors, taxanes, PP2A activators and CC-90009 are predicted to worsen this genotype. They weaken an already weak checkpoint or disable error correction.

### Two corrections made during the scan

- Drug senolytics had been stated as tested in BUBR1 mice. They were not (see B above).
- Quercetin and 2,6-diaminopurine had been loosely described. Neither is an approved drug.

---

## 6. Synthesis: the candidate ladder

| Hypothesis | Direction | Status |
|---|---|---|
| **A** | **Restore full-length BUBR1 from the UGA PTC.** ELX-02-class agents are the assay lead; amlexanox is the approved oral fallback (readthrough plus NMD inhibition); gentamicin is the paediatric precedent. | Lead hypothesis. Needs a patient-cell assay. |
| **B** | Senolytics / SASP modulation (D+Q) | Untested bridge experiment |
| **C** | Proteasome / autophagy modulation | Second indication (chemoprevention) only |
| **D** | Acetylation–stability (NAD⁺ precursors, p300/CBP inhibition) | Least risky; multiplies A |
| **×** | MPS1 / PLK1 / Aurora B inhibitors, taxanes, PP2A activators, CC-90009 | **Do not use** |

Note that the repo `README.md` and the final report order and label these slightly differently (the report's hypothesis B is proteasome inhibition and C is acetylation-stability; senolytics are folded in elsewhere). The content is the same.

**The headline.** The structural work (Steps 2 and 3) shows that N1002K is destabilising but not directly druggable. The PTC analysis (Step 1) shows that the missense allele is the only source of protein. Together they point to raising BUBR1 output, with readthrough first, rather than binding the mutant protein.

**The decisive experiment.** Measure BUBR1 abundance in patient cells and test readthrough with a PTC reporter. This gives the patient's residual BUBR1, which sets the required readthrough (50% minus that value).

## 8. Limitations

- Phasing is unestablished, so compound heterozygosity is a candidate, not a fact.
- MD is a single trajectory per state in implicit solvent, lacks the KARD domain, and gives no ΔΔG.
- NMD prediction is rule-based and was not measured. Patient-cell RT-qPCR would test it.
- Readthrough efficiency is not predicted quantitatively.
- Regulatory claims came partly from Wikipedia and must be rechecked against EMA/FDA labels before submission.
- PubMed hit counts are a proxy for evidence density, not quality.
- The Nextflow pipeline's own `results/06_md` and `results/07_md_analysis` hold **empty placeholder files** from a `-stub-run`. The MD numbers above come from the earlier standalone MD analysis (`2026-10-23_bub1b-md-stability`), not from that stub output. Run the pipeline for real to regenerate them.
- The MD, pocket and verification numbers in this document are taken from the project READMEs and the Track 2 report. They were not recomputed here.

## 9. Reproducibility and provenance

```bash
# Full pipeline (structure + MD)
cd ~/data/analysis/2026-10-24_bub1b-pipeline-nextflow
bash run_pipeline.sh -profile test             # fast smoke test
bash run_pipeline.sh                           # full: 10 ns MD ×2, about 12 h
bash run_pipeline.sh -profile structure_only   # Stage 1 only
bash run_pipeline.sh -resume

# Literature / regulatory scan
python3 scripts/ptc_context.py && python3 scripts/lit_scan.py

# Reconciliation
python3 verify_claims.py | tee run.log
```

Key pipeline parameters: `acc=O60566`, `kstart/kend=750/1050`, `mut_resid=1002`, `mut_aa=LYS`, `md_ns=10`, `md_threads=32`, `save_ps=100`.

Analyses of record (append-only):

- `2026-10-23_bub1b-virtual-docking`
- `2026-10-23_bub1b-md-stability`
- `2026-10-23_track2-lit-scan`
- `2026-10-24_bub1b-pipeline-nextflow`
- `2026-10-24_track2-reconciliation`
- `2026-10-20_bub1b-missense-functional-prediction`

External sources: AlphaFold DB, UniProt O60566, Ensembl REST, NCBI E-utilities (PMIDs cited inline), Wikipedia API.
