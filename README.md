# Team StrandOne: Auditing Structure-Based Drug-Pocket Tools Against 5,985 Experimental Mutations in *E. coli* TEM-1 β-Lactamase

[![SciSprint 2026](https://img.shields.io/badge/Hackathon-SciSprint%202026-0b6e4f)](https://www.boltzmann.co/)
[![Python 3.12](https://img.shields.io/badge/Python-3.12-3776ab)](https://www.python.org/)
[![Data Coverage](https://img.shields.io/badge/Mapped%20Mutations-5%2C985%20(100%25)-2e7d32)](#data-hygiene-three-numbering-traps-resolved)
[![Reproducibility](https://img.shields.io/badge/Reproducibility-File--Backed%20%26%20Deterministic-6a1b9a)](#hybrid-compute--tool-provenance)

An end-to-end structural bioinformatics benchmark built for the **SciSprint 2026 Hackathon** (Boltzmann Labs & ChemBio AI). This project audits how well standard drug-pocket tools (**PLIP 3.0.1** and **P2Rank/PrankWeb**) predict whole-enzyme mutational damage and clinical antibiotic resistance compared to whole-protein 3D geometry across **5,985 experimentally measured single mutations** in *E. coli* TEM-1 β-lactamase.

---

## Executive Summary & Key Findings

Pocket-based tools inspect only **~5–10%** of an enzyme's structure, yet antimicrobial resistance (AMR) and loss-of-function (LoF) mutations can occur anywhere in the protein. Auditing structural predictors against two independent Deep Mutational Scanning (DMS) landscapes (**Jacquier et al. 2013**, $n = 989$; **Stiffler et al. 2015**, $n = 4,996$) revealed four core findings:

| Structural Predictor | Severe LoF Rate (Precision, Stiffler) | Global ROC-AUC (Stiffler) | Key Takeaway |
| :--- | :---: | :---: | :--- |
| **PLIP 3.0.1 (`1FQG`, Penicillin G)** | **95.3%** ($p = 6.0 \times 10^{-43}$) | `0.533` | Extreme active-site precision, narrow global footprint (10 residues) |
| **P2Rank Pocket 1 (`1BTL`, Apo)** | **80.5%** | `0.564` | Strong cleft filter (14 residues), limited whole-enzyme ranking |
| **PLIP 3.0.1 (`1PZO`, Cryptic Site 301)** | **61.4%** ($p = 7.45 \times 10^{-3}$) | `0.518` | Significantly more mutation-tolerant than PenG contacts (escape risk) |
| **Active-Site Proximity (`Ser70` $C_\alpha$ dist)** | Continuous | `0.701` | Strong radial decay ($\rho = +0.41$), but misses distal core failures |
| **3D Buriedness (10 Å $C_\alpha$ neighbors)** | Continuous | **0.754** | **#1 global predictor** ($\rho = -0.496$, $p = 5.3 \times 10^{-309}$); folding dominates fitness |

### Clinical AMR Blind Spots (7-Variant Audit)
* **`R244S` (Caught Everywhere):** Flagged by PLIP (`1FQG` + `1PZO`), P2Rank (`0.495`), and 3D buriedness (`26` neighbors); collapses in both assays (`-3.32` / `-1.36`). *Rescued only after fixing the `1FQG` Ambler numbering shift.*
* **`M182T` (Epistatic Core Blind Spot):** Neutral alone (`+0.00` / `+0.02`) and invisible to pocket tools (`P2Rank 0.010`, `PLIP No`), yet deeply buried (`21` neighbors) as a global thermodynamic stabilizer for `G238S`.
* **`E104K`, `R164S`, `E240K` (Outer-Rim ESBL Blind Spots):** Sit 12–13 Å from `Ser70` with zero Penicillin G contacts—requiring multi-substrate holo complexes (e.g., cefotaxime, ceftazidime) to detect.

---

## Data Hygiene: Three Numbering Traps Resolved

Automated structural pipelines frequently fail silently on PDB numbering conventions. Resolving three alignment traps yielded **5,985 / 5,985 (100.0%)** verified sequence-to-structure coverage with zero dropped rows:

1. **Ambler Numbering Gaps (Positions 239 & 253):** Class A β-lactamase Ambler numbering intentionally skips 239 and 253. A naive UniProt (`P62593`) `+2` offset misaligns **18.6%** of the C-terminus. Sequential Chain A alignment mapped UniProt `24–286` cleanly onto `1BTL` Ambler `26–290`, preserving C-terminal clinical sites (`E240K`, `R244S`).
2. **Hidden TEM-116 Polymorphisms (`V84I` & `A184V`):** Exact wild-type verification flagged 48 mismatched rows at CSV positions 82 and 182. PDB `1BTL` carries natural TEM-116 background variants relative to canonical TEM-1. A live **`/steer`** directive in Agent Scientist mapped all 48 rows sequentially (`pdb_polymorphism=True`).
3. **Cross-PDB PLIP Normalization (`1FQG` Shift):** `1FQG` omits the Ambler 239 gap, causing PLIP to report a Penicillin G contact at `ARG243` instead of `ARG244`. A residue-identity verifier normalized `1FQG` `ARG243` $\rightarrow$ Ambler `ARG244` (`+1` shift).

---

## Hybrid Compute & Tool Provenance

Every statistic in this repository is computed deterministically from raw saved files with zero synthetic placeholders:

| Tool / Feature | Execution Engine | Target & Verified Output | Status |
| :--- | :--- | :--- | :--- |
| **PLIP 3.0.1 (`plip_agent`)** | Boltzmann Cloud (Agent Scientist) | `1FQG` (10 res, 15 records) & `1PZO` (Site 300: 5 res; Site 301: 6 res) | Completed (`plip_reports.zip`) |
| **P2Rank / PrankWeb** | PrankWeb v4 (Open P2Rank) | `1BTL` Apo Pocket 1: Score `12.64`, Prob `0.679`, 14 residues | Completed (`structure.cif_residues.csv`) |
| **3D Geometry & Buriedness** | Local Python 3.12 (NumPy/SciPy) | 263/263 residues: `Ser70` $C_\alpha$ distance, 10 Å $C_\alpha$ neighbor density | Completed ($0 local compute) |
| **MolProbity** | Boltzmann Tool Catalog | Planned crystal validation prior to pocket prediction | Retired (Honestly omitted) |
| **EasIFA-2 (`easifa2_agent`)** | Boltzmann Cloud | Catalytic-site prediction on `1BTL_clean.pdb` | Halted (Insufficient credits) |

---

## Repository Structure

```text
strandone-tem1-structural-audit/
├── data/
│   ├── 1BTL_clean.pdb                  # Cleaned apo TEM-1 Chain A (2,032 ATOM records, ~163 KiB)
│   ├── BLAT_ECOLX_Jacquier_2013.csv    # ProteinGym DMS dataset (n = 989)
│   └── BLAT_ECOLX_Stiffler_2015.csv    # ProteinGym DMS dataset (n = 4,996)
├── results/
│   ├── boltzmann_outputs/
│   │   └── plip_reports.zip            # Raw Boltzmann Cloud PLIP 3.0.1 XML/TXT reports (1FQG, 1PZO)
│   ├── stage2_master_audit.csv         # Master 5,985-row merged structural & DMS benchmark table
│   └── figures/                        # Stage 1, Stage 2, and Stage 3 publication figures
├── scripts/
│   ├── stage2_benchmark.py             # Alignment, 3D geometry, PLIP/P2Rank parsing & ROC-AUC audit
│   └── stage3_finalize.py              # Clinical 7-variant audit & vulnerability landscape plots
├── docs/
│   ├── STRANDONE_FINAL_REPORT.md       # Full technical audit report
│   └── StrandOne_SciSprint2026_Deck.pdf # Final 10-slide hackathon presentation
└── README.md
```

---

## Quickstart (Reproducing the Benchmark Locally)

```bash
# 1. Clone the repository
git clone https://github.com/<your-username>/strandone-tem1-structural-audit.git
cd strandone-tem1-structural-audit

# 2. Install lightweight Python dependencies
pip install numpy pandas scipy matplotlib

# 3. Run the deterministic structural benchmark and clinical audit
python scripts/stage2_benchmark.py
python scripts/stage3_finalize.py
```

---

## Future Scope
1. **EasIFA-2 Catalytic Scoring:** Complete deep-learning catalytic-site scoring on `1BTL_clean.pdb` to compare against PLIP and DMS.
2. **Thermodynamic $\Delta\Delta G$ & Epistasis:** Integrate FoldX / Rosetta $\Delta\Delta G$ to capture buried global suppressors like `M182T + G238S`.
3. **Multi-Drug Holo Ensembles:** Profile PLIP across cefotaxime, ceftazidime, and avibactam complexes to capture substrate-switching ESBL rim variants (`E104K`, `R164S`, `E240K`).
4. **Cross-Family Generalization:** Deploy the StrandOne audit pipeline onto clinical Class A/D carbapenemases (`KPC-2`, `CTX-M-15`, `OXA-48`).

---

## Author & Acknowledgments
* **Author:** Dayitva Kumar Joshi (1st-year B.Tech Biotechnology, **Team StrandOne**)
* **Acknowledgments:** Built during the **SciSprint 2026 Hackathon** organized by **Boltzmann Labs** and **ChemBio AI**. Experimental DMS data sourced from **ProteinGym** (Jacquier et al., 2013; Stiffler et al., 2015); crystal structures sourced from **RCSB PDB** (`1BTL`, `1FQG`, `1PZO`).