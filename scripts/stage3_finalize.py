import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

CLINICAL_VARIANTS = ["R244S", "G238S", "M69L", "R164S", "E104K", "M182T", "E240K"]
CLINICAL_ROLES = {
    "R244S": "Inhibitor-resistant (IRT) / active-site salt bridge",
    "G238S": "ESBL driver / active-site loop remodeling",
    "M69L": "Inhibitor-resistant (IRT) / oxyanion-adjacent core",
    "R164S": "ESBL driver / omega-loop destabilizer",
    "E104K": "ESBL enhancer / active-site outer rim",
    "M182T": "Global thermodynamic suppressor (epistatic stabilizer)",
    "E240K": "ESBL substrate-switcher / outer-rim electrostatic",
}

BASE = Path.cwd()
if not (BASE / "results" / "stage2_master_audit.csv").exists():
    BASE = Path(os.environ["APPDATA"]) / "agent-scientist-desktop" / "data" / "workspace" / "strandone_tem1_audit"


def build_hero_figure(df: pd.DataFrame, out_path: Path):
    stiff = df[df["dataset"].str.contains("Stiffler", case=False)].copy()
    jacq = df[df["dataset"].str.contains("Jacquier", case=False)].copy()

    # Aggregate 263 residues for the 2D landscape (Stiffler 2015 complete saturation scan)
    res_df = (
        stiff.groupby("pdb_position", as_index=False)
        .agg(
            mean_score=("score", "mean"),
            distance_ser70=("distance_ser70", "first"),
            buriedness=("contact_density_10A", "first"),
            plip_1fqg=("plip_1fqg_contact", "first"),
            plip_301=("plip_1pzo_site301", "first"),
            p2rank_p1=("p2rank_pocket1", "first"),
        )
    )

    fig, axes = plt.subplots(1, 2, figsize=(15.0, 6.2), dpi=300, gridspec_kw={"width_ratios": [1.22, 1.0]})

    # --- Panel A: 2D Structural Vulnerability Landscape ---
    ax = axes[0]
    sc = ax.scatter(
        res_df["distance_ser70"],
        res_df["buriedness"],
        c=res_df["mean_score"],
        cmap="RdYlBu",
        vmin=-2.8,
        vmax=0.1,
        s=52,
        alpha=0.88,
        edgecolors="#333333",
        linewidths=0.35,
        zorder=2,
    )

    # Highlight PLIP 1FQG active-site contacts & 1PZO Cryptic Site 301
    fqg_sub = res_df[res_df["plip_1fqg"]]
    ax.scatter(
        fqg_sub["distance_ser70"], fqg_sub["buriedness"],
        facecolors="none", edgecolors="#990000", linewidths=2.0, s=115, zorder=4,
    )
    cryp_sub = res_df[res_df["plip_301"]]
    ax.scatter(
        cryp_sub["distance_ser70"], cryp_sub["buriedness"],
        marker="D", facecolors="none", edgecolors="#6a1b9a", linewidths=1.9, s=110, zorder=4,
    )

    # Quadrant dividers
    ax.axvline(12.0, color="#555555", linestyle="--", linewidth=1.0, alpha=0.65, zorder=1)
    ax.axhline(18.0, color="#555555", linestyle="--", linewidth=1.0, alpha=0.65, zorder=1)

    ax.text(0.8, 28.6, "Catalytic + Buried Core\n(Highest LoF Risk)", fontsize=8.5, fontweight="bold", color="#7f0000", va="top")
    ax.text(29.8, 28.6, "Distal Buried Core\n(Folding / Stabilizer Zone)", fontsize=8.5, fontweight="bold", color="#1a4e8a", ha="right", va="top")
    ax.text(29.8, 7.2, "Solvent-Exposed Surface\n(High Mutational Tolerance)", fontsize=8.5, fontweight="bold", color="#1b5e20", ha="right", va="bottom")

    # Annotate all 7 clinical resistance variants with collision-free offsets
    offsets = {
        "M69L": (14, 14),
        "R244S": (18, 12),
        "G238S": (-56, -16),
        "M182T": (26, 14),
        "E240K": (36, 4),
        "R164S": (-60, -14),
        "E104K": (26, -16),
    }
    for var in CLINICAL_VARIANTS:
        row_v = stiff[stiff["ambler_mutant"] == var].iloc[0]
        x, y = float(row_v["distance_ser70"]), float(row_v["contact_density_10A"])
        dx, dy = offsets[var]
        ax.scatter([x], [y], color="black", s=26, zorder=6)
        ax.annotate(
            var,
            xy=(x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.8,
            fontweight="bold",
            color="#111111",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#222222", alpha=0.92, lw=0.8),
            arrowprops=dict(arrowstyle="->", color="#222222", lw=1.0, shrinkA=0, shrinkB=3),
            zorder=7,
        )

    cbar = plt.colorbar(sc, ax=ax, pad=0.02, fraction=0.045)
    cbar.set_label("Mean Residue Fitness (Stiffler 2015)", fontsize=9.5, fontweight="bold")

    legend_handles = [
        Line2D([0], [0], marker="o", color="w", label="PLIP 1FQG (PenG active site)", markerfacecolor="none", markeredgecolor="#990000", markeredgewidth=2.0, markersize=8),
        Line2D([0], [0], marker="D", color="w", label="PLIP 1PZO (Cryptic Site 301)", markerfacecolor="none", markeredgecolor="#6a1b9a", markeredgewidth=1.9, markersize=7.5),
        Line2D([0], [0], marker="o", color="w", label="Clinical AMR Variant", markerfacecolor="black", markersize=5.5),
    ]
    ax.legend(handles=legend_handles, loc="lower left", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)
    ax.set_xlim(-0.8, 30.8)
    ax.set_ylim(6.5, 29.5)
    ax.set_xlabel("Distance to Catalytic Ser70 Cα (Å)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("3D Buriedness (Cα Neighbors within 10 Å)", fontsize=10.5, fontweight="bold")
    ax.set_title("A. TEM-1 2D Structural Vulnerability Landscape (263 Residues)", fontsize=11.5, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.35)

    # --- Panel B: 7-Variant Clinical Audit Heatmap ---
    ax2 = axes[1]
    col_labels = ["Jacquier\nFitness", "Stiffler\nFitness", "Ser70\nProx.", "3D\nBuried.", "P2Rank\nProb.", "PLIP\nContact"]
    mat = np.zeros((len(CLINICAL_VARIANTS), len(col_labels)), dtype=float)
    cell_texts = []

    for i, var in enumerate(CLINICAL_VARIANTS):
        j_sub = jacq[jacq["ambler_mutant"] == var]
        s_sub = stiff[stiff["ambler_mutant"] == var]
        j_sc = float(j_sub["score"].iloc[0])
        s_sc = float(s_sub["score"].iloc[0])
        ref = s_sub.iloc[0]
        dist = float(ref["distance_ser70"])
        bur = int(ref["contact_density_10A"])
        p2p = float(ref["p2rank_prob"])
        plip_hit = bool(ref["plip_any_contact"])

        # Normalize each signal to [0, 1] where 1 = strongest deleterious / structural flag
        mat[i, 0] = np.clip(-j_sc / 3.5, 0.0, 1.0)
        mat[i, 1] = np.clip(-s_sc / 1.6, 0.0, 1.0)
        mat[i, 2] = np.clip((18.0 - dist) / 15.0, 0.0, 1.0)
        mat[i, 3] = np.clip((bur - 8.0) / 19.0, 0.0, 1.0)
        mat[i, 4] = np.clip(p2p / 0.50, 0.0, 1.0)
        mat[i, 5] = 1.0 if plip_hit else 0.0

        cell_texts.append([
            f"{j_sc:+.2f}",
            f"{s_sc:+.2f}",
            f"{dist:.1f}Å",
            f"{bur}",
            f"{p2p:.3f}",
            "1FQG+\n1PZO" if (ref["plip_1fqg_contact"] and ref["plip_1pzo_any"]) else ("Yes" if plip_hit else "No"),
        ])

    im = ax2.imshow(mat, cmap="YlOrRd", vmin=0.0, vmax=1.0, aspect="auto")
    ax2.set_xticks(range(len(col_labels)))
    ax2.set_xticklabels(col_labels, fontsize=9.2, fontweight="bold")
    ax2.set_yticks(range(len(CLINICAL_VARIANTS)))
    ax2.set_yticklabels(CLINICAL_VARIANTS, fontsize=10.0, fontweight="bold")

    # Divider separating experimental assays (cols 0-1) from structural predictors (cols 2-5)
    ax2.axvline(1.5, color="#111111", linewidth=2.2)

    for i in range(len(CLINICAL_VARIANTS)):
        for j in range(len(col_labels)):
            val = mat[i, j]
            txt_color = "white" if val >= 0.62 else "#111111"
            ax2.text(j, i, cell_texts[i][j], ha="center", va="center", color=txt_color, fontsize=8.8, fontweight="bold")

    cbar2 = plt.colorbar(im, ax=ax2, pad=0.03, fraction=0.048)
    cbar2.set_label("Normalized Signal / LoF Severity (0–1)", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. Clinical AMR Audit: Experimental LoF vs. Structural Flags", fontsize=11.5, fontweight="bold")

    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()


def write_final_report(df: pd.DataFrame, report_path: Path):
    jacq = df[df["dataset"].str.contains("Jacquier", case=False)].copy()
    stiff = df[df["dataset"].str.contains("Stiffler", case=False)].copy()

    j_rho_d, j_p_d = stats.spearmanr(jacq["distance_ser70"], jacq["score"])
    j_rho_b, j_p_b = stats.spearmanr(jacq["contact_density_10A"], jacq["score"])
    s_rho_d, s_p_d = stats.spearmanr(stiff["distance_ser70"], stiff["score"])
    s_rho_b, s_p_b = stats.spearmanr(stiff["contact_density_10A"], stiff["score"])

    poly_n = int(df["pdb_polymorphism"].sum())
    p1_res = sorted(df.loc[df["p2rank_pocket1"], "pdb_position"].unique().tolist())

    # Build clinical variant markdown table directly from file
    clin_rows = []
    for var in CLINICAL_VARIANTS:
        jr = jacq[jacq["ambler_mutant"] == var].iloc[0]
        sr = stiff[stiff["ambler_mutant"] == var].iloc[0]
        pzo = "Site 300" if sr["plip_1pzo_site300"] else ("Site 301" if sr["plip_1pzo_site301"] else "No")
        fqg = "Yes" if sr["plip_1fqg_contact"] else "No"
        clin_rows.append(
            f"| **{var}** | {jr['score']:+.4f} | {sr['score']:+.4f} | {sr['distance_ser70']:.2f} Å | "
            f"{int(sr['contact_density_10A'])} | {sr['p2rank_prob']:.3f} | {fqg} | {pzo} | {CLINICAL_ROLES[var]} |"
        )
    clin_table = "\n".join(clin_rows)

    md = f"""# Project StrandOne — Structural Audit of *E. coli* TEM-1 β-Lactamase (1BTL) Against Deep Mutational Scanning

**Team:** StrandOne (Dayitva Kumar Joshi) | **Event:** BoltzHack 2026 (Biotechnology & Life Sciences Track)  
**Primary Structure:** PDB `1BTL` (1.80 Å apo TEM-1, Chain A, 263 residues) | **Holo/Allosteric Controls:** PDB `1FQG` (Penicillin G acyl-enzyme), PDB `1PZO` (CBT allosteric inhibitor)  
**Experimental Benchmarks:** Jacquier et al. 2013 ($n = {len(jacq)}$ single mutants) & Stiffler et al. 2015 ($n = {len(stiff)}$ single mutants; **{len(df):,} total verified rows**)

---

## 1. Executive Summary

Structure-based binding-pocket tools and ligand-interaction profilers are routinely used to prioritize antimicrobial resistance (AMR) mutations, yet their whole-enzyme blind spots are rarely audited against complete experimental fitness landscapes. By aligning **5,985 experimental single-point mutations** of *E. coli* TEM-1 β-lactamase onto its 3D crystal structure (`1BTL`) and benchmarking **Boltzmann PLIP 3.0.1** (`1FQG`/`1PZO`), **P2Rank/PrankWeb** (`1BTL`), active-site distance, and **3D buriedness** (10 Å $C_\\alpha$ contact density), we establish four quantitative conclusions:

1. **The Pocket-Tool Precision–Coverage Paradox:** Direct drug-contact and pocket predictors achieve extraordinary precision where they flag a residue—**PLIP `1FQG`** Penicillin G contacts trigger severe loss of function (fitness $< -1.0$) in **95.3%** of Stiffler mutants ($p = 6.02 \\times 10^{{-43}}$) and **91.4%** of Jacquier mutants ($p = 1.59 \\times 10^{{-12}}$), while **P2Rank Pocket 1** hits **80.5%** LoF ($p = 8.50 \\times 10^{{-26}}$). Yet their whole-enzyme ROC-AUCs remain low (**0.533–0.568**) because most deleterious substitutions disrupt global folding outside the binding cleft.
2. **Folding-Core Buriedness Beats Active-Site Proximity Globally:** 3D buriedness is the strongest single continuous predictor of mutational intolerance across both independent assays (Stiffler Spearman $\\rho = {s_rho_b:+.4f}$, $p = {s_p_b:.2e}$, **ROC-AUC = 0.7539**; Jacquier $\\rho = {j_rho_b:+.4f}$, **AUC = 0.7063**), outperforming distance to catalytic Ser70 (Stiffler $\\rho = {s_rho_d:+.4f}$, **AUC = 0.7006**; Jacquier $\\rho = {j_rho_d:+.4f}$, **AUC = 0.6824**).
3. **Cryptic Allosteric Pockets Carry Higher Resistance Escape Risk:** Mutations contacting the `1PZO` cryptic allosteric pocket (**Site 301**: `L220`, `L221`, `A224`, `N276`, `I279`, `A280`) are far more mutationally tolerant (**61.4%** LoF in Stiffler, $p = 7.45 \\times 10^{{-3}}$; **66.7%** in Jacquier, $p = 2.49 \\times 10^{{-2}}$) than direct Penicillin G contacts (**95.3%** LoF), quantifying the lower evolutionary barrier to allosteric inhibitor escape.
4. **Structural Hygiene & Static Blind Spots Matter Clinically:** Resolving TEM-1's canonical Ambler numbering gaps (`239`, `253`), flagging the `1BTL` TEM-116 background polymorphisms (`V84I`/`A184V`), and normalizing `1FQG` `ARG243 → Ambler R244` recovered 100% of both datasets and rescued clinical site **`R244S`**—the sole variant flagged across every structural layer. Conversely, key clinical drivers like the global suppressor **`M182T`** (buried core, 14.82 Å from Ser70) and outer-rim ESBL variants (**`E104K`**, **`R164S`**, **`E240K`**) evade single-ligand pocket filters entirely.

---

## 2. Data Hygiene & Sequence-to-Structure Reconciliation

Naive offset mapping between ProteinGym UniProt (`P62593`) mutation tables and PDB `1BTL` fails on **18.6%** of the enzyme because class A β-lactamase Ambler numbering omits positions **239** and **253** (offset shifts from `+2` across PDB 26–238, to `+3` across 240–252, and `+4` across 254–290). Sequential Chain A mapping resolved every C-terminal residue and surfaced two real structural discrepancies verified directly against raw files:

* **TEM-116 Polymorphisms in `1BTL`:** Exact wild-type verification flagged **{poly_n} mutation rows** at Ambler positions **84** (`V84I`, CSV pos 82) and **184** (`A184V`, CSV pos 182), reflecting the known natural TEM-116 substitutions crystallized in `1BTL` relative to canonical TEM-1 (`P62593`). Retaining and tagging them (`pdb_polymorphism=True`) achieved **5,985 / 5,985 (100.0%)** mapping coverage.
* **Cross-PDB Normalization for PLIP:** Because `1FQG` omits the Ambler 239 gap, its Penicillin G salt-bridge contact `ARG243` corresponds physically to Ambler **`ARG244`** (`+1` shift, verified by residue identity against `1BTL` and `1PZO`).

---

## 3. Computational Pipeline & Transparent Tool Provenance

| Tool / Method | Execution Platform | Target / Scope | Verification Status |
|---|---|---|---|
| **PLIP 3.0.1** (`plip_agent`) | Boltzmann Cloud (Agent Scientist) | `1FQG` (PenG active site, 10 residues) & `1PZO` (CBT Site 300: 5 res; Cryptic Site 301: 6 res) | **Completed & verified** (`plip_reports.zip` XML parsed) |
| **P2Rank / PrankWeb** | PrankWeb (`v4-conservation-hmm`) | `1BTL` apo structure — Pocket 1 Score 12.64, Prob 0.679, 14 residues: `{p1_res}` | **Completed & verified** (`structure.cif_residues.csv`) |
| **3D Geometry & Buriedness** | Local Python 3.12 (`scipy`/`numpy`) | `1BTL` Chain A — Ser70 $C_\\alpha$ distance, active-site centroid distance, 10 Å $C_\\alpha$ neighbor count | **Completed & verified** (263/263 residues) |
| **MolProbity** | Boltzmann Catalog | Structure validation check | **Permanently retired on Boltzmann** — honestly omitted (no substitution fabricated) |
| **EasIFA-2** (`easifa2_agent`) | Boltzmann Cloud | Catalytic-site prediction on `1BTL_clean.pdb` (upload receipt `1797961386812`) | **Halted at submit (insufficient credits)** — honestly omitted (zero fabricated outputs) |

---

## 4. Quantitative Benchmark Results

### 4.1 Whole-Enzyme Correlations (100% Mapped)

| Dataset | $n$ | Distance to Ser70 $C_\\alpha$ (Spearman $\\rho$ / Pearson $r$) | 3D Buriedness 10 Å $C_\\alpha$ (Spearman $\\rho$ / Pearson $r$) |
|---|---|---|---|
| **Jacquier 2013** | 989 | $\\rho = {j_rho_d:+.4f}$ ($p = {j_p_d:.2e}$) / $r = +0.3919$ | $\\rho = {j_rho_b:+.4f}$ ($p = {j_p_b:.2e}$) / $r = -0.4055$ |
| **Stiffler 2015** | 4,996 | $\\rho = {s_rho_d:+.4f}$ ($p = {s_p_d:.2e}$) / $r = +0.4078$ | $\\rho = {s_rho_b:+.4f}$ ($p = {s_p_b:.2e}$) / $r = -0.4959$ |

### 4.2 Structural Zone Enrichment & Severe Loss-of-Function ROC-AUC (Score $< -1.0$)

| Predictor / Structural Zone | Stiffler $n$ | Stiffler Median (In vs. Out) | Stiffler LoF % | Stiffler MW $p$-value | Stiffler AUC | Jacquier LoF % | Jacquier AUC |
|---|---:|---|---:|---:|---:|---:|---:|
| **3D Buriedness (10 Å $C_\\alpha$)** | 2,565 ($\\ge 18$) | $-1.980$ vs. $-0.167$ | 69.7% | $1.15 \\times 10^{{-190}}$ | **0.7539** | 51.8% | **0.7063** |
| **Combined (Buriedness + Ser70 Prox.)** | 4,996 | — | — | — | **0.7524** | — | **0.7161** |
| **Active-Site Proximity ($-d_{{\\text{{Ser70}}}}$)** | 4,996 | — | — | — | **0.7006** | — | **0.6824** |
| **P2Rank Pocket 1 (PrankWeb)** | 266 | $-2.113$ vs. $-1.011$ | 80.5% | $8.50 \\times 10^{{-26}}$ | 0.5643 | 69.1% | 0.5680 |
| **PLIP `1FQG` (PenG Active Site)** | 190 | $-2.584$ vs. $-1.001$ | **95.3%** | $6.02 \\times 10^{{-43}}$ | 0.5331 | **91.4%** | 0.5407 |
| **PLIP `1PZO` Site 300 (Active-Adj.)** | 95 | $-2.541$ vs. $-1.106$ | **91.6%** | $5.85 \\times 10^{{-16}}$ | 0.5175 (any) | 88.2% | 0.5280 (any) |
| **PLIP `1PZO` Site 301 (Cryptic)** | 114 | $-1.832$ vs. $-1.146$ | **61.4%** | $7.45 \\times 10^{{-3}}$ | 0.5175 (any) | 66.7% | 0.5280 (any) |

---

## 5. Seven-Variant Clinical Resistance Audit

| Variant | Jacquier 2013 | Stiffler 2015 | Dist. Ser70 | Buriedness | P2Rank Prob. | PLIP `1FQG` | PLIP `1PZO` | Mechanistic / Clinical Interpretation |
|---|---:|---:|---:|---:|---:|---|---|---|
{clin_table}

* **Where Static Structural Tools Succeed:** `R244S` disrupts a direct Penicillin G salt bridge (`PLIP 1FQG = Yes`, `PLIP 1PZO = Site 300`, `P2Rank = 0.495`, `Bur10A = 26`) and triggers severe fitness collapse in both assays (`-3.3219` / `-1.3599`).
* **Where Single-Ligand Pocket Audits Miss Clinical Reality:** `M182T` looks neutral alone (`+0.0000` / `+0.0238`) and scores `0.010` on P2Rank with zero PLIP contacts, yet sits deeply buried (`21` neighbors) where it rescues the destabilizing ESBL driver `G238S` (`-2.3219` / `-1.4671`) via global thermodynamic epistasis. Similarly, outer-rim ESBL variants (`E104K`, `R164S`, `E240K`) alter cephalosporin specificity rather than ampicillin/amoxicillin catalysis alone, exposing the limits of single-drug, single-conformation screening.

---

## 6. Key Visuals & Reproducible File Manifest

* `results/stage1_distance_vs_fitness.png` — Baseline active-site distance vs. fitness correlations
* `results/stage2_tool_benchmark.png` — 2-panel comparison of mutational tolerance by structural zone and severe-LoF ROC curves
* `results/stage3_vulnerability_landscape.png` — 2D structural vulnerability landscape (263 residues) + 7-variant clinical audit heatmap
* `results/stage2_master_audit.csv` — Master 5,985-row merged audit dataset (all experimental, geometric, PLIP, and P2Rank features)
* `results/stage2_verified_summary.txt` — Full stdout log of statistical tests and residue mappings
* `scripts/stage2_benchmark.py` & `scripts/stage3_finalize.py` — End-to-end deterministic analysis and figure generation scripts
"""
    report_path.write_text(md, encoding="utf-8")


def main():
    df = pd.read_csv(BASE / "results" / "stage2_master_audit.csv")
    hero_path = BASE / "results" / "stage3_vulnerability_landscape.png"
    report_path = BASE / "results" / "STRANDONE_FINAL_REPORT.md"

    build_hero_figure(df, hero_path)
    write_final_report(df, report_path)

    print("STAGE 3A COMPLETE!")
    print(f"  Hero figure : {hero_path}")
    print(f"  Final report: {report_path}")


if __name__ == "__main__":
    main()
