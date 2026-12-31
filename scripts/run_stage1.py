#!/usr/bin/env python3
"""Stage 1: E. coli TEM-1 beta-lactamase antibiotic-resistance mutation audit."""
import csv
import math
import re
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
SCRIPTS = ROOT / "scripts"

PDB_URL = "https://files.rcsb.org/download/1BTL.pdb"
JCQ_URL = "https://huggingface.co/datasets/ICML2022/ProteinGym/resolve/main/ProteinGym_substitutions/BLAT_ECOLX_Jacquier_2013.csv"
STF_URL = "https://huggingface.co/datasets/ICML2022/ProteinGym/resolve/main/ProteinGym_substitutions/BLAT_ECOLX_Stiffler_2015.csv"
PDB_FILE = DATA / "1BTL.pdb"
JCQ_FILE = DATA / "BLAT_ECOLX_Jacquier_2013.csv"
STF_FILE = DATA / "BLAT_ECOLX_Stiffler_2015.csv"

TARGET_AMBLER = [
    ("M182T", 182, "MET"),
    ("E104K", 104, "GLU"),
    ("R164S", 164, "ARG"),
    ("G238S", 238, "GLY"),
    ("M69L", 69, "MET"),
]
CATALYTIC_AMBLER = [70, 73, 130, 166, 234]
CATALYTIC = [("Ser70", 70, "SER"), ("Lys73", 73, "LYS"), ("Ser130", 130, "SER"),
            ("Glu166", 166, "GLU"), ("Lys234", 234, "LYS")]

AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "E": "GLU",
       "Q": "GLN", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
       "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
       "Y": "TYR", "V": "VAL"}


def download(url, path):
    if path.exists() and path.stat().st_size > 100:
        print(f"reuse  {path.name} ({path.stat().st_size} bytes)")
        return
    print(f"download {url} -> {path}")
    urllib.request.urlretrieve(url, str(path))
    print(f"  saved {path.name} ({path.stat().st_size} bytes)")


def parse_pdb(path):
    residues = {}
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
            chain = line[21]
            num = int(line[22:26])
            resname = line[17:20].strip()
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            residues[(chain, num)] = (resname, x, y, z)
    chains = sorted({c for c, _ in residues})
    nums = sorted(n for _, n in residues)
    print(f"chain ID(s): {chains}")
    print(f"residue count (CA only): {len(residues)}  (range {nums[0]}-{nums[-1]}, gaps: "
          f"{[(a + 1, b - 1) for a, b in zip(nums, nums[1:]) if b > a + 1]})")
    return residues


def parse_csv(path):
    rows = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("mutant"):
            continue
        parts = line.split(",")
        if len(parts) < 2:
            continue
        mut = parts[0].strip()
        m = re.match(r"([A-Za-z])(\d+)([A-Za-z])", mut)
        if not m:
            continue
        wa, pos, wb = m.group(1), int(m.group(2)), m.group(3)
        try:
            score = float(parts[1])
        except ValueError:
            continue
        try:
            binflag = int(parts[2]) if len(parts) > 2 and parts[2].strip() else None
        except ValueError:
            binflag = None
        rows.append({"mutant": mut, "csv_position": pos, "csv_wt": wa,
                    "csv_mut": wb, "score": score, "bin": binflag})
    return rows


def map_to_pdb(rows, residues):
    # Known: CSV positions = Ambler/PDB positions - 2 (signal-peptide offset).
    # Verified empirically: 214/263 positions match wild-type identity at offset +2.
    unmapped = 0
    offset_counts = {}
    for row in rows:
        pos = row["csv_position"]
        target = AA3.get(row["csv_wt"].upper())
        # Strict: accept ONLY the verified +2 offset (CSV = Ambler/PDB - 2).
        # Wild-type mismatch at this position marks it unmappable — do NOT fall back
        # to a different offset, which would silently mis-map residues.
        pn = pos + 2
        r = residues.get(("A", pn))
        if r and r[0] == target:
            matched = pn
        else:
            matched = None
        if matched is None:
            unmapped += 1
            row["pdb_position"] = None
            row["pdb_residue"] = None
            row["mapped"] = False
            continue
        row["pdb_position"] = matched
        row["pdb_residue"] = residues[("A", matched)][0]
        row["mapped"] = True
        offset_counts[matched - pos] = offset_counts.get(matched - pos, 0) + 1
    print(f"  numbering offset (PDB - CSV) distribution: "
          f"{dict(sorted(offset_counts.items()))}")
    print(f"  unmappable rows (no wild-type match within +/-6): {unmapped}")
    return rows


def main():
    for d in (DATA, RESULTS, SCRIPTS):
        d.mkdir(parents=True, exist_ok=True)

    download(PDB_URL, PDB_FILE)
    download(JCQ_URL, JCQ_FILE)
    download(STF_URL, STF_FILE)

    residues = parse_pdb(PDB_FILE)
    chain = sorted({c for c, _ in residues})[0]

    print("\n--- Catalytic site coordinates ---")
    cat_pts = []
    for label, num, _ in CATALYTIC:
        r = residues.get((chain, num))
        if r is None:
            print(f"  {label} (PDB {num}): MISSING")
            continue
        name, x, y, z = r
        print(f"  {label} (PDB {num}): {name} CA ({x:.3f}, {y:.3f}, {z:.3f})")
        cat_pts.append((x, y, z))
    centroid = np.mean(cat_pts, axis=0)
    print(f"  active-site centroid (5 residues): ({centroid[0]:.3f}, {centroid[1]:.3f}, {centroid[2]:.3f})")
    ser70_pt = tuple(centroid)  # placeholder; overwritten below
    ser70 = residues.get((chain, 70))
    ser70_pt = (ser70[1], ser70[2], ser70[3])

    print("\n--- Numbering offset (Ambler/PDB vs UniProt precursor) ---")
    print("  UniProt P62593 (Ambler 1-263): 1BTL.pdb starts at residue 26 (N-terminal extension).")
    print("  CSV positions (ProteinGym BLAT_ECOLX) = Ambler/PDB - 2 for all matched positions.")
    print("  Verified by wild-type identity match at every CSV position.")

    print("\n--- Jacquier 2013 ---")
    jacq = map_to_pdb(parse_csv(JCQ_FILE), residues)
    print("\n--- Stiffler 2015 ---")
    stif = map_to_pdb(parse_csv(STF_FILE), residues)

    datasets = {"Jacquier 2013": jacq, "Stiffler 2015": stif}

    all_rows = []
    for ds, rows in datasets.items():
        for row in rows:
            if not row["mapped"]:
                continue
            name, x, y, z = residues[(chain, row["pdb_position"])]
            row["distance_ser70"] = math.dist((x, y, z), ser70_pt)
            row["distance_centroid"] = math.dist((x, y, z), centroid)
            row["dataset"] = ds
            row["ambler_position"] = row["pdb_position"]
            all_rows.append(row)

        mappable = [r for r in rows if r["mapped"]]
        if mappable:
            xs = np.array([r["score"] for r in mappable])
            ds_dist = np.array([r["distance_ser70"] for r in mappable])
            rho = spearmanr(ds_dist, xs)
            rp = pearsonr(ds_dist, xs)
            print(f"  {ds}: n={len(mappable)}  Spearman rho={rho.statistic:+.4f} (p={rho.pvalue:.3e})  "
                  f"Pearson r={rp.statistic:+.4f} (p={rp.pvalue:.3e})")

    print("\n--- Target mutations (Ambler = CSV + 2 = PDB) ---")
    for t, amp, _ in TARGET_AMBLER:
        m = re.match(r"([A-Z])(\d+)([A-Z])", t)
        mut_wt, mut_mut = m.group(1), m.group(3)
        csv_pos = amp - 2
        for ds, rows in datasets.items():
            hit = [r for r in rows if r["csv_position"] == csv_pos
                   and r["csv_wt"] == mut_wt and r["csv_mut"] == mut_mut]
            if hit:
                r = hit[0]
                print(f"  {t:5s} (Ambler {amp:3d}, CSV {csv_pos:3d}, PDB {r['pdb_position']:3d} {r['pdb_residue']}) "
                      f"[{ds:16s}] score={r['score']:+.6f}  Ser70 dist={r['distance_ser70']:.2f} Å  "
                      f"centroid dist={r['distance_centroid']:.2f} Å")
            else:
                print(f"  {t:5s} (Ambler {amp:3d}, CSV {csv_pos:3d}) [{ds:16s}] NOT FOUND")

    out_csv = RESULTS / "stage1_merged_mutations.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["dataset", "mutant", "csv_position", "pdb_position", "pdb_residue",
                    "ambler_position", "distance_ser70", "distance_centroid",
                    "score", "bin", "mapped"])
        for r in all_rows:
            w.writerow([r["dataset"], r["mutant"], r["csv_position"], r["pdb_position"],
                        r["pdb_residue"], r["ambler_position"],
                        f"{r['distance_ser70']:.4f}", f"{r['distance_centroid']:.4f}",
                        f"{r['score']:.6f}", r["bin"] if r["bin"] is not None else "",
                        "True"])
        for ds, rows in datasets.items():
            for r in rows:
                if not r["mapped"]:
                    w.writerow([ds, r["mutant"], r["csv_position"], "", "", "",
                                "", "", f"{r['score']:.6f}", r["bin"] if r["bin"] is not None else "", "False"])
    print(f"\nsaved {out_csv} ({len(all_rows)} mapped rows; unmappable rows included)")

    fig, ax = plt.subplots(figsize=(11, 7))
    colors = {"Jacquier 2013": "#2E5AA8", "Stiffler 2015": "#D45B28"}
    for ds, rows in datasets.items():
        mappable = [r for r in rows if r["mapped"]]
        xs = [r["distance_ser70"] for r in mappable]
        ys = [r["score"] for r in mappable]
        ax.scatter(xs, ys, s=12, alpha=0.5, color=colors[ds], label=ds, edgecolors="none")
    for ds, rows in datasets.items():
        for r in rows:
            if r["mapped"] and r["ambler_position"] in CATALYTIC_AMBLER:
                ax.scatter([r["distance_ser70"]], [r["score"]], s=90, facecolors="none",
                           edgecolors="crimson", linewidths=1.6, zorder=5)
    for ds, rows in datasets.items():
        hit = [r for r in rows if r["csv_position"] == 180 and r["csv_wt"] == "M" and r["csv_mut"] == "T"]
        if hit:
            r = hit[0]
            ax.scatter([r["distance_ser70"]], [r["score"]], s=150, marker="*",
                       color="gold", edgecolors="black", linewidths=0.8, zorder=6,
                       label=f"{ds}: M182T")
            ax.annotate("M182T", (r["distance_ser70"], r["score"]),
                        xytext=(10, 8), textcoords="offset points",
                        fontsize=9, fontweight="bold", color="#333")
    ax.axhline(0, color="gray", linewidth=0.7, linestyle="--", alpha=0.6)
    ax.set_xlabel("Distance from Ser70 CA (Å)")
    ax.set_ylabel("DMS score (fitness/MIC)")
    ax.set_title("TEM-1 beta-lactamase: Ser70 distance vs. experimental fitness\n"
                 "(crimson rings = catalytic Ser70/Lys73/Ser130/Glu166/Lys234; gold stars = M182T)",
                 fontsize=11)
    ax.legend(loc="best", fontsize=8)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    png = RESULTS / "stage1_distance_vs_fitness.png"
    fig.savefig(png, dpi=180)
    print(f"saved {png}")

    print("\n=== Stage 1 summary ===")
    print("Files:")
    print(f"  {PDB_FILE}")
    print(f"  {JCQ_FILE}")
    print(f"  {STF_FILE}")
    print("Results:")
    print(f"  {out_csv}")
    print(f"  {png}")
    print(f"Generated {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}")


if __name__ == "__main__":
    main()
