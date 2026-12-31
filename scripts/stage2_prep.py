#!/usr/bin/env python3
"""Stage 2 prep: C-terminal residue mapping fix + clean PDB + full-dataset correlations."""
import csv
import math
import re
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"

PDB_FILE = DATA / "1BTL.pdb"
JCQ_FILE = DATA / "BLAT_ECOLX_Jacquier_2013.csv"
STF_FILE = DATA / "BLAT_ECOLX_Stiffler_2015.csv"

AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "E": "GLU",
       "Q": "GLN", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
       "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
       "Y": "TYR", "V": "VAL"}

# Ambler/PDB gaps: PDB 239 and 253 missing -> offsets in UniProt position
def uniprot_pos(pdb_num):
    # PDB 26-238 -> +2, PDB 240-252 -> +3, PDB 254-290 -> +4
    if 26 <= pdb_num <= 238:
        return pdb_num - 2
    if 240 <= pdb_num <= 252:
        return pdb_num - 3
    if 254 <= pdb_num <= 290:
        return pdb_num - 4
    return None

def parse_pdb(path):
    residues = {}
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            resname = line[17:20].strip()
            num = int(line[22:26])
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            residues[num] = (resname, x, y, z)
    return residues

def parse_csv(path):
    rows = []
    for line in open(path, encoding="utf-8", errors="replace"):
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

def main():
    residues = parse_pdb(PDB_FILE)
    print(f"Chain A residues (CA only): {len(residues)}")

    # distances
    ser70 = residues[70]
    ser70_pt = (ser70[1], ser70[2], ser70[3])
    # catalytic residues: Ser70, Lys73, Ser130, Glu166, Lys234
    cat_nums = [70, 73, 130, 166, 234]
    cat_pts = []
    for n in cat_nums:
        if n in residues:
            r = residues[n]
            cat_pts.append((r[1], r[2], r[3]))
            print(f"  cat PDB {n}: {r[0]}")
    centroid = np.mean(cat_pts, axis=0) if cat_pts else None
    print(f"  active-site centroid ({len(cat_pts)} residues): ({centroid[0]:.3f}, {centroid[1]:.3f}, {centroid[2]:.3f})")

    # clean PDB: ATOM records only, chain A only
    clean_path = DATA / "1BTL_clean.pdb"
    n_atom = 0
    with open(clean_path, "w", encoding="utf-8") as f:
        for line in open(PDB_FILE, encoding="utf-8", errors="replace"):
            if line.startswith("ATOM"):
                if line[21].strip() == "A":
                    f.write(line)
                    n_atom += 1
    size = clean_path.stat().st_size
    print(f"clean PDB: {n_atom} ATOM records, {size} bytes ({size/1024:.1f} KiB)")

    datasets = {"Jacquier 2013": (JCQ_FILE, parse_csv(JCQ_FILE)),
                "Stiffler 2015": (STF_FILE, parse_csv(STF_FILE))}

    all_rows = []
    summary = {}
    for ds, (path, rows) in datasets.items():
        print(f"\n--- {ds} ({len(rows)} rows) ---")
        mapped_ok = 0
        unmapped = 0
        offset_counts = {}
        for row in rows:
            pos = row["csv_position"]  # UniProt/Ambler-consistent position
            # find PDB number: UniProt pos + 2 for 26-238, +3 for 240-252, +4 for 254-290
            # i.e. PDB = pos + 2, +3, +4 depending on which segment
            found = None
            for pdb_num in range(26, 291):
                if pdb_num in (239, 253):
                    continue
                if uniprot_pos(pdb_num) == pos:
                    found = pdb_num
                    break
            target = AA3.get(row["csv_wt"].upper())
            if found is None:
                unmapped += 1
                row["pdb_position"] = None
                row["pdb_residue"] = None
                row["uniprot_position"] = pos
                row["mapped"] = False
                continue
            pdb_residue = residues[found][0]
            if pdb_residue != target:
                unmapped += 1
                row["pdb_position"] = None
                row["pdb_residue"] = pdb_residue
                row["uniprot_position"] = pos
                row["mapped"] = False
                continue
            row["pdb_position"] = found
            row["pdb_residue"] = pdb_residue
            row["uniprot_position"] = pos
            row["mapped"] = True
            offset_counts[found - pos] = offset_counts.get(found - pos, 0) + 1
            mapped_ok += 1
            name, x, y, z = residues[found]
            row["distance_ser70"] = math.dist((x, y, z), ser70_pt)
            row["distance_centroid"] = math.dist((x, y, z), tuple(centroid)) if centroid is not None else None
            row["dataset"] = ds
            all_rows.append(row)
        print(f"  mapped: {mapped_ok}/{len(rows)} (unmapped: {unmapped})")
        print(f"  offset distribution: {dict(sorted(offset_counts.items()))}")

        mappable = [r for r in rows if r["mapped"]]
        if mappable:
            xs = np.array([r["distance_ser70"] for r in mappable])
            ys = np.array([r["score"] for r in mappable])
            rho = spearmanr(xs, ys)
            rp = pearsonr(xs, ys)
            print(f"  n={len(mappable)}  Spearman rho={rho.statistic:+.4f} (p={rho.pvalue:.3e})  "
                  f"Pearson r={rp.statistic:+.4f} (p={rp.pvalue:.3e})")
            summary[ds] = {
                "n_mapped": len(mappable),
                "spearman_rho": float(rho.statistic),
                "spearman_p": float(rho.pvalue),
                "pearson_r": float(rp.statistic),
                "pearson_p": float(rp.pvalue),
            }

    out_csv = RESULTS / "stage2_full_mutations.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["dataset", "mutant", "csv_position", "uniprot_position", "pdb_position",
                    "pdb_residue", "distance_ser70", "distance_centroid",
                    "score", "bin", "mapped"])
        for r in all_rows:
            w.writerow([r["dataset"], r["mutant"], r["csv_position"], r["uniprot_position"],
                        r["pdb_position"], r["pdb_residue"],
                        f"{r['distance_ser70']:.4f}",
                        f"{r['distance_centroid']:.4f}" if r["distance_centroid"] is not None else "",
                        f"{r['score']:.6f}", r["bin"] if r["bin"] is not None else "", "True"])
        for ds, (path, rows) in datasets.items():
            for r in rows:
                if not r["mapped"]:
                    w.writerow([ds, r["mutant"], r["csv_position"], r["uniprot_position"],
                                r["pdb_position"] if r["pdb_position"] is not None else "",
                                r["pdb_residue"] if r["pdb_residue"] is not None else "",
                                "", "", f"{r['score']:.6f}", r["bin"] if r["bin"] is not None else "", "False"])
    print(f"\nsaved {out_csv} ({len(all_rows)} mapped rows)")

    # unmapped detail (must be 0)
    total_unmapped = sum(1 for ds, (p, rows) in datasets.items() for r in rows if not r["mapped"])
    print(f"\nTOTAL unmapped rows: {total_unmapped}")
    for ds, (path, rows) in datasets.items():
        for r in rows:
            if not r["mapped"]:
                print(f"  UNMAPPED {ds}: {r['mutant']} (pos {r['csv_position']}, wt {r['csv_wt']}, target {AA3.get(r['csv_wt'].upper())})")

    return summary

if __name__ == "__main__":
    main()
