import os
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
ION_SOLVENTS = {"SO4", "PO4", "CL", "NA", "MG", "ZN", "CA", "K", "GOL", "EDO", "PEG", "ACT", "DMS", "HOH"}
CATALYTIC_AMBLER = [70, 73, 130, 166, 234]
CLINICAL_VARIANTS = ["M182T", "E104K", "R164S", "G238S", "M69L", "E240K", "R244S"]

BASE = Path.cwd()
if not (BASE / "results" / "stage2_full_mutations.csv").exists():
    BASE = Path(os.environ["APPDATA"]) / "agent-scientist-desktop" / "data" / "workspace" / "strandone_tem1_audit"


def parse_1btl_ca(pdb_path: Path):
    residues = []
    seen = set()
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            atom = line[12:16].strip()
            alt = line[16]
            chain = line[21].strip()
            if atom != "CA" or chain != "A" or alt not in (" ", "A"):
                continue
            resnum = int(line[22:26].strip())
            if resnum in seen:
                continue
            seen.add(resnum)
            resname = line[17:20].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            residues.append((resnum, resname, np.array([x, y, z], dtype=float)))
    return residues


def compute_roc(y_true, y_score):
    y_true = np.asarray(y_true, dtype=int)
    y_score = np.asarray(y_score, dtype=float)
    valid = ~np.isnan(y_score)
    y_true, y_score = y_true[valid], y_score[valid]
    if len(np.unique(y_true)) < 2:
        return np.array([0.0, 1.0]), np.array([0.0, 1.0]), float("nan")
    order = np.argsort(-y_score, kind="mergesort")
    yt = y_true[order]
    ys = y_score[order]
    distinct = np.where(np.diff(ys))[0]
    thresh_idx = np.r_[distinct, yt.size - 1]
    tps = np.cumsum(yt)[thresh_idx]
    fps = (1 + thresh_idx) - tps
    tps = np.r_[0, tps]
    fps = np.r_[0, fps]
    tpr = tps / tps[-1]
    fpr = fps / fps[-1]
    auc = float(np.trapezoid(tpr, fpr)) if hasattr(np, "trapezoid") else float(np.trapz(tpr, fpr))
    return fpr, tpr, auc


def normalize_to_ambler(resnr: int, restype: str, ambler_to_resname: dict):
    for shift in (0, 1, 2, -1):
        cand = resnr + shift
        if ambler_to_resname.get(cand) == restype:
            return cand, shift
    if resnr in (84, 184):
        return resnr, 0
    return resnr, 0


def parse_plip_xmls(boltz_dir: Path, ambler_to_resname: dict):
    plip_records = {}
    mapping_log = []
    for xml_path in sorted(boltz_dir.glob("input_*/report.xml")):
        tree = ET.parse(xml_path)
        root = tree.getroot()
        pdb_id = (root.findtext("pdbid") or xml_path.parent.name).strip().upper()
        for site in root.findall("bindingsite"):
            if site.attrib.get("has_interactions", "").lower() != "true":
                continue
            ident = site.find("identifiers")
            hetid = (ident.findtext("hetid") or "").strip().upper()
            lig_pos = (ident.findtext("position") or "").strip()
            if hetid in ION_SOLVENTS:
                continue
            site_key = f"{pdb_id}_{hetid}_{lig_pos}"
            site_map = plip_records.setdefault(site_key, {})
            interactions = site.find("interactions")
            if interactions is None:
                continue
            for group in interactions:
                itype = group.tag.replace("_interactions", "").replace("_", "-")
                for item in group:
                    resnr_txt = item.findtext("resnr")
                    restype = (item.findtext("restype") or "").strip().upper()
                    reschain = (item.findtext("reschain") or "").strip().upper()
                    if not resnr_txt or reschain != "A":
                        continue
                    resnr = int(resnr_txt)
                    ambler_pos, shift = normalize_to_ambler(resnr, restype, ambler_to_resname)
                    site_map.setdefault(ambler_pos, set()).add(itype)
                    mapping_log.append((site_key, f"{restype}{resnr}", f"{ambler_to_resname.get(ambler_pos, restype)}{ambler_pos}", shift))
    return plip_records, sorted(set(mapping_log))


def load_optional_p2rank(boltz_dir: Path, residues: list, ambler_to_resname: dict):
    candidates = sorted(boltz_dir.glob("*residues*.csv"))
    if not candidates:
        return None, None
    p2_path = candidates[0]
    p2 = pd.read_csv(p2_path, skipinitialspace=True)
    p2.columns = [c.strip().lower() for c in p2.columns]
    pos_col = next((c for c in p2.columns if c in ("residue_label", "residue_number", "resnum")), None)
    name_col = next((c for c in p2.columns if "residue_name" in c or "resname" in c), None)
    prob_col = next((c for c in p2.columns if "prob" in c), None)
    score_col = next((c for c in p2.columns if c == "score" or "score" in c), None)
    pocket_col = next((c for c in p2.columns if "pocket" in c), None)
    if not pos_col:
        return None, None

    seq_to_ambler = {i + 1: residues[i][0] for i in range(len(residues))}
    raw_rows = []
    direct_hits, seq_hits = 0, 0
    for _, r in p2.iterrows():
        try:
            pos = int(str(r[pos_col]).strip())
        except ValueError:
            continue
        rname = str(r[name_col]).strip().upper() if name_col and pd.notna(r[name_col]) else ""
        if pos in ambler_to_resname and (not rname or ambler_to_resname[pos] == rname):
            direct_hits += 1
        if pos in seq_to_ambler and (not rname or ambler_to_resname.get(seq_to_ambler[pos]) == rname):
            seq_hits += 1
        prob_val = r[prob_col] if prob_col and pd.notna(r[prob_col]) else (r[score_col] if score_col else 0.0)
        prob = float(prob_val)
        pk_str = str(r[pocket_col]).strip() if pocket_col and pd.notna(r[pocket_col]) else "0"
        digits = "".join(ch for ch in pk_str if ch.isdigit())
        pocket = int(digits) if digits else 0
        raw_rows.append((pos, prob, pocket))

    use_seq = seq_hits > direct_hits
    p2_map = {}
    for pos, prob, pocket in raw_rows:
        ambler_pos = seq_to_ambler.get(pos, pos) if use_seq else pos
        p2_map[ambler_pos] = (prob, pocket)
    mode = "mmCIF->Ambler" if use_seq else "Ambler direct"
    return p2_map, f"{p2_path.name} ({mode})"


def main():
    pdb_file = BASE / "data" / "1BTL_clean.pdb"
    if not pdb_file.exists():
        pdb_file = BASE / "data" / "1BTL.pdb"
    residues = parse_1btl_ca(pdb_file)
    assert len(residues) == 263, f"Expected 263 CA residues in 1BTL, found {len(residues)}"

    coords = np.array([r[2] for r in residues])
    ambler_nums = [r[0] for r in residues]
    ambler_to_resname = {r[0]: r[1] for r in residues}
    ambler_to_xyz = {r[0]: r[2] for r in residues}
    uniprot_to_pdb = {24 + i: (residues[i][0], residues[i][1], residues[i][2]) for i in range(len(residues))}

    ser70_xyz = ambler_to_xyz[70]
    centroid_xyz = np.mean([ambler_to_xyz[p] for p in CATALYTIC_AMBLER], axis=0)
    dist_mat = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
    contact_density_map = {ambler_nums[i]: int(np.sum((dist_mat[i] > 0) & (dist_mat[i] <= 10.0))) for i in range(len(residues))}

    df = pd.read_csv(BASE / "results" / "stage2_full_mutations.csv")
    unmapped_before = int((~df["mapped"].astype(bool)).sum())

    pdb_positions, pdb_residues, dist_ser70, dist_cent, poly_flags, ambler_muts, contact_dens = [], [], [], [], [], [], []
    for _, row in df.iterrows():
        upos = int(row["uniprot_position"]) if pd.notna(row["uniprot_position"]) else int(row["csv_position"])
        mut = str(row["mutant"]).strip()
        wt_aa, mut_aa = mut[0], mut[-1]
        ambler_pos, res3, xyz = uniprot_to_pdb[upos]
        res1 = AA3_TO_1.get(res3, "X")
        pdb_positions.append(ambler_pos)
        pdb_residues.append(res3)
        dist_ser70.append(round(float(np.linalg.norm(xyz - ser70_xyz)), 4))
        dist_cent.append(round(float(np.linalg.norm(xyz - centroid_xyz)), 4))
        poly_flags.append(wt_aa != res1)
        ambler_muts.append(f"{wt_aa}{ambler_pos}{mut_aa}")
        contact_dens.append(contact_density_map[ambler_pos])

    df["pdb_position"] = pdb_positions
    df["pdb_residue"] = pdb_residues
    df["distance_ser70"] = dist_ser70
    df["distance_centroid"] = dist_cent
    df["mapped"] = True
    df["pdb_polymorphism"] = poly_flags
    df["ambler_mutant"] = ambler_muts
    df["contact_density_10A"] = contact_dens
    df.to_csv(BASE / "results" / "stage2_full_mutations.csv", index=False)

    boltz_dir = BASE / "results" / "boltzmann_outputs"
    plip_records, mapping_log = parse_plip_xmls(boltz_dir, ambler_to_resname)

    fqg_sites = {k: v for k, v in plip_records.items() if k.startswith("1FQG")}
    pzo_300 = {k: v for k, v in plip_records.items() if k.startswith("1PZO") and k.endswith("_300")}
    pzo_301 = {k: v for k, v in plip_records.items() if k.startswith("1PZO") and k.endswith("_301")}

    fqg_res = set().union(*[set(v.keys()) for v in fqg_sites.values()]) if fqg_sites else set()
    pzo300_res = set().union(*[set(v.keys()) for v in pzo_300.values()]) if pzo_300 else set()
    pzo301_res = set().union(*[set(v.keys()) for v in pzo_301.values()]) if pzo_301 else set()
    pzo_all_res = pzo300_res | pzo301_res

    df["plip_1fqg_contact"] = df["pdb_position"].isin(fqg_res)
    df["plip_1pzo_site300"] = df["pdb_position"].isin(pzo300_res)
    df["plip_1pzo_site301"] = df["pdb_position"].isin(pzo301_res)
    df["plip_1pzo_any"] = df["pdb_position"].isin(pzo_all_res)
    df["plip_any_contact"] = df["plip_1fqg_contact"] | df["plip_1pzo_any"]

    p2_map, p2_name = load_optional_p2rank(boltz_dir, residues, ambler_to_resname)
    if p2_map:
        df["p2rank_prob"] = df["pdb_position"].map(lambda p: p2_map.get(p, (0.0, 0))[0])
        df["p2rank_pocket"] = df["pdb_position"].map(lambda p: p2_map.get(p, (0.0, 0))[1])
        df["p2rank_pocket1"] = df["p2rank_pocket"] == 1

    master_path = BASE / "results" / "stage2_master_audit.csv"
    df.to_csv(master_path, index=False)

    print("=" * 78)
    print("STAGE 2 VERIFIED BENCHMARK SUMMARY (PROJECT STRANDONE - TEM-1 / 1BTL)")
    print("=" * 78)
    print(f"Total rows: {len(df)} | Unmapped before patch: {unmapped_before} | Mapped now: {int(df['mapped'].sum())}/{len(df)} (100.0%)")
    poly_sites = sorted(df.loc[df["pdb_polymorphism"], ["csv_position", "pdb_position", "pdb_residue"]].drop_duplicates().values.tolist())
    print(f"TEM-116 polymorphism rows flagged (pdb_polymorphism=True): {int(df['pdb_polymorphism'].sum())} rows at {poly_sites}")

    print("\n--- PLIP Verified Ambler Residue Mapping ---")
    for site_key, res_dict in plip_records.items():
        res_list = ", ".join(f"{ambler_to_resname.get(p, '?')}{p}" for p in sorted(res_dict))
        print(f"  {site_key} ({len(res_dict)} residues): {res_list}")
    shifted = [m for m in mapping_log if m[3] != 0]
    if shifted:
        print("  Numbering shifts normalized to 1BTL Ambler:")
        for s in shifted:
            print(f"    {s[0]}: PDB {s[1]} -> Ambler {s[2]} (shift {s[3]:+d})")
    if p2_name:
        p1_res = sorted(df.loc[df["p2rank_pocket1"], "pdb_position"].unique().tolist())
        print(f"  P2Rank/PrankWeb loaded: {p2_name} | Pocket 1 residues ({len(p1_res)}): {p1_res}")
    else:
        print("  P2Rank/PrankWeb: not loaded (structure.cif_residues.csv not found in boltzmann_outputs)")

    print("\n--- Full-Dataset Continuous Correlations (100% Mapped) ---")
    for ds_name, sub in df.groupby("dataset"):
        r_d, p_rd = stats.pearsonr(sub["distance_ser70"], sub["score"])
        rho_d, p_rhod = stats.spearmanr(sub["distance_ser70"], sub["score"])
        r_c, p_rc = stats.pearsonr(sub["contact_density_10A"], sub["score"])
        rho_c, p_rhoc = stats.spearmanr(sub["contact_density_10A"], sub["score"])
        print(f"  {ds_name} (n={len(sub)}):")
        print(f"    Distance to Ser70 CA   : Spearman rho = {rho_d:+.4f} (p={p_rhod:.2e}) | Pearson r = {r_d:+.4f} (p={p_rd:.2e})")
        print(f"    Buriedness (10A CA nb) : Spearman rho = {rho_c:+.4f} (p={p_rhoc:.2e}) | Pearson r = {r_c:+.4f} (p={p_rc:.2e})")

    print("\n--- Tool & Geometry Enrichment / ROC-AUC for Severe Loss-of-Function (score < -1.0) ---")
    roc_data = {}
    for ds_name, sub in df.groupby("dataset"):
        y_lof = (sub["score"] < -1.0).astype(int).values
        print(f"\n  Dataset: {ds_name} (Severe LoF score < -1.0: {int(y_lof.sum())}/{len(sub)} = {100*y_lof.mean():.1f}%)")

        flag_defs = [
            ("PLIP 1FQG (PenG active site)", sub["plip_1fqg_contact"].values),
            ("PLIP 1PZO Site 300 (active-adj)", sub["plip_1pzo_site300"].values),
            ("PLIP 1PZO Site 301 (cryptic)", sub["plip_1pzo_site301"].values),
            ("PLIP Any (1FQG + 1PZO)", sub["plip_any_contact"].values),
            ("High Buriedness (>=18 CA nb)", (sub["contact_density_10A"] >= 18).values),
        ]
        if p2_map:
            flag_defs.insert(0, ("P2Rank Pocket 1 (PrankWeb)", sub["p2rank_pocket1"].values))

        for label, mask in flag_defs:
            in_scores = sub.loc[mask, "score"]
            out_scores = sub.loc[~mask, "score"]
            if len(in_scores) == 0:
                continue
            _, pval = stats.mannwhitneyu(in_scores, out_scores, alternative="two-sided")
            lof_rate = 100.0 * (in_scores < -1.0).mean()
            print(f"    {label:32s} | n={len(in_scores):4d} | med_in={in_scores.median():+.3f} vs med_out={out_scores.median():+.3f} | LoF%={lof_rate:5.1f}% | MW p={pval:.2e}")

        z_dist = -stats.zscore(sub["distance_ser70"].values)
        z_bur = stats.zscore(sub["contact_density_10A"].values)
        predictors = [
            ("Combined (Buriedness + Ser70 prox)", z_dist + z_bur),
            ("3D Buriedness (10A CA neighbors)", sub["contact_density_10A"].values),
            ("Active-Site Proximity (-dist Ser70)", -sub["distance_ser70"].values),
            ("PLIP 1FQG Active-Site Contact", sub["plip_1fqg_contact"].astype(float).values),
            ("PLIP 1PZO Allosteric Contact", sub["plip_1pzo_any"].astype(float).values),
        ]
        if p2_map:
            predictors.insert(3, ("P2Rank Pocket Probability", sub["p2rank_prob"].values))

        roc_data[ds_name] = []
        print("    ROC-AUC (predicting severe LoF, score < -1.0):")
        for pname, pscore in predictors:
            fpr, tpr, auc = compute_roc(y_lof, pscore)
            roc_data[ds_name].append((pname, fpr, tpr, auc))
            print(f"      {pname:36s}: AUC = {auc:.4f}")

    print("\n--- 7-Variant Clinical Resistance Audit Table (Ambler Numbering) ---")
    header = f"{'Variant':8s} {'Jacq2013':>9s} {'Stiff2015':>10s} {'DistS70':>8s} {'Bur10A':>7s} {'PLIP_1FQG':>10s} {'PLIP_1PZO':>10s}"
    if p2_map:
        header += f" {'P2RankP':>8s}"
    print(header)
    print("-" * len(header))
    for var in CLINICAL_VARIANTS:
        sub_v = df[df["ambler_mutant"] == var]
        j_rows = sub_v[sub_v["dataset"].str.contains("Jacquier", case=False)]
        s_rows = sub_v[sub_v["dataset"].str.contains("Stiffler", case=False)]
        j_val = f"{j_rows['score'].iloc[0]:+.4f}" if len(j_rows) else "N/A"
        s_val = f"{s_rows['score'].iloc[0]:+.4f}" if len(s_rows) else "N/A"
        ref = s_rows.iloc[0] if len(s_rows) else j_rows.iloc[0]
        pzo_lbl = "Site300" if ref["plip_1pzo_site300"] else ("Site301" if ref["plip_1pzo_site301"] else "No")
        fqg_lbl = "Yes" if ref["plip_1fqg_contact"] else "No"
        line = f"{var:8s} {j_val:>9s} {s_val:>10s} {ref['distance_ser70']:7.2f}A {int(ref['contact_density_10A']):7d} {fqg_lbl:>10s} {pzo_lbl:>10s}"
        if p2_map:
            line += f" {ref['p2rank_prob']:8.3f}"
        print(line)

    stiff = df[df["dataset"].str.contains("Stiffler", case=False)].copy()
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.6), dpi=300)

    ax = axes[0]
    cat_specs = [
        ("PLIP 1FQG\n(PenG site)", stiff[stiff["plip_1fqg_contact"]]["score"].values, "#d62728"),
        ("PLIP 1PZO\n(Site 300)", stiff[stiff["plip_1pzo_site300"]]["score"].values, "#ff7f0e"),
        ("PLIP 1PZO\n(Cryptic 301)", stiff[stiff["plip_1pzo_site301"]]["score"].values, "#9467bd"),
        ("Buried Core\n(>=18 CA nb)", stiff[(stiff["contact_density_10A"] >= 18) & (~stiff["plip_any_contact"])]["score"].values, "#1f77b4"),
        ("Surface /\nUnflagged", stiff[(stiff["contact_density_10A"] < 18) & (~stiff["plip_any_contact"])]["score"].values, "#2ca02c"),
    ]
    if p2_map:
        cat_specs.insert(0, ("P2Rank\n(Pocket 1)", stiff[stiff["p2rank_pocket1"]]["score"].values, "#e377c2"))

    labels = [f"{c[0]}\n(n={len(c[1])})" for c in cat_specs]
    data_list = [c[1] for c in cat_specs]
    colors = [c[2] for c in cat_specs]

    try:
        bp = ax.boxplot(data_list, tick_labels=labels, patch_artist=True, showfliers=False, widths=0.55,
                        medianprops=dict(color="black", linewidth=2))
    except TypeError:
        bp = ax.boxplot(data_list, labels=labels, patch_artist=True, showfliers=False, widths=0.55,
                        medianprops=dict(color="black", linewidth=2))
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.65)
    ax.axhline(0.0, color="gray", linestyle="--", linewidth=1, alpha=0.8, label="WT neutral (0.0)")
    ax.axhline(-1.0, color="crimson", linestyle=":", linewidth=1.2, alpha=0.8, label="Severe LoF (-1.0)")
    ax.set_ylabel("Experimental Fitness Score (Stiffler 2015)", fontsize=10.5, fontweight="bold")
    ax.set_title("A. Mutation Tolerance by Structural Zone (n = 4,996)", fontsize=11.5, fontweight="bold")
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.legend(loc="lower right", fontsize=8.5, frameon=True)

    ax2 = axes[1]
    ds_key = next(k for k in roc_data if "Stiffler" in k)
    palette = ["#111111", "#1f77b4", "#ff7f0e", "#e377c2", "#d62728", "#9467bd"]
    for idx, (pname, fpr, tpr, auc) in enumerate(roc_data[ds_key]):
        ls = "--" if "PLIP" in pname else "-"
        lw = 2.4 if idx == 0 else 1.8
        ax2.plot(fpr, tpr, label=f"{pname} (AUC={auc:.3f})", color=palette[idx % len(palette)], linestyle=ls, linewidth=lw)
    ax2.plot([0, 1], [0, 1], color="gray", linestyle=":", linewidth=1, label="Random (AUC=0.500)")
    ax2.set_xlabel("False Positive Rate", fontsize=10.5, fontweight="bold")
    ax2.set_ylabel("True Positive Rate", fontsize=10.5, fontweight="bold")
    ax2.set_title("B. ROC: Predicting Severe LoF (Stiffler score < -1.0)", fontsize=11.5, fontweight="bold")
    ax2.grid(True, linestyle="--", alpha=0.35)
    ax2.legend(loc="lower right", fontsize=8.2, frameon=True)

    plt.tight_layout()
    plot_path = BASE / "results" / "stage2_tool_benchmark.png"
    plt.savefig(plot_path, dpi=300)
    plt.close()

    print("\nSaved files:")
    print(f"  - {BASE / 'results' / 'stage2_full_mutations.csv'}")
    print(f"  - {master_path}")
    print(f"  - {plot_path}")


if __name__ == "__main__":
    main()
