"""Pillar 3: Direct 3D 160-Point Shrake-Rupley SASA & Multi-Chain G-alpha-s / Partner Coordinate Ablation.

Analyzes a curated 10-structure 2020-2026 Class B1 metabolic GPCR cryo-EM panel from RCSB PDB:
- 9XN2 (Sep 30, 2026; 2.61 A): GLP-1R(L244I/L360F) [GLP1R_2M] + 361-aa GaiN/Gai-AHD-Gas chimera + SIM1 (A1E0Y)
- 9XN3 (Sep 30, 2026; 2.74 A): GIPR + 361-aa GaiN/Gai-AHD-Gas chimera + SIM1 (A1E0Y)
- 9XN4 (Sep 30, 2026; 2.53 A): GCGR + 394-aa DNGs + SIM1 (A1E0Y)
  [PMID 42736455: SIM1 is a PCO371-derived intracellular GCGR/GIPR Gs-preferential agonist;
   9XN2 carries engineered L244I/L360F restoring SIM1 responsiveness as a pan-incretin comparator]
- 9NTU (Sep 30, 2026; 2.10 A): GLP-1R-DNGs + GLP-1(9-36) + covalent BETP (A1B06)
- 9NT9 (Sep 30, 2026; 2.20 A): GLP-1R-DNGs + covalent cpd2 (A1B00)
- 9NSI (Sep 30, 2026; 2.20 A): GLP-1R-DNGs + GLP-1(9-36) + cpd19 (A1B0V)
- 6XOX (Nov 18, 2020; 3.10 A): GLP-1R + 373-aa DNGs + extracellular orthosteric orforglipron (V6G)
- 7E14 (Jul 07, 2021; 2.90 A): GLP-1R + 246-aa mini-Gs + orforglipron (V6G) + covalent cpd2 (HNO) dual-site
- 6X1A (Sep 09, 2020; 2.50 A): GLP-1R-DNGs + extracellular orthosteric danuglipron (UK4)
- 9ZJG (Nov 25, 2026; 3.60 A): GIPR-BREL + GIP-analogue antagonist peptide (inactive comparator)

Outputs (tracked CSVs):
- incretin_pdb_sasa_summary.csv
- incretin_pdb_atom_sasa.csv
- incretin_pdb_pocket_contacts.csv
- incretin_pdb_variants_distance.csv
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, Superimposer, calc_dihedral
from Bio.PDB.Polypeptide import protein_letters_3to1
from Bio.PDB.vectors import Vector

BASE_DIR = Path(__file__).resolve().parent
PDB_DIR = BASE_DIR / ".cache" / "pdb"
PDB_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "FrontierMetabolicResearch/1.0 (academic)"})

VDW_RADII: dict[str, float] = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98,
    "B": 1.92, "SE": 1.90,
}

# Authoritative GPCRdb Class B1 Wootten numbering lookup tables anchored to GLP-1R (P43220),
# GIPR (P48546), and GCGR (P47871) via GPCRdb API (/services/residues/extended/):
# Anchors: S1.50b = 155/148/152, H2.50b = 180/173/177, E3.50b = 247/237/245,
# W4.50b = 274/264/272, N5.50b = 320/310/318, G6.50b = 361/351/359,
# G7.50b = 395/385/393, H8 8.50b = 409/399/407 (so N406/N396/N404 = 8.47b; GLP1R T149 = 1.44b, G168 = 1.63b).
WOOTTEN_OFFSETS: dict[str, list[tuple[int, int, int, int]]] = {
    # (tm_num, res_start, res_end, anchor_50b_resnum)
    "GLP1R": [(1, 138, 169, 155), (2, 174, 206, 180), (3, 224, 257, 247), (4, 261, 292, 274), (5, 302, 339, 320), (6, 341, 371, 361), (7, 377, 405, 395), (8, 406, 431, 409)],
    "GIPR":  [(1, 124, 162, 148), (2, 167, 194, 173), (3, 211, 247, 237), (4, 255, 282, 264), (5, 293, 328, 310), (6, 331, 360, 351), (7, 367, 395, 385), (8, 396, 421, 399)],
    "GCGR":  [(1, 131, 166, 152), (2, 171, 203, 177), (3, 220, 255, 245), (4, 262, 290, 272), (5, 304, 335, 318), (6, 342, 370, 359), (7, 375, 403, 393), (8, 404, 429, 407)],
}


def wootten_label(receptor: str, resnum: int) -> str:
    for tm, s, e, anchor in WOOTTEN_OFFSETS.get(receptor, []):
        if s <= resnum <= e:
            pos = 50 + (resnum - anchor)
            return f"{tm}.{pos}b"
    if receptor == "GLP1R" and resnum < 138:
        return "ECD"
    if receptor == "GIPR" and resnum < 124:
        return "ECD"
    if receptor == "GCGR" and resnum < 131:
        return "ECD"
    if receptor == "GLP1R" and 296 <= resnum <= 299:
        return f"45.{50 + (resnum - 296)}b"
    if receptor == "GIPR" and 283 <= resnum <= 292:
        return "ECL2"
    return "Loop"


def fibonacci_sphere(n_points: int = 160) -> np.ndarray:
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    pts = np.zeros((n_points, 3), dtype=float)
    for i in range(n_points):
        y = 1.0 - (i / float(n_points - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        theta = golden_angle * i
        pts[i] = (math.cos(theta) * r, y, math.sin(theta) * r)
    return pts


UNIT_SPHERE_160 = fibonacci_sphere(160)


def compute_sasa_vectorized(
    target_indices: list[int],
    coords: np.ndarray,
    elements: list[str],
    probe_radius: float = 1.40,
) -> dict[int, float]:
    """Exact 160-point Fibonacci-sphere Shrake-Rupley SASA (A^2, 1.40 A probe, heavy atoms only)."""
    radii = np.array([VDW_RADII.get(el.strip().upper(), 1.70) + probe_radius for el in elements], dtype=float)
    n_pts = float(len(UNIT_SPHERE_160))
    out: dict[int, float] = {}
    for idx in target_indices:
        c0 = coords[idx]
        r0 = radii[idx]
        diff = coords - c0
        dist2 = np.einsum("ij,ij->i", diff, diff)
        max_d = r0 + radii
        nbr_mask = (dist2 < max_d * max_d)
        nbr_mask[idx] = False
        if not np.any(nbr_mask):
            out[idx] = round(4.0 * math.pi * r0 * r0, 3)
            continue
        nbr_c = coords[nbr_mask]
        nbr_r2 = radii[nbr_mask] ** 2
        test_pts = c0 + r0 * UNIT_SPHERE_160  # (160, 3)
        # Pairwise squared distances (160, n_nbr)
        d = test_pts[:, None, :] - nbr_c[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", d, d)
        buried = np.any(d2 < nbr_r2[None, :], axis=1)
        exposed = int(np.sum(~buried))
        out[idx] = round(4.0 * math.pi * r0 * r0 * (exposed / n_pts), 3)
    return out


def download_pdb(pdb_id: str) -> Path:
    dest = PDB_DIR / f"{pdb_id}.cif"
    if dest.exists() and dest.stat().st_size > 10_000:
        return dest
    r = SESSION.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=60)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def extract_heavy_atoms(
    model: Any,
    chain_ids: set[str],
    include_ligand: tuple[str, str, int] | None = None,
) -> tuple[np.ndarray, list[str], list[int], list[str]]:
    """Collect standard polymer heavy atoms for specified chains + optional target ligand residue.

    Explicitly excludes waters (HOH), lipids, detergents, and buffer ions.
    Returns (coords, elements, ligand_indices, ligand_atom_names).
    """
    coords_list: list[np.ndarray] = []
    elems: list[str] = []
    lig_indices: list[int] = []
    lig_names: list[str] = []

    for ch in model:
        if ch.id not in chain_ids:
            continue
        for res in ch:
            if res.id[0] != " ":
                continue
            for atom in res.get_atoms():
                el = (atom.element or atom.get_name()[0]).strip().upper()
                if el == "H":
                    continue
                coords_list.append(atom.coord.astype(float))
                elems.append(el)

    if include_ligand is not None:
        l_chain, l_resname, l_resseq = include_ligand
        lig_res = None
        for ch in model:
            if ch.id == l_chain:
                for res in ch:
                    if res.resname.strip() == l_resname and res.id[1] == l_resseq:
                        lig_res = res
                        break
        assert lig_res is not None, f"Ligand {include_ligand} not found"
        for atom in lig_res.get_atoms():
            el = (atom.element or atom.get_name()[0]).strip().upper()
            if el == "H":
                continue
            lig_indices.append(len(coords_list))
            lig_names.append(atom.get_name().strip())
            coords_list.append(atom.coord.astype(float))
            elems.append(el)

    return np.asarray(coords_list, dtype=float), elems, lig_indices, lig_names


def compute_tm_rmsd(model_ref: Any, rec_ref: str, ch_ref: str, model_mob: Any, rec_mob: str, ch_mob: str) -> float:
    """Superimpose shared conserved TM C-alpha anchors (Wootten 2.46b-2.56b, 3.40b-3.52b, 6.42b-6.52b, 7.48b-7.60b)."""
    # Build Wootten -> CA atom maps
    def get_wmap(model: Any, rec: str, cid: str) -> dict[str, Any]:
        m = {}
        for res in model[cid]:
            if res.id[0] != " " or "CA" not in res:
                continue
            w = wootten_label(rec, res.id[1])
            if w.endswith("b") and not w.startswith("8."):
                m[w] = res["CA"]
        return m

    w1 = get_wmap(model_ref, rec_ref, ch_ref)
    w2 = get_wmap(model_mob, rec_mob, ch_mob)
    shared = sorted(set(w1.keys()) & set(w2.keys()))
    if len(shared) < 50:
        return np.nan
    sup = Superimposer()
    sup.set_atoms([w1[k] for k in shared], [w2[k] for k in shared])
    return round(float(sup.rms), 3)


def compute_tm_rmsd_seq_aligned(model_ref: Any, ch_ref: str, model_mob: Any, ch_mob: str) -> float:
    """Superimpose sequence-aligned C-alpha atoms across TM bundle (robust to BREL fusion insertions)."""
    def get_ca(model: Any, cid: str) -> tuple[list[Any], str]:
        res = [r for r in model[cid] if r.id[0] == " " and "CA" in r]
        seq = "".join(protein_letters_3to1.get(r.resname, "X") for r in res)
        return res, seq

    r1, s1 = get_ca(model_ref, ch_ref)
    r2, s2 = get_ca(model_mob, ch_mob)
    aln = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-6, extend_gap_score=-0.5).align(s1, s2)[0]
    a1_list, a2_list = [], []
    for (p1, q1), (p2, q2) in zip(aln.aligned[0], aln.aligned[1]):
        for i in range(q1 - p1):
            a1_list.append(r1[p1 + i]["CA"])
            a2_list.append(r2[p2 + i]["CA"])
    if len(a1_list) < 50:
        return np.nan
    sup = Superimposer()
    sup.set_atoms(a1_list, a2_list)
    return round(float(sup.rms), 3)


def compute_tm6_activation_shift_gipr(model_act: Any, model_inact: Any) -> dict[str, float]:
    """Quantify TM6 outward activation displacement between active SIM1-bound GIPR (9XN3) and inactive GIPR-BREL (9ZJG).

    Uses sequence alignment to map 9XN3 chain R residues onto 9ZJG chain A (accounting for the 205-aa ICL3 BREL fusion),
    superimposes rigid TM1-TM4+TM7 core C-alpha atoms, and measures exact intracellular TM6 outward displacement (A)
    plus intracellular R169(2.46b)-L344(6.43b) cavity expansion (A).
    """
    r_act = [r for r in model_act["R"] if r.id[0] == " " and "CA" in r]
    r_in = [r for r in model_inact["A"] if r.id[0] == " " and "CA" in r]
    s_act = "".join(protein_letters_3to1.get(r.resname, "X") for r in r_act)
    s_in = "".join(protein_letters_3to1.get(r.resname, "X") for r in r_in)
    aln = PairwiseAligner(mode="local", match_score=2, mismatch_score=-2, open_gap_score=-6, extend_gap_score=-0.5).align(s_act, s_in)[0]

    # Map canonical 9XN3 GIPR residue number -> (CA_active, CA_inactive)
    matched: dict[int, tuple[Any, Any]] = {}
    for (a1, b1), (a2, b2) in zip(aln.aligned[0], aln.aligned[1]):
        for i in range(b1 - a1):
            ra, ri = r_act[a1 + i], r_in[a2 + i]
            if ra.resname == ri.resname:
                matched[ra.id[1]] = (ra["CA"], ri["CA"])

    # Rigid core: TM1 (132-156), TM2 (168-194), TM3 (218-244), TM4 (258-280), TM7 (372-398)
    core_res = [r for r in sorted(matched) if any(s <= r <= e for s, e in [(132, 156), (168, 194), (218, 244), (258, 280), (372, 398)])]
    sup = Superimposer()
    sup.set_atoms([matched[r][0] for r in core_res], [matched[r][1] for r in core_res])
    core_rmsd = float(sup.rms)

    rot, tran = sup.rotran
    def xform(coord: np.ndarray) -> np.ndarray:
        return np.dot(coord, rot) + tran

    shifts = {}
    for r in [337, 340, 344, 348]:  # 6.36b (L337), 6.39b (A340), 6.43b (L344), 6.47b (P348)
        if r in matched:
            p_act = matched[r][0].coord
            p_in = xform(matched[r][1].coord)
            shifts[r] = round(float(np.linalg.norm(p_act - p_in)), 2)

    d_act = round(float(np.linalg.norm(matched[169][0].coord - matched[344][0].coord)), 2)
    d_in = round(float(np.linalg.norm(matched[169][1].coord - matched[344][1].coord)), 2)
    return {
        "n_rigid_core_ca_pairs": len(core_res),
        "n_aligned_tm_pairs": len(matched),
        "core_rmsd_A": round(core_rmsd, 3),
        "tm6_L337_6_36b_shift_A": shifts.get(337, np.nan),
        "tm6_A340_6_39b_shift_A": shifts.get(340, np.nan),
        "tm6_L344_6_43b_shift_A": shifts.get(344, np.nan),
        "tm6_P348_6_47b_shift_A": shifts.get(348, np.nan),
        "cavity_R169_L344_active_A": d_act,
        "cavity_R169_L344_inactive_A": d_in,
        "cavity_expansion_A": round(d_act - d_in, 2),
    }


def run_structural_unit_tests() -> None:
    """Verify exact GPCRdb Class B1 Wootten numbering for key pocket, H8, and variant positions."""
    assert wootten_label("GLP1R", 149) == "1.44b", f"Expected 1.44b, got {wootten_label('GLP1R', 149)}"
    assert wootten_label("GLP1R", 168) == "1.63b", f"Expected 1.63b, got {wootten_label('GLP1R', 168)}"
    assert wootten_label("GLP1R", 406) == "8.47b", f"Expected 8.47b, got {wootten_label('GLP1R', 406)}"
    assert wootten_label("GLP1R", 421) == "8.62b", f"Expected 8.62b, got {wootten_label('GLP1R', 421)}"
    assert wootten_label("GIPR", 396) == "8.47b", f"Expected 8.47b, got {wootten_label('GIPR', 396)}"
    assert wootten_label("GIPR", 288) == "ECL2", f"Expected ECL2, got {wootten_label('GIPR', 288)}"
    assert wootten_label("GCGR", 404) == "8.47b", f"Expected 8.47b, got {wootten_label('GCGR', 404)}"
    assert wootten_label("GLP1R", 347) == "6.36b"
    assert wootten_label("GLP1R", 296) == "45.50b", f"Expected 45.50b, got {wootten_label('GLP1R', 296)}"
    assert wootten_label("GLP1R", 298) == "45.52b", f"Expected 45.52b, got {wootten_label('GLP1R', 298)}"
    assert wootten_label("GIPR", 354) == "6.53b"
    print("[PASS] All GPCRdb Class B1 Wootten & H8 numbering unit tests passed.")


def main() -> None:
    print("=== PILLAR 3: 10-STRUCTURE CLASS B1 GPCR 160-PT SASA & G-ALPHA-S ABLATION ===")
    run_structural_unit_tests()
    parser = MMCIFParser(QUIET=True)

    # Curated representative 2020-2026 Class B1 metabolic GPCR structural panel
    entries: list[dict[str, Any]] = [
        {"pdb": "9XN2", "release": "2026-09-30", "res_A": 2.61, "receptor": "GLP1R", "rec_construct": "GLP-1R(L244I/L360F) [GLP1R_2M]", "gas_construct": "361-aa GaiN/Gai-AHD-Gas chimera", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "A1E0Y", "lig_seq": 501, "lig_name": "SIM1", "site": "Intracellular_TM2-3-6-7-H8_Gas_Glue", "covalent": False},
        {"pdb": "9XN3", "release": "2026-09-30", "res_A": 2.74, "receptor": "GIPR",  "rec_construct": "GIPR (WT)", "gas_construct": "361-aa GaiN/Gai-AHD-Gas chimera", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "A1E0Y", "lig_seq": 601, "lig_name": "SIM1", "site": "Intracellular_TM2-3-6-7-H8_Gas_Glue", "covalent": False},
        {"pdb": "9XN4", "release": "2026-09-30", "res_A": 2.53, "receptor": "GCGR",  "rec_construct": "GCGR (WT)", "gas_construct": "394-aa DNGs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "A1E0Y", "lig_seq": 501, "lig_name": "SIM1", "site": "Intracellular_TM2-3-6-7-H8_Gas_Glue", "covalent": False},
        {"pdb": "9NTU", "release": "2026-09-30", "res_A": 2.10, "receptor": "GLP1R", "rec_construct": "GLP-1R (WT)", "gas_construct": "394-aa DNGs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "A1B06", "lig_seq": 501, "lig_name": "BETP_adduct", "site": "Intracellular_TM6_C347_Covalent", "covalent": True},
        {"pdb": "9NT9", "release": "2026-09-30", "res_A": 2.20, "receptor": "GLP1R", "rec_construct": "GLP-1R (WT)", "gas_construct": "394-aa DNGs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "A1B00", "lig_seq": 501, "lig_name": "cpd2_adduct", "site": "Intracellular_TM6_C347_Covalent", "covalent": True},
        {"pdb": "9NSI", "release": "2026-09-30", "res_A": 2.20, "receptor": "GLP1R", "rec_construct": "GLP-1R (WT)", "gas_construct": "394-aa DNGs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "A1B0V", "lig_seq": 501, "lig_name": "cpd19", "site": "Extracellular_TM1-2_Peptide_PAM", "covalent": False},
        {"pdb": "6XOX", "release": "2020-11-18", "res_A": 3.10, "receptor": "GLP1R", "rec_construct": "GLP-1R (WT)", "gas_construct": "373-aa DNGs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "V6G",   "lig_seq": 501, "lig_name": "Orforglipron", "site": "Extracellular_Orthosteric", "covalent": False},
        {"pdb": "7E14", "release": "2021-07-07", "res_A": 2.90, "receptor": "GLP1R", "rec_construct": "GLP-1R (WT)", "gas_construct": "246-aa mini-Gs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "V6G",   "lig_seq": 501, "lig_name": "Orforglipron_(dual_with_HNO)", "site": "Extracellular_Orthosteric", "covalent": False},
        {"pdb": "7E14", "release": "2021-07-07", "res_A": 2.90, "receptor": "GLP1R", "rec_construct": "GLP-1R (WT)", "gas_construct": "246-aa mini-Gs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "HNO",   "lig_seq": 507, "lig_name": "cpd2_adduct_(dual_with_V6G)", "site": "Intracellular_TM6_C347_Covalent", "covalent": True},
        {"pdb": "6X1A", "release": "2020-09-09", "res_A": 2.50, "receptor": "GLP1R", "rec_construct": "GLP-1R (WT)", "gas_construct": "394-aa DNGs", "rec_ch": "R", "gas_ch": "A", "lig_ch": "R", "lig_ccd": "UK4",   "lig_seq": 501, "lig_name": "Danuglipron", "site": "Extracellular_Orthosteric", "covalent": False},
    ]

    # Parse all unique mmCIF models once
    unique_pdbs = sorted({e["pdb"] for e in entries} | {"9ZJG"})
    models: dict[str, Any] = {}
    for pid in unique_pdbs:
        path = download_pdb(pid)
        models[pid] = next(parser.get_structure(pid, str(path)).get_models())

    # Active vs Inactive GIPR comparison (9XN3 vs 9ZJG)
    gipr_shift = compute_tm6_activation_shift_gipr(models["9XN3"], models["9ZJG"])
    print("GIPR Active (9XN3+SIM1) vs Inactive Antagonist (9ZJG) TM6 shift:", gipr_shift)

    summary_rows: list[dict[str, Any]] = []
    atom_rows: list[dict[str, Any]] = []
    contact_rows: list[dict[str, Any]] = []
    wootten_sets: dict[str, set[str]] = {}

    for e in entries:
        pid = e["pdb"]
        model = models[pid]
        all_chains = {ch.id for ch in model}
        rec_ch = e["rec_ch"]
        gas_ch = e["gas_ch"]
        lig_spec = (e["lig_ch"], e["lig_ccd"], e["lig_seq"])
        entry_key = f"{pid}_{e['lig_ccd']}"

        # 1. Free ligand SASA (no protein chains)
        c_free, el_free, idx_free, names_free = extract_heavy_atoms(model, set(), lig_spec)
        s_free = compute_sasa_vectorized(idx_free, c_free, el_free)

        # 2. Receptor-only SASA (chain R + ligand)
        c_rec, el_rec, idx_rec, _ = extract_heavy_atoms(model, {rec_ch}, lig_spec)
        s_rec = compute_sasa_vectorized(idx_rec, c_rec, el_rec)

        # 3. Receptor + G-alpha-s SASA (chains R + A + ligand)
        c_rg, el_rg, idx_rg, _ = extract_heavy_atoms(model, {rec_ch, gas_ch}, lig_spec)
        s_rg = compute_sasa_vectorized(idx_rg, c_rg, el_rg)

        # 4. Full multi-chain complex SASA (all polymer chains + ligand)
        c_full, el_full, idx_full, _ = extract_heavy_atoms(model, all_chains, lig_spec)
        s_full = compute_sasa_vectorized(idx_full, c_full, el_full)

        tot_free = round(sum(s_free.values()), 2)
        tot_rec = round(sum(s_rec.values()), 2)
        tot_rg = round(sum(s_rg.values()), 2)
        tot_full = round(sum(s_full.values()), 2)

        rec_burial = round(tot_free - tot_rec, 2)
        gas_delta = round(tot_rec - tot_rg, 2)
        other_delta = round(tot_rg - tot_full, 2)
        burial_pct = round((tot_free - tot_full) / tot_free * 100.0, 2) if tot_free > 0 else 0.0
        gas_share_pct = round(gas_delta / (tot_free - tot_full) * 100.0, 2) if (tot_free - tot_full) > 0 else 0.0

        # Atom-level SASA & exit ranking
        per_atom = []
        for k, aname in enumerate(names_free):
            a_free = s_free[idx_free[k]]
            a_rec = s_rec[idx_rec[k]]
            a_rg = s_rg[idx_rg[k]]
            a_full = s_full[idx_full[k]]
            per_atom.append({
                "pdb_id": pid,
                "receptor": e["receptor"],
                "ligand_ccd": e["lig_ccd"],
                "ligand_name": e["lig_name"],
                "atom_id": aname,
                "element": el_free[idx_free[k]],
                "free_sasa_A2": round(a_free, 3),
                "receptor_only_sasa_A2": round(a_rec, 3),
                "receptor_plus_gas_sasa_A2": round(a_rg, 3),
                "full_complex_sasa_A2": round(a_full, 3),
                "gas_ablation_delta_A2": round(a_rec - a_rg, 3),
                "other_partner_delta_A2": round(a_rg - a_full, 3),
            })
        per_atom.sort(key=lambda x: (-x["full_complex_sasa_A2"], x["atom_id"]))
        for rk, rec in enumerate(per_atom, 1):
            rec["exit_rank"] = rk
        atom_rows.extend(per_atom)

        top3_exits = "; ".join(f"{r['atom_id']}({r['full_complex_sasa_A2']:.1f}A2)" for r in per_atom[:3])

        # Residue contacts <= 4.0 A across receptor, G-alpha-s, and other chains (e.g. peptide P)
        lig_coords = c_free[idx_free]
        w_contacts: set[str] = set()
        n_rec_c, n_gas_c, n_oth_c = 0, 0, 0
        for ch in model:
            for res in ch:
                if res.id[0] != " ":
                    continue
                patoms = [a for a in res.get_atoms() if (a.element or a.get_name()[0]).strip().upper() != "H"]
                if not patoms:
                    continue
                pcoords = np.array([a.coord for a in patoms], dtype=float)
                dmat = np.linalg.norm(lig_coords[:, None, :] - pcoords[None, :, :], axis=2)
                min_d = float(dmat.min())
                if min_d <= 4.0:
                    li, pi = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
                    chain_role = "Receptor" if ch.id == rec_ch else ("G_alpha_s" if ch.id == gas_ch else f"Partner_{ch.id}")
                    wlbl = wootten_label(e["receptor"], res.id[1]) if ch.id == rec_ch else ("Gas_a5" if ch.id == gas_ch else f"Chain_{ch.id}")
                    if ch.id == rec_ch:
                        n_rec_c += 1
                        if wlbl.endswith("b"):
                            w_contacts.add(wlbl)
                    elif ch.id == gas_ch:
                        n_gas_c += 1
                    else:
                        n_oth_c += 1
                    contact_rows.append({
                        "pdb_id": pid,
                        "receptor": e["receptor"],
                        "ligand_ccd": e["lig_ccd"],
                        "ligand_name": e["lig_name"],
                        "site": e["site"],
                        "chain_id": ch.id,
                        "chain_role": chain_role,
                        "resname": res.resname.strip(),
                        "resnum": int(res.id[1]),
                        "wootten_or_motif": wlbl,
                        "min_heavy_dist_A": round(min_d, 3),
                        "closest_lig_atom": names_free[int(li)],
                        "closest_prot_atom": patoms[int(pi)].get_name().strip(),
                    })

        wootten_sets[entry_key] = w_contacts
        tm_rmsd_vs_9xn2 = 0.0 if pid == "9XN2" else compute_tm_rmsd(models["9XN2"], "GLP1R", "R", model, e["receptor"], rec_ch)

        summary_rows.append({
            "pdb_id": pid,
            "release_date": e["release"],
            "resolution_A": e["res_A"],
            "receptor": e["receptor"],
            "receptor_construct": e["rec_construct"],
            "gas_construct": e["gas_construct"],
            "ligand_ccd": e["lig_ccd"],
            "ligand_name": e["lig_name"],
            "binding_site": e["site"],
            "covalent_c347_adduct": e["covalent"],
            "n_lig_heavy_atoms": len(names_free),
            "free_sasa_A2": tot_free,
            "receptor_only_sasa_A2": tot_rec,
            "receptor_plus_gas_sasa_A2": tot_rg,
            "full_complex_sasa_A2": tot_full,
            "total_burial_pct": burial_pct,
            "receptor_burial_A2": rec_burial,
            "gas_ablation_delta_sasa_A2": gas_delta,
            "gas_share_of_burial_pct": gas_share_pct,
            "other_partner_delta_sasa_A2": other_delta,
            "n_receptor_contacts_4A": n_rec_c,
            "n_gas_contacts_4A": n_gas_c,
            "n_other_chain_contacts_4A": n_oth_c,
            "tm_ca_rmsd_vs_9XN2_A": tm_rmsd_vs_9xn2,
            "top3_exposed_exit_atoms": top3_exits,
            "tm6_rigid_core_n_pairs": np.nan,
            "tm6_aligned_seq_n_pairs": np.nan,
            "tm6_rigid_core_rmsd_A": np.nan,
            "tm6_L337_6_36b_shift_A": np.nan,
            "tm6_L344_6_43b_shift_A": np.nan,
            "cavity_R169_L344_inactive_A": np.nan,
            "cavity_R169_L344_active_A": np.nan,
            "cavity_expansion_A": np.nan,
        })

    # Add 9ZJG inactive GIPR comparator row to summary table (NaN for unmeasured ligand/G-alpha-s fields;
    # dedicated numeric columns for 9XN3 vs 9ZJG TM6 activation shifts)
    summary_rows.append({
        "pdb_id": "9ZJG",
        "release_date": "2026-11-25",
        "resolution_A": 3.60,
        "receptor": "GIPR",
        "receptor_construct": "GIPR-BREL (ICL3 fusion, inactive)",
        "gas_construct": "None (antagonist-bound inactive)",
        "ligand_ccd": "NONE_PEPTIDE_ANTAG",
        "ligand_name": "GIP-analogue_antagonist_(BREL_inactive)",
        "binding_site": "Inactive_TM6_Closed_Comparator",
        "covalent_c347_adduct": False,
        "n_lig_heavy_atoms": np.nan,
        "free_sasa_A2": np.nan,
        "receptor_only_sasa_A2": np.nan,
        "receptor_plus_gas_sasa_A2": np.nan,
        "full_complex_sasa_A2": np.nan,
        "total_burial_pct": np.nan,
        "receptor_burial_A2": np.nan,
        "gas_ablation_delta_sasa_A2": np.nan,
        "gas_share_of_burial_pct": np.nan,
        "other_partner_delta_sasa_A2": np.nan,
        "n_receptor_contacts_4A": np.nan,
        "n_gas_contacts_4A": np.nan,
        "n_other_chain_contacts_4A": np.nan,
        "tm_ca_rmsd_vs_9XN2_A": compute_tm_rmsd_seq_aligned(models["9XN2"], "R", models["9ZJG"], "A"),
        "top3_exposed_exit_atoms": np.nan,
        "tm6_rigid_core_n_pairs": gipr_shift["n_rigid_core_ca_pairs"],
        "tm6_aligned_seq_n_pairs": gipr_shift["n_aligned_tm_pairs"],
        "tm6_rigid_core_rmsd_A": gipr_shift["core_rmsd_A"],
        "tm6_L337_6_36b_shift_A": gipr_shift["tm6_L337_6_36b_shift_A"],
        "tm6_L344_6_43b_shift_A": gipr_shift["tm6_L344_6_43b_shift_A"],
        "cavity_R169_L344_inactive_A": gipr_shift["cavity_R169_L344_inactive_A"],
        "cavity_R169_L344_active_A": gipr_shift["cavity_R169_L344_active_A"],
        "cavity_expansion_A": gipr_shift["cavity_expansion_A"],
    })

    # Compute cross-receptor Wootten pocket Jaccard overlaps against 9XN2_A1E0Y
    ref_set = wootten_sets["9XN2_A1E0Y"]
    for row in summary_rows:
        k = f"{row['pdb_id']}_{row['ligand_ccd']}"
        s = wootten_sets.get(k, set())
        if s and ref_set:
            jacc = len(ref_set & s) / len(ref_set | s)
            row["wootten_jaccard_vs_9XN2_SIM1"] = round(jacc, 3)
        else:
            row["wootten_jaccard_vs_9XN2_SIM1"] = np.nan

    sum_df = pd.DataFrame(summary_rows)
    # Assert 9ZJG missing-value integrity & rigid-core pair count
    zrow = sum_df[sum_df["pdb_id"] == "9ZJG"].iloc[0]
    assert pd.isna(zrow["gas_ablation_delta_sasa_A2"]) and pd.isna(zrow["n_lig_heavy_atoms"]) and pd.isna(zrow["top3_exposed_exit_atoms"])
    assert int(zrow["tm6_rigid_core_n_pairs"]) == 129
    sum_df.to_csv(BASE_DIR / "incretin_pdb_sasa_summary.csv", index=False)
    atom_df = pd.DataFrame(atom_rows)
    atom_df.to_csv(BASE_DIR / "incretin_pdb_atom_sasa.csv", index=False)
    cont_df = pd.DataFrame(contact_rows)
    cont_df.to_csv(BASE_DIR / "incretin_pdb_pocket_contacts.csv", index=False)

    # Print exact SIM1 succinimide carbonyl distances (O32/O36 -> R2.46b/H2.50b/N8.47b/Gas Tyr.O) and N-aryl dihedrals
    print("\n=== SIM1 SUCCINIMIDE GEOMETRY & N-ARYL DIHEDRALS ===")
    for pid, lseq, tyr_rn, n8_rn, r2_rn, h2_rn in [
        ("9XN2", 501, 358, 406, 176, 180),
        ("9XN3", 601, 358, 396, 169, 173),
        ("9XN4", 501, 391, 404, 173, 177),
    ]:
        m = models[pid]
        lig = next(r for r in m["R"] if r.resname.strip() == "A1E0Y" and r.id[1] == lseq)
        # Opposite carbonyl facing Gas Tyr.O & N8.47b is O32 in 9XN2/9XN4, O36 in 9XN3
        opp_o = "O36" if pid == "9XN3" else "O32"
        hb_o = "O32" if pid == "9XN3" else "O36"
        d_tyr = float(np.linalg.norm(lig[opp_o].coord - m["A"][tyr_rn]["O"].coord))
        d_n8_nd = float(np.linalg.norm(lig[opp_o].coord - m["R"][n8_rn]["ND2"].coord))
        d_n8_od = float(np.linalg.norm(lig[opp_o].coord - m["R"][n8_rn]["OD1"].coord))
        d_r2 = float(np.linalg.norm(lig[hb_o].coord - m["R"][r2_rn]["NH1"].coord))
        d_h2 = float(np.linalg.norm(lig[hb_o].coord - m["R"][h2_rn]["NE2"].coord))
        dih_c31 = np.degrees(calc_dihedral(Vector(lig["C25"].coord), Vector(lig["C26"].coord), Vector(lig["N30"].coord), Vector(lig["C31"].coord)))
        dih_c35 = np.degrees(calc_dihedral(Vector(lig["C25"].coord), Vector(lig["C26"].coord), Vector(lig["N30"].coord), Vector(lig["C35"].coord)))
        print(f"  {pid}: H-bond {hb_o}->R2.46b.NH1={d_r2:.2f}A, H2.50b.NE2={d_h2:.2f}A | Opp {opp_o}->Gas Tyr{tyr_rn}.O={d_tyr:.2f}A, N{n8_rn}(8.47b).ND2={d_n8_nd:.2f}A/OD1={d_n8_od:.2f}A | N-aryl dih(C31/C35)={dih_c31:.1f}/{dih_c35:.1f} deg")

    # --- Compute 3D Heavy-Atom Distances for All 10 Curated Human Receptor Coding Variants ---
    var_df = pd.read_csv(BASE_DIR / "incretin_receptor_variants.csv")
    v_rows: list[dict[str, Any]] = []
    # Reference PDBs per receptor
    rec_sim1_pdb = {"GLP1R": ("9XN2", "A1E0Y", 501), "GIPR": ("9XN3", "A1E0Y", 601), "GCGR": ("9XN4", "A1E0Y", 501)}

    def min_dist_to_lig(pid: str, rec_ch: str, resnum: int, lig_ch: str, lig_ccd: str, lig_seq: int) -> tuple[float, str]:
        m = models[pid]
        res = None
        for r in m[rec_ch]:
            if r.id[0] == " " and r.id[1] == resnum:
                res = r
                break
        if res is None:
            return np.nan, "Unresolved_in_cryoEM"
        patoms = np.array([a.coord for a in res.get_atoms() if (a.element or a.get_name()[0]).strip().upper() != "H"], dtype=float)
        lres = next(r for r in m[lig_ch] if r.resname.strip() == lig_ccd and r.id[1] == lig_seq)
        latoms = np.array([a.coord for a in lres.get_atoms() if (a.element or a.get_name()[0]).strip().upper() != "H"], dtype=float)
        d = float(np.linalg.norm(patoms[:, None, :] - latoms[None, :, :], axis=2).min())
        return round(d, 2), res.resname.strip()

    for _, vr in var_df.iterrows():
        gene = str(vr["gene"])
        pos = int(vr["residue_number"])
        sim_pdb, sim_ccd, sim_seq = rec_sim1_pdb[gene]
        d_sim1, res_in_sim = min_dist_to_lig(sim_pdb, "R", pos, "R", sim_ccd, sim_seq)
        if gene == "GLP1R":
            d_betp, _ = min_dist_to_lig("9NTU", "R", pos, "R", "A1B06", 501)
            d_orfo, res_in_orfo = min_dist_to_lig("6XOX", "R", pos, "R", "V6G", 501)
            d_danu, _ = min_dist_to_lig("6X1A", "R", pos, "R", "UK4", 501)
            d_gipr_inact = np.nan
        elif gene == "GIPR":
            d_betp, d_orfo, d_danu = np.nan, np.nan, np.nan
            res_in_orfo = "NA_GIPR"
            # Also check distance to TM6 antagonist comparator residue presence
            d_gipr_inact = round(float(models["9ZJG"]["A"][pos]["CA"].coord[0]), 2) if pos in {r.id[1] for r in models["9ZJG"]["A"] if r.id[0] == " "} else np.nan
        else:
            d_betp, d_orfo, d_danu, d_gipr_inact = np.nan, np.nan, np.nan, np.nan
            res_in_orfo = "NA_GCGR"

        v_rows.append({
            "gene": gene,
            "variant_short": vr["variant_short"],
            "rsid": vr["rsid"],
            "domain": vr["domain"],
            "wootten_position": wootten_label(gene, pos),
            "gnomad_exome_af": vr["gnomad_exome_af"],
            "clinvar_significance": vr["clinvar_significance"],
            "sim1_ref_pdb": sim_pdb,
            "res_in_sim1_pdb": res_in_sim,
            "dist_to_SIM1_A": d_sim1,
            "dist_to_BETP_9NTU_A": d_betp,
            "dist_to_Orforglipron_6XOX_A": d_orfo,
            "dist_to_Danuglipron_6X1A_A": d_danu,
            "res_in_6XOX": res_in_orfo,
        })

    vdist_df = pd.DataFrame(v_rows)
    vdist_df.to_csv(BASE_DIR / "incretin_pdb_variants_distance.csv", index=False)

    print("\n=== SASA & G-ALPHA-S MULTI-CHAIN ABLATION SUMMARY ===")
    print(sum_df[[
        "pdb_id", "receptor", "ligand_ccd", "n_lig_heavy_atoms", "free_sasa_A2",
        "full_complex_sasa_A2", "total_burial_pct", "receptor_burial_A2",
        "gas_ablation_delta_sasa_A2", "gas_share_of_burial_pct", "other_partner_delta_sasa_A2",
        "wootten_jaccard_vs_9XN2_SIM1", "tm_ca_rmsd_vs_9XN2_A"
    ]].to_string(index=False))

    print("\n=== CONSERVED SIM1 (A1E0Y) SOLVENT-EXPOSED EXIT ATOMS ACROSS 9XN2 / 9XN3 / 9XN4 ===")
    sim_atoms = atom_df[(atom_df["ligand_ccd"] == "A1E0Y")].pivot(index="atom_id", columns="pdb_id", values="full_complex_sasa_A2")
    sim_atoms["mean_3rec_SASA"] = sim_atoms.mean(axis=1)
    sim_atoms["min_3rec_SASA"] = sim_atoms.min(axis=1)
    sim_gas = atom_df[(atom_df["ligand_ccd"] == "A1E0Y")].pivot(index="atom_id", columns="pdb_id", values="gas_ablation_delta_A2")
    sim_atoms["mean_gas_burial"] = sim_gas.mean(axis=1)
    print(sim_atoms.sort_values("mean_3rec_SASA", ascending=False).head(12).round(2).to_string())

    print("\n=== CURATED HUMAN RECEPTOR VARIANTS 3D DISTANCES ===")
    print(vdist_df[["gene", "variant_short", "wootten_position", "dist_to_SIM1_A", "dist_to_BETP_9NTU_A", "dist_to_Orforglipron_6XOX_A", "dist_to_Danuglipron_6X1A_A"]].to_string(index=False))


if __name__ == "__main__":
    main()
