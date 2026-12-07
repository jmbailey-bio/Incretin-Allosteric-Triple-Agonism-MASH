"""Pillar 4: Full Connected Atom-Mapped CCD-Verified RDKit Optimization of SIM1 Analogs.

Fetches canonical SMILES_stereo, 3D ideal coordinates, and exact heavy+H connectivity/stereo graphs
from RCSB CCD for:
- Reference scaffolds: SIM1 (A1E0Y; PCO371-derived intracellular GCGR/GIPR Gs-preferential agonist
  with 9XN2 GLP-1R[L244I/L360F] structural comparator), BETP (A1B06), cpd2 (A1B00), cpd19 (A1B0V),
  Orforglipron (V6G), and Danuglipron (UK4).

Designs and verifies six in-silico oral intracellular allosteric analog hypotheses (SIM1-OPT-1..6)
anchored to A1E0Y (SIM1) across 9XN2 (GLP-1R[L244I/L360F]), 9XN3 (GIPR), and 9XN4 (GCGR):
1. Conserved para-trifluoromethoxy inner-leaflet membrane/lipid exit vector (O38-C39-F40-F41-F42 at C03;
   combined mean 3-receptor static SASA = 82.75 A^2, G-alpha-s burial = 0.00 A^2; facing L6.43b/L7.56b).
2. Succinimide-to-gamma-lactam de-risking (deletion of O32, which faces H8 N8.47b and G-alpha-s Tyr.O at
   3.50-4.38 A across 9XN2/9XN3/9XN4, eliminating parent SIM1's sole RDKit Brenk 'phthalimide' alert while
   preserving the C2-equivalent lactam carbonyl H-bond to R2.46b/H2.50b [2.48-3.38 A]; conformational
   trade-offs regarding the ~72-95 deg bound N-aryl dihedral and C2 symmetry are discussed in the text).

Includes a strict embedded unit-test suite asserting:
1. Full 3D CIF stereochemistry import (atom/bond stereo + 3D ideal coordinates -> AssignStereochemistryFrom3D)
   verified via bidirectional stereospecific isomorphism against RCSB SMILES_CANONICAL across all 6 reference
   scaffolds, PLUS a chiral enantiomer inversion rejection test on UK4 (Danuglipron).
2. Full connected atom-mapped exit-vector verification asserting:
   - Single connected molecule (len(GetMolFrags) == 1)
   - Stereospecific preserved core (useChirality=True) with zero unapproved core edits
   - Exact expected substituent SMILES at EVERY edited CCD attachment atom (and SP3 -CH2- at C31)
3. Explicit negative tests proving rejection of:
   - OPT-6 (-H) checked against OPT-4 (-F)
   - Extra disconnected fragment ('.O')
   - Gamma-lactam retaining parent -OCF3
   - Buried G-alpha-s-contacting core methyl deletion (C37 -> H)
   - Off-vector meta phenyl substitution (C02-F)
4. Exact Wager CNS MPO proxy boundary tests (disclosing cLogP proxy for logD and hardcoded s_pka=0.5 for BasN>0).

Output (tracked CSV):
- incretin_analog_candidates.csv
"""

from __future__ import annotations

import re
from collections import deque
from pathlib import Path
from typing import Any

import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, QED, rdMolDescriptors
from rdkit.Geometry import Point3D

BASE_DIR = Path(__file__).resolve().parent
CCD_DIR = BASE_DIR / ".cache" / "ccd"
CCD_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "FrontierMetabolicResearch/1.0 (academic)"})

BASIC_N_SMARTS = Chem.MolFromSmarts("[#7;+0;!$([N,n][C,S]=O);!$([N,n]S(=O)=O);!$(N=*);!$(n);!$(N#*);!$(NC=N);!$(N-a)]")

_pains_params = FilterCatalog.FilterCatalogParams()
_pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
PAINS_CATALOG = FilterCatalog.FilterCatalog(_pains_params)

_brenk_params = FilterCatalog.FilterCatalogParams()
_brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
BRENK_CATALOG = FilterCatalog.FilterCatalog(_brenk_params)


def fetch_ccd_smiles(ccd: str) -> str:
    r = SESSION.get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{ccd}", timeout=25)
    r.raise_for_status()
    descs = r.json().get("pdbx_chem_comp_descriptor", [])
    for pref_prog in ("OpenEye OEToolkits", "CACTVS", "ACDLab"):
        for d in descs:
            if d.get("type") == "SMILES_CANONICAL" and d.get("program") == pref_prog:
                return d["descriptor"]
    for d in descs:
        if "SMILES" in d.get("type", ""):
            return d["descriptor"]
    raise RuntimeError(f"No SMILES found in RCSB CCD for {ccd}")


def load_ccd_heavy_mol(ccd: str) -> Chem.Mol:
    """Build an RDKit Mol directly from RCSB CCD CIF importing full atom/bond stereochemistry & 3D coordinates.

    Builds all atoms (including CIF hydrogens) with ideal 3D coordinates, assigns R/S & E/Z stereochemistry
    via AssignStereochemistryFrom3D, cross-checks CIF pdbx_stereo_config annotations, and strips explicit Hs
    while retaining exact chiral tags and 'ccd_atom_id' properties on every heavy atom.
    """
    cif_path = CCD_DIR / f"{ccd}.cif"
    if not cif_path.exists() or cif_path.stat().st_size < 1000:
        r = SESSION.get(f"https://files.rcsb.org/ligands/download/{ccd}.cif", timeout=30)
        r.raise_for_status()
        cif_path.write_bytes(r.content)

    lines = cif_path.read_text(encoding="utf-8", errors="replace").splitlines()

    def parse_loop(prefix: str) -> tuple[list[str], list[list[str]]]:
        cols: list[str] = []
        rows: list[list[str]] = []
        i = 0
        while i < len(lines):
            if lines[i].strip() == "loop_":
                j = i + 1
                c_tmp = []
                while j < len(lines) and lines[j].strip().startswith("_"):
                    c_tmp.append(lines[j].strip())
                    j += 1
                if c_tmp and c_tmp[0].startswith(prefix):
                    cols = c_tmp
                    while j < len(lines):
                        s = lines[j].strip()
                        if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                            break
                        toks = [t.strip("'\"") for t in re.findall(r"'[^']*'|\"[^\"]*\"|\S+", s)]
                        if len(toks) >= len(cols):
                            rows.append(toks[: len(cols)])
                        j += 1
                    break
                i = j
            else:
                i += 1
        return cols, rows

    acols, arows = parse_loop("_chem_comp_atom.")
    i_aid = acols.index("_chem_comp_atom.atom_id")
    i_el = acols.index("_chem_comp_atom.type_symbol")
    i_chg = acols.index("_chem_comp_atom.charge")
    i_st = acols.index("_chem_comp_atom.pdbx_stereo_config") if "_chem_comp_atom.pdbx_stereo_config" in acols else -1
    i_xi = acols.index("_chem_comp_atom.pdbx_model_Cartn_x_ideal") if "_chem_comp_atom.pdbx_model_Cartn_x_ideal" in acols else -1
    i_yi = acols.index("_chem_comp_atom.pdbx_model_Cartn_y_ideal") if "_chem_comp_atom.pdbx_model_Cartn_y_ideal" in acols else -1
    i_zi = acols.index("_chem_comp_atom.pdbx_model_Cartn_z_ideal") if "_chem_comp_atom.pdbx_model_Cartn_z_ideal" in acols else -1
    i_xm = acols.index("_chem_comp_atom.model_Cartn_x") if "_chem_comp_atom.model_Cartn_x" in acols else -1
    i_ym = acols.index("_chem_comp_atom.model_Cartn_y") if "_chem_comp_atom.model_Cartn_y" in acols else -1
    i_zm = acols.index("_chem_comp_atom.model_Cartn_z") if "_chem_comp_atom.model_Cartn_z" in acols else -1

    def parse_coord(r: list[str], ix: int, iy: int, iz: int) -> tuple[float, float, float] | None:
        if ix < 0 or iy < 0 or iz < 0:
            return None
        if any(r[k] in ("?", ".") for k in (ix, iy, iz)):
            return None
        return float(r[ix]), float(r[iy]), float(r[iz])

    atoms: list[tuple[str, str, int, str, tuple[float, float, float] | None]] = []
    for r in arows:
        el = r[i_el].strip().upper()
        chg = int(float(r[i_chg])) if r[i_chg] not in ("?", ".") else 0
        st = r[i_st].strip().upper() if i_st >= 0 else "N"
        xyz = parse_coord(r, i_xi, i_yi, i_zi) or parse_coord(r, i_xm, i_ym, i_zm)
        atoms.append((r[i_aid], el.capitalize(), chg, st, xyz))

    bcols, brows = parse_loop("_chem_comp_bond.")
    i_a1 = bcols.index("_chem_comp_bond.atom_id_1")
    i_a2 = bcols.index("_chem_comp_bond.atom_id_2")
    i_ord = bcols.index("_chem_comp_bond.value_order")
    all_atom_set = {a[0] for a in atoms}
    bonds = [(r[i_a1], r[i_a2], r[i_ord].upper()) for r in brows if r[i_a1] in all_atom_set and r[i_a2] in all_atom_set]

    rw = Chem.RWMol()
    id_to_idx: dict[str, int] = {}
    has_all_3d = all(a[4] is not None for a in atoms)
    cif_stereo_by_aid: dict[str, str] = {}
    for aid, el, chg, st, _ in atoms:
        at = Chem.Atom(el)
        at.SetFormalCharge(chg)
        at.SetProp("ccd_atom_id", aid)
        if st in ("R", "S"):
            cif_stereo_by_aid[aid] = st
        id_to_idx[aid] = rw.AddAtom(at)

    bt_map = {
        "SING": Chem.BondType.SINGLE,
        "DOUB": Chem.BondType.DOUBLE,
        "TRIP": Chem.BondType.TRIPLE,
        "AROM": Chem.BondType.AROMATIC,
    }
    for a1, a2, order in bonds:
        rw.AddBond(id_to_idx[a1], id_to_idx[a2], bt_map.get(order, Chem.BondType.SINGLE))

    mol_h = rw.GetMol()
    if has_all_3d:
        conf = Chem.Conformer(mol_h.GetNumAtoms())
        for aid, _, _, _, xyz in atoms:
            assert xyz is not None
            conf.SetAtomPosition(id_to_idx[aid], Point3D(*xyz))
        mol_h.AddConformer(conf, assignId=True)

    Chem.SanitizeMol(mol_h)
    if has_all_3d:
        Chem.AssignStereochemistryFrom3D(mol_h)
    Chem.AssignStereochemistry(mol_h, force=True, cleanIt=True)

    # Cross-check CIF declared R/S centers against 3D-assigned CIP labels;
    # clear chiral tags on atoms explicitly marked non-stereogenic ('N') in CIF (e.g., racemic A1B06 sulfoxide)
    for at in mol_h.GetAtoms():
        aid = at.GetProp("ccd_atom_id")
        if aid in cif_stereo_by_aid:
            cip = at.GetProp("_CIPCode") if at.HasProp("_CIPCode") else ""
            assert cip == cif_stereo_by_aid[aid], (
                f"CCD stereo mismatch on {ccd} atom {aid}: CIF={cif_stereo_by_aid[aid]}, RDKit_3D={cip}"
            )
        else:
            at.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)

    mol_heavy = Chem.RemoveHs(mol_h)
    Chem.AssignStereochemistry(mol_heavy, force=True, cleanIt=True)
    return mol_heavy


def _canonical_capped_substituent(
    analog_mol: Chem.Mol,
    anchor_idx: int,
    matched_core_set: set[int],
) -> tuple[str | None, set[int]]:
    """Extract the exact connected substituent attached to anchor_idx outside matched_core_set.

    Returns (canonical_dummy_capped_SMILES or None if no external neighbor, set of substituent atom indices).
    Returns ('LOOP_TO_CORE', set()) if the external component connects back to a second core atom.
    """
    ext_nbrs = [nbr.GetIdx() for nbr in analog_mol.GetAtomWithIdx(anchor_idx).GetNeighbors() if nbr.GetIdx() not in matched_core_set]
    if not ext_nbrs:
        return None, set()

    visited: set[int] = set()
    q: deque[int] = deque(ext_nbrs)
    while q:
        cur = q.popleft()
        if cur in visited:
            continue
        visited.add(cur)
        for nbr in analog_mol.GetAtomWithIdx(cur).GetNeighbors():
            nidx = nbr.GetIdx()
            if nidx == anchor_idx:
                continue
            if nidx in matched_core_set:
                return "LOOP_TO_CORE", visited
            if nidx not in visited:
                q.append(nidx)

    # Build isolated substituent fragment with dummy atom [*] at anchor_idx
    rw = Chem.RWMol()
    old_to_new: dict[int, int] = {}
    dummy = Chem.Atom(0)
    old_to_new[anchor_idx] = rw.AddAtom(dummy)
    for idx in sorted(visited):
        orig = analog_mol.GetAtomWithIdx(idx)
        cp = Chem.Atom(orig.GetAtomicNum())
        cp.SetFormalCharge(orig.GetFormalCharge())
        cp.SetChiralTag(orig.GetChiralTag())
        cp.SetIsAromatic(orig.GetIsAromatic())
        cp.SetNoImplicit(orig.GetNoImplicit())
        cp.SetNumExplicitHs(orig.GetNumExplicitHs())
        old_to_new[idx] = rw.AddAtom(cp)

    sub_set = visited | {anchor_idx}
    for b in analog_mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u in sub_set and v in sub_set:
            rw.AddBond(old_to_new[u], old_to_new[v], b.GetBondType())
            nb = rw.GetBondBetweenAtoms(old_to_new[u], old_to_new[v])
            nb.SetStereo(b.GetStereo())

    frag = rw.GetMol()
    Chem.SanitizeMol(frag)
    return Chem.MolToSmiles(frag, isomericSmiles=True, canonical=True), visited


def verify_exit_vector_modification(
    parent_ccd_mol: Chem.Mol,
    analog_smiles: str,
    expected_removed_ccd_atoms: set[str],
    expected_substituents: dict[str, str],
) -> tuple[bool, str]:
    """Full connected atom-mapped CCD edit verifier.

    Enforces ALL of:
    1. Single connected molecule (len(Chem.GetMolFrags(analog_mol)) == 1).
    2. Exact stereospecific retained unmodified core (useChirality=True) with matching induced bond count
       and zero unapproved edits (formal charge, valence/H count, external neighbors) on untouched core atoms.
    3. Exact canonical substituent match at EVERY edited CCD atom in expected_substituents
       ('' denotes exact truncation to implicit H, and for deleted carbonyl oxygen at C31 requires SP3 CH2).
    4. Complete 100% heavy-atom accounting: matched core + verified substituents == analog_mol.GetNumAtoms().
    """
    analog_mol = Chem.MolFromSmiles(analog_smiles)
    if analog_mol is None:
        return False, "INVALID_SMILES"
    if len(Chem.GetMolFrags(analog_mol)) != 1:
        return False, "DISCONNECTED_FRAGMENTS"

    parent_by_id = {at.GetProp("ccd_atom_id"): at for at in parent_ccd_mol.GetAtoms()}
    if not expected_removed_ccd_atoms.issubset(parent_by_id.keys()):
        raise AssertionError("Expected removed CCD atoms missing from parent CCD graph")

    rw_core = Chem.RWMol(parent_ccd_mol)
    to_remove = [at.GetIdx() for at in rw_core.GetAtoms() if at.GetProp("ccd_atom_id") in expected_removed_ccd_atoms]
    for idx in sorted(to_remove, reverse=True):
        rw_core.RemoveAtom(idx)
    core_mol = rw_core.GetMol()
    Chem.SanitizeMol(core_mol)

    # Canonicalize every non-empty expected substituent SMILES once
    canon_expected: dict[str, str | None] = {}
    for aid, smi in expected_substituents.items():
        if smi == "":
            canon_expected[aid] = None
        else:
            sm = Chem.MolFromSmiles(smi)
            if sm is None:
                raise ValueError(f"Invalid expected substituent SMILES for {aid}: {smi}")
            canon_expected[aid] = Chem.MolToSmiles(sm, isomericSmiles=True, canonical=True)

    core_id_by_idx = {at.GetIdx(): at.GetProp("ccd_atom_id") for at in core_mol.GetAtoms()}
    matches = analog_mol.GetSubstructMatches(core_mol, useChirality=True)
    if not matches:
        return False, "CORE_NOT_PRESERVED"

    core_bonds = core_mol.GetNumBonds()
    last_reason = "EDIT_MISMATCH"
    for match in matches:
        matched_set = set(match)
        analog_induced_bonds = sum(
            1 for b in analog_mol.GetBonds()
            if b.GetBeginAtomIdx() in matched_set and b.GetEndAtomIdx() in matched_set
        )
        if analog_induced_bonds != core_bonds:
            last_reason = "EXTRA_CORE_CROSSLINK"
            continue

        all_ok = True
        total_sub_atoms: set[int] = set()
        for ci, ai in enumerate(match):
            cid_atom = core_id_by_idx[ci]
            a_atom = analog_mol.GetAtomWithIdx(ai)
            p_atom = parent_by_id[cid_atom]
            sub_smi, sub_atoms = _canonical_capped_substituent(analog_mol, ai, matched_set)
            if sub_smi == "LOOP_TO_CORE":
                all_ok = False
                last_reason = f"SUBSTITUENT_LOOP_AT_{cid_atom}"
                break
            if cid_atom not in canon_expected:
                if sub_smi is not None:
                    all_ok = False
                    last_reason = f"UNAPPROVED_ATTACHMENT_AT_{cid_atom}"
                    break
                if a_atom.GetFormalCharge() != p_atom.GetFormalCharge() or a_atom.GetTotalNumHs() != p_atom.GetTotalNumHs():
                    all_ok = False
                    last_reason = f"UNAPPROVED_VALENCE_EDIT_AT_{cid_atom}"
                    break
            else:
                exp_smi = canon_expected[cid_atom]
                if sub_smi != exp_smi:
                    all_ok = False
                    last_reason = f"SUBSTITUENT_MISMATCH_AT_{cid_atom}:got={sub_smi},exp={exp_smi}"
                    break
                # Specific carbonyl-deletion guard at C31 (O32 removed -> must be SP3 CH2)
                if cid_atom == "C31" and exp_smi is None:
                    if a_atom.GetHybridization() != Chem.HybridizationType.SP3 or a_atom.GetTotalNumHs() != 2:
                        all_ok = False
                        last_reason = "C31_NOT_REDUCED_TO_SP3_CH2"
                        break
                total_sub_atoms |= sub_atoms

        if all_ok and (len(matched_set) + len(total_sub_atoms) == analog_mol.GetNumAtoms()):
            return True, "EXACT_CONNECTED_EDIT_VERIFIED"
        if all_ok:
            last_reason = "UNACCOUNTED_HEAVY_ATOMS"

    return False, last_reason


def compute_wager_cns_mpo_proxy(mw: float, clogp: float, tpsa: float, hbd: int, bas_n: int) -> float:
    """In-silico Wager (2010/2016) CNS MPO proxy (0-6 scale).

    Explicitly discloses two approximations:
    1. Crippen cLogP is used as a proxy for cLogD (exact only for neutral scaffolds with BasN == 0).
    2. For basic-amine scaffolds (BasN > 0), s_pka is hardcoded to 0.5 rather than experimental pKa.
    """
    s_clogp = 1.0 if clogp <= 3.0 else (0.0 if clogp >= 5.0 else (5.0 - clogp) / 2.0)
    clogd_proxy = clogp
    s_clogd = 1.0 if clogd_proxy <= 2.0 else (0.0 if clogd_proxy >= 4.0 else (4.0 - clogd_proxy) / 2.0)
    s_mw = 1.0 if mw <= 360.0 else (0.0 if mw >= 500.0 else (500.0 - mw) / 140.0)
    if tpsa <= 20.0 or tpsa >= 120.0:
        s_tpsa = 0.0
    elif 40.0 <= tpsa <= 90.0:
        s_tpsa = 1.0
    elif tpsa < 40.0:
        s_tpsa = (tpsa - 20.0) / 20.0
    else:
        s_tpsa = (120.0 - tpsa) / 30.0
    s_hbd = 1.0 if hbd <= 0.5 else max(0.0, min(1.0, (3.5 - float(hbd)) / 3.0))
    s_pka = 1.0 if bas_n == 0 else 0.5
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 3)


def calc_descriptors(smiles: str) -> dict[str, Any]:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"Invalid SMILES: {smiles}"
    can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed = float(QED.qed(mol))
    bas_n = len(mol.GetSubstructMatches(BASIC_N_SMARTS))
    pains = len(PAINS_CATALOG.GetMatches(mol))
    brenk_hits = [e.GetDescription() for e in BRENK_CATALOG.GetMatches(mol)]
    wager_mpo = compute_wager_cns_mpo_proxy(mw, clogp, tpsa, hbd, bas_n)
    ro5_viol = int(mw > 500) + int(clogp > 5) + int(hbd > 5) + int(hba > 10)
    return {
        "canonical_smiles": can_smi,
        "mw": round(mw, 2),
        "clogp": round(clogp, 2),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rotb": rotb,
        "fsp3": round(fsp3, 3),
        "qed": round(qed, 3),
        "bas_n": bas_n,
        "pains_alerts": pains,
        "brenk_alerts": len(brenk_hits),
        "brenk_descriptions": ";".join(brenk_hits) if brenk_hits else "None",
        "ro5_violations": ro5_viol,
        "wager_cns_mpo_proxy": wager_mpo,
    }


def run_unit_tests(sim1_ccd_mol: Chem.Mol, sim1_smiles: str, uk4_ccd_mol: Chem.Mol, uk4_smiles: str) -> None:
    # 1. Exact stereospecific isomorphism between CCD CIF heavy-atom graph and RCSB canonical SMILES_stereo
    smi_mol = Chem.MolFromSmiles(sim1_smiles)
    assert smi_mol is not None and sim1_ccd_mol.GetNumHeavyAtoms() == smi_mol.GetNumHeavyAtoms() == 42
    assert smi_mol.HasSubstructMatch(sim1_ccd_mol, useChirality=True)
    assert sim1_ccd_mol.HasSubstructMatch(smi_mol, useChirality=True)

    # 2. Chiral CCD stereochemistry import test on Danuglipron (UK4, (S)-oxetane): real stereoisomer passes, inverted enantiomer FAILS!
    uk4_mol = Chem.MolFromSmiles(uk4_smiles)
    assert uk4_mol is not None and uk4_mol.HasSubstructMatch(uk4_ccd_mol, useChirality=True)
    assert uk4_ccd_mol.HasSubstructMatch(uk4_mol, useChirality=True)
    uk4_enantiomer_smi = uk4_smiles.replace("[C@@H]", "[C@H]") if "[C@@H]" in uk4_smiles else uk4_smiles.replace("[C@H]", "[C@@H]")
    uk4_enant = Chem.MolFromSmiles(uk4_enantiomer_smi)
    assert uk4_enant is not None and not uk4_enant.HasSubstructMatch(uk4_ccd_mol, useChirality=True), (
        "Chiral stereochemistry import failed: inverted UK4 enantiomer was not rejected!"
    )

    # 3. Positive dual-exit test (O38 methoxy + O32 gamma-lactam)
    ok_pos, msg_pos = verify_exit_vector_modification(
        sim1_ccd_mol,
        "Cc1cc(cc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4ccc(cc4)OC)C)N5CCCC5=O",
        {"O32", "C39", "F40", "F41", "F42"},
        {"O38": "[*]C", "C31": ""},
    )
    assert ok_pos, f"Positive test failed: {msg_pos}"

    # 4. Negative test A: OPT-6 (-H at C03) MUST FAIL the OPT-4 (-F at C03) check!
    ok_n1, msg_n1 = verify_exit_vector_modification(
        sim1_ccd_mol,
        "Cc1cc(cc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4ccccc4)C)N5CCCC5=O",
        {"O32", "O38", "C39", "F40", "F41", "F42"},
        {"C03": "[*]F", "C31": ""},
    )
    assert not ok_n1, f"Negative test A failed: OPT-6 passed OPT-4 fluorine check! ({msg_n1})"

    # 5. Negative test B: Extra disconnected '.O' fragment MUST FAIL!
    ok_n2, msg_n2 = verify_exit_vector_modification(
        sim1_ccd_mol,
        "Cc1cc(cc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4ccc(cc4)F)C)N5CCCC5=O.O",
        {"O32", "O38", "C39", "F40", "F41", "F42"},
        {"C03": "[*]F", "C31": ""},
    )
    assert not ok_n2 and msg_n2 == "DISCONNECTED_FRAGMENTS", f"Negative test B failed: disconnected .O passed! ({msg_n2})"

    # 6. Negative test C: Gamma-lactam retaining parent -OCF3 MUST FAIL OPT-1 (-OCHF2) and OPT-4 (-F)!
    lactam_with_ocf3 = "Cc1cc(cc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4ccc(cc4)OC(F)(F)F)C)N5CCCC5=O"
    ok_n3a, _ = verify_exit_vector_modification(
        sim1_ccd_mol, lactam_with_ocf3, {"O32", "C39", "F40", "F41", "F42"}, {"O38": "[*]C(F)F", "C31": ""}
    )
    ok_n3b, _ = verify_exit_vector_modification(
        sim1_ccd_mol, lactam_with_ocf3, {"O32", "O38", "C39", "F40", "F41", "F42"}, {"C03": "[*]F", "C31": ""}
    )
    assert not ok_n3a and not ok_n3b, "Negative test C failed: lactam retaining -OCF3 was not rejected!"

    # 7. Negative test D: Mutating buried G-alpha-s-contacting core methyl (C37 -> H) MUST FAIL!
    ok_n4, _ = verify_exit_vector_modification(
        sim1_ccd_mol,
        "Cc1cccc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4ccc(cc4)OC)N5CCCC5=O",
        {"O32", "C39", "F40", "F41", "F42"},
        {"O38": "[*]C", "C31": ""},
    )
    assert not ok_n4, "Negative test D failed: buried core methyl deletion was not rejected!"

    # 8. Negative test E: Off-vector meta attachment (C02-F instead of para C03-F) MUST FAIL!
    ok_n5, _ = verify_exit_vector_modification(
        sim1_ccd_mol,
        "Cc1cc(cc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4cccc(c4)F)C)N5CCCC5=O",
        {"O32", "O38", "C39", "F40", "F41", "F42"},
        {"C03": "[*]F", "C31": ""},
    )
    assert not ok_n5, "Negative test E failed: off-vector meta attachment was not rejected!"

    # 9. Exact Wager CNS MPO proxy HBD & boundary verification
    assert abs(compute_wager_cns_mpo_proxy(350.0, 2.0, 60.0, 0, 0) - 6.0) < 1e-6
    assert abs(compute_wager_cns_mpo_proxy(350.0, 2.0, 60.0, 2, 0) - 5.5) < 1e-6
    assert abs(compute_wager_cns_mpo_proxy(550.0, 5.5, 130.0, 4, 0) - 1.0) < 1e-6
    assert abs(compute_wager_cns_mpo_proxy(350.0, 2.0, 60.0, 0, 1) - 5.5) < 1e-6
    print("[PASS] All 9 embedded CCD stereochemistry, full connected atom-mapped edit, negative tamper (OPT-6 vs OPT-4, .O fragment, retained -OCF3, buried methyl, meta off-vector, inverted UK4 enantiomer) & Wager CNS MPO proxy unit tests passed.")


def main() -> None:
    print("=== PILLAR 4: FULL CONNECTED ATOM-MAPPED CCD-VERIFIED RDKIT SIM1 ANALOG OPTIMIZATION ===")
    sim1_ccd_mol = load_ccd_heavy_mol("A1E0Y")

    ref_specs = [
        ("SIM1 (A1E0Y)", "A1E0Y", "Reference_GCGR_GIPR_Intracellular", "9XN2(2M)/9XN3/9XN4", "PCO371-derived GCGR/GIPR Gs-preferential agonist (9XN2=GLP1R L244I/L360F comparator); -OCF3 faces inner-leaflet lipid/cholesterol (82.75 A^2, 0 A^2 Gas); 1 Brenk phthalimide alert"),
        ("BETP (A1B06)", "A1B06", "Reference_Covalent_GLP1R_PAM", "9NTU", "Covalent C347 (6.36b) alkylator; loses -S(=O)Et leaving group"),
        ("cpd2 (A1B00)", "A1B00", "Reference_Covalent_GLP1R_PAM", "9NT9", "Covalent C347 (6.36b) alkylator; loses -SO2Me leaving group"),
        ("cpd19 (A1B0V)", "A1B0V", "Reference_Peptide_Interface_PAM", "9NSI", "Extracellular TM1-TM2 + GLP-1(9-36) peptide molecular glue"),
        ("Orforglipron (V6G)", "V6G", "Reference_Clinical_Oral_GLP1R", "6XOX/7E14", "Phase 3 oral GLP-1R orthosteric agonist (MW 883 Da bRo5)"),
        ("Danuglipron (UK4)", "UK4", "Reference_Clinical_Oral_GLP1R", "6X1A", "Clinical oral GLP-1R orthosteric agonist (zwitterionic/basic-N; discontinued Ph2b/Ph3)"),
    ]

    rows: list[dict[str, Any]] = []
    sim1_smiles = ""
    uk4_smiles = ""
    uk4_ccd_mol = None
    for name, ccd, series, pdbs, rationale in ref_specs:
        smi = fetch_ccd_smiles(ccd)
        ccd_mol = sim1_ccd_mol if ccd == "A1E0Y" else load_ccd_heavy_mol(ccd)
        smi_mol = Chem.MolFromSmiles(smi)
        assert smi_mol is not None
        # Verify exact bidirectional stereospecific CCD graph isomorphism for EVERY reference scaffold!
        # Note: A1B06 (BETP) and A1B00 (cpd2) in PDB are covalent adducts after leaving-group loss, whereas intact CCDs retain leaving group.
        iso_ok = (
            ccd_mol.GetNumHeavyAtoms() == smi_mol.GetNumHeavyAtoms()
            and smi_mol.HasSubstructMatch(ccd_mol, useChirality=True)
            and ccd_mol.HasSubstructMatch(smi_mol, useChirality=True)
        )
        assert iso_ok, f"CCD graph isomorphism failed for reference {ccd}"
        if ccd == "A1E0Y":
            sim1_smiles = smi
        if ccd == "UK4":
            uk4_smiles = smi
            uk4_ccd_mol = ccd_mol
        desc = calc_descriptors(smi)
        rows.append({
            "compound_id": name,
            "ccd_or_parent": ccd,
            "series": series,
            "ref_pdbs": pdbs,
            "exit_anchor_ccd": "Parent_CCD",
            "expected_modified_atoms": "None",
            "ccd_graph_verified": True,
            "exit_edit_verified_exact": "NA_Reference",
            **desc,
            "design_rationale": rationale,
        })

    assert uk4_ccd_mol is not None
    run_unit_tests(sim1_ccd_mol, sim1_smiles, uk4_ccd_mol, uk4_smiles)

    # Six in-silico Brenk=0 / PAINS=0 / BasN=0 oral analog hypotheses (all remain MW > 500 Da, Ro5=1)
    core_pre = "Cc1cc(cc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4ccc(cc4)"
    core_lac = ")C)N5CCCC5=O"

    analog_specs = [
        (
            "SIM1-OPT-1", "A1E0Y", "Series_A_O38_Ether_Lactam", "9XN2(2M)/9XN3/9XN4",
            "O38+O32_del", {"O32", "C39", "F40", "F41", "F42"}, {"O38": "[*]C(F)F", "C31": ""},
            f"{core_pre}OC(F)F{core_lac}",
            "O38 difluoromethoxy (-OCHF2) + O32 gamma-lactam: lowers MW (-32 Da) and TPSA (-17.1 A^2) with Brenk=0 (cLogP 3.32 > parent 3.14; Ro5=1 MW>500)",
        ),
        (
            "SIM1-OPT-2", "A1E0Y", "Series_A_O38_Ether_Lactam", "9XN2(2M)/9XN3/9XN4",
            "O38+O32_del", {"O32", "C39", "F40", "F41", "F42"}, {"O38": "[*]C", "C31": ""},
            f"{core_pre}OC{core_lac}",
            "O38 methoxy (-OCH3) + O32 gamma-lactam: cuts MW (-68 Da), cLogP (2.72), and TPSA (108.38 A^2); QED 0.583, CNS MPO proxy 3.859",
        ),
        (
            "SIM1-OPT-3", "A1E0Y", "Series_A_O38_Ether_Lactam", "9XN2(2M)/9XN3/9XN4",
            "O38+O32_del", {"O32", "C39", "F40", "F41", "F42"}, {"O38": "[*]C1COC1", "C31": ""},
            f"{core_pre}OC1COC1{core_lac}",
            "O38 oxetan-3-yloxy (-OC1COC1) + O32 gamma-lactam: highest Fsp3 (0.500) and lowest cLogP (2.49) targeting reduced lipophilicity",
        ),
        (
            "SIM1-OPT-4", "A1E0Y", "Series_B_C03_Compact_Lactam", "9XN2(2M)/9XN3/9XN4",
            "C03+O32_del", {"O32", "O38", "C39", "F40", "F41", "F42"}, {"C03": "[*]F", "C31": ""},
            f"{core_pre}F{core_lac}",
            "C03 para-fluoro (-F) + O32 gamma-lactam: cuts MW (-80 Da to 526.63 Da) and TPSA (99.15 A^2); QED 0.626, CNS MPO proxy 4.102 (central vs hepatic trade-off)",
        ),
        (
            "SIM1-OPT-5", "A1E0Y", "Series_B_C03_Compact_Lactam", "9XN2(2M)/9XN3/9XN4",
            "C03+O32_del", {"O32", "O38", "C39", "F40", "F41", "F42"}, {"C03": "[*]C", "C31": ""},
            f"{core_pre}C{core_lac}",
            "C03 para-methyl (-CH3) + O32 gamma-lactam: cuts MW (-84 Da to 522.67 Da), TPSA 99.15 A^2, Fsp3 0.464, QED 0.631, CNS MPO proxy 4.006",
        ),
        (
            "SIM1-OPT-6", "A1E0Y", "Series_B_C03_Compact_Lactam", "9XN2(2M)/9XN3/9XN4",
            "C03+O32_del", {"O32", "O38", "C39", "F40", "F41", "F42"}, {"C03": "", "C31": ""},
            "Cc1cc(cc(c1CCS(=O)(=O)N2CCC3(CC2)C(=O)NC(=N3)c4ccccc4)C)N5CCCC5=O",
            "C03 minimal truncation (-H) + O32 gamma-lactam: lowest MW (508.64 Da, -98 Da, Ro5=1), TPSA 99.15 A^2, highest QED (0.649) and CNS MPO proxy (4.171)",
        ),
    ]

    for cid, parent, series, pdbs, anchor_lbl, exp_rem, exp_subs, smi, rationale in analog_specs:
        ok, status_msg = verify_exit_vector_modification(sim1_ccd_mol, smi, exp_rem, exp_subs)
        assert ok, f"Full connected CCD verification failed for {cid}: {status_msg}"
        desc = calc_descriptors(smi)
        assert desc["pains_alerts"] == 0, f"PAINS alert triggered on {cid}"
        assert desc["brenk_alerts"] == 0, f"Brenk alert triggered on {cid}: {desc['brenk_descriptions']}"
        assert desc["bas_n"] == 0, f"Unexpected basic N on {cid}"
        rows.append({
            "compound_id": cid,
            "ccd_or_parent": parent,
            "series": series,
            "ref_pdbs": pdbs,
            "exit_anchor_ccd": anchor_lbl,
            "expected_modified_atoms": ",".join(sorted(exp_rem)),
            "ccd_graph_verified": True,
            "exit_edit_verified_exact": True,
            **desc,
            "design_rationale": rationale,
        })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(BASE_DIR / "incretin_analog_candidates.csv", index=False)
    print(f"Saved incretin_analog_candidates.csv ({len(out_df)} scaffolds & analogs)")
    print(out_df[[
        "compound_id", "exit_anchor_ccd", "exit_edit_verified_exact", "mw", "clogp", "tpsa", "hbd", "rotb", "fsp3", "qed", "bas_n", "pains_alerts", "brenk_alerts", "ro5_violations", "wager_cns_mpo_proxy"
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
