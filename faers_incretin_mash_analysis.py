"""Pillar 2: Official FDA FAERS Quarterly ASCII (2025Q3-2026Q3) Forensics & Full 2026 DailyMed SPL Label Audit.

Executes:
1. Embedded production unit-test suite exercising the EXACT streaming ZIP reader on synthetic
   multi-quarter FAERS archives ($-delimited DEMO/DRUG/INDI/REAC/OUTC/THER/DELETE), asserting:
   - DELETE case exclusion with 3-tier deletion accounting (DELETE file unique IDs, matched DEMO case IDs, removed DEMO rows)
   - CASEID latest-(CASEVERSION, PRIMARYID) deduplication across quarters
   - Whole-token drug matching: CLOPIDOGREL/PLAVIX MUST return False for GEMFIBROZIL; FOUNDAYO/ORFORGLIPRON MUST return True for ANY_GLP1RA
   - Strict Explicit T2D & Obesity indication dictionaries rejecting Type 1 DM, unspecified DM, IGT, blood glucose normal, weight decreased, and decreased appetite
   - Independent per-report, per-target-drug THER duration linkage (DSG_DRUG_SEQ == target_drug_seq; INIT_FDA_DT vs fallback FDA_DT)
   - 4-category country audit preserving ISO-2 'NA' (Namibia) as Known_NonUS while separating Unknown_Missing vs Invalid_Code
   - Official FAERS age units including HR
   - OpenFDA HTTP/JSON error-code handling (NOT_FOUND -> 0 vs RuntimeError)
2. Full untruncated 2026 DailyMed SPL XML extraction across WEGOVY, OZEMPIC (injection),
   RYBELSUS/OZEMPIC (oral tablets), ZEPBOUND, MOUNJARO, and REZDIFFRA with strictly section-scoped
   LOINC assertions, XML effectiveTime + DailyMed published_date + SPL version + exact character counts.
3. Official FDA FAERS Quarterly ASCII (2025Q3-2026Q3, 5 full quarters from fis.fda.gov):
   - Head-to-head Primary-Suspect (ROLE_COD=='PS') Semaglutide vs Tirzepatide across Global PS,
     Strict Explicit DRUG_SEQ-linked Obesity & T2D, Broad-Proxy Sensitivity Obesity & T2D,
     Report-Level Obesity Sensitivity, US OCCR_COUNTRY & REPORTER_COUNTRY, Known Non-US,
     HCP-Only (MD/PH/HP), and Non-HCP/Missing strata.
   - Tightly converged binomial IRLS multivariable logistic regression (tol=1e-10, asserting max |grad| < 1e-6),
     exporting exact retained covariates and missingness indicators per model.
   - Resmetirom (REZDIFFRA) real-world MASH pharmacovigilance (PS & Any-Role) and within-Resmetirom
     DDI forensics (Label-Capped Statins, Clopidogrel, Concomitant GLP-1RA including Orforglipron/Foundayo,
     plus Negative Controls: Levothyroxine, Vitamin D, Pantoprazole), benchmarked against the
     Statin main-effect within Tirzepatide PS.
   - Exact per-drug therapy duration forensics (start-to-stop, start-to-INIT_FDA_DT, and fallback audit; never 'onset').

Outputs (tracked CSVs):
- fda_incretin_mash_label_comparison.csv
- faers_incretin_cohort_audit.csv
- faers_incretin_results.csv
- faers_incretin_ddi_results.csv
- faers_incretin_multivariable_audit.csv
- faers_incretin_durations.csv
"""

from __future__ import annotations

import datetime as dt
import json
import math
import re
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
FAERS_DIR = CACHE_DIR / "faers_ascii"
DM_DIR = CACHE_DIR / "dailymed"
FAERS_DIR.mkdir(parents=True, exist_ok=True)
DM_DIR.mkdir(parents=True, exist_ok=True)

QUARTERS = ["2025q3", "2025q4", "2026q1", "2026q2", "2026q3"]

DAILYMED_SPLS: list[tuple[str, str, str]] = [
    ("WEGOVY", "ee06186f-2aa3-4990-a760-757579d8f77b", "Semaglutide injection & oral tablet"),
    ("OZEMPIC_INJ", "adec4fd2-6858-4c99-91d4-531f5f2a2d79", "Semaglutide subcutaneous injection"),
    ("RYBELSUS_OZEMPIC_ORAL", "27f15fac-7d98-4114-a2ec-92494a91da98", "Semaglutide oral tablets"),
    ("ZEPBOUND", "487cd7e7-434c-4925-99fa-aa80b1cc776b", "Tirzepatide subcutaneous injection"),
    ("MOUNJARO", "d2d7da5d-ad07-4228-955f-cf7e355c8cc0", "Tirzepatide subcutaneous injection"),
    ("REZDIFFRA", "e67ea09f-a840-439c-86c8-f98585f978b2", "Resmetirom oral tablets"),
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "FrontierMetabolicResearch/1.0 (academic)"})

# ---------------------------------------------------------------------------
# Strict Explicit & Broad-Proxy Indication PT Dictionaries (MedDRA Uppercase)
# ---------------------------------------------------------------------------
EXPLICIT_T2D_PTS: frozenset[str] = frozenset({
    "TYPE 2 DIABETES MELLITUS",
    "DIABETES MELLITUS NON-INSULIN-DEPENDENT",
})

EXPLICIT_OBESITY_PTS: frozenset[str] = frozenset({
    "OBESITY",
    "MORBID OBESITY",
    "CENTRAL OBESITY",
    "ABDOMINAL OBESITY",
    "SEVERE OBESITY",
    "OVERWEIGHT",
    "WEIGHT CONTROL",
    "WEIGHT MANAGEMENT",
    "WEIGHT REDUCTION",
})

BROAD_EXCLUDED_T2D_SUBSTRINGS: tuple[str, ...] = (
    "TYPE 1",
    "INSULIN-DEPENDENT",
    "GESTATIONAL",
    "BLOOD GLUCOSE NORMAL",
    "BLOOD GLUCOSE DECREASED",
    "HYPOGLYCAEMIA",
    "HYPOGLYCEMIA",
    "DIABETES INSIPIDUS",
)

BROAD_EXCLUDED_OBESITY_PTS: frozenset[str] = frozenset({
    "WEIGHT DECREASED",
    "DECREASED APPETITE",
    "UNDERWEIGHT",
    "LOW BIRTH WEIGHT BABY",
    "WEIGHT FLUCTUATION",
})

MASH_MASLD_SUBSTRINGS: tuple[str, ...] = (
    "STEATOHEPATITIS",
    "STEATOTIC LIVER",
    "FATTY LIVER",
    "HEPATIC STEATOSIS",
    "MASH",
    "NASH",
    "MASLD",
    "NAFLD",
    "HEPATIC FIBROSIS",
    "LIVER FIBROSIS",
)

# Exact normalized whole-token ingredient/brand sets (eliminating substring bugs such as LOPID in CLOPIDOGREL)
DRUG_TOKENS: dict[str, frozenset[str]] = {
    "SEMAGLUTIDE": frozenset({"SEMAGLUTIDE", "WEGOVY", "OZEMPIC", "RYBELSUS"}),
    "TIRZEPATIDE": frozenset({"TIRZEPATIDE", "ZEPBOUND", "MOUNJARO"}),
    "RESMETIROM": frozenset({"RESMETIROM", "REZDIFFRA"}),
    "CAPPED_STATIN": frozenset({
        "ATORVASTATIN", "ROSUVASTATIN", "SIMVASTATIN", "PRAVASTATIN",
        "LIPITOR", "CRESTOR", "ZOCOR", "PRAVACHOL",
    }),
    "CLOPIDOGREL": frozenset({"CLOPIDOGREL", "PLAVIX"}),
    "GEMFIBROZIL": frozenset({"GEMFIBROZIL", "LOPID"}),
    "CYCLOSPORINE": frozenset({"CYCLOSPORINE", "CYCLOSPORIN", "CICLOSPORIN", "NEORAL", "SANDIMMUNE", "GENGRAF"}),
    "ANY_GLP1RA": frozenset({
        "SEMAGLUTIDE", "WEGOVY", "OZEMPIC", "RYBELSUS",
        "TIRZEPATIDE", "ZEPBOUND", "MOUNJARO",
        "LIRAGLUTIDE", "VICTOZA", "SAXENDA", "XULTOPHY",
        "DULAGLUTIDE", "TRULICITY",
        "EXENATIDE", "BYETTA", "BYDUREON",
        "LIXISENATIDE", "ADLYXIN", "LYXUMIA", "SOLIQUA",
        "ORFORGLIPRON", "FOUNDAYO",
    }),
    "NEGCTRL_LEVOTHYROXINE": frozenset({"LEVOTHYROXINE", "SYNTHROID", "EUTHYROX", "LEVOXYL"}),
    "NEGCTRL_VITAMIND_SINGLE": frozenset({"COLECALCIFEROL", "CHOLECALCIFEROL", "ERGOCALCIFEROL"}),
    "NEGCTRL_PANTOPRAZOLE": frozenset({"PANTOPRAZOLE", "PROTONIX"}),
}

VITAMIN_D_PHRASE_RE = re.compile(r"\bVITAMIN\s+D[23]?\b")
TOKEN_RE = re.compile(r"[A-Z0-9]+")
ISO2_RE = re.compile(r"^[A-Z]{2}$")

# Official FAERS HCP occupation codes (MD=Physician, PH=Pharmacist, HP=Other Health-Professional;
# excludes CN=Consumer, LW=Lawyer, OT=Other, and blank/missing)
HCP_OCCP_CODES: frozenset[str] = frozenset({"MD", "PH", "HP"})

MYOPATHY_CLUSTER_PTS: frozenset[str] = frozenset({
    "MYALGIA",
    "MYOPATHY",
    "RHABDOMYOLYSIS",
    "BLOOD CREATINE PHOSPHOKINASE INCREASED",
    "MUSCULAR WEAKNESS",
    "MUSCLE SPASMS",
})


# ---------------------------------------------------------------------------
# Strict HTTP / OpenFDA JSON Error-Handling Helper (for portability & safety)
# ---------------------------------------------------------------------------
def parse_openfda_count_response(status_code: int, payload: dict[str, Any], url: str) -> int:
    """Distinguish true OpenFDA zero-match NOT_FOUND from real API/endpoint failures."""
    if status_code == 200:
        total = payload.get("meta", {}).get("results", {}).get("total")
        if total is None:
            raise RuntimeError(f"Malformed OpenFDA 200 payload missing meta.results.total for {url}")
        return int(total)
    err = payload.get("error") or {}
    code = str(err.get("code", "")).upper()
    msg = str(err.get("message", ""))
    if status_code == 404 and code == "NOT_FOUND" and "no matches found" in msg.lower():
        return 0
    raise RuntimeError(f"OpenFDA error HTTP {status_code} ({code}: {msg}) for {url}")


# ---------------------------------------------------------------------------
# FAERS ASCII Helpers & Normalization
# ---------------------------------------------------------------------------
def classify_country(raw_val: str) -> str:
    """Strict 4-category country classifier preserving ISO-2 'NA' (Namibia) as Known_NonUS.

    Returns one of: 'US', 'Known_NonUS', 'Unknown_Missing', 'Invalid_Code'.
    """
    val = (raw_val or "").strip().upper()
    if not val or val in {"COUNTRY NOT SPECIFIED", "UNK", "UNKNOWN", "NS", "NONE"}:
        return "Unknown_Missing"
    if val in {"US", "USA", "UNITED STATES"}:
        return "US"
    if ISO2_RE.match(val):
        return "Known_NonUS"
    return "Invalid_Code"


def parse_faers_date(s: str) -> dt.date | None:
    s = (s or "").strip()
    if len(s) != 8 or not s.isdigit():
        return None
    try:
        y, m, d = int(s[:4]), int(s[4:6]), int(s[6:8])
        if y < 1990 or y > 2027:
            return None
        return dt.date(y, m, d)
    except ValueError:
        return None


def match_drug_class(drugname: str, prod_ai: str) -> set[str]:
    """Identify target drugs and co-medications via strict whole-token / word-boundary matching."""
    raw = f"{drugname or ''} {prod_ai or ''}".upper()
    tokens = set(TOKEN_RE.findall(raw))
    tags: set[str] = set()
    for cls_name, vocab in DRUG_TOKENS.items():
        if cls_name == "NEGCTRL_VITAMIND_SINGLE":
            if (tokens & vocab) or VITAMIN_D_PHRASE_RE.search(raw):
                tags.add("NEGCTRL_VITAMIND")
        else:
            if tokens & vocab:
                tags.add(cls_name)
    return tags


def classify_indication_strict(indi_pt: str) -> str | None:
    """Strict explicit clinical diagnosis dictionary (zero non-specific/lab/AE proxy PTs)."""
    u = (indi_pt or "").strip().upper()
    if not u or u in {"PRODUCT USED FOR UNKNOWN INDICATION", "DRUG USE FOR UNKNOWN INDICATION"}:
        return None
    if u in EXPLICIT_OBESITY_PTS:
        return "OBESITY"
    if u in EXPLICIT_T2D_PTS:
        return "T2D"
    if any(k in u for k in MASH_MASLD_SUBSTRINGS):
        return "MASH_MASLD"
    return "OTHER"


def classify_indication_broad(indi_pt: str) -> str | None:
    """Broad-proxy sensitivity indication dictionary (still excluding T1D, normal glucose, weight decreased, decreased appetite)."""
    u = (indi_pt or "").strip().upper()
    if not u or u in {"PRODUCT USED FOR UNKNOWN INDICATION", "DRUG USE FOR UNKNOWN INDICATION"}:
        return None
    if u not in BROAD_EXCLUDED_OBESITY_PTS and any(
        k in u for k in ("OBESITY", "OVERWEIGHT", "WEIGHT CONTROL", "WEIGHT MANAGEMENT", "WEIGHT REDUCTION", "BODY MASS INDEX INCREASED", "BARIATRIC")
    ):
        return "OBESITY"
    if not any(ex in u for ex in BROAD_EXCLUDED_T2D_SUBSTRINGS) and any(
        k in u for k in ("TYPE 2 DIABETES", "DIABETES MELLITUS", "GLYCATED HAEMOGLOBIN INCREASED", "GLYCOSYLATED HAEMOGLOBIN INCREASED", "HYPERGLYCAEMIA", "BLOOD GLUCOSE INCREASED", "INSULIN RESISTANCE")
    ):
        return "T2D"
    if any(k in u for k in MASH_MASLD_SUBSTRINGS):
        return "MASH_MASLD"
    return "OTHER"


def parse_faers_age_years(age_str: str, age_cod: str) -> float:
    """Convert official FAERS AGE + AGE_COD (DEC/YR/MON/WK/DY/HR) into years."""
    try:
        v = float(age_str)
    except (TypeError, ValueError):
        return np.nan
    c = (age_cod or "").strip().upper()
    if c == "YR":
        yr = v
    elif c == "DEC":
        yr = v * 10.0
    elif c == "MON":
        yr = v / 12.0
    elif c == "WK":
        yr = v / 52.1775
    elif c == "DY":
        yr = v / 365.25
    elif c == "HR":
        yr = v / 8766.0
    else:
        return np.nan
    return yr if 0.0 <= yr <= 110.0 else np.nan


def find_zip_member(z: zipfile.ZipFile, prefix: str) -> str | None:
    for name in z.namelist():
        bn = Path(name).name.upper()
        if bn.startswith(prefix.upper()) and bn.endswith(".TXT"):
            return name
    return None


# ---------------------------------------------------------------------------
# 1. Full Untruncated 2026 DailyMed FDA SPL Label Audit (Section-Scoped)
# ---------------------------------------------------------------------------
def audit_dailymed_labels() -> pd.DataFrame:
    ns = {"hl7": "urn:hl7-org:v3"}
    rows: list[dict[str, Any]] = []
    for label_key, setid, desc in DAILYMED_SPLS:
        xml_path = DM_DIR / f"{label_key}.xml"
        meta_path = DM_DIR / f"{label_key}.meta.json"
        if not xml_path.exists() or xml_path.stat().st_size < 10_000:
            url = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml"
            r = SESSION.get(url, timeout=60)
            r.raise_for_status()
            xml_path.write_bytes(r.content)
            time.sleep(0.20)
        if not meta_path.exists():
            mr = SESSION.get("https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json", params={"setid": setid}, timeout=30)
            mr.raise_for_status()
            mdata = (mr.json().get("data") or [{}])[0]
            meta_path.write_text(json.dumps(mdata, indent=2), encoding="utf-8")
            time.sleep(0.15)
        else:
            mdata = json.loads(meta_path.read_text(encoding="utf-8"))

        root = ET.parse(xml_path).getroot()
        eff_el = root.find("hl7:effectiveTime", ns)
        if eff_el is None:
            eff_el = root.find(".//hl7:effectiveTime", ns)
        eff_raw = eff_el.attrib.get("value", "") if eff_el is not None else ""
        eff_iso = f"{eff_raw[:4]}-{eff_raw[4:6]}-{eff_raw[6:8]}" if len(eff_raw) == 8 else eff_raw
        sid_el = root.find("hl7:setId", ns)
        root_setid_xml = sid_el.attrib.get("root", "") if sid_el is not None else ""
        ver_el = root.find("hl7:versionNumber", ns)
        xml_version = ver_el.attrib.get("value", "") if ver_el is not None else ""

        pub_raw = str(mdata.get("published_date", ""))
        try:
            pub_iso = dt.datetime.strptime(pub_raw, "%b %d, %Y").strftime("%Y-%m-%d")
        except ValueError:
            pub_iso = pub_raw

        full_txt = " ".join("".join(root.itertext()).split())

        # Collect all text per top-level LOINC section code (concatenate if split across subsections)
        sec_map: dict[str, list[str]] = defaultdict(list)
        for sec in root.findall(".//hl7:section", ns):
            c = sec.find("hl7:code", ns)
            code = c.attrib.get("code", "") if c is not None else ""
            if code in {"34066-1", "34067-9", "34070-3", "43685-7", "34084-4", "34073-7", "43683-2", "34090-1", "43682-4"}:
                sec_map[code].append(" ".join("".join(sec.itertext()).split()))

        def get_sec(code: str) -> str:
            return " ".join(sec_map.get(code, []))

        ind_txt = get_sec("34067-9")
        box_txt = get_sec("34066-1")
        contra_txt = get_sec("34070-3")
        warn_txt = get_sec("43685-7")
        ar_txt = get_sec("34084-4")
        ddi_txt = get_sec("34073-7")
        rmc_txt = get_sec("43683-2")
        clinpharm_txt = get_sec("34090-1") + " " + get_sec("43682-4")

        # Strictly section-scoped regulatory assertions
        has_mash = bool(re.search(r"metabolic dysfunction-associated steatohepatitis|\bMASH\b", ind_txt, re.I))
        has_naion_s5 = bool(re.search(r"non-arteritic anterior ischemic optic neuropathy|\bNAION\b", warn_txt, re.I))
        suicidal_removed_rmc = bool(re.search(r"Suicidal Behavior and Ideation.{0,60}Removed", rmc_txt, re.I))
        has_box_mtc = bool(re.search(r"thyroid C-cell tumors", box_txt, re.I))
        has_gallbladder_s5 = bool(re.search(r"cholelithiasis|gallbladder", warn_txt, re.I))
        has_ileus_s5_s6 = bool(re.search(r"\bileus\b", warn_txt + " " + ar_txt, re.I))
        has_aspiration_s5 = bool(re.search(r"pulmonary aspiration", warn_txt, re.I))
        has_hepatotox_dialh_s5 = bool(re.search(r"autoimmune-like hepatitis|DI-ALH|Hepatotoxicity", warn_txt, re.I))
        has_cyp2c8_ddi_s7 = bool(re.search(r"CYP2C8", ddi_txt, re.I))
        has_statin_cap_s7 = bool(re.search(r"Rosuvastatin and simvastatin.{0,60}20 mg", ddi_txt, re.I))

        m_cyc = re.search(
            r"No clinically significant differences in the pharmacokinetics of resmetirom were observed when used concomitantly with cyclosporine[^.]*\.",
            clinpharm_txt,
            re.I,
        )
        cyclosporine_pk_quote = m_cyc.group(0) if m_cyc else ""

        rows.append({
            "brand_label": label_key,
            "dailymed_setid": setid,
            "xml_root_setid": root_setid_xml,
            "spl_version": xml_version or str(mdata.get("spl_version", "")),
            "product_description": desc,
            "spl_effective_date": eff_iso,
            "dailymed_published_date": pub_iso,
            "xml_full_chars": len(full_txt),
            "boxed_warning_thyroid_c_cell": has_box_mtc,
            "section1_mash_f2_f3_indication": has_mash,
            "section4_contraindications_summary": contra_txt[:180],
            "section5_naion_warning_nov2026": has_naion_s5,
            "section5_suicidal_warning_removed_feb2026": suicidal_removed_rmc,
            "section5_gallbladder_cholelithiasis": has_gallbladder_s5,
            "section5_hepatotoxicity_dialh": has_hepatotox_dialh_s5,
            "section5_or_6_ileus": has_ileus_s5_s6,
            "section5_pulmonary_aspiration": has_aspiration_s5,
            "section7_cyp2c8_gemfibrozil_clopidogrel": has_cyp2c8_ddi_s7,
            "section7_statin_dose_caps_20mg_40mg": has_statin_cap_s7,
            "section12_3_cyclosporine_no_pk_diff": bool(m_cyc),
            "section12_3_cyclosporine_verbatim": cyclosporine_pk_quote,
        })

    df = pd.DataFrame(rows)
    w_row = df[df["brand_label"] == "WEGOVY"].iloc[0]
    z_row = df[df["brand_label"] == "ZEPBOUND"].iloc[0]
    m_row = df[df["brand_label"] == "MOUNJARO"].iloc[0]
    r_row = df[df["brand_label"] == "REZDIFFRA"].iloc[0]
    assert bool(w_row["section1_mash_f2_f3_indication"]) is True
    assert bool(w_row["section5_suicidal_warning_removed_feb2026"]) is True
    assert bool(w_row["section5_naion_warning_nov2026"]) is False
    assert bool(z_row["section5_naion_warning_nov2026"]) is True
    assert bool(m_row["section5_naion_warning_nov2026"]) is True
    assert bool(z_row["section5_suicidal_warning_removed_feb2026"]) is True
    assert bool(r_row["section1_mash_f2_f3_indication"]) is True
    assert bool(r_row["section5_hepatotoxicity_dialh"]) is True
    assert bool(r_row["section7_cyp2c8_gemfibrozil_clopidogrel"]) is True
    assert bool(r_row["section7_statin_dose_caps_20mg_40mg"]) is True
    assert bool(r_row["section12_3_cyclosporine_no_pk_diff"]) is True

    df.to_csv(BASE_DIR / "fda_incretin_mash_label_comparison.csv", index=False)
    print(f"Saved fda_incretin_mash_label_comparison.csv ({len(df)} full untruncated 2026 FDA SPL labels; chars {df['xml_full_chars'].min():,}-{df['xml_full_chars'].max():,})")
    return df


# ---------------------------------------------------------------------------
# 2. Official FDA FAERS Quarterly ASCII Streamer (2025Q3 - 2026Q3)
# ---------------------------------------------------------------------------
def ensure_faers_zips() -> list[Path]:
    paths: list[Path] = []
    for q in QUARTERS:
        p = FAERS_DIR / f"faers_ascii_{q}.zip"
        if not p.exists() or p.stat().st_size < 1_000_000:
            url = f"https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"
            print(f"Downloading {url} ...")
            r = SESSION.get(url, timeout=180, stream=True)
            r.raise_for_status()
            with open(p, "wb") as fh:
                for chunk in r.iter_content(chunk_size=1024 * 512):
                    if chunk:
                        fh.write(chunk)
        paths.append(p)
    return paths


def load_faers_cohorts(zip_paths: list[Path] | None = None, verbose: bool = True) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Production streaming FAERS ASCII reader accepting arbitrary quarterly ZIP paths (used in both production & unit tests)."""
    if zip_paths is None:
        zip_paths = ensure_faers_zips()

    # Pass 1: Gather all FDA DELETE caseids & deduplicate DEMO across quarters
    deleted_caseids: set[str] = set()
    raw_demo_rows = 0
    matched_deleted_cids: set[str] = set()
    removed_deleted_demo_rows = 0
    best_by_case: dict[str, tuple[tuple[int, int], tuple[str, str, str, str, str, str, str, str, str, str]]] = {}

    for zp in zip_paths:
        with zipfile.ZipFile(zp) as z:
            del_m = find_zip_member(z, "DELETE")
            if del_m:
                with z.open(del_m) as f:
                    for line in f:
                        cid = line.decode("utf-8", errors="replace").strip()
                        if cid and cid.isdigit():
                            deleted_caseids.add(cid)

    for zp in zip_paths:
        q_label = zp.stem.replace("faers_ascii_", "").upper()
        with zipfile.ZipFile(zp) as z:
            demo_m = find_zip_member(z, "DEMO")
            assert demo_m is not None
            with z.open(demo_m) as f:
                hdr = f.readline().decode("utf-8", errors="replace").rstrip("\r\n").lower().split("$")
                idx = {col: i for i, col in enumerate(hdr)}
                i_pid = idx["primaryid"]
                i_cid = idx["caseid"]
                i_ver = idx["caseversion"]
                i_fda = idx.get("fda_dt", -1)
                i_ifda = idx.get("init_fda_dt", -1)
                i_age = idx.get("age", -1)
                i_acod = idx.get("age_cod", -1)
                i_sex = idx.get("sex", -1)
                i_occp = idx.get("occp_cod", -1)
                i_rc = idx.get("reporter_country", -1)
                i_oc = idx.get("occr_country", -1)
                for line in f:
                    raw_demo_rows += 1
                    parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_ver:
                        continue
                    cid = parts[i_cid]
                    if cid in deleted_caseids:
                        matched_deleted_cids.add(cid)
                        removed_deleted_demo_rows += 1
                        continue
                    pid = parts[i_pid]
                    try:
                        key = (int(parts[i_ver]), int(pid))
                    except ValueError:
                        continue
                    prev = best_by_case.get(cid)
                    if prev is None or key > prev[0]:
                        rec = (
                            pid,
                            parts[i_fda] if 0 <= i_fda < len(parts) else "",
                            parts[i_ifda] if 0 <= i_ifda < len(parts) else "",
                            parts[i_age] if 0 <= i_age < len(parts) else "",
                            parts[i_acod] if 0 <= i_acod < len(parts) else "",
                            parts[i_sex] if 0 <= i_sex < len(parts) else "",
                            parts[i_occp] if 0 <= i_occp < len(parts) else "",
                            parts[i_rc] if 0 <= i_rc < len(parts) else "",
                            parts[i_oc] if 0 <= i_oc < len(parts) else "",
                            q_label,
                        )
                        best_by_case[cid] = (key, rec)

    valid_demo: dict[str, tuple[str, str, str, str, str, str, str, str, str, str]] = {
        rec[0]: rec for _, rec in best_by_case.values()
    }
    n_unique_cases = len(valid_demo)
    if verbose:
        print(
            f"FAERS DEMO: raw_rows={raw_demo_rows:,}, delete_file_unique_cids={len(deleted_caseids):,}, "
            f"matched_deleted_cids={len(matched_deleted_cids):,}, removed_deleted_demo_rows={removed_deleted_demo_rows:,}, "
            f"unique_dedup_cases={n_unique_cases:,}"
        )

    # Pass 2a: Identify target primaryids (Semaglutide, Tirzepatide, Resmetirom) using whole-token matching
    target_pids: set[str] = set()
    target_vocab = DRUG_TOKENS["SEMAGLUTIDE"] | DRUG_TOKENS["TIRZEPATIDE"] | DRUG_TOKENS["RESMETIROM"]
    for zp in zip_paths:
        with zipfile.ZipFile(zp) as z:
            drug_m = find_zip_member(z, "DRUG")
            assert drug_m is not None
            with z.open(drug_m) as f:
                hdr = f.readline().decode("utf-8", errors="replace").rstrip("\r\n").lower().split("$")
                idx = {col: i for i, col in enumerate(hdr)}
                i_pid = idx["primaryid"]
                i_dn = idx["drugname"]
                i_ai = idx.get("prod_ai", -1)
                for line in f:
                    parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_dn:
                        continue
                    pid = parts[i_pid]
                    if pid not in valid_demo:
                        continue
                    dn = parts[i_dn]
                    ai = parts[i_ai] if 0 <= i_ai < len(parts) else ""
                    toks = set(TOKEN_RE.findall(f"{dn} {ai}".upper()))
                    if toks & target_vocab:
                        target_pids.add(pid)

    if verbose:
        print(f"Identified {len(target_pids):,} unique deduplicated FAERS reports mentioning Semaglutide, Tirzepatide, or Resmetirom.")

    # Pass 2b: Full DRUG, INDI, REAC, OUTC, THER extraction strictly for target_pids
    pid_roles: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_target_seqs: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_all_drugs: dict[str, set[str]] = defaultdict(set)
    pid_codrugs: dict[str, set[str]] = defaultdict(set)
    pid_reacs: dict[str, set[str]] = defaultdict(set)
    pid_outcs: dict[str, set[str]] = defaultdict(set)
    pid_indis_strict_by_seq: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_indis_strict_all: dict[str, set[str]] = defaultdict(set)
    pid_indis_broad_by_seq: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_indis_broad_all: dict[str, set[str]] = defaultdict(set)
    pid_ther_by_seq: dict[str, list[tuple[str, str, str]]] = defaultdict(list)

    for zp in zip_paths:
        with zipfile.ZipFile(zp) as z:
            with z.open(find_zip_member(z, "DRUG")) as f:
                hdr = f.readline().decode("utf-8", errors="replace").rstrip("\r\n").lower().split("$")
                idx = {col: i for i, col in enumerate(hdr)}
                i_pid, i_seq, i_role, i_dn = idx["primaryid"], idx["drug_seq"], idx["role_cod"], idx["drugname"]
                i_ai = idx.get("prod_ai", -1)
                for line in f:
                    parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_dn:
                        continue
                    pid = parts[i_pid]
                    if pid not in target_pids:
                        continue
                    seq = parts[i_seq].strip()
                    role = parts[i_role].strip().upper()
                    dn = parts[i_dn].strip()
                    ai = parts[i_ai].strip() if 0 <= i_ai < len(parts) else ""
                    norm_name = (ai or dn).upper().strip()
                    if norm_name:
                        pid_all_drugs[pid].add(norm_name)
                    tags = match_drug_class(dn, ai)
                    for t in tags:
                        pid_roles[pid][t].add(role)
                        pid_codrugs[pid].add(t)
                        if t in {"SEMAGLUTIDE", "TIRZEPATIDE", "RESMETIROM"} and role == "PS":
                            pid_target_seqs[pid][t].add(seq)
                        if t == "RESMETIROM":
                            pid_target_seqs[pid]["RESMETIROM_ANY"].add(seq)

            with z.open(find_zip_member(z, "INDI")) as f:
                hdr = f.readline().decode("utf-8", errors="replace").rstrip("\r\n").lower().split("$")
                idx = {col: i for i, col in enumerate(hdr)}
                i_pid, i_seq, i_pt = idx["primaryid"], idx["indi_drug_seq"], idx["indi_pt"]
                for line in f:
                    parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_pt:
                        continue
                    pid = parts[i_pid]
                    if pid not in target_pids:
                        continue
                    seq = parts[i_seq].strip()
                    cat_s = classify_indication_strict(parts[i_pt])
                    if cat_s:
                        pid_indis_strict_by_seq[pid][seq].add(cat_s)
                        pid_indis_strict_all[pid].add(cat_s)
                    cat_b = classify_indication_broad(parts[i_pt])
                    if cat_b:
                        pid_indis_broad_by_seq[pid][seq].add(cat_b)
                        pid_indis_broad_all[pid].add(cat_b)

            with z.open(find_zip_member(z, "REAC")) as f:
                hdr = f.readline().decode("utf-8", errors="replace").rstrip("\r\n").lower().split("$")
                idx = {col: i for i, col in enumerate(hdr)}
                i_pid, i_pt = idx["primaryid"], idx["pt"]
                for line in f:
                    parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_pt:
                        continue
                    pid = parts[i_pid]
                    if pid in target_pids:
                        pid_reacs[pid].add(parts[i_pt].strip().upper())

            with z.open(find_zip_member(z, "OUTC")) as f:
                hdr = f.readline().decode("utf-8", errors="replace").rstrip("\r\n").lower().split("$")
                idx = {col: i for i, col in enumerate(hdr)}
                i_pid, i_oc = idx["primaryid"], idx["outc_cod"]
                for line in f:
                    parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_oc:
                        continue
                    pid = parts[i_pid]
                    if pid in target_pids:
                        pid_outcs[pid].add(parts[i_oc].strip().upper())

            with z.open(find_zip_member(z, "THER")) as f:
                hdr = f.readline().decode("utf-8", errors="replace").rstrip("\r\n").lower().split("$")
                idx = {col: i for i, col in enumerate(hdr)}
                i_pid, i_seq, i_st, i_en = idx["primaryid"], idx["dsg_drug_seq"], idx["start_dt"], idx["end_dt"]
                for line in f:
                    parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_en:
                        continue
                    pid = parts[i_pid]
                    if pid in target_pids:
                        pid_ther_by_seq[pid].append((parts[i_seq].strip(), parts[i_st].strip(), parts[i_en].strip()))

    records: list[dict[str, Any]] = []
    for pid in sorted(target_pids):
        _, fda_dt_s, init_fda_dt_s, age_s, age_c, sex, occp, rep_c, occ_c, q_lbl = valid_demo[pid]
        roles = pid_roles[pid]
        sema_ps = "PS" in roles.get("SEMAGLUTIDE", set())
        tirz_ps = "PS" in roles.get("TIRZEPATIDE", set())
        resm_ps = "PS" in roles.get("RESMETIROM", set())
        sema_any = "SEMAGLUTIDE" in roles
        tirz_any = "TIRZEPATIDE" in roles
        resm_any = "RESMETIROM" in roles

        def get_linked_indis(store: dict[str, dict[str, set[str]]], tkey: str) -> set[str]:
            out: set[str] = set()
            for seq in pid_target_seqs[pid].get(tkey, set()):
                out |= store[pid].get(seq, set())
            return out

        sema_ind_s = get_linked_indis(pid_indis_strict_by_seq, "SEMAGLUTIDE")
        tirz_ind_s = get_linked_indis(pid_indis_strict_by_seq, "TIRZEPATIDE")
        sema_ind_b = get_linked_indis(pid_indis_broad_by_seq, "SEMAGLUTIDE")
        tirz_ind_b = get_linked_indis(pid_indis_broad_by_seq, "TIRZEPATIDE")
        rep_ind_s = pid_indis_strict_all[pid]
        rep_ind_b = pid_indis_broad_all[pid]

        # Independent per-target-drug THER duration calculation (NEVER if/elif across co-reported drugs!)
        d_init_fda = parse_faers_date(init_fda_dt_s)
        d_fda_fb = parse_faers_date(fda_dt_s)

        def calc_drug_durs(seq_set: set[str]) -> tuple[float, float, float, int]:
            if not seq_set:
                return np.nan, np.nan, np.nan, 0
            s2e_list: list[int] = []
            s2init_list: list[int] = []
            s2any_list: list[int] = []
            used_fb = 0
            for dseq, sdt, edt in pid_ther_by_seq.get(pid, []):
                if dseq not in seq_set:
                    continue
                d_start = parse_faers_date(sdt)
                if d_start is None:
                    continue
                d_end = parse_faers_date(edt)
                if d_end is not None:
                    diff = (d_end - d_start).days
                    if 0 <= diff <= 3650:
                        s2e_list.append(diff)
                if d_init_fda is not None:
                    diff_i = (d_init_fda - d_start).days
                    if 0 <= diff_i <= 3650:
                        s2init_list.append(diff_i)
                        s2any_list.append(diff_i)
                elif d_fda_fb is not None:
                    diff_fb = (d_fda_fb - d_start).days
                    if 0 <= diff_fb <= 3650:
                        s2any_list.append(diff_fb)
                        used_fb = 1
            return (
                float(min(s2e_list)) if s2e_list else np.nan,
                float(min(s2init_list)) if s2init_list else np.nan,
                float(min(s2any_list)) if s2any_list else np.nan,
                used_fb,
            )

        sema_s2e, sema_s2init, sema_s2any, sema_fb = calc_drug_durs(pid_target_seqs[pid]["SEMAGLUTIDE"])
        tirz_s2e, tirz_s2init, tirz_s2any, tirz_fb = calc_drug_durs(pid_target_seqs[pid]["TIRZEPATIDE"])
        resm_s2e, resm_s2init, resm_s2any, resm_fb = calc_drug_durs(pid_target_seqs[pid]["RESMETIROM_ANY"])

        reacs = pid_reacs[pid]
        outcs = pid_outcs[pid]
        codrugs = pid_codrugs[pid]
        occp_u = occp.strip().upper()

        records.append({
            "primaryid": pid,
            "quarter": q_lbl,
            "sema_ps": sema_ps,
            "tirz_ps": tirz_ps,
            "resm_ps": resm_ps,
            "sema_any": sema_any,
            "tirz_any": tirz_any,
            "resm_any": resm_any,
            "age_yr": parse_faers_age_years(age_s, age_c),
            "sex_female": 1.0 if sex.upper() == "F" else (0.0 if sex.upper() == "M" else np.nan),
            "occp_cod": occp_u,
            "hcp_reporter": 1 if occp_u in HCP_OCCP_CODES else 0,
            "occr_country_cat": classify_country(occ_c),
            "reporter_country_cat": classify_country(rep_c),
            "n_total_drugs": len(pid_all_drugs[pid]),
            "hosp": 1 if "HO" in outcs else 0,
            "death": 1 if "DE" in outcs else 0,
            "serious_any": 1 if len(outcs) > 0 else 0,
            # Strict explicit drug-linked indications
            "sema_ind_obesity_strict": "OBESITY" in sema_ind_s,
            "sema_ind_t2d_strict": "T2D" in sema_ind_s,
            "tirz_ind_obesity_strict": "OBESITY" in tirz_ind_s,
            "tirz_ind_t2d_strict": "T2D" in tirz_ind_s,
            "rep_ind_obesity_strict": "OBESITY" in rep_ind_s,
            "rep_ind_t2d_strict": "T2D" in rep_ind_s,
            # Broad-proxy sensitivity drug-linked indications
            "sema_ind_obesity_broad": "OBESITY" in sema_ind_b,
            "sema_ind_t2d_broad": "T2D" in sema_ind_b,
            "tirz_ind_obesity_broad": "OBESITY" in tirz_ind_b,
            "tirz_ind_t2d_broad": "T2D" in tirz_ind_b,
            "rep_ind_obesity_broad": "OBESITY" in rep_ind_b,
            "rep_ind_t2d_broad": "T2D" in rep_ind_b,
            "rep_ind_mash": "MASH_MASLD" in rep_ind_s,
            # Co-medications (strict whole-token matched)
            "co_capped_statin": "CAPPED_STATIN" in codrugs,
            "co_clopidogrel": "CLOPIDOGREL" in codrugs,
            "co_gemfibrozil": "GEMFIBROZIL" in codrugs,
            "co_cyclosporine": "CYCLOSPORINE" in codrugs,
            "co_glp1ra": "ANY_GLP1RA" in codrugs,
            "co_levothyroxine": "NEGCTRL_LEVOTHYROXINE" in codrugs,
            "co_vitamind": "NEGCTRL_VITAMIND" in codrugs,
            "co_pantoprazole": "NEGCTRL_PANTOPRAZOLE" in codrugs,
            # Per-target-drug independent durations
            "dur_sema_s2e": sema_s2e,
            "dur_sema_s2init": sema_s2init,
            "dur_sema_s2any": sema_s2any,
            "dur_sema_fb": sema_fb,
            "dur_tirz_s2e": tirz_s2e,
            "dur_tirz_s2init": tirz_s2init,
            "dur_tirz_s2any": tirz_s2any,
            "dur_tirz_fb": tirz_fb,
            "dur_resm_s2e": resm_s2e,
            "dur_resm_s2init": resm_s2init,
            "dur_resm_s2any": resm_s2any,
            "dur_resm_fb": resm_fb,
            # Pure MedDRA PTs (exact uppercase MedDRA PT matches)
            "pt_optic_ischaemic_neuropathy": "OPTIC ISCHAEMIC NEUROPATHY" in reacs,
            "pt_pancreatitis_acute": "PANCREATITIS ACUTE" in reacs,
            "pt_cholelithiasis": "CHOLELITHIASIS" in reacs,
            "pt_impaired_gastric_emptying": "IMPAIRED GASTRIC EMPTYING" in reacs,
            "pt_ileus": "ILEUS" in reacs,
            "pt_suicidal_ideation": "SUICIDAL IDEATION" in reacs,
            "pt_medullary_thyroid_cancer": "MEDULLARY THYROID CANCER" in reacs,
            "pt_injection_site_reaction": "INJECTION SITE REACTION" in reacs,
            "pt_hypoglycaemia": "HYPOGLYCAEMIA" in reacs,
            "pt_acute_kidney_injury": "ACUTE KIDNEY INJURY" in reacs,
            "pt_pruritus": "PRURITUS" in reacs,
            "pt_diarrhoea": "DIARRHOEA" in reacs,
            "pt_nausea": "NAUSEA" in reacs,
            "pt_dili": "DRUG-INDUCED LIVER INJURY" in reacs,
            "pt_hepatic_cirrhosis": "HEPATIC CIRRHOSIS" in reacs,
            "pt_alt_increased": "ALANINE AMINOTRANSFERASE INCREASED" in reacs,
            "pt_ast_increased": "ASPARTATE AMINOTRANSFERASE INCREASED" in reacs,
            "pt_hepatic_enzyme_inc": "HEPATIC ENZYME INCREASED" in reacs,
            "pt_myalgia": "MYALGIA" in reacs,
            # Explicitly separated Composite Clusters
            "comp_optic_ischaemic_cluster": bool(reacs & {
                "OPTIC ISCHAEMIC NEUROPATHY", "ISCHAEMIC OPTIC NEUROPATHY",
                "NON-ARTERITIC ISCHAEMIC OPTIC NEUROPATHY", "OPTIC NERVE INFARCTION",
                "ANTERIOR ISCHAEMIC OPTIC NEUROPATHY",
            }),
            "comp_pancreatitis": bool(reacs & {
                "PANCREATITIS", "PANCREATITIS ACUTE", "PANCREATITIS NECROTISING",
                "HAEMORRHAGIC PANCREATITIS", "OBSTRUCTIVE PANCREATITIS",
            }),
            "comp_gallbladder_biliary": bool(reacs & {
                "CHOLELITHIASIS", "CHOLECYSTITIS", "CHOLECYSTITIS ACUTE",
                "BILIARY COLIC", "CHOLECYSTECTOMY", "BILE DUCT STONE", "CHOLELITHIASIS OBSTRUCTIVE",
            }),
            "comp_severe_gi_motility": bool(reacs & {
                "IMPAIRED GASTRIC EMPTYING", "GASTROPARESIS", "DIABETIC GASTROPARESIS",
                "ILEUS", "ILEUS PARALYTIC", "INTESTINAL OBSTRUCTION", "SMALL INTESTINAL OBSTRUCTION", "SUBILEUS",
            }),
            "comp_injection_site_any": any(pt.startswith("INJECTION SITE ") for pt in reacs),
            "comp_hepatobiliary_dili": bool(reacs & {
                "DRUG-INDUCED LIVER INJURY", "SUSPECTED DRUG-INDUCED LIVER INJURY", "HEPATOTOXICITY",
                "AUTOIMMUNE HEPATITIS", "HEPATITIS", "HEPATITIS ACUTE", "HEPATIC FAILURE",
                "HEPATIC ENZYME INCREASED", "LIVER FUNCTION TEST INCREASED", "LIVER FUNCTION TEST ABNORMAL",
                "TRANSAMINASES INCREASED", "ALANINE AMINOTRANSFERASE INCREASED", "ASPARTATE AMINOTRANSFERASE INCREASED",
                "BLOOD BILIRUBIN INCREASED", "JAUNDICE", "HEPATIC CIRRHOSIS", "LIVER INJURY",
            }),
            "comp_myopathy_rhabdo": bool(reacs & MYOPATHY_CLUSTER_PTS),
            "comp_gi_intolerance": bool(reacs & {
                "DIARRHOEA", "NAUSEA", "VOMITING", "ABDOMINAL PAIN", "ABDOMINAL PAIN UPPER", "ABDOMINAL DISCOMFORT",
            }),
        })

    df = pd.DataFrame(records)
    summary = {
        "raw_demo_rows": raw_demo_rows,
        "fda_delete_file_unique_caseids": len(deleted_caseids),
        "demo_matched_deleted_caseids": len(matched_deleted_cids),
        "demo_removed_deleted_rows": removed_deleted_demo_rows,
        "unique_dedup_faers_cases": n_unique_cases,
        "target_cases_total": len(df),
    }
    return df, summary


# ---------------------------------------------------------------------------
# Embedded Unit-Test Suite (Including Production Streaming ZIP Fixture!)
# ---------------------------------------------------------------------------
def run_unit_tests() -> None:
    # 1. OpenFDA error handler precision
    assert parse_openfda_count_response(200, {"meta": {"results": {"total": 42}}}, "test") == 42
    assert parse_openfda_count_response(404, {"error": {"code": "NOT_FOUND", "message": "No matches found!"}}, "test") == 0
    for code, body in [
        (404, {"error": {"code": "ENDPOINT_NOT_FOUND", "message": "Bad path"}}),
        (429, {"error": {"code": "OVER_RATE_LIMIT", "message": "Too many requests"}}),
        (200, {"meta": {"results": {}}}),
    ]:
        raised = False
        try:
            parse_openfda_count_response(code, body, "test")
        except RuntimeError:
            raised = True
        assert raised, f"Expected RuntimeError for status={code}, body={body}"

    # 2. Whole-token drug matching (explicit negative tests for CLOPIDOGREL / PLAVIX -> GEMFIBROZIL, positive for FOUNDAYO/ORFORGLIPRON)
    assert "GEMFIBROZIL" not in match_drug_class("CLOPIDOGREL", "CLOPIDOGREL BISULFATE"), "Substring bug: CLOPIDOGREL matched GEMFIBROZIL!"
    assert "GEMFIBROZIL" not in match_drug_class("PLAVIX", "CLOPIDOGREL BISULFATE"), "Substring bug: PLAVIX matched GEMFIBROZIL!"
    assert "CLOPIDOGREL" in match_drug_class("CLOPIDOGREL", "CLOPIDOGREL BISULFATE")
    assert "CLOPIDOGREL" in match_drug_class("PLAVIX", "CLOPIDOGREL BISULFATE")
    assert "GEMFIBROZIL" in match_drug_class("GEMFIBROZIL", "GEMFIBROZIL")
    assert "GEMFIBROZIL" in match_drug_class("LOPID", "GEMFIBROZIL")
    assert "ANY_GLP1RA" in match_drug_class("FOUNDAYO", "ORFORGLIPRON CALCIUM")
    assert "ANY_GLP1RA" in match_drug_class("ORFORGLIPRON", "")

    # 3. Strict explicit indication PT dictionary negative & positive tests
    assert classify_indication_strict("Type 2 diabetes mellitus") == "T2D"
    assert classify_indication_strict("Diabetes mellitus non-insulin-dependent") == "T2D"
    for bad_t2d in ("Type 1 diabetes mellitus", "Diabetes mellitus", "Glucose tolerance impaired", "Blood glucose normal", "Hyperglycaemia"):
        assert classify_indication_strict(bad_t2d) != "T2D", f"Strict T2D wrongly accepted: {bad_t2d}"
    assert classify_indication_strict("Obesity") == "OBESITY"
    assert classify_indication_strict("Weight control") == "OBESITY"
    assert classify_indication_strict("Overweight") == "OBESITY"
    for bad_ob in ("Weight decreased", "Decreased appetite", "Body mass index increased"):
        assert classify_indication_strict(bad_ob) != "OBESITY", f"Strict Obesity wrongly accepted: {bad_ob}"

    # 4. 4-category country classifier preserving ISO-2 'NA' (Namibia) + age unit 'HR'
    assert classify_country("US") == "US"
    assert classify_country("NA") == "Known_NonUS", "ISO-2 'NA' (Namibia) wrongly treated as missing!"
    assert classify_country("GB") == "Known_NonUS"
    assert classify_country("") == "Unknown_Missing"
    assert classify_country("COUNTRY NOT SPECIFIED") == "Unknown_Missing"
    assert classify_country("XYZ_BAD") == "Invalid_Code"
    assert abs(parse_faers_age_years("8766", "HR") - 1.0) < 1e-6

    # 5. Production streaming multi-quarter ZIP fixture end-to-end test
    with tempfile.TemporaryDirectory() as tmpdir:
        tp = Path(tmpdir)
        z1 = tp / "faers_ascii_2025q3.zip"
        z2 = tp / "faers_ascii_2025q4.zip"

        with zipfile.ZipFile(z1, "w") as z:
            z.writestr("ASCII/DEMO25Q3.txt", "\n".join([
                "primaryid$caseid$caseversion$fda_dt$init_fda_dt$age$age_cod$sex$occp_cod$reporter_country$occr_country",
                "1001$100$1$20250715$20250715$50$YR$F$MD$US$US",
                "2001$200$1$20250801$20250801$60$YR$M$PH$DE$DE",
                "3001$300$1$20250901$20250901$45$YR$F$CN$NA$NA",
            ]) + "\n")
            z.writestr("ASCII/DRUG25Q3.txt", "\n".join([
                "primaryid$drug_seq$role_cod$drugname$prod_ai",
                "1001$1$PS$OZEMPIC$SEMAGLUTIDE",
                "2001$1$PS$MOUNJARO$TIRZEPATIDE",
                "3001$1$PS$REZDIFFRA$RESMETIROM",
                "3001$2$C$PLAVIX$CLOPIDOGREL BISULFATE",
                "3001$3$C$FOUNDAYO$ORFORGLIPRON CALCIUM",
                "3001$4$PS$WEGOVY$SEMAGLUTIDE",
            ]) + "\n")
            z.writestr("ASCII/INDI25Q3.txt", "\n".join([
                "primaryid$indi_drug_seq$indi_pt",
                "1001$1$Type 2 diabetes mellitus",
                "2001$1$Obesity",
                "3001$1$Non-alcoholic steatohepatitis",
                "3001$4$Weight decreased",
            ]) + "\n")
            z.writestr("ASCII/REAC25Q3.txt", "\n".join([
                "primaryid$pt",
                "1001$Optic ischaemic neuropathy",
                "2001$Myalgia",
                "3001$Pruritus",
            ]) + "\n")
            z.writestr("ASCII/OUTC25Q3.txt", "primaryid$outc_cod\n1001$HO\n")
            z.writestr("ASCII/THER25Q3.txt", "\n".join([
                "primaryid$dsg_drug_seq$start_dt$end_dt",
                "3001$1$20250801$20250820",  # Resmetirom: 19d start-to-stop, 31d start-to-INIT_FDA_DT
                "3001$4$20250101$20250601",  # Semaglutide: 151d start-to-stop, 243d start-to-INIT_FDA_DT
            ]) + "\n")

        with zipfile.ZipFile(z2, "w") as z:
            z.writestr("DELETED/DELETE25Q4.txt", "200\n999999\n")
            z.writestr("ASCII/DEMO25Q4.txt", "\n".join([
                "primaryid$caseid$caseversion$fda_dt$init_fda_dt$age$age_cod$sex$occp_cod$reporter_country$occr_country",
                "1002$100$2$20251101$20250715$50$YR$F$MD$US$US",
            ]) + "\n")
            z.writestr("ASCII/DRUG25Q4.txt", "\n".join([
                "primaryid$drug_seq$role_cod$drugname$prod_ai",
                "1002$1$PS$OZEMPIC$SEMAGLUTIDE",
                "1002$2$C$LOPID$GEMFIBROZIL",
            ]) + "\n")
            z.writestr("ASCII/INDI25Q4.txt", "primaryid$indi_drug_seq$indi_pt\n1002$1$Type 2 diabetes mellitus\n")
            z.writestr("ASCII/REAC25Q4.txt", "primaryid$pt\n1002$Optic ischaemic neuropathy\n")
            z.writestr("ASCII/OUTC25Q4.txt", "primaryid$outc_cod\n1002$HO\n")
            z.writestr("ASCII/THER25Q4.txt", "primaryid$dsg_drug_seq$start_dt$end_dt\n1002$1$20250115$20250316\n")

        tdf, tsum = load_faers_cohorts(zip_paths=[z1, z2], verbose=False)
        assert tsum["fda_delete_file_unique_caseids"] == 2
        assert tsum["demo_matched_deleted_caseids"] == 1
        assert tsum["demo_removed_deleted_rows"] == 1
        assert tsum["unique_dedup_faers_cases"] == 2
        assert set(tdf["primaryid"].tolist()) == {"1002", "3001"}

        r1002 = tdf[tdf["primaryid"] == "1002"].iloc[0]
        r3001 = tdf[tdf["primaryid"] == "3001"].iloc[0]
        assert bool(r1002["co_gemfibrozil"]) is True
        assert bool(r3001["co_clopidogrel"]) is True
        assert bool(r3001["co_gemfibrozil"]) is False, "Production ZIP fixture failed: PLAVIX/CLOPIDOGREL set co_gemfibrozil=True!"
        assert bool(r3001["co_glp1ra"]) is True, "Production ZIP fixture failed: FOUNDAYO/ORFORGLIPRON did not set co_glp1ra=True!"
        assert r3001["occr_country_cat"] == "Known_NonUS", "Production ZIP fixture failed: Namibia 'NA' misclassified!"
        assert bool(r3001["sema_ind_obesity_strict"]) is False, "Weight decreased wrongly triggered strict obesity!"
        # Independent per-drug THER duration verification on dual-drug case 3001
        assert r3001["dur_resm_s2e"] == 19.0 and r3001["dur_resm_s2init"] == 31.0
        assert r3001["dur_sema_s2e"] == 151.0 and r3001["dur_sema_s2init"] == 243.0
        assert r1002["dur_sema_s2e"] == 60.0 and r1002["dur_sema_s2init"] == 181.0

    print("[PASS] All embedded FAERS unit tests (including production ZIP fixture, CLOPIDOGREL/PLAVIX negative gemfibrozil, FOUNDAYO/ORFORGLIPRON positive GLP-1RA, independent per-drug THER, Namibia ISO-2 'NA', and strict indication checks) passed.")


# ---------------------------------------------------------------------------
# Statistical Helpers (Exact 2-Sided Fisher + Woolf/Haldane OR + Tight Binomial IRLS)
# ---------------------------------------------------------------------------
def fisher_or_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float]:
    """2x2 [[a, b], [c, d]] where a=case_ev, b=case_nonev, c=ctrl_ev, d=ctrl_nonev.

    Exact two-sided Fisher p-value; Woolf log-Wald 95% CI with Haldane-Anscombe +0.5
    correction applied ONLY when any cell is zero.
    """
    _, p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    or_val = (aa * dd) / (bb * cc)
    se_log = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(or_val) - 1.95996398454 * se_log)
    hi = math.exp(math.log(or_val) + 1.95996398454 * se_log)
    return or_val, lo, hi, float(p)


def run_logit_model(
    df_sub: pd.DataFrame,
    outcome_col: str,
    exposure_col: str,
    covariates: list[str],
) -> dict[str, Any]:
    """Tightly converged binomial IRLS (exact Newton-Raphson for canonical logit link, tol=1e-10).

    Explicitly records all retained and dropped covariates (including missingness indicators)
    and asserts max logistic log-likelihood score gradient norm < 1e-6 for converged models.
    """
    cols = [outcome_col, exposure_col] + covariates
    d = df_sub[cols].copy()
    if "age_yr" in covariates:
        d["age_missing"] = d["age_yr"].isna().astype(float)
        med_age = float(d["age_yr"].median()) if d["age_yr"].notna().any() else 55.0
        d["age_yr"] = (d["age_yr"].fillna(med_age) - med_age) / 10.0  # per 10 years
    if "sex_female" in covariates:
        d["sex_missing"] = d["sex_female"].isna().astype(float)
        d["sex_female"] = d["sex_female"].fillna(0.0)
    if "other_drugs" in covariates:
        d["other_drugs"] = np.log1p(d["other_drugs"].astype(float))

    y = d[outcome_col].astype(int)
    exp_s = d[exposure_col].astype(int)
    a_exp = int(((exp_s == 1) & (y == 1)).sum())
    c_unexp = int(((exp_s == 0) & (y == 1)).sum())
    if a_exp == 0 or c_unexp == 0 or y.sum() < 5 or (len(y) - y.sum()) < 5:
        return {
            "converged": False, "n_model": int(len(d)), "n_events": int(y.sum()),
            "adj_or": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p_val": np.nan,
            "retained_covariates": "", "dropped_covariates": ",".join(covariates),
            "max_grad_norm": np.nan, "solver": "IRLS_Binomial_tol1e-10",
            "note": "Separation/sparse cell (zero events in one arm); use exact Fisher OR",
        }

    X_cols = [exposure_col]
    dropped: list[str] = []
    for c in d.columns:
        if c in (outcome_col, exposure_col):
            continue
        if d[c].nunique(dropna=True) <= 1:
            dropped.append(f"{c}(const)")
            continue
        if set(d[c].dropna().unique()).issubset({0.0, 1.0}):
            ev1 = int(((d[c] == 1.0) & (y == 1)).sum())
            ev0 = int(((d[c] == 0.0) & (y == 1)).sum())
            if ev1 == 0 or ev0 == 0:
                dropped.append(f"{c}(sep)")
                continue
        X_cols.append(c)

    X = sm.add_constant(d[X_cols].astype(float), has_constant="add")
    try:
        res = sm.GLM(y.to_numpy(dtype=float), X, family=sm.families.Binomial()).fit(tol=1e-10, maxiter=200)
        mu = np.asarray(res.mu, dtype=float)
        grad = X.to_numpy(dtype=float).T @ (y.to_numpy(dtype=float) - mu)
        max_grad = float(np.max(np.abs(grad)))
        conv = bool(res.converged) and (max_grad < 1e-6)
        assert conv, f"IRLS non-convergence or loose gradient ({max_grad:.2e}) for {outcome_col} ~ {exposure_col}"
        beta = float(res.params[exposure_col])
        se = float(res.bse[exposure_col])
        pval = float(res.pvalues[exposure_col])
        or_v = math.exp(beta)
        lo = math.exp(beta - 1.95996398454 * se)
        hi = math.exp(beta + 1.95996398454 * se)
        return {
            "converged": conv,
            "n_model": int(len(d)),
            "n_events": int(y.sum()),
            "adj_or": round(or_v, 3),
            "ci_lo": round(lo, 3),
            "ci_hi": round(hi, 3),
            "p_val": pval,
            "retained_covariates": ",".join(c for c in X_cols if c != exposure_col),
            "dropped_covariates": ",".join(dropped) if dropped else "None",
            "max_grad_norm": float(f"{max_grad:.3e}"),
            "solver": "IRLS_Binomial_tol1e-10",
            "note": "OK (IRLS converged, max|grad|<1e-6)",
        }
    except Exception as exc:
        return {
            "converged": False, "n_model": int(len(d)), "n_events": int(y.sum()),
            "adj_or": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p_val": np.nan,
            "retained_covariates": ",".join(c for c in X_cols if c != exposure_col),
            "dropped_covariates": ",".join(dropped) if dropped else "None",
            "max_grad_norm": np.nan, "solver": "IRLS_Binomial_tol1e-10",
            "note": f"Fit failed: {type(exc).__name__}: {exc}",
        }


# ---------------------------------------------------------------------------
# 3. Execute Analyses & Export Tracked CSVs
# ---------------------------------------------------------------------------
def run_all_analyses(df: pd.DataFrame, meta_summary: dict[str, Any]) -> None:
    n_dual_ps = int((df["sema_ps"] & df["tirz_ps"]).sum())
    h2h_base = df[(df["sema_ps"] ^ df["tirz_ps"])].copy()
    h2h_base["is_sema"] = h2h_base["sema_ps"].astype(int)
    h2h_base["other_drugs"] = np.maximum(0, h2h_base["n_total_drugs"] - 1)
    h2h_base["us_reporter"] = (h2h_base["reporter_country_cat"] == "US").astype(int)
    h2h_base["us_occr"] = (h2h_base["occr_country_cat"] == "US").astype(int)

    print(f"\nHead-to-Head PS Cohort: Semaglutide PS={int(h2h_base['is_sema'].sum()):,}, Tirzepatide PS={int((1 - h2h_base['is_sema']).sum()):,} (excluded {n_dual_ps} dual-PS reports)")
    for drug_lbl, sub in [("Semaglutide_PS", h2h_base[h2h_base["is_sema"] == 1]), ("Tirzepatide_PS", h2h_base[h2h_base["is_sema"] == 0])]:
        occ_c = sub["occr_country_cat"].value_counts().to_dict()
        rep_c = sub["reporter_country_cat"].value_counts().to_dict()
        print(f"  {drug_lbl}: OCCR_COUNTRY={occ_c} | REPORTER_COUNTRY={rep_c} | Gemfibrozil={int(sub['co_gemfibrozil'].sum())}")

    # Strict Explicit vs Broad-Proxy Drug-Linked Indication Masks
    def mask_ob_strict(d: pd.DataFrame) -> pd.Series:
        return ((d["is_sema"] == 1) & d["sema_ind_obesity_strict"] & (~d["sema_ind_t2d_strict"])) | (
            (d["is_sema"] == 0) & d["tirz_ind_obesity_strict"] & (~d["tirz_ind_t2d_strict"])
        )

    def mask_t2d_strict(d: pd.DataFrame) -> pd.Series:
        return ((d["is_sema"] == 1) & d["sema_ind_t2d_strict"] & (~d["sema_ind_obesity_strict"])) | (
            (d["is_sema"] == 0) & d["tirz_ind_t2d_strict"] & (~d["tirz_ind_obesity_strict"])
        )

    def mask_ob_broad(d: pd.DataFrame) -> pd.Series:
        return ((d["is_sema"] == 1) & d["sema_ind_obesity_broad"] & (~d["sema_ind_t2d_broad"])) | (
            (d["is_sema"] == 0) & d["tirz_ind_obesity_broad"] & (~d["tirz_ind_t2d_broad"])
        )

    def mask_t2d_broad(d: pd.DataFrame) -> pd.Series:
        return ((d["is_sema"] == 1) & d["sema_ind_t2d_broad"] & (~d["sema_ind_obesity_broad"])) | (
            (d["is_sema"] == 0) & d["tirz_ind_t2d_broad"] & (~d["tirz_ind_obesity_broad"])
        )

    def mask_ob_rep_strict(d: pd.DataFrame) -> pd.Series:
        return d["rep_ind_obesity_strict"] & (~d["rep_ind_t2d_strict"])

    strata: list[tuple[str, pd.DataFrame]] = [
        ("Global_PS_All", h2h_base),
        ("Obesity_DrugLinked_PS", h2h_base[mask_ob_strict(h2h_base)]),
        ("T2D_DrugLinked_PS", h2h_base[mask_t2d_strict(h2h_base)]),
        ("US_OccurCountry_PS", h2h_base[h2h_base["occr_country_cat"] == "US"]),
        ("US_ReporterCountry_PS", h2h_base[h2h_base["reporter_country_cat"] == "US"]),
        ("NonUS_ReporterCountry_PS", h2h_base[h2h_base["reporter_country_cat"] == "Known_NonUS"]),
        ("HCP_Only_PS", h2h_base[h2h_base["hcp_reporter"] == 1]),
        ("NonHCP_Missing_PS", h2h_base[h2h_base["hcp_reporter"] == 0]),
        ("Obesity_BroadProxy_Sensitivity", h2h_base[mask_ob_broad(h2h_base)]),
        ("T2D_BroadProxy_Sensitivity", h2h_base[mask_t2d_broad(h2h_base)]),
        ("Obesity_ReportLevel_Sensitivity", h2h_base[mask_ob_rep_strict(h2h_base)]),
    ]

    h2h_endpoints: list[tuple[str, str, str]] = [
        ("pt_optic_ischaemic_neuropathy", "Optic ischaemic neuropathy", "Pure_PT"),
        ("pt_pancreatitis_acute", "Pancreatitis acute", "Pure_PT"),
        ("pt_cholelithiasis", "Cholelithiasis", "Pure_PT"),
        ("pt_impaired_gastric_emptying", "Impaired gastric emptying", "Pure_PT"),
        ("pt_ileus", "Ileus", "Pure_PT"),
        ("pt_suicidal_ideation", "Suicidal ideation", "Pure_PT"),
        ("pt_medullary_thyroid_cancer", "Medullary thyroid cancer", "Pure_PT"),
        ("pt_injection_site_reaction", "Injection site reaction", "Pure_PT"),
        ("pt_hypoglycaemia", "Hypoglycaemia", "Pure_PT"),
        ("pt_acute_kidney_injury", "Acute kidney injury", "Pure_PT"),
        ("comp_optic_ischaemic_cluster", "[Composite] Optic ischaemic / NAION cluster", "Composite_Cluster"),
        ("comp_pancreatitis", "[Composite] Pancreatitis (all acute/necrotising)", "Composite_Cluster"),
        ("comp_gallbladder_biliary", "[Composite] Gallbladder / Biliary disease", "Composite_Cluster"),
        ("comp_severe_gi_motility", "[Composite] Severe GI motility (gastroparesis/ileus/obstruction)", "Composite_Cluster"),
        ("comp_injection_site_any", "[Composite] Any injection site reaction", "Composite_Cluster"),
        ("hosp", "[Outcome] Hospitalization (HO)", "Outcome_Severity"),
    ]

    res_rows: list[dict[str, Any]] = []
    for s_name, s_df in strata:
        sema_d = s_df[s_df["is_sema"] == 1]
        tirz_d = s_df[s_df["is_sema"] == 0]
        n_sema, n_tirz = len(sema_d), len(tirz_d)
        tmp_rows: list[dict[str, Any]] = []
        for col, lbl, etype in h2h_endpoints:
            a = int(sema_d[col].sum())
            b = n_sema - a
            c = int(tirz_d[col].sum())
            d = n_tirz - c
            or_v, lo, hi, p = fisher_or_ci(a, b, c, d)
            p_sema = (a / n_sema * 100.0) if n_sema else 0.0
            p_tirz = (c / n_tirz * 100.0) if n_tirz else 0.0
            pr_ratio = (p_sema / p_tirz) if p_tirz > 0 else np.nan
            tmp_rows.append({
                "analysis_block": "HeadToHead_Sema_vs_Tirz",
                "stratum": s_name,
                "endpoint_col": col,
                "endpoint_label": lbl,
                "endpoint_type": etype,
                "case_group": "Semaglutide_PS",
                "ctrl_group": "Tirzepatide_PS",
                "n_case_events": a,
                "n_case_total": n_sema,
                "case_pct": round(p_sema, 3),
                "n_ctrl_events": c,
                "n_ctrl_total": n_tirz,
                "ctrl_pct": round(p_tirz, 3),
                "proportion_ratio": round(pr_ratio, 3) if not math.isnan(pr_ratio) else np.nan,
                "fisher_or": round(or_v, 3),
                "ci_lo": round(lo, 3),
                "ci_hi": round(hi, 3),
                "fisher_p": p,
                "meta_faers_dedup_total": meta_summary["unique_dedup_faers_cases"],
                "excluded_dual_ps": n_dual_ps,
            })
        tdf = pd.DataFrame(tmp_rows)
        tdf["bh_q"] = multipletests(tdf["fisher_p"].to_numpy(dtype=float), method="fdr_bh")[1]
        res_rows.extend(tdf.to_dict("records"))

    # Resmetirom (REZDIFFRA) Real-World Profile (PS & Any-Role)
    resm_ps_df = df[df["resm_ps"]].copy()
    resm_any_df = df[df["resm_any"]].copy()
    print(f"\nResmetirom (REZDIFFRA) 2025Q3-2026Q3: PS={len(resm_ps_df):,}, Any-Role={len(resm_any_df):,}")
    for lbl, sub in [("Resmetirom_PS", resm_ps_df), ("Resmetirom_AnyRole", resm_any_df)]:
        print(
            f"  {lbl}: OCCR={sub['occr_country_cat'].value_counts().to_dict()} | REP={sub['reporter_country_cat'].value_counts().to_dict()} | "
            f"Hosp={int(sub['hosp'].sum())} | Death={int(sub['death'].sum())} | Gemfibrozil={int(sub['co_gemfibrozil'].sum())} | "
            f"GLP1RA={int(sub['co_glp1ra'].sum())} | Cyclosporine={int(sub['co_cyclosporine'].sum())}"
        )

    # Save exact cohort, 4-category country, and 3-tier DELETE forensic audit CSV
    audit_cohorts = []
    for clbl, sub in [
        ("Semaglutide_PS", h2h_base[h2h_base["is_sema"] == 1]),
        ("Tirzepatide_PS", h2h_base[h2h_base["is_sema"] == 0]),
        ("Resmetirom_PS", resm_ps_df),
        ("Resmetirom_AnyRole", resm_any_df),
    ]:
        oc = sub["occr_country_cat"].value_counts()
        rc = sub["reporter_country_cat"].value_counts()
        audit_cohorts.append({
            "cohort": clbl,
            "n_dedup_reports": len(sub),
            "occr_US": int(oc.get("US", 0)),
            "occr_Known_NonUS": int(oc.get("Known_NonUS", 0)),
            "occr_Unknown_Missing": int(oc.get("Unknown_Missing", 0)),
            "occr_Invalid_Code": int(oc.get("Invalid_Code", 0)),
            "occr_Unknown_pct": round(oc.get("Unknown_Missing", 0) / max(1, len(sub)) * 100.0, 2),
            "reporter_US": int(rc.get("US", 0)),
            "reporter_Known_NonUS": int(rc.get("Known_NonUS", 0)),
            "reporter_Unknown_Missing": int(rc.get("Unknown_Missing", 0)),
            "reporter_Invalid_Code": int(rc.get("Invalid_Code", 0)),
            "hcp_md_ph_hp_n": int(sub["hcp_reporter"].sum()),
            "hcp_md_ph_hp_pct": round(sub["hcp_reporter"].mean() * 100.0, 2),
            "hosp_n": int(sub["hosp"].sum()),
            "hosp_pct": round(sub["hosp"].mean() * 100.0, 2),
            "death_n": int(sub["death"].sum()),
            "death_pct": round(sub["death"].mean() * 100.0, 2),
            "co_gemfibrozil_n": int(sub["co_gemfibrozil"].sum()),
            "co_glp1ra_n": int(sub["co_glp1ra"].sum()),
            "co_cyclosporine_n": int(sub["co_cyclosporine"].sum()),
            "raw_faers_demo_rows": meta_summary["raw_demo_rows"],
            "fda_delete_file_unique_caseids": meta_summary["fda_delete_file_unique_caseids"],
            "demo_matched_deleted_caseids": meta_summary["demo_matched_deleted_caseids"],
            "demo_removed_deleted_rows": meta_summary["demo_removed_deleted_rows"],
            "unique_dedup_faers_total": meta_summary["unique_dedup_faers_cases"],
            "excluded_dual_ps_sema_tirz": n_dual_ps,
        })
    pd.DataFrame(audit_cohorts).to_csv(BASE_DIR / "faers_incretin_cohort_audit.csv", index=False)
    print("Saved faers_incretin_cohort_audit.csv")

    resm_endpoints: list[tuple[str, str, str]] = [
        ("pt_diarrhoea", "Diarrhoea", "Pure_PT"),
        ("pt_nausea", "Nausea", "Pure_PT"),
        ("pt_pruritus", "Pruritus", "Pure_PT"),
        ("pt_cholelithiasis", "Cholelithiasis", "Pure_PT"),
        ("pt_dili", "Drug-induced liver injury", "Pure_PT"),
        ("pt_hepatic_cirrhosis", "Hepatic cirrhosis", "Pure_PT"),
        ("pt_alt_increased", "Alanine aminotransferase increased", "Pure_PT"),
        ("pt_ast_increased", "Aspartate aminotransferase increased", "Pure_PT"),
        ("pt_hepatic_enzyme_inc", "Hepatic enzyme increased", "Pure_PT"),
        ("pt_myalgia", "Myalgia", "Pure_PT"),
        ("comp_hepatobiliary_dili", "[Composite] Hepatobiliary / DILI", "Composite_Cluster"),
        ("comp_gallbladder_biliary", "[Composite] Gallbladder / Biliary disease", "Composite_Cluster"),
        ("comp_myopathy_rhabdo", "[Composite] Myopathy / Myalgia / Rhabdo", "Composite_Cluster"),
        ("comp_gi_intolerance", "[Composite] GI intolerance", "Composite_Cluster"),
        ("hosp", "[Outcome] Hospitalization (HO)", "Outcome_Severity"),
    ]
    sema_ps_only = h2h_base[h2h_base["is_sema"] == 1]
    for r_stratum, r_sub in [("Resmetirom_PS_vs_Sema_PS", resm_ps_df), ("Resmetirom_AnyRole_vs_Sema_PS", resm_any_df)]:
        tmp_r: list[dict[str, Any]] = []
        comp_sub = sema_ps_only[~sema_ps_only["resm_any"]]
        n_r, n_c = len(r_sub), len(comp_sub)
        for col, lbl, etype in resm_endpoints:
            a = int(r_sub[col].sum())
            b = n_r - a
            c = int(comp_sub[col].sum())
            d = n_c - c
            or_v, lo, hi, p = fisher_or_ci(a, b, c, d)
            p_r = (a / n_r * 100.0) if n_r else 0.0
            p_c = (c / n_c * 100.0) if n_c else 0.0
            pr_ratio = (p_r / p_c) if p_c > 0 else np.nan
            tmp_r.append({
                "analysis_block": "Resmetirom_MASH_Profile",
                "stratum": r_stratum,
                "endpoint_col": col,
                "endpoint_label": lbl,
                "endpoint_type": etype,
                "case_group": r_stratum.split("_vs_")[0],
                "ctrl_group": "Semaglutide_PS_NonResm",
                "n_case_events": a,
                "n_case_total": n_r,
                "case_pct": round(p_r, 3),
                "n_ctrl_events": c,
                "n_ctrl_total": n_c,
                "ctrl_pct": round(p_c, 3),
                "proportion_ratio": round(pr_ratio, 3) if not math.isnan(pr_ratio) else np.nan,
                "fisher_or": round(or_v, 3),
                "ci_lo": round(lo, 3),
                "ci_hi": round(hi, 3),
                "fisher_p": p,
                "meta_faers_dedup_total": meta_summary["unique_dedup_faers_cases"],
                "excluded_dual_ps": n_dual_ps,
            })
        trdf = pd.DataFrame(tmp_r)
        trdf["bh_q"] = multipletests(trdf["fisher_p"].to_numpy(dtype=float), method="fdr_bh")[1]
        res_rows.extend(trdf.to_dict("records"))

    res_df = pd.DataFrame(res_rows)
    res_df.to_csv(BASE_DIR / "faers_incretin_results.csv", index=False)
    print(f"Saved faers_incretin_results.csv ({len(res_df)} rows)")

    # --- Within-Resmetirom DDI Forensics + Tirzepatide PS Statin Main-Effect Benchmark ---
    ddi_rows: list[dict[str, Any]] = []
    mv_rows: list[dict[str, Any]] = []

    ddi_codrugs = [
        ("co_capped_statin", "Label-Capped Statins (Atorva/Rosuva/Simva/Prava)", "Mechanism_OATP1B1_CYP2C8"),
        ("co_clopidogrel", "Clopidogrel (Moderate CYP2C8 Inhibitor)", "Mechanism_CYP2C8"),
        ("co_glp1ra", "Concomitant GLP-1RA (Incl. Sema/Tirz/Dula/Lira/Orforglipron)", "Clinical_DualMASH_EASL2026"),
        ("co_levothyroxine", "Levothyroxine [Negative Control]", "Negative_Control"),
        ("co_vitamind", "Vitamin D [Negative Control]", "Negative_Control"),
        ("co_pantoprazole", "Pantoprazole [Negative Control]", "Negative_Control"),
    ]
    ddi_outcomes = [
        ("comp_hepatobiliary_dili", "[Composite] Hepatobiliary / DILI"),
        ("comp_gallbladder_biliary", "[Composite] Gallbladder / Biliary"),
        ("comp_myopathy_rhabdo", "[Composite] Myopathy / Myalgia / Rhabdo"),
        ("comp_gi_intolerance", "[Composite] GI intolerance"),
        ("pt_pruritus", "Pruritus (Pure PT)"),
    ]

    for cohort_lbl, sub_raw in [("Resmetirom_AnyRole", resm_any_df), ("Resmetirom_PS", resm_ps_df)]:
        sub = sub_raw.copy()
        tmp_ddi: list[dict[str, Any]] = []
        for co_col, co_lbl, co_class in ddi_codrugs:
            exp_m = sub[co_col].astype(bool)
            sub_adj = sub.copy()
            sub_adj["co_exp"] = exp_m.astype(int)
            sub_adj["other_drugs"] = np.maximum(0, sub_adj["n_total_drugs"] - 1 - sub_adj["co_exp"])
            n_exp = int(exp_m.sum())
            n_unexp = int((~exp_m).sum())
            for out_col, out_lbl in ddi_outcomes:
                a = int(sub.loc[exp_m, out_col].sum())
                b = n_exp - a
                c = int(sub.loc[~exp_m, out_col].sum())
                d = n_unexp - c
                or_v, lo, hi, p = fisher_or_ci(a, b, c, d)
                m_prim = run_logit_model(sub_adj, out_col, "co_exp", ["age_yr", "sex_female", "hcp_reporter", "other_drugs"])
                m_sens = run_logit_model(sub_adj, out_col, "co_exp", ["age_yr", "sex_female", "hcp_reporter", "other_drugs", "hosp"])

                tmp_ddi.append({
                    "cohort": cohort_lbl,
                    "codrug_col": co_col,
                    "codrug_label": co_lbl,
                    "codrug_class": co_class,
                    "outcome_col": out_col,
                    "outcome_label": out_lbl,
                    "n_exp_events": a,
                    "n_exp_total": n_exp,
                    "exp_pct": round(a / n_exp * 100.0, 2) if n_exp else 0.0,
                    "n_unexp_events": c,
                    "n_unexp_total": n_unexp,
                    "unexp_pct": round(c / n_unexp * 100.0, 2) if n_unexp else 0.0,
                    "fisher_or": round(or_v, 3),
                    "fisher_ci_lo": round(lo, 3),
                    "fisher_ci_hi": round(hi, 3),
                    "fisher_p": p,
                    "adj_or_no_hosp": m_prim["adj_or"],
                    "adj_ci_lo_no_hosp": m_prim["ci_lo"],
                    "adj_ci_hi_no_hosp": m_prim["ci_hi"],
                    "adj_p_no_hosp": m_prim["p_val"],
                    "adj_or_with_hosp": m_sens["adj_or"],
                    "adj_p_with_hosp": m_sens["p_val"],
                })
                mv_rows.append({
                    "model_family": f"{cohort_lbl}_DDI_Primary_NoHosp",
                    "stratum_or_cohort": cohort_lbl,
                    "exposure": co_lbl,
                    "outcome": out_lbl,
                    "specified_covariates": "age_per10y + age_missing + sex + sex_missing + hcp_reporter(MD/PH/HP) + log1p(other_drugs)",
                    **m_prim,
                })
        tddi = pd.DataFrame(tmp_ddi)
        tddi["fisher_bh_q"] = multipletests(tddi["fisher_p"].to_numpy(dtype=float), method="fdr_bh")[1]
        ddi_rows.extend(tddi.to_dict("records"))

    # Statin Main-Effect Confounding Benchmark inside Tirzepatide PS (excluding any resmetirom overlap)
    tirz_bench = h2h_base[(h2h_base["is_sema"] == 0) & (~h2h_base["resm_any"])].copy()
    tirz_bench["co_exp"] = tirz_bench["co_capped_statin"].astype(int)
    tirz_bench["other_drugs"] = np.maximum(0, tirz_bench["n_total_drugs"] - 1 - tirz_bench["co_exp"])
    t_exp_m = tirz_bench["co_exp"] == 1
    tb_rows: list[dict[str, Any]] = []
    for out_col, out_lbl in [
        ("comp_myopathy_rhabdo", "[Composite] Myopathy / Myalgia / Rhabdo"),
        ("comp_hepatobiliary_dili", "[Composite] Hepatobiliary / DILI"),
        ("pt_pruritus", "Pruritus (Pure PT)"),
    ]:
        a = int(tirz_bench.loc[t_exp_m, out_col].sum())
        n_exp = int(t_exp_m.sum())
        b = n_exp - a
        c = int(tirz_bench.loc[~t_exp_m, out_col].sum())
        n_unexp = int((~t_exp_m).sum())
        d = n_unexp - c
        or_v, lo, hi, p = fisher_or_ci(a, b, c, d)
        m_prim = run_logit_model(tirz_bench, out_col, "co_exp", ["age_yr", "sex_female", "hcp_reporter", "other_drugs"])
        tb_rows.append({
            "cohort": "Benchmark_Tirzepatide_PS_StatinMainEffect",
            "codrug_col": "co_capped_statin",
            "codrug_label": "Label-Capped Statins [Tirzepatide PS Main-Effect Benchmark]",
            "codrug_class": "Confounding_Benchmark",
            "outcome_col": out_col,
            "outcome_label": out_lbl,
            "n_exp_events": a,
            "n_exp_total": n_exp,
            "exp_pct": round(a / n_exp * 100.0, 2) if n_exp else 0.0,
            "n_unexp_events": c,
            "n_unexp_total": n_unexp,
            "unexp_pct": round(c / n_unexp * 100.0, 2) if n_unexp else 0.0,
            "fisher_or": round(or_v, 3),
            "fisher_ci_lo": round(lo, 3),
            "fisher_ci_hi": round(hi, 3),
            "fisher_p": p,
            "adj_or_no_hosp": m_prim["adj_or"],
            "adj_ci_lo_no_hosp": m_prim["ci_lo"],
            "adj_ci_hi_no_hosp": m_prim["ci_hi"],
            "adj_p_no_hosp": m_prim["p_val"],
            "adj_or_with_hosp": np.nan,
            "adj_p_with_hosp": np.nan,
        })
        mv_rows.append({
            "model_family": "Tirzepatide_PS_Statin_Benchmark",
            "stratum_or_cohort": "Benchmark_Tirzepatide_PS",
            "exposure": "Label-Capped Statins [Main-Effect Benchmark]",
            "outcome": out_lbl,
            "specified_covariates": "age_per10y + age_missing + sex + sex_missing + hcp_reporter(MD/PH/HP) + log1p(other_drugs)",
            **m_prim,
        })
    tb_qs = multipletests(np.array([r["fisher_p"] for r in tb_rows], dtype=float), method="fdr_bh")[1]
    for r, q in zip(tb_rows, tb_qs):
        r["fisher_bh_q"] = float(q)
    ddi_rows.extend(tb_rows)

    ddi_df = pd.DataFrame(ddi_rows)
    ddi_df.to_csv(BASE_DIR / "faers_incretin_ddi_results.csv", index=False)
    print(f"Saved faers_incretin_ddi_results.csv ({len(ddi_df)} rows)")

    # --- Multivariable Audit for Head-to-Head Semaglutide vs Tirzepatide ---
    key_mv_endpoints = [
        ("pt_optic_ischaemic_neuropathy", "Optic ischaemic neuropathy"),
        ("comp_optic_ischaemic_cluster", "[Composite] Optic ischaemic / NAION cluster"),
        ("pt_pancreatitis_acute", "Pancreatitis acute"),
        ("comp_pancreatitis", "[Composite] Pancreatitis (all acute/necrotising)"),
        ("pt_cholelithiasis", "Cholelithiasis"),
        ("pt_impaired_gastric_emptying", "Impaired gastric emptying"),
        ("pt_ileus", "Ileus"),
        ("pt_suicidal_ideation", "Suicidal ideation"),
        ("pt_injection_site_reaction", "Injection site reaction"),
        ("comp_injection_site_any", "[Composite] Any injection site reaction"),
        ("pt_hypoglycaemia", "Hypoglycaemia"),
        ("pt_acute_kidney_injury", "Acute kidney injury"),
    ]
    for s_name, s_df, covs in [
        ("Global_PS_All", h2h_base, ["age_yr", "sex_female", "us_reporter", "hcp_reporter", "other_drugs"]),
        ("Obesity_DrugLinked_PS", h2h_base[mask_ob_strict(h2h_base)], ["age_yr", "sex_female", "us_reporter", "hcp_reporter", "other_drugs"]),
        ("T2D_DrugLinked_PS", h2h_base[mask_t2d_strict(h2h_base)], ["age_yr", "sex_female", "us_reporter", "hcp_reporter", "other_drugs"]),
        ("HCP_Only_PS", h2h_base[h2h_base["hcp_reporter"] == 1], ["age_yr", "sex_female", "us_reporter", "other_drugs"]),
        ("NonUS_ReporterCountry_PS", h2h_base[h2h_base["reporter_country_cat"] == "Known_NonUS"], ["age_yr", "sex_female", "hcp_reporter", "other_drugs"]),
    ]:
        for col, lbl in key_mv_endpoints:
            m_prim = run_logit_model(s_df, col, "is_sema", covs)
            mv_rows.append({
                "model_family": "HeadToHead_Sema_vs_Tirz_Primary_NoHosp",
                "stratum_or_cohort": s_name,
                "exposure": "Semaglutide_PS (vs Tirzepatide_PS)",
                "outcome": lbl,
                "specified_covariates": " + ".join(covs),
                **m_prim,
            })

    mv_df = pd.DataFrame(mv_rows)
    mv_df.to_csv(BASE_DIR / "faers_incretin_multivariable_audit.csv", index=False)
    print(f"Saved faers_incretin_multivariable_audit.csv ({len(mv_df)} rows)")

    # --- Exact Independent Per-Drug Therapy Duration Forensics (NEVER labeled "onset") ---
    dur_rows: list[dict[str, Any]] = []
    dur_slices: list[tuple[str, str, pd.DataFrame, str]] = [
        ("Semaglutide_PS", "All_Reports", h2h_base[h2h_base["is_sema"] == 1], "sema"),
        ("Semaglutide_PS", "Optic_Ischaemic_Neuropathy", h2h_base[(h2h_base["is_sema"] == 1) & h2h_base["pt_optic_ischaemic_neuropathy"]], "sema"),
        ("Semaglutide_PS", "Pancreatitis_Acute", h2h_base[(h2h_base["is_sema"] == 1) & h2h_base["pt_pancreatitis_acute"]], "sema"),
        ("Semaglutide_PS", "Cholelithiasis", h2h_base[(h2h_base["is_sema"] == 1) & h2h_base["pt_cholelithiasis"]], "sema"),
        ("Semaglutide_PS", "Impaired_Gastric_Emptying", h2h_base[(h2h_base["is_sema"] == 1) & h2h_base["pt_impaired_gastric_emptying"]], "sema"),
        ("Tirzepatide_PS", "All_Reports", h2h_base[h2h_base["is_sema"] == 0], "tirz"),
        ("Tirzepatide_PS", "Optic_Ischaemic_Neuropathy", h2h_base[(h2h_base["is_sema"] == 0) & h2h_base["pt_optic_ischaemic_neuropathy"]], "tirz"),
        ("Tirzepatide_PS", "Pancreatitis_Acute", h2h_base[(h2h_base["is_sema"] == 0) & h2h_base["pt_pancreatitis_acute"]], "tirz"),
        ("Tirzepatide_PS", "Cholelithiasis", h2h_base[(h2h_base["is_sema"] == 0) & h2h_base["pt_cholelithiasis"]], "tirz"),
        ("Tirzepatide_PS", "Injection_Site_Any", h2h_base[(h2h_base["is_sema"] == 0) & h2h_base["comp_injection_site_any"]], "tirz"),
        ("Resmetirom_AnyRole", "All_Reports", resm_any_df, "resm"),
        ("Resmetirom_AnyRole", "Hepatobiliary_DILI_Composite", resm_any_df[resm_any_df["comp_hepatobiliary_dili"]], "resm"),
        ("Resmetirom_AnyRole", "Gallbladder_Biliary_Composite", resm_any_df[resm_any_df["comp_gallbladder_biliary"]], "resm"),
        ("Resmetirom_AnyRole", "Pruritus", resm_any_df[resm_any_df["pt_pruritus"]], "resm"),
    ]
    for grp, ev, sub, dkey in dur_slices:
        n_tot = len(sub)
        s2e = sub[f"dur_{dkey}_s2e"].dropna()
        s2init = sub[f"dur_{dkey}_s2init"].dropna()
        s2any = sub[f"dur_{dkey}_s2any"].dropna()
        n_fb = int(sub[f"dur_{dkey}_fb"].sum())
        dur_rows.append({
            "drug_cohort": grp,
            "event_subset": ev,
            "n_total_reports": n_tot,
            "n_with_start_to_stop_dates": len(s2e),
            "median_start_to_stop_days": round(float(s2e.median()), 1) if len(s2e) else np.nan,
            "iqr_start_to_stop_days": f"{s2e.quantile(0.25):.1f}-{s2e.quantile(0.75):.1f}" if len(s2e) else "",
            "n_with_start_to_init_fda_dates": len(s2init),
            "median_start_to_init_fda_receipt_days": round(float(s2init.median()), 1) if len(s2init) else np.nan,
            "iqr_start_to_init_fda_receipt_days": f"{s2init.quantile(0.25):.1f}-{s2init.quantile(0.75):.1f}" if len(s2init) else "",
            "n_fallback_fda_dt_only": n_fb,
            "n_with_start_to_fda_any_dates": len(s2any),
            "median_start_to_fda_any_days": round(float(s2any.median()), 1) if len(s2any) else np.nan,
        })
    dur_df = pd.DataFrame(dur_rows)
    dur_df.to_csv(BASE_DIR / "faers_incretin_durations.csv", index=False)
    print(f"Saved faers_incretin_durations.csv ({len(dur_df)} rows)")

    # Print key headline tables for audit
    print("\n=== HEADLINE: SEMAGLUTIDE PS vs TIRZEPATIDE PS (Key Strata) ===")
    for s in ["Global_PS_All", "Obesity_DrugLinked_PS", "T2D_DrugLinked_PS", "HCP_Only_PS", "NonHCP_Missing_PS", "NonUS_ReporterCountry_PS", "US_OccurCountry_PS", "US_ReporterCountry_PS"]:
        print(f"\n-- Stratum: {s} --")
        p = res_df[(res_df["analysis_block"] == "HeadToHead_Sema_vs_Tirz") & (res_df["stratum"] == s)][
            ["endpoint_label", "n_case_events", "n_case_total", "case_pct", "n_ctrl_events", "n_ctrl_total", "ctrl_pct", "fisher_or", "ci_lo", "ci_hi", "fisher_p", "bh_q"]
        ]
        print(p.to_string(index=False))

    print("\n=== HEADLINE: WITHIN-RESMETIROM DDI & TIRZEPATIDE BENCHMARK ===")
    dp = ddi_df[ddi_df["cohort"].isin(["Resmetirom_AnyRole", "Resmetirom_PS", "Benchmark_Tirzepatide_PS_StatinMainEffect"])][
        ["cohort", "codrug_col", "outcome_col", "n_exp_events", "n_exp_total", "exp_pct", "unexp_pct", "fisher_or", "fisher_p", "adj_or_no_hosp", "adj_ci_lo_no_hosp", "adj_ci_hi_no_hosp", "adj_p_no_hosp"]
    ]
    print(dp.to_string(index=False))


def main() -> None:
    run_unit_tests()
    audit_dailymed_labels()
    df, meta_summary = load_faers_cohorts()
    run_all_analyses(df, meta_summary)


if __name__ == "__main__":
    main()
