"""Pillar 1: Multi-Target Genetics, 2026 Pivotal Trials & 4-Cohort Human MASLD/MASH Liver RNA-Seq Atlas.

Live-fetches and analyzes:
1. Open Targets Platform GraphQL API for GLP1R, GIPR, GCGR, and THRB (constraint, tractability, disease scores, clinical drugs).
2. Exact hg38 gene + protein-substitution verified coding variants across GLP1R, GIPR, and GCGR via MyVariant.info.
3. Twelve pivotal cardiometabolic & MASH clinical trials via ClinicalTrials.gov API v2.
4. Four independent multi-center human MASLD/MASH liver biopsy RNA-seq cohorts directly from NCBI GEO FTP:
   - GSE126848 (Denmark / Gubra & Gentofte Hospital, n = 57; PMID 30653341)
   - GSE162694 (Massachusetts General Hospital / Harvard, n = 143; PMID 34508113)
   - GSE130970 (Virginia Commonwealth University / HemoShear Therapeutics, n = 78; PMID 31467298)
   - GSE213621 (Duke University, n = 368; PMID 36535507)

Outputs (tracked CSVs):
- incretin_genetics_trials_summary.csv
- incretin_receptor_variants.csv
- geo_mash_cohort_audit.csv
- geo_mash_liver_results.csv
"""

from __future__ import annotations

import gzip
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
GEO_DIR = CACHE_DIR / "geo"
VAR_DIR = CACHE_DIR / "variants"
GEO_DIR.mkdir(parents=True, exist_ok=True)
VAR_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "FrontierMetabolicResearch/1.0 (academic)"})

# Curated 26-gene translational panel covering hepatic therapeutic receptors, lipogenesis,
# beta-oxidation/ketogenesis, genetic MASH modifiers, and fibrogenesis / scar-associated macrophages.
GENE_PANEL: list[tuple[str, str, int, str]] = [
    # (Symbol, Ensembl_ID, Entrez_ID, Pathway)
    ("GCGR", "ENSG00000215644", 2642, "Receptor"),
    ("GLP1R", "ENSG00000112164", 2740, "Receptor"),
    ("GIPR", "ENSG00000010310", 2696, "Receptor"),
    ("THRB", "ENSG00000151090", 7068, "Receptor"),
    ("FGFR1", "ENSG00000077782", 2260, "Receptor"),
    ("KLB", "ENSG00000134962", 152831, "Receptor"),
    ("FASN", "ENSG00000169710", 2194, "Lipogenesis"),
    ("SCD", "ENSG00000099194", 6319, "Lipogenesis"),
    ("SREBF1", "ENSG00000072310", 6720, "Lipogenesis"),
    ("ACACA", "ENSG00000278540", 31, "Lipogenesis"),
    ("PPARA", "ENSG00000186951", 5465, "Beta-Oxidation"),
    ("CPT1A", "ENSG00000110090", 1374, "Beta-Oxidation"),
    ("ACOX1", "ENSG00000161533", 51, "Beta-Oxidation"),
    ("HMGCS2", "ENSG00000134240", 3158, "Beta-Oxidation"),
    ("PNPLA3", "ENSG00000100344", 80339, "Genetic_MASH"),
    ("HSD17B13", "ENSG00000170509", 345275, "Genetic_MASH"),
    ("TM6SF2", "ENSG00000213996", 53345, "Genetic_MASH"),
    ("COL1A1", "ENSG00000108821", 1277, "Fibrogenesis"),
    ("COL3A1", "ENSG00000168542", 1281, "Fibrogenesis"),
    ("TIMP1", "ENSG00000102265", 7076, "Fibrogenesis"),
    ("LOXL2", "ENSG00000134013", 4017, "Fibrogenesis"),
    ("ACTA2", "ENSG00000107796", 59, "Fibrogenesis"),
    ("TGFB1", "ENSG00000105329", 7040, "Fibrogenesis"),
    ("SPP1", "ENSG00000118785", 6696, "SAMac_Inflam"),
    ("TREM2", "ENSG00000095970", 54209, "SAMac_Inflam"),
    ("CD9", "ENSG00000010278", 928, "SAMac_Inflam"),
]

# ACACA Ensembl ID compatibility (older GRCh38 builds used ENSG00000132142 or ENSG00000278540)
ENSEMBL_ALIASES: dict[str, list[str]] = {
    "ACACA": ["ENSG00000278540", "ENSG00000132142"],
}


def download_cached(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 2000:
        return dest
    for attempt in range(4):
        try:
            r = SESSION.get(url, timeout=90)
            r.raise_for_status()
            if len(r.content) < 2000:
                raise RuntimeError(f"Unexpectedly small download ({len(r.content)} bytes) from {url}")
            dest.write_bytes(r.content)
            time.sleep(0.4)
            return dest
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    return dest


# ---------------------------------------------------------------------------
# 1. Open Targets GraphQL + ClinicalTrials.gov v2
# ---------------------------------------------------------------------------
def fetch_opentargets_and_trials() -> pd.DataFrame:
    ot_url = "https://api.platform.opentargets.org/api/v4/graphql"
    query = """
    query TargetSummary($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        approvedName
        geneticConstraint {
          constraintType
          exp
          obs
          oe
          oeUpper
          score
        }
        tractability {
          label
          modality
          value
        }
        associatedDiseases(page: {index: 0, size: 200}) {
          count
          rows {
            score
            disease { id name }
            datatypeScores { id score }
          }
        }
        drugAndClinicalCandidates {
          count
        }
      }
    }
    """
    targets = [
        ("GLP1R", "ENSG00000112164"),
        ("GIPR", "ENSG00000010310"),
        ("GCGR", "ENSG00000215644"),
        ("THRB", "ENSG00000151090"),
    ]
    rows: list[dict[str, Any]] = []
    for sym, ens in targets:
        resp = SESSION.post(ot_url, json={"query": query, "variables": {"ensemblId": ens}}, timeout=30)
        resp.raise_for_status()
        t = resp.json()["data"]["target"]
        gc = {x["constraintType"]: x for x in (t.get("geneticConstraint") or [])}
        lof = gc.get("lof", {})
        mis = gc.get("mis", {})
        tract = t.get("tractability") or []
        sm_clin = any(x["modality"] == "SM" and x["label"] in ("Approved Drug", "Advanced Clinical") and x["value"] for x in tract)
        sm_lig = any(x["modality"] == "SM" and x["label"] == "High-Quality Ligand" and x["value"] for x in tract)
        sm_struct = any(x["modality"] == "SM" and x["label"] == "Structure with Ligand" and x["value"] for x in tract)
        oc_app = any(x["modality"] == "OC" and x["label"] == "Approved Drug" and x["value"] for x in tract)

        assoc = t["associatedDiseases"]["rows"]
        def find_dis(ids_or_substr: tuple[str, ...]) -> tuple[float, float]:
            best_overall, best_gen = 0.0, 0.0
            for r in assoc:
                did = r["disease"]["id"]
                dname = r["disease"]["name"].lower()
                if any(k == did or k.lower() in dname for k in ids_or_substr):
                    if r["score"] > best_overall:
                        best_overall = r["score"]
                        dts = {d["id"]: d["score"] for d in r.get("datatypeScores", [])}
                        best_gen = dts.get("genetic_association", 0.0)
            return round(best_overall, 4), round(best_gen, 4)

        t2d_s, t2d_g = find_dis(("MONDO_0005148", "type 2 diabetes"))
        ob_s, ob_g = find_dis(("MONDO_0011122", "obesity"))
        mash_s, mash_g = find_dis(("MONDO_0007027", "MONDO_0013209", "steatohepatitis", "steatotic liver"))

        rows.append({
            "record_type": "OpenTargets_Target",
            "id": ens,
            "symbol_or_acronym": sym,
            "name_or_title": t["approvedName"],
            "phase_or_modality": f"SM_Clin={sm_clin}|SM_Lig={sm_lig}|SM_Struct={sm_struct}|OC_Appr={oc_app}",
            "status_or_constraint": f"pLI={lof.get('score', np.nan):.4f};LOEUF={lof.get('oeUpper', np.nan):.3f};mis_oe={mis.get('oe', np.nan):.3f}",
            "n_or_drug_count": int(t["drugAndClinicalCandidates"]["count"]),
            "enrollment_type": "NA_Target",
            "metric_1_label": "T2D_score(gen)",
            "metric_1_val": f"{t2d_s:.4f} ({t2d_g:.4f})",
            "metric_2_label": "Obesity_score(gen)",
            "metric_2_val": f"{ob_s:.4f} ({ob_g:.4f})",
            "metric_3_label": "MASLD_MASH_score(gen)",
            "metric_3_val": f"{mash_s:.4f} ({mash_g:.4f})",
            "sponsor_or_source": "Open Targets Platform v4 GraphQL",
        })

    # 12 Pivotal Clinical Trials from ClinicalTrials.gov API v2
    nct_list = [
        ("NCT06066528", "SYNCHRONIZE-2", "Survodutide (GLP-1R/GCGR)"),
        ("NCT04771273", "Survodutide-MASH-Ph2", "Survodutide (GLP-1R/GCGR)"),
        ("NCT06632444", "LIVERAGE", "Survodutide (GLP-1R/GCGR)"),
        ("NCT06632457", "LIVERAGE-Cirrhosis", "Survodutide (GLP-1R/GCGR)"),
        ("NCT05877547", "MK-6024-P013", "Efinopegdutide (GLP-1R/GCGR)"),
        ("NCT05929066", "TRIUMPH-1", "Retatrutide (GLP-1R/GIPR/GCGR)"),
        ("NCT05931367", "TRIUMPH-4", "Retatrutide (GLP-1R/GIPR/GCGR)"),
        ("NCT05869903", "ATTAIN-1", "Orforglipron (Oral GLP-1R)"),
        ("NCT05971940", "ACHIEVE-1", "Orforglipron (Oral GLP-1R)"),
        ("NCT04822181", "ESSENCE", "Semaglutide (GLP-1R)"),
        ("NCT04166773", "SYNERGY-NASH", "Tirzepatide (GIPR/GLP-1R)"),
        ("NCT03900429", "MAESTRO-NASH", "Resmetirom (THR-beta)"),
    ]
    for nct, tag, agent in nct_list:
        r = SESSION.get(f"https://clinicaltrials.gov/api/v2/studies/{nct}", timeout=25)
        r.raise_for_status()
        ps = r.json()["protocolSection"]
        idm = ps["identificationModule"]
        stm = ps["statusModule"]
        dm = ps["designModule"]
        sp = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", "")
        conds = "; ".join(ps.get("conditionsModule", {}).get("conditions", [])[:3])
        phases = "/".join(dm.get("phases", ["NA"]))
        enroll_info = dm.get("enrollmentInfo", {})
        enroll = enroll_info.get("count", 0)
        enroll_type = enroll_info.get("type", "UNKNOWN")
        pcomp = stm.get("primaryCompletionDateStruct", {}).get("date", "")
        rows.append({
            "record_type": "ClinicalTrial_v2",
            "id": nct,
            "symbol_or_acronym": idm.get("acronym") or tag,
            "name_or_title": idm.get("briefTitle", ""),
            "phase_or_modality": f"{phases} | {agent}",
            "status_or_constraint": stm.get("overallStatus", ""),
            "n_or_drug_count": int(enroll),
            "enrollment_type": enroll_type,
            "metric_1_label": "PrimaryCompletion",
            "metric_1_val": pcomp,
            "metric_2_label": "Conditions",
            "metric_2_val": conds,
            "metric_3_label": "NCT_URL",
            "metric_3_val": f"https://clinicaltrials.gov/study/{nct}",
            "sponsor_or_source": sp,
        })
        time.sleep(0.12)

    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "incretin_genetics_trials_summary.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# 2. Structured Allele-Specific dbSNP / RefSeq / ClinVar Variant Verification
# ---------------------------------------------------------------------------
def verify_allele_specific_refsnp(
    refsnp_payload: dict[str, Any],
    gene: str,
    refseq_mrna: str,
    refseq_prot: str,
    aa_short: str,
) -> dict[str, Any]:
    """Require a single exact allele-specific match on gene + versioned RefSeq mRNA + versioned RefSeq protein + exact substitution.

    Parses NCBI Variation Services v0 structured allele_annotations aligned by exact allele index
    to GRCh38 primary top-level genomic placement (PTLP). Never uses flat serialized string search.
    """
    ref_aa = aa_short[0]
    alt_aa = aa_short[-1]
    pos_1based = int(aa_short[1:-1])
    pos_0based = pos_1based - 1

    snap = refsnp_payload.get("primary_snapshot_data") or {}
    allele_annots = snap.get("allele_annotations") or []
    placements = snap.get("placements_with_allele") or []
    ptlp = next(
        (p for p in placements if p.get("is_ptlp") and str(p.get("seq_id", "")).startswith("NC_0000")),
        None,
    )
    if ptlp is None:
        raise ValueError("Missing GRCh38 PTLP genomic placement in RefSNP payload")

    ptlp_alleles = ptlp.get("alleles") or []
    if len(ptlp_alleles) != len(allele_annots):
        raise ValueError("Allele index misalignment between PTLP placements and allele_annotations")

    seq_id = str(ptlp["seq_id"])
    chrom_num = int(seq_id[3:9])
    chrom = "X" if chrom_num == 23 else ("Y" if chrom_num == 24 else str(chrom_num))

    matched_records: list[dict[str, Any]] = []
    for allele_idx, annot in enumerate(allele_annots):
        seen_for_allele: set[tuple[str, str, str, int, str, str]] = set()
        for asm in annot.get("assembly_annotation") or []:
            for g in asm.get("genes") or []:
                if g.get("locus") != gene:
                    continue
                for rna in g.get("rnas") or []:
                    if rna.get("id") != refseq_mrna:
                        continue
                    p_spdi = ((rna.get("protein") or {}).get("variant") or {}).get("spdi") or {}
                    if p_spdi.get("seq_id") != refseq_prot:
                        continue
                    if (
                        p_spdi.get("position") == pos_0based
                        and p_spdi.get("deleted_sequence") == ref_aa
                        and p_spdi.get("inserted_sequence") == alt_aa
                    ):
                        key = (gene, refseq_mrna, refseq_prot, pos_1based, ref_aa, alt_aa)
                        if key in seen_for_allele:
                            continue
                        seen_for_allele.add(key)
                        g_spdi = (ptlp_alleles[allele_idx].get("allele") or {}).get("spdi") or {}
                        g_pos = int(g_spdi["position"]) + 1
                        g_del = str(g_spdi["deleted_sequence"])
                        g_ins = str(g_spdi["inserted_sequence"])
                        if g_del == g_ins:
                            continue
                        hg38_hgvs = f"chr{chrom}:g.{g_pos}{g_del}>{g_ins}"
                        matched_records.append({
                            "allele_index": allele_idx,
                            "hg38_hgvs": hg38_hgvs,
                            "coding_hgvs": str(rna.get("hgvs") or ""),
                            "protein_spdi": f"{refseq_prot}:{pos_0based}:{ref_aa}:{alt_aa}",
                            "clinical_records": annot.get("clinical") or [],
                        })

    if len(matched_records) != 1:
        raise ValueError(
            f"Expected exactly 1 allele-specific RefSeq match for {gene} {refseq_mrna}/{refseq_prot} {aa_short}, found {len(matched_records)}"
        )
    return matched_records[0]


def verify_myvariant_hit_exact(
    hits: list[dict[str, Any]],
    expected_hg38_id: str,
    gene: str,
    refseq_prot: str,
    aa3: str,
) -> dict[str, Any]:
    """Select the single MyVariant.info allele matching the exact GRCh38 genomic HGVS ID and structured ClinVar/SnpEff fields."""
    exact_hits = [h for h in hits if h.get("_id") == expected_hg38_id]
    if len(exact_hits) != 1:
        raise ValueError(f"Expected 1 MyVariant hit for exact hg38 ID {expected_hg38_id}, got {len(exact_hits)}")
    hit = exact_hits[0]

    # Verify structured SnpEff gene + protein change on this exact allele
    ann = (hit.get("snpeff") or {}).get("ann", [])
    if isinstance(ann, dict):
        ann = [ann]
    if ann:
        ok_se = any(
            a.get("genename") == gene and a.get("hgvs_p") == f"p.{aa3}"
            for a in ann
            if isinstance(a, dict)
        )
        if not ok_se:
            raise ValueError(f"Structured SnpEff annotation on {expected_hg38_id} did not confirm {gene} p.{aa3}")

    # If ClinVar is present on this allele, verify structured gene symbol and versioned protein HGVS
    cv = hit.get("clinvar") or {}
    if cv:
        cv_gene = (cv.get("gene") or {}).get("symbol")
        if cv_gene and cv_gene != gene:
            raise ValueError(f"ClinVar gene mismatch on {expected_hg38_id}: {cv_gene} != {gene}")
        cv_prot = (cv.get("hgvs") or {}).get("protein")
        if cv_prot is not None:
            prot_list = [cv_prot] if isinstance(cv_prot, str) else list(cv_prot)
            if f"{refseq_prot}:p.{aa3}" not in prot_list:
                raise ValueError(f"ClinVar structured protein HGVS missing {refseq_prot}:p.{aa3} on {expected_hg38_id}")
    return hit


def run_variant_verifier_unit_tests(sample_refsnp_gipr: dict[str, Any], sample_refsnp_glp1r: dict[str, Any]) -> None:
    """Assert strict allele-specific RefSNP verification rejects wrong isoforms, alternate multiallelic alleles, and wrong genes."""
    # Positive checks on live multiallelic payloads
    m_pos1 = verify_allele_specific_refsnp(sample_refsnp_gipr, "GIPR", "NM_000164.4", "NP_000155.1", "E354Q")
    assert m_pos1["hg38_hgvs"] == "chr19:g.45678134G>C"
    m_pos2 = verify_allele_specific_refsnp(sample_refsnp_glp1r, "GLP1R", "NM_002062.5", "NP_002053.3", "R131Q")
    assert m_pos2["hg38_hgvs"] == "chr6:g.39065819G>A"

    # Negative test 1: Wrong RefSeq isoform on GIPR (NM_001308418.2 / NP_001295347.1 has residue 318, NOT 354, and wrong transcript!)
    for bad_args, label in [
        ((sample_refsnp_gipr, "GIPR", "NM_001308418.2", "NP_000155.1", "E354Q"), "wrong_transcript_isoform"),
        ((sample_refsnp_gipr, "GIPR", "NM_000164.4", "NP_001295347.1", "E354Q"), "wrong_protein_isoform"),
        ((sample_refsnp_gipr, "GIPR", "NM_000164.4", "NP_000155.1", "E354D"), "nonexistent_alt_allele"),
        ((sample_refsnp_glp1r, "GLP1R", "NM_002062.4", "NP_002053.3", "R131Q"), "wrong_refseq_version"),
        ((sample_refsnp_glp1r, "GCGR", "NM_002062.5", "NP_002053.3", "R131Q"), "wrong_gene"),
    ]:
        failed = False
        try:
            verify_allele_specific_refsnp(*bad_args)
        except ValueError:
            failed = True
        assert failed, f"Variant verifier negative test ({label}) unexpectedly passed!"

    # Negative test 2: Alternate allele at multiallelic rs3765467 (R131P = chr6:g.39065819G>C) must NOT match R131Q
    m_alt = verify_allele_specific_refsnp(sample_refsnp_glp1r, "GLP1R", "NM_002062.5", "NP_002053.3", "R131P")
    assert m_alt["hg38_hgvs"] == "chr6:g.39065819G>C" and m_alt["hg38_hgvs"] != m_pos2["hg38_hgvs"]
    print("[PASS] All 6 embedded allele-specific dbSNP/RefSeq/ClinVar positive & negative isoform/multiallelic unit tests passed.")


def fetch_receptor_variants() -> pd.DataFrame:
    specs = [
        ("GLP1R", "NM_002062.5", "NP_002053.3", "R131Q", "Arg131Gln", "rs3765467", "ECD", "Common missense variant modulating insulinotropic GLP-1R signaling"),
        ("GLP1R", "NM_002062.5", "NP_002053.3", "T149M", "Thr149Met", "rs367543060", "TM1", "Rare LoF variant rescued in vitro by intracellular allosteric PAMs (BETP/cpd2)"),
        ("GLP1R", "NM_002062.5", "NP_002053.3", "G168S", "Gly168Ser", "rs6923761", "TM1", "Common missense variant (1.63b) associated with altered GLP-1RA glycemic/weight response"),
        ("GLP1R", "NM_002062.5", "NP_002053.3", "A316T", "Ala316Thr", "rs10305492", "TM5", "Protective cardiometabolic variant (lower fasting glucose, T2D & CAD risk)"),
        ("GLP1R", "NM_002062.5", "NP_002053.3", "R421Q", "Arg421Gln", "rs10305510", "H8", "C-terminal helix 8 missense variant (8.62b) near intracellular G-protein coupling interface"),
        ("GIPR", "NM_000164.4", "NP_000155.1", "R190Q", "Arg190Gln", "rs139215588", "TM2", "Rare GIPR LoF variant linked to lower BMI and altered bone/metabolic traits"),
        ("GIPR", "NM_000164.4", "NP_000155.1", "E288G", "Glu288Gly", "rs143430880", "ECL2", "Rare GIPR LoF variant associated with lower BMI in human exome studies"),
        ("GIPR", "NM_000164.4", "NP_000155.1", "E354Q", "Glu354Gln", "rs1800437", "TM6", "Common desensitization-enhancing variant (6.53b) associated with lower BMI and altered insulinemia"),
        ("GCGR", "NM_000160.5", "NP_000151.1", "G40S", "Gly40Ser", "rs1801483", "ECD", "ECD missense variant reducing glucagon affinity; ClinVar Benign/Likely benign"),
        ("GCGR", "NM_000160.5", "NP_000151.1", "P86S", "Pro86Ser", "rs2143128666", "ECD", "Pathogenic recessively inherited LoF variant causing Mahvash disease (ClinVar Pathogenic)"),
    ]
    cached_refsnp: dict[str, dict[str, Any]] = {}
    rows: list[dict[str, Any]] = []
    for gene, refseq_mrna, refseq_prot, aa1, aa3, expected_rsid, domain, note in specs:
        rs_num = expected_rsid.replace("rs", "")
        rs_cache = VAR_DIR / f"{expected_rsid}_refsnp.json"
        if rs_cache.exists() and rs_cache.stat().st_size > 500:
            refsnp_data = json.loads(rs_cache.read_text(encoding="utf-8"))
        else:
            rr = SESSION.get(f"https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/{rs_num}", timeout=30)
            rr.raise_for_status()
            refsnp_data = rr.json()
            rs_cache.write_text(json.dumps(refsnp_data), encoding="utf-8")
            time.sleep(0.15)
        cached_refsnp[expected_rsid] = refsnp_data

        # 1. Exact allele-specific RefSNP verification (gene + versioned NM_ + versioned NP_ + exact substitution)
        verified_allele = verify_allele_specific_refsnp(refsnp_data, gene, refseq_mrna, refseq_prot, aa1)
        hg38_id = verified_allele["hg38_hgvs"]

        # 2. Fetch exact allele annotations from MyVariant.info keyed strictly by verified hg38_id
        mv_cache = VAR_DIR / f"{expected_rsid}_myvariant.json"
        if mv_cache.exists() and mv_cache.stat().st_size > 100:
            hits = json.loads(mv_cache.read_text(encoding="utf-8"))
        else:
            r = SESSION.get(
                "https://myvariant.info/v1/query",
                params={
                    "q": f"dbsnp.rsid:{expected_rsid}",
                    "assembly": "hg38",
                    "size": 10,
                    "fields": "dbsnp.rsid,dbnsfp,gnomad_exome.af.af,gnomad_genome.af.af,clinvar,snpeff",
                },
                timeout=25,
            )
            r.raise_for_status()
            hits = r.json().get("hits", [])
            mv_cache.write_text(json.dumps(hits), encoding="utf-8")
            time.sleep(0.12)

        matched = verify_myvariant_hit_exact(hits, hg38_id, gene, refseq_prot, aa3)

        gn_ex = (matched.get("gnomad_exome") or {}).get("af", {}).get("af")
        gn_ge = (matched.get("gnomad_genome") or {}).get("af", {}).get("af")
        dbn = matched.get("dbnsfp", {})
        if isinstance(dbn, list):
            dbn = dbn[0]
        revel_raw = dbn.get("revel", {}).get("score") if isinstance(dbn.get("revel"), dict) else dbn.get("revel")
        if isinstance(revel_raw, list):
            revel = float(revel_raw[0])
        elif revel_raw is not None:
            revel = float(revel_raw)
        else:
            revel = np.nan

        cv = matched.get("clinvar") or {}
        cv_id = str(cv.get("variant_id")) if cv.get("variant_id") is not None else "Not_in_ClinVar"
        rcv = cv.get("rcv")
        if isinstance(rcv, list):
            cv_sig = "; ".join(sorted({x.get("clinical_significance", "") for x in rcv if isinstance(x, dict) and x.get("clinical_significance")}))
        elif isinstance(rcv, dict):
            cv_sig = rcv.get("clinical_significance", "Not_in_ClinVar")
        else:
            cv_sig = "Not_in_ClinVar"

        pos_num = int("".join(ch for ch in aa1 if ch.isdigit()))
        rows.append({
            "gene": gene,
            "refseq_transcript": refseq_mrna,
            "refseq_protein": refseq_prot,
            "coding_hgvs": verified_allele["coding_hgvs"],
            "variant_short": aa1,
            "hgvs_p": f"p.{aa3}",
            "residue_number": pos_num,
            "domain": domain,
            "rsid": expected_rsid,
            "hg38_hgvs": hg38_id,
            "allele_specific_verified": True,
            "gnomad_exome_af": round(float(gn_ex), 7) if gn_ex is not None else np.nan,
            "gnomad_genome_af": round(float(gn_ge), 7) if gn_ge is not None else np.nan,
            "revel_score": round(revel, 3) if not math.isnan(revel) else np.nan,
            "clinvar_variation_id": cv_id,
            "clinvar_significance": cv_sig,
            "functional_pharmacogenetic_note": note,
        })

    run_variant_verifier_unit_tests(cached_refsnp["rs1800437"], cached_refsnp["rs3765467"])
    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "incretin_receptor_variants.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# 3. Four-Cohort Human MASLD/MASH Liver Biopsy RNA-Seq Meta-Analysis
# ---------------------------------------------------------------------------
def parse_series_matrix(path: Path) -> pd.DataFrame:
    rows: list[tuple[str, list[str]]] = []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_"):
                toks = [t.strip().strip('"') for t in line.rstrip("\n").split("\t")]
                rows.append((toks[0], toks[1:]))
            if line.startswith("!series_matrix_table_begin"):
                break
    n = len(rows[0][1])
    recs: list[dict[str, str]] = [{} for _ in range(n)]
    for k, vals in rows:
        for i, v in enumerate(vals):
            if k == "!Sample_characteristics_ch1" and ":" in v:
                ck, cv = v.split(":", 1)
                recs[i][ck.strip().lower()] = cv.strip()
            else:
                recs[i][k] = v
    return pd.DataFrame(recs)


def welch_log2fc(x_case: np.ndarray, x_ctrl: np.ndarray) -> tuple[float, float, float]:
    """Difference in mean log2 expression (case - ctrl), Welch SE, and two-sided Welch t-test p-value."""
    m1, m0 = float(np.mean(x_case)), float(np.mean(x_ctrl))
    v1, v0 = float(np.var(x_case, ddof=1)), float(np.var(x_ctrl, ddof=1))
    n1, n0 = len(x_case), len(x_ctrl)
    diff = m1 - m0
    se = math.sqrt(v1 / n1 + v0 / n0)
    if se == 0.0:
        return diff, 0.0, 1.0
    t_stat = diff / se
    num = (v1 / n1 + v0 / n0) ** 2
    den = ((v1 / n1) ** 2) / (n1 - 1) + ((v0 / n0) ** 2) / (n0 - 1)
    df = num / den if den > 0 else (n1 + n0 - 2)
    p = float(2.0 * stats.t.sf(abs(t_stat), df))
    return diff, se, p


def dl_hksj_meta(effects: list[float], ses: list[float]) -> dict[str, float]:
    """DerSimonian-Laird + Hartung-Knapp-Sidik-Jonkman (HKSJ) random-effects meta-analysis."""
    k = len(effects)
    y = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    vi = se ** 2
    # Guard zero-variance edge case (e.g., all-zero gene)
    if np.any(vi <= 1e-12) or k < 2:
        mean_y = float(np.mean(y)) if k > 0 else np.nan
        return {
            "k": k, "meta_log2fc": mean_y, "dl_se": np.nan, "dl_ci_lo": np.nan, "dl_ci_hi": np.nan,
            "dl_p": np.nan, "hksj_se": np.nan, "hksj_ci_lo": np.nan, "hksj_ci_hi": np.nan,
            "hksj_p": np.nan, "tau2": np.nan, "I2_pct": np.nan,
        }

    w_fe = 1.0 / vi
    theta_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
    Q = float(np.sum(w_fe * (y - theta_fe) ** 2))
    df = k - 1
    C = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0

    w_re = 1.0 / (vi + tau2)
    theta_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_dl = math.sqrt(1.0 / float(np.sum(w_re)))
    z_dl = theta_re / se_dl
    p_dl = float(2.0 * stats.norm.sf(abs(z_dl)))
    dl_lo = theta_re - 1.95996398454 * se_dl
    dl_hi = theta_re + 1.95996398454 * se_dl

    # Hartung-Knapp-Sidik-Jonkman variance scaling with standard Knapp-Hartung truncation floor q* >= 1
    q_hksj = float(np.sum(w_re * (y - theta_re) ** 2) / df)
    q_hksj_adj = max(1.0, q_hksj)
    se_hksj = math.sqrt(q_hksj_adj / float(np.sum(w_re)))
    t_crit = float(stats.t.ppf(0.975, df))
    hksj_lo = theta_re - t_crit * se_hksj
    hksj_hi = theta_re + t_crit * se_hksj
    p_hksj = float(2.0 * stats.t.sf(abs(theta_re / se_hksj), df))

    return {
        "k": k,
        "meta_log2fc": theta_re,
        "dl_se": se_dl,
        "dl_ci_lo": dl_lo,
        "dl_ci_hi": dl_hi,
        "dl_p": p_dl,
        "hksj_se": se_hksj,
        "hksj_ci_lo": hksj_lo,
        "hksj_ci_hi": hksj_hi,
        "hksj_p": p_hksj,
        "tau2": tau2,
        "I2_pct": I2,
    }


def load_geo_cohorts() -> tuple[dict[str, dict[str, Any]], pd.DataFrame]:
    urls = {
        "GSE126848_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126848/matrix/GSE126848_series_matrix.txt.gz",
        "GSE126848_Gene_counts_raw.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126848/suppl/GSE126848_Gene_counts_raw.txt.gz",
        "GSE162694_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162694/matrix/GSE162694_series_matrix.txt.gz",
        "GSE162694_raw_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162694/suppl/GSE162694_raw_counts.csv.gz",
        "GSE130970_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130970/matrix/GSE130970_series_matrix.txt.gz",
        "GSE130970_tpm.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130970/suppl/GSE130970_all_sample_salmon_tximport_TPM_entrez_gene_ID.csv.gz",
        "GSE213621_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213621/matrix/GSE213621_series_matrix.txt.gz",
        "GSE213621_FPKMs_allsamples.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213621/suppl/GSE213621_FPKMs_allsamples.txt.gz",
    }
    for fname, url in urls.items():
        download_cached(url, GEO_DIR / fname)

    cohorts: dict[str, dict[str, Any]] = {}

    # --- Cohort 1: GSE126848 (Denmark / Gubra & Gentofte Hospital, n=57, Ensembl raw counts -> CPM) ---
    m12 = parse_series_matrix(GEO_DIR / "GSE126848_series_matrix.txt.gz")
    m12["sample_col"] = m12["!Sample_description"].astype(str).str.strip().str.zfill(4)
    df12_raw = pd.read_csv(GEO_DIR / "GSE126848_Gene_counts_raw.txt.gz", sep="\t", index_col=0)
    df12_raw.columns = [str(c).strip().zfill(4) for c in df12_raw.columns]
    # Keep exact matched columns and assert 100% sample retention
    m12 = m12[m12["sample_col"].isin(df12_raw.columns)].copy()
    assert len(m12) == 57, f"Expected 57 matched GSE126848 samples, got {len(m12)}"
    cpm12 = df12_raw[m12["sample_col"].tolist()].div(df12_raw[m12["sample_col"].tolist()].sum(axis=0), axis=1) * 1e6
    expr12 = {}
    for sym, ens, _, _ in GENE_PANEL:
        cands = ENSEMBL_ALIASES.get(sym, [ens])
        found = next((c for c in cands if c in cpm12.index), None)
        if found is not None:
            expr12[sym] = cpm12.loc[found].to_numpy(dtype=float)
    cohorts["GSE126848"] = {
        "institution": "Gubra / Gentofte Hospital, Copenhagen (Denmark)",
        "pmid": "30653341",
        "unit": "CPM (from raw counts)",
        "meta": m12,
        "sample_ids": set(m12["!Sample_geo_accession"].tolist()),
        "norm_sample_tokens": set(m12["sample_col"].tolist()),
        "expr_linear": expr12,
        "mash_mask": (m12["disease"] == "NASH").to_numpy(),
        "ctrl_mask": (m12["disease"] == "healthy").to_numpy(),
        "f34_mask": None,
        "f01_mask": None,
        "mash_def": "NASH (n=16) vs healthy normal-weight control (n=14)",
        "fib_def": "Not fibrosis-staged in GEO metadata",
    }

    # --- Cohort 2: GSE162694 (MGH / Harvard, n=143, Ensembl raw counts -> CPM) ---
    m16 = parse_series_matrix(GEO_DIR / "GSE162694_series_matrix.txt.gz")
    m16["sample_col"] = m16["!Sample_title"].astype(str).apply(lambda s: s.split()[-1].strip())
    df16_raw = pd.read_csv(GEO_DIR / "GSE162694_raw_counts.csv.gz", index_col=0)
    df16_raw.columns = [str(c).strip() for c in df16_raw.columns]
    m16 = m16[m16["sample_col"].isin(df16_raw.columns)].copy()
    cpm16 = df16_raw[m16["sample_col"].tolist()].div(df16_raw[m16["sample_col"].tolist()].sum(axis=0), axis=1) * 1e6
    expr16 = {}
    for sym, ens, _, _ in GENE_PANEL:
        cands = ENSEMBL_ALIASES.get(sym, [ens])
        found = next((c for c in cands if c in cpm16.index), None)
        if found is not None:
            expr16[sym] = cpm16.loc[found].to_numpy(dtype=float)
    f16 = m16["fibrosis stage"].astype(str).str.strip()
    cohorts["GSE162694"] = {
        "institution": "Massachusetts General Hospital / Harvard (Boston, USA)",
        "pmid": "34508113",
        "unit": "CPM (from raw counts)",
        "meta": m16,
        "sample_ids": set(m16["!Sample_geo_accession"].tolist()),
        "norm_sample_tokens": set(m16["sample_col"].tolist()),
        "expr_linear": expr16,
        "mash_mask": f16.isin(["2", "3", "4"]).to_numpy(),
        "ctrl_mask": (f16 == "normal liver histology").to_numpy(),
        "f34_mask": f16.isin(["3", "4"]).to_numpy(),
        "f01_mask": f16.isin(["0", "1"]).to_numpy(),
        "mash_def": "Fibrotic MASH F2-F4 (n=47) vs normal liver histology (n=31)",
        "fib_def": "Advanced fibrosis F3-F4 (n=20) vs early F0-F1 (n=65)",
    }

    # --- Cohort 3: GSE130970 (VCU / HemoShear Therapeutics, n=78, Salmon TPM by Entrez ID) ---
    m13 = parse_series_matrix(GEO_DIR / "GSE130970_series_matrix.txt.gz")
    m13["sample_col"] = m13["!Sample_title"].astype(str).str.strip()
    df13_tpm = pd.read_csv(GEO_DIR / "GSE130970_tpm.csv.gz", index_col=0)
    df13_tpm.columns = [str(c).strip() for c in df13_tpm.columns]
    m13 = m13[m13["sample_col"].isin(df13_tpm.columns)].copy()
    tpm13 = df13_tpm[m13["sample_col"].tolist()]
    expr13 = {}
    for sym, _, ent, _ in GENE_PANEL:
        if ent in tpm13.index:
            expr13[sym] = tpm13.loc[ent].to_numpy(dtype=float)
    f13 = m13["fibrosis stage"].astype(str).str.strip()
    nas13 = pd.to_numeric(m13["nafld activity score"], errors="coerce")
    # Steatosis=0 & fibrosis=0 yields n=7 biopsies (4 with NAS=0, 3 with NAS=1, vs 6 histologically normal biopsies in Hoang et al.)
    steat13 = pd.to_numeric(m13["steatosis grade"], errors="coerce")
    ctrl13 = ((steat13 == 0) & (f13 == "0")).to_numpy()
    n_ctrl13_nas0 = int((ctrl13 & (nas13 == 0)).sum())
    n_ctrl13_nas1 = int((ctrl13 & (nas13 == 1)).sum())
    cohorts["GSE130970"] = {
        "institution": "Virginia Commonwealth University / HemoShear (USA)",
        "pmid": "31467298",
        "unit": "TPM (Salmon tximport)",
        "meta": m13,
        "sample_ids": set(m13["!Sample_geo_accession"].tolist()),
        "norm_sample_tokens": set(m13["sample_col"].tolist()),
        "expr_linear": expr13,
        "mash_mask": f13.isin(["2", "3", "4"]).to_numpy(),
        "ctrl_mask": ctrl13,
        "f34_mask": f13.isin(["3", "4"]).to_numpy(),
        "f01_mask": (f13.isin(["0", "1"]) & (~ctrl13)).to_numpy(),
        "mash_def": f"Fibrotic MASH F2-F4 (n={int(f13.isin(['2','3','4']).sum())}) vs steatosis=0/F0 (n={int(ctrl13.sum())}: {n_ctrl13_nas0} NAS=0, {n_ctrl13_nas1} NAS=1)",
        "fib_def": f"Advanced fibrosis F3-F4 (n={int(f13.isin(['3','4']).sum())}) vs non-control F0-F1 (n={int((f13.isin(['0','1']) & (~ctrl13)).sum())})",
    }

    # --- Cohort 4: GSE213621 (Duke University, n=368, normalized abundance table -> CPM-rescaled) ---
    m21 = parse_series_matrix(GEO_DIR / "GSE213621_series_matrix.txt.gz")
    m21["sample_col"] = m21["!Sample_title"].astype(str).apply(lambda s: "Sample_" + s.split()[-1].strip())
    df21_raw = pd.read_csv(GEO_DIR / "GSE213621_FPKMs_allsamples.txt.gz", sep="\t", index_col=0)
    df21_raw.columns = [str(c).strip() for c in df21_raw.columns]
    m21 = m21[m21["sample_col"].isin(df21_raw.columns)].copy()
    sub21 = df21_raw[m21["sample_col"].tolist()]
    # Rescale to per-million relative abundance (CPM-equivalent) since deposited matrix sums to ~1.3e7-2.2e7/sample
    cpm21 = sub21.div(sub21.sum(axis=0), axis=1) * 1e6
    expr21 = {}
    for sym, _, _, _ in GENE_PANEL:
        if sym in cpm21.index:
            val = cpm21.loc[sym]
            if isinstance(val, pd.DataFrame):
                val = val.iloc[0]
            expr21[sym] = val.to_numpy(dtype=float)
    f21 = m21["fibrotic stage"].astype(str).str.strip()
    cohorts["GSE213621"] = {
        "institution": "Duke University Medical Center (Durham, USA)",
        "pmid": "36535507",
        "unit": "CPM-rescaled (from deposited normalized table)",
        "meta": m21,
        "sample_ids": set(m21["!Sample_geo_accession"].tolist()),
        "norm_sample_tokens": set(m21["sample_col"].tolist()),
        "expr_linear": expr21,
        "mash_mask": f21.isin(["F2", "F3F4"]).to_numpy(),
        "ctrl_mask": (f21 == "Control").to_numpy(),
        "f34_mask": (f21 == "F3F4").to_numpy(),
        "f01_mask": (f21 == "F0F1").to_numpy(),
        "mash_def": f"Fibrotic MASH F2-F4 (n={int(f21.isin(['F2','F3F4']).sum())}) vs Control (n={int((f21 == 'Control').sum())})",
        "fib_def": f"Advanced fibrosis F3-F4 (n={int((f21 == 'F3F4').sum())}) vs early F0-F1 (n={int((f21 == 'F0F1').sum())})",
    }

    # Cross-cohort sample-ID overlap audit
    names = list(cohorts.keys())
    max_overlap = 0
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            ov_gsm = len(cohorts[names[i]]["sample_ids"] & cohorts[names[j]]["sample_ids"])
            ov_tok = len(cohorts[names[i]]["norm_sample_tokens"] & cohorts[names[j]]["norm_sample_tokens"])
            max_overlap = max(max_overlap, ov_gsm, ov_tok)
    assert max_overlap == 0, f"Unexpected cross-cohort sample overlap detected: {max_overlap}"

    # Build cohort & receptor baseline expression audit table
    audit_rows: list[dict[str, Any]] = []
    for gse, info in cohorts.items():
        n_tot = len(info["meta"])
        row: dict[str, Any] = {
            "cohort_gse": gse,
            "institution": info["institution"],
            "pmid": info["pmid"],
            "quantification_unit": info["unit"],
            "n_total_samples": n_tot,
            "n_mash_cases": int(info["mash_mask"].sum()),
            "n_controls": int(info["ctrl_mask"].sum()),
            "n_f34_cases": int(info["f34_mask"].sum()) if info["f34_mask"] is not None else 0,
            "n_f01_controls": int(info["f01_mask"].sum()) if info["f01_mask"] is not None else 0,
            "cross_cohort_id_overlap": 0,
            "mash_contrast_definition": info["mash_def"],
            "fibrosis_contrast_definition": info["fib_def"],
        }
        for rec in ["GCGR", "GLP1R", "GIPR", "THRB", "FGFR1", "KLB"]:
            if rec in info["expr_linear"]:
                arr = info["expr_linear"][rec]
                row[f"{rec}_median"] = round(float(np.median(arr)), 3)
                row[f"{rec}_mean"] = round(float(np.mean(arr)), 3)
                row[f"{rec}_pct_ge1"] = round(float(np.mean(arr >= 1.0) * 100.0), 1)
            else:
                row[f"{rec}_median"] = np.nan
                row[f"{rec}_mean"] = np.nan
                row[f"{rec}_pct_ge1"] = np.nan
        audit_rows.append(row)

    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(BASE_DIR / "geo_mash_cohort_audit.csv", index=False)
    return cohorts, audit_df


def run_meta_analysis(cohorts: dict[str, dict[str, Any]]) -> pd.DataFrame:
    results: list[dict[str, Any]] = []
    for contrast_name, case_key, ctrl_key, gse_list in [
        ("MASH_vs_Control", "mash_mask", "ctrl_mask", ["GSE126848", "GSE162694", "GSE130970", "GSE213621"]),
        ("AdvancedFibrosis_F3F4_vs_F0F1", "f34_mask", "f01_mask", ["GSE162694", "GSE130970", "GSE213621"]),
    ]:
        contrast_rows: list[dict[str, Any]] = []
        for sym, ens, ent, pathway in GENE_PANEL:
            per_coh: dict[str, dict[str, float]] = {}
            effects, ses = [], []
            n_cases_pooled, n_ctrls_pooled = 0, 0
            for gse in gse_list:
                info = cohorts[gse]
                if sym not in info["expr_linear"]:
                    per_coh[gse] = {"log2fc": np.nan, "se": np.nan, "p": np.nan, "case_med": np.nan, "ctrl_med": np.nan}
                    continue
                lin = info["expr_linear"][sym]
                log2v = np.log2(lin + 1.0)
                xc = log2v[info[case_key]]
                x0 = log2v[info[ctrl_key]]
                lfc, se, p = welch_log2fc(xc, x0)
                per_coh[gse] = {
                    "log2fc": lfc,
                    "se": se,
                    "p": p,
                    "case_med": float(np.median(lin[info[case_key]])),
                    "ctrl_med": float(np.median(lin[info[ctrl_key]])),
                }
                if se > 1e-6:
                    effects.append(lfc)
                    ses.append(se)
                    n_cases_pooled += len(xc)
                    n_ctrls_pooled += len(x0)

            meta = dl_hksj_meta(effects, ses)
            rec: dict[str, Any] = {
                "contrast": contrast_name,
                "gene": sym,
                "ensembl_id": ens,
                "entrez_id": ent,
                "pathway": pathway,
                "k_cohorts": int(meta["k"]),
                "n_cases_pooled": n_cases_pooled,
                "n_ctrls_pooled": n_ctrls_pooled,
                "n_total_pooled": n_cases_pooled + n_ctrls_pooled,
                "meta_log2fc": round(meta["meta_log2fc"], 4) if not math.isnan(meta["meta_log2fc"]) else np.nan,
                "dl_se": round(meta["dl_se"], 4) if not math.isnan(meta["dl_se"]) else np.nan,
                "dl_ci_lo": round(meta["dl_ci_lo"], 4) if not math.isnan(meta["dl_ci_lo"]) else np.nan,
                "dl_ci_hi": round(meta["dl_ci_hi"], 4) if not math.isnan(meta["dl_ci_hi"]) else np.nan,
                "dl_p": meta["dl_p"],
                "hksj_se": round(meta["hksj_se"], 4) if not math.isnan(meta["hksj_se"]) else np.nan,
                "hksj_ci_lo": round(meta["hksj_ci_lo"], 4) if not math.isnan(meta["hksj_ci_lo"]) else np.nan,
                "hksj_ci_hi": round(meta["hksj_ci_hi"], 4) if not math.isnan(meta["hksj_ci_hi"]) else np.nan,
                "hksj_p": meta["hksj_p"],
                "I2_pct": round(meta["I2_pct"], 1) if not math.isnan(meta["I2_pct"]) else np.nan,
                "tau2": round(meta["tau2"], 5) if not math.isnan(meta["tau2"]) else np.nan,
            }
            for gse in ["GSE126848", "GSE162694", "GSE130970", "GSE213621"]:
                st = per_coh.get(gse, {"log2fc": np.nan, "se": np.nan, "p": np.nan, "case_med": np.nan, "ctrl_med": np.nan})
                rec[f"{gse}_log2fc"] = round(st["log2fc"], 4) if not math.isnan(st["log2fc"]) else np.nan
                rec[f"{gse}_se"] = round(st["se"], 4) if not math.isnan(st["se"]) else np.nan
                rec[f"{gse}_p"] = st["p"]
                rec[f"{gse}_case_med"] = round(st["case_med"], 3) if not math.isnan(st["case_med"]) else np.nan
                rec[f"{gse}_ctrl_med"] = round(st["ctrl_med"], 3) if not math.isnan(st["ctrl_med"]) else np.nan
            contrast_rows.append(rec)

        cdf = pd.DataFrame(contrast_rows)
        # BH FDR correction per contrast across all tested genes with finite p
        for pcol, qcol in [("dl_p", "dl_q"), ("hksj_p", "hksj_q")] + [(f"{g}_p", f"{g}_q") for g in gse_list]:
            mask = cdf[pcol].notna()
            cdf[qcol] = np.nan
            if mask.sum() > 0:
                cdf.loc[mask, qcol] = multipletests(cdf.loc[mask, pcol].to_numpy(dtype=float), method="fdr_bh")[1]
        results.append(cdf)

    out_df = pd.concat(results, ignore_index=True)
    out_df.to_csv(BASE_DIR / "geo_mash_liver_results.csv", index=False)
    return out_df


def main() -> None:
    print("=== PILLAR 1: OPEN TARGETS, TRIALS, VARIANTS & 4-COHORT MASH LIVER ATLAS ===")
    gt_df = fetch_opentargets_and_trials()
    print(f"Saved incretin_genetics_trials_summary.csv ({len(gt_df)} rows)")

    var_df = fetch_receptor_variants()
    print(f"Saved incretin_receptor_variants.csv ({len(var_df)} exact-matched variants)")

    cohorts, audit_df = load_geo_cohorts()
    print(f"Saved geo_mash_cohort_audit.csv ({len(audit_df)} cohorts, total N={audit_df['n_total_samples'].sum()})")
    print(audit_df[["cohort_gse", "n_total_samples", "n_mash_cases", "n_controls", "GCGR_median", "GLP1R_median", "GIPR_median", "THRB_median"]].to_string(index=False))

    res_df = run_meta_analysis(cohorts)
    print(f"\nSaved geo_mash_liver_results.csv ({len(res_df)} rows)")
    for contrast in ["MASH_vs_Control", "AdvancedFibrosis_F3F4_vs_F0F1"]:
        sub = res_df[res_df["contrast"] == contrast][
            ["gene", "pathway", "k_cohorts", "meta_log2fc", "dl_ci_lo", "dl_ci_hi", "dl_q", "hksj_ci_lo", "hksj_ci_hi", "hksj_p", "I2_pct"]
        ]
        print(f"\n--- {contrast} ---")
        print(sub.to_string(index=False))


if __name__ == "__main__":
    main()
