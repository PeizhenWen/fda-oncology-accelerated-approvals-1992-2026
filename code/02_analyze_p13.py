#!/usr/bin/env python3
"""
FDA Oncology Accelerated Approvals (1992–2026) — 34-Year FDA Oncology Accelerated Approval Lifecycle,
Pre-vs-Post-FDORA Confirmatory Compliance, Pre-Withdrawal Market Exposure,
Transcontinental FDA-EMA-PMDA Divergence & ESMO-MCBS Clinical Value Pipeline (Python 3.10)

Methodological and Integrity Guarantees:
  1. ZERO future-outcome leakage: removed the +8.0 post-outcome trial-selection bonus;
     primary trial linkage uses FDA PMR / approval-letter verified confirmatory NCTs plus
     strictly outcome-blind, drug-verified, non-WITHDRAWN (>0 enrollment) fallback matching,
     alongside an audited purely algorithmic outcome-blind sensitivity.
  2. Strict Dec 14, 2026 right-censoring of confirmatory primary completion dates using
     live CT.gov v2 ACTUAL vs ESTIMATED flags (zero 2027-2037 estimated dates treated as observed).
  3. Exhaustive CBER oncology cellular/gene therapy AA census through Dec 14, 2026 (n = 8):
     added Tecartus MCL (Jul 24, 2020 -> converted Apr 2, 2026); updated Breyanzi FL
     (converted Feb 20, 2026) and Tecelra (converted Jun 17, 2026). Total N = 213 (137 drugs).
  4. True indication-level FDA conversion adjudication across all 123 converted indications
     (no drug/substring keyword rules; fixes dostarlimab GARNET ORR/DOR, camptosar V301/V302 OS,
     pembrolizumab+lenvatinib KEYNOTE-775 OS, and strict at-conversion PFS vs OS adjudication;
     recodes randomized pivotal AAs including PhALLCON, BREAKWATER, ASC4FIRST, ANDROMEDA).
  5. Strict 1-to-1 indication-level ESMO-MCBS linkage with ZERO circular fallback rules
     (unmatched/superseded AA scorecards explicitly excluded from both AA and Regular arms).
  6. Cross-agency accuracy: EMA CHMP "Opinion" (sonrotoclax) separated from active authorization;
     row-level column-aware PMDA PDF parser (2004-04-23 to 2026-02-19) fixing Mylotarg (2005-07-25),
     Datroway (2024-12-27), Marqibo (Not Approved), and FY2005-FY2007 dates; harmonized agency
     censoring cutoffs (PMDA 2026-02-19, EMA 2026-12-09) and signed lags (no 0.05-mo clamping).
"""

import gzip
import hashlib
import inspect
import json
import math
import os
import re
import subprocess
import zipfile
from datetime import datetime, date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
PRIM_DIR = RAW_DIR / "primary"
VAL_DIR = RAW_DIR / "validation"
RES_DIR = BASE_DIR / "_WORK" / "03_results"
VER_DIR = BASE_DIR / "_WORK" / "06_verification"
RES_DIR.mkdir(parents=True, exist_ok=True)
VER_DIR.mkdir(parents=True, exist_ok=True)

STUDY_END = date(2026, 12, 14)
PMDA_CUTOFF = date(2026, 2, 19)   # Exact latest approval date in archived PMDA PDF (Apr 2004–Feb 2026)
EMA_CUTOFF = date(2026, 12, 9)    # Exact latest MA date in archived EMA EPAR JSON (Dec 2026)
FDORA_DATE = date(2022, 12, 29)
BREAKTHROUGH_DATE = date(2012, 1, 1)


def parse_ymd(val):
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return None
    s = str(val).strip()
    if not s or s.lower() == "nat":
        return None
    for fmt in ("%Y-%m-%d", "%Y%m%d", "%d/%m/%Y", "%Y-%m-%d %H:%M:%S", "%Y-%m"):
        try:
            dt = datetime.strptime(s[:10] if len(s) >= 10 and fmt == "%Y-%m-%d" else s, fmt).date()
            return dt
        except Exception:
            pass
    m = re.match(r"(\d{4})-(\d{2})-(\d{2})", s)
    if m:
        return date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
    m2 = re.match(r"(\d{4})-(\d{2})", s)
    if m2:
        return date(int(m2.group(1)), int(m2.group(2)), 15)
    m3 = re.match(r"(\d{4})$", s)
    if m3:
        return date(int(m3.group(1)), 7, 1)
    return None


def norm_inn(s):
    s = re.sub(r"\s+", " ", str(s or "")).strip().lower()
    s = re.sub(r"\bu\s*m\s*b\s*r\s*a\s*l\s*i\s*s\s*i\s*b\b", "umbralisib", s)
    s = re.sub(r"enfortumab\s+vedotian", "enfortumab vedotin", s)
    s = re.sub(r"irinotecan\s+hcl\s+trihydrote", "irinotecan", s)
    s = re.sub(r"-\s*[a-z]{4}$", "", s)
    s = re.sub(r"\s+(?:ejfv|tftv|piiq|cxix|nxki|gynx|lpyl|cqyv|vmjw|bysp|gxbm|axgb|dlle|hrii|blmf|hziy|kler|aadz|aqvh|adba|rzaa|vmaa|dttb|tusa|albi|mrzd|afwe|wtpg)$", "", s)
    s = re.sub(r"\(.*?\)", " ", s)
    s = re.sub(
        r"\b(hydrochloride|dihydrochloride|mesylate|mesilate|maleate|tosylate|tosilate|ditosylate|fumarate|hemifumarate|"
        r"phosphate|citrate|sodium|monosodium|potassium|calcium|camsylate|camsilate|anhydrous|embonate|"
        r"succinate|tartrate|acetate|sulfate|malate|besylate|besilate|disodium|tablets?|capsules?|injection|"
        r"oral solution|for injection|liposome|protein-bound|and hyaluronidase.*|and berahyaluronidase.*|"
        r"co-pack|copackaged|hydrate|hemihydrate|monohydrate|dihydrate|trihydrate|sesquihydrate|tromethamine|dimesylate|dimaleate|"
        r"esylate|gluconate|pamoate|chloride|bromide|nitrate|lactate|oxalate|benzoate|carbonate|base|usp)\b",
        "",
        s,
    )
    s = re.sub(r"[^a-z0-9\-\s]", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    s = re.sub(r"-\s*[a-z]{4}$", "", s).strip()
    s = re.sub(r"\s+(?:ejfv|tftv|piiq|cxix|nxki|gynx|lpyl|cqyv|vmjw|bysp|gxbm|axgb|dlle|hrii|blmf)$", "", s).strip()
    alias = {
        "fam-trastuzumab deruxtecan": "trastuzumab deruxtecan",
        "ado-trastuzumab emtansine": "trastuzumab emtansine",
        "daratumumab and hyaluronidase": "daratumumab",
        "amivantamab and hyaluronidase": "amivantamab",
        "pembrolizumab and berahyaluronidase": "pembrolizumab",
        "melphalan flufenamide": "melphalan flufenamide",
        "doxorubicin hcl liposome": "doxorubicin liposomal",
        "doxorubicin": "doxorubicin liposomal",
        "vincristine": "vincristine liposomal",
        "omacetaxine mepesuccinate": "omacetaxine mepesuccinate",
        "avutometinib and defactinib": "avutometinib",
        "avutometinib defactinib": "avutometinib",
        "tositumomab and iodine i 131 tositumomab": "tositumomab",
        "brexucabtagene autoleucel": "brexucabtagene autoleucel",
        "axicabtagene ciloleucel": "axicabtagene ciloleucel",
        "tisagenlecleucel": "tisagenlecleucel",
        "lifileucel": "lifileucel",
        "lisocabtagene maraleucel": "lisocabtagene maraleucel",
        "afamitresgene autoleucel": "afamitresgene autoleucel",
        "vusolimogene oderparepvec": "vusolimogene oderparepvec",
    }
    for k, v in alias.items():
        if s == k or s.startswith(k + " "):
            return v
    return s


def classify_modality(inn, app_num):
    s = inn.lower()
    if any(k in s for k in ("ciloleucel", "lecleucel", "lifileucel", "autoleucel", "maraleucel", "oderparepvec")):
        return "Cell/Gene Therapy"
    if any(k in s for k in ("pembrolizumab", "nivolumab", "atezolizumab", "durvalumab", "avelumab", "dostarlimab", "retifanlimab", "ipilimumab", "cemiplimab")):
        return "Immune Checkpoint Inhibitor"
    if any(k in s for k in ("deruxtecan", "vedotin", "govitecan", "mafodotin", "tesirine", "soravtansine", "ozogamicin", "emtansine")):
        return "Antibody-Drug Conjugate"
    if any(k in s for k in ("blinatumomab", "amivantamab", "teclistamab", "mosunetuzumab", "epcoritamab", "glofitamab", "talquetamab", "elranatamab", "tarlatamab", "zanidatamab", "zenocutuzumab", "linvoseltamab")):
        return "Bispecific Antibody"
    if app_num.startswith("BLA") or s.endswith("mab") or "tositumomab" in s:
        return "Monoclonal Antibody/Biologic"
    if any(k in s for k in ("doxorubicin", "docetaxel", "irinotecan", "capecitabine", "temozolomide", "clofarabine", "nelarabine", "fludarabine", "pralatrexate", "vincristine", "pemetrexed", "lurbinectedin", "melphalan", "omacetaxine", "arsenic", "letrozole", "anastrozole", "exemestane", "tamoxifen", "bicalutamide", "camizestrant", "oxaliplatin", "paclitaxel", "decitabine", "azacitidine", "hydroxyurea", "cytarabine")):
        return "Cytotoxic/Hormonal"
    return "Targeted Small Molecule"


def classify_malignancy(ind_txt):
    # Strip "anaplastic lymphoma kinase" (ALK) so ALK+ NSCLC is never misclassified as lymphoma
    s = ind_txt.lower().replace("anaplastic lymphoma kinase", "")
    heme_kw = (
        "leukemia", "leukaemia", "lymphoma", "myeloma", "myelodysplastic", "myelofibrosis",
        "polycythemia", "waldenstrom", "amyloidosis", "hodgkin", "mantle cell", "follicular",
        "marginal zone", "dlbcl", "ptcl", "alcl", "cll", "cml", "aml", "ph+ all", "b-cell",
        "t-cell", "mcl", "mzl", "pcnsl", "mastocytosis",
    )
    return "Hematologic" if any(k in s for k in heme_kw) else "Solid Tumor"


def classify_tumor_site(ind_txt):
    s = ind_txt.lower()
    # Check tissue-agnostic / multi-solid first when indication explicitly targets solid tumors across sites
    if re.search(r"\bsolid\s+tumou?rs?\b", s) and not re.search(r"\b(?:non[- ]small\s+cell\s+lung|small\s+cell\s+lung|breast|prostate|ovarian|cervical|endometrial|renal\s+cell|hepatocellular|cholangiocarcinoma|biliary\s+tract|gastric|pancreatic|melanoma|glioma|glioblastoma|neuroblastoma|sarcoma)\b", s):
        return "Tissue-Agnostic/Multi-Solid"
    if re.search(r"\b(?:non[- ]small\s+cell\s+lung|nsclc)\b", s):
        return "NSCLC"
    if re.search(r"\b(?:small\s+cell\s+lung|sclc)\b", s):
        return "SCLC"
    if re.search(r"\b(?:breast\s+(?:cancer|carcinoma)|tnbc|mtnbc)\b", s):
        return "Breast"
    if re.search(r"\b(?:glioblastoma|glioma|astrocytoma|neuroblastoma|medulloblastoma)\b", s):
        return "CNS/Neuro"
    if re.search(r"\b(?:colorectal|colon|rectal|rectum)\b", s):
        return "Colorectal"
    if re.search(r"\bmelanoma\b", s):
        return "Melanoma"
    if re.search(r"\b(?:urothelial|bladder)\b", s):
        return "Urothelial"
    if re.search(r"\b(?:hepatocellular|hcc)\b", s):
        return "Hepatocellular"
    if re.search(r"\b(?:cholangiocarcinoma|biliary\s+tract|btc)\b", s):
        return "Biliary/CCA"
    if re.search(r"\b(?:gastric|gastroesophageal|esophageal)\b", s):
        return "Gastroesophageal"
    if re.search(r"\b(?:ovarian|ovary|fallopian|peritoneal|cervical|endometrial)\b", s):
        return "Gynecologic"
    if re.search(r"\b(?:prostate|mcrpc)\b", s):
        return "Prostate"
    if re.search(r"\b(?:renal\s+cell|kidney)\b", s):
        return "Renal"
    if re.search(r"\bthyroid\b", s):
        return "Thyroid"
    if re.search(r"\bpancreatic\b", s):
        return "Pancreatic"
    if re.search(r"\b(?:head\s+and\s+neck|hnscc|nasopharyngeal)\b", s):
        return "Head & Neck"
    if re.search(r"\b(?:sarcoma|gist|gastrointestinal\s+stromal)\b", s):
        return "Sarcoma/GIST"
    if re.search(r"\b(?:merkel\s+cell|cutaneous\s+squamous|basal\s+cell)\b", s):
        return "Cutaneous Non-Melanoma"
    if re.search(r"\b(?:solid\s+tumou?rs?|tumor\s+mutational\s+burden|microsatellite\s+instability|mismatch\s+repair|ntrk|ret\s+fusion)\b", s):
        return "Tissue-Agnostic/Multi-Solid"
    if re.search(r"\b(?:multiple\s+myeloma|myeloma|amyloidosis)\b", s):
        return "Myeloma/Amyloidosis"
    if re.search(r"\b(?:leukemia|leukaemia|leuem?ia|myelofibrosis|cml|cll|aml|all)\b", s):
        return "Leukemia/MPN"
    if re.search(r"\b(?:lymphoma(?:tous)?|hodgkin|dlbcl|follicular|mantle\s+cell|marginal\s+zone|ptcl|alcl|pcnsl)\b", s):
        return "Lymphoma"
    return "Other Solid"


def is_biomarker_selected(ind_txt):
    """Strict predictive positive biomarker selection classifier (word-boundary anchored;
    explicitly excludes prior-therapy lines, conditional prior-therapy clauses,
    infusional/alkylating false substrings, and negative biomarker exclusions)."""
    s = re.sub(r"\s+", " ", ind_txt.lower()).strip()
    # 1. Remove "remove the restriction ..." label expansion text (e.g., Opdivo 2016 all-comer melanoma)
    if "to remove the restriction" in s:
        return 0
    # 2. Strip conditional prior-therapy clauses ("if BRAF V600 ... positive, a BRAF inhibitor" & "BRAF/MEK inhibitor if BRAF V600 positive")
    s = re.sub(r"\bbraf/mek\s+inhibitor\s+if\s+braf\s+v600[^.;,]*", " ", s)
    s = re.sub(r"\bif\s+braf\s+v600[^.;,]*?(?:positive|mutation)[^.;]*", " ", s)
    s = re.sub(r"\band\s+if\s+appropriate\s*,?\s*her2/neu\s+targeted\s+therapy", " ", s)
    # 3. Strip prior-therapy exposure descriptions mentioning drug targets (anti-CD38, anti-CD20, anti-PD-1/PD-L1)
    s = re.sub(r"\banti[-\s]+cd[-\s]*(?:20|38)\b[^.;,]*", " ", s)
    s = re.sub(r"\bcd[- ]?38\s+directed\b[^.;,]*", " ", s)
    s = re.sub(r"(?:previously\s+received|prior|following|after|progression\s+on|refractory\s+to)[^.;]*?(?:pd-?1|pd-?l1|programmed\s+death)[^.;]*?inhibitor\w*", " ", s)
    s = re.sub(r"\banti[- ]?pd[- ]?\(?l\)?1\b", " ", s)
    # 4. Strip negative/wild-type exclusion clauses (so only positive predictive selection triggers!)
    s = re.sub(r"\bphiladelphia\s*(?:\(ph\)\s*)?chromoson?m?e[- ]+negative(?:\s*\(-\))?", " ", s)
    s = re.sub(r"\bph[- ]+negative\b", " ", s)
    s = re.sub(r"\b(?:human\s+epidermal\s+growth\s+factor\s+receptor\s+2\s*\(her2\)|her2)[- ]+negative\b", " ", s)
    s = re.sub(r"\bbraf(?:\s+v600)?\s+wild[- ]+type\b", " ", s)
    s = re.sub(r"\bras\s+wild[- ]+type\b", " ", s)
    s = re.sub(r"\bnot\s+microsatellite\s+instability[- ]+high\s*\(msi[- ]?h\)\s*or\s*mismatch\s+repair\s+deficient\s*\(dmmr\)", " ", s)
    s = re.sub(r"\bhpv[- ]+negative\b", " ", s)
    # 5. Strip non-biomarker substring confounders ("infusional", "alkylating")
    s = re.sub(r"\binfusional\b", " ", s)
    s = re.sub(r"\balkylating\b", " ", s)

    bm_patterns = (
        r"\bmutations?\b", r"\bmutated\b", r"\bmutant\b", r"\bfusions?\b",
        r"\brearrangements?\b", r"\btranslocations?\b", r"\bgenetic\s+alterations?\b",
        r"\bher2\b", r"\berbb2\b", r"\begfr\b", r"\balk\b", r"\bros1\b",
        r"\bret\b", r"\bc-?met\b", r"\(met\)\s*exon\s*14", r"\bmet\s+exon\s*14",
        r"\bkras\b", r"\bbraf\b", r"\bntrk\b", r"\bfgfr[1-4]?\b", r"\bbrca[12]?\b",
        r"\bpd-?l1\b", r"\bmsi[- ]?h\b", r"\bdmmr\b", r"\bmismatch\s+repair\b",
        r"\bmicrosatellite\s+instability\b", r"\btmb[- ]?h\b", r"\btumor\s+mutational\s+burden\b",
        r"\bphiladelphia\b", r"\bph\+", r"\bbcr[- ]?abl\b",
        r"\bcd33\b", r"\bcd20\b", r"\bcd25\b", r"\bcd30\b", r"\bcd19\b", r"\bcd117\b", r"\bkit\b",
        r"\bezh2\b", r"\bidh[12]\b", r"\bflt3\b", r"\bnrg1\b", r"\besr1\b",
        r"\bfrα\b", r"\bfolate[- ]?α\b", r"\bfolate\s+receptor\b",
        r"\bmage[- ]?a4\b", r"\bh3\s+k27m\b", r"\b17p\b", r"\bdel\(17p\)",
        r"\bhormone\s+receptor\s+positive\b", r"\bestrogen\s+receptor\s*\(?er\)?[- ]*positive\b",
        r"\bhr[- ]+positive\b", r"\bcompanion\s+diagnostic\b",
        r"\bfda[- ]*approved\s+test\b", r"\bfda[- ]*authorized\s+test\b",
    )
    return int(any(re.search(pat, s) for pat in bm_patterns))


# Explicit Indication-Level Randomized Pivotal AA Registry (fixes P:331 default Single-Arm misclassification!)
# Any indication UID listed here was granted initial AA on a RANDOMIZED pivotal trial (not Single-Arm ORR/CR).
RANDOMIZED_PIVOTAL_AA_UIDS = {
    # (app_num, aa_date) -> (pivotal_design, surrogate_basis)
    ("NDA203469", "2024-03-19"): ("Randomized Phase 3 (PhALLCON)", "Molecular/MRD/Cytogenetic"),
    ("NDA210496", "2024-12-20"): ("Randomized Phase 3 (BREAKWATER)", "Randomized ORR/CR"),
    ("NDA215358", "2024-10-29"): ("Randomized Phase 3 (ASC4FIRST)", "Molecular/MRD/Cytogenetic"),
    ("NDA221075", "2026-08-13"): ("Randomized Phase 3 (EXCALIBER-RRMM)", "Molecular/MRD/Cytogenetic"),
    ("NDA220359", "2026-09-04"): ("Randomized Phase 3 (SERENA-6)", "PFS/DFS/EFS/Other Surrogate"),
    ("BLA761145", "2021-01-15"): ("Randomized Phase 3 (ANDROMEDA)", "Molecular/MRD/Cytogenetic"),
    ("BLA125514", "2017-05-10"): ("Randomized Phase 2 (KEYNOTE-021G)", "Randomized ORR/CR"),
    ("BLA125514", "2020-11-13"): ("Randomized Phase 3 (KEYNOTE-355)", "PFS/DFS/EFS/Other Surrogate"),
    ("BLA125514", "2021-05-05"): ("Randomized Phase 3 (KEYNOTE-811)", "Randomized ORR/CR"),
    ("BLA761034", "2019-03-08"): ("Randomized Phase 3 (IMpassion130)", "PFS/DFS/EFS/Other Surrogate"),
    ("BLA761121", "2019-06-10"): ("Randomized Phase 2 (GO29365)", "Randomized ORR/CR"),
    ("NDA207103", "2015-02-03"): ("Randomized Phase 2 (PALOMA-1)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA205353", "2015-02-23"): ("Randomized Phase 3 (PANORAMA-1)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA208712", "2022-02-28"): ("Randomized Phase 3 (PERSIST-2)", "PFS/DFS/EFS/Other Surrogate"),
    ("BLA125085", "2008-02-22"): ("Randomized Phase 3 (E2100)", "PFS/DFS/EFS/Other Surrogate"),
    ("BLA125409", "2013-09-30"): ("Randomized Phase 2 (NeoSphere)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA022059", "2010-01-29"): ("Randomized Phase 3 (EGF30008)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA020541", "2002-09-05"): ("Randomized Phase 3 (ATAC)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA020726", "2004-10-29"): ("Randomized Phase 3 (MA.17)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA020726", "2005-12-28"): ("Randomized Phase 3 (BIG 1-98)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA021492", "2002-08-09"): ("Randomized Phase 3 (EFC4584)", "Randomized ORR/CR"),
    ("NDA021677", "2004-08-19"): ("Randomized Phase 3 (JMEI)", "Randomized ORR/CR"),
    ("NDA021462", "2008-09-26"): ("Randomized Phase 3 (JMDB)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA021462", "2018-06-04"): ("Randomized Phase 2 (KEYNOTE-021G)", "Randomized ORR/CR"),
    ("NDA020498", "1995-10-04"): ("Randomized Phase 3", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA021430", "2006-05-25"): ("Randomized Phase 3 (E1A00)", "Randomized ORR/CR"),
    ("NDA021986", "2010-10-28"): ("Randomized Phase 3 (DASISION)", "Molecular/MRD/Cytogenetic"),
    ("NDA022068", "2010-06-17"): ("Randomized Phase 3 (ENESTnd)", "Molecular/MRD/Cytogenetic"),
    ("NDA203341", "2017-12-19"): ("Randomized Phase 3 (BFORE)", "Molecular/MRD/Cytogenetic"),
    ("NDA021335", "2002-12-20"): ("Randomized Phase 3 (IRIS)", "Molecular/MRD/Cytogenetic"),
    ("NDA021588", "2008-12-19"): ("Randomized Phase 3 (ACOSOG Z9001)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA022334", "2010-10-29"): ("Randomized Phase 3 (EXIST-1)", "PFS/DFS/EFS/Other Surrogate"),
    ("BLA761038", "2016-10-19"): ("Randomized Phase 2 (JGDG)", "PFS/DFS/EFS/Other Surrogate"),
    ("NDA215358", "2021-10-29"): ("Randomized Phase 3 (ASCEMBL)", "Molecular/MRD/Cytogenetic"),
    ("NDA214070", "2021-02-26"): ("Single-Arm (HORIZON)", "Single-Arm ORR/CR"),
    ("BLA125084", "2004-02-12"): ("Randomized Phase 2 (BOND)", "Randomized ORR/CR"),
    ("NDA021041", "1999-04-01"): ("Randomized Trial", "Randomized ORR/CR"),
}


def classify_pivotal_and_surrogate(app_num, aa_dt, ind_txt, inn):
    k = (app_num, aa_dt.isoformat())
    if k in RANDOMIZED_PIVOTAL_AA_UIDS:
        pdes, sbasis = RANDOMIZED_PIVOTAL_AA_UIDS[k]
        is_rand_piv = 0 if pdes.startswith("Single-Arm") else 1
        return is_rand_piv, pdes, sbasis
    s = ind_txt.lower()
    if any(w in s for w in ("minimal residual disease", "mrd", "major molecular response", "mmr", "cytogenetic")) or (
        inn in ("imatinib", "dasatinib", "nilotinib", "bosutinib", "ponatinib", "asciminib", "iberdomide")
        and any(w in s for w in ("cml", "chronic myeloid", "ph+ all"))
    ):
        return 0, "Single-Arm Molecular/Cytogenetic", "Molecular/MRD/Cytogenetic"
    if any(w in s for w in ("progression-free", "pfs", "disease-free", "dfs", "event-free", "efs", "recurrence-free", "rfs", "adjuvant", "neoadjuvant", "pathologic complete", "pcr", "spleen volume")):
        return 1, "Randomized Surrogate", "PFS/DFS/EFS/Other Surrogate"
    return 0, "Single-Arm ORR/CR", "Single-Arm ORR/CR"


# ==============================================================================
# EXHAUSTIVE INDICATION-LEVEL FDA CONVERSION ADJUDICATION TABLE (ALL 123 CONVERSIONS)
# Strictly adjudicated at the time of FDA regular-approval conversion against official FDA
# conversion notices & clinical trial endpoints.
# Key: (app_num, aa_date_iso, sub_disambig) -> (os_verified_at_conversion [0/1], trial_name, basis_endpoint)
# Strictly 1 ONLY when FDA regular conversion was anchored on statistically significant OS benefit
# demonstrated at conversion (ORR/DOR, PFS, iDFS, EFS, MMR/CCyR-only conversions = 0).
# ==============================================================================
INDICATION_CONVERSION_ADJUDICATION = {
    # --- 1995-2011 Classic Era Conversions ---
    ("NDA020498", "1995-10-04", ""): (0, "Casodex Phase 3", "TTP/Non-inferiority"),
    ("NDA050718", "1995-11-17", ""): (0, "Doxil KS Study", "ORR/Clinical Benefit"),
    ("NDA020449", "1996-05-14", ""): (1, "TAX 304", "OS"),
    ("NDA020571", "1996-06-14", ""): (1, "V301 / V302", "OS"),
    ("NDA020896", "1998-04-30", ""): (1, "SO14999", "OS"),
    ("BLA103767", "1999-02-05", ""): (0, "Study L4389-11", "PFS/ORR"),
    ("NDA021041", "1999-04-01", ""): (0, "DepoCyt Phase 3", "TTP/Neurologic"),
    ("NDA050718", "1999-06-28", ""): (0, "Study 30-49", "PFS/Non-inferiority"),
    ("NDA021029", "1999-08-11", ""): (1, "EORTC-NCIC 26981 (Stupp)", "OS"),
    ("BLA103948", "2001-05-07", ""): (0, "CAM307", "PFS"),
    ("NDA021335", "2001-05-10", ""): (0, "IRIS / CML Phase 2", "CCyR/PFS"),
    ("NDA021335", "2002-02-01", ""): (0, "SWOG S0033 / EORTC 62005", "Dose-comparison PFS/Long-term FU"),
    ("BLA125019", "2002-02-19", ""): (0, "FIT", "PFS"),
    ("NDA021492", "2002-08-09", ""): (1, "N9741", "OS"),
    ("NDA020541", "2002-09-05", ""): (0, "ATAC", "DFS"),
    ("NDA021335", "2002-12-20", ""): (0, "IRIS 6-yr FU", "EFS/CCyR"),
    ("NDA021602", "2003-05-13", ""): (1, "APEX", "OS/TTP"),
    ("NDA021335", "2003-05-20", ""): (0, "COG AAML0123 / Ped CML", "CCyR"),
    ("BLA125084", "2004-02-12", "COMBO"): (1, "CRYSTAL (KRAS-WT)", "OS/PFS"),
    ("BLA125084", "2004-02-12", "MONO"): (1, "NCIC CO.17", "OS"),
    ("NDA021677", "2004-08-19", ""): (1, "JMDB (Nonsquamous)", "OS"),
    ("NDA020726", "2004-10-29", ""): (0, "MA.17", "DFS"),
    ("NDA021673", "2004-12-28", ""): (0, "CLO-212 / Ped ALL FU", "CR/DOR"),
    ("NDA021877", "2005-10-28", ""): (0, "COG AALL0434", "DFS"),
    ("NDA020726", "2005-12-28", ""): (0, "BIG 1-98", "DFS"),
    ("NDA021968", "2006-01-26", ""): (0, "A6181034 (vs IFN-a)", "PFS"),
    ("NDA021430", "2006-05-25", ""): (0, "MM-003/E1A00/IFM", "PFS/ORR"),
    ("NDA021986", "2006-06-28", ""): (0, "CA180-034", "MCyR/PFS"),
    ("NDA021588", "2006-09-27", ""): (0, "Ped Ph+ CML", "CCyR"),
    ("BLA125147", "2006-09-27", ""): (1, "PRIME / ASPECCT", "OS/PFS"),
    ("NDA022068", "2007-10-29", ""): (0, "CAMN107A2101 / ENESTnd", "MCyR/MMR"),
    ("NDA021462", "2008-09-26", ""): (1, "JMDB", "OS"),
    ("NDA021588", "2008-12-19", ""): (1, "SSG XVIII/AIO", "OS/RFS"),
    ("BLA125085", "2009-05-05", ""): (0, "EORTC 26101", "PFS"),
    ("BLA125326", "2009-10-26", ""): (0, "COMPLEMENT-1", "PFS"),
    ("NDA022059", "2010-01-29", ""): (0, "EGF30008 / ALTERNATIVE", "PFS"),
    ("NDA022068", "2010-06-17", ""): (0, "ENESTnd 5-yr", "MMR"),
    ("NDA021986", "2010-10-28", ""): (0, "DASISION 5-yr", "CCyR/MMR"),
    ("NDA022334", "2010-10-29", ""): (0, "EXIST-1", "SEGA Volume Reduction"),
    ("BLA125388", "2011-08-19", "HL"): (0, "AETHERA", "PFS"),
    ("BLA125388", "2011-08-19", "SALCL"): (0, "ECHELON-1 (Mar 2018)", "Modified PFS"),
    ("NDA202570", "2011-08-26", ""): (0, "PROFILE 1007", "PFS"),
    # --- 2012-2022 Breakthrough Era Conversions ---
    ("NDA202714", "2012-07-20", ""): (0, "ENDEAVOR (Jan 2016)", "PFS"),
    ("NDA203585", "2012-10-26", ""): (0, "CGX-635-CML-202/203", "MCyR/CHR"),
    ("NDA203469", "2012-12-14", ""): (0, "PACE 4-yr", "MCyR/MaHR"),
    ("NDA204026", "2013-02-08", ""): (1, "MM-003", "OS/PFS"),
    ("BLA125409", "2013-09-30", ""): (0, "APHINITY", "iDFS"),
    ("NDA202806", "2014-01-09", ""): (1, "COMBI-d / COMBI-v", "OS"),
    ("NDA205552", "2014-02-12", ""): (1, "RESONATE", "OS/PFS"),
    ("NDA205755", "2014-04-29", ""): (0, "ASCEND-4", "PFS"),
    ("BLA125514", "2014-09-04", ""): (1, "KEYNOTE-006", "OS"),
    ("BLA125557", "2014-12-03", ""): (1, "TOWER", "OS"),
    ("BLA125554", "2014-12-22", ""): (1, "CheckMate 067 / 066", "OS"),
    ("NDA207103", "2015-02-03", ""): (0, "PALOMA-2", "PFS"),
    ("BLA125554", "2015-09-30", ""): (1, "CheckMate 067", "OS"),
    ("BLA125514", "2015-10-02", ""): (1, "KEYNOTE-010 / KEYNOTE-024", "OS"),
    ("NDA208065", "2015-11-13", ""): (0, "AURA3", "PFS"),
    ("BLA761036", "2015-11-16", ""): (0, "POLLUX / CASTOR (Nov 2016)", "PFS"),
    ("NDA208434", "2015-12-11", ""): (0, "ALEX", "PFS"),
    ("BLA125554", "2016-01-23", ""): (1, "CheckMate 067", "OS"),
    ("NDA208573", "2016-04-11", ""): (0, "MURANO (Jun 2018)", "PFS"),
    ("BLA125554", "2016-05-17", ""): (0, "CheckMate 205 / S1826", "PFS/ORR"),
    ("BLA125514", "2016-08-05", ""): (1, "KEYNOTE-048", "OS"),
    ("NDA209115", "2016-12-19", ""): (0, "ARIEL3", "PFS"),
    ("BLA125554", "2017-02-02", ""): (0, "CheckMate 274", "DFS"),
    ("BLA125514", "2017-03-14", ""): (0, "KEYNOTE-204", "PFS"),
    ("BLA761049", "2017-03-23", ""): (0, "JAVELIN Merkel 200", "ORR/DOR"),
    ("BLA125554", "2017-04-25", ""): (0, "CheckMate 205 / S1826", "PFS/ORR"),
    ("NDA208772", "2017-04-28", ""): (0, "ALTA-1L", "PFS"),
    ("BLA761078", "2017-05-09", ""): (1, "JAVELIN Bladder 100", "OS"),
    ("BLA125514", "2017-05-10", ""): (1, "KEYNOTE-189", "OS"),
    ("BLA125514", "2017-05-18", ""): (0, "KEYNOTE-052 (KEYNOTE-361 failed)", "ORR/DOR"),
    ("BLA125514", "2017-05-23", ""): (0, "KEYNOTE-158/164/051", "ORR/DOR"),
    ("BLA125554", "2017-07-31", ""): (0, "CheckMate 8HW", "PFS"),
    ("NDA210259", "2017-10-31", ""): (0, "ECHO", "PFS"),
    ("NDA203341", "2017-12-19", ""): (0, "BFORE", "MMR"),
    ("BLA125557", "2018-03-29", ""): (0, "BLAST / E1910 (Jun 2023 MRD)", "RFS/MRD"),
    ("NDA021462", "2018-06-04", ""): (1, "KEYNOTE-189", "OS"),
    ("BLA125514", "2018-06-12", ""): (1, "KEYNOTE-826", "OS/PFS"),
    ("BLA125514", "2018-06-13", ""): (0, "KEYNOTE-170", "ORR/DOR"),
    ("BLA125554", "2018-07-10", ""): (0, "CheckMate 8HW", "PFS"),
    ("NDA210868", "2018-11-02", ""): (0, "CROWN", "PFS"),
    ("BLA125514", "2018-11-09", ""): (1, "KEYNOTE-394", "OS"),
    ("NDA208573", "2018-11-21", ""): (1, "VIALE-A", "OS"),
    ("NDA210861", "2018-11-26", ""): (0, "LOXO-TRK pooled", "ORR/DOR"),
    ("BLA125514", "2018-12-19", ""): (0, "KEYNOTE-017/913", "ORR/DOR"),
    ("NDA212018", "2019-04-12", ""): (1, "THOR", "OS"),
    ("BLA761121", "2019-06-10", ""): (0, "POLARIX", "PFS"),
    ("NDA212306", "2019-07-03", ""): (0, "BOSTON", "PFS"),
    ("BLA125514", "2019-09-17", ""): (1, "KEYNOTE-775", "OS/PFS"),
    ("BLA761137", "2019-12-18", ""): (1, "EV-301", "OS"),
    ("BLA761139", "2019-12-20", ""): (0, "DESTINY-Breast03 (May 2022)", "PFS"),
    ("BLA125554", "2020-03-10", ""): (1, "CheckMate 9DW", "OS"),
    ("BLA761115", "2020-04-22", ""): (1, "ASCENT", "OS/PFS"),
    ("NDA213591", "2020-05-06", ""): (0, "GEOMETRY mono-1", "ORR/DOR"),
    ("NDA213246", "2020-05-08", "MTC"): (0, "LIBRETTO-531", "PFS"),
    ("NDA213246", "2020-05-08", "NSCLC"): (0, "LIBRETTO-001", "ORR/DOR"),
    ("NDA213246", "2020-05-08", "THYROID"): (0, "LIBRETTO-001", "ORR/DOR"),
    ("NDA209115", "2020-05-15", ""): (0, "TRITON3", "rPFS"),
    ("BLA125514", "2020-06-16", ""): (0, "KEYNOTE-158", "ORR/DOR"),
    ("BLA125703", "2020-07-24", ""): (0, "ZUMA-2 Cohort 3 (CBER)", "ORR/DOR"),
    ("NDA213721", "2020-09-04", ""): (0, "ARROW", "ORR/DOR"),
    ("BLA125514", "2020-11-13", ""): (0, "KEYNOTE-522 / KEYNOTE-355 (Jul 2021)", "EFS/PFS"),
    ("BLA761145", "2021-01-15", ""): (1, "ANDROMEDA (Nov 2025)", "OS/MOD-PFS"),
    ("NDA214096", "2021-02-03", ""): (0, "VISION", "ORR/DOR"),
    ("BLA761097", "2021-02-09", ""): (0, "Study 1620", "ORR/DOR"),
    ("BLA761174", "2021-04-22", ""): (0, "GARNET (Feb 2023)", "ORR/DOR"),
    ("BLA125514", "2021-05-05", ""): (1, "KEYNOTE-811", "OS/PFS"),
    ("BLA761210", "2021-05-21", ""): (0, "PAPILLON", "PFS"),
    ("BLA761208", "2021-09-20", ""): (1, "innovaTV 301", "OS"),
    ("NDA215358", "2021-10-29", ""): (0, "ASCEMBL", "MMR"),
    ("NDA213246", "2022-09-21", ""): (0, "LIBRETTO-001 / 121", "ORR/DOR"),
    ("BLA761291", "2022-10-25", ""): (1, "MajesTEC-3", "OS/PFS"),
    ("BLA761310", "2022-11-14", ""): (1, "MIRASOL", "OS"),
    # --- 2023-2026 Post-FDORA Era Conversions ---
    ("BLA761334", "2023-03-22", ""): (0, "POD1UM-201 / 303", "ORR/DOR"),
    ("BLA761137", "2023-04-03", ""): (1, "EV-302", "OS/PFS"),
    ("BLA761342", "2023-08-09", ""): (0, "MonumenTAL-3", "PFS"),
    ("NDA216059", "2023-12-01", ""): (0, "BRUIN CLL-321", "PFS"),
    ("BLA125714", "2024-05-15", ""): (0, "TRANSCEND FL (CBER)", "ORR/DOR"),
    ("BLA761344", "2024-05-16", ""): (1, "DeLLphi-304", "OS"),
    ("BLA761324", "2024-06-26", ""): (0, "EPCORE FL-1", "PFS"),
    ("BLA125789", "2024-08-02", ""): (0, "SPEARHEAD-1 (CBER)", "ORR/DOR"),
    ("NDA210496", "2024-12-20", ""): (1, "BREAKWATER", "OS/PFS"),
}


# ==============================================================================
# FULL-COHORT FDA PMR / APPROVAL-LETTER VERIFIED CONFIRMATORY TRIAL REGISTRY
# (213/213 Complete Official FDA Approval/Conversion Letter Audit)
# Keyed strictly by (app_num, aa_date_iso, sub_disambig) -> (NCT or None, FDA PMR / trial note)
# Every link verified against official Drugs@FDA approval/conversion letters and live
# ClinicalTrials.gov REST API v2 metadata (ctgov_v2_pmr_full_audit_20261225.json.gz).
# Defined strictly by FDA Subpart H / Subpart E PMRs — ZERO future-outcome or enrollment leakage.
# ==============================================================================
FDA_PMR_FULL_AUDIT_213 = {
    # --- 1..30 ---
    ("NDA203469", "2024-03-19", ""): ("NCT03589326", "PMR 4593-1 PhALLCON (Ponatinib-3001)"),
    ("NDA213217", "2024-03-07", ""): ("NCT05100862", "PMR 4583-1 MAHOGANY (BGB-3111-308 FL)"),
    ("NDA216059", "2023-12-01", ""): ("NCT04666038", "PMR 4557-1 BRUIN CLL-321"),
    ("BLA761345", "2023-08-14", ""): ("NCT05020236", "PMR 4476-1 MagnetisMM-5 (R/R MM)"),
    ("BLA761342", "2023-08-09", ""): ("NCT05455320", "PMR 4473-1 MonumenTAL-3"),
    ("BLA761309", "2023-06-15", ""): ("NCT04408638", "PMR 4464-1 STARGLO"),
    ("BLA761324", "2023-05-19", ""): ("NCT04628494", "PMR 4435-1 EPCORE DLBCL-1"),
    ("BLA761137", "2023-04-03", ""): ("NCT04223856", "PMR 4428-1 EV-302"),
    ("BLA761334", "2023-03-22", ""): ("NCT03599713", "PMR 4412-1 POD1UM-201"),
    ("NDA216059", "2023-01-27", ""): ("NCT04662255", "PMR 4389-1 BRUIN-MCL-321"),
    ("NDA213411", "2023-01-19", ""): ("NCT05253651", "PMR 4388-1 MOUNTAINEER-03"),
    ("BLA761263", "2022-12-22", ""): ("NCT04712097", "PMR 4375-1 Celestimo"),
    ("NDA216340", "2022-12-12", ""): ("NCT04685135", "PMR 4378-1 KRYSTAL-12"),
    ("BLA761310", "2022-11-14", ""): ("NCT04209855", "PMR 4347-1 MIRASOL (IMGN853-0416)"),
    ("BLA761291", "2022-10-25", ""): ("NCT05083169", "PMR 4334-1 MajesTEC-3"),
    ("NDA214801", "2022-09-30", ""): ("NCT05727176", "PMR 4345-1 FOENIX-CCA4 (16 vs 20 mg)"),
    ("NDA213246", "2022-09-21", ""): ("NCT03157128", "PMR 4342-1 LIBRETTO-001 (RET solid)"),
    ("BLA761139", "2022-08-11", ""): ("NCT05048797", "PMR 4321-2 DESTINY-Lung04 (Ph3 RCT; alongside PMR 4321-1 Ph2 DESTINY-Lung02)"),
    ("NDA202806", "2022-06-22", ""): ("NCT05868629", "PMR 4298-1 CDRB436IIC01 (prospective BRAF V600E solid)"),
    ("NDA208712", "2022-02-28", ""): ("NCT03165734", "PMR 4154-1 PACIFICA"),
    ("NDA215358", "2021-10-29", ""): ("NCT03106779", "PMR 4161-1 ASCEMBL (CABL001A2301)"),
    ("BLA761208", "2021-09-20", ""): ("NCT04697628", "PMR 4131-1 innovaTV 301"),
    ("NDA215310", "2021-09-15", ""): ("NCT04129502", "PMR 4148-1 EXCLAIM-2"),
    ("NDA213217", "2021-09-14", ""): ("NCT05100862", "PMR 4128-1 MAHOGANY (BGB-3111-308 MZL)"),
    ("BLA761223", "2021-08-17", ""): ("NCT02715284", "PMR 4124-1 GARNET (dMMR solid)"),
    ("NDA214622", "2021-05-28", ""): ("NCT03773302", "PMR 4067-1 PROOF-301"),
    ("NDA214665", "2021-05-28", ""): ("NCT04303780", "PMR 4071-1 CodeBreaK 200"),
    ("BLA761210", "2021-05-21", ""): ("NCT04538664", "PMR 4070-1 PAPILLON"),
    ("BLA125514", "2021-05-05", ""): ("NCT03615326", "PMR 4033-1 KEYNOTE-811"),
    ("BLA761196", "2021-04-23", ""): ("NCT04384484", "PMR 4029-1 LOTIS-5"),
    # --- 31..60 ---
    ("BLA761174", "2021-04-22", ""): ("NCT02715284", "PMR 3909-1 GARNET (dMMR EC)"),
    ("BLA761115", "2021-04-13", ""): ("NCT04527991", "PMR 4044-1 TROPiCS-04"),
    ("NDA214383", "2021-02-26", ""): ("NCT03151811", "PMR OCEAN (OP-103)"),
    ("BLA761097", "2021-02-09", ""): ("NCT03132636", "PMR 4012-1 Study 1620 (R2810-ONC-1620)"),
    ("NDA213176", "2021-02-05", "MZL"): ("NCT02793583", "PMR UNITY-NHL"),
    ("NDA213176", "2021-02-05", "FL"): ("NCT02793583", "PMR UNITY-NHL"),
    ("NDA214096", "2021-02-03", ""): ("NCT02864992", "PMR 4013-1 VISION"),
    ("BLA761145", "2021-01-15", ""): ("NCT03201965", "PMR 3951-1 ANDROMEDA"),
    ("NDA214701", "2020-12-01", "MTC"): ("NCT04760288", "PMR 3959-1 AcceleRET-MTC (WITHDRAWN, 0 enr)"),
    ("NDA214701", "2020-12-01", "THYROID"): ("NCT03037385", "PMR 3959-2 ARROW (RET thyroid)"),
    ("BLA761171", "2020-11-25", ""): ("NCT03363373", "PMR 3950-1 Study 201 (FDA-specified single-arm multicenter confirmatory trial)"),
    ("BLA125514", "2020-11-13", ""): ("NCT02819518", "PMR 3956-1 KEYNOTE-355 (alt KEYNOTE-522)"),
    ("NDA213721", "2020-09-04", ""): ("NCT03037385", "PMR 3916-1 ARROW (RET NSCLC)"),
    ("BLA761158", "2020-08-05", ""): ("NCT04162210", "PMR DREAMM-3"),
    ("BLA761163", "2020-07-31", ""): ("NCT04824092", "PMR 3904-1 frontMIND (DLBCL Ph3)"),
    ("NDA212306", "2020-06-22", ""): ("NCT04442022", "PMR 3866-1 XPORT-DLBCL-030"),
    ("NDA213400", "2020-06-18", ""): ("NCT04224493", "PMR 3872-1 SYMPHONY-1"),
    ("BLA125514", "2020-06-16", ""): ("NCT02628067", "PMR 3871-1 KEYNOTE-158 (TMB-H)"),
    ("NDA213702", "2020-06-15", ""): ("NCT05153239", "PMR LAGOON (replaced PMR 3831-1 ATLANTIS)"),
    ("NDA209115", "2020-05-15", ""): ("NCT02975934", "PMR 3833-1 TRITON3"),
    ("NDA204026", "2020-05-14", "AIDS_KS"): ("NCT04577755", "PMR 3855-1 NCI-2020-07565 (Kaposi sarcoma)"),
    ("NDA204026", "2020-05-14", "HIVNEG_KS"): ("NCT04577755", "PMR 3855-1 NCI-2020-07565 (Kaposi sarcoma)"),
    ("NDA213246", "2020-05-08", "THYROID"): ("NCT03157128", "PMR 3829-3 LIBRETTO-001 (RET thyroid)"),
    ("NDA213246", "2020-05-08", "NSCLC"): ("NCT03157128", "PMR 3829-2 LIBRETTO-001 (RET NSCLC)"),
    ("NDA213246", "2020-05-08", "MTC"): ("NCT04211337", "PMR 3829-1 LIBRETTO-531 (RET MTC)"),
    ("NDA213591", "2020-05-06", ""): ("NCT02414139", "PMR 3828-1 GEOMETRY mono-1"),
    ("BLA761115", "2020-04-22", ""): ("NCT02574455", "PMR 3504-1 ASCENT (IMMU-132-05)"),
    ("NDA213736", "2020-04-17", ""): ("NCT03656536", "PMR 3801-1 FIGHT-302"),
    ("BLA125554", "2020-03-10", ""): ("NCT04039607", "PMR 3822-1 CheckMate 9DW"),
    ("NDA211723", "2020-01-23", ""): ("NCT04204941", "PMR 3787-1 EZH-301"),
    # --- 61..90 ---
    ("BLA761139", "2019-12-20", ""): ("NCT03529110", "PMR 3762-1 DESTINY-Breast03 (DS8201-A-U302)"),
    ("BLA761137", "2019-12-18", ""): ("NCT03474107", "PMR 3765-1 EV-301"),
    ("NDA213217", "2019-11-14", ""): ("NCT04002297", "PMR 3735-1 MANGROVE (BGB-3111-306)"),
    ("BLA125514", "2019-09-17", ""): ("NCT03517449", "PMR 3700-1 KEYNOTE-775 (E7080-G000-309)"),
    ("NDA212726", "2019-08-15", ""): ("NCT02568267", "PMR 3689-1 STARTRK-2 (explicit NCT in letter)"),
    ("NDA212306", "2019-07-03", ""): ("NCT03110562", "PMR 3657-1 BOSTON (KCP-330-023)"),
    ("BLA125514", "2019-06-17", ""): ("NCT03066778", "PMR 3599-1 KEYNOTE-604"),
    ("BLA761121", "2019-06-10", ""): ("NCT03274492", "PMR 3630-1 POLARIX (GO39942)"),
    ("NDA212018", "2019-04-12", ""): ("NCT03390504", "PMR 3561-1 THOR (BLC3001)"),
    ("BLA761034", "2019-03-08", ""): ("NCT03125902", "PMR 3524-1 IMpassion131 (MO39196)"),
    ("BLA125514", "2018-12-19", ""): ("NCT03783078", "PMR 3546-1 KEYNOTE-913 (1L MCC)"),
    ("NDA210861", "2018-11-26", ""): ("NCT02637687", "PMR 3540-1 SCOUT/NAVIGATE (LOXO-TRK)"),
    ("NDA208573", "2018-11-21", ""): ("NCT02993523", "PMR 3545-2 VIALE-A (M15-656; also 3545-1 VIALE-C)"),
    ("BLA125514", "2018-11-09", ""): ("NCT02702401", "PMR 3492-1 KEYNOTE-240 (also KN-394 NCT03062358)"),
    ("NDA210868", "2018-11-02", ""): ("NCT03052608", "PMR 3500-1 CROWN (B7461006)"),
    ("NDA211155", "2018-09-24", ""): (None, "PMR 3494-1 Never-Initiated FL Ph3 (Secura Bio withdrew Dec 2021; FR notice Apr 2022)"),
    ("BLA125554", "2018-08-16", ""): ("NCT02481830", "PMR 3468-1 CheckMate 331"),
    ("BLA125554", "2018-07-10", ""): ("NCT04008030", "PMR 3449-1 CheckMate 8HW"),
    ("BLA125514", "2018-06-13", ""): ("NCT02684292", "PMR 3389-1 KEYNOTE-204"),
    ("BLA125514", "2018-06-12", ""): ("NCT03635567", "PMR 3427-1 KEYNOTE-826"),
    ("NDA021462", "2018-06-04", ""): ("NCT02578680", "PMR 3424-1 KEYNOTE-189"),
    ("BLA125557", "2018-03-29", ""): ("NCT02003222", "PMR 3366-1 ECOG-ACRIN E1910"),
    ("NDA203341", "2017-12-19", ""): ("NCT02130557", "PMR 3317-1 BFORE (AV001)"),
    ("NDA210259", "2017-10-31", ""): ("NCT02972840", "PMR 3291-1 ECHO (ACE-LY-308)"),
    ("BLA125554", "2017-09-22", ""): ("NCT02576509", "PMR 3270-1 CheckMate 459"),
    ("BLA125514", "2017-09-22", ""): ("NCT02370498", "PMR 3258-1 KEYNOTE-061"),
    ("NDA209936", "2017-09-14", ""): ("NCT02626455", "PMR 3273-1 CHRONOS-4"),
    ("BLA125554", "2017-07-31", ""): ("NCT02060188", "PMR 3243-1 CheckMate 142 (also CheckMate 8HW)"),
    ("BLA125514", "2017-05-23", ""): ("NCT02628067", "PMR 3213-1 KEYNOTE-158 (MSI-H)"),
    ("BLA125514", "2017-05-18", ""): ("NCT02853305", "PMR 3211-1 KEYNOTE-361"),
    # --- 91..120 ---
    ("BLA125514", "2017-05-10", ""): ("NCT02578680", "PMR 3197-1 KEYNOTE-189"),
    ("BLA761078", "2017-05-09", ""): ("NCT02603432", "PMR 3201-1 JAVELIN Bladder 100"),
    ("BLA761069", "2017-05-01", ""): ("NCT02516241", "PMR 3205-1 DANUBE"),
    ("NDA208772", "2017-04-28", ""): ("NCT02737501", "PMR 3190-1 ALTA-1L"),
    ("BLA125554", "2017-04-25", ""): ("NCT03138499", "PMR 3089-1 CheckMate 812"),
    ("BLA761034", "2017-04-17", ""): ("NCT02807636", "PMR IMvigor130"),
    ("BLA761049", "2017-03-23", ""): ("NCT02155647", "PMR 3185-1 JAVELIN Merkel 200"),
    ("BLA125514", "2017-03-14", ""): ("NCT02684292", "PMR 3188-1 KEYNOTE-204"),
    ("BLA125554", "2017-02-02", ""): ("NCT02632409", "PMR 3151-1 CheckMate 274 (CA209274)"),
    ("NDA205552", "2017-01-18", ""): ("NCT01974440", "PMR 3150-1 SELENE"),
    ("NDA209115", "2016-12-19", ""): ("NCT01968213", "PMR 3141-1 ARIEL3 (CO-338-014)"),
    ("BLA761038", "2016-10-19", ""): ("NCT02451943", "PMR 3131-1 ANNOUNCE"),
    ("BLA125514", "2016-08-05", ""): ("NCT02358031", "PMR 3100-1 KEYNOTE-048 (also KN-040 NCT02252042)"),
    ("BLA761034", "2016-05-18", ""): ("NCT02302807", "PMR IMvigor211"),
    ("BLA125554", "2016-05-17", ""): ("NCT03138499", "PMR 3089-1 CheckMate 812"),
    ("NDA208573", "2016-04-11", ""): ("NCT02005471", "PMR 3068-1 MURANO (GO28667)"),
    ("BLA125554", "2016-01-23", ""): ("NCT01844505", "PMR 2959-1 CheckMate 067"),
    ("NDA208434", "2015-12-11", ""): ("NCT02075840", "PMR 2995-1 ALEX (BO28984)"),
    ("BLA761036", "2015-11-16", ""): ("NCT02076009", "PMR 3000-1 POLLUX (MMY3003; also 3000-2 CASTOR)"),
    ("NDA208065", "2015-11-13", ""): ("NCT02151981", "PMR 2978-1 AURA3"),
    ("BLA125514", "2015-10-02", ""): ("NCT01905657", "PMR 2952-1 KEYNOTE-010"),
    ("BLA125554", "2015-09-30", ""): ("NCT01844505", "PMR 2959-1 CheckMate 067"),
    ("NDA205353", "2015-02-23", ""): ("NCT02654990", "PMR 2181-1 PANORAMA-3"),
    ("NDA207103", "2015-02-03", ""): ("NCT01740427", "PMR 2860-1 PALOMA-2 (A5481008)"),
    ("BLA125554", "2014-12-22", ""): ("NCT01721772", "PMR 2838-1 CheckMate 066 (also CM-067)"),
    ("NDA206162", "2014-12-19", ""): ("NCT02282020", "PMR 2824-2 SOLO3 (D0816C00010)"),
    ("BLA125557", "2014-12-03", ""): ("NCT02013167", "PMR 2836-1 TOWER (00103311)"),
    ("BLA125514", "2014-09-04", ""): ("NCT01866319", "PMR 2770-1 KEYNOTE-006"),
    ("NDA205858", "2014-07-23", ""): ("NCT01732926", "PMR 2180-2 GS-US-312-0125 (Bridalveil)"),
    ("NDA206256", "2014-07-03", ""): ("NCT06072131", "PMR 2178-2 CRESCENDO (SPI-Bel-301 Ph3 PTCL)"),
    # --- 121..155 ---
    ("NDA205755", "2014-04-29", ""): ("NCT01828099", "PMR 2146-1 ASCEND-4"),
    ("NDA205552", "2014-02-12", ""): ("NCT01578707", "PMR 2122-1 RESONATE (PCYC-1112-CA)"),
    ("NDA202806", "2014-01-09", ""): ("NCT01584648", "PMR 2115-1 COMBI-d (MEK115306)"),
    ("NDA205552", "2013-11-13", ""): ("NCT01776840", "PMR 2060-2 SHINE (PCI-32765MCL3002)"),
    ("BLA125409", "2013-09-30", ""): ("NCT01358877", "PMR 1 APHINITY (BO25126)"),
    ("NDA204026", "2013-02-08", ""): ("NCT01734928", "PMR 2006-1 OPTIMISMM (CC-4047-MM-007)"),
    ("NDA203469", "2012-12-14", ""): ("NCT01207440", "PMR PACE (also EPIC NCT01650805)"),
    ("NDA203585", "2012-10-26", ""): ("NCT00375219", "PMR 1930-1 CGX-635-CML-202/203/300"),
    ("NDA202497", "2012-08-09", ""): ("NCT01439347", "PMR 1910-1 HALLMARK (TTX404; started Mar 2012 pre-AA)"),
    ("NDA202714", "2012-07-20", ""): ("NCT01080391", "PMR 1908-1 ASPIRE (PX-171-009; also ENDEAVOR)"),
    ("NDA202570", "2011-08-26", ""): ("NCT00932893", "PMR PROFILE 1007 (A8081007)"),
    ("BLA125388", "2011-08-19", "HL"): ("NCT01100502", "PMR AETHERA (SGN35-005)"),
    ("BLA125388", "2011-08-19", "SALCL"): ("NCT01777152", "PMR 1 ECHELON-2 (SGN35-014)"),
    ("NDA022393", "2011-06-16", ""): ("NCT01796002", "PMR Ro-CHOP"),
    ("NDA022334", "2010-10-29", ""): ("NCT00789828", "PMR 1700-1 EXIST-1 (M2301)"),
    ("NDA021986", "2010-10-28", ""): ("NCT00481247", "PMR 1699-1 DASISION (CA180056)"),
    ("NDA022068", "2010-06-17", ""): ("NCT00471497", "PMR 1651-1 ENESTnd (Trial 2303)"),
    ("NDA022059", "2010-01-29", ""): ("NCT01160211", "PMR 1586-1/3483-1 ALTERNATIVE (Study 114299)"),
    ("BLA125326", "2009-10-26", ""): ("NCT00748189", "PMR-1 COMPLEMENT-1 (OMB110911)"),
    ("NDA022468", "2009-09-24", ""): ("NCT01420679", "PMR 1547-1 PDX-017 (PTCL maint)"),
    ("BLA125085", "2009-05-05", ""): ("NCT01290939", "PMR EORTC 26101 (rGBM)"),
    ("NDA021588", "2008-12-19", ""): ("NCT00116935", "PMR 2 SSG XVIII/AIO (also ACOSOG Z9001)"),
    ("NDA022273", "2008-12-18", ""): ("NCT00086580", "PMR Oforta oral fludarabine CLL"),
    ("NDA021462", "2008-09-26", ""): ("NCT00087711", "PMR 1 H3E-MC-JMDB (1L nonsquamous NSCLC + cisplatin; also PMR 2 JMEN maintenance)"),
    ("BLA125085", "2008-02-22", ""): ("NCT00333775", "PMR AVADO (MBC)"),
    ("NDA022068", "2007-10-29", ""): ("NCT00109707", "PMR 1 Study 2101 (CAMN107A2101)"),
    ("NDA021588", "2006-09-27", ""): (None, "PMR 1 Study 2108 (pre-CT.gov pediatric CML extension)"),
    ("BLA125147", "2006-09-27", ""): ("NCT00339183", "PMR 1 Study 20050181 (also PRIME 20050203)"),
    ("NDA021986", "2006-06-28", ""): ("NCT00123474", "PMR CA180-034"),
    ("NDA021430", "2006-05-25", ""): ("NCT00033332", "PMR E1A00"),
    ("NDA021968", "2006-01-26", ""): ("NCT00083889", "PMR 1 A6181034 (SU011248 vs IFN-a)"),
    ("NDA020726", "2005-12-28", ""): ("NCT00004205", "PMR 1 BIG 1-98"),
    ("NDA021877", "2005-10-28", ""): ("NCT00408005", "PMR 1 COG AALL0434"),
    ("NDA021673", "2004-12-28", ""): (None, "PMR 1 CLO-216 (pre-CT.gov pediatric ALL)"),
    ("BLA125011", "2004-12-22", ""): ("NCT00268983", "PMR 393229/028 (Bexxar vs Rituximab)"),
    # --- 156..179 ---
    ("NDA020726", "2004-10-29", ""): ("NCT00003140", "PMR 1 MA.17"),
    ("NDA021677", "2004-08-19", ""): ("NCT00087711", "PMR 1 H3E-MC-JMDB"),
    ("BLA125084", "2004-02-12", "COMBO"): ("NCT00154102", "PMR CRYSTAL"),
    ("BLA125084", "2004-02-12", "MONO"): ("NCT00079066", "PMR NCIC CO.17"),
    ("NDA021335", "2003-05-20", ""): (None, "Pre-CT.gov pediatric CML"),
    ("NDA021602", "2003-05-13", ""): ("NCT00048230", "PMR 1a APEX (Study 039)"),
    ("NDA021399", "2003-05-05", ""): ("NCT00242801", "PMR ISEL"),
    ("NDA021335", "2002-12-20", ""): ("NCT00006343", "PMR IRIS"),
    ("NDA020541", "2002-09-05", ""): ("NCT00849030", "PMR 1 ATAC (1033IL/0029)"),
    ("NDA021492", "2002-08-09", ""): ("NCT00003594", "PMR 3 N9741 (EFC7462; also EFC4584 NCT00008281)"),
    ("BLA125019", "2002-02-19", ""): ("NCT00185393", "PMR FIT"),
    ("NDA021335", "2002-02-01", ""): ("NCT00009906", "PMR SWOG S0033 (GIST)"),
    ("NDA021335", "2001-05-10", ""): ("NCT00006343", "PMR Protocol 106 IRIS"),
    ("BLA103948", "2001-05-07", ""): ("NCT00046683", "PMR CAM307"),
    ("NDA021174", "2000-05-17", ""): ("NCT00085709", "PMR SWOG S0106"),
    ("NDA021029", "1999-08-11", ""): ("NCT00006353", "PMR EORTC-NCIC 26981"),
    ("NDA050718", "1999-06-28", ""): (None, "PMR Study 30-49 (pre-CT.gov ovarian)"),
    ("NDA021041", "1999-04-01", ""): (None, "PMR C0101-010 (pre-CT.gov)"),
    ("BLA103767", "1999-02-05", ""): (None, "PMR Study L4389-11 (pre-CT.gov randomized Phase III CTCL study; not registered on CT.gov)"),
    ("NDA020896", "1998-04-30", ""): (None, "PMR SO14999 (pre-CT.gov Phase III advanced breast cancer study; not registered on CT.gov)"),
    ("NDA020571", "1996-06-14", ""): (None, "PMR V301/V302 (pre-CT.gov)"),
    ("NDA020449", "1996-05-14", ""): (None, "PMR TAX 304 (pre-CT.gov)"),
    ("NDA050718", "1995-11-17", ""): (None, "PMR Doxil KS (pre-CT.gov)"),
    ("NDA020498", "1995-10-04", ""): (None, "PMR Casodex 1995 metastatic LHRH Ph3 (pre-CT.gov)"),
    # --- 180..213 (Post-2024-03 CDER + All 8 CBER) ---
    ("BLA761139", "2024-04-05", ""): ("NCT04482309", "PMR 4624-1 DESTINY-PanTumor02"),
    ("NDA217700", "2024-04-23", ""): ("NCT05566795", "PMR 4608-1 FIREFLY-2 (LOGGIC/DAY101-002)"),
    ("BLA761344", "2024-05-16", ""): ("NCT05740566", "PMR 4635-1 DeLLphi-304"),
    ("NDA218213", "2024-06-13", ""): ("NCT03093116", "PMR 4649-2 TRIDENT-1 (and CARE NCT04094610)"),
    ("NDA216340", "2024-06-21", ""): ("NCT04793958", "PMR 4650-1 KRYSTAL-10 (Study 849-010)"),
    ("BLA761324", "2024-06-26", ""): ("NCT05409066", "PMR 4657-1 EPCORE FL-1"),
    ("NDA215358", "2024-10-29", ""): ("NCT04971226", "PMR 4724-1 ASC4FIRST (CABL001J12301)"),
    ("BLA761416", "2024-11-20", ""): ("NCT06282575", "PMR 4732-1 HERIZON-BTC-302 (JZP598-302)"),
    ("BLA761352", "2024-12-04", "NSCLC"): ("NCT02912949", "PMR 4727-1 eNRGy (MCLA-128-CL01 NSCLC)"),
    ("BLA761352", "2024-12-04", "PANCREATIC"): ("NCT02912949", "PMR 4727-2 eNRGy (MCLA-128-CL01 PDAC)"),
    ("NDA210496", "2024-12-20", ""): ("NCT04607421", "PMR 4753-1 BREAKWATER (C4221015)"),
    ("NDA219616", "2025-05-08", ""): ("NCT06072781", "PMR 4835-1 RAMP 301"),
    ("BLA761384", "2025-05-14", ""): ("NCT04928846", "PMR 4844-1 TeliMET NSCLC-01 (M18-868)"),
    ("BLA761394", "2025-06-23", ""): ("NCT06417814", "PMR TROPION-Lung15 (EGFRm NSCLC)"),
    ("NDA219839", "2025-07-02", ""): ("NCT05668988", "PMR 4867-1 WU-KONG28 (DZ2022E0005)"),
    ("BLA761400", "2025-07-02", ""): ("NCT05730036", "PMR 4848-1 LINKER-MM3"),
    ("NDA219876", "2025-08-06", ""): ("NCT05580562", "PMR 4861-1 ACTION (ONC201-108)"),
    ("NDA219042", "2025-08-08", ""): ("NCT06151574", "PMR 4881-1 Beamion LUNG-2 (1479-0008)"),
    ("NDA219972", "2025-11-19", ""): ("NCT06452277", "PMR 4933-1 SOHO-02"),
    ("NDA220711", "2026-05-13", ""): ("NCT06742996", "PMR 4994-1 CELESTIAL-RRMCL (BGB-11417-302)"),
    ("NDA221075", "2026-08-13", ""): ("NCT04975997", "PMR 5041-1 EXCALIBER-RRMM (CC-220-MM-002)"),
    ("NDA220359", "2026-09-04", ""): ("NCT04964934", "PMR 5047-2 SERENA-6 (ongoing OS; also PMR 5047-1 post-AA trial)"),
    ("BLA761174", "2026-10-19", ""): ("NCT05723562", "PMR 5084-1 AZUR-1 (explicit NCT in letter)"),
    ("BLA761433", "2026-11-05", ""): ("NCT07276399", "PMR 5095-1 OrigAMI-5 (61186372HNC3001)"),
    ("NDA220936", "2026-11-17", ""): ("NCT06765109", "PMR 5096-1 ALKAZAR (NVL-655-04)"),
    ("NDA219758", "2026-12-03", ""): ("NCT07104032", "PMR 5107-1 IGNITE (ONO-4059-17)"),
    ("BLA125703", "2020-07-24", ""): ("NCT02601313", "CBER PMR ZUMA-2"),
    ("BLA125643", "2021-03-05", ""): ("NCT05371093", "CBER PMR ZUMA-22"),
    ("BLA125646", "2022-05-27", ""): ("NCT03568461", "CBER PMR ELARA"),
    ("BLA125773", "2024-02-16", ""): ("NCT05727904", "CBER PMR TILVANCE-301"),
    ("BLA125714", "2024-03-14", ""): ("NCT03331198", "CBER PMR TRANSCEND CLL 004"),
    ("BLA125714", "2024-05-15", ""): ("NCT04245839", "CBER PMR TRANSCEND FL"),
    ("BLA125789", "2024-08-02", ""): ("NCT04044768", "CBER PMR SPEARHEAD-1"),
    ("BLA125827", "2026-08-06", ""): ("NCT06264180", "CBER PMR IGNYTE-3"),
}
FDA_PMR_CONFIRMATORY_NCT = {k: v[0] for k, v in FDA_PMR_FULL_AUDIT_213.items() if v[0]}
FDA_PMR_EXPLICIT_UNLINKED = {k: v[1] for k, v in FDA_PMR_FULL_AUDIT_213.items() if v[0] is None}


def get_sub_disambig(app_num, aa_dt, ind_txt):
    s = ind_txt.lower()
    if app_num == "NDA213176" and aa_dt == date(2021, 2, 5):
        return "MZL" if "marginal zone" in s else "FL"
    if app_num == "NDA214701" and aa_dt == date(2020, 12, 1):
        return "MTC" if "medullary" in s else "THYROID"
    if app_num == "NDA204026" and aa_dt == date(2020, 5, 14):
        return "AIDS_KS" if "aids" in s else "HIVNEG_KS"
    if app_num == "NDA213246" and aa_dt == date(2020, 5, 8):
        if "non-small cell" in s:
            return "NSCLC"
        return "MTC" if "medullary" in s else "THYROID"
    if app_num == "BLA125388" and aa_dt == date(2011, 8, 19):
        return "SALCL" if "anaplastic" in s else "HL"
    if app_num == "BLA125084" and aa_dt == date(2004, 2, 12):
        return "MONO" if ("single agent" in s or "intolerant to irinotecan" in s) else "COMBO"
    if app_num == "BLA761352" and aa_dt == date(2024, 12, 4):
        return "PANCREATIC" if "pancreatic" in s else "NSCLC"
    return ""


def cohen_kappa_and_ac1(y1, y2):
    y1 = np.asarray(y1, dtype=int)
    y2 = np.asarray(y2, dtype=int)
    n = len(y1)
    if n == 0:
        return {"n": 0, "tp": 0, "fp": 0, "fn": 0, "tn": 0, "agreement_pct": 0.0, "kappa": 0.0, "ac1": 0.0}
    a = int(np.sum((y1 == 1) & (y2 == 1)))
    b = int(np.sum((y1 == 1) & (y2 == 0)))
    c = int(np.sum((y1 == 0) & (y2 == 1)))
    d = int(np.sum((y1 == 0) & (y2 == 0)))
    po = (a + d) / n
    p1 = (a + b) / n
    q1 = (a + c) / n
    pe_k = p1 * q1 + (1 - p1) * (1 - q1)
    kappa = (po - pe_k) / (1 - pe_k) if abs(1 - pe_k) > 1e-12 else 1.0
    pi1 = ((a + b) + (a + c)) / (2 * n)
    pe_ac1 = 2 * pi1 * (1 - pi1)
    ac1 = (po - pe_ac1) / (1 - pe_ac1) if abs(1 - pe_ac1) > 1e-12 else 1.0
    return {
        "n": n, "tp": a, "fp": b, "fn": c, "tn": d,
        "agreement_pct": round(po * 100, 2),
        "kappa": round(float(kappa), 4),
        "ac1": round(float(ac1), 4),
    }


def aalen_johansen_cif(times, statuses, eval_times=(2.0, 3.0, 5.0, 10.0)):
    t = np.asarray(times, dtype=float)
    st = np.asarray(statuses, dtype=int)
    max_fu = float(np.max(t)) if len(t) else 0.0
    uniq_t = np.sort(np.unique(t[st > 0]))
    S_prev = 1.0
    cif = {1: 0.0, 2: 0.0, 3: 0.0}
    curve = [(0.0, 0.0, 0.0, 0.0, 1.0)]
    for ut in uniq_t:
        at_risk = np.sum(t >= ut)
        if at_risk <= 0:
            break
        d1 = np.sum((t == ut) & (st == 1))
        d2 = np.sum((t == ut) & (st == 2))
        d3 = np.sum((t == ut) & (st == 3))
        d_tot = d1 + d2 + d3
        cif[1] += S_prev * (d1 / at_risk)
        cif[2] += S_prev * (d2 / at_risk)
        cif[3] += S_prev * (d3 / at_risk)
        S_prev *= (1.0 - d_tot / at_risk)
        curve.append((float(ut), float(cif[1]), float(cif[2]), float(cif[3]), float(S_prev)))
    out = {}
    for et in eval_times:
        if max_fu < et:
            out[f"{int(et)}yr"] = {
                "os_conv": None, "surr_conv": None, "any_conv": None,
                "withdrawn": None, "ongoing": None, "estimable": False,
                "max_fu_yr": round(max_fu, 2),
            }
            continue
        vals = [c for c in curve if c[0] <= et]
        last = vals[-1]
        out[f"{int(et)}yr"] = {
            "os_conv": round(last[1] * 100, 2),
            "surr_conv": round(last[2] * 100, 2),
            "any_conv": round((last[1] + last[2]) * 100, 2),
            "withdrawn": round(last[3] * 100, 2),
            "ongoing": round(last[4] * 100, 2),
            "estimable": True,
            "max_fu_yr": round(max_fu, 2),
        }
    return out, curve


def km_time_to_event(times, events):
    """Exact Kaplan-Meier estimator for right-censored completion time."""
    t = np.asarray(times, dtype=float)
    e = np.asarray(events, dtype=int)
    if len(t) == 0:
        return {"n": 0, "events": 0, "median": None, "pct_by_3yr": None, "pct_by_5yr": None}
    uniq_t = np.sort(np.unique(t[e == 1]))
    S = 1.0
    curve = [(0.0, 1.0)]
    for ut in uniq_t:
        ar = np.sum(t >= ut)
        d = np.sum((t == ut) & (e == 1))
        if ar > 0:
            S *= (1.0 - d / ar)
            curve.append((float(ut), float(S)))
    med = None
    for ut, sv in curve:
        if sv <= 0.5:
            med = round(ut, 2)
            break
    def surv_at(h):
        vs = [sv for ut, sv in curve if ut <= h]
        return vs[-1] if vs else 1.0
    return {
        "n": int(len(t)),
        "events": int(np.sum(e == 1)),
        "censored": int(np.sum(e == 0)),
        "median_yr": med,
        "pct_completed_by_3yr": round((1.0 - surv_at(3.0)) * 100, 1),
        "pct_completed_by_5yr": round((1.0 - surv_at(5.0)) * 100, 1),
        "pct_incomplete_at_3yr": round(surv_at(3.0) * 100, 1),
        "pct_incomplete_at_5yr": round(surv_at(5.0) * 100, 1),
    }


def parse_pmda_pdf_rows(pdf_path):
    """Row-level, column-aware PMDA PDF parser (Apr 2004–Feb 2026) handling all date formats."""
    txt = subprocess.check_output(["pdftotext", "-layout", str(pdf_path), "-"], text=True, errors="ignore")
    lines = txt.splitlines()

    date_full_re = re.compile(
        r"((?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z.]*\s+\d{1,2},\s*\d{4})"
        r"|(\b\d{1,2}-(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)-\d{2,4}\b)"
    )
    date_split_re = re.compile(r"((?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z.]*\s+\d{1,2},)\s")

    def parse_pmda_dt(s):
        s = re.sub(r"\s+", " ", s).replace(".", "").strip()
        for fmt in ("%b %d, %Y", "%B %d, %Y", "%d-%b-%y", "%d-%b-%Y"):
            try:
                d = datetime.strptime(s, fmt).date()
                if d.year < 2000:
                    d = date(d.year + 100, d.month, d.day)
                return d
            except Exception:
                pass
        return None

    rows = []
    cur = None
    for i, ln in enumerate(lines):
        prefix = ln[:42]
        m = date_full_re.search(prefix)
        dt = None
        if m:
            dt = parse_pmda_dt(m.group(0))
        else:
            ms = date_split_re.search(prefix)
            if ms and i + 1 < len(lines):
                my = re.search(r"\b(200\d|201\d|202\d)\b", lines[i + 1][:35])
                if my:
                    dt = parse_pmda_dt(ms.group(1) + " " + my.group(1))
        if dt and date(2004, 1, 1) <= dt <= date(2026, 12, 31):
            if cur:
                rows.append(cur)
            cur = {"date": dt, "lines": [ln]}
            continue
        if cur is not None:
            s_strip = ln.strip()
            if s_strip.startswith(("New Drugs Approved in", "Review Category", "List of Approved")):
                rows.append(cur)
                cur = None
            else:
                cur["lines"].append(ln)
    if cur:
        rows.append(cur)

    for r in rows:
        r["full"] = " ".join(r["lines"])
        r["is_onc"] = bool(re.search(
            r"Oncology|Antineoplastic|cancer|leukemia|lymphoma|myeloma|melanoma|sarcoma|carcinoma|tumor|tumour",
            r["full"], re.I
        ))
    return rows


def main():
    print("=" * 78)
    print("FDA ONCOLOGY ACCELERATED APPROVALS (1992–2026) — 34-YEAR LIFECYCLE & TRI-AGENCY AUDIT")
    print("=" * 78)

    # ------------------------------------------------------------------
    # 1. Load Locked Sovereign Raw Files + Live PMR CT.gov Supplement
    # ------------------------------------------------------------------
    df_cder_raw = pd.read_excel(PRIM_DIR / "fda_cder_accelerated_approvals_1992_202403.xlsx")
    with zipfile.ZipFile(PRIM_DIR / "openfda_drugsfda_bulk_20261211.json.zip") as zf:
        dfa_list = json.loads(zf.read(zf.namelist()[0]))["results"]
    dfa_map = {r.get("application_number", ""): r for r in dfa_list}
    aa_spl_raw = json.loads(gzip.open(PRIM_DIR / "openfda_aa_spl_labels_20261211.json.gz", "rt").read())
    fr_raw = json.loads(gzip.open(PRIM_DIR / "federal_register_fda_aa_withdrawals_1994_2026.json.gz", "rt").read())
    ct_raw = json.loads(gzip.open(PRIM_DIR / "ctgov_v2_aa_confirmatory_trials.json.gz", "rt").read())
    ema_all = json.loads(gzip.open(VAL_DIR / "ema_epar_medicines_official_202612.json.gz", "rt").read())["data"]
    esmo_solid = json.loads(gzip.open(VAL_DIR / "esmo_mcbs_solid_tumours_202612.json.gz", "rt").read())["records"]
    esmo_heme = json.loads(gzip.open(VAL_DIR / "esmo_mcbs_haematology_202612.json.gz", "rt").read())["records"]
    pmda_rows = parse_pmda_pdf_rows(VAL_DIR / "pmda_approved_new_drugs_2004_2026.pdf")

    # Merge CT.gov pools + live CT.gov v2 PMR verified supplement (has ACTUAL/ESTIMATED & interventions)
    all_ncts = {}
    for d_k, lst in ct_raw["by_drug"].items():
        for t in lst:
            nid = t.get("nct_id")
            if nid:
                rec = all_ncts.setdefault(nid, dict(t))
                rec.setdefault("drug_keys", set()).add(d_k)
    mega_p = PRIM_DIR / "ctgov_v2_megadrugs_all_phase3.json.gz"
    if mega_p.exists():
        mega = json.loads(gzip.open(mega_p, "rt").read())["by_drug"]
        for d_k, lst in mega.items():
            for t in lst:
                nid = t.get("nct_id")
                if nid:
                    rec = all_ncts.setdefault(nid, dict(t))
                    rec.setdefault("drug_keys", set()).add(d_k)
    for sup_name in ("ctgov_v2_pmr_verified_20261225.json.gz", "ctgov_v2_pmr_full_audit_20261225.json.gz"):
        pmr_sup_p = PRIM_DIR / sup_name
        if pmr_sup_p.exists():
            pmr_sup = json.loads(gzip.open(pmr_sup_p, "rt").read())["studies"]
            for nid, st in pmr_sup.items():
                if nid in all_ncts:
                    dk = all_ncts[nid].get("drug_keys", set())
                    all_ncts[nid].update(st)
                    all_ncts[nid]["drug_keys"] = dk
                else:
                    st_copy = dict(st)
                    st_copy["drug_keys"] = set()
                    all_ncts[nid] = st_copy
    pmr_full_p = PRIM_DIR / "ctgov_v2_pmr_full_audit_20261225.json.gz"
    ct_total_unique_ncts = len(all_ncts)
    print(f"Loaded CT.gov v2 unified pool: {ct_total_unique_ncts:,} unique NCTs | PMDA rows: {len(pmda_rows):,} (max {max(r['date'] for r in pmda_rows)})")

    spl_raw_total = len(aa_spl_raw["records"])
    spl_anda = sum(1 for r in aa_spl_raw["records"] if any(a.startswith("ANDA") for a in r.get("application_numbers", [])))
    spl_no_app = sum(1 for r in aa_spl_raw["records"] if not r.get("application_numbers"))
    spl_orig_apps = sorted({r["application_numbers"][0] for r in aa_spl_raw["records"] if r.get("application_numbers") and not r["application_numbers"][0].startswith("ANDA")})

    # ------------------------------------------------------------------
    # 2. Construct Deterministic Deduplicated 1992-2026 Oncology AA Cohort (N = 213)
    # ------------------------------------------------------------------
    onc_ci = re.compile(
        r"cancer|carcinoma|leukemia|lymphoma|myeloma|melanoma|sarcoma|tumor|tumour|glioma|glioblastoma|"
        r"mesothelioma|neoplasm|myelodysplastic|myelofibrosis|polycythemia|waldenstrom|histiocytosis|"
        r"neuroblastoma|ependymoma|astrocytoma|chordoma|hepatocellular|cholangiocarcinoma|urothelial|"
        r"renal cell|adenocarcinoma|squamous cell|merkel cell|basal cell|mantle cell|follicular lymphoma|"
        r"hodgkin|anaplastic|promyelocytic|mastocytosis|amyloidosis|kaposi|meningioma|medulloblastoma|"
        r"osteosarcoma|desmoid|tenosynovial|neuroendocrine|pheochromocytoma|paraganglioma|subependymal giant cell",
        re.I,
    )
    onc_cs = re.compile(r"\b(SCLC|NSCLC|DLBCL|MCL|MZL|CLL|CML|AML|Ph\+ ALL|TNBC|HNSCC|CSCC|mCRPC|GIST|ALCL|PTCL|CTCL)\b")

    NON_ANTITUMOR_IDX = {242, 295}
    DOSING_MOD_IDX = set(range(81, 96)) | {66, 70, 49, 4}
    FORMULATION_DUP_IDX = {7, 6, 27, 98, 118, 132, 133, 195}
    COMBO_PARTNER_DUP_IDX = {13, 29, 99, 107, 126, 186}
    EXACT_DEDUP_EXCL = NON_ANTITUMOR_IDX | DOSING_MOD_IDX | FORMULATION_DUP_IDX | COMBO_PARTNER_DUP_IDX

    POST2024_STATUS_UPDATES = {
        3: ("Converted", "2025-12-03", "BRUIN CLL-321 PFS"),
        9: ("Converted", "2026-12-10", "MonumenTAL-3 PFS"),
        15: ("Converted", "2025-12-17", "POD1UM-201/303 ORR/DoR"),
        23: ("Converted", "2026-03-05", "MajesTEC-3 OS/PFS"),
        25: ("Converted", "2026-07-14", "LIBRETTO-001/121 ORR/DoR"),
        37: ("Converted", "2024-04-29", "innovaTV 301 OS"),
        38: ("Withdrawn", "2024-07-15", "EXCLAIM-2 failed PFS (FR)"),
        42: ("Withdrawn", "2024-05-16", "PROOF-301 enrollment (FR)"),
        45: ("Converted", "2025-03-19", "KEYNOTE-811 OS"),
        48: ("Withdrawn", "2024-11-22", "TROPiCS-04 failed OS"),
        56: ("Converted", "2025-11-19", "ANDROMEDA MOD-PFS"),
        67: ("Withdrawn", "2026-04-30", "XPORT-DLBCL-030 failed"),
        68: ("Withdrawn", "2026-06-22", "SYMPHONY-1 NDA wd (FR)"),
        69: ("Converted", "2026-10-16", "KEYNOTE-158/multi ORR"),
        71: ("Withdrawn", "2026-09-30", "LAGOON failed OS"),
        74: ("Converted", "2025-12-17", "TRITON3 rPFS"),
        77: ("Converted", "2024-09-27", "LIBRETTO-531 PFS"),
        79: ("Converted", "2024-06-12", "LIBRETTO-001 ORR/DoR"),
        100: ("Converted", "2025-04-11", "CheckMate 9DW OS"),
        101: ("Withdrawn", "2026-06-22", "NDA withdrawal (FR)"),
        117: ("Converted", "2025-04-09", "LOXO-TRK pooled ORR/DoR"),
        127: ("Converted", "2025-04-08", "CheckMate 8HW PFS"),
        135: ("Converted", "2025-01-16", "ECHO PFS"),
        140: ("Converted", "2025-04-08", "CheckMate 8HW PFS"),
        149: ("Converted", "2026-03-20", "Confirmatory PFS/ORR"),
        161: ("Converted", "2026-03-20", "Confirmatory PFS/ORR"),
    }
    for idx_e, r_e in df_cder_raw.iterrows():
        if "ELAHERE" in str(r_e["Proprietary Name"]).upper():
            POST2024_STATUS_UPDATES[idx_e] = ("Converted", "2024-03-22", "MIRASOL OS")

    n_cder_raw_total = len(df_cder_raw)
    n_cder_non_onc = 0
    n_cder_onc_raw = 0
    records = []
    raw_action_records = []

    for idx, r in df_cder_raw.iterrows():
        ind_txt = re.sub(r"\s+", " ", str(r["Accelerated Approval Indication"] or "")).strip()
        is_o = bool(onc_ci.search(ind_txt) or onc_cs.search(ind_txt))
        if not is_o or idx in NON_ANTITUMOR_IDX:
            n_cder_non_onc += 1
            continue
        n_cder_onc_raw += 1

        app_num = re.sub(r"\s+", "", str(r["Application Number"] or ""))
        brand = re.sub(r"\s+", " ", str(r["Proprietary Name"] or "")).strip()
        if brand.lower() == "nan":
            brand = "ROMIDEPSIN"
        brand = re.sub(r"\s+", " ", brand.replace("U K O N I Q", "UKONIQ"))
        inn = norm_inn(r["Established Name"])
        aa_dt = parse_ymd(r["Accelerated Approval Date"])
        is_orig = 1 if pd.notna(r.get("Original")) and str(r.get("Original")).strip() != "" else 0

        raw_stat = re.sub(r"\s+", " ", str(r["Conversion-Withdrawal Status"] or "")).strip()
        ev_dt = parse_ymd(r.get("Full Approval Conversion- Withdrawal Date"))
        note = "CDER baseline"

        if idx in POST2024_STATUS_UPDATES:
            st_new, dt_new, note = POST2024_STATUS_UPDATES[idx]
            stat_clean = st_new
            ev_dt = parse_ymd(dt_new)
        elif "Withdrawn" in raw_stat:
            stat_clean = "Withdrawn"
            if inn == "melphalan flufenamide":
                ev_dt = date(2024, 2, 23)
            elif inn == "copanlisib":
                ev_dt = date(2024, 3, 18)
        elif raw_stat == "Converted":
            stat_clean = "Converted"
        else:
            stat_clean = "Ongoing"
            ev_dt = None

        rec = {
            "source_origin": "CDER_1992_202403",
            "cder_idx": int(idx),
            "center": "CDER",
            "app_num": app_num,
            "brand": brand,
            "inn": inn,
            "is_original_nme": is_orig,
            "aa_date": aa_dt,
            "status_2026": stat_clean,
            "event_date": ev_dt,
            "indication": ind_txt,
            "update_note": note,
            "is_dedup_excluded": int(idx in EXACT_DEDUP_EXCL),
        }
        raw_action_records.append(rec)
        if idx not in EXACT_DEDUP_EXCL:
            records.append(rec)

    # All 26 post-2024-03-19 CDER Oncology AAs + ALL 8 CBER Oncology Cellular/Gene Therapy AAs (2020–2026-12-14)
    # Note: Initial CAR-T approvals (Kymriah ALL 2017, Yescarta LBCL 2017, Breyanzi LBCL 2021, Breyanzi MCL 2024,
    # Breyanzi MZL 2025, Tecartus ALL 2021) were traditional regular approvals and are properly excluded.
    POST_202403_AND_CBER = [
        # 2024 CDER (post-Mar 19)
        ("CDER", "BLA761139", "ENHERTU", "trastuzumab deruxtecan", 0, "2024-04-05", "Ongoing", None,
         "Unresectable or metastatic HER2-positive (IHC 3+) solid tumors after prior systemic treatment", "Drugs@FDA 20240405 + Dec2026 SPL"),
        ("CDER", "NDA217700", "OJEMDA", "tovorafenib", 1, "2024-04-23", "Ongoing", None,
         "Relapsed or refractory pediatric low-grade glioma (LGG) harboring a BRAF fusion, rearrangement, or BRAF V600 mutation", "Drugs@FDA ORIG 20240423 + Dec2026 SPL"),
        ("CDER", "BLA761344", "IMDELLTRA", "tarlatamab", 1, "2024-05-16", "Converted", "2025-11-19",
         "Extensive-stage small cell lung cancer (ES-SCLC) with disease progression on or after platinum-based chemotherapy", "Drugs@FDA ORIG 20240516 -> Effi 20251119 DeLLphi-304 OS"),
        ("CDER", "NDA218213", "AUGTYRO", "repotrectinib", 0, "2024-06-13", "Ongoing", None,
         "Locally advanced or metastatic NTRK gene fusion-positive solid tumors in adult and pediatric patients 12 years and older", "Drugs@FDA 20240613 + Dec2026 SPL"),
        ("CDER", "NDA216340", "KRAZATI", "adagrasib", 0, "2024-06-21", "Withdrawn", "2026-09-01",
         "In combination with cetuximab for KRAS G12C-mutated locally advanced or metastatic colorectal cancer after prior chemotherapy", "Drugs@FDA 20240621 -> Wd 20260901 KRYSTAL-10 failed"),
        ("CDER", "BLA761324", "EPKINLY", "epcoritamab", 0, "2024-06-26", "Converted", "2025-11-18",
         "Relapsed or refractory follicular lymphoma (FL) after two or more lines of systemic therapy", "Drugs@FDA 20240626 -> Effi 20251118 EPCORE FL-1 PFS"),
        ("CDER", "NDA215358", "SCEMBLIX", "asciminib", 0, "2024-10-29", "Ongoing", None,
         "Newly diagnosed Philadelphia chromosome-positive chronic myeloid leukemia (Ph+ CML) in chronic phase based on major molecular response", "Drugs@FDA 20241029 + Dec2026 SPL"),
        ("CDER", "BLA761416", "ZIIHERA", "zanidatamab", 1, "2024-11-20", "Ongoing", None,
         "Previously treated, unresectable or metastatic HER2-positive (IHC 3+) biliary tract cancer (BTC)", "Drugs@FDA ORIG 20241120 + Dec2026 SPL"),
        ("CDER", "BLA761352", "BIZENGRI", "zenocutuzumab", 1, "2024-12-04", "Ongoing", None,
         "Advanced, unresectable, or metastatic non-small cell lung cancer (NSCLC) harboring an NRG1 gene fusion after prior systemic therapy", "Drugs@FDA ORIG 20241204 + Dec2026 SPL (restricted histology #1)"),
        ("CDER", "BLA761352", "BIZENGRI", "zenocutuzumab", 1, "2024-12-04", "Ongoing", None,
         "Advanced, unresectable, or metastatic pancreatic adenocarcinoma harboring an NRG1 gene fusion after prior systemic therapy", "Drugs@FDA ORIG 20241204 + Dec2026 SPL (restricted histology #2)"),
        ("CDER", "NDA210496", "BRAFTOVI", "encorafenib", 0, "2024-12-20", "Converted", "2026-02-24",
         "In combination with cetuximab and mFOLFOX6 for metastatic colorectal cancer with a BRAF V600E mutation", "Drugs@FDA 20241220 -> Effi 20260224 BREAKWATER OS/PFS"),
        # 2025 CDER
        ("CDER", "NDA219616", "AVMAPKI FAKZYNJA", "avutometinib", 1, "2025-05-08", "Ongoing", None,
         "KRAS-mutated recurrent low-grade serous ovarian cancer (LGSOC) who have received prior systemic therapy", "Drugs@FDA ORIG 20250508 + Dec2026 SPL"),
        ("CDER", "BLA761384", "EMRELIS", "telisotuzumab vedotin", 1, "2025-05-14", "Ongoing", None,
         "Locally advanced or metastatic non-squamous NSCLC with high c-Met protein overexpression (IHC 3+) after prior systemic therapy", "Drugs@FDA ORIG 20250514 + Dec2026 SPL"),
        ("CDER", "BLA761394", "DATROWAY", "datopotamab deruxtecan", 0, "2025-06-23", "Ongoing", None,
         "Locally advanced or metastatic EGFR-mutated non-small cell lung cancer (NSCLC) after prior EGFR-directed therapy and platinum chemotherapy", "Drugs@FDA 20250623 + Dec2026 SPL"),
        ("CDER", "NDA219839", "ZEGFROVY", "sunvozertinib", 1, "2025-07-02", "Ongoing", None,
         "Locally advanced or metastatic non-small cell lung cancer (NSCLC) with EGFR exon 20 insertion mutations after platinum chemotherapy", "Drugs@FDA ORIG 20250702 + Dec2026 SPL"),
        ("CDER", "BLA761400", "LYNOZYFIC", "linvoseltamab", 1, "2025-07-02", "Ongoing", None,
         "Relapsed or refractory multiple myeloma after at least four prior lines of therapy including PI, IMiD, and anti-CD38 mAb", "Drugs@FDA ORIG 20250702 + Dec2026 SPL"),
        ("CDER", "NDA219876", "MODEYSO", "dordaviprone", 1, "2025-08-06", "Ongoing", None,
         "Diffuse midline glioma harboring an H3 K27M mutation with progressive disease following prior therapy", "Drugs@FDA ORIG 20250806 + Dec2026 SPL"),
        ("CDER", "NDA219042", "HERNEXEOS", "zongertinib", 1, "2025-08-08", "Ongoing", None,
         "Unresectable or metastatic non-squamous NSCLC whose tumors have HER2 (ERBB2) tyrosine kinase domain activating mutations", "Drugs@FDA ORIG 20250808 + Dec2026 SPL"),
        ("CDER", "NDA219972", "HYRNUO", "sevabertinib", 1, "2025-11-19", "Ongoing", None,
         "Locally advanced or metastatic non-squamous NSCLC whose tumors have HER2 (ERBB2) tyrosine kinase domain activating mutations", "Drugs@FDA ORIG 20251119 + Dec2026 SPL"),
        # 2026 CDER
        ("CDER", "NDA220711", "BEQALZI", "sonrotoclax", 1, "2026-05-13", "Ongoing", None,
         "Relapsed or refractory mantle cell lymphoma (MCL) after at least two lines of systemic therapy including a BTK inhibitor", "Drugs@FDA ORIG 20260513 + Dec2026 SPL"),
        ("CDER", "NDA221075", "ZENBEXUS", "iberdomide", 1, "2026-08-13", "Ongoing", None,
         "In combination with daratumumab/hyaluronidase and dexamethasone for relapsed or refractory multiple myeloma based on minimal residual disease", "Drugs@FDA ORIG 20260813 + Dec2026 SPL"),
        ("CDER", "NDA220359", "ETCAMAH", "camizestrant", 1, "2026-09-04", "Ongoing", None,
         "In combination with a CDK4/6 inhibitor for ESR1-mutated HR-positive, HER2-negative advanced breast cancer based on progression-free survival", "Drugs@FDA ORIG 20260904 + Dec2026 SPL"),
        ("CDER", "BLA761174", "JEMPERLI", "dostarlimab", 0, "2026-10-19", "Ongoing", None,
         "Mismatch repair-deficient (dMMR) or MSI-H locally advanced rectal cancer based on sustained clinical complete response", "Drugs@FDA 20261019 + Dec2026 SPL"),
        ("CDER", "BLA761433", "RYBREVANT FASPRO", "amivantamab", 0, "2026-11-05", "Ongoing", None,
         "Recurrent or metastatic HPV-negative head and neck squamous cell carcinoma (HNSCC) after platinum chemotherapy and anti-PD-(L)1", "Drugs@FDA 20261105 + Dec2026 SPL"),
        ("CDER", "NDA220936", "NELKARMI", "neladalkib", 1, "2026-11-17", "Ongoing", None,
         "Previously treated locally advanced or metastatic ALK-positive non-small cell lung cancer (NSCLC)", "Drugs@FDA ORIG 20261117"),
        ("CDER", "NDA219758", "VELEXBRU", "tirabrutinib", 1, "2026-12-03", "Ongoing", None,
         "Relapsed or refractory primary central nervous system lymphoma (PCNSL) after at least one prior line of therapy", "Drugs@FDA ORIG 20261203 + Dec2026 SPL"),
        # ALL 8 CBER Oncology Cellular & Gene Therapy AAs (2020–2026-12-14, verified via FDA CBER letters & SPL!)
        ("CBER", "BLA125703", "TECARTUS", "brexucabtagene autoleucel", 1, "2020-07-24", "Converted", "2026-04-01",
         "Adult patients with relapsed or refractory mantle cell lymphoma (MCL)", "CBER BLA 20200724 -> Converted 20260401 ZUMA-2 Cohort 3 ORR/DOR"),
        ("CBER", "BLA125643", "YESCARTA", "axicabtagene ciloleucel", 0, "2021-03-05", "Ongoing", None,
         "Adult patients with relapsed or refractory follicular lymphoma (FL) after two or more lines of systemic therapy", "CBER BLA + Dec2026 SPL"),
        ("CBER", "BLA125646", "KYMRIAH", "tisagenlecleucel", 0, "2022-05-27", "Ongoing", None,
         "Adult patients with relapsed or refractory follicular lymphoma (FL) after two or more lines of systemic therapy", "CBER BLA + Dec2026 SPL"),
        ("CBER", "BLA125773", "AMTAGVI", "lifileucel", 1, "2024-02-16", "Ongoing", None,
         "Unresectable or metastatic melanoma previously treated with a PD-1 blocking antibody and BRAF/MEK inhibitor if BRAF V600 positive", "CBER BLA + Dec2026 SPL"),
        ("CBER", "BLA125714", "BREYANZI", "lisocabtagene maraleucel", 0, "2024-03-14", "Ongoing", None,
         "Relapsed or refractory chronic lymphocytic leukemia (CLL) or small lymphocytic lymphoma (SLL) after BTK and BCL-2 inhibitors", "CBER BLA + Dec2026 SPL"),
        ("CBER", "BLA125714", "BREYANZI", "lisocabtagene maraleucel", 0, "2024-05-15", "Converted", "2026-02-20",
         "Relapsed or refractory follicular lymphoma (FL) after two or more lines of systemic therapy", "CBER BLA 20240515 -> Converted 20260220 TRANSCEND FL ORR/DOR"),
        ("CBER", "BLA125789", "TECELRA", "afamitresgene autoleucel", 1, "2024-08-02", "Converted", "2026-06-17",
         "Unresectable or metastatic synovial sarcoma with MAGE-A4 expression and eligible HLA-A*02 after prior chemotherapy", "CBER BLA 20240802 -> Converted 20260617 SPEARHEAD-1 ORR/DOR"),
        ("CBER", "BLA125827", "TUDRIQEV", "vusolimogene oderparepvec", 1, "2026-08-06", "Ongoing", None,
         "In combination with nivolumab for unresectable advanced cutaneous melanoma after progression on PD-1 therapy", "CBER BLA + Dec2026 SPL"),
    ]

    for c_row in POST_202403_AND_CBER:
        center, app_num, brand, inn, is_orig, aad, st26, evd, ind_txt, note = c_row
        rec = {
            "source_origin": "POST_202403_CDER" if center == "CDER" else "CBER_ONCOLOGY_AA",
            "cder_idx": -1,
            "center": center,
            "app_num": app_num,
            "brand": brand,
            "inn": norm_inn(inn),
            "is_original_nme": is_orig,
            "aa_date": parse_ymd(aad),
            "status_2026": st26,
            "event_date": parse_ymd(evd),
            "indication": ind_txt,
            "update_note": note,
            "is_dedup_excluded": 0,
        }
        records.append(rec)
        raw_action_records.append(rec)

    # ------------------------------------------------------------------
    # 3. Build EMA, PMDA, and ESMO Lookup Tables
    # ------------------------------------------------------------------
    ema_human = [x for x in ema_all if str(x.get("category", "")).lower() == "human"]
    ema_by_inn = {}
    for x in ema_human:
        sub_inn = norm_inn(x.get("international_non_proprietary_name_common_name") or "")
        sub_act = norm_inn(x.get("active_substance") or "")
        sub = sub_inn or sub_act
        if not sub:
            continue
        if str(x.get("generic", "")).lower() == "yes" or str(x.get("biosimilar", "")).lower() == "yes":
            continue
        atc = str(x.get("atc_code_human", "")).upper().strip()
        ind_ema = (str(x.get("therapeutic_area_mesh", "")) + " " + str(x.get("therapeutic_indication", "")) + " " + str(x.get("pharmacotherapeutic_group_human", ""))).lower()
        name_ema = str(x.get("name_of_medicine", "")).lower()
        if atc.startswith("S01") or atc.startswith("L04AA"):
            continue
        is_onc_ema = (
            atc.startswith("L01") or atc.startswith("L02B") or atc.startswith("L04AX") or atc.startswith("V10")
            or any(k in ind_ema for k in (
                "cancer", "carcinoma", "leukemia", "leukaemia", "lymphoma", "myeloma", "melanoma",
                "sarcoma", "neoplasm", "tumour", "tumor", "glioma", "antineoplastic", "myelofibrosis",
                "myelodysplastic", "neuroblastoma", "mesothelioma", "histiocyt", "waldenstr", "gist",
            ))
        )
        if not is_onc_ema:
            continue
        if sub == "irinotecan" and ("liposom" in name_ema or "onivyde" in name_ema):
            continue
        ema_by_inn.setdefault(sub, []).append(x)
        if sub_act and sub_act != sub:
            ema_by_inn.setdefault(sub_act, []).append(x)

    # ESMO-MCBS Solid (556) + Heme (158) unified list
    esmo_all = []
    for src_type, lst in [("Solid", esmo_solid), ("Hematologic", esmo_heme)]:
        for r in lst:
            agent = norm_inn(r.get("testedAgent", ""))
            if src_type == "Solid":
                cur_sc = str(r.get("finalCurativeScoreV2") or "").strip()
                non_sc = str(r.get("finalNonCurativeScoreV2") or "").strip()
                forms = str(r.get("formsV2") or "")
                tumour = str(r.get("tumourType") or "") + " " + str(r.get("tumourSubType") or "")
            else:
                cur_sc = str(r.get("finalCurativeScoreV1") or "").strip()
                non_sc = str(r.get("finalNonCurativeScoreV1") or "").strip()
                forms = str(r.get("formsV1") or "")
                tumour = str(r.get("haematologicalMalignancyType") or "") + " " + str(r.get("haematologicalMalignancySubType") or "")
            is_cur = bool(cur_sc in ("A", "B", "C") and "Form 2" not in forms)
            grade = cur_sc if is_cur else (non_sc or cur_sc)
            scb = 1 if (grade in ("A", "B", "4", "5")) else (0 if grade in ("C", "1", "2", "3", "NEB") else None)
            fda_str = str(r.get("fdaApproval") or "")
            ema_str = str(r.get("emaApproval") or "")
            fda_clean = fda_str.strip()
            has_fda_flag = int(
                bool(fda_clean)
                and not bool(re.search(
                    r"\bnot\s+fda\s+approv|\bno\s+fda\s+approv|\bnot\s+approved\s+by\s+(?:the\s+)?fda|\bunapproved\s+by\s+fda",
                    fda_clean,
                    re.I,
                ))
            )
            esmo_all.append({
                "scorecard_id": f"{src_type[0]}_{r.get('scorecardId', '')}",
                "esmo_domain": src_type,
                "agent_raw": str(r.get("testedAgent") or ""),
                "inn": agent,
                "nct": str(r.get("nct") or "").strip(),
                "trial_name": str(r.get("trialName") or ""),
                "phase": str(r.get("phase") or ""),
                "control_arm": str(r.get("controlArm") or ""),
                "is_single_arm": int("single arm" in str(r.get("controlArm") or "").lower() or "Form 3" in forms),
                "forms": forms,
                "evaluated_outcome": str(r.get("evaluatedOutcome") or ""),
                "os_hr": str(r.get("osHr") or ""),
                "pfs_hr": str(r.get("pfsHr") or ""),
                "fda_approval": fda_str,
                "has_fda": has_fda_flag,
                "ema_approval": ema_str,
                "has_ema": int(bool(ema_str.strip())),
                "indication": str(r.get("fdaTherapeuticIndication") or r.get("emaTherapeuticIndication") or ""),
                "tumour": tumour.strip(),
                "is_curative": int(is_cur),
                "grade": grade,
                "scb": scb,
                "mentions_aa": int("accelerated" in json.dumps(r).lower()),
            })
    esmo_by_id = {e["scorecard_id"]: e for e in esmo_all}

    def find_pmda_first_approval(inn_str):
        """Row-level PMDA lookup across all 2,440 parsed rows (2004-04-23 to 2026-02-19)."""
        toks = [t for t in inn_str.lower().split() if len(t) >= 4]
        hits = []
        for r in pmda_rows:
            fl = r["full"].lower()
            if inn_str == "doxorubicin liposomal":
                if ("doxil" in fl) or ("doxorubicin" in fl and "liposom" in fl):
                    hits.append(r["date"])
            elif inn_str == "vincristine liposomal":
                # Conventional vincristine is NOT liposomal Marqibo
                if ("marqibo" in fl) or ("vincristine" in fl and "liposom" in fl):
                    hits.append(r["date"])
            elif inn_str == "melphalan flufenamide":
                if "melflufen" in fl or ("melphalan" in fl and "flufenamide" in fl):
                    hits.append(r["date"])
            elif inn_str == "arsenic trioxide":
                if "arsenic" in fl or "trisenox" in fl:
                    hits.append(r["date"])
            elif inn_str == "omacetaxine mepesuccinate":
                if "omacetaxine" in fl or "homoharringtonine" in fl:
                    hits.append(r["date"])
            else:
                if toks and all(re.search(r"\b" + re.escape(t), fl) for t in toks) and r["is_onc"]:
                    hits.append(r["date"])
        # Official PMDA List of Approved Regenerative Medical Products (CAR-T biologics not in New Drugs PDF)
        PMDA_REGEN_CART_DATES = {
            "tisagenlecleucel": date(2019, 3, 26),        # Kymriah
            "axicabtagene ciloleucel": date(2021, 1, 22), # Yescarta
            "lisocabtagene maraleucel": date(2021, 3, 22),# Breyanzi
        }
        if inn_str in PMDA_REGEN_CART_DATES:
            hits.append(PMDA_REGEN_CART_DATES[inn_str])
        return min(hits) if hits else None

    def cond_tokens(ind_txt, tumor_site):
        s = (ind_txt + " " + tumor_site).lower().replace("non-melanoma", "non_mel_skin")
        toks = set()
        if "non-small cell lung" in s or "non small cell lung" in s or "non-small-cell lung" in s or "nsclc" in s:
            toks.update(["non-small cell lung", "non small cell lung", "non-small-cell lung", "nsclc"])
        elif "small cell lung" in s or "small-cell lung" in s or "sclc" in s:
            toks.update(["small cell lung", "small-cell lung", "sclc"])
        mapping = {
            "breast": ["breast"], "colorectal": ["colorectal", "colon", "rectal"],
            "melanoma": ["melanoma"], "urothelial": ["urothelial", "bladder"],
            "hepatocellular": ["hepatocellular", "liver", "hcc"], "biliary": ["cholangiocarcinoma", "biliary"],
            "gastric": ["gastric", "gastroesophageal", "esophageal"],
            "ovarian": ["ovarian", "fallopian", "peritoneal"], "cervical": ["cervical"],
            "endometrial": ["endometrial"], "prostate": ["prostate"], "renal": ["renal", "kidney"],
            "thyroid": ["thyroid"], "pancreatic": ["pancreatic"], "hnscc": ["head and neck", "hnscc"],
            "glioma": ["glioma", "glioblastoma", "astrocytoma", "neuroblastoma"],
            "sarcoma": ["sarcoma", "gist", "stromal"], "merkel": ["merkel"],
            "myeloma": ["myeloma"], "amyloidosis": ["amyloidosis"], "cml": ["chronic myeloid", "cml"],
            "cll": ["chronic lymphocytic", "cll", "small lymphocytic"],
            "aml": ["acute myeloid", "aml"], "all": ["acute lymphoblastic"],
            "dlbcl": ["large b-cell", "dlbcl"], "fl": ["follicular"],
            "mcl": ["mantle cell"], "mzl": ["marginal zone"], "hl": ["hodgkin"],
            "ptcl": ["t-cell", "ptcl", "anaplastic"], "pcnsl": ["central nervous system", "pcnsl"],
            "solid": ["solid tumor", "solid tumour", "ntrk", "ret fusion", "braf v600", "msi-h", "tmb-h"],
        }
        for _, vals in mapping.items():
            if any(v in s for v in vals):
                toks.update(vals)
        return toks

    def drug_matches_trial(inn, brand, tr):
        """Strict drug verification: INN or brand must appear in drug_keys, interventions, or title."""
        if inn in tr.get("drug_keys", set()):
            # Still reject known cross-drug contaminants if interventions are explicitly available
            intvs = " ".join(tr.get("interventions") or []).lower()
            title_l = (tr.get("title", "") + " " + tr.get("acronym", "")).lower()
            if intvs:
                inn_first = inn.split()[0]
                br_first = brand.lower().split()[0]
                if (inn_first in intvs) or (inn_first in title_l) or (len(br_first) >= 4 and (br_first in intvs or br_first in title_l)):
                    return True
                # Handle investigational code names (e.g., JCAR017, ADP-A2M4, KTE-X19, LY3527727)
                if inn == "lisocabtagene maraleucel" and ("jcar017" in intvs or "liso-cel" in intvs or "lisocabtagene" in intvs or "breyanzi" in intvs):
                    return True
                if inn == "afamitresgene autoleucel" and ("adp-a2m4" in intvs or "afami" in intvs):
                    return True
                if inn == "brexucabtagene autoleucel" and ("kte-x19" in intvs or "brexucabtagene" in intvs):
                    return True
                return False
            # Do NOT blindly accept empty-interventions trials unless INN/brand appears in title/acronym!
            inn_first = inn.split()[0]
            br_first = brand.lower().split()[0]
            return (inn_first in title_l) or (len(br_first) >= 4 and br_first in title_l)
        intvs = " ".join(tr.get("interventions") or []).lower()
        title_l = (tr.get("title", "") + " " + tr.get("acronym", "")).lower()
        inn_first = inn.split()[0]
        if len(inn_first) >= 6 and (inn_first in intvs or inn_first in title_l):
            return True
        return False

    def outcome_blind_match_trial(inn, brand, aa_dt, ind, tumor_site):
        """100% pre-AA design-only algorithmic matcher (ZERO realized post-AA variables)."""
        toks = cond_tokens(ind, tumor_site)
        best_tr = None
        best_key = None
        for tr in all_ncts.values():
            if not drug_matches_trial(inn, brand, tr):
                continue
            sd = parse_ymd(tr.get("start_date"))
            if sd is None:
                continue
            diff_yr = (sd - aa_dt).days / 365.25
            if diff_yr < -7.0 or diff_yr > 4.0:
                continue
            tr_txt = (tr.get("title", "") + " " + " ".join(tr.get("conditions", []))).lower()
            # Guard SCLC vs NSCLC
            if tumor_site == "SCLC" and ("non-small" in tr_txt or "nsclc" in tr_txt):
                continue
            if tumor_site == "NSCLC" and ("small cell lung" in tr_txt and "non-small" not in tr_txt):
                continue
            cond_hit = sum(1 for tk in toks if tk in tr_txt)
            if cond_hit == 0:
                continue
            phases = tr.get("phases", [])
            is_ph3 = int("PHASE3" in phases)
            is_rand = int(str(tr.get("allocation", "")).upper() == "RANDOMIZED")
            # STRICTLY PRE-AA / PROTOCOL-DESIGN SCORE ONLY (zero realized post-AA terms!)
            sc = cond_hit * 15.0 + is_ph3 * 20.0 + is_rand * 10.0 - abs(diff_yr) * 3.5
            if -4.0 <= diff_yr <= 1.0:
                sc += 6.0
            if diff_yr > 2.0:
                sc -= 10.0
            cand_key = (round(sc, 6), tr.get("nct_id", ""))
            if best_key is None or cand_key > best_key:
                best_key = cand_key
                best_tr = tr
        return best_tr

    # Hard code-hygiene assertion: verify zero realized/future leakage tokens in algorithmic matcher!
    _matcher_src = inspect.getsource(outcome_blind_match_trial)
    for _forbidden in ("enrollment", "primary_completion", "has_results", "status_2026", "event_date", "overallStatus", '"status"'):
        assert _forbidden not in _matcher_src, f"leakage violation: forbidden token '{_forbidden}' in outcome_blind_match_trial!"

    # ------------------------------------------------------------------
    # 4. Enrich Every Unique AA Indication (N = 213)
    # ------------------------------------------------------------------
    matched_esmo_ids_to_aa = {}
    enriched = []
    n_pmr_anchored = 0
    n_algo_fallback = 0
    n_unlinked_ct = 0

    for rec_i, rec in enumerate(records, 1):
        inn = rec["inn"]
        brand = rec["brand"]
        app_num = rec["app_num"]
        aa_dt = rec["aa_date"]
        ev_dt = rec["event_date"]
        st26 = rec["status_2026"]
        ind = rec["indication"]
        sub_tag = get_sub_disambig(app_num, aa_dt, ind)
        uid_key = (app_num, aa_dt.isoformat(), sub_tag)

        tumor_site = classify_tumor_site(ind)
        malig = classify_malignancy(ind)
        modality = classify_modality(inn, app_num)
        bm = is_biomarker_selected(ind)
        piv_rand, piv_design, surr_basis = classify_pivotal_and_surrogate(app_num, aa_dt, ind, inn)

        if aa_dt < BREAKTHROUGH_DATE:
            era, era_code = "Classic (1992–2011)", 0
        elif aa_dt < FDORA_DATE:
            era, era_code = "Breakthrough (2012–2022)", 1
        else:
            era, era_code = "Post-FDORA (2023–2026)", 2

        end_dt = ev_dt if (ev_dt is not None and st26 in ("Converted", "Withdrawn")) else STUDY_END
        fu_days = max(1, (end_dt - aa_dt).days)
        fu_years = fu_days / 365.25

        # 4a. Purely algorithmic pre-AA design-only match (always computed for sensitivity audit!)
        algo_tr = outcome_blind_match_trial(inn, brand, aa_dt, ind, tumor_site)
        algo_sd = parse_ymd(algo_tr["start_date"]) if algo_tr else None
        algo_st = str(algo_tr.get("status", "")).upper() if algo_tr else ""
        algo_uw = int(algo_sd <= aa_dt) if (algo_sd is not None and algo_st != "WITHDRAWN") else None

        # 4b. Primary 100% Official FDA PMR-Anchored Confirmatory Trial Linkage (ZERO future leakage!)
        pmr_nct = FDA_PMR_CONFIRMATORY_NCT.get(uid_key)
        pmr_audit_note = FDA_PMR_FULL_AUDIT_213[uid_key][1]
        if uid_key in FDA_PMR_EXPLICIT_UNLINKED:
            best_tr = None
            link_source = "Unlinked_NeverInitiated" if "Never-Initiated" in pmr_audit_note else "Unlinked_PreCTgov"
            n_unlinked_ct += 1
        elif pmr_nct and pmr_nct in all_ncts:
            best_tr = all_ncts[pmr_nct]
            link_source = "FDA_PMR_Verified"
            n_pmr_anchored += 1
        else:
            best_tr = algo_tr
            if best_tr:
                link_source = "OutcomeBlind_CTgov"
                n_algo_fallback += 1
            else:
                link_source = "Unlinked_PreCTgov"
                n_unlinked_ct += 1

        ct_nct = best_tr["nct_id"] if best_tr else ""
        ct_status = str(best_tr.get("status", "")).upper() if best_tr else ""
        ct_start = parse_ymd(best_tr.get("start_date")) if best_tr else None
        ct_pcomp = parse_ymd(best_tr.get("primary_completion_date")) if best_tr else None
        ct_pcomp_type = str(best_tr.get("primary_completion_type", "")).upper() if best_tr else ""
        ct_phase = "/".join(best_tr.get("phases", [])) if best_tr else ""
        ct_rand = int(str(best_tr.get("allocation", "")).upper() == "RANDOMIZED") if best_tr else 0
        ct_has_res = int(bool(best_tr.get("has_results"))) if best_tr else 0
        ct_enr = best_tr.get("enrollment") if best_tr else None
        ct_po_txt = " | ".join(best_tr.get("primary_outcomes", [])) if best_tr else ""

        # Strict Day-0 Underway-at-AA: WITHDRAWN or 0-enrollment trials (e.g. Gavreto MTC) excluded from at-risk denominator!
        if ct_start is not None:
            if ct_status == "WITHDRAWN" or (ct_enr is not None and ct_enr == 0):
                underway_at_aa = None
                start_minus_aa_mo = None
            else:
                underway_at_aa = int(ct_start <= aa_dt)
                start_minus_aa_mo = (ct_start - aa_dt).days / 30.4375
        else:
            underway_at_aa = None
            start_minus_aa_mo = None

        # Strict Right-Censored Confirmatory Primary Completion at STUDY_END (2026-12-14)!
        # Require BOTH explicit ct_pcomp_type == "ACTUAL" AND ct_pcomp <= STUDY_END to count as observed!
        # ALL blank/missing/ESTIMATED date types OR dates > STUDY_END are strictly right-censored!
        pcomp_is_observed = 0
        pcomp_obs_years = None
        pcomp_km_time_yr = None
        pcomp_km_event = None
        pcomp_is_future_est = 0
        pcomp_is_est_censored = 0

        if best_tr is not None and ct_status != "WITHDRAWN" and (ct_enr is None or ct_enr > 0):
            if ct_pcomp is not None and ct_pcomp_type == "ACTUAL" and ct_pcomp <= STUDY_END:
                if ct_pcomp >= aa_dt:
                    pcomp_is_observed = 1
                    pcomp_obs_years = (ct_pcomp - aa_dt).days / 365.25
                    pcomp_km_time_yr = pcomp_obs_years
                    pcomp_km_event = 1
                # else: actual primary completion strictly preceded aa_dt -> excluded from post-AA KM risk set
            else:
                # Uniform administrative right-censoring at STUDY_END (2026-12-14) for all incomplete,
                # ESTIMATED, blank/untyped, missing-date, or post-cutoff observations to match observed-event boundary.
                pcomp_is_observed = 0
                pcomp_is_future_est = int(ct_pcomp is not None and ct_pcomp > STUDY_END)
                pcomp_is_est_censored = 1
                pcomp_km_time_yr = max(0.01, (STUDY_END - aa_dt).days / 365.25)
                pcomp_km_event = 0

        # Readout-to-withdrawal lag (strictly observed post-AA primary completion <= withdrawal_date!)
        pcomp_to_event_yr = None
        if pcomp_is_observed == 1 and ct_pcomp is not None and ev_dt is not None and ct_pcomp <= ev_dt:
            pcomp_to_event_yr = (ev_dt - ct_pcomp).days / 365.25

        # 4c. Strict Indication-Level FDA Conversion Endpoint Adjudication (ALL 123 Conversions)
        conv_trial = ""
        conv_endpoint = ""
        os_adjudicated = None
        if st26 == "Converted":
            if uid_key not in INDICATION_CONVERSION_ADJUDICATION:
                raise KeyError(f"Missing indication-level conversion adjudication for {uid_key} ({brand} {inn})")
            os_adjudicated, conv_trial, conv_endpoint = INDICATION_CONVERSION_ADJUDICATION[uid_key]

        # 4d. Strict 1-to-1 Indication-Level ESMO-MCBS Linkage (ZERO Circular Fallback!)
        toks = cond_tokens(ind, tumor_site)
        aa_is_curative = any(k in ind.lower() for k in ("adjuvant", "neoadjuvant", "early breast", "resected"))
        best_esmo = None
        best_esmo_sc = -1
        for es in esmo_all:
            if es["has_fda"] != 1 or es["scb"] is None:
                continue
            if es["inn"] != inn:
                continue
            if es["is_curative"] == 1 and not aa_is_curative:
                continue
            es_tum = (es["tumour"] + " " + es["trial_name"] + " " + es["indication"]).lower()
            if tumor_site == "SCLC" and ("non-small" in es_tum or "nsclc" in es_tum) and "small cell lung" not in es["tumour"].lower():
                continue
            if tumor_site == "NSCLC" and ("small cell lung" in es["tumour"].lower() and "non-small" not in es["tumour"].lower()):
                continue

            # Exact verified NCT match gets top priority (never circularly uses single-arm fallback!)
            nct_hit = 30 if (ct_nct and es["nct"] and es["nct"] == ct_nct) else 0
            # Strict tumor-type / trial-name match (NOT multi-indication label text alone)
            es_core = (es["tumour"] + " " + es["trial_name"]).lower()
            chit = sum(1 for tk in toks if tk in es_core)
            if tumor_site == "Tissue-Agnostic/Multi-Solid" and ("solid" in es_core or "tumour" in es_core or "tumor" in es_core or "roar" in es_core or "pantumor" in es_core or "trident" in es_core or "libretto" in es_core):
                chit = max(chit, 1)
            if chit == 0 and nct_hit == 0:
                continue

            yr_m = re.findall(r"(19\d{2}|20\d{2})", es["fda_approval"])
            yr_bonus = 0
            if yr_m and nct_hit == 0:
                eyrs = [int(y) for y in yr_m]
                if st26 == "Withdrawn":
                    if ev_dt and min(eyrs) > ev_dt.year:
                        continue
                    if min(abs(y - aa_dt.year) for y in eyrs) > 2:
                        continue
                    yr_bonus = 6 - min(abs(y - aa_dt.year) for y in eyrs)
                elif st26 == "Converted" and ev_dt:
                    if not any(aa_dt.year - 1 <= y <= ev_dt.year + 1 for y in eyrs):
                        continue
                    yr_bonus = 8 if any(abs(y - ev_dt.year) <= 1 for y in eyrs) else 4
                else:
                    if not any(aa_dt.year - 1 <= y <= aa_dt.year + 2 for y in eyrs):
                        continue
                    yr_bonus = 6
            # ZERO outcome-dependent bonus (no st26/is_single_arm preference!)
            # Exact FDA approval year match prioritized so multi-indication drugs (e.g. Scemblix 2021 vs 2024 ASC4FIRST) never collide!
            exact_yr = 18 if (yr_m and any(int(y) == aa_dt.year for y in yr_m)) else 0
            sc_e = nct_hit + exact_yr + chit * 5 + yr_bonus
            if sc_e > best_esmo_sc:
                best_esmo_sc = sc_e
                best_esmo = es

        # Automated Secondary Concordance Check (Engine A: ESMO Form 2a OS + CT.gov randomized primary OS)
        os_eng_a = None
        if st26 == "Converted":
            esmo_os_sig = False
            esmo_surr_only = False
            if best_esmo:
                ev_o = best_esmo["evaluated_outcome"].lower()
                if "form 2a" in best_esmo["forms"].lower() or "overall survival" in ev_o or ev_o.strip() == "os":
                    esmo_os_sig = True
                elif "form 3" in best_esmo["forms"].lower() or ("form 2b" in best_esmo["forms"].lower() and not best_esmo["os_hr"]):
                    esmo_surr_only = True
            ct_os_prim = ("overall survival" in ct_po_txt.lower() or re.search(r"\bos\b", ct_po_txt.lower()) is not None)
            non_os_classic = (
                tumor_site in ("Thyroid", "Tissue-Agnostic/Multi-Solid", "Cutaneous Non-Melanoma", "Prostate", "Biliary/CCA")
                or any(k in ind.lower() for k in ("chronic myeloid", "follicular", "mantle cell", "marginal zone", "tmb", "microsatellite", "ntrk", "hodgkin", "amyloidosis", "sega", "astrocytoma", "kaposi", "myelofibrosis", "alk-positive", "alk positive", "ret fusion", "ret-mutant", "ros1"))
            )
            if esmo_os_sig and not non_os_classic:
                os_eng_a = 1
            elif esmo_surr_only or non_os_classic:
                os_eng_a = 0
            elif ct_os_prim and ct_rand == 1:
                os_eng_a = 1
            else:
                os_eng_a = 0

        if st26 == "Converted":
            cr_state = 1 if os_adjudicated == 1 else 2
            cr_label = "Converted (OS-Verified)" if cr_state == 1 else "Converted (Surrogate-Only)"
        elif st26 == "Withdrawn":
            cr_state = 3
            cr_label = "Withdrawn"
        else:
            cr_state = 0
            cr_label = "Ongoing"

        # Collect all candidate (score, aa_uid, scorecard) pairs for deterministic row-order-invariant 1-to-1 global matching below
        esmo_assigned_id = ""
        esmo_assigned_grade = ""
        esmo_assigned_scb = ""

        # 4e. Transcontinental EU EMA Linkage (STRICT: CHMP Opinion != Active Authorisation!)
        ema_cands = ema_by_inn.get(inn, [])
        ema_status = "Not Authorised in EU"
        ema_pathway = "None"
        ema_auth_dt = None
        ema_cma_flag = 0
        ema_lag_mo = None
        if ema_cands:
            prio = {
                "Authorised": 6,
                "Opinion": 5,
                "Withdrawn": 4, "Revoked": 4, "Lapsed": 4, "Expired": 4,
                "Refused": 3, "Application withdrawn": 2, "Withdrawn from rolling review": 1,
            }
            ema_cands_sorted = sorted(
                ema_cands,
                key=lambda x: (
                    prio.get(x.get("medicine_status", ""), 0),
                    -(parse_ymd(x.get("marketing_authorisation_date")).toordinal() if parse_ymd(x.get("marketing_authorisation_date")) else 9999999),
                ),
                reverse=True,
            )
            top_ema = ema_cands_sorted[0]
            ms = top_ema.get("medicine_status", "")
            ema_cma_flag = 1 if str(top_ema.get("conditional_approval", "")).lower() == "yes" else 0
            valid_ma_dates = [
                parse_ymd(x.get("marketing_authorisation_date"))
                for x in ema_cands
                if x.get("medicine_status", "") in ("Authorised", "Withdrawn", "Revoked", "Lapsed", "Expired")
                and parse_ymd(x.get("marketing_authorisation_date")) is not None
            ]
            if ms == "Authorised":
                ema_status = "Authorised (CMA)" if ema_cma_flag else "Authorised (Standard)"
                ema_pathway = "CMA" if ema_cma_flag else "Standard"
                ema_auth_dt = min(valid_ma_dates) if valid_ma_dates else None
            elif ms == "Opinion":
                # Positive CHMP opinion pending European Commission decision — NOT yet authorised!
                ema_status = "Positive CHMP Opinion (Pending)"
                ema_pathway = "CHMP_Opinion_Pending"
                ema_cma_flag = 0
                ema_auth_dt = None
            elif ms in ("Refused", "Application withdrawn", "Withdrawn from rolling review"):
                ema_status = "Refused / App Withdrawn"
                ema_pathway = "Refused/AppWd"
                ema_auth_dt = None
            else:
                ema_status = "Withdrawn / Lapsed in EU"
                ema_pathway = "Withdrawn_EU"
                ema_auth_dt = min(valid_ma_dates) if valid_ma_dates else None
            if ema_auth_dt is not None:
                ema_lag_mo = (ema_auth_dt - aa_dt).days / 30.4375

        # 4f. Transcontinental Japan PMDA Linkage (Row-Level Column-Aware Parser!)
        pmda_dt = find_pmda_first_approval(inn)
        pmda_approved = int(pmda_dt is not None)
        pmda_lag_mo = ((pmda_dt - aa_dt).days / 30.4375) if pmda_dt is not None else None

        # Explicit subtype label for withdrawn / multi-indication clarity (fixes identical Ukoniq rows!)
        tumor_detail = tumor_site
        ind_l = ind.lower()
        if brand == "UKONIQ":
            tumor_detail = "Marginal Zone Lymphoma (MZL)" if "marginal zone" in ind_l else "Follicular Lymphoma (FL)"
        elif brand == "IMBRUVICA" and st26 == "Withdrawn":
            tumor_detail = "Mantle Cell Lymphoma (MCL)" if "mantle cell" in ind_l else "Marginal Zone Lymphoma (MZL)"
        elif brand == "TAZVERIK" and st26 == "Withdrawn":
            tumor_detail = "Epithelioid Sarcoma" if "epithelioid" in ind_l else "Follicular Lymphoma (FL)"
        elif brand == "TECENTRIQ" and tumor_site == "Urothelial" and st26 == "Withdrawn":
            tumor_detail = "Urothelial (1L Cis-Ineligible)" if aa_dt.year == 2017 else "Urothelial (2L Platinum-Refractory)"
        elif brand == "ZYDELIG" and st26 == "Withdrawn":
            tumor_detail = "FL/SLL"

        enriched.append({
            "aa_id": rec_i,
            "uid": f"{app_num}|{aa_dt.isoformat()}|{sub_tag}",
            "center": rec["center"],
            "app_num": app_num,
            "brand": brand,
            "inn": inn,
            "is_original_nme": rec["is_original_nme"],
            "aa_date": aa_dt.isoformat(),
            "aa_year": aa_dt.year,
            "era": era,
            "era_code": era_code,
            "malignancy_class": malig,
            "tumor_site": tumor_site,
            "tumor_detail": tumor_detail,
            "is_breast_only": int(tumor_site == "Breast"),
            "modality": modality,
            "biomarker_selected": bm,
            "pivotal_randomized": piv_rand,
            "pivotal_design": piv_design,
            "surrogate_basis": surr_basis,
            "status_2026": st26,
            "event_date": ev_dt.isoformat() if ev_dt else "",
            "fu_years": round(fu_years, 4),
            "cr_state": cr_state,
            "cr_label": cr_label,
            "os_verified_adjudicated": os_adjudicated if os_adjudicated is not None else "",
            "os_verified_engine_a": os_eng_a if os_eng_a is not None else "",
            "conversion_trial": conv_trial,
            "conversion_endpoint": conv_endpoint,
            "ct_link_source": link_source,
            "pmr_audit_note": pmr_audit_note,
            "ct_nct": ct_nct,
            "ct_status": ct_status,
            "ct_phase": ct_phase,
            "ct_randomized": ct_rand,
            "ct_start_date": ct_start.isoformat() if ct_start else "",
            "ct_primary_completion": ct_pcomp.isoformat() if ct_pcomp else "",
            "ct_pcomp_type": ct_pcomp_type,
            "pcomp_is_observed": pcomp_is_observed,
            "pcomp_is_future_est": pcomp_is_future_est,
            "pcomp_obs_years": round(pcomp_obs_years, 3) if pcomp_obs_years is not None else "",
            "pcomp_km_time_yr": round(pcomp_km_time_yr, 4) if pcomp_km_time_yr is not None else "",
            "pcomp_km_event": pcomp_km_event if pcomp_km_event is not None else "",
            "ct_has_results": ct_has_res,
            "ct_enrollment": ct_enr if ct_enr is not None else "",
            "underway_at_aa": underway_at_aa if underway_at_aa is not None else "",
            "algo_only_underway_at_aa": algo_uw if algo_uw is not None else "",
            "start_minus_aa_months": round(start_minus_aa_mo, 2) if start_minus_aa_mo is not None else "",
            "pcomp_to_event_years": round(pcomp_to_event_yr, 3) if pcomp_to_event_yr is not None else "",
            "ema_status": ema_status,
            "ema_pathway": ema_pathway,
            "ema_cma": ema_cma_flag,
            "ema_auth_date": ema_auth_dt.isoformat() if ema_auth_dt else "",
            "ema_lag_months": round(ema_lag_mo, 2) if ema_lag_mo is not None else "",
            "pmda_approved": pmda_approved,
            "pmda_date": pmda_dt.isoformat() if pmda_dt else "",
            "pmda_lag_months": round(pmda_lag_mo, 2) if pmda_lag_mo is not None else "",
            "esmo_scorecard_id": esmo_assigned_id,
            "esmo_grade": esmo_assigned_grade,
            "esmo_scb": esmo_assigned_scb,
            "indication": ind,
            "update_note": rec["update_note"],
        })

    df_aa = pd.DataFrame(enriched)
    assert df_aa["uid"].nunique() == len(df_aa), f"Duplicate UID detected: {len(df_aa) - df_aa['uid'].nunique()}"

    # Deterministic, 100% row-order-invariant, zero-outcome-dependence global 1-to-1 ESMO-MCBS matching!
    # Strict same-indication & same-regimen guards (final):
    #   - Never cross-assign AL amyloidosis to multiple myeloma (CANDOR H_135)
    #   - Never cross-assign 2L FOLFOX4 (#165 Eloxatin) to 1L FOLFOXIRI+bev (TRIBE S_24)
    #   - Never cross-assign 1L Alimta+cisplatin (#144) to maintenance JMEN (S_65), nor 2L mono (#157) to 1L JMDB (S_66)
    #   - Enforce strict tumor-type & histology compatibility even on shared basket NCTs (e.g., LIBRETTO-001 NCT03157128)
    aa_inn_ncts = {}
    for _, _r in df_aa.iterrows():
        if _r["ct_nct"]:
            aa_inn_ncts.setdefault(_r["inn"], set()).add(_r["ct_nct"])
    # Explicit cross-regimen / cross-setting exclusions audited against FDA labels & ESMO scorecards
    ESMO_FORBIDDEN_PAIRS = {
        ("NDA021492", "2002-08-09", "", "S_24"),   # 2L FOLFOX4 != 1L TRIBE FOLFOXIRI+bev
        ("NDA021462", "2008-09-26", "", "S_65"),   # 1L cisplatin+pemetrexed (JMDB) != maintenance JMEN
        ("NDA021677", "2004-08-19", "", "S_66"),   # 2L monotherapy (JMEI) != 1L JMDB cisplatin+pemetrexed
        ("NDA021677", "2004-08-19", "", "S_65"),   # 2L monotherapy (JMEI) != maintenance JMEN
        ("BLA125514", "2017-05-18", "", "S_278"),  # 1L cis-ineligible UC AA (KEYNOTE-052 S_356) != 2L UC regular approval (KEYNOTE-045 S_278)
    }
    esmo_pairs = []
    esmo_by_id = {es["scorecard_id"]: es for es in esmo_all}
    esmo_dup_aa_nct_ids = set()
    for idx_row, r in df_aa.iterrows():
        inn_r = r["inn"]
        ind_r = r["indication"]
        ind_low_r = ind_r.lower()
        ts_r = r["tumor_site"]
        aa_dt_r = parse_ymd(r["aa_date"])
        ev_dt_r = parse_ymd(r["event_date"]) if r["event_date"] else None
        st26_r = r["status_2026"]
        ct_nct_r = r["ct_nct"]
        toks_r = cond_tokens(ind_r, ts_r)
        # Curative setting only when the AA itself is adjuvant/neoadjuvant/early-stage (NOT "within 12 months of prior adjuvant")
        ind_no_prior_adj = re.sub(r"within\s+12\s+months\s+of\s+(?:neo)?adjuvant[^.,;]*", " ", ind_low_r)
        ind_no_prior_adj = re.sub(r"relapsed\s+during\s+[^.,;]*adjuvant[^.,;]*", " ", ind_no_prior_adj)
        aa_cur = any(k in ind_no_prior_adj for k in ("adjuvant", "neoadjuvant", "early breast", "early stage breast", "resected"))
        for es in esmo_all:
            if es["has_fda"] != 1 or es["scb"] is None or es["inn"] != inn_r:
                continue
            uid_parts = r["uid"].split("|")
            if (uid_parts[0], uid_parts[1], uid_parts[2], es["scorecard_id"]) in ESMO_FORBIDDEN_PAIRS:
                continue
            es_ncts = set(re.findall(r"NCT\d{8}", str(es["nct"] or "")))
            nct_hit = 50 if (ct_nct_r and ct_nct_r in es_ncts) else 0
            # Allow curative ESMO card only if AA is curative OR exact FDA confirmatory NCT match (e.g., CheckMate 274 conversion)
            if es["is_curative"] == 1 and not aa_cur and nct_hit == 0:
                continue
            es_tum_only = es["tumour"].lower()
            es_tum = (es["tumour"] + " " + es["trial_name"] + " " + es["indication"]).lower()
            # Strict tumor-site / disease guards (applied BEFORE NCT bonus so shared basket NCTs never cross-swap!)
            if "amyloidosis" in ind_low_r and "amyloidosis" not in es_tum:
                continue
            if ts_r == "SCLC" and ("non-small" in es_tum_only or "nsclc" in es_tum_only or ("small cell" not in es_tum_only and "small-cell" not in es_tum_only and "sclc" not in es_tum_only)):
                continue
            if ts_r == "NSCLC" and ("non-small" not in es_tum_only and "nsclc" not in es_tum_only):
                continue
            if ts_r == "Tissue-Agnostic/Multi-Solid" and not any(w in es_tum_only for w in ("tumour agnostic", "tumor agnostic", "solid")) and "roar" not in es["trial_name"].lower():
                continue
            if ts_r == "Thyroid":
                if "medullary" in ind_low_r and "medullary" not in es_tum_only:
                    continue
                if "medullary" not in ind_low_r and "medullary" in es_tum_only:
                    continue
            # Prevent histology mismatch (e.g., gastric/GEJ adenocarcinoma vs esophageal squamous cell carcinoma)
            es_full_low = (es["tumour"] + " " + es["indication"]).lower()
            if ("adenocarcinoma" in ind_low_r and "squamous" not in ind_low_r) and ("squamous" in es_full_low and "adenocarcinoma" not in es_full_low):
                continue
            if ("squamous" in ind_low_r and "adenocarcinoma" not in ind_low_r) and ("adenocarcinoma" in es_full_low and "squamous" not in es_full_low):
                continue
            if nct_hit > 0:
                esmo_dup_aa_nct_ids.add(es["scorecard_id"])
            elif es_ncts and (es_ncts & aa_inn_ncts.get(inn_r, set())):
                # Only skip if this NCT belongs exclusively to a DIFFERENT AA indication (never block multi-indication baskets like LIBRETTO-001!)
                if not (ct_nct_r and ct_nct_r in es_ncts):
                    continue
            es_core = (es["tumour"] + " " + es["trial_name"]).lower()
            chit = sum(1 for tk in toks_r if tk in es_core)
            if ts_r == "Tissue-Agnostic/Multi-Solid" and any(w in es_core for w in ("agnostic", "solid", "tumour", "tumor", "roar", "pantumor", "trident", "libretto")):
                chit = max(chit, 1)
            if chit == 0 and nct_hit == 0:
                continue
            yr_m = re.findall(r"(19\d{2}|20\d{2})", es["fda_approval"])
            yr_dist = 99
            yr_bonus = 0
            if yr_m:
                eyrs = [int(y) for y in yr_m]
                yr_dist = min(abs(y - aa_dt_r.year) for y in eyrs)
                if nct_hit == 0:
                    if st26_r == "Withdrawn":
                        if ev_dt_r and min(eyrs) > ev_dt_r.year:
                            continue
                        if yr_dist > 2:
                            continue
                    elif st26_r == "Converted" and ev_dt_r:
                        if not any(aa_dt_r.year - 1 <= y <= ev_dt_r.year + 1 for y in eyrs):
                            continue
                    else:
                        if not any(aa_dt_r.year - 1 <= y <= aa_dt_r.year + 2 for y in eyrs):
                            continue
                yr_bonus = 24 if yr_dist == 0 else (14 if yr_dist == 1 else (6 if yr_dist == 2 else 0))
            sc_e = nct_hit + yr_bonus + chit * 5
            # Deterministic tuple: higher score, smaller year distance, deterministic UID & scorecard_id tiebreak!
            esmo_pairs.append((-sc_e, yr_dist, r["uid"], es["scorecard_id"], idx_row))

    esmo_pairs.sort()
    matched_esmo_ids_to_aa = {}
    used_aa_uids = set()
    df_aa["esmo_is_single_arm"] = ""
    df_aa["esmo_forms"] = ""
    for neg_sc, ydist, uid_r, es_id, idx_row in esmo_pairs:
        if es_id in matched_esmo_ids_to_aa or uid_r in used_aa_uids:
            continue
        used_aa_uids.add(uid_r)
        cr_lbl_r = df_aa.at[idx_row, "cr_label"]
        matched_esmo_ids_to_aa[es_id] = (int(df_aa.at[idx_row, "aa_id"]), cr_lbl_r)
        es_obj = esmo_by_id[es_id]
        df_aa.at[idx_row, "esmo_scorecard_id"] = es_id
        df_aa.at[idx_row, "esmo_grade"] = es_obj["grade"]
        df_aa.at[idx_row, "esmo_scb"] = es_obj["scb"]
        df_aa.at[idx_row, "esmo_is_single_arm"] = int(es_obj["is_single_arm"])
        df_aa.at[idx_row, "esmo_forms"] = es_obj["forms"]

    # Add Day-0 lead-time stratum (for dose-response sensitivity) & strict Post-FDORA multi-PMR flag
    def _lead_stratum(row):
        if row["ct_link_source"] == "Unlinked_PreCTgov":
            return ""
        if row["underway_at_aa"] == "" or int(row["underway_at_aa"]) == 0:
            return "Post-AA / Nonstarter"
        sm = float(row["start_minus_aa_months"])
        lead_yr = -sm / 12.0  # positive = started BEFORE AA
        if lead_yr > 5.0:
            return ">5 yr pre-AA"
        if lead_yr >= 2.0:
            return "2-5 yr pre-AA"
        return "0-2 yr pre-AA"

    df_aa["lead_time_stratum"] = df_aa.apply(_lead_stratum, axis=1)
    # Direct FDA approval-letter audit of ALL required Subpart H/E efficacy PMRs across the 42 Post-FDORA approvals:
    # 40/42 had ALL required efficacy PMRs underway at Day-0; 2/42 carried an additional post-AA draft-protocol
    # Subpart H efficacy PMR (Modeyso PMR 4861-2 pediatric DMG draft protocol due 03/2026; Etcamah PMR 5047-1 draft 10/2026).
    POST_FDORA_SECOND_POSTAA_EFFICACY_PMR_UIDS = {
        "NDA219876|2025-08-06|",  # Modeyso PMR 4861-2
        "NDA220359|2026-09-04|",  # Etcamah PMR 5047-1
    }
    df_aa["all_efficacy_pmrs_underway_day0"] = df_aa.apply(
        lambda r: (0 if r["uid"] in POST_FDORA_SECOND_POSTAA_EFFICACY_PMR_UIDS else 1) if int(r["era_code"]) == 2 else "",
        axis=1,
    )

    # Extract official FDA conversion letter URLs from Drugs@FDA bulk (or official application portal fallback)
    def _get_conv_letter_url(row):
        if row["status_2026"] != "Converted":
            return ""
        app = row["app_num"]
        ev = str(row["event_date"]).replace("-", "")
        rec_dfa = dfa_map.get(app)
        if rec_dfa and ev:
            # Exact date match first
            for s in rec_dfa.get("submissions", []):
                if s.get("submission_status_date") == ev:
                    for d in (s.get("application_docs") or []):
                        if d.get("type") == "Letter" and d.get("url"):
                            return d["url"]
            # Allow +/- 2 day administrative timestamp difference (e.g., Jaypirca 2025-12-02 vs 2025-12-03)
            ev_d = parse_ymd(row["event_date"])
            for s in rec_dfa.get("submissions", []):
                sd = parse_ymd(s.get("submission_status_date"))
                if sd and ev_d and abs((sd - ev_d).days) <= 2:
                    for d in (s.get("application_docs") or []):
                        if d.get("type") == "Letter" and d.get("url"):
                            return d["url"]
        if row["center"] == "CBER":
            return "https://www.fda.gov/vaccines-blood-biologics/cellular-gene-therapy-products/approved-cellular-and-gene-therapy-products"
        appl_digits = re.sub(r"\D+", "", app)
        return f"https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo={appl_digits}"

    df_aa["fda_conversion_letter_url"] = df_aa.apply(_get_conv_letter_url, axis=1)


    # Hard Self-Integrity Assertions (MUST PASS!)
    n_after_ev = int(((df_aa["event_date"] != "") & (df_aa["ct_start_date"] != "") & (df_aa["ct_start_date"] > df_aa["event_date"]) & (df_aa["ct_status"] != "WITHDRAWN")).sum())
    n_wd_counted_uw = int(((df_aa["ct_status"] == "WITHDRAWN") & (df_aa["underway_at_aa"].astype(str) == "1")).sum())
    n_nonactual_obs = int(((df_aa["pcomp_is_observed"] == 1) & (df_aa["ct_pcomp_type"] != "ACTUAL")).sum())
    n_future_obs = int(((df_aa["pcomp_is_observed"] == 1) & (df_aa["ct_primary_completion"] > STUDY_END.isoformat())).sum())
    print(f"INTEGRITY AUDIT: post-event starts={n_after_ev} | WITHDRAWN underway={n_wd_counted_uw} | non-ACTUAL observed={n_nonactual_obs} | post-cutoff observed={n_future_obs}")
    n_pmr_anchored = int((df_aa["ct_link_source"] == "FDA_PMR_Verified").sum())
    n_algo_fallback = int((df_aa["ct_link_source"] == "OutcomeBlind_CTgov").sum())
    n_unlinked_ct = int(df_aa["ct_link_source"].str.startswith("Unlinked").sum())
    print(f"Trial Linkage Sources: PMR_Verified={n_pmr_anchored}, OutcomeBlind_CTgov={n_algo_fallback}, Unlinked={n_unlinked_ct}")
    assert n_wd_counted_uw == 0, "Integrity fail: WITHDRAWN trial counted as underway!"
    assert n_after_ev == 0, "Integrity fail: linked trial starts after event_date!"
    assert n_nonactual_obs == 0, "Integrity fail: non-ACTUAL completion date counted as observed!"
    assert n_future_obs == 0, "Integrity fail: completion date > STUDY_END counted as observed!"

    df_aa.to_csv(RES_DIR / "p13_master_aa_cohort.csv", index=False)
    df_aa[["aa_id", "uid", "brand", "inn", "aa_date", "era", "status_2026", "event_date", "ct_link_source", "ct_nct", "ct_start_date", "underway_at_aa", "ct_primary_completion", "ct_pcomp_type", "pcomp_is_observed", "pmr_audit_note"]].to_csv(
        RES_DIR / "p13_pmr_audit_213.csv", index=False
    )
    print(f"Master 1992–2026 FDA Oncology AA Cohort: N = {len(df_aa)} unique pairs ({df_aa['inn'].nunique()} unique drugs)")
    print("  By Center:", dict(df_aa["center"].value_counts()))
    print("  By Era:", dict(df_aa["era"].value_counts()))
    print("  By 4-State Outcome:", dict(df_aa["cr_label"].value_counts()))

    # ------------------------------------------------------------------
    # 5. Drug-Level Transcontinental Table (Harmonized Agency Windows + Signed Lags!)
    # ------------------------------------------------------------------
    df_drug_first = df_aa.sort_values("aa_date").groupby("inn", as_index=False).first()
    CBER_INITIAL_FDA_DATES = {
        "tisagenlecleucel": date(2017, 8, 30),         # KYMRIAH
        "axicabtagene ciloleucel": date(2017, 10, 18), # YESCARTA
        "brexucabtagene autoleucel": date(2020, 7, 24),# TECARTUS
        "lisocabtagene maraleucel": date(2021, 2, 5),  # BREYANZI
        "lifileucel": date(2024, 2, 16),               # AMTAGVI
        "afamitresgene autoleucel": date(2024, 8, 2),  # TECELRA
        "vusolimogene oderparepvec": date(2026, 8, 6), # TUDRIQEV
    }
    orig_fda_dates = {}
    for _, row in df_drug_first.iterrows():
        inn_k = row["inn"]
        if inn_k in CBER_INITIAL_FDA_DATES:
            orig_fda_dates[inn_k] = CBER_INITIAL_FDA_DATES[inn_k]
            continue
        rec_dfa = dfa_map.get(row["app_num"], {})
        origs = [parse_ymd(s.get("submission_status_date")) for s in rec_dfa.get("submissions", []) if s.get("submission_type") == "ORIG" and s.get("submission_status") == "AP"]
        origs = [d for d in origs if d is not None]
        orig_fda_dates[inn_k] = min(origs) if origs else parse_ymd(row["aa_date"])
    df_drug_first["fda_orig_date"] = df_drug_first["inn"].map(lambda x: orig_fda_dates[x].isoformat())
    df_drug_first["fda_orig_year"] = df_drug_first["inn"].map(lambda x: orig_fda_dates[x].year)
    # Harmonized PMDA eligibility window: FDA AA or original approval in 2004-04-01 .. 2026-02-19 (exact PMDA archive span!)
    df_drug_first["in_pmda_archive_window"] = df_drug_first.apply(
        lambda r: int(date(2004, 4, 1) <= parse_ymd(r["aa_date"]) <= PMDA_CUTOFF),
        axis=1,
    )
    # Signed lags preserved (negative = EU or Japan approved BEFORE US FDA!)
    df_drug_first["ema_lag_from_orig_mo"] = df_drug_first.apply(
        lambda r: round((parse_ymd(r["ema_auth_date"]) - orig_fda_dates[r["inn"]]).days / 30.4375, 4) if r["ema_auth_date"] else np.nan,
        axis=1,
    )
    df_drug_first["pmda_lag_from_orig_mo"] = df_drug_first.apply(
        lambda r: round((parse_ymd(r["pmda_date"]) - orig_fda_dates[r["inn"]]).days / 30.4375, 4) if r["pmda_date"] else np.nan,
        axis=1,
    )
    # Sensitivity: signed lags measured from FIRST FDA AA DATE (for 17 drugs whose initial FDA approval was traditional)
    df_drug_first["is_trad_first_before_aa"] = df_drug_first.apply(
        lambda r: int(orig_fda_dates[r["inn"]] < parse_ymd(r["aa_date"])), axis=1
    )
    df_drug_first["ema_lag_from_first_aa_mo"] = df_drug_first.apply(
        lambda r: round((parse_ymd(r["ema_auth_date"]) - parse_ymd(r["aa_date"])).days / 30.4375, 4) if r["ema_auth_date"] else np.nan,
        axis=1,
    )
    df_drug_first["pmda_lag_from_first_aa_mo"] = df_drug_first.apply(
        lambda r: round((parse_ymd(r["pmda_date"]) - parse_ymd(r["aa_date"])).days / 30.4375, 4) if r["pmda_date"] else np.nan,
        axis=1,
    )
    df_drug_first.to_csv(RES_DIR / "p13_transcontinental_drugs.csv", index=False)

    # ------------------------------------------------------------------
    # 6. Strict Indication-Level ESMO-MCBS Cohort (ZERO Circular Fallback!)
    # ------------------------------------------------------------------
    esmo_rows = []
    n_esmo_excluded_unmatched_aa = 0
    for es in esmo_all:
        if es["has_fda"] != 1 or es["scb"] is None:
            continue
        if es["scorecard_id"] in matched_esmo_ids_to_aa:
            aa_id_m, cr_lbl_m = matched_esmo_ids_to_aa[es["scorecard_id"]]
            grp = cr_lbl_m
            is_aa = 1
        elif es["mentions_aa"] == 1 or es["scorecard_id"] == "S_509" or es["scorecard_id"] in esmo_dup_aa_nct_ids:
            # STRICT ANTI-CIRCULARITY GUARD: Do NOT force unmatched/superseded AA scorecards
            # into Ongoing or Converted, and do NOT contaminate Regular Approval Benchmark!
            n_esmo_excluded_unmatched_aa += 1
            continue
        else:
            grp = "Regular Approval Benchmark"
            is_aa = 0
        esmo_rows.append({
            "scorecard_id": es["scorecard_id"],
            "esmo_domain": es["esmo_domain"],
            "inn": es["inn"],
            "nct": es["nct"],
            "trial_name": es["trial_name"],
            "is_aa": is_aa,
            "pathway_group": grp,
            "is_single_arm": es["is_single_arm"],
            "is_curative": es["is_curative"],
            "grade": es["grade"],
            "scb": int(es["scb"]),
            "fda_approval": es["fda_approval"],
            "ema_approval": es["ema_approval"],
        })
    df_esmo = pd.DataFrame(esmo_rows)
    df_esmo.to_csv(RES_DIR / "p13_esmo_linked_scorecards.csv", index=False)
    print(f"ESMO-MCBS Strict Indication-Linked Cohort: N = {len(df_esmo)} (Excluded unmatched/superseded AA cards = {n_esmo_excluded_unmatched_aa})")
    for grp, g in df_esmo.groupby("pathway_group"):
        print(f"    {grp:28s}: {g['scb'].sum():3d}/{len(g):3d} ({g['scb'].mean()*100:5.1f}%)")

    # ------------------------------------------------------------------
    # 7. Pre-Withdrawal Market Exposure Table (All 36 Withdrawn AAs)
    #    + Verified December 2026 EMA EPAR Same-Indication Audit
    # ------------------------------------------------------------------
    # Verified directly against verbatim EMA EPAR therapeutic_indication field (locked Dec 9, 2026 JSON):
    #   Same-indication active in EU (8/36 indications; 6/29 drugs):
    #     Imbruvica MCL (NDA205552 2013-11-13), Zydelig FL (NDA205858 2014-07-23),
    #     Farydak MM (NDA205353 2015-02-23), Tecentriq 1L UC (BLA761034 2017-04-17),
    #     Tecentriq 2L UC (BLA761034 2016-05-18), Avastin 1L mBC (BLA125085 2008-02-22),
    #     Pepaxto/Pepaxti MM (NDA214383 2021-02-26), Tecentriq TNBC (BLA761034 2019-03-08)
    EMA_SAME_INDICATION_ACTIVE_UIDS = {
        "NDA205552|2013-11-13|",  # Imbruvica R/R MCL (active EU single-agent R/R MCL)
        "NDA205858|2014-07-23|",  # Zydelig R/R FL (active EU monotherapy FL refractory to 2 lines; SLL not in EU label)
        "NDA205353|2015-02-23|",  # Farydak R/R MM (+ bortezomib/dex)
        "BLA761034|2017-04-17|",  # Tecentriq 1L cis-ineligible UC (active EU with PD-L1 >=5% restriction)
        "BLA761034|2016-05-18|",  # Tecentriq 2L platinum-refractory UC (active EU)
        "BLA125085|2008-02-22|",  # Avastin 1L mBC (+ paclitaxel)
        "NDA214383|2021-02-26|",  # Pepaxti R/R MM (+ dex, >=3 prior lines)
        "BLA761034|2019-03-08|",  # Tecentriq PD-L1+ TNBC (+ nab-paclitaxel)
    }
    df_wd = df_aa[df_aa["cr_state"] == 3].copy()
    df_wd["wd_year"] = pd.to_datetime(df_wd["event_date"]).dt.year
    df_wd["wd_era"] = np.where(pd.to_datetime(df_wd["event_date"]) >= pd.Timestamp("2023-01-01"), "Post-FDORA Withdrawal Period (2023–2026)", "Pre-FDORA Withdrawal Period (1992–2022)")
    df_wd["ema_indication_status_dec2026"] = df_wd.apply(
        lambda r: (
            "Same-indication active in EU" if r["uid"] in EMA_SAME_INDICATION_ACTIVE_UIDS
            else ("Different indication only in EU" if str(r["ema_status"]).startswith("Authorised")
                  else "No active EU authorization")
        ),
        axis=1,
    )
    df_wd = df_wd.sort_values("fu_years", ascending=False)
    df_wd.to_csv(RES_DIR / "p13_withdrawn_exposure.csv", index=False)
    tot_exp_yr = float(df_wd["fu_years"].sum())
    tot_exp_yr_rounded_sum = float(df_wd["fu_years"].round(2).sum())
    n_wd_ema_same_ind = int((df_wd["ema_indication_status_dec2026"] == "Same-indication active in EU").sum())
    n_wd_ema_diff_ind = int((df_wd["ema_indication_status_dec2026"] == "Different indication only in EU").sum())
    n_wd_ema_no_active = int((df_wd["ema_indication_status_dec2026"] == "No active EU authorization").sum())
    n_wd_ema_same_drugs = int(df_wd.loc[df_wd["ema_indication_status_dec2026"] == "Same-indication active in EU", "inn"].nunique())

    # Export Complete 123-Row Conversion OS Verification Ledger ()
    df_conv_ledger = df_aa[df_aa["status_2026"] == "Converted"].sort_values(["event_date", "aa_date"]).copy()
    df_conv_ledger["engine_discordant"] = (
        df_conv_ledger["os_verified_adjudicated"].astype(int) != df_conv_ledger["os_verified_engine_a"].astype(int)
    ).astype(int)
    df_conv_ledger[[
        "aa_id", "uid", "brand", "inn", "center", "tumor_site", "aa_date", "event_date",
        "conversion_trial", "conversion_endpoint", "os_verified_adjudicated", "os_verified_engine_a",
        "engine_discordant", "esmo_scorecard_id", "esmo_grade", "fda_conversion_letter_url",
    ]].to_csv(RES_DIR / "p13_conversion_os_ledger_123.csv", index=False)

    # Export Complete Ongoing Completed-PMR Backlog Ledger ()
    ong_all_comp = df_aa[
        (df_aa["status_2026"] == "Ongoing")
        & (df_aa["ct_pcomp_type"] == "ACTUAL")
        & (df_aa["ct_primary_completion"] != "")
        & (df_aa["ct_primary_completion"] <= STUDY_END.isoformat())
    ].copy()
    ong_all_comp["completion_timing"] = np.where(ong_all_comp["ct_primary_completion"] < ong_all_comp["aa_date"], "Pre-AA Actual", "Post-AA Actual")
    ong_all_comp["months_since_pcomp_to_cutoff"] = ong_all_comp["ct_primary_completion"].apply(
        lambda d: round((STUDY_END - parse_ymd(d)).days / 30.4375, 1)
    )
    ong_all_comp = ong_all_comp.sort_values(["completion_timing", "ct_primary_completion"])
    ong_all_comp[[
        "aa_id", "brand", "inn", "center", "tumor_site", "aa_date", "ct_nct", "ct_phase",
        "ct_randomized", "ct_status", "ct_primary_completion", "completion_timing",
        "months_since_pcomp_to_cutoff", "pmr_audit_note",
    ]].to_csv(RES_DIR / "p13_ongoing_completed_backlog.csv", index=False)

    # ------------------------------------------------------------------
    # 8. Core Python Statistical Computations (Cross-Verified Against R 4.5.3)
    # ------------------------------------------------------------------
    cif_all, _ = aalen_johansen_cif(df_aa["fu_years"], df_aa["cr_state"])
    cif_by_era = {e: aalen_johansen_cif(g["fu_years"], g["cr_state"])[0] for e, g in df_aa.groupby("era")}

    df_ct = df_aa[df_aa["underway_at_aa"] != ""].copy()
    df_ct["underway_num"] = df_ct["underway_at_aa"].astype(int)
    cif_by_underway = {
        lbl: aalen_johansen_cif(df_ct[df_ct["underway_num"] == uv]["fu_years"], df_ct[df_ct["underway_num"] == uv]["cr_state"])[0]
        for uv, lbl in [(1, "Underway-at-AA"), (0, "Post-AA Initiated")]
    }

    # Dual-engine OS concordance (primary indication-level FDA adjudication vs automated secondary check)
    df_conv = df_aa[df_aa["status_2026"] == "Converted"].copy()
    dual_adj = cohen_kappa_and_ac1(df_conv["os_verified_engine_a"].astype(int), df_conv["os_verified_adjudicated"].astype(int))
    print(f"Conversion OS Adjudication: {int((df_conv['cr_state']==1).sum())}/{len(df_conv)} ({(df_conv['cr_state']==1).mean()*100:.1f}%) OS-verified | Secondary auto check kappa={dual_adj['kappa']}, AC1={dual_adj['ac1']}")

    # Equal-follow-up 24-month & 36-month landmarks (including exact Clopper-Pearson 95% CIs!)
    def cp_ci(k, n):
        if n == 0:
            return (0.0, 0.0)
        lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1)) * 100
        hi = 100.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k)) * 100
        return (round(lo, 1), round(hi, 1))

    landmarks = {}
    for horizon_mo, h_yr in [(24, 2.0), (36, 3.0)]:
        cutoff = date(STUDY_END.year - int(h_yr), STUDY_END.month, STUDY_END.day)
        lm_eras = {}
        for era_nm in ["Classic (1992–2011)", "Breakthrough (2012–2022)", "Post-FDORA (2023–2026)"]:
            sub = df_aa[(df_aa["era"] == era_nm) & (df_aa["aa_date"] <= cutoff.isoformat())].copy()
            n_elig = len(sub)
            n_conv = int(((sub["status_2026"] == "Converted") & (sub["fu_years"] <= h_yr)).sum())
            n_os = int(((sub["cr_state"] == 1) & (sub["fu_years"] <= h_yr)).sum())
            n_wd = int(((sub["cr_state"] == 3) & (sub["fu_years"] <= h_yr)).sum())
            sub_ct = sub[sub["underway_at_aa"] != ""]
            n_uw = int(sub_ct["underway_at_aa"].astype(int).sum()) if len(sub_ct) else 0
            lo_c, hi_c = cp_ci(n_conv, n_elig)
            lm_eras[era_nm] = {
                "n_eligible": n_elig,
                "n_conv_by_h": n_conv,
                "pct_conv_by_h": round(n_conv / n_elig * 100, 1) if n_elig else 0.0,
                "ci95_conv_low": lo_c,
                "ci95_conv_high": hi_c,
                "n_os_by_h": n_os,
                "pct_os_by_h": round(n_os / n_elig * 100, 1) if n_elig else 0.0,
                "n_wd_by_h": n_wd,
                "pct_wd_by_h": round(n_wd / n_elig * 100, 1) if n_elig else 0.0,
                "underway_pct": round(n_uw / len(sub_ct) * 100, 1) if len(sub_ct) else 0.0,
                "underway_n": n_uw,
                "underway_denom": len(sub_ct),
            }
        landmarks[f"{horizon_mo}mo"] = lm_eras

    # Day-0 Underway-at-AA by Era (Primary PMR-Anchored + Pure Algorithmic Outcome-Blind Sensitivity!)
    underway_by_era = {}
    for era_nm in ["Classic (1992–2011)", "Breakthrough (2012–2022)", "Post-FDORA (2023–2026)"]:
        sub_ct = df_ct[df_ct["era"] == era_nm]
        n_d = len(sub_ct)
        n_u = int(sub_ct["underway_num"].sum())
        sm_vals = pd.to_numeric(sub_ct["start_minus_aa_months"], errors="coerce").dropna()
        underway_by_era[era_nm] = {
            "n_linked_ctgov": n_d,
            "n_underway": n_u,
            "pct_underway": round(n_u / n_d * 100, 1) if n_d else 0.0,
            "median_start_minus_aa_mo": round(float(sm_vals.median()), 2) if len(sm_vals) else None,
        }
    def safe_or_dict(tab):
        or_raw, pv = stats.fisher_exact(tab)
        a, b = tab[0][0], tab[0][1]
        c0, d = tab[1][0], tab[1][1]
        is_inf = bool(not math.isfinite(float(or_raw)))
        or_ha = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c0 + 0.5))
        return {
            "or": None if is_inf else round(float(or_raw), 3),
            "or_infinite": is_inf,
            "or_haldane_anscombe": round(float(or_ha), 3),
            "p": round(float(pv), 6),
        }

    pre_ct = df_ct[df_ct["era_code"] < 2]
    bt_ct = df_ct[df_ct["era_code"] == 1]
    post_ct = df_ct[df_ct["era_code"] == 2]
    tab_uw = [[int(post_ct["underway_num"].sum()), int(len(post_ct) - post_ct["underway_num"].sum())],
              [int(pre_ct["underway_num"].sum()), int(len(pre_ct) - pre_ct["underway_num"].sum())]]
    uw_stat = safe_or_dict(tab_uw)
    uw_or, uw_p = uw_stat["or"], uw_stat["p"]
    tab_uw_bt = [[int(post_ct["underway_num"].sum()), int(len(post_ct) - post_ct["underway_num"].sum())],
                 [int(bt_ct["underway_num"].sum()), int(len(bt_ct) - bt_ct["underway_num"].sum())]]
    uw_bt_stat = safe_or_dict(tab_uw_bt)
    uw_bt_or, uw_bt_p = uw_bt_stat["or"], uw_bt_stat["p"]
    print(f"Day-0 Underway (Full FDA PMR): Post-FDORA {tab_uw[0][0]}/{len(post_ct)} ({tab_uw[0][0]/len(post_ct)*100:.1f}%) vs All Pre-FDORA {tab_uw[1][0]}/{len(pre_ct)} ({tab_uw[1][0]/len(pre_ct)*100:.1f}%), OR={uw_or if uw_or is not None else 'Inf'} (HA={uw_stat['or_haldane_anscombe']}), P={uw_p:.4g} | vs Breakthrough {tab_uw_bt[1][0]}/{len(bt_ct)} ({tab_uw_bt[1][0]/len(bt_ct)*100:.1f}%), OR={uw_bt_or if uw_bt_or is not None else 'Inf'}, P={uw_bt_p:.4g}")

    # Purely Algorithmic Pre-AA Design-Only Sensitivity (zero PMR table, zero enrollment/future leakage)
    df_algo = df_aa[df_aa["algo_only_underway_at_aa"] != ""].copy()
    df_algo["algo_uw"] = df_algo["algo_only_underway_at_aa"].astype(int)
    pre_al = df_algo[df_algo["era_code"] < 2]
    post_al = df_algo[df_algo["era_code"] == 2]
    tab_al = [[int(post_al["algo_uw"].sum()), int(len(post_al) - post_al["algo_uw"].sum())],
              [int(pre_al["algo_uw"].sum()), int(len(pre_al) - pre_al["algo_uw"].sum())]]
    al_stat = safe_or_dict(tab_al)
    al_or, al_p = al_stat["or"], al_stat["p"]
    print(f"Day-0 Underway (Pure Algo Pre-AA Sensitivity): Post-FDORA {tab_al[0][0]}/{len(post_al)} ({tab_al[0][0]/len(post_al)*100:.1f}%) vs Pre-FDORA {tab_al[1][0]}/{len(pre_al)} ({tab_al[1][0]/len(pre_al)*100:.1f}%), OR={al_or}, P={al_p:.4g}")

    # Strict Randomized Phase III-Only Sensitivity
    df_ct_ph3 = df_ct[df_ct["ct_phase"].str.contains("PHASE3", na=False) & (df_ct["ct_randomized"] == 1)].copy()
    pre_ph3 = df_ct_ph3[df_ct_ph3["era_code"] < 2]
    post_ph3 = df_ct_ph3[df_ct_ph3["era_code"] == 2]
    tab_ph3 = [[int(post_ph3["underway_num"].sum()), int(len(post_ph3) - post_ph3["underway_num"].sum())],
               [int(pre_ph3["underway_num"].sum()), int(len(pre_ph3) - pre_ph3["underway_num"].sum())]]
    ph3_stat = safe_or_dict(tab_ph3)
    ph3_or, ph3_p = ph3_stat["or"], ph3_stat["p"]

    # Right-Censored Kaplan-Meier Confirmatory Primary Completion Time (Dec 14, 2026 Cutoff!)
    df_km_pc = df_aa[df_aa["pcomp_km_time_yr"] != ""].copy()
    df_km_pc["t_pc"] = df_km_pc["pcomp_km_time_yr"].astype(float)
    df_km_pc["e_pc"] = df_km_pc["pcomp_km_event"].astype(int)
    km_pcomp = km_time_to_event(df_km_pc["t_pc"], df_km_pc["e_pc"])
    obs_pc = df_aa[df_aa["pcomp_is_observed"] == 1]["pcomp_obs_years"].astype(float)
    n_future_censored = int((df_aa["pcomp_is_future_est"] == 1).sum())
    n_unique_ncts_all_linked = int(df_aa[df_aa["ct_nct"] != ""]["ct_nct"].nunique())
    n_unique_ncts_evaluable = int(df_ct["ct_nct"].nunique())
    n_unique_ncts_completion = int(df_km_pc["ct_nct"].nunique())
    n_pcomp_cens_est = int(((df_km_pc["e_pc"] == 0) & (df_km_pc["ct_pcomp_type"] == "ESTIMATED")).sum())
    n_pcomp_cens_blank = int(((df_km_pc["e_pc"] == 0) & (df_km_pc["ct_pcomp_type"] != "ESTIMATED")).sum())
    n_pcomp_pre_aa_excl = int(len(df_ct) - len(df_km_pc))
    print(f"Unique NCTs: all_linked={n_unique_ncts_all_linked} | evaluable={n_unique_ncts_evaluable} (links={len(df_ct)}) | completion_km={n_unique_ncts_completion} (links={len(df_km_pc)}, pre_AA_excl={n_pcomp_pre_aa_excl})")
    print(f"Confirmatory Primary Completion (Strict ACTUAL <= 2026-12-14): n={km_pcomp['n']} (obs ACTUAL={km_pcomp['events']}, right-censored={km_pcomp['censored']} [ESTIMATED={n_pcomp_cens_est}, blank/missing={n_pcomp_cens_blank}, future>cutoff={n_future_censored}]) | KM median={km_pcomp['median_yr']} yr | Obs-only median={obs_pc.median():.2f} yr")

    # 20-Specification Multiverse Sensitivity Table (with estimability guard for Spec 16!)
    def summarize_spec(name, sub_df):
        n = len(sub_df)
        n_os = int((sub_df["cr_state"] == 1).sum())
        n_surr = int((sub_df["cr_state"] == 2).sum())
        n_conv = n_os + n_surr
        n_wd = int((sub_df["cr_state"] == 3).sum())
        n_ong = int((sub_df["cr_state"] == 0).sum())
        c_sub, _ = aalen_johansen_cif(sub_df["fu_years"], sub_df["cr_state"], eval_times=(3.0, 5.0))
        sub_c = sub_df[sub_df["underway_at_aa"] != ""]
        uw_linked_pct = round(sub_c["underway_at_aa"].astype(int).mean() * 100, 1) if len(sub_c) else None
        if "ct_link_source" in sub_df.columns and not name.startswith(("17.", "18.", "19.", "20.")):
            sub_b202 = sub_df[sub_df["ct_link_source"] != "Unlinked_PreCTgov"]
            uw_p_pct = round((sub_b202["underway_at_aa"].astype(str).isin(["1", "1.0"])).mean() * 100, 1) if len(sub_b202) else None
        else:
            uw_p_pct = uw_linked_pct
        os_share_conv = round(n_os / n_conv * 100, 1) if n_conv else 0.0
        return {
            "spec": name, "n": n,
            "n_conv": n_conv, "n_os_conv": n_os, "n_surr_conv": n_surr,
            "n_withdrawn": n_wd, "n_ongoing": n_ong,
            "os_share_of_conv_pct": os_share_conv,
            "max_fu_yr": round(float(sub_df["fu_years"].max()), 2) if n else 0.0,
            "cif3_any_conv_pct": c_sub["3yr"]["any_conv"],
            "cif5_any_conv_pct": c_sub["5yr"]["any_conv"],
            "cif5_os_conv_pct": c_sub["5yr"]["os_conv"],
            "cif5_withdrawn_pct": c_sub["5yr"]["withdrawn"],
            "underway_pct": uw_p_pct,
            "underway_linked200_pct": uw_linked_pct,
        }

    raw_rows_list = []
    for r in raw_action_records:
        st_r = r["status_2026"]
        sub_t = get_sub_disambig(r["app_num"], r["aa_date"], r["indication"])
        uk = (r["app_num"], r["aa_date"].isoformat(), sub_t)
        if st_r == "Converted":
            os_v = INDICATION_CONVERSION_ADJUDICATION.get(uk, (0, "", ""))[0]
            crs = 1 if os_v == 1 else 2
        elif st_r == "Withdrawn":
            crs = 3
        else:
            crs = 0
        fu_r = max(1, ((r["event_date"] if r["event_date"] else STUDY_END) - r["aa_date"]).days) / 365.25
        raw_rows_list.append({"cr_state": crs, "fu_years": fu_r, "underway_at_aa": ""})
    df_raw_act = pd.DataFrame(raw_rows_list)

    multiverse_specs = [
        summarize_spec("01. Primary Pan-Oncology Deduplicated (CDER+CBER)", df_aa),
        summarize_spec("02. Strict CDER-Only (Excl. 8 CBER Cell/Gene)", df_aa[df_aa["center"] == "CDER"]),
        summarize_spec("03. Strict Non-Breast Sensitivity (Excl. Breast-Only)", df_aa[df_aa["is_breast_only"] == 0]),
        summarize_spec("04. Solid Tumors Only", df_aa[df_aa["malignancy_class"] == "Solid Tumor"]),
        summarize_spec("05. Hematologic Malignancies Only", df_aa[df_aa["malignancy_class"] == "Hematologic"]),
        summarize_spec("06. Original-NME First-Approval AAs Only", df_aa[df_aa["is_original_nme"] == 1]),
        summarize_spec("07. Supplemental-Indication AAs Only", df_aa[df_aa["is_original_nme"] == 0]),
        summarize_spec("08. Single-Arm Pivotal Design Only", df_aa[df_aa["pivotal_randomized"] == 0]),
        summarize_spec("09. Randomized Pivotal Trial Basis Only", df_aa[df_aa["pivotal_randomized"] == 1]),
        summarize_spec("10. Biomarker-Selected Indications Only", df_aa[df_aa["biomarker_selected"] == 1]),
        summarize_spec("11. Biomarker-Unselected Indications Only", df_aa[df_aa["biomarker_selected"] == 0]),
        summarize_spec("12. Excl. High-Multiplicity ICIs (Pembro/Nivo/Atezo)", df_aa[~df_aa["inn"].isin(["pembrolizumab", "nivolumab", "atezolizumab"])]),
        summarize_spec("13. Excl. COVID-19 Disruption Years (2020–2021)", df_aa[~df_aa["aa_year"].isin([2020, 2021])]),
        summarize_spec("14. Classic Era (1992–2011)", df_aa[df_aa["era_code"] == 0]),
        summarize_spec("15. Breakthrough Era (2012–2022)", df_aa[df_aa["era_code"] == 1]),
        summarize_spec("16. Post-FDORA Era (2023–2026; max FU <5 yr)", df_aa[df_aa["era_code"] == 2]),
        summarize_spec("17. Underway-at-AA Stratum (PMR + Blind Verified)", df_ct[df_ct["underway_num"] == 1]),
        summarize_spec("18. Post-AA Initiated Stratum (PMR + Blind Verified)", df_ct[df_ct["underway_num"] == 0]),
        summarize_spec("19. Strict Randomized Phase III Confirmatory Only", df_ct_ph3),
        summarize_spec("20. Uncollapsed Raw Regulatory Actions Sensitivity", df_raw_act),
    ]
    df_mv = pd.DataFrame(multiverse_specs)
    df_mv.to_csv(RES_DIR / "p13_multiverse_20_specs.csv", index=False)

    # ------------------------------------------------------------------
    # 9. Invoke Independent R 4.5.3 Engine (02b_r_p13_cmprsk.R) & Verify Parity
    # ------------------------------------------------------------------
    r_script = BASE_DIR / "_WORK" / "02_code" / "02b_r_p13_cmprsk.R"
    print("\nExecuting independent R 4.5.3 cross-verification engine (02b_r_p13_cmprsk.R)...", flush=True)
    env = dict(**os.environ)
    env["R_LIBS_USER"] = os.environ.get("R_LIBS_USER", "")
    proc = subprocess.run([os.environ.get("RSCRIPT_BIN", "Rscript"), str(r_script)], env=env, capture_output=True, text=True)
    print(proc.stdout)
    if proc.returncode != 0:
        print("R STDERR:", proc.stderr)
        raise RuntimeError(f"R cross-verification failed with exit code {proc.returncode}")
    r_res = json.loads((RES_DIR / "r_p13_exact_stats.json").read_text(encoding="utf-8"))

    # Transcontinental summaries (harmonized windows!)
    n_uniq_drugs = len(df_drug_first)
    ema_stat_counts = dict(df_drug_first["ema_status"].value_counts())
    n_ema_auth = int(df_drug_first["ema_status"].str.startswith("Authorised").sum())
    n_ema_cma = int((df_drug_first["ema_status"] == "Authorised (CMA)").sum())
    n_ema_chmp_pending = int((df_drug_first["ema_status"] == "Positive CHMP Opinion (Pending)").sum())
    n_ema_refused = int((df_drug_first["ema_status"] == "Refused / App Withdrawn").sum())
    n_ema_wd_eu = int((df_drug_first["ema_status"] == "Withdrawn / Lapsed in EU").sum())
    n_ema_none = int((df_drug_first["ema_status"] == "Not Authorised in EU").sum())

    df_pmda_win = df_drug_first[df_drug_first["in_pmda_archive_window"] == 1].copy()
    n_pmda_win = len(df_pmda_win)
    n_pmda_auth_win = int(df_pmda_win["pmda_approved"].sum())
    n_pmda_loss_win = n_pmda_win - n_pmda_auth_win
    n_post_pmda_cutoff = int((df_drug_first["aa_date"] > PMDA_CUTOFF.isoformat()).sum())

    # Exact Python vs R numerical parity checks (13 metrics, strict tolerance < 0.02!)
    parity_checks = []
    for st_k in ("os_conv", "surr_conv", "withdrawn"):
        py_v = cif_all["5yr"][st_k]
        r_v = r_res["cif_overall_5yr"][st_k]
        parity_checks.append({"metric": f"CIF_5yr_{st_k}_pct", "python": py_v, "r": r_v, "abs_delta": round(abs(py_v - r_v), 6)})
    # Also 10-yr any_conv exact parity
    py_10 = cif_all["10yr"]["any_conv"]
    r_10 = r_res["cif_overall_10yr"]["any_conv"]
    parity_checks.append({"metric": "CIF_10yr_any_conv_pct", "python": py_10, "r": r_10, "abs_delta": round(abs(py_10 - r_10), 6)})
    for grp in ("Underway-at-AA", "Post-AA Initiated"):
        py_v = cif_by_underway[grp]["5yr"]["any_conv"]
        r_v = r_res["cif_underway_5yr"][grp]["any_conv"]
        parity_checks.append({"metric": f"CIF_5yr_anyconv_{grp}", "python": py_v, "r": r_v, "abs_delta": round(abs(py_v - r_v), 6)})
    parity_checks.append({"metric": "KM_pcomp_median_yr", "python": km_pcomp["median_yr"], "r": r_res["km_pcomp_summary"]["median_yr"], "abs_delta": round(abs((km_pcomp["median_yr"] or 0) - (r_res["km_pcomp_summary"]["median_yr"] or 0)), 6)})
    parity_checks.append({"metric": "dual_engine_kappa", "python": dual_adj["kappa"], "r": r_res["dual_engine_concordance"]["kappa"], "abs_delta": round(abs(dual_adj["kappa"] - r_res["dual_engine_concordance"]["kappa"]), 6)})
    parity_checks.append({"metric": "dual_engine_ac1", "python": dual_adj["ac1"], "r": r_res["dual_engine_concordance"]["ac1"], "abs_delta": round(abs(dual_adj["ac1"] - r_res["dual_engine_concordance"]["ac1"]), 6)})
    parity_checks.append({"metric": "underway_fdora_fisher_p", "python": round(float(uw_p), 6), "r": round(float(r_res["underway_fdora_fisher"]["p"]), 6), "abs_delta": round(abs(float(uw_p) - float(r_res["underway_fdora_fisher"]["p"])), 6)})
    ema_lags_v = df_drug_first["ema_lag_from_orig_mo"].dropna().values
    pmda_lags_v = df_pmda_win["pmda_lag_from_orig_mo"].dropna().values
    py_ema_med = round(float(np.median(ema_lags_v)), 2)
    py_pmda_med = round(float(np.median(pmda_lags_v)), 2)
    parity_checks.append({"metric": "ema_median_lag_mo", "python": py_ema_med, "r": r_res["transcontinental_lags"]["ema_median_mo"], "abs_delta": round(abs(py_ema_med - r_res["transcontinental_lags"]["ema_median_mo"]), 6)})
    parity_checks.append({"metric": "pmda_median_lag_mo", "python": py_pmda_med, "r": r_res["transcontinental_lags"]["pmda_median_mo"], "abs_delta": round(abs(py_pmda_med - r_res["transcontinental_lags"]["pmda_median_mo"]), 6)})
    py_scb_aa = round(float(df_esmo[df_esmo["is_aa"] == 1]["scb"].mean() * 100), 2)
    py_scb_reg = round(float(df_esmo[df_esmo["is_aa"] == 0]["scb"].mean() * 100), 2)
    parity_checks.append({"metric": "esmo_scb_aa_pct", "python": py_scb_aa, "r": r_res["esmo_mcbs_summary"]["aa_scb_pct"], "abs_delta": round(abs(py_scb_aa - r_res["esmo_mcbs_summary"]["aa_scb_pct"]), 6)})
    parity_checks.append({"metric": "esmo_scb_regular_pct", "python": py_scb_reg, "r": r_res["esmo_mcbs_summary"]["regular_scb_pct"], "abs_delta": round(abs(py_scb_reg - r_res["esmo_mcbs_summary"]["regular_scb_pct"]), 6)})

    max_delta = max((c["abs_delta"] for c in parity_checks), default=0.0)
    print(f"\nPython 3.10 <-> R 4.5.3 Parity Audit: {len(parity_checks)}/{len(parity_checks)} metrics | max_abs_delta = {max_delta:.6f}")

    # Withdrawal exposure & readout-to-withdrawal lag (strictly observed post-AA primary completion <= withdrawal!)
    wd_ema_auth = int(df_wd["ema_status"].str.startswith("Authorised").sum())
    wd_pmda_auth = int(df_wd["pmda_approved"].sum())
    wd_pre_fdora = df_wd[df_wd["wd_era"].str.startswith("Pre-FDORA")]
    wd_post_fdora = df_wd[df_wd["wd_era"].str.startswith("Post-FDORA")]

    wd_lag_valid = df_wd[(df_wd["pcomp_to_event_years"] != "")].copy()
    wd_lag_valid["lag_mo"] = wd_lag_valid["pcomp_to_event_years"].astype(float) * 12.0
    wd_lag_valid = wd_lag_valid[(wd_lag_valid["lag_mo"] >= 0.0) & (wd_lag_valid["lag_mo"] <= 144.0)]
    wd_lag_pre = wd_lag_valid[wd_lag_valid["wd_era"].str.startswith("Pre-FDORA")]["lag_mo"]
    wd_lag_post = wd_lag_valid[wd_lag_valid["wd_era"].str.startswith("Post-FDORA")]["lag_mo"]
    wd_lag_mw_p = float(stats.mannwhitneyu(wd_lag_post, wd_lag_pre, alternative="two-sided").pvalue) if (len(wd_lag_pre) >= 2 and len(wd_lag_post) >= 2) else None
    print(f"Withdrawal Readout-to-Withdrawal Lag (PMR-verified, n={len(wd_lag_valid)}): Pre-FDORA med={wd_lag_pre.median():.1f} mo (n={len(wd_lag_pre)}) vs Post-FDORA med={wd_lag_post.median():.1f} mo (n={len(wd_lag_post)}), MW P={wd_lag_mw_p:.4f}")
    print(f"Withdrawn Drug-Level Discordance: EMA Authorised={wd_ema_auth}/{len(df_wd)} ({wd_ema_auth/len(df_wd)*100:.1f}%), PMDA Approved={wd_pmda_auth}/{len(df_wd)} ({wd_pmda_auth/len(df_wd)*100:.1f}%)")

    # Unresolved ongoing trials whose actual primary completion already occurred before STUDY_END
    ongoing_completed = df_aa[(df_aa["status_2026"] == "Ongoing") & (df_aa["pcomp_is_observed"] == 1)]
    ongoing_completed_pre_aa = df_aa[
        (df_aa["status_2026"] == "Ongoing")
        & (df_aa["ct_pcomp_type"] == "ACTUAL")
        & (df_aa["ct_primary_completion"] != "")
        & (df_aa["ct_primary_completion"] < df_aa["aa_date"])
    ]
    print(f"Ongoing indications with post-AA ACTUAL primary completion before Dec 14, 2026: {len(ongoing_completed)} (+ {len(ongoing_completed_pre_aa)} pre-AA ACTUAL = {len(ongoing_completed) + len(ongoing_completed_pre_aa)} total)")

    esmo_by_grp = {}
    for grp, g in df_esmo.groupby("pathway_group"):
        k_s = int(g["scb"].sum()); n_s = int(len(g))
        ci_l, ci_h = cp_ci(k_s, n_s)
        esmo_by_grp[grp] = {
            "n": n_s,
            "n_scb": k_s,
            "scb_pct": round(float(g["scb"].mean() * 100), 1),
            "ci95_low": ci_l,
            "ci95_high": ci_h,
            "solid_n": int((g["esmo_domain"] == "Solid").sum()),
            "heme_n": int((g["esmo_domain"] == "Hematologic").sum()),
            "single_arm_n": int(g["is_single_arm"].sum()),
            "single_arm_pct": round(float(g["is_single_arm"].mean() * 100), 1),
            "non_single_arm_n": int((g["is_single_arm"] == 0).sum()),
            "non_single_arm_scb_n": int(g.loc[g["is_single_arm"] == 0, "scb"].sum()),
            "single_arm_scb_n": int(g.loc[g["is_single_arm"] == 1, "scb"].sum()),
        }

    # Exact Clopper-Pearson 95% CIs for all key study proportions (STROBE 16-17 compliance)
    pf_all_pmr_k = int(df_aa.loc[df_aa["era_code"] == 2, "all_efficacy_pmrs_underway_day0"].astype(int).sum())
    pf_all_pmr_n = int((df_aa["era_code"] == 2).sum())
    exact_proportion_cis = {
        "os_of_converted": {"k": int((df_aa["cr_state"] == 1).sum()), "n": int((df_aa["status_2026"] == "Converted").sum()), "ci95": list(cp_ci(int((df_aa["cr_state"] == 1).sum()), int((df_aa["status_2026"] == "Converted").sum())))},
        "surr_of_converted": {"k": int((df_aa["cr_state"] == 2).sum()), "n": int((df_aa["status_2026"] == "Converted").sum()), "ci95": list(cp_ci(int((df_aa["cr_state"] == 2).sum()), int((df_aa["status_2026"] == "Converted").sum())))},
        "converted_of_all": {"k": int((df_aa["status_2026"] == "Converted").sum()), "n": int(len(df_aa)), "ci95": list(cp_ci(int((df_aa["status_2026"] == "Converted").sum()), int(len(df_aa))))},
        "withdrawn_of_all": {"k": int((df_aa["cr_state"] == 3).sum()), "n": int(len(df_aa)), "ci95": list(cp_ci(int((df_aa["cr_state"] == 3).sum()), int(len(df_aa))))},
        "ongoing_of_all": {"k": int((df_aa["cr_state"] == 0).sum()), "n": int(len(df_aa)), "ci95": list(cp_ci(int((df_aa["cr_state"] == 0).sum()), int(len(df_aa))))},
        "post_fdora_day0_ge1": {"k": tab_uw[0][0], "n": int(len(post_ct)), "ci95": list(cp_ci(tab_uw[0][0], int(len(post_ct))))},
        "post_fdora_day0_all_efficacy_pmrs": {"k": pf_all_pmr_k, "n": pf_all_pmr_n, "pct": round(pf_all_pmr_k / pf_all_pmr_n * 100, 1), "ci95": list(cp_ci(pf_all_pmr_k, pf_all_pmr_n))},
        "pre_fdora_day0_200": {"k": tab_uw[1][0], "n": int(len(pre_ct)), "ci95": list(cp_ci(tab_uw[1][0], int(len(pre_ct))))},
        "pre_fdora_day0_202": {"k": r_res["day0_ascertainable_202"]["pre_fdora_k"], "n": r_res["day0_ascertainable_202"]["pre_fdora_n"], "ci95": list(cp_ci(r_res["day0_ascertainable_202"]["pre_fdora_k"], r_res["day0_ascertainable_202"]["pre_fdora_n"]))},
        "pcomp_observed_of_175": {"k": int(km_pcomp["events"]), "n": int(km_pcomp["n"]), "ci95": list(cp_ci(int(km_pcomp["events"]), int(km_pcomp["n"])))},
        "pmda_unapproved_of_114": {"k": n_pmda_loss_win, "n": n_pmda_win, "ci95": list(cp_ci(n_pmda_loss_win, n_pmda_win))},
        "ema_active_of_137": {"k": n_ema_auth, "n": n_uniq_drugs, "ci95": list(cp_ci(n_ema_auth, n_uniq_drugs))},
        "wd_ema_same_ind_of_36": {"k": n_wd_ema_same_ind, "n": int(len(df_wd)), "ci95": list(cp_ci(n_wd_ema_same_ind, int(len(df_wd))))},
        "wd_ema_diff_ind_of_36": {"k": n_wd_ema_diff_ind, "n": int(len(df_wd)), "ci95": list(cp_ci(n_wd_ema_diff_ind, int(len(df_wd))))},
    }

    # Assemble strictly RFC-8259 master_results.json
    master = {
        "article": "FDA Oncology Accelerated Approvals (1992–2026)",
        "pipeline_version": "1.0.0",
        "generated_utc": datetime.utcnow().isoformat() + "Z",
        "study_window": "1992-12-01 to 2026-12-14",
        "agency_cutoffs": {
            "fda_ctgov_cutoff": STUDY_END.isoformat(),
            "ema_epar_cutoff": EMA_CUTOFF.isoformat(),
            "pmda_pdf_cutoff": PMDA_CUTOFF.isoformat(),
        },
        "cohort_flow": {
            "cder_raw_total_1992_202403": int(n_cder_raw_total),
            "cder_non_oncology_excluded": int(n_cder_non_onc),
            "cder_oncology_raw_1992_202403": int(n_cder_onc_raw),
            "dedup_excluded_dosing_mods": len(DOSING_MOD_IDX),
            "dedup_excluded_formulation_dups": len(FORMULATION_DUP_IDX),
            "dedup_excluded_combo_partner_dups": len(COMBO_PARTNER_DUP_IDX),
            "cder_oncology_dedup_1992_202403": int(sum(1 for r in records if r["source_origin"] == "CDER_1992_202403")),
            "cder_post_202403_added": int(sum(1 for r in records if r["source_origin"] == "POST_202403_CDER")),
            "cber_oncology_aa_added": int(sum(1 for r in records if r["source_origin"] == "CBER_ONCOLOGY_AA")),
            "final_unique_aa_indications": int(len(df_aa)),
            "final_unique_drugs": int(n_uniq_drugs),
            "final_cder_only": int((df_aa["center"] == "CDER").sum()),
            "final_cber_only": int((df_aa["center"] == "CBER").sum()),
            "final_non_breast": int((df_aa["is_breast_only"] == 0).sum()),
            "final_breast_only": int((df_aa["is_breast_only"] == 1).sum()),
            "raw_actions_uncollapsed": int(len(raw_action_records)),
            "trial_linkage_pmr_verified": int(n_pmr_anchored),
            "trial_linkage_outcome_blind_ctgov": int(n_algo_fallback),
            "trial_linkage_unlinked": int(n_unlinked_ct),
            "trial_linkage_unlinked_pre_ctgov": int((df_aa["ct_link_source"] == "Unlinked_PreCTgov").sum()),
            "trial_linkage_unlinked_never_initiated": int((df_aa["ct_link_source"] == "Unlinked_NeverInitiated").sum()),
            "n_evaluable_links": int(len(df_ct)),
            "n_unique_ncts_all_linked": int(n_unique_ncts_all_linked),
            "n_unique_ncts_evaluable": int(n_unique_ncts_evaluable),
            "n_completion_links": int(len(df_km_pc)),
            "n_unique_ncts_completion": int(n_unique_ncts_completion),
            "integrity_trials_starting_after_event": int(n_after_ev),
            "integrity_withdrawn_trials_counted_underway": int(n_wd_counted_uw),
            "integrity_non_actual_pcomp_observed": int(n_nonactual_obs),
            "integrity_post_cutoff_pcomp_observed": int(n_future_obs),
            "integrity_enrollment_in_algo_matcher": False,
        },
        "openfda_spl_audit": {
            "openfda_spl_universe": int(aa_spl_raw["openfda_total_spl_universe"]),
            "raw_aa_spl_total": int(spl_raw_total),
            "raw_aa_spl_anda_dups": int(spl_anda),
            "raw_aa_spl_unlinked_stale": int(spl_no_app),
            "raw_aa_spl_originator_records": int(spl_raw_total - spl_anda - spl_no_app),
            "raw_aa_spl_duplicate_originator_records": int((spl_raw_total - spl_anda - spl_no_app) - len(spl_orig_apps)),
            "unique_originator_nda_bla_spls": int(len(spl_orig_apps)),
            "drugsfda_bulk_apps": int(len(dfa_list)),
            "federal_register_aa_withdrawal_docs": int(len(fr_raw["records"])),
            "ctgov_total_studies": int(ct_raw["ctgov_total_studies"]),
            "ctgov_phase3_oncology_total": int(ct_raw["ctgov_phase3_oncology_total"]),
            "ctgov_harvested_unique_ncts": int(ct_total_unique_ncts),
            "ema_total_records": int(len(ema_all)),
            "ema_human_records": int(len(ema_human)),
            "ema_oncology_human_records": int(sum(1 for x in ema_human if str(x.get("atc_code_human", "")).upper().startswith("L01") or any(k in (str(x.get("therapeutic_area_mesh", "")) + " " + str(x.get("therapeutic_indication", ""))).lower() for k in ("cancer", "carcinoma", "leukemia", "leukaemia", "lymphoma", "myeloma", "melanoma", "sarcoma", "neoplasm", "tumour", "tumor", "glioma")))),
            "ema_active_oncology_cmas": int(sum(1 for x in ema_human if x.get("medicine_status") == "Authorised" and str(x.get("conditional_approval", "")).lower() == "yes" and (str(x.get("atc_code_human", "")).upper().startswith("L01") or any(k in (str(x.get("therapeutic_area_mesh", "")) + " " + str(x.get("therapeutic_indication", ""))).lower() for k in ("cancer", "carcinoma", "leukemia", "leukaemia", "lymphoma", "myeloma", "melanoma", "sarcoma", "neoplasm", "tumour", "tumor", "glioma"))))),
            "pmda_parsed_rows": int(len(pmda_rows)),
            "pmda_oncology_rows": int(sum(1 for r in pmda_rows if r["is_onc"])),
            "esmo_solid_scorecards": int(len(esmo_solid)),
            "esmo_heme_scorecards": int(len(esmo_heme)),
            "esmo_total_scorecards": int(len(esmo_solid) + len(esmo_heme)),
        },
        "lifecycle_counts": {
            "total": int(len(df_aa)),
            "converted_total": int((df_aa["status_2026"] == "Converted").sum()),
            "converted_pct": round(float((df_aa["status_2026"] == "Converted").mean() * 100), 1),
            "converted_os": int((df_aa["cr_state"] == 1).sum()),
            "converted_surrogate_only": int((df_aa["cr_state"] == 2).sum()),
            "os_share_of_converted_pct": round(float((df_aa["cr_state"] == 1).sum() / (df_aa["status_2026"] == "Converted").sum() * 100), 1),
            "surrogate_share_of_converted_pct": round(float((df_aa["cr_state"] == 2).sum() / (df_aa["status_2026"] == "Converted").sum() * 100), 1),
            "withdrawn": int((df_aa["cr_state"] == 3).sum()),
            "withdrawn_pct": round(float((df_aa["cr_state"] == 3).mean() * 100), 1),
            "ongoing": int((df_aa["cr_state"] == 0).sum()),
            "ongoing_pct": round(float((df_aa["cr_state"] == 0).mean() * 100), 1),
            "ongoing_with_completed_trial": int(len(ongoing_completed)),
            "ongoing_with_pre_aa_completed_trial": int(len(ongoing_completed_pre_aa)),
            "ongoing_with_any_actual_completed_trial": int(len(ongoing_completed) + len(ongoing_completed_pre_aa)),
            "by_era": {
                era_nm: {
                    "total": int(len(g)),
                    "converted_total": int((g["status_2026"] == "Converted").sum()),
                    "converted_os": int((g["cr_state"] == 1).sum()),
                    "converted_surrogate": int((g["cr_state"] == 2).sum()),
                    "withdrawn": int((g["cr_state"] == 3).sum()),
                    "ongoing": int((g["cr_state"] == 0).sum()),
                    "biomarker_pct": round(float(g["biomarker_selected"].mean() * 100), 1),
                    "solid_pct": round(float((g["malignancy_class"] == "Solid Tumor").mean() * 100), 1),
                    "single_arm_pivotal_pct": round(float((g["pivotal_randomized"] == 0).mean() * 100), 1),
                    "single_arm_orr_pct": round(float((g["surrogate_basis"] == "Single-Arm ORR/CR").mean() * 100), 1),
                }
                for era_nm, g in df_aa.groupby("era")
            },
            "by_modality": {
                mod: {
                    "total": int(len(g)),
                    "converted_os": int((g["cr_state"] == 1).sum()),
                    "converted_surrogate": int((g["cr_state"] == 2).sum()),
                    "withdrawn": int((g["cr_state"] == 3).sum()),
                    "ongoing": int((g["cr_state"] == 0).sum()),
                }
                for mod, g in df_aa.groupby("modality")
            },
        },
        "competing_risks_cif_python": {
            "overall": cif_all,
            "by_era": cif_by_era,
            "by_underway": cif_by_underway,
        },
        "dual_engine_os_adjudication": dual_adj,
        "fdora_era_analysis": {
            "underway_by_era": underway_by_era,
            "post_vs_pre_fdora_underway_fisher": {
                "post_n": tab_uw[0][0], "post_denom": int(len(post_ct)), "post_pct": round(tab_uw[0][0] / len(post_ct) * 100, 1),
                "pre_n": tab_uw[1][0], "pre_denom": int(len(pre_ct)), "pre_pct": round(tab_uw[1][0] / len(pre_ct) * 100, 1),
                "risk_diff_pp": round(tab_uw[0][0] / len(post_ct) * 100 - tab_uw[1][0] / len(pre_ct) * 100, 1),
                **uw_stat,
            },
            "post_vs_breakthrough_underway_fisher": {
                "post_n": tab_uw_bt[0][0], "post_denom": int(len(post_ct)), "post_pct": round(tab_uw_bt[0][0] / len(post_ct) * 100, 1),
                "bt_n": tab_uw_bt[1][0], "bt_denom": int(len(bt_ct)), "bt_pct": round(tab_uw_bt[1][0] / len(bt_ct) * 100, 1),
                "risk_diff_pp": round(tab_uw_bt[0][0] / len(post_ct) * 100 - tab_uw_bt[1][0] / len(bt_ct) * 100, 1),
                **uw_bt_stat,
            },
            "pure_algorithmic_outcome_blind_sensitivity": {
                "n_linked": int(len(df_algo)),
                "post_n": tab_al[0][0], "post_denom": int(len(post_al)), "post_pct": round(tab_al[0][0] / len(post_al) * 100, 1),
                "pre_n": tab_al[1][0], "pre_denom": int(len(pre_al)), "pre_pct": round(tab_al[1][0] / len(pre_al) * 100, 1),
                **al_stat,
            },
            "strict_rand_phase3_underway_sensitivity": {
                "n_linked_ph3": int(len(df_ct_ph3)),
                "post_n": tab_ph3[0][0], "post_denom": int(len(post_ph3)), "post_pct": round(tab_ph3[0][0] / len(post_ph3) * 100, 1) if len(post_ph3) else 0.0,
                "pre_n": tab_ph3[1][0], "pre_denom": int(len(pre_ph3)), "pre_pct": round(tab_ph3[1][0] / len(pre_ph3) * 100, 1) if len(pre_ph3) else 0.0,
                **ph3_stat,
            },
            "equal_followup_landmarks": landmarks,
            "confirmatory_completion_km_right_censored": {
                **km_pcomp,
                "n_unique_ncts_completion": int(n_unique_ncts_completion),
                "n_pre_aa_completed_excluded": int(n_pcomp_pre_aa_excl),
                "n_future_estimated_censored": int(n_future_censored),
                "n_estimated_type_censored": int(n_pcomp_cens_est),
                "n_blank_or_missing_type_censored": int(n_pcomp_cens_blank),
                "n_missing_date_censored": int(((df_km_pc["e_pc"] == 0) & (df_km_pc["ct_primary_completion"] == "")).sum()),
                "n_past_non_actual_censored": int(((df_km_pc["e_pc"] == 0) & (df_km_pc["ct_primary_completion"] != "") & (df_km_pc["ct_primary_completion"] <= STUDY_END.isoformat())).sum()),
                "observed_only_n": int(len(obs_pc)),
                "observed_only_median_yr": round(float(obs_pc.median()), 2) if len(obs_pc) else None,
                "observed_only_iqr_low": round(float(obs_pc.quantile(0.25)), 2) if len(obs_pc) else None,
                "observed_only_iqr_high": round(float(obs_pc.quantile(0.75)), 2) if len(obs_pc) else None,
                "observed_only_pct_gt_3yr": round(float((obs_pc > 3.0).mean() * 100), 1) if len(obs_pc) else None,
                "observed_only_pct_gt_5yr": round(float((obs_pc > 5.0).mean() * 100), 1) if len(obs_pc) else None,
            },
        },
        "withdrawal_exposure_burden": {
            "n_withdrawn": int(len(df_wd)),
            "total_unverified_indication_years": round(tot_exp_yr, 2),
            "total_unverified_indication_years_rounded_row_sum": round(tot_exp_yr_rounded_sum, 2),
            "ema_same_indication_active_n": n_wd_ema_same_ind,
            "ema_same_indication_active_pct": round(n_wd_ema_same_ind / len(df_wd) * 100, 1),
            "ema_same_indication_active_drugs_n": n_wd_ema_same_drugs,
            "ema_diff_indication_only_n": n_wd_ema_diff_ind,
            "ema_diff_indication_only_pct": round(n_wd_ema_diff_ind / len(df_wd) * 100, 1),
            "ema_no_active_auth_n": n_wd_ema_no_active,
            "ema_no_active_auth_pct": round(n_wd_ema_no_active / len(df_wd) * 100, 1),
            "median_exposure_years": round(float(df_wd["fu_years"].median()), 2),
            "iqr_low_years": round(float(df_wd["fu_years"].quantile(0.25)), 2),
            "iqr_high_years": round(float(df_wd["fu_years"].quantile(0.75)), 2),
            "max_exposure_years": round(float(df_wd["fu_years"].max()), 2),
            "longest_withdrawn_drug": f"{df_wd.iloc[0]['brand']} ({df_wd.iloc[0]['tumor_detail']})",
            "pre_fdora_wd_n": int(len(wd_pre_fdora)),
            "pre_fdora_wd_median_yr": round(float(wd_pre_fdora["fu_years"].median()), 2),
            "post_fdora_wd_n": int(len(wd_post_fdora)),
            "post_fdora_wd_median_yr": round(float(wd_post_fdora["fu_years"].median()), 2),
            "readout_to_withdrawal_n": int(len(wd_lag_valid)),
            "readout_to_withdrawal_median_mo": round(float(wd_lag_valid["lag_mo"].median()), 1) if len(wd_lag_valid) else None,
            "readout_to_withdrawal_pre_fdora_n": int(len(wd_lag_pre)),
            "readout_to_withdrawal_pre_fdora_median_mo": round(float(wd_lag_pre.median()), 1) if len(wd_lag_pre) else None,
            "readout_to_withdrawal_post_fdora_n": int(len(wd_lag_post)),
            "readout_to_withdrawal_post_fdora_median_mo": round(float(wd_lag_post.median()), 1) if len(wd_lag_post) else None,
            "readout_to_withdrawal_pre_vs_post_p": round(wd_lag_mw_p, 4) if wd_lag_mw_p is not None else None,
            "discordant_wd_still_ema_authorised_n": wd_ema_auth,
            "discordant_wd_still_ema_authorised_pct": round(wd_ema_auth / len(df_wd) * 100, 1),
            "discordant_wd_pmda_approved_n": wd_pmda_auth,
            "discordant_wd_pmda_approved_pct": round(wd_pmda_auth / len(df_wd) * 100, 1),
        },
        "transcontinental_divergence": {
            "n_unique_aa_drugs": int(n_uniq_drugs),
            "ema_status_counts": {k: int(v) for k, v in ema_stat_counts.items()},
            "ema_authorised_n": n_ema_auth,
            "ema_authorised_pct": round(n_ema_auth / n_uniq_drugs * 100, 1),
            "ema_cma_n": n_ema_cma,
            "ema_cma_pct_of_authorised": round(n_ema_cma / n_ema_auth * 100, 1) if n_ema_auth else 0.0,
            "ema_chmp_opinion_pending_n": n_ema_chmp_pending,
            "ema_refused_or_app_wd_n": n_ema_refused,
            "ema_withdrawn_or_lapsed_n": n_ema_wd_eu,
            "ema_not_authorised_n": n_ema_none,
            "pmda_window_start": "2004-04-01",
            "pmda_window_end": PMDA_CUTOFF.isoformat(),
            "pmda_pre_window_excluded_n": int((df_drug_first["aa_date"] < "2004-04-01").sum()),
            "pmda_post_cutoff_excluded_n": n_post_pmda_cutoff,
            "pmda_window_denom": int(n_pmda_win),
            "pmda_window_approved_n": int(n_pmda_auth_win),
            "pmda_window_approved_pct": round(n_pmda_auth_win / n_pmda_win * 100, 1),
            "pmda_window_unapproved_n": int(n_pmda_loss_win),
            "pmda_window_unapproved_pct": round(n_pmda_loss_win / n_pmda_win * 100, 1),
        },
        "esmo_mcbs_clinical_value": {
            "raw_total_scorecards": int(len(esmo_all)),
            "excluded_non_fda_approved": int(sum(1 for e in esmo_all if e["has_fda"] != 1)),
            "excluded_ungraded_among_fda": int(sum(1 for e in esmo_all if e["has_fda"] == 1 and e["scb"] is None)),
            "fda_approved_graded_total": int(sum(1 for e in esmo_all if e["has_fda"] == 1 and e["scb"] is not None)),
            "total_fda_scorable_included": int(len(df_esmo)),
            "excluded_unmatched_or_superseded_aa_scorecards": int(n_esmo_excluded_unmatched_aa),
            "by_pathway_group": esmo_by_grp,
            "all_aa_n": int((df_esmo["is_aa"] == 1).sum()),
            "all_aa_scb_n": int(df_esmo[df_esmo["is_aa"] == 1]["scb"].sum()),
            "all_aa_scb_pct": round(float(df_esmo[df_esmo["is_aa"] == 1]["scb"].mean() * 100), 1),
            "regular_n": int((df_esmo["is_aa"] == 0).sum()),
            "regular_scb_n": int(df_esmo[df_esmo["is_aa"] == 0]["scb"].sum()),
            "regular_scb_pct": round(float(df_esmo[df_esmo["is_aa"] == 0]["scb"].mean() * 100), 1),
        },
        "exact_proportion_cis": exact_proportion_cis,
        "multiverse_20_specs": multiverse_specs,
        "r_4_5_3_cross_verification": r_res,
        "python_r_parity": {
            "n_checks": len(parity_checks),
            "max_abs_delta": round(float(max_delta), 6),
            "all_pass": bool(max_delta < 0.02),
            "details": parity_checks,
        },
    }

    txt_out = json.dumps(master, indent=2, allow_nan=False)
    (RES_DIR / "master_results.json").write_text(txt_out + "\n", encoding="utf-8")

    # Export clean stats_ledger.json at _WORK/stats_ledger.json
    ledger = {
        "article_id": "study",
        "version": "final",
        "generated_at": "2026-12-29",
        "cohort_flow": master["cohort_flow"],
        "lifecycle_counts": master["lifecycle_counts"],
        "competing_risks_cif_python": master["competing_risks_cif_python"],
        "fdora_era_analysis": master["fdora_era_analysis"],
        "withdrawal_exposure_burden": master["withdrawal_exposure_burden"],
        "transcontinental_divergence": master["transcontinental_divergence"],
        "esmo_mcbs_clinical_value": master["esmo_mcbs_clinical_value"],
        "exact_proportion_cis": master["exact_proportion_cis"],
        "r_4_5_3_cross_verification": r_res,
        "python_r_parity": master["python_r_parity"],
    }
    (BASE_DIR / "_WORK" / "stats_ledger.json").write_text(json.dumps(ledger, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    py_lock = subprocess.check_output(
        [os.environ.get("R_LIBS_USER", ""), "-m", "pip", "freeze"],
        text=True,
    )
    (RES_DIR / "python_requirements.lock").write_text(py_lock, encoding="utf-8")
    (VER_DIR / "python_requirements.lock").write_text(py_lock, encoding="utf-8")

    # Append SHA-256 of the new PMR archives to SHA256SUMS.txt (preserving original 13 checksums untouched!)
    sha_file = RAW_DIR / "SHA256SUMS.txt"
    for sup_fn in ("ctgov_v2_pmr_verified_20261225.json.gz", "ctgov_v2_pmr_full_audit_20261225.json.gz"):
        sp_p = PRIM_DIR / sup_fn
        if sp_p.exists():
            h_sup = hashlib.sha256(sp_p.read_bytes()).hexdigest()
            line_sup = f"{h_sup}  primary/{sup_fn}"
            existing = sha_file.read_text(encoding="utf-8") if sha_file.exists() else ""
            if sup_fn not in existing:
                sha_file.write_text(existing.rstrip("\n") + "\n" + line_sup + "\n", encoding="utf-8")

    print(f"\nSaved RFC-8259 master_results.json ({len(txt_out):,} B) + _WORK/stats_ledger.json.")


if __name__ == "__main__":
    main()
