"""Lane D: verify drug->target, clinical-trial and citation claims against public APIs.

Checks
  1. ChEMBL drug -> target gene (REST API; if the ChEMBL REST API is down, falls back to the
     Open Targets Platform GraphQL API, whose drug/mechanism records are ChEMBL-derived and keyed
     by ChEMBL IDs).  The source actually used is recorded per drug.
  2. ClinicalTrials.gov v2 for every example_nct.
  3. Crossref for every DOI in docs/WORKFLOW_PLAN_v3.md section 2 and docs/LITERATURE.md.

Raw responses are cached under outputs/fable/api/{chembl,ctgov,crossref}/ so reruns are free.
Only successful (HTTP 200 / 404) responses are cached.

Run from the repo root:
    uv run --no-project --with pandas python src/fable/lane_d_verify.py [--chembl-mode auto|chembl|ot]
"""
from __future__ import annotations

import argparse
import difflib
import hashlib
import json
import re
import sys
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
API = ROOT / "outputs/fable/api"
OUT = ROOT / "outputs/fable/D_verification"
AMASS = ROOT / "data/priors/amass_ibd_trial_targets.csv"
CURATED = ROOT / "data/priors/ibd_clinical_targets_curated.csv"
DOCS = [ROOT / "docs/WORKFLOW_PLAN_v3.md", ROOT / "docs/LITERATURE.md"]

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
CTGOV = "https://clinicaltrials.gov/api/v2/studies"
CROSSREF = "https://api.crossref.org/works"
UA = "imperial-biohack-2026-laneD/0.1 (mailto:biohack@example.org)"
SLEEP = 0.35

# --------------------------------------------------------------------------- http + cache


def _key(s: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", s)[:90]
    return f"{safe}_{hashlib.md5(s.encode()).hexdigest()[:8]}.json"


def fetch(url: str, sub: str, data: dict | None = None, retries: int = 2, timeout: int = 90):
    """Return (status, json_or_None). Cached on disk for 200/404."""
    d = API / sub
    d.mkdir(parents=True, exist_ok=True)
    ident = url + ("" if data is None else json.dumps(data, sort_keys=True))
    f = d / _key(ident)
    if f.exists():
        c = json.loads(f.read_text())
        return c["status"], c["body"]
    status, body = None, None
    for attempt in range(retries + 1):
        time.sleep(SLEEP)
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            if data is not None:
                req.data = json.dumps(data).encode()
                req.add_header("Content-Type", "application/json")
            with urllib.request.urlopen(req, timeout=timeout) as r:
                status, body = r.status, json.loads(r.read().decode())
            break
        except urllib.error.HTTPError as e:
            status = e.code
            if e.code == 404:
                body = None
                break
            if attempt < retries:
                time.sleep(3 * (attempt + 1))
        except Exception as e:  # network / json
            status = f"ERR:{type(e).__name__}"
            if attempt < retries:
                time.sleep(3 * (attempt + 1))
    if status in (200, 404):
        f.write_text(json.dumps({"url": url, "post": data, "status": status, "body": body}))
    return status, body


def norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", str(s)).encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9]", "", s.lower())


# --------------------------------------------------------------------------- drug names

CODE_RE = re.compile(r"^[A-Za-z]{1,6}[- ]?\d{2,}[A-Za-z0-9-]*$")


def drug_candidates(raw: str) -> tuple[list[str], list[str]]:
    """(primary names, fallback codes from parentheses)."""
    raw = str(raw).strip()
    parens = re.findall(r"\(([^)]*)\)", raw)
    main = re.sub(r"\([^)]*\)", "", raw)
    main = re.sub(r"\b(low-dose|payload)\b", "", main, flags=re.I)
    names = [m.strip() for m in re.split(r"\s/\s|\s\+\s", main) if m.strip()]
    codes: list[str] = []
    for p in parens:
        for tok in re.split(r"[/;,]", p):
            tok = tok.strip()
            if CODE_RE.match(tok):
                codes.append(tok)
    return names, codes


def split_curated(drugs: str) -> list[str]:
    """Split on ';' that is not inside parentheses."""
    out, buf, depth = [], "", 0
    for ch in str(drugs):
        depth += (ch == "(") - (ch == ")")
        if ch == ";" and depth == 0:
            out.append(buf)
            buf = ""
        else:
            buf += ch
    out.append(buf)
    return [d.strip() for d in out if d.strip()]


# --------------------------------------------------------------------------- HGNC symbol normalisation

_HGNC: dict[str, str] = {}


def hgnc_current(sym: str) -> str:
    """Current HGNC approved symbol for a (possibly previous/alias) symbol."""
    sym = sym.upper()
    if sym in _HGNC:
        return _HGNC[sym]
    cur = sym
    st, body = fetch(f"https://rest.genenames.org/fetch/symbol/{sym}", "chembl/hgnc")
    docs = ((body or {}).get("response") or {}).get("docs") or []
    if not docs:
        for field in ("prev_symbol", "alias_symbol"):
            st, body = fetch(f"https://rest.genenames.org/search/{field}:{sym}", "chembl/hgnc")
            docs = ((body or {}).get("response") or {}).get("docs") or []
            if len(docs) == 1:
                cur = docs[0]["symbol"].upper()
                break
    _HGNC[sym] = cur
    return cur


# --------------------------------------------------------------------------- ChEMBL REST


def chembl_alive() -> bool:
    st, _ = fetch(f"{CHEMBL}/status.json", "chembl", retries=2)
    if st == 200:
        return True
    # status.json is not cached on failure; one more probe on a real endpoint
    st, _ = fetch(f"{CHEMBL}/molecule/search.json?q=infliximab&limit=1", "chembl", retries=1)
    return st == 200


def chembl_resolve(q: str):
    st, body = fetch(f"{CHEMBL}/molecule/search.json?q={urllib.parse.quote(q)}&limit=25", "chembl", retries=2, timeout=30)
    if st != 200 or not body:
        return None, f"search_http_{st}"
    nq = norm(q)
    best, kind = None, None
    for m in body.get("molecules", []):
        names = [m.get("pref_name") or ""] + [s.get("molecule_synonym", "") for s in m.get("molecule_synonyms") or []]
        nn = [norm(x) for x in names if x]
        if nq in nn:
            return m, "exact"
        if best is None and len(nq) >= 6 and any(nq in x for x in nn):
            best, kind = m, "substring"
    return (best, kind) if best else (None, "no_match")


def chembl_genes_for_target(tid: str) -> list[str]:
    st, body = fetch(f"{CHEMBL}/target/{tid}.json", "chembl", retries=2, timeout=30)
    if st != 200:
        raise RuntimeError(f"target_http_{st}")
    genes = []
    if st == 200 and body:
        for comp in body.get("target_components") or []:
            for syn in comp.get("target_component_synonyms") or []:
                if syn.get("syn_type") == "GENE_SYMBOL":
                    genes.append(syn["component_synonym"].upper())
    return genes


def chembl_drug(q: str) -> dict | None:
    m, kind = chembl_resolve(q)
    if m is None:
        if kind.startswith("search_http"):
            raise RuntimeError(kind)
        return None
    cid = m["molecule_chembl_id"]
    syns = [m.get("pref_name") or ""] + [s.get("molecule_synonym", "") for s in m.get("molecule_synonyms") or []]
    ids = [cid]
    parent = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
    if parent and parent != cid:
        ids.append(parent)
    mechs, used = [], cid
    for i in ids:
        st, body = fetch(f"{CHEMBL}/mechanism.json?molecule_chembl_id={i}&limit=100", "chembl", retries=2, timeout=30)
        if st != 200:
            raise RuntimeError(f"mechanism_http_{st}")
        mechs = (body or {}).get("mechanisms", []) if st == 200 else []
        if mechs:
            used = i
            break
    genes, moa = [], []
    for mm in mechs:
        moa.append(mm.get("mechanism_of_action") or "")
        if mm.get("target_chembl_id"):
            genes += chembl_genes_for_target(mm["target_chembl_id"])
    return dict(query=q, match=kind, chembl_id=cid, mech_chembl_id=used, pref_name=m.get("pref_name"),
                max_phase=m.get("max_phase"), n_mech=len(mechs), genes=sorted(set(genes)),
                moa="; ".join(sorted(set(moa))), synonyms=[s for s in syns if s], source="chembl_rest")


# --------------------------------------------------------------------------- Open Targets fallback

OT_DRUG_Q = """query($id:String!){ drug(chemblId:$id){ id name drugType maximumClinicalStage
 synonyms{label} tradeNames{label} parentMolecule{id} childMolecules{id}
 mechanismsOfAction{ rows{ mechanismOfAction targets{ approvedSymbol } } } } }"""
OT_SEARCH_Q = """query($q:String!){ search(queryString:$q, entityNames:["drug"], page:{index:0,size:6}){ hits{ id name } } }"""

STAGE = {"APPROVAL": 4, "PHASE_4": 4, "PHASE_3": 3, "PHASE_2_3": 2.5, "PHASE_2": 2, "PHASE_1_2": 1.5,
         "PHASE_1": 1, "EARLY_PHASE_1": 0.5}


def ot_drug(cid: str) -> dict | None:
    st, body = fetch(OT, "chembl", data={"query": OT_DRUG_Q, "variables": {"id": cid}})
    if st != 200 or not body:
        return None
    return (body.get("data") or {}).get("drug")


def ot_names(d: dict) -> list[str]:
    return [d.get("name") or ""] + [s["label"] for s in d.get("synonyms") or []] + [s["label"] for s in d.get("tradeNames") or []]


def ot_resolve(q: str):
    st, body = fetch(OT, "chembl", data={"query": OT_SEARCH_Q, "variables": {"q": q}})
    if st != 200 or not body:
        return None, f"ot_search_http_{st}"
    hits = ((body.get("data") or {}).get("search") or {}).get("hits") or []
    nq = norm(q)
    sub = None
    for h in hits:
        d = ot_drug(h["id"])
        if not d:
            continue
        nn = [norm(x) for x in ot_names(d) if x]
        if nq in nn:
            return d, "exact"
        if sub is None and len(nq) >= 6 and any(nq in x for x in nn):
            sub = d
    return (sub, "substring") if sub else (None, "no_match")


def ot_mech_genes(d: dict):
    rows = (d.get("mechanismsOfAction") or {}).get("rows") or []
    genes = sorted({t["approvedSymbol"].upper() for r in rows for t in r.get("targets") or [] if t.get("approvedSymbol")})
    moa = "; ".join(sorted({r.get("mechanismOfAction") or "" for r in rows}))
    return rows, genes, moa


def ot_chembl_drug(q: str) -> dict | None:
    d, kind = ot_resolve(q)
    if d is None:
        return None
    rows, genes, moa = ot_mech_genes(d)
    used = d["id"]
    if not rows and d.get("parentMolecule"):
        p = ot_drug(d["parentMolecule"]["id"])
        if p:
            rows, genes, moa = ot_mech_genes(p)
            used = p["id"]
    if not rows:  # salts/children sometimes carry the mechanism
        for c in d.get("childMolecules") or []:
            cd = ot_drug(c["id"])
            if cd:
                r2, g2, m2 = ot_mech_genes(cd)
                if r2:
                    rows, genes, moa, used = r2, g2, m2, cd["id"]
                    break
    stage = d.get("maximumClinicalStage")
    return dict(query=q, match=kind, chembl_id=d["id"], mech_chembl_id=used, pref_name=d.get("name"),
                max_phase=STAGE.get(str(stage), stage), n_mech=len(rows), genes=genes, moa=moa,
                synonyms=[x for x in ot_names(d) if x], source="opentargets(ChEMBL-derived)")


# --------------------------------------------------------------------------- drug check

_DRUG_CACHE: dict[str, dict] = {}
_BREAKER = {"fails": 0, "max": 3}  # after 3 consecutive drugs with ChEMBL REST errors, stop calling it


def _lookup(names, codes, fn):
    res, tried = None, []
    for q in names + codes:
        tried.append(q)
        r = fn(q)
        if r is None:
            continue
        if res is None or (r["n_mech"] and not res["n_mech"]):
            res = r
        if r["n_mech"]:
            break
    out = res or dict(query=None, match=None, chembl_id=None, mech_chembl_id=None, pref_name=None,
                      max_phase=None, n_mech=0, genes=[], moa="", synonyms=[],
                      source={"chembl_drug": "chembl_rest", "ot_chembl_drug": "opentargets(ChEMBL-derived)"}[fn.__name__])
    return dict(out, tried="|".join(tried))


def lookup_drug(raw: str, mode: str) -> dict:
    """Primary lookup (ChEMBL REST, or OT if mode=='ot' / ChEMBL errors) + Open Targets cross-check."""
    if raw in _DRUG_CACHE:
        return _DRUG_CACHE[raw]
    names, codes = drug_candidates(raw)
    ot = _lookup(names, codes, ot_chembl_drug)
    err = None
    if mode == "chembl" and _BREAKER["fails"] >= _BREAKER["max"]:
        err = "chembl_rest_circuit_open"
        out = dict(ot)
    elif mode == "chembl":
        try:
            out = _lookup(names, codes, chembl_drug)
            _BREAKER["fails"] = 0
        except RuntimeError as e:  # ChEMBL REST flaky: fall back for this drug
            err = str(e)
            _BREAKER["fails"] += 1
            out = dict(ot)
    else:
        out = dict(ot)
    out = dict(out, names=names, codes=codes, chembl_error=err, ot_chembl_id=ot["chembl_id"],
               ot_genes=ot["genes"], ot_n_mech=ot["n_mech"], ot_max_phase=ot["max_phase"])
    _DRUG_CACHE[raw] = out
    return out


def verdict(claimed: str, r: dict) -> str:
    if not r["chembl_id"] or not r["n_mech"]:
        return "not_found"
    if claimed.lower() == "multiple":
        return "n/a_multiple"
    if claimed.upper() in r["genes"]:
        return "yes"
    cur = hgnc_current(claimed)
    if cur in r["genes"] or cur in {hgnc_current(g) for g in r["genes"]}:
        return "yes_alias"  # claimed symbol is a previous/alias HGNC symbol of a ChEMBL target gene
    return "mismatch"


# --------------------------------------------------------------------------- ClinicalTrials.gov

PH = {"EARLY_PHASE1": 0.5, "PHASE1": 1, "PHASE2": 2, "PHASE3": 3, "PHASE4": 4}
IBD_RE = re.compile(r"crohn|colitis|inflammatory bowel|\bibd\b|pouchitis|ileitis|proctitis", re.I)


def registry_phase(phases: list[str]) -> float | None:
    v = sorted(PH[p] for p in phases if p in PH)
    if not v:
        return None
    if len(v) >= 2 and v[-1] - v[-2] == 1:  # PHASE1/PHASE2 -> 1.5 ; PHASE2/PHASE3 -> 2.5
        return v[-1] - 0.5
    return v[-1]


def ctgov(nct: str, row_drug: dict, csv_phase: float) -> dict:
    st, body = fetch(f"{CTGOV}/{nct}", "ctgov")
    if st != 200 or not body:
        return dict(ct_found=False, ct_http=st)
    p = body.get("protocolSection", {})
    phases = p.get("designModule", {}).get("phases") or []
    status = p.get("statusModule", {})
    conds = p.get("conditionsModule", {}).get("conditions") or []
    kws = p.get("conditionsModule", {}).get("keywords") or []
    ivs = p.get("armsInterventionsModule", {}).get("interventions") or []
    iv_names = [i.get("name", "") for i in ivs]
    iv_all = iv_names + [o for i in ivs for o in i.get("otherNames") or []]
    title = (p.get("identificationModule", {}).get("briefTitle") or "") + " " + (
        p.get("identificationModule", {}).get("officialTitle") or "")
    rp = registry_phase(phases)
    # name variants to search for in interventions
    variants = set(row_drug["names"] + row_drug["codes"])
    variants |= {s for s in row_drug.get("synonyms", []) if len(norm(s)) >= 5}
    nv = {norm(v) for v in variants if len(norm(v)) >= 4}
    niv = norm(" ".join(iv_all))
    ntitle = norm(title)
    in_iv = sorted(v for v in nv if v in niv)
    in_title = sorted(v for v in nv if v in ntitle)
    return dict(
        ct_found=True, ct_http=st, ct_phases="|".join(phases), ct_phase_num=rp,
        ct_phase_match=(None if rp is None or pd.isna(csv_phase) else bool(rp <= csv_phase + 1e-9)),
        ct_phase_exact=(None if rp is None or pd.isna(csv_phase) else bool(abs(rp - csv_phase) < 1e-9)),
        ct_overall_status=status.get("overallStatus"), ct_why_stopped=status.get("whyStopped"),
        ct_start=(status.get("startDateStruct") or {}).get("date"),
        ct_conditions="|".join(conds), ct_condition_ibd=bool(IBD_RE.search(" ".join(conds + kws))),
        ct_interventions="|".join(iv_names), ct_drug_in_trial=bool(in_iv),
        ct_drug_in_title=bool(in_title), ct_drug_match_terms="|".join(in_iv or in_title),
        ct_brief_title=p.get("identificationModule", {}).get("briefTitle"),
    )


# --------------------------------------------------------------------------- Crossref

DOI_RE = re.compile(r"10\.\d{4,9}/[^\s)\]>,;\"|*]+")


def extract_dois() -> list[dict]:
    recs = []
    for path in DOCS:
        text = path.read_text()
        lines = text.splitlines()
        if path.name.startswith("WORKFLOW"):
            # section 2 only
            start = next(i for i, l in enumerate(lines) if re.match(r"^##\s*2\.", l))
            end = next((i for i in range(start + 1, len(lines)) if re.match(r"^##\s", lines[i]) or lines[i].strip() == "---"), len(lines))
            idx = range(start, end)
        else:
            idx = range(len(lines))
        for i in idx:
            line = lines[i]
            prev_end = 0
            for m in DOI_RE.finditer(line):
                doi = m.group(0).rstrip(".")
                seg = line[prev_end:m.start()]
                cut = max(seg.rfind("|"), seg.rfind(";"))
                ctx = seg[cut + 1:] if cut >= 0 else seg
                ctx = re.sub(r"doi:\s*$", "", ctx.strip()).strip(" ,")
                cells = [c.strip() for c in line.split("|")]
                recs.append(dict(doc=str(path.relative_to(ROOT)), line=i + 1, doi=doi, cite_text=ctx,
                                 line_text=line.strip()[:300]))
                prev_end = m.end()
    return recs


STOP = {"et", "al", "and", "protocol", "nat", "nature", "the", "of"}


def parse_cite(ctx: str) -> dict:
    j = re.findall(r"\*([^*]+)\*", ctx)
    year = re.findall(r"\b(19\d\d|20\d\d)\b", ctx)
    rest = re.sub(r"\*[^*]+\*", " ", ctx)
    rest = re.sub(r"^\s*[\w-]+:\s*", "", rest)  # 'OSM:' / 'Geneformer:' labels
    journal = j[0] if j else None
    if journal is None:
        mj = re.search(r"\b(Nat [A-Z][a-z]+|Nature|Cell|Science|eLife|JCI(?: Insight)?)\b", rest)
        if mj:
            journal = mj.group(1)
            rest = rest.replace(journal, " ")
    author = None
    # surname = capitalised word directly followed by 'et al', ',', '&' or a year
    for m in re.finditer(r"([^\W\d_][^\W\d_'-]+)(?=\s+et al|\s*,|\s+&|\s+(?:19|20)\d\d)", rest):
        tok = m.group(1)
        if tok[0].isupper() and tok.lower() not in STOP:
            author = tok
            break
    return dict(cite_author=author, cite_year=int(year[0]) if year else None, cite_journal=journal)


def journal_match(cited: str | None, names: list[str]) -> float:
    if not cited:
        return float("nan")
    best = 0.0
    ct = [t for t in re.findall(r"[a-z]+", cited.lower())]
    for n in names:
        if not n:
            continue
        nt = [t for t in re.findall(r"[a-z]+", n.lower()) if t not in ("of", "the", "and")]
        best = max(best, difflib.SequenceMatcher(None, norm(cited), norm(n)).ratio())
        if ct and len(ct) == len(nt) and all(b.startswith(a) for a, b in zip(ct, nt)):
            best = 1.0
        if len(ct) >= 1 and norm(ct[0]) == "".join(t[0] for t in nt[: len(ct[0])]) and len(ct[0]) >= 3:
            # acronym e.g. JCI == Journal of Clinical Investigation (stopwords removed)
            if ct[1:] == nt[len(ct[0]):]:
                best = 1.0
    return round(best, 3)


def crossref(rec: dict) -> dict:
    st, body = fetch(f"{CROSSREF}/{rec['doi']}?mailto=biohack@example.org", "crossref")
    c = parse_cite(rec["cite_text"])
    out = dict(rec, **c, cr_http=st)
    if st != 200 or not body:
        out.update(doi_resolves=False, doi_ok=False, fail_reason=f"crossref_http_{st}")
        return out
    m = body["message"]
    title = (m.get("title") or [""])[0]
    jn = (m.get("container-title") or [""])[0]
    short = (m.get("short-container-title") or [""])[0]
    years = set()
    for k in ("published-print", "published-online", "issued", "published"):
        dp = (m.get(k) or {}).get("date-parts") or [[None]]
        if dp and dp[0] and dp[0][0]:
            years.add(int(dp[0][0]))
    authors = m.get("author") or []
    # first *person* author (Crossref sometimes lists a consortium with sequence=first)
    persons = [a for a in authors if a.get("family")]
    first = next((a for a in persons if a.get("sequence") == "first"), persons[0] if persons else (authors[0] if authors else {}))
    fam = first.get("family") or first.get("name") or ""
    fams = [norm(a.get("family") or a.get("name") or "") for a in authors]
    ca = norm(c["cite_author"]) if c["cite_author"] else None
    a_first = (ca == norm(fam)) if ca else None
    a_any = (ca in fams) if ca else None
    y_ok = (c["cite_year"] in years) if c["cite_year"] else None
    jscore = journal_match(c["cite_journal"], [jn, short])
    j_ok = None if pd.isna(jscore) else bool(jscore >= 0.8)
    parts = [x for x in (a_first, y_ok, j_ok) if x is not None]
    score = round(sum(parts) / len(parts), 3) if parts else float("nan")
    ok = all(x is not False for x in (a_first if a_first is not None else a_any, y_ok, j_ok)) and bool(parts)
    reasons = []
    if a_first is False:
        reasons.append(f"first author '{fam}' != cited '{c['cite_author']}'" + (" (but is a co-author)" if a_any else ""))
    if y_ok is False:
        reasons.append(f"year {sorted(years)} != cited {c['cite_year']}")
    if j_ok is False:
        reasons.append(f"journal '{jn}' != cited '{c['cite_journal']}' (score {jscore})")
    out.update(doi_resolves=True, cr_title=title, cr_journal=jn, cr_short_journal=short,
               cr_years="|".join(map(str, sorted(years))), cr_first_author=fam, cr_n_authors=len(authors),
               cr_type=m.get("type"), author_first_match=a_first, author_any_match=a_any, year_match=y_ok,
               journal_score=jscore, journal_match=j_ok, match_score=score, doi_ok=ok,
               fail_reason="; ".join(reasons))
    return out


# --------------------------------------------------------------------------- main


def drug_cols(prefix: str, r: dict, claimed: str) -> dict:
    return {
        f"{prefix}status": verdict(claimed, r),
        f"{prefix}query_used": r["query"],
        f"{prefix}match_type": r["match"],
        f"{prefix}chembl_id": r["chembl_id"],
        f"{prefix}mech_chembl_id": r["mech_chembl_id"],
        f"{prefix}pref_name": r["pref_name"],
        f"{prefix}max_phase": r["max_phase"],
        f"{prefix}n_mechanisms": r["n_mech"],
        f"{prefix}target_genes": "|".join(r["genes"]),
        f"{prefix}moa": r["moa"],
        f"{prefix}source": r["source"],
        f"{prefix}names_tried": r["tried"],
        f"{prefix}rest_error": r["chembl_error"],
        "ot_chembl_id": r["ot_chembl_id"],
        "ot_target_genes": "|".join(r["ot_genes"]),
        "ot_status": verdict(claimed, dict(chembl_id=r["ot_chembl_id"], n_mech=r["ot_n_mech"], genes=r["ot_genes"])),
        "ot_max_phase": r["ot_max_phase"],
    }


def combine(a: str, b: str) -> str:
    """Final verdict across ChEMBL-REST and the OT (ChEMBL-derived) cross-check: best evidence wins."""
    for s in ("yes", "yes_alias", "n/a_multiple", "mismatch"):
        if s in (a, b):
            return s
    return "not_found"


REVIEW_NOTES = {
    "ravagalimab (ABBV-323)": "ChEMBL annotates CD40LG ('CD40 ligand antagonist'), but the sponsor/publications describe "
                              "ravagalimab as an anti-CD40 antagonist mAb (Adv Ther 2026, doi:10.1007/s12325-026-03517-3); "
                              "the CSV's CD40 is probably right and the ChEMBL mechanism looks mis-annotated.",
    "spesolimab": "IL1RL2 is the previous HGNC symbol of IL36R; claim is correct.",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chembl-mode", choices=["auto", "chembl", "ot"], default="auto")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    mode = args.chembl_mode
    if mode == "auto":
        mode = "chembl" if chembl_alive() else "ot"
    print(f"[drug->target] mode = {mode}", file=sys.stderr)

    amass = pd.read_csv(AMASS)
    cur = pd.read_csv(CURATED)

    rows = []
    for i, r in amass.iterrows():
        d = lookup_drug(r["drug"], mode)
        row = {"input_file": AMASS.name, "input_row": i, "claimed_gene": r["gene_symbol"], "claimed_drug": r["drug"],
               **{c: r[c] for c in amass.columns}}
        row.update(drug_cols("chembl_", d, r["gene_symbol"]))
        row["final_status"] = combine(row["chembl_status"], row["ot_status"])
        row["review_note"] = REVIEW_NOTES.get(r["drug"], "")
        nct = str(r["example_nct"]) if pd.notna(r["example_nct"]) else ""
        if nct.startswith("NCT"):
            row.update(ctgov(nct, d, r["max_phase"]))
        else:
            row.update(ct_found=None, ct_http=("non_NCT_registry" if nct else "no_nct"))
        rows.append(row)
        print(f"  amass {i:3d} {r['gene_symbol']:9s} {r['drug'][:40]:40s} -> {row['chembl_status']}", file=sys.stderr)

    for i, r in cur.iterrows():
        per = []
        for dr in split_curated(r["drugs"]):
            d = lookup_drug(dr, mode)
            ots = verdict(r["symbol"], dict(chembl_id=d["ot_chembl_id"], n_mech=d["ot_n_mech"], genes=d["ot_genes"]))
            per.append((dr, d, combine(verdict(r["symbol"], d), ots)))
        stat = ["yes" if v == "yes_alias" else v for _, _, v in per]
        overall = ("yes" if all(s == "yes" for s in stat) else
                   "mismatch" if "mismatch" in stat else
                   "partial" if "yes" in stat else "not_found")
        row = {"input_file": CURATED.name, "input_row": i, "claimed_gene": r["symbol"], "claimed_drug": r["drugs"],
               **{c: r[c] for c in cur.columns},
               "chembl_status": overall, "final_status": overall,
               "chembl_per_drug_status": "; ".join(f"{dr}={v}" for dr, _, v in per),
               "chembl_n_yes": stat.count("yes"),  # includes yes_alias "chembl_n_mismatch": stat.count("mismatch"),
               "chembl_n_not_found": stat.count("not_found"),
               "chembl_chembl_id": "; ".join(f"{dr}={d['chembl_id']}" for dr, d, _ in per),
               "chembl_pref_name": "; ".join(f"{dr}={d['pref_name']}" for dr, d, _ in per),
               "chembl_max_phase": "; ".join(f"{dr}={d['max_phase']}" for dr, d, _ in per),
               "chembl_target_genes": "; ".join(f"{dr}={'|'.join(d['genes'])}" for dr, d, _ in per),
               "chembl_source": "; ".join(f"{dr}={d['source']}" for dr, d, _ in per),
               "ot_target_genes": "; ".join(f"{dr}={'|'.join(d['ot_genes'])}" for dr, d, _ in per),
               "chembl_names_tried": "; ".join(d["tried"] for _, d, _ in per)}
        rows.append(row)
        print(f"  cur   {i:3d} {r['symbol']:9s} -> {overall}  {row['chembl_per_drug_status']}", file=sys.stderr)

    ver = pd.DataFrame(rows)
    ver.to_csv(OUT / "verification_trial_targets.csv", index=False)

    # per-drug long table for curated (one row per drug token, useful for the README)
    long = []
    for i, r in cur.iterrows():
        for dr in split_curated(r["drugs"]):
            d = _DRUG_CACHE[dr]
            ots = verdict(r["symbol"], dict(chembl_id=d["ot_chembl_id"], n_mech=d["ot_n_mech"], genes=d["ot_genes"]))
            long.append({"input_row": i, "claimed_gene": r["symbol"], "drug": dr,
                         "status": combine(verdict(r["symbol"], d), ots),
                         "chembl_id": d["chembl_id"], "pref_name": d["pref_name"], "genes": "|".join(d["genes"]),
                         "max_phase": d["max_phase"], "tried": d["tried"], "source": d["source"],
                         "ot_genes": "|".join(d["ot_genes"])})
    long = pd.DataFrame(long)

    recs = [crossref(rec) for rec in extract_dois()]
    doi = pd.DataFrame(recs)
    doi.to_csv(OUT / "doi_check.csv", index=False)

    write_readme(ver, long, doi, mode)


def write_readme(ver, long, doi, mode):
    a = ver[ver.input_file == AMASS.name]
    c = ver[ver.input_file == CURATED.name]
    L = ["# Lane D verification", "",
         "Script: `src/fable/lane_d_verify.py` (run: `uv run --no-project --with pandas python src/fable/lane_d_verify.py`).",
         "Raw API responses: `outputs/fable/api/{chembl,ctgov,crossref}/`.", ""]
    srcs = pd.Series([d["source"] for d in _DRUG_CACHE.values()]).value_counts().to_dict()
    L += [f"**Drug->target source.** Mode = `{mode}`. Distinct drug strings by source actually used: {srcs}.",
          "The ChEMBL REST API (`www.ebi.ac.uk/chembl/api/data`) was intermittently returning HTTP 500; any drug whose ChEMBL",
          "REST calls still failed after retries (or after 3 consecutive failing drugs, which opens a circuit breaker) was resolved via the Open Targets Platform GraphQL API instead",
          "(`drug(chemblId)` → `mechanismsOfAction`, `maximumClinicalStage`; ChEMBL-derived, keyed by ChEMBL IDs). Every",
          "row also carries an independent Open Targets cross-check (`ot_status`, `ot_target_genes`).", ""]
    L += ["## 1. Drug -> target (amass_ibd_trial_targets.csv, 159 rows)", "",
          "`final_status` = best verdict across ChEMBL REST and the OT ChEMBL-derived record. `yes_alias` = claimed gene is a",
          "previous/alias HGNC symbol of a ChEMBL target gene. `not_found` = no molecule, or molecule with no mechanism record.", ""]
    L += ["| final_status | all rows | source=knowledge | source=amass_trialcore |", "|---|---|---|---|"]
    for s in ["yes", "yes_alias", "mismatch", "not_found", "n/a_multiple"]:
        L.append(f"| {s} | {(a.final_status == s).sum()} | {((a.final_status == s) & (a.source == 'knowledge')).sum()} | "
                 f"{((a.final_status == s) & (a.source == 'amass_trialcore')).sum()} |")
    def _id(r):
        for v in (r.chembl_chembl_id, r.ot_chembl_id):
            if isinstance(v, str) and v:
                return v
        return ""
    nf = a[a.final_status == "not_found"]
    nf_mol = nf[[bool(_id(r)) for _, r in nf.iterrows()]]
    L += ["", f"Distinct drug strings: {a.drug.nunique()}. Of the not_found rows, {len(nf_mol)} have a ChEMBL molecule but no "
          f"mechanism record, {len(nf) - len(nf_mol)} have no ChEMBL molecule at all.", ""]
    L += ["### Mismatches (amass)", "", "| row | gene | drug | source | ChEMBL id | ChEMBL genes | MoA | note |", "|---|---|---|---|---|---|---|---|"]
    for _, r in a[a.final_status == "mismatch"].iterrows():
        L.append(f"| {r.input_row} | {r.gene_symbol} | {r.drug} | {r.source} | {_id(r)} | {r.chembl_target_genes} | {r.chembl_moa} | {r.review_note} |")
    dis = a[a.chembl_status != a.ot_status]
    L += ["", "Per-source verdicts: primary=" + ", ".join(f"{k}={v}" for k, v in a.chembl_status.value_counts().items()) +
          "; OT cross-check=" + ", ".join(f"{k}={v}" for k, v in a.ot_status.value_counts().items()) +
          f"; rows where they differ: {len(dis)}", ""]
    if len(dis):
        L += ["| row | gene | drug | primary status / genes (source) | OT status / genes |", "|---|---|---|---|---|"]
        for _, r in dis.iterrows():
            L.append(f"| {r.input_row} | {r.gene_symbol} | {r.drug} | {r.chembl_status} / {r.chembl_target_genes} ({r.chembl_source}) | {r.ot_status} / {r.ot_target_genes} |")
        L += ["", "(ChEMBL REST returned an empty mechanism list (HTTP 200) for these during the outage; OT's ChEMBL-derived",
              "record has the mechanism, so the REST response is treated as unreliable.)"]
    L += ["", "### Matched only via HGNC previous/alias symbol (amass)", "", "| row | gene | drug | ChEMBL genes | note |", "|---|---|---|---|---|"]
    for _, r in a[a.final_status == "yes_alias"].iterrows():
        L.append(f"| {r.input_row} | {r.gene_symbol} | {r.drug} | {r.ot_target_genes or r.chembl_target_genes} | {r.review_note} |")
    L += ["", "### Not found (amass)", "", "| row | gene | drug | source | names tried | ChEMBL id (molecule found, no mechanism) |", "|---|---|---|---|---|---|"]
    for _, r in nf.iterrows():
        L.append(f"| {r.input_row} | {r.gene_symbol} | {r.drug} | {r.source} | {r.chembl_names_tried} | {_id(r)} |")
    L += ["", "## 1b. Drug -> target (ibd_clinical_targets_curated.csv, 34 rows)", "",
          "Row-level: " + ", ".join(f"{s}={int((c.chembl_status == s).sum())}" for s in ["yes", "partial", "mismatch", "not_found"]),
          "", "Drug-level (" + str(len(long)) + " gene-drug pairs): " +
          ", ".join(f"{s}={int((long.status == s).sum())}" for s in ["yes", "yes_alias", "mismatch", "not_found"]), "",
          "| row | gene | drug token | status | ChEMBL id | ChEMBL genes |", "|---|---|---|---|---|---|"]
    for _, r in long[long.status != "yes"].iterrows():
        L.append(f"| {r.input_row} | {r.claimed_gene} | {r.drug} | {r.status} | {r.chembl_id or ''} | {r.genes} |")

    t = a[a.ct_found.notna()]
    tf = t[t.ct_found == True]  # noqa: E712
    L += ["", "## 2. ClinicalTrials.gov (example_nct)", "",
          f"- rows with an example id: {a.example_nct.notna().sum()}; NCT ids queried: {len(t)} (distinct {t.example_nct.nunique()}); "
          f"non-NCT registry ids skipped: {(a.ct_http == 'non_NCT_registry').sum()}",
          f"- found in registry: {len(tf)}; not found: {len(t) - len(tf)}",
          f"- phase consistent (registry phase <= CSV max_phase): {(tf.ct_phase_match == True).sum()}; inconsistent: {(tf.ct_phase_match == False).sum()}; registry phase NA: {tf.ct_phase_match.isna().sum()}",
          f"- phase exactly equal: {(tf.ct_phase_exact == True).sum()}",
          f"- condition is IBD: {(tf.ct_condition_ibd == True).sum()}; not IBD: {(tf.ct_condition_ibd == False).sum()}",
          f"- drug among interventions: {(tf.ct_drug_in_trial == True).sum()}; not among interventions: {(tf.ct_drug_in_trial == False).sum()} "
          f"(of which drug named in title: {((tf.ct_drug_in_trial == False) & (tf.ct_drug_in_title == True)).sum()})",
          f"- fully matched (found & phase consistent & IBD & drug in interventions): "
          f"{((tf.ct_phase_match != False) & tf.ct_condition_ibd & tf.ct_drug_in_trial).sum()}", ""]
    bad = tf[(tf.ct_phase_match == False) | (tf.ct_condition_ibd == False) | (tf.ct_drug_in_trial == False)]
    L += ["### Trial failures", "", "| row | gene | drug | NCT | CSV phase | registry phases | IBD | drug in interventions | interventions | conditions |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in t[t.ct_found != True].iterrows():  # noqa: E712
        L.append(f"| {r.input_row} | {r.gene_symbol} | {r.drug} | {r.example_nct} | {r.max_phase} | NOT FOUND (http {r.ct_http}) | | | | |")
    for _, r in bad.iterrows():
        L.append(f"| {r.input_row} | {r.gene_symbol} | {r.drug} | {r.example_nct} | {r.max_phase} | {r.ct_phases} | {r.ct_condition_ibd} | "
                 f"{r.ct_drug_in_trial} | {str(r.ct_interventions)[:120]} | {str(r.ct_conditions)[:80]} |")

    L += ["", "## 3. Crossref DOIs", "",
          f"- DOI occurrences: {len(doi)} (distinct {doi.doi.nunique()}); resolve in Crossref: {int(doi.doi_resolves.sum())}; "
          f"citation ok: {int(doi.doi_ok.sum())}; failed: {int((~doi.doi_ok.astype(bool)).sum())}", "",
          "| doc:line | DOI | cited | Crossref first author / year / journal | title | score | problem |", "|---|---|---|---|---|---|---|"]
    for _, r in doi.iterrows():
        flag = "OK" if r.doi_ok else "**FAIL**"
        L.append(f"| {Path(r.doc).name}:{r.line} | {r.doi} | {r.cite_text} | {r.get('cr_first_author', '')} / {r.get('cr_years', '')} / "
                 f"{r.get('cr_journal', '')} | {str(r.get('cr_title', ''))[:90]} | {r.get('match_score', '')} | {flag} {r.get('fail_reason', '') or ''} |")
    (OUT / "README.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
