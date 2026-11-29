#!/usr/bin/env python3
"""Literature / drug check (Amass) for classifier top genes that are outside v3 and the OT-Crohn top 100.

    python src/target_clf/lit_check.py [--budget 10000] [--max-genes 200]

Genes: the top 100 of classifier (a), then (b), then the genes the pre-registered v3 blends add,
minus anything already in v3 or the OT-Crohn top 100. Per gene (all responses cached in
outputs/amass_cache/ by src/amass_client.py):

  DrugCore    search the symbol; keep drugs whose mechanism-of-action targets carry this Ensembl ID
  TrialCore   for the 3 most advanced such drugs, search "<drug> Crohn's disease ulcerative colitis";
              keep trials whose conditions/title name IBD
  BiomedCore  "<symbol> inflammatory bowel disease Crohn's disease ulcerative colitis" (25) and
              "<symbol> colitis mice" (15); keep papers whose title/abstract names the gene (symbol or
              HGNC name) AND IBD/colitis

Classes (rule-based, every class carries the PMIDs / trial IDs it rests on; all IDs are taken
from returned Amass records, none are typed in):
  validated       a drug acting on the gene (and on at most 3 genes in total) reached phase >= 2 in an
                  IBD trial; trials of less selective drugs are listed as a flag, not as validation
  strong biology  >= 3 IBD papers name the gene, with >= 2 functional (knockout / colitis model /
                  blockade) papers, or functional + human-genetics papers
  plausible       >= 1 IBD paper names the gene
  bystander       no IBD paper names the gene

Writes results/target_clf/lit_check.csv and lit_check_evidence.json; stops before the credit
budget would be exceeded.
"""
from __future__ import annotations
import argparse
import json
import re
import sys
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent.parent))
import common as C  # noqa: E402
import amass_client as A  # noqa: E402

OUT = C.OUT
IBD = re.compile(r"crohn|ulcerative colitis|inflammatory bowel|\bIBD\b|colitis|ileitis", re.I)
IBD_STRICT = re.compile(r"crohn|ulcerative colitis|inflammatory bowel|\bIBD\b", re.I)
FUNCTIONAL = re.compile(r"knockout|knock-out|deficien|-/-|null mice|conditional deletion|\bDSS\b|dextran sul|TNBS|"
                        r"colitis model|murine colitis|experimental colitis|blockade|neutraliz|inhibitor|antagonist|"
                        r"agonist|silenc|siRNA|transgenic", re.I)
GENETIC = re.compile(r"GWAS|genome-wide|polymorphism|\bSNPs?\b|variant|risk locus|susceptibility|eQTL|coloc|"
                     r"fine-mapp|mendelian", re.I)
STAGE = {"APPROVAL": 5, "PHASE4": 5, "PHASE3": 3, "PHASE2/PHASE3": 2.5, "PHASE2_3": 2.5, "PHASE2": 2,
         "PHASE1/PHASE2": 1.5, "PHASE1_2": 1.5, "PHASE1": 1, "EARLY_PHASE1": 0.5}
CTX = "gene-level IBD target classifier: literature check of predicted targets"


def stage(s) -> float:
    s = str(s or "").upper().replace(" ", "")
    return max([v for k, v in STAGE.items() if k in s] or [0])


def gene_names() -> dict[str, str]:
    h = pd.read_csv(C.EXT / "hgnc_complete_set.txt", sep="\t", low_memory=False, usecols=["ensembl_gene_id", "name"])
    return dict(zip(h.ensembl_gene_id, h.name))


def mentions(text: str, sym: str, name: str | None) -> bool:
    if re.search(rf"(?<![A-Za-z0-9-]){re.escape(sym)}(?![A-Za-z0-9])", text):
        return True
    return bool(name) and len(name) > 6 and name.lower() in text.lower()


def check(sym: str, gid: str, name: str | None) -> dict:
    ev = {"symbol": sym, "gene_id": gid, "drugs": [], "trials": [], "papers": {}}
    for d in A.search("drugcore", sym, limit=20).get("data", []):
        tg = [t.get("ensemblId") for m in d.get("mechanismsOfAction") or [] for t in m.get("targets") or []]
        if gid in tg:
            ev["drugs"].append({"name": d.get("name"), "chembl": d.get("chemblId"), "stage": d.get("maxClinicalStage"),
                                "n_targets": len(set(filter(None, tg))),
                                "action": ";".join(sorted({m.get("actionType") or "" for m in d.get("mechanismsOfAction") or []}))})
    for d in sorted(ev["drugs"], key=lambda x: -stage(x["stage"]))[:3]:
        for t in A.search("trialcore", f"{d['name']} Crohn's disease ulcerative colitis", limit=20).get("data", []):
            txt = " ".join([t.get("briefTitle") or "", " ".join(t.get("conditions") or [])])
            iv = " ".join((t.get("interventionNames") or []) + [t.get("briefTitle") or "", t.get("officialTitle") or ""])
            if IBD_STRICT.search(txt) and d["name"] and d["name"].split()[0].lower() in iv.lower():
                ev["trials"].append({"id": t.get("registryId") or t.get("nctId"), "drug": d["name"], "phase": t.get("phase"),
                                     "drug_n_targets": d["n_targets"],
                                     "status": t.get("overallStatus"), "title": (t.get("briefTitle") or "")[:150]})
    for q, lim in ((f"{sym} inflammatory bowel disease Crohn's disease ulcerative colitis", 25), (f"{sym} colitis mice", 15)):
        for p in A.search("biomedcore", q, limit=lim).get("data", []):
            text = f"{p.get('title') or ''} {p.get('abstract') or ''}"
            pmid = p.get("pmid")
            if not pmid or pmid in ev["papers"] or not (IBD.search(text) and mentions(text, sym, name)):
                continue
            ev["papers"][pmid] = {"title": (p.get("title") or "")[:200], "year": str(p.get("publicationDate") or "")[:4],
                                  "functional": bool(FUNCTIONAL.search(text)), "genetic": bool(GENETIC.search(text)),
                                  "strict_ibd": bool(IBD_STRICT.search(text))}
    return ev


MAX_DRUG_TARGETS = 3  # a trial validates the gene only if the drug hits at most this many genes


def trial_str(tri: list[dict]) -> str:
    seen = list(dict.fromkeys(f"{t['id']} ({t['drug']}, {t['phase']})" for t in tri))
    return "; ".join(seen[:3])


def classify(ev: dict) -> tuple[str, str]:
    tri = [t for t in ev["trials"] if stage(t["phase"]) >= 2]
    sel = [t for t in tri if t.get("drug_n_targets", 1) <= MAX_DRUG_TARGETS]
    if sel:
        return "validated", trial_str(sel)
    P = ev["papers"]
    fun = [k for k, v in P.items() if v["functional"]]
    gen = [k for k, v in P.items() if v["genetic"]]
    if len(P) >= 3 and (len(fun) >= 2 or (fun and gen)):
        return "strong biology", "PMID " + ", ".join(list(dict.fromkeys(fun + gen))[:4])
    if P:
        return "plausible", "PMID " + ", ".join(list(P)[:3])
    return "bystander", ""


def targets(max_genes: int) -> pd.DataFrame:
    excl = set(C.lists()["v3"]) | set(C.lists()["OT_crohn_top100"])
    rows = []
    for v in ("a", "b"):
        t = pd.read_csv(OUT / f"top100_{v}.csv")
        rows += [(g, s, f"top100_{v}", r) for g, s, r in zip(t.gene_id, t.symbol, t["rank"])]
    bl = pd.read_csv(OUT / "blend_v3.csv")
    s2e = dict(zip(pd.read_parquet(OUT / "features.parquet").symbol, pd.read_parquet(OUT / "features.parquet").gene_id))
    for _, r in bl[bl.pre_registered].iterrows():
        for s in str(r.added).split(";") if isinstance(r.added, str) else []:
            rows.append((s2e.get(s, s), s, f"blend_{r.variant}", None))
    df = pd.DataFrame(rows, columns=["gene_id", "symbol", "source", "rank"])
    df = df[~df.gene_id.isin(excl)]
    agg = df.groupby(["gene_id", "symbol"], as_index=False).agg(sources=("source", lambda s: ";".join(dict.fromkeys(s))),
                                                                best_rank=("rank", "min"))
    order = {"top100_a": 0, "blend_a": 1, "top100_b": 2, "blend_b": 3}
    agg["prio"] = agg.sources.map(lambda s: min(order[x] for x in s.split(";")))
    return agg.sort_values(["prio", "best_rank"]).head(max_genes)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget", type=float, default=10000)
    ap.add_argument("--max-genes", type=int, default=200)
    a = ap.parse_args()
    genes = targets(a.max_genes)
    names = gene_names()
    start = A.credits()
    print(f"{len(genes)} genes to check; Amass credits {start:.0f}, budget {a.budget:.0f}")
    rows, evid = [], {}
    for i, r in enumerate(genes.itertuples()):
        if i % 10 == 0:
            spent = start - A.credits()
            if spent > a.budget - 60:
                print(f"budget reached after {i} genes ({spent:.0f} credits)")
                break
        ev = check(r.symbol, r.gene_id, names.get(r.gene_id))
        cls, basis = classify(ev)
        evid[r.symbol] = ev
        P = ev["papers"]
        nonsel = [t for t in ev["trials"] if stage(t["phase"]) >= 2 and t.get("drug_n_targets", 1) > MAX_DRUG_TARGETS]
        rows.append({"symbol": r.symbol, "gene_id": r.gene_id, "sources": r.sources, "best_rank": r.best_rank,
                     "class": cls, "basis": basis,
                     "flag_nonselective_ibd_trial": trial_str(nonsel) if nonsel else "", "n_ibd_papers": len(P),
                     "n_functional": sum(v["functional"] for v in P.values()),
                     "n_genetic": sum(v["genetic"] for v in P.values()),
                     "n_drugs": len(ev["drugs"]), "max_drug_stage": max([d["stage"] or "" for d in ev["drugs"]] or [""], key=stage),
                     "n_ibd_trials": len(ev["trials"]), "pmids": ";".join(list(P)[:8])})
        print(f"  {r.symbol:10s} {cls:15s} papers {len(P):2d}  drugs {len(ev['drugs']):2d}  trials {len(ev['trials']):2d}  {basis[:70]}")
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "lit_check.csv", index=False)
    (OUT / "lit_check_evidence.json").write_text(json.dumps(evid, indent=1))
    spent = start - A.credits()
    print(f"\n{out['class'].value_counts().to_dict()}\nAmass credits spent: {spent:.0f}")


if __name__ == "__main__":
    main()
