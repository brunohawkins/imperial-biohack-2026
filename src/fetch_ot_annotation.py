#!/usr/bin/env python3
"""Pull tractability, safety, essentiality and pathways from Open Targets.

Public GraphQL endpoint, no auth. Batches 100 Ensembl IDs per call, caches
every response to disk so reruns are free and the pipeline works offline.

    python src/fetch_ot_annotation.py
"""
from __future__ import annotations
import json, hashlib, pathlib, time, sys
import urllib.request
import pandas as pd

API = "https://api.platform.opentargets.org/api/v4/graphql"
R = pathlib.Path(__file__).resolve().parent.parent
REF, CACHE = R / "data/reference", R / "data/cache/opentargets"
CACHE.mkdir(parents=True, exist_ok=True)

Q = """
query T($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id approvedSymbol biotype isEssential
    tractability { label modality value }
    safetyLiabilities { event datasource }
    prioritisation { items { key value } }
    subcellularLocations { location }
    pathways { pathwayId pathway topLevelTerm }
  }
}"""


def post(ids: list[str]) -> list[dict]:
    key = hashlib.sha256(("|".join(sorted(ids))).encode()).hexdigest()[:16]
    cf = CACHE / f"{key}.json"
    if cf.exists():
        return json.loads(cf.read_text())["data"]["targets"]
    body = json.dumps({"query": Q, "variables": {"ids": ids}}).encode()
    req = urllib.request.Request(
        API, data=body,
        headers={"Content-Type": "application/json", "User-Agent": "research-client"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                payload = json.loads(r.read())
            if "errors" in payload:
                raise RuntimeError(payload["errors"][0].get("message", "graphql error"))
            cf.write_text(json.dumps(payload))
            return payload["data"]["targets"]
        except Exception as e:
            if attempt == 3:
                raise
            print(f"    retry {attempt+1}: {type(e).__name__}", file=sys.stderr)
            time.sleep(2 ** attempt)
    return []


def main() -> None:
    uni = pd.read_csv(REF / "gene_universe.csv").dropna(subset=["ensembl_id"])
    ids = sorted(uni.ensembl_id.unique())
    print(f"{len(ids):,} ensembl ids, {(len(ids)+99)//100} batches")

    rows, paths = [], []
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        got = post(chunk)
        print(f"  batch {i//100+1:>2}: {len(got):>3} returned")
        for t in got:
            if not t:
                continue
            pr = {x["key"]: x["value"] for x in (t.get("prioritisation") or {}).get("items", [])}
            tr = {(x["modality"], x["label"]): x["value"] for x in (t.get("tractability") or [])}

            def best(mod: str) -> str:
                for lab in ("Approved Drug", "Advanced Clinical", "Phase 1 Clinical",
                            "High-Quality Ligand", "High-Quality Pocket",
                            "Structure with Ligand", "Druggable Family"):
                    if tr.get((mod, lab)):
                        return lab
                return "none"

            sl = t.get("safetyLiabilities") or []
            rows.append({
                "ensembl_id": t["id"],
                "gene_symbol": t.get("approvedSymbol"),
                "biotype": t.get("biotype"),
                "is_essential": t.get("isEssential"),
                "tractability_sm": best("SM"),
                "tractability_ab": best("AB"),
                "tractability_pr": best("PR"),
                "is_secreted": pr.get("isSecreted"),
                "is_in_membrane": pr.get("isInMembrane"),
                "gene_essentiality": pr.get("geneEssentiality"),
                "has_safety_event": pr.get("hasSafetyEvent"),
                "genetic_constraint": pr.get("geneticConstraint"),
                "max_clinical_stage": pr.get("maxClinicalStage"),
                "celltype_specificity": pr.get("celltypeSpecificity"),
                "mouse_ko_score": pr.get("mouseKOScore"),
                "n_safety_events": len(sl),
                "safety_events": "; ".join(sorted({x["event"] for x in sl})[:6]),
                "subcellular": "; ".join(sorted({
                    x["location"] for x in (t.get("subcellularLocations") or [])})[:4]),
            })
            for p in (t.get("pathways") or []):
                paths.append({"ensembl_id": t["id"], "gene_symbol": t.get("approvedSymbol"),
                              "pathway_id": p.get("pathwayId"), "pathway": p.get("pathway"),
                              "top_level": p.get("topLevelTerm")})

    ann = pd.DataFrame(rows).drop_duplicates("ensembl_id")
    pw = pd.DataFrame(paths).drop_duplicates()
    ann.to_csv(REF / "opentargets_target_annotation.csv", index=False)
    pw.to_csv(REF / "opentargets_pathways.csv", index=False)

    print(f"\nwrote {REF/'opentargets_target_annotation.csv'}  {len(ann):,} genes")
    print(f"wrote {REF/'opentargets_pathways.csv'}  {len(pw):,} gene-pathway pairs "
          f"({pw.pathway_id.nunique():,} pathways)")
    print("\ndruggability (best antibody tractability):")
    print(ann.tractability_ab.value_counts().to_string())
    print("\nsafety: genes with >=1 liability:",
          int((ann.n_safety_events > 0).sum()))
    print("essential (pan-essential flag):", int(ann.is_essential.fillna(False).sum()))


if __name__ == "__main__":
    main()
