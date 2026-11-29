#!/usr/bin/env python3
"""Lane B: audit candidate 7-category mechanism schemes against leaderboard evidence.

Observed: our v3 scored 5/7 functional coverage; the organisers' DE baseline
scored 3/7 (results/baseline_de_top100.csv is OUR reconstruction of that
baseline, not the organisers' file). A (scheme, k) is "consistent" if
round(7 * frac) == 5 for v3 and |7 * frac - 3| <= 1 for the DE baseline,
where a category is "covered" when >= k list genes fall in it.

Schemes:
    S1  rank_v3.AXES (7 coarse axes, gene -> axis via GENE2AXIS)
    S2  Reactome top_level (opentargets_pathways.csv; many-to-many; the file
        only annotates ~1,990 genes, so per-list annotation coverage is reported)
    S3  the 24 fine mechanisms (ibd_mechanisms.tsv)
    S4  MSigDB Hallmark 2020 (outputs/fable/B_mechanisms/msigdb_hallmark_2020.txt)

    PYTHONPATH=src python src/fable/mechanism_audit.py
"""
from __future__ import annotations
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "src"))
import rank_v3  # noqa: E402
from pipeline.genefilter import is_excluded  # noqa: E402

PRI, REF = R / "data/priors", R / "data/reference"
OUT = R / "outputs/fable/B_mechanisms"

AVOID = {"IL17A", "IL17RA", "IL17F", "IFNG", "CTLA4", "PTGS1", "PTGS2"}
KS = range(1, 7)


def cd_table() -> pd.DataFrame:
    d = pd.read_csv(PRI / "opentargets_crohn.csv").sort_values("ot_overall", ascending=False).reset_index(drop=True)
    d["cd_rank"] = d.index + 1
    return d


def ibd_table() -> pd.DataFrame:
    d = pd.read_csv(PRI / "opentargets_ibd.csv").sort_values("ot_overall", ascending=False).reset_index(drop=True)
    d["ibd_rank"] = d.index + 1
    return d


def load_lists(cd: pd.DataFrame, ibd: pd.DataFrame) -> dict[str, list[str]]:
    def read(path, col):
        d = pd.read_csv(path)
        if "rank" in d:
            d = d.sort_values("rank")
        return d[col].astype(str).tolist()

    return {
        "v3": read(R / "outputs/submission_v3.csv", "gene_symbol"),
        "DE": read(R / "results/baseline_de_top100.csv", "gene"),
        "v4": read(R / "outputs/submission_v4.csv", "gene"),
        "v5": read(R / "outputs/submission_v5.csv", "gene"),
        "CD100": cd.symbol.head(100).tolist(),
        "IBD100": ibd.symbol.head(100).tolist(),
    }


def schemes() -> dict[str, dict[str, set[str]]]:
    """scheme name -> {category: set(genes)}."""
    s1: dict[str, set[str]] = {a: set() for a in rank_v3.AXES}
    for g, a in rank_v3.GENE2AXIS.items():
        s1[a].add(g)

    pw = pd.read_csv(REF / "opentargets_pathways.csv")
    s2: dict[str, set[str]] = {}
    for cat, grp in pw.groupby("top_level"):
        s2[cat] = set(grp.gene_symbol)

    mech = pd.read_csv(REF / "ibd_mechanisms.tsv", sep="\t")
    s3 = {m: set(grp.gene_symbol) for m, grp in mech.groupby("mechanism")}

    s4: dict[str, set[str]] = {}
    ms = OUT / "msigdb_hallmark_2020.txt"
    if ms.exists():
        for line in ms.read_text().splitlines():
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[0]:
                s4[parts[0]] = set(g for g in parts[2:] if g)
    return {"S1_axes": s1, "S2_reactome_top": s2, "S3_fine24": s3, "S4_hallmark": s4}


def main() -> None:
    cd, ibd = cd_table(), ibd_table()
    lists = load_lists(cd, ibd)
    sch = schemes()
    if not sch["S4_hallmark"]:
        print("WARNING: MSigDB Hallmark file missing/empty; S4 skipped")

    pw = pd.read_csv(REF / "opentargets_pathways.csv")
    annotated = set(pw.gene_symbol)
    print("S2 annotation coverage (genes with ANY row in opentargets_pathways.csv):")
    for name, genes in lists.items():
        print(f"  {name}: {sum(g in annotated for g in genes)}/{len(genes)}")

    rows = []
    for sname, cats in sch.items():
        if not cats:
            continue
        for k in KS:
            covered: dict[str, set[str]] = {}
            for lname, genes in lists.items():
                cnt = {c: sum(g in members for g in genes) for c, members in cats.items()}
                covered[lname] = {c for c, n in cnt.items() if n >= k}
                n_cat, n_cov = len(cats), len(covered[lname])
                frac = n_cov / n_cat
                rows.append({"scheme": sname, "k": k, "list": lname,
                             "n_categories": n_cat, "n_covered": n_cov,
                             "frac": round(frac, 4), "scaled7": round(7 * frac, 3),
                             "consistent": None})
            v3s = next(r["scaled7"] for r in rows if r["scheme"] == sname and r["k"] == k and r["list"] == "v3")
            des = next(r["scaled7"] for r in rows if r["scheme"] == sname and r["k"] == k and r["list"] == "DE")
            cons = round(v3s) == 5 and abs(des - 3) <= 1
            for r in rows:
                if r["scheme"] == sname and r["k"] == k:
                    r["consistent"] = cons
            if cons:
                print(f"CONSISTENT: {sname} k={k}  v3={v3s} DE={des}")

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "scheme_scores.csv", index=False)
    print("\nConsistent (scheme,k):")
    cons = out[out.consistent == True][["scheme", "k"]].drop_duplicates()  # noqa: E712
    print(cons.to_string(index=False) if len(cons) else "  NONE")

    # Gaps: categories v3 covers but CD100 does not; candidate genes from pool.
    cd_rank = dict(zip(cd.symbol, cd.cd_rank))
    ibd_rank = dict(zip(ibd.symbol, ibd.ibd_rank))
    pool_syms = (set(cd.symbol.iloc[100:200]) | set(ibd.symbol.head(150)))
    pool = {g for g in pool_syms
            if g not in AVOID and not is_excluded(g)}
    gap_rows = []
    for _, cr in cons.iterrows():
        sname, k = cr.scheme, int(cr.k)
        cats = sch[sname]
        cnt_v3 = {c: sum(g in m for g in lists["v3"]) for c, m in cats.items()}
        cnt_cd = {c: sum(g in m for g in lists["CD100"]) for c, m in cats.items()}
        for c in cats:
            if cnt_v3[c] >= k and cnt_cd[c] < k:
                for g in sorted(pool & cats[c]):
                    gap_rows.append({"scheme": sname, "k": k, "category": c,
                                     "candidate_gene": g,
                                     "cd_rank": cd_rank.get(g, ""), "ibd_rank": ibd_rank.get(g, "")})
    gaps = pd.DataFrame(gap_rows, columns=["scheme", "k", "category", "candidate_gene", "cd_rank", "ibd_rank"])
    gaps.to_csv(OUT / "gaps.csv", index=False)
    print(f"\ngaps.csv: {len(gaps)} candidate rows across {gaps.category.nunique() if len(gaps) else 0} categories")
    if not len(cons):
        print("No consistent scheme -> Task 2 falls back to S1 axes>=4 and S3 fine>=1 targets only.")


if __name__ == "__main__":
    main()
