"""v1 ranking: priors + IBDverse data signals (DE, disease-state markers, ligand-receptor) + tractability,
then filters, three tiers, pathway-diversity cap, internal benchmark.

Inputs : results/gene_evidence.csv (v0, from rank_targets.py), results/v1/features_v1.csv (features_v1.py),
         data/priors/*, data/reference/* (teammate tables; PINNACLE used ONLY for evaluation)
Outputs: results/v1/evidence_v1.csv, results/v1/ranking_v1_top100.csv, results/v1/benchmark_v1.csv,
         outputs/submission_isaac_v1.csv (rank,gene) and outputs/submission_isaac_v1_annotated.csv
         (named isaac_* because outputs/submission_v1.csv is Bruno's v1 on integrated-workflow)
Flags  : --keep-nsaid   keep PTGS1/PTGS2 (default: excluded; NSAIDs can precipitate IBD flares)
         --ibd          widen the data channel from Crohn's ileum to IBD: adds UC colon single-cell signals
                        (src/features_uc.py, Smillie 2019) and bulk-biopsy support from IBD TaMMA
                        (src/tamma_cd.py: CD ileum, CD colon, UC colon/rectum). Writes to results/v1_ibd/ and
                        outputs/submission_isaac_v1_ibd*.csv; same file schema, so rank_v2/v3 can read it.
Usage  : python -I src/rank_v1.py [--keep-nsaid] [--ibd]
"""
import os, re, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from rank_v0 import AXES, NEEDS_ACTIVATION  # teammate's pathway axes + activate-not-inhibit genes

KEEP_NSAID = "--keep-nsaid" in sys.argv
IBD = "--ibd" in sys.argv
REF, PRI, FEAT = "data/reference", "data/priors", "results/v1"
OUT = "results/v1_ibd" if IBD else "results/v1"
SUB = "outputs/submission_isaac_v1" + ("_ibd" if IBD else "")
os.makedirs(OUT, exist_ok=True); os.makedirs("outputs", exist_ok=True)

GENE2AXIS = {}
for ax, s in AXES.items():
    for g in s.split():
        GENE2AXIS.setdefault(g, ax)

# ---------------- load v0 evidence + v1 features ----------------
ev = pd.read_csv("results/gene_evidence.csv", low_memory=False)
ev = ev.sort_values("de_best", ascending=False).drop_duplicates("gene_id")  # one row per Ensembl ID
f1 = pd.read_csv(f"{FEAT}/features_v1.csv", usecols=["gene_id", "s_state", "state_best_label", "s_lr", "lr_best_pair"])
ev = ev.merge(f1, on="gene_id", how="left")
tr = pd.read_csv(f"{PRI}/opentargets_tractability.csv", usecols=["gene_id", "symbol", "s_tract"]).rename(
    columns={"symbol": "hgnc"})
ev = ev.merge(tr, on="gene_id", how="left")
ev["gene"] = ev.hgnc.fillna(ev.symbol)  # HGNC approved symbol where Open Targets knows the gene
for c in ["s_state", "s_lr", "s_tract"]:
    ev[c] = ev[c].fillna(0.0)

# ---------------- extra priors ----------------
# genetics: Alegbe 2026 colocalising effector genes (max PPH4 per gene) + monogenic IBD genes
g = pd.read_csv(f"{REF}/alegbe_nature2026_table2_419_effector_genes.tsv", sep="\t")
coloc, mono = {}, set()
for _, r in g.iterrows():
    for s, p in zip(str(r.symbol).split(","), str(r.max_PPH4).split(",")):
        try:
            coloc[s.strip()] = max(coloc.get(s.strip(), 0), float(p))
        except ValueError:
            pass
    if isinstance(r.monogenic_ibd_genes, str):
        mono |= {x.strip() for x in r.monogenic_ibd_genes.split(",") if x.strip()}
ev["coloc_pph4"] = ev.gene.map(coloc).fillna(0.0)
k45 = set(pd.read_csv(f"{REF}/krzak_45_ibd_effector_genes.csv").gene_symbol)
ev["s_gen"] = np.maximum.reduce([ev.ot_genetic_association.fillna(0),
                                  np.where(ev.coloc_pph4 >= 0.8, 0.7 * ev.coloc_pph4, 0),  # coloc alone < OT genetics / curated
                                  ev.gene.isin(k45 | set(ev.loc[ev.paper_gwas > 0, "gene"])) * 1.0,
                                  ev.gene.isin(mono) * 0.8])

# clinical: OT clinical datatype, curated list, OT precedence tiers, Amass recent trials (if present)
cp = pd.read_csv(f"{REF}/opentargets_ibd_clinical_precedence.csv")
tier_val = cp.groupby("gene_symbol").tier.min().map({1: 1.0, 2: 0.7, 3: 0.4})
ev["s_prec"] = ev.gene.map(tier_val).fillna(0.0)
ev.loc[ev.gene == "IL1RL2", "s_prec"] = np.maximum(ev.loc[ev.gene == "IL1RL2", "s_prec"], 0.7)  # IL36R alias
amass = f"{PRI}/amass_ibd_trial_targets.csv"
ev["s_amass"] = 0.0
if os.path.exists(amass):
    a = pd.read_csv(amass)
    a["max_phase"] = pd.to_numeric(a.max_phase, errors="coerce")
    note = a.status_note.fillna("").str.lower()
    a["sc"] = a.max_phase.map(lambda p: 1.0 if p >= 4 else 0.85 if p >= 3 else 0.6 if p >= 2 else 0.4)
    a.loc[note.str.contains("fail|futil|terminated|no efficacy|worsen"), "sc"] = a.sc.clip(upper=0.5)
    a.loc[note.str.contains("adjunct|supplement|repurpos|metabolic"), "sc"] = a.sc.clip(upper=0.4)
    ph = a.groupby("gene_symbol").sc.max()
    ev["s_amass"] = ev.gene.map(ph).fillna(0)
    print(f"Amass trial targets: {ph.size} genes")
else:
    print("Amass trial table not found yet; s_amass = 0")
ev["s_clin"] = np.maximum.reduce([ev.ot_clinical.fillna(0), ev.clin_score.fillna(0), ev.s_prec, ev.s_amass])
ev["s_exp"] = ev.ot_animal_model.fillna(0)

# ambient-RNA guard: genes far higher in epithelium/plasma than in any focus cell get no data credit
import anndata as ad
pc = ad.read_h5ad("data/processed/pseudobulk_category.h5ad")
amb_cpm = {}
for c in ["Enterocyte", "Secretory", "Stem cell", "Plasma B cell"]:
    m = (pc.obs.category == c).values
    tot = np.asarray(pc.X[m].sum(0)).ravel(); amb_cpm[c] = tot / tot.sum() * 1e6
amb = pd.Series(np.max(np.vstack(list(amb_cpm.values())), 0), index=pc.var.gene_ids.values)
ev["epi_plasma_max_cpm"] = ev.gene_id.map(amb).fillna(0)
ev["ambient"] = (ev.epi_plasma_max_cpm >= 50) & (ev.epi_plasma_max_cpm / (ev.focus_max_cpm.fillna(0) + 1) >= 3)
for c in ["s_de", "s_state", "s_lr"]:
    ev.loc[ev.ambient, c] = 0.0
print("ambient-flagged genes:", int(ev.ambient.sum()))

# data: best of replicated DE, disease-state marker, ligand-receptor
ev["s_de"] = ev.s_de.fillna(0)
ev["s_data"] = np.maximum.reduce([ev.s_de, ev.s_state.clip(0, 1), 0.8 * ev.s_lr])
ev["data_source"] = np.select([ev.s_data == 0, ev.s_data == ev.s_de, ev.s_data == ev.s_state.clip(0, 1)],
                              ["", "DE", "state"], "L-R")
ev["cd_up"] = ((ev.s_de > 0) & (ev.de_best_lfc.fillna(0) > 0)) | (ev.s_state > 0) | (ev.s_lr > 0)
ev["expr_cpm"] = ev.focus_max_cpm.fillna(0)

if IBD:
    # UC colon single-cell (Smillie 2019; fibroblast subsets + macrophages/monocytes) and IBD TaMMA bulk biopsies
    uc = pd.read_csv("results/uc/features_uc.csv")
    uc["uc_focus_max_cpm"] = uc.filter(like="uc_cpm_I|").max(1)
    uc = uc[["gene_id", "s_de_uc", "uc_de_up", "uc_de_best_group", "s_state_uc", "uc_state_label", "uc_focus_max_cpm"]]
    bk = pd.read_csv("results/tamma/tamma_ibd_bulk.csv")[["gene_id", "cd_ileum_z", "cd_colon_z", "uc_z", "bulk_up_n"]]
    ev = ev.merge(uc, on="gene_id", how="left").merge(bk, on="gene_id", how="left")
    for c in ["s_de_uc", "s_state_uc", "uc_focus_max_cpm", "bulk_up_n"]:
        ev[c] = ev[c].fillna(0)
    ev["uc_de_up"] = ev.uc_de_up.fillna(False).astype(bool)
    ev.loc[ev.ambient, ["s_de_uc", "s_state_uc"]] = 0.0          # same ambient guard as the CD signals
    ev["s_data_cd"] = ev.s_data
    # UC DE counts only when the gene RISES in UC (inhibitor logic; the CD channel keeps v1's behaviour)
    ev["s_data_uc"] = np.maximum(ev.s_de_uc * ev.uc_de_up, ev.s_state_uc.clip(0, 1))
    ev["uc_up"] = ev.uc_de_up | (ev.s_state_uc > 0)
    # best single-cell signal from either disease (UC at 0.9: external cohort, colon not ileum), scaled by
    # how many independent bulk contrasts agree (0-3 of CD ileum / CD colon / UC; Stouffer z >= 3),
    # plus a bonus when the gene rises in BOTH diseases' focus cells
    ev["s_data"] = (np.maximum(ev.s_data_cd, 0.9 * ev.s_data_uc) * (0.8 + 0.2 * ev.bulk_up_n / 3) +
                    0.1 * (ev.cd_up & ev.uc_up)).clip(0, 1)
    ev["data_source"] = np.where(ev.s_data == 0, "", np.where(ev.s_data_cd >= 0.9 * ev.s_data_uc,
                                 ev.data_source.where(ev.data_source != "", "DE"), "UC"))
    ev["expr_cpm"] = np.maximum(ev.expr_cpm, ev.uc_focus_max_cpm)
    print("IBD data channel: genes with CD signal", int((ev.s_data_cd > 0).sum()), "| UC signal",
          int((ev.s_data_uc > 0).sum()), "| both up", int((ev.cd_up & ev.uc_up).sum()),
          "| bulk-supported (>=2 contrasts)", int((ev.bulk_up_n >= 2).sum()))

# ---------------- filters / penalties ----------------
HOUSEKEEPING = {"B2M", "ACTB", "ACTG1", "GAPDH", "TMSB4X", "TMSB10", "FTL", "FTH1", "UBC", "UBB", "EEF1A1",
                "TPT1", "MYL6", "PPIA", "HLA-A", "HLA-B", "HLA-C", "CALM1", "CALM2", "CALM3", "HSP90AA1"}
WORSENED = {"IL17A", "IL17RA", "IL17F"}             # blockade worsened Crohn's
INEFFECTIVE = {"IFNG", "CTLA4"}                      # fontolizumab, abatacept: no efficacy in CD
NSAID = {"PTGS1", "PTGS2"}
ev["excluded"] = ev.excluded.fillna(False).astype(bool) | ev.gene.isin(HOUSEKEEPING | WORSENED) | \
    ev.gene.astype(str).str.match(r"^(HLA-|HSP[AB]?\d)")
if not KEEP_NSAID:
    ev.loc[ev.gene.isin(NSAID), "excluded"] = True
pen = np.ones(len(ev))
pen[ev.gene.isin(INEFFECTIVE).values] = 0.6
unexpr = (ev.expr_cpm < 1) & (ev.s_clin < 0.6) & (ev.s_gen < 0.5)
pen[unexpr.values] *= 0.5

# ---------------- score + tiers ----------------
W = dict(s_gen=0.22, s_clin=0.25, s_exp=0.08, s_data=0.20, ot_overall=0.10, s_expr=0.05, s_tract=0.05,
         ot_literature=0.05)
ev["s_expr"] = ev.s_expr.fillna(0); ev["ot_literature"] = ev.ot_literature.fillna(0)
ev["ot_overall"] = ev.ot_overall.fillna(0)
ev["evidence"] = sum(ev[k] * w for k, w in W.items()) * pen
ev["tier"] = 3
expr10 = ev.expr_cpm >= 10
ev.loc[(ev.s_gen >= 0.5) & (ev.s_data > 0), "tier"] = 2                                # genetics + dysregulated here
ev.loc[(ev.ot_genetic_association.fillna(0) >= 0.6) & expr10, "tier"] = 2              # strong genetics + expressed
ev.loc[(ev.s_clin >= 0.4) & (ev.s_clin < 0.8), "tier"] = 2
ev.loc[ev.s_clin >= 0.8, "tier"] = 1
ev["final"] = ev.evidence + (ev.tier == 1) * 1.0 + (ev.tier == 2) * 0.5 + \
    (ev.tier == 2) * (0.1 * expr10 + 0.3 * ev.s_data)  # tier-2 genes with support in our cells first
ev["axis"] = ev.gene.map(GENE2AXIS).fillna("other")
ev["direction"] = np.where(ev.gene.isin(NEEDS_ACTIVATION), "ACTIVATE", "inhibit")
ev.to_csv(f"{OUT}/evidence_v1.csv", index=False)

# ---------------- selection: tiers 1-2 with diversity cap, then reserved discovery slots ----------------
N, N_DISC, N_2A, CAP = 100, 15, 40, 10
pool = ev[~ev.excluded & ev.gene.notna()].sort_values("final", ascending=False).drop_duplicates("gene")
# tier 2a = clinical-stage (s_clin 0.4-0.8) with some support in this tissue; 2b = genetics + data
support = (pool.s_data > 0) | (pool.expr_cpm >= 10) | (pool.s_gen >= 0.3)
pool["subtier"] = np.select([pool.tier == 1, (pool.tier == 2) & (pool.s_clin >= 0.4) & support, pool.tier == 2],
                            ["1", "2a", "2b"], "3")
picked, counts = [], {}


def take(rows, limit):
    for _, r in rows.iterrows():
        if len(picked) >= limit:
            return
        if r.gene in picked or (r.axis != "other" and counts.get(r.axis, 0) >= CAP):
            continue
        picked.append(r.gene); counts[r.axis] = counts.get(r.axis, 0) + 1


take(pool[pool.subtier == "1"], N - N_DISC)
take(pool[pool.subtier == "2a"], min(N - N_DISC, len(picked) + N_2A))
pool["key2b"] = (0.35 * pool.s_gen + 0.25 * pool.ot_genetic_association.fillna(0) + 0.15 * pool.s_data +
                 0.25 * pool.ot_overall)  # genetics first within 2b; continuous OT scores break ties
take(pool[pool.subtier == "2b"].sort_values("key2b", ascending=False), N - N_DISC)
# discovery: strongest IBDverse signal among the rest, must be tractable and expressed in focus cells
up = (pool.data_source != "DE") | (pool.de_best_lfc > 0)  # inhibitor logic: discovery genes must rise in disease
if IBD:  # rise in either disease, and be replicated: up in both diseases' focus cells, or >= 2 bulk contrasts
    up = (pool.cd_up | pool.uc_up) & ((pool.cd_up & pool.uc_up) | (pool.bulk_up_n >= 2))
disc = pool[~pool.gene.isin(picked) & (pool.tier == 3) & (pool.s_data > 0) & up & (pool.s_tract >= 0.4) &
            (pool.expr_cpm >= 10)].copy()
st_best = np.maximum(disc.s_state, disc.s_state_uc) if IBD else disc.s_state
disc["disc_score"] = (disc.s_data + 0.3 * st_best + 0.2 * disc.s_lr + 0.2 * disc.s_exp + 0.3 * disc.ot_overall +
                      0.2 * disc.s_tract)
for _, r in disc.sort_values("disc_score", ascending=False).iterrows():
    if len(picked) == N:
        break
    if r.axis != "other" and counts.get(r.axis, 0) >= CAP:
        continue
    picked.append(r.gene); counts[r.axis] = counts.get(r.axis, 0) + 1
top = pool.set_index("gene").loc[picked].reset_index()
top.insert(0, "rank", range(1, len(top) + 1))
cols = ["rank", "gene", "gene_id", "tier", "subtier", "final", "s_gen", "s_clin", "s_exp", "s_data", "data_source",
        "de_best_label", "state_best_label", "lr_best_pair", "s_tract", "focus_max_cpm", "axis", "direction"]
if IBD:
    cols[cols.index("s_data") + 1:cols.index("s_data") + 1] = ["s_data_cd", "s_data_uc", "cd_up", "uc_up", "bulk_up_n"]
    cols += ["uc_de_best_group", "uc_state_label", "cd_ileum_z", "cd_colon_z", "uc_z"]
top[cols].to_csv(f"{OUT}/ranking_v1_top100.csv", index=False)
top[["rank", "gene"]].to_csv(f"{SUB}.csv", index=False)
top[cols].to_csv(f"{SUB}_annotated.csv", index=False)
assert len(top) == N and top.gene.is_unique

# ---------------- internal benchmark ----------------
def gold():
    pin = set(pd.read_csv(f"{REF}/pinnacle_ibd_positives_136_raw.tsv", sep="\t").gene_symbol)
    neg = set(pd.read_csv(f"{REF}/pinnacle_ibd_negatives_1377.tsv", sep="\t").iloc[:, 0])
    t12 = set(cp.loc[cp.tier <= 2, "gene_symbol"])
    cur = set(pd.read_csv(f"{PRI}/ibd_clinical_targets_curated.csv").symbol)
    colocg = {k for k, v in coloc.items() if v >= 0.8}
    return dict(PINNACLE136=pin, OT_tier12=t12, curated34=cur, krzak45=k45, coloc_pph4_08=colocg), neg

G, NEG = gold()
data_only = ev[~ev.excluded].sort_values("s_data", ascending=False).drop_duplicates("gene").gene.head(100).tolist()
runs = {"DE_baseline": pd.read_csv("results/baseline_de_top100.csv").gene.tolist(),
        "v1_data_only": data_only,
        "composite_v0": pd.read_csv("results/composite_v0_top100.csv").gene.tolist(),
        "teammate_v0": pd.read_csv("outputs/submission_v0.csv").gene_symbol.tolist()}
if IBD and os.path.exists("results/v1/ranking_v1_top100.csv"):
    runs["v1 (CD data only)"] = pd.read_csv("results/v1/ranking_v1_top100.csv").gene.tolist()
for f, name in [("outputs/submission_v3.csv", "team_v3")]:
    if os.path.exists(f):
        s = pd.read_csv(f); runs[name] = s[s.columns[1]].tolist()
runs[("v1_ibd" if IBD else "v1") + ("_keepNSAID" if KEEP_NSAID else "")] = picked
rows = []
for name, lst in runs.items():
    r = {"ranking": name}
    for gname, gs in G.items():
        r[f"{gname}@25"] = len(set(lst[:25]) & gs); r[f"{gname}@100"] = len(set(lst[:100]) & gs)
    r["PINNACLE_neg@100"] = len(set(lst) & NEG)
    r["n_axes"] = len({GENE2AXIS[x] for x in lst if x in GENE2AXIS})
    rows.append(r)
B = pd.DataFrame(rows).set_index("ranking")
B.to_csv(f"{OUT}/benchmark_v1{'_keepNSAID' if KEEP_NSAID else ''}.csv")
print("\n== benchmark (gold-set hits; sizes:", {k: len(v) for k, v in G.items()}, ")")
print(B.to_string())
print("\ntier counts in top 100:", top.tier.value_counts().sort_index().to_dict())
print("axis counts:", top.axis.value_counts().to_dict())
print("\n== v1 top 100")
for t in ("1", "2a", "2b", "3"):
    print(f"tier {t}:", ", ".join(top.loc[top.subtier == t, "gene"]))
print("\nactivate-not-inhibit in list:", ", ".join(top.loc[top.direction == "ACTIVATE", "gene"]))

key = ["NOD2", "ATG16L1", "CARD9", "IRGM", "OSM", "OSMR", "TREM1", "IL1B", "STAT1", "CXCL9", "SPP1", "IL1RL2", "TNFRSF25", "IL6", "NLRP3", "GPR84",
       "CXCL10", "FFAR2", "IL22", "TGFBR1", "IL13", "IMPDH2", "PTGS2"]
pos = {g: (picked.index(g) + 1 if g in picked else None) for g in key}
print("\nkey gene ranks:", pos)
