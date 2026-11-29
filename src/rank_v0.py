#!/usr/bin/env python3
"""v0 ranking: evidence + the atlas authors' own DE. No GPU, no atlas load.

Produces a submittable top-100 immediately, as insurance.

    python src/rank_v0.py
"""
from __future__ import annotations
import re
import pathlib
import pandas as pd
import numpy as np

R = pathlib.Path(__file__).resolve().parent.parent
REF = R / "data/reference"
OUT = R / "outputs"
(OUT / "v0_scores").mkdir(parents=True, exist_ok=True)

FOCUS_SUPPL = [  # supplementary-table names, R >= 0.5 only
    "Macrophages ITGA4+", "Macrophages CD163++", "Macrophages CD163+",
    "Monocytes S100A8/9+", "Fibroblasts",
]

EXCLUDE = re.compile(
    r"^(MT-|MT[A-Z]*\d|RPL\d|RPS\d|MRPL|MRPS|HSP[AB]?\d|H1-|H2A|H2B|H3-|H4-"
    r"|IGH[VDJGAMEC]|IGK[VJC]|IGL[VJC]|TRBV|TRAV|TRGV|TRDV|LINC\d|MIR\d"
    r"|^AC\d{6}|^AL\d{6}|^AP\d{6}|^Z\d{5})", re.I)
EXCLUDE_EXACT = {"MALAT1", "NEAT1", "XIST", "B2M", "ACTB", "GAPDH"}

# loss-of-function causes disease -> a drug must ACTIVATE, not block
NEEDS_ACTIVATION = {
    "IL10", "IL10RA", "IL10RB", "NOD2", "XIAP", "TNFAIP3", "NCF4", "NCF2",
    "CYBB", "FOXP3", "LRBA", "CTLA4", "IL2RA", "ADAM17", "TTC7A", "EPCAM",
}

AXES = {  # coarse pathway axes, for the diversity cap
    "IL1": "IL1A IL1B IL1R1 IL1RN IL18 IL18RAP NLRP3 CASP1 IL36R",
    "TNF": "TNF TNFRSF1A TNFRSF1B TNFAIP3 TNFSF15 TNFSF14 TNFRSF14 TNFRSF25",
    "IL23_Th17": "IL23A IL23R IL12A IL12B IL17A IL17RA RORC STAT3 TYK2",
    "JAK_STAT": "JAK1 JAK2 JAK3 STAT1 STAT2 STAT4 PTPN2 PTPN22",
    "gp130_IL6_OSM": "IL6 IL6R IL6ST OSM OSMR IL11 IL11RA LIF LIFR",
    "integrin": "ITGA4 ITGB7 ITGB1 ITGAL ITGAV MADCAM1 ICAM1 VCAM1",
    "chemokine": "CCR2 CCL2 CCL7 CCR9 CCL25 CXCR1 CXCR2 CXCR3 CXCL9 CXCL10 "
                 "CXCL5 CXCL8 ACKR1 CCR1 CCR7 CCL19 CCL21",
    "innate": "NOD2 ATG16L1 IRGM LRRK2 CARD9 NCF4 PTAFR SLAMF8 TREM1 PLCG2 "
              "CD14 TLR2 TLR9 IFIH1",
    "fibrosis": "TGFB1 SMAD3 SMAD7 TWIST1 LRRC15 FAP PDPN IL13RA2 TNFRSF11B "
                "MMP1 MMP3 MMP9 COL1A1 LOX LOXL1",
    "S1P": "S1PR1 S1PR4 S1PR5",
    "barrier": "FUT2 RNF186 HNF4A CDH1 MST1 PDLIM5 ITLN1 MUC1 GNA12",
    "treg_tcell": "IL2RA IL10 FOXP3 CTLA4 CD80 CD86 TAGAP BACH2 CARMIL2 PTPN22",
    "eicosanoid": "PTGS1 PTGS2 ALOX5 PTGIR PTGER4 PPARG PPARA",
    "epigenetic": "HDAC3 HDAC4 HDAC7 SIRT1 PRDM1 GLI3 ETV4 BRD4",
}
GENE2AXIS: dict[str, str] = {}
for ax, s in AXES.items():
    for g in s.split():
        GENE2AXIS.setdefault(g, ax)


def excluded(sym: str) -> bool:
    # bare Ensembl IDs are unnamed loci from the genetics table: not submittable
    return (bool(EXCLUDE.match(sym)) or sym in EXCLUDE_EXACT or sym.endswith("-1")
            or sym.startswith("ENSG"))


def norm(s: pd.Series) -> pd.Series:
    """Rank-normalise to [0,1]; all-equal -> 0.5."""
    if s.nunique() <= 1:
        return pd.Series(0.5, index=s.index)
    return s.rank(pct=True)


def main() -> None:
    ch: dict[str, pd.Series] = {}

    # --- clinical precedence -------------------------------------------------
    cp = pd.read_csv(REF / "opentargets_ibd_clinical_precedence.csv")
    cp["clinical_precedence_score"] = pd.to_numeric(
        cp["clinical_precedence_score"], errors="coerce").fillna(1.0)
    ch["clinical"] = cp.groupby("gene_symbol")["clinical_precedence_score"].max()
    print(f"clinical precedence : {len(ch['clinical']):>5} genes")

    # --- genetics: 419 colocalising effector genes ---------------------------
    g = pd.read_csv(REF / "alegbe_nature2026_table2_419_effector_genes.tsv", sep="\t")
    rows = []
    for _, r in g.iterrows():
        syms = [x.strip() for x in str(r["symbol"]).split(",")]
        pps = [x.strip() for x in str(r["max_PPH4"]).split(",")]
        for s, p in zip(syms, pps):
            try:
                rows.append((s, float(p)))
            except ValueError:
                pass
    gen = pd.DataFrame(rows, columns=["gene_symbol", "pph4"])
    ch["genetics"] = gen.groupby("gene_symbol")["pph4"].max()
    print(f"genetics (coloc)    : {len(ch['genetics']):>5} genes")

    # --- 45 curated high-confidence IBD effector genes -----------------------
    c45 = pd.read_csv(REF / "krzak_45_ibd_effector_genes.csv")
    ch["curated45"] = pd.Series(1.0, index=c45["gene_symbol"].unique())
    print(f"curated 45          : {len(ch['curated45']):>5} genes")

    # --- PINNACLE phase-2+ targets -------------------------------------------
    pin = pd.read_csv(REF / "pinnacle_ibd_positives_136_raw.tsv", sep="\t")
    ch["pinnacle"] = pd.Series(1.0, index=pin["gene_symbol"].unique())
    print(f"pinnacle 136        : {len(ch['pinnacle']):>5} genes")

    # --- the atlas authors' own DE, focus cell types only --------------------
    dge = pd.read_excel(REF / "krzak_natgenet2026_table4_DGE.xlsx",
                        sheet_name="no_CD_uninflamed-disease")
    d = dge[dge["manual_annotation"].isin(FOCUS_SUPPL)].copy()
    d = d[d["significant"].astype(str).str.lower().isin(["true", "1", "yes"])]
    d["eff"] = d["log2fc"].abs() * -np.log10(
        d["qvalue_bh_allcelltypes"].clip(lower=1e-300))
    ch["de"] = d.groupby("gene_symbol")["eff"].max()
    print(f"DE (focus, R>=0.5)  : {len(ch['de']):>5} genes  "
          f"from {d['manual_annotation'].nunique()} cell types")

    # --- fuse -----------------------------------------------------------------
    W = {"clinical": 3.0, "genetics": 2.5, "curated45": 2.0,
         "pinnacle": 2.0, "de": 1.5}
    allg = sorted(set().union(*[set(s.index) for s in ch.values()]))
    M = pd.DataFrame(index=allg)
    for k, s in ch.items():
        M[k] = norm(s).reindex(allg)
        (OUT / "v0_scores").joinpath(f"{k}.parquet").write_bytes(
            s.rename("score").rename_axis("gene_symbol").reset_index()
             .to_parquet(index=False))
    present = M.notna()
    M = M.fillna(0.0)
    M["score"] = sum(M[k] * w for k, w in W.items())
    M["n_channels"] = present.sum(axis=1)
    M["axis"] = [GENE2AXIS.get(x, "other") for x in M.index]
    M["direction"] = np.where(M.index.isin(NEEDS_ACTIVATION),
                              "ACTIVATE", "inhibit")

    # --- filter ---------------------------------------------------------------
    before = len(M)
    M = M[~M.index.to_series().map(excluded)]
    print(f"\nfilter              : {before} -> {len(M)} "
          f"({before - len(M)} junk genes dropped)")

    # --- diversity-capped top 100 --------------------------------------------
    M = M.sort_values("score", ascending=False)
    cap, picked, counts = 10, [], {}
    for gsym, row in M.iterrows():
        ax = row["axis"]
        if ax != "other" and counts.get(ax, 0) >= cap:
            continue
        picked.append(gsym)
        counts[ax] = counts.get(ax, 0) + 1
        if len(picked) == 100:
            break

    top = M.loc[picked].reset_index().rename(columns={"index": "gene_symbol"})
    top.insert(0, "rank", range(1, len(top) + 1))

    OUT.mkdir(exist_ok=True)
    top[["rank", "gene_symbol"]].to_csv(OUT / "submission_v0.csv", index=False)
    top.to_csv(OUT / "submission_v0_annotated.csv", index=False)

    print(f"\nwrote {OUT/'submission_v0.csv'} ({len(top)} rows)")
    print(f"      {OUT/'submission_v0_annotated.csv'} (with scores, axis, direction)")
    print("\naxis spread:")
    print(top["axis"].value_counts().to_string())
    print(f"\nneeds ACTIVATION not inhibition: "
          f"{', '.join(top.loc[top.direction=='ACTIVATE','gene_symbol'])}")
    print("\ntop 25:")
    print(top.head(25)[["rank", "gene_symbol", "score", "n_channels", "axis"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
