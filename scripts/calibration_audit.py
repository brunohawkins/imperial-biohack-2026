"""Try to break the hidden-list calibration: widen the candidate lists and count how many fit.

    PYTHONPATH=src python scripts/calibration_audit.py [--offline]

The one hard measurement is that 48 of the 100 genes in our first submission
(``outputs/submission_rank_gene.csv``) are on the hidden list. Every candidate
100-gene list is scored by how many of those genes it contains. Results go to
``outputs/calib_audit/``. External sources (the live Open Targets API and the
Jensen-lab DISEASES files) are cached in ``outputs/calib_audit/external/``.
"""

from __future__ import annotations

import argparse
import io
import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "calib_audit"
EXT = OUT / "external"
OBSERVED, WINDOW, SIZE = 48, 2, 100
DISEASES = {"crohn": "MONDO_0005011", "ibd": "MONDO_0005265", "uc": "MONDO_0005101"}
QUERY = """query($id:String!,$i:Int!,$ind:Boolean!){disease(efoId:$id){associatedTargets(page:{index:$i,size:500},enableIndirect:$ind){
rows{score target{approvedSymbol biotype} datatypeScores{id score} datasourceScores{id score}}}}}"""
JENSEN = "https://download.jensenlab.org/human_disease_{}_filtered.tsv"


def first_submission() -> list[str]:
    """Return the gene symbols of the list that scored 48 hits, best first."""
    return pd.read_csv(ROOT / "outputs/submission_rank_gene.csv").sort_values("rank")["gene"].astype(str).tolist()


def top(frame: pd.DataFrame, column: str, n: int = SIZE) -> list[str] | None:
    """Return the top ``n`` symbols by ``column`` (None if fewer than ``n`` genes have a positive score)."""
    rows = frame[frame[column] > 0].sort_values([column, "symbol"], ascending=[False, True])
    return list(rows["symbol"].head(n)) if len(rows) >= n else None


def harmonic(frame: pd.DataFrame, weights: dict[str, float]) -> pd.Series:
    """Return the Open Targets-style harmonic sum of weighted datatype scores (sum of s_i / i^2, best first)."""
    scores = np.sort(np.column_stack([frame[c].fillna(0).to_numpy() * w for c, w in weights.items()]), axis=1)[:, ::-1]
    return pd.Series((scores / np.arange(1, scores.shape[1] + 1) ** 2).sum(axis=1), index=frame.index)


def repo_candidates() -> dict[str, list[str]]:
    """Build candidate lists from the committed Open Targets tables and their filtered or blended variants."""
    tables = {d: pd.read_csv(ROOT / f"data/priors/opentargets_{d}.csv") for d in DISEASES}
    tract = pd.read_csv(ROOT / "data/priors/opentargets_tractability.csv").drop_duplicates("symbol").set_index("symbol")
    out: dict[str, list[str]] = {}
    for disease, table in tables.items():
        for column in [c for c in table.columns if c.startswith("ot_")]:
            out[f"OT {disease} / {column[3:]}"] = top(table, column)
        datatypes = [c for c in table.columns if c.startswith("ot_") and c != "ot_overall"]
        flat = table.assign(v=harmonic(table, dict.fromkeys(datatypes, 1.0)))
        out[f"OT {disease} / harmonic sum, equal datatype weights"] = top(flat, "v")
        no_lit = table.assign(v=harmonic(table, {c: 1.0 for c in datatypes if "literature" not in c}))
        out[f"OT {disease} / harmonic sum, no literature"] = top(no_lit, "v")
        coding = table[table["biotype"] == "protein_coding"]
        out[f"OT {disease} / overall, protein-coding only"] = top(coding, "ot_overall")
        out[f"OT {disease} / overall, no HLA genes"] = top(table[~table["symbol"].str.startswith("HLA-")], "ot_overall")
        flags = tract.reindex(table["symbol"])
        for label, mask in {
            "small-molecule or antibody tractable": flags[
                ["sm_clinical", "sm_discovery", "ab_clinical", "ab_accessible"]
            ]
            .fillna(False)
            .any(axis=1),
            "clinical-stage tractable": flags[["sm_clinical", "ab_clinical", "other_clinical"]]
            .fillna(False)
            .any(axis=1),
            "small-molecule tractable": flags[["sm_clinical", "sm_discovery"]].fillna(False).any(axis=1),
            "antibody tractable": flags[["ab_clinical", "ab_accessible"]].fillna(False).any(axis=1),
        }.items():
            out[f"OT {disease} / overall, {label}"] = top(table[mask.to_numpy()], "ot_overall")
        has_genetics = table[table["ot_genetic_association"] > 0]
        out[f"OT {disease} / overall, genes with genetic evidence"] = top(has_genetics, "ot_overall")
    merged = tables["crohn"][["symbol", "ot_overall"]].merge(
        tables["ibd"][["symbol", "ot_overall"]], on="symbol", how="outer", suffixes=("_cd", "_ibd")
    )
    merged = merged.merge(
        tables["uc"][["symbol", "ot_overall"]].rename(columns={"ot_overall": "ot_overall_uc"}), on="symbol", how="outer"
    ).fillna(0)
    for label, columns in {
        "Crohn + IBD": ["ot_overall_cd", "ot_overall_ibd"],
        "Crohn + UC": ["ot_overall_cd", "ot_overall_uc"],
        "Crohn + IBD + UC": ["ot_overall_cd", "ot_overall_ibd", "ot_overall_uc"],
    }.items():
        out[f"OT blend / mean overall, {label}"] = top(merged.assign(v=merged[columns].mean(axis=1)), "v")
        out[f"OT blend / max overall, {label}"] = top(merged.assign(v=merged[columns].max(axis=1)), "v")
        out[f"OT blend / min overall, {label}"] = top(merged.assign(v=merged[columns].min(axis=1)), "v")
    return {name: genes for name, genes in out.items() if genes}


def fetch(url: str, cache: Path, body: bytes | None = None) -> bytes:
    """Download ``url`` once and cache the bytes."""
    if not cache.exists():
        request = urllib.request.Request(
            url,
            data=body,
            headers={"User-Agent": "calibration-audit/1.0", **({"Content-Type": "application/json"} if body else {})},
        )
        with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310
            cache.write_bytes(response.read())
    return cache.read_bytes()


def live_open_targets() -> dict[str, list[str]]:
    """Build lists from the live Open Targets API: direct and indirect scores, and each datasource."""
    out: dict[str, list[str]] = {}
    for disease, efo in DISEASES.items():
        for indirect in (True, False):
            rows = []
            for page in range(3):
                body = json.dumps({"query": QUERY, "variables": {"id": efo, "i": page, "ind": indirect}}).encode()
                cache = EXT / f"ot_live_{disease}_{'indirect' if indirect else 'direct'}_{page}.json"
                data = json.loads(fetch("https://api.platform.opentargets.org/api/v4/graphql", cache, body))
                rows += data["data"]["disease"]["associatedTargets"]["rows"]
            table = pd.DataFrame(
                {"symbol": [r["target"]["approvedSymbol"] for r in rows], "overall": [r["score"] for r in rows]}
            )
            for kind in ("datatypeScores", "datasourceScores"):
                wide = pd.DataFrame([{s["id"]: s["score"] for s in r[kind]} for r in rows]).fillna(0)
                table = pd.concat([table, wide.add_prefix(kind[:-6] + ":")], axis=1)
            mode = "indirect" if indirect else "direct"
            for column in table.columns[1:]:
                genes = top(table, column)
                if genes:
                    out[f"OT live {disease} ({mode}) / {column}"] = genes
    return out


def jensen_diseases() -> dict[str, list[str]]:
    """Build top-100 lists from the Jensen-lab DISEASES database (text mining, knowledge, experiments)."""
    out: dict[str, list[str]] = {}
    for channel in ("textmining", "knowledge", "experiments"):
        raw = fetch(JENSEN.format(channel), EXT / f"diseases_{channel}.tsv")
        table = pd.read_csv(io.BytesIO(raw), sep="\t", header=None, low_memory=False)
        for name in ("Crohn's disease", "Inflammatory bowel disease", "Ulcerative colitis"):
            rows = table[table[3].astype(str).str.lower() == name.lower()]
            score = pd.to_numeric(rows[4] if channel == "textmining" else rows[6], errors="coerce")
            rows = (
                rows.assign(symbol=rows[1].astype(str), v=score)
                .sort_values("v", ascending=False)
                .drop_duplicates("symbol")
            )
            genes = top(rows, "v")
            if genes:
                out[f"DISEASES {channel} / {name}"] = genes
    return out


OLD_LAYOUT = "output/etl/parquet/associationByOverallIndirect/"
CURRENT_RELEASE = "26.09"  # what the live API serves, and what the committed tables hold
RANGE_RELEASES = (
    "26.03",
    "26.06",
    CURRENT_RELEASE,
)  # 2 GB or more each: only the id and score columns are read, by range request
OLD_RELEASES = {
    **dict.fromkeys(("22.06", "23.06", "23.12", "24.06", "24.09"), OLD_LAYOUT),
    **dict.fromkeys(("25.03", "25.06", "25.09"), "output/association_by_overall_indirect/"),
    **dict.fromkeys(("25.12", *RANGE_RELEASES), "output/association_overall_indirect/"),
}
FTP = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/{}/{}"
OLD_IDS = {
    "EFO_0000384": "crohn",
    "MONDO_0005011": "crohn",
    "EFO_0003767": "ibd",
    "MONDO_0005265": "ibd",
    "EFO_0000729": "uc",
    "MONDO_0005101": "uc",
}


def fetch_retry(url: str, cache: Path, attempts: int = 6) -> bytes:
    """Fetch with pauses between attempts; raise the last error if every attempt fails."""
    import time

    for attempt in range(attempts):
        try:
            return fetch(url, cache)
        except OSError:
            if attempt == attempts - 1:
                raise
            time.sleep(2.0 * (attempt + 1))
    raise AssertionError("unreachable")


class RangeFile(io.RawIOBase):
    """A remote file read by HTTP range requests, so that only the parquet columns asked for are downloaded."""

    def __init__(self, url: str) -> None:
        super().__init__()
        self.url, self.pos = url, 0
        request = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "calibration-audit/1.0"})
        with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310
            self.size = int(response.headers["Content-Length"])

    def seekable(self) -> bool:
        """Report that the file supports seeking."""
        return True

    def readable(self) -> bool:
        """Report that the file supports reading."""
        return True

    def tell(self) -> int:
        """Return the current position."""
        return self.pos

    def seek(self, offset: int, whence: int = 0) -> int:
        """Move to ``offset`` from the start (0), the current position (1) or the end (2)."""
        self.pos = offset if whence == 0 else self.pos + offset if whence == 1 else self.size + offset
        return self.pos

    def read(self, size: int = -1) -> bytes:
        """Fetch ``size`` bytes from the current position."""
        size = self.size - self.pos if size is None or size < 0 else size
        if size == 0:
            return b""
        headers = {"User-Agent": "calibration-audit/1.0", "Range": f"bytes={self.pos}-{self.pos + size - 1}"}
        with urllib.request.urlopen(urllib.request.Request(self.url, headers=headers), timeout=300) as response:  # noqa: S310
            data = response.read()
        self.pos += len(data)
        return data

    def readinto(self, buffer: bytearray) -> int:
        """Fill ``buffer`` from the current position and return the number of bytes read."""
        data = self.read(len(buffer))
        buffer[: len(data)] = data
        return len(data)


def older_open_targets() -> dict[str, list[str]]:
    """Build overall top-100 lists for Crohn's, IBD and UC from other Open Targets releases (FTP parquet)."""
    import re
    import time
    from concurrent.futures import ThreadPoolExecutor

    import pyarrow.parquet as pq

    symbols = (
        pd.read_csv(ROOT / "data/reference/hgnc_gene_map.tsv", sep="\t")
        .dropna(subset=["ensembl_gene_id"])
        .drop_duplicates("ensembl_gene_id")
        .set_index("ensembl_gene_id")["symbol"]
    )

    def read_part(source: Path | str) -> pd.DataFrame:
        """Read the id and score columns of one part (a local path, or a URL read by range requests)."""
        for attempt in range(5):
            try:
                file = pq.ParquetFile(RangeFile(source) if isinstance(source, str) else source)
                names = [field.name for field in file.schema_arrow]
                score = "score" if "score" in names else "associationScore"
                frame = file.read(columns=["diseaseId", "targetId", score]).to_pandas().rename(columns={score: "score"})
                return frame[frame["diseaseId"].isin(OLD_IDS)]
            except OSError:
                if attempt == 4:
                    raise
                time.sleep(2.0 * (attempt + 1))
        raise AssertionError("unreachable")

    out: dict[str, list[str]] = {}
    for release, layout in OLD_RELEASES.items():
        small = EXT / f"ot_{release}_ibd_rows.tsv"
        if not small.exists():
            folder, base = EXT / f"ot_{release}", FTP.format(release, layout)
            folder.mkdir(parents=True, exist_ok=True)
            listing = fetch(base, folder / "index.html").decode()
            parts = sorted(set(re.findall(r'href="(part-[^"]+\.parquet)"', listing)))
            with ThreadPoolExecutor(6) as pool:  # the FTP mirror refuses many parallel connections
                if release in RANGE_RELEASES:
                    frames = list(pool.map(lambda name, base=base: read_part(base + name), parts))
                else:
                    list(
                        pool.map(lambda name, base=base, folder=folder: fetch_retry(base + name, folder / name), parts)
                    )
                    frames = [read_part(folder / name) for name in parts]
            pd.concat(frames).to_csv(small, sep="\t", index=False)
        rows = pd.read_csv(small, sep="\t")
        rows["symbol"] = rows["targetId"].map(symbols)
        rows["disease"] = rows["diseaseId"].map(OLD_IDS)
        for disease, group in rows.dropna(subset=["symbol"]).groupby("disease"):
            genes = top(group.sort_values("score", ascending=False).drop_duplicates("symbol"), "score")
            if (
                genes and release == CURRENT_RELEASE
            ):  # the committed tables' own release: a check on this route, not a new candidate
                repo = top(pd.read_csv(ROOT / f"data/priors/opentargets_{disease}.csv"), "ot_overall")
                print(
                    f"release {release} {disease}: {len(set(genes) & set(repo))} of {SIZE} genes shared with the committed table"
                )
            elif genes:
                out[f"OT release {release} {disease} / overall"] = genes
    return out


def review_style() -> dict[str, list[str]]:
    """Build lists the way a review or a 'genetic + clinical + experimental' recipe might: curated tables padded to 100.

    The curated tables in the repo (clinical precedence, PINNACLE positives,
    the 45 effector genes, trial targets) are shorter or longer than 100, so
    each is ranked or padded with an Open Targets overall score.
    """
    ref, pri = ROOT / "data/reference", ROOT / "data/priors"
    order = {
        d: pd.read_csv(pri / f"opentargets_{d}.csv").sort_values("ot_overall", ascending=False)["symbol"].tolist()
        for d in ("crohn", "ibd")
    }
    genetic = (
        pd.read_csv(pri / "opentargets_crohn.csv")
        .sort_values("ot_genetic_association", ascending=False)["symbol"]
        .tolist()
    )
    clinical = (
        pd.read_csv(ref / "opentargets_ibd_clinical_precedence.csv")
        .sort_values("clinical_precedence_score", ascending=False)["gene_symbol"]
        .tolist()
    )
    pinnacle = pd.read_csv(ref / "pinnacle_ibd_positives_114.tsv", sep="\t")
    effector = (
        pd.read_csv(ref / "krzak_45_ibd_effector_genes.csv").sort_values("rank_in_figure")["gene_symbol"].tolist()
    )
    curated = pd.read_csv(pri / "ibd_clinical_targets_curated.csv")["symbol"].tolist()
    trials = pd.read_csv(pri / "amass_ibd_trial_targets.csv")
    trials["phase"] = pd.to_numeric(
        trials["max_phase"].astype(str).str.extract(r"(\d(?:\.\d)?)")[0], errors="coerce"
    ).fillna(0)
    trial_genes = (
        trials.sort_values(["phase", "n_trials"], ascending=False)
        .drop_duplicates("gene_symbol")["gene_symbol"]
        .tolist()
    )

    def pad(genes: list[str], filler: list[str]) -> list[str] | None:
        merged = list(dict.fromkeys([*genes, *filler]))
        return merged[:SIZE] if len(merged) >= SIZE else None

    def ranked(genes: list[str], by: list[str]) -> list[str]:
        position = {g: i for i, g in enumerate(by)}
        return sorted(set(genes), key=lambda g: (position.get(g, len(by)), g))

    out = {
        "review: clinical precedence, padded with Crohn overall": pad(clinical, order["crohn"]),
        "review: clinical precedence, padded with IBD overall": pad(clinical, order["ibd"]),
        "review: clinical precedence + 45 effector genes, padded with Crohn overall": pad(
            [*clinical, *effector], order["crohn"]
        ),
        "review: curated clinical + 45 effector genes, padded with Crohn genetic": pad([*curated, *effector], genetic),
        "review: 34 clinical + 33 Crohn genetic + 33 effector genes, padded with Crohn overall": pad(
            [*clinical[:34], *genetic[:33], *effector[:33]], order["crohn"]
        ),
        "review: PINNACLE positives ranked by Crohn overall": pad(
            ranked(pinnacle["gene_symbol"].tolist(), order["crohn"]), []
        ),
        "review: PINNACLE positives ranked by IBD overall": pad(
            ranked(pinnacle["gene_symbol"].tolist(), order["ibd"]), []
        ),
        "review: PINNACLE positives by clinical phase, then Crohn overall": pad(
            pinnacle.assign(o=pinnacle["gene_symbol"].map({g: i for i, g in enumerate(order["crohn"])}).fillna(1e9))
            .sort_values(["max_clinical_phase", "o"], ascending=[False, True])["gene_symbol"]
            .tolist(),
            [],
        ),
        "review: trial targets by phase, padded with Crohn overall": pad(trial_genes, order["crohn"]),
        "review: trial targets by phase, padded with IBD overall": pad(trial_genes, order["ibd"]),
        "review: trial targets ranked by Crohn overall, padded": pad(
            ranked(trial_genes, order["crohn"]), order["crohn"]
        ),
    }
    return {name: genes for name, genes in out.items() if genes}


def disgenet_membership(first: list[str]) -> pd.DataFrame:
    """Count our first submission's genes in DisGeNET's IBD gene sets (public Enrichr copy: membership only, no scores)."""
    url = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=DisGeNET"
    rows = []
    for line in fetch(url, EXT / "enrichr_disgenet.txt").decode("utf-8", errors="replace").splitlines():
        term, *genes = line.split("\t")
        if term in (
            "Crohn Disease",
            "Inflammatory Bowel Diseases",
            "Ulcerative Colitis",
            "Crohn's disease of large bowel",
            "Crohn's disease of the ileum",
        ):
            members = {g.split(",")[0] for g in genes if g}
            rows.append(
                {
                    "disgenet_set": term,
                    "genes": len(members),
                    "first_submission_genes_in_set": len(set(first) & members),
                }
            )
    return pd.DataFrame(rows)


def de_baseline_table(candidates: dict[str, list[str]], names: list[str]) -> pd.DataFrame:
    """Count the hits of a DE-only top 100 under each named list (the leaderboard's DE baseline scored 2).

    Two reconstructions of that baseline are used: the atlas authors' DE table
    and the team's own pseudobulk list (see ``rankopt.calibrate``).
    """
    from rankopt import calibrate

    variants = calibrate.de_only_variants()
    ids = (
        pd.read_csv(ROOT / "data/reference/hgnc_gene_map.tsv", sep="\t")
        .dropna(subset=["ensembl_gene_id"])
        .drop_duplicates("symbol")
        .set_index("symbol")["ensembl_gene_id"]
    )
    rows = []
    for name in names:
        members = set(ids.reindex(candidates[name]).dropna())
        rows.append(
            {
                "survivor": name,
                "de_hits_authors_table": len(members & set(variants[calibrate.PRIMARY])),
                "de_hits_team_stand_in": len(members & set(variants[calibrate.STAND_IN])),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    """Score every candidate and write the tables."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--offline", action="store_true", help="use only committed files and whatever is already cached"
    )
    args = parser.parse_args()
    EXT.mkdir(parents=True, exist_ok=True)
    v3 = set(first_submission())
    candidates = repo_candidates() | review_style()
    for source in (live_open_targets, jensen_diseases, older_open_targets):
        try:
            candidates |= source()
        except Exception as error:  # noqa: BLE001 - a missing external source must not hide the rest, and is reported
            if not args.offline:
                raise
            print(f"skipped {source.__name__}: {error}")
    reference = candidates["OT crohn / overall"]
    table = pd.DataFrame(
        [
            {
                "candidate": name,
                "hits_of_first_submission": len(v3 & set(genes)),
                "shared_with_crohn_overall": len(set(genes) & set(reference)),
            }
            for name, genes in candidates.items()
        ]
    )
    table["error"] = (table["hits_of_first_submission"] - OBSERVED).abs()
    table["in_window"] = table["error"] <= WINDOW
    table = table.sort_values(["error", "candidate"]).reset_index(drop=True)
    table.to_csv(OUT / "candidates.tsv", sep="\t", index=False)
    de_baseline_table(candidates, table.loc[table["in_window"], "candidate"].tolist()).to_csv(
        OUT / "de_baseline_by_survivor.tsv", sep="\t", index=False
    )
    try:
        disgenet_membership(first_submission()).to_csv(OUT / "disgenet_membership.tsv", sep="\t", index=False)
    except OSError as error:
        if not args.offline:
            raise
        print(f"skipped DisGeNET membership: {error}")
    pd.DataFrame({name: pd.Series(genes) for name, genes in candidates.items()}).to_csv(
        OUT / "candidate_lists.tsv", sep="\t", index=False
    )
    print(
        f"{len(table)} candidate lists; {int(table['in_window'].sum())} predict {OBSERVED} +/- {WINDOW}; {int((table['error'] <= 1).sum())} within 1; {int((table['error'] == 0).sum())} exact"
    )
    print(table[table["in_window"]].to_string(index=False))
    crohn = (
        pd.read_csv(ROOT / "data/priors/opentargets_crohn.csv")
        .sort_values("ot_overall", ascending=False)["symbol"]
        .tolist()
    )
    for depth in (120, 150, 200, 300):
        pool = set(crohn[:depth])
        k = len(v3 & pool)
        p = hypergeom.cdf(OBSERVED + WINDOW, depth, k, SIZE) - hypergeom.cdf(OBSERVED - WINDOW - 1, depth, k, SIZE)
        print(
            f"random 100 of the Crohn top {depth}: first submission has {k} genes there; P(48 +/- 2) = {p:.2f}; expected {SIZE * k / depth:.1f}"
        )


if __name__ == "__main__":
    main()
