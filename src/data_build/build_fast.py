"""Fast UCSC dense exprMatrix.tsv.gz (genes x cells raw counts) -> h5ad on union gene axis.
Parses each gene line with np.fromstring (C speed) and assembles CSC directly.
Usage: build_fast.py <exprMatrix.tsv.gz> <meta.txt> <union_genes.txt> <comp> <out.h5ad> [expected_nnz]
"""
import sys, os, gzip, time, warnings, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
warnings.filterwarnings("ignore")

mtx, metap, unionf, comp, out = sys.argv[1:6]
exp_nnz = int(sys.argv[6]) if len(sys.argv) > 6 else None
union = pd.read_csv(unionf, header=None)[0].astype(str).values
upos = {g: i for i, g in enumerate(union)}

t0 = time.time()
fh = gzip.open(mtx, "rt")
barcodes = fh.readline().rstrip("\n").split("\t")[1:]
ncell = len(barcodes)
print(f"[{comp}] cells={ncell} union_genes={len(union)}", flush=True)

per_gene = [None] * len(union)
ngene = 0; nnz = 0
for line in fh:
    i = line.index("\t")
    g = line[:i]
    v = np.fromstring(line[i+1:], dtype=np.int32, sep="\t")
    if v.shape[0] != ncell:
        raise SystemExit(f"[{comp}] FATAL ragged line at gene {g}: {v.shape[0]} != {ncell}")
    j = upos.get(g)
    if j is None:
        raise SystemExit(f"[{comp}] FATAL gene {g} not in union")
    nz = np.nonzero(v)[0]
    per_gene[j] = (nz.astype(np.int32), v[nz].astype(np.float32))
    ngene += 1; nnz += nz.shape[0]
    if ngene % 4000 == 0:
        print(f"[{comp}] genes={ngene} nnz={nnz} t={time.time()-t0:.0f}s", flush=True)
fh.close()
print(f"[{comp}] parsed genes={ngene} nnz={nnz} t={time.time()-t0:.0f}s", flush=True)
if exp_nnz is not None:
    print(f"[{comp}] nnz vs SCP mtx header {exp_nnz}: MATCH={nnz == exp_nnz}", flush=True)

lens = np.array([0 if p is None else p[0].shape[0] for p in per_gene], dtype=np.int64)
indptr = np.zeros(len(union) + 1, dtype=np.int64); np.cumsum(lens, out=indptr[1:])
indices = np.empty(nnz, dtype=np.int32); data = np.empty(nnz, dtype=np.float32)
for j, p in enumerate(per_gene):
    if p is not None:
        s, e = indptr[j], indptr[j + 1]
        indices[s:e] = p[0]; data[s:e] = p[1]
        per_gene[j] = None
del per_gene
X = sp.csc_matrix((data, indices, indptr), shape=(ncell, len(union))).tocsr()
del data, indices, indptr
print(f"[{comp}] csr {X.shape} nnz={X.nnz} t={time.time()-t0:.0f}s", flush=True)

meta = pd.read_csv(metap, sep="\t", skiprows=[1], index_col=0)
obs = meta.reindex(pd.Index(barcodes))
print(f"[{comp}] metadata matched {int(obs['Cluster'].notna().sum())}/{ncell}", flush=True)
obs["compartment"] = comp
obs["disease"] = np.where(obs["Health"].values == "Healthy", "normal", "ulcerative colitis")
for c in ["Cluster", "Subject", "Health", "Location", "Sample", "compartment", "disease"]:
    obs[c] = obs[c].astype("category")

A = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(union, name="gene_symbol")))
A.uns["source"] = "UCSC Cell Browser human-colon (mirror of Broad SCP259; Smillie et al. Cell 2019)"
A.uns["X_is"] = "raw UMI counts"
A.write_h5ad(out, compression="gzip")
print(f"[{comp}] WROTE {out} {os.path.getsize(out)/1e6:.1f} MB t={time.time()-t0:.0f}s", flush=True)
