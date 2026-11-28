import sys, os, time, anndata as ad
src, dst = sys.argv[1], sys.argv[2]
t0 = time.time()
a = ad.read_h5ad(src)
print("loaded", a.shape, "nnz", a.X.nnz, f"t={time.time()-t0:.0f}s", flush=True)
a.uns["title"] = "Smillie et al. 2019 - human colon mucosa, ulcerative colitis atlas"
a.uns["citation"] = ("Smillie CS, Biton M, Ordovas-Montanes J, et al. Intra- and Inter-cellular "
                     "Rewiring of the Human Colon during Ulcerative Colitis. Cell 2019;178(3):714-730.e22. "
                     "doi:10.1016/j.cell.2019.06.029")
a.uns["source"] = ("Broad Single Cell Portal SCP259, obtained via the UCSC Cell Browser mirror "
                   "(https://cells.ucsc.edu/human-colon/{epithelial,fibroblast,immune}/exprMatrix.tsv.gz); "
                   "cell metadata from SCP259 all.meta2.txt; subset->lineage map from "
                   "github.com/cssmillie/ulcerative_colitis/cell_subsets.txt")
a.uns["X_is"] = "raw UMI counts (integer), genes on union axis of the 3 SCP compartment gene lists"
a.uns["validation"] = ("per-compartment nnz matches the nnz declared in the SCP259 "
                       "gene_sorted-*.matrix.mtx headers exactly (Epi 174423911, Fib 39087919, Imm 173255714); "
                       "the fibroblast compartment was additionally rebuilt from the SCP mtx itself and is bit-identical")
a.uns["obs_notes"] = ("Health: Healthy (12 control subjects) / Non-inflamed + Inflamed (18 UC subjects, paired biopsies). "
                      "disease: derived 2-level field (normal vs ulcerative colitis). "
                      "Location: Epi = epithelial fraction, LP = lamina propria fraction. "
                      "Cluster = the 51 author cell subsets; lineage = 7 author compartments.")
a.write_h5ad(dst, compression="gzip")
print("WROTE", dst, f"{os.path.getsize(dst)/1e6:.1f} MB t={time.time()-t0:.0f}s", flush=True)
