"""Concatenate the three Smillie compartment h5ads on disk into one atlas."""
import sys, os, time
from anndata.experimental import concat_on_disk
ins, out = sys.argv[1:-1], sys.argv[-1]
t0 = time.time()
concat_on_disk(ins, out, axis=0, join="outer", label=None)
print(f"WROTE {out} {os.path.getsize(out)/1e6:.1f} MB t={time.time()-t0:.0f}s")
