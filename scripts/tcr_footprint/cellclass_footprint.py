"""
cellclass_footprint.py — footprint rate by cell class (NK bright/dim, gdT, CD8, CD4): the noise-floor
benchmark of report section 6.2. One row per UNIQUE atlas cell (alpha-beta and gamma-delta libraries of
a sample share an atlas prefix; flags are OR-ed across libraries and nonprod_only is recomputed).
The denominator is all atlas cells of the class whose atlas prefix was aligned.

Usage: python cellclass_footprint.py <dir with unpacked contig tables> harvest_map.json tildc.h5ad [out.csv]
Pass --row-level as a 5th argument to reproduce the superseded July (double-counted) numbers.
"""
import json, os, sys
import numpy as np, pandas as pd, h5py
sys.path.insert(0, os.path.dirname(__file__))
from footprint_pipeline import per_cell_footprint
from harvest_footprint import nk_class_of

CD8 = {"CD8-positive, alpha-beta memory T cell", "CD8-positive, alpha-beta memory T cell, CD45RO-positive",
       "effector memory CD8-positive, alpha-beta T cell, terminally differentiated",
       "naive thymus-derived CD8-positive, alpha-beta T cell"}
CD4 = {"naive thymus-derived CD4-positive, alpha-beta T cell", "effector memory CD4-positive, alpha-beta T cell",
       "regulatory T cell", "T follicular helper cell", "CD4-positive helper T cell"}
GDT = {"gamma-delta T cell"}

def cell_class(label):
    nk = nk_class_of(label)
    if nk != "other": return "NK_" + nk
    if label in GDT: return "gdT"
    if label in CD8: return "CD8_T"
    if label in CD4: return "CD4_T"
    return "other"

def main(work, hmap_path, h5ad, out="footprint_by_cellclass.csv", row_level=False):
    hmap = json.load(open(hmap_path))
    f = h5py.File(h5ad, "r")
    idx = np.array([x.decode() for x in f["obs"]["_index"][:]])
    ct = f["obs"]["cell_type"]; cats = np.array([x.decode() for x in ct["categories"][:]])
    atlas = pd.DataFrame({"key": idx, "cell_type": cats[ct["codes"][:]]})
    atlas["cell_class"] = atlas.cell_type.map(cell_class)
    atlas["prefix"] = atlas.key.str.rsplit("_", n=1).str[0]
    frames = []
    for h in hmap:
        lib = h["vdj_lib"]; p = os.path.join(work, f"{lib}__all_contig_annotations.csv")
        c = pd.read_csv(p); c["sample"] = lib
        pc = per_cell_footprint(c)
        pc["key"] = h["atlas_prefix"] + "_" + pc["barcode"].str.split("-").str[0]
        pc["vdj_lib"] = lib
        frames.append(pc)
    pc = pd.concat(frames, ignore_index=True).merge(atlas[["key", "cell_class"]], on="key", how="inner")
    if row_level:
        cells = pc
    else:
        cells = pc.groupby("key").agg(cell_class=("cell_class", "first"), has_productive=("has_productive", "max"),
                                     has_nonproductive=("has_nonproductive", "max")).reset_index()
        cells["nonprod_only"] = cells.has_nonproductive & ~cells.has_productive
    aligned = set(h["atlas_prefix"] for h in hmap)
    rows = []
    for cls in ["NK_bright", "NK_dim", "gdT", "CD8_T", "CD4_T"]:
        d = cells[cells.cell_class == cls]
        n = int(((atlas.cell_class == cls) & atlas.prefix.isin(aligned)).sum())
        rows.append(dict(cell_class=cls, n_aligned=n, n_with_contig=len(d), nonprod_only=int(d.nonprod_only.sum()),
                         any_nonprod=int(d.has_nonproductive.sum()),
                         any_contig_pct=round(100 * len(d) / n, 2),
                         nonprod_only_pct=round(100 * d.nonprod_only.sum() / n, 3),
                         any_nonprod_pct=round(100 * d.has_nonproductive.sum() / n, 3)))
    r = pd.DataFrame(rows); r.to_csv(out, index=False); print(r.to_string(index=False))

if __name__ == "__main__":
    a = sys.argv
    main(a[1], a[2], a[3], a[4] if len(a) > 4 and not a[4].startswith("--") else "footprint_by_cellclass.csv",
         row_level="--row-level" in a)
