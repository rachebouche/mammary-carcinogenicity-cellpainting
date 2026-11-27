"""Extract, from the four preprocessed JUMP-CP parquet files, the data needed by
preprocessing_comparison.py (Methods 2.2, Tab. S7).

The jump-profiling-recipe was run four times with different options (see the article);
each output is a ~2.6 GB parquet file that is not part of this repository. For each
variant, the script keeps only
  * the wells of the 51 reference compounds, summarised as the median per (compound, source)
    as in data/preprocess_JUMPCP.py -> data_cache/protocols/<slug>_refprofiles.parquet
  * a fixed sample of 6,000 DMSO wells (same wells for every variant, seed 2026)
    -> data_cache/protocols/<slug>_dmso.parquet

Usage:  python3 fetch_protocol_variants.py [DIRECTORY_WITH_THE_FOUR_PARQUET_FILES]
        (default: data/jump-preprocessed/ at the root of the repository)
Expected file names: profiles_wellpos_cc_var_mad_{int,outlier}_featselect[_sphering]_harmony.parquet
Memory: the files are read in batches, so memory use stays bounded.
"""
import sys
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "jump-preprocessed"
CACHE = HERE / "data_cache" / "protocols"
CACHE.mkdir(parents=True, exist_ok=True)

VARIANTS = {
    "int": "profiles_wellpos_cc_var_mad_int_featselect_harmony.parquet",
    "int + sphering": "profiles_wellpos_cc_var_mad_int_featselect_sphering_harmony.parquet",
    "outlier": "profiles_wellpos_cc_var_mad_outlier_featselect_harmony.parquet",
    "outlier + sphering": "profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony.parquet",
}
N_DMSO = 6000
RANDOM_STATE = 2026
META_COLS = ["Metadata_Source", "Metadata_Plate", "Metadata_Well", "Metadata_pert_type"]

ref = pd.read_csv(ROOT / "data/results_tables/GBA_loocv_scores_pca_features.csv")
ref_ids = set(ref["compound_id"].unique())
print(f"{len(ref_ids)} reference compounds")

# Fix the DMSO well sample once (from the 'int' file), so that every protocol is
# compared on exactly the same wells.
meta = pq.read_table(SRC / VARIANTS["int"], columns=META_COLS).to_pandas()
dmso = meta[meta.Metadata_pert_type == "negcon"]
dmso_keys = set(
    dmso.sample(N_DMSO, random_state=RANDOM_STATE)
    .apply(lambda r: f"{r.Metadata_Plate}|{r.Metadata_Well}", axis=1))
print(f"{len(dmso_keys)} DMSO wells fixed for the batch-effect metric")

for tag, fname in VARIANTS.items():
    path = SRC / fname
    if not path.exists():
        print(f"SKIP {tag}: {path} not found")
        continue
    slug = tag.replace(" + ", "_").replace(" ", "")
    keep_ref, keep_dmso = [], []
    for batch in pq.ParquetFile(path).iter_batches(batch_size=60_000):
        d = batch.to_pandas()
        keep_ref.append(d[d.Metadata_JCP2022.isin(ref_ids)])
        k = d.Metadata_Plate.astype(str) + "|" + d.Metadata_Well.astype(str)
        keep_dmso.append(d[k.isin(dmso_keys)])
    r = pd.concat(keep_ref, ignore_index=True)
    g = pd.concat(keep_dmso, ignore_index=True)
    feat = [c for c in r.columns if not c.startswith("Metadata_")]

    prof = (r.groupby(["Metadata_JCP2022", "Metadata_Source"], observed=True)[feat]
            .median().reset_index())
    prof.to_parquet(CACHE / f"{slug}_refprofiles.parquet", index=False)
    g[["Metadata_Source"] + feat].to_parquet(CACHE / f"{slug}_dmso.parquet", index=False)
    print(f"{tag:20s} features={len(feat):4d}  reference wells={len(r):5d}  "
          f"profiles={len(prof):4d}  DMSO wells={len(g)}")

print("\ndone ->", CACHE)
