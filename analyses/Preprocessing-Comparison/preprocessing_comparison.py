"""Comparison of the four JUMP-CP preprocessing protocols (Methods 2.2, Tab. S7).

For each protocol the script reports
  * the number of features,
  * the AUC-ROC of the GBA framework (cluster-centroid strategy, cosine similarity,
    PCA-reduced space keeping 70% of the variance, LOOCV on the 51 reference compounds),
  * the silhouette score of 6,000 DMSO wells, with the imaging source as label (closer
    to 0 = lower residual batch effect).

Protocols: "int" (published choice), "int + sphering", "outlier", "outlier + sphering".

Inputs  data_cache/protocols/*.parquet   written by fetch_protocol_variants.py
        data/results_tables/GBA_loocv_scores_pca_features.csv   (reference compounds, labels)
        data/processed/int_ns_h/{mc,nomc}_jump_profiles.csv     (published "int" profiles)
Output  results/protocol_comparison.csv  (-> Tab. S7)

Run:  python3 preprocessing_comparison.py
"""
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from dynamicTreeCut import cutreeHybrid
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score, silhouette_score

warnings.filterwarnings("ignore")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROT = HERE / "data_cache" / "protocols"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

RANDOM_STATE = 2026
ALPHA_COSINE = 2.0   # normalisation of the cosine score (same as the GBA notebook)
N_VAR = 0.70         # cumulative variance kept by the PCA (same as the GBA notebook)

VARIANTS = {
    "int": "int",                      # protocol used in the study
    "int + sphering": "int_sphering",
    "outlier": "outlier",
    "outlier + sphering": "outlier_sphering",
}
PUBLISHED = "int"

# ------------------------------------------------------------------ reference compounds
y_ref = pd.read_csv(ROOT / "data/results_tables/GBA_loocv_scores_pca_features.csv")
y_ref = y_ref[["compound_id", "true_label"]].drop_duplicates()
ORDER = sorted(y_ref.compound_id)
y = (y_ref.set_index("compound_id").loc[ORDER, "true_label"] == "MC").astype(int).values
print(f"{len(ORDER)} compounds, {y.sum()} MC / {(1 - y).sum()} Non-MC")


def load_profiles(slug):
    """Per-compound profile: median over the (compound, source) profiles."""
    d = pd.read_parquet(PROT / f"{slug}_refprofiles.parquet")
    feat = [c for c in d.columns if not c.startswith("Metadata_")]
    p = d.groupby("Metadata_JCP2022", observed=True)[feat].median()
    return p.loc[ORDER]


profiles = {tag: load_profiles(slug) for tag, slug in VARIANTS.items()}

# Sanity check: the rebuilt "int" profiles must equal those used in the study.
mc = pd.read_csv(ROOT / "data/processed/int_ns_h/mc_jump_profiles.csv")
nomc = pd.read_csv(ROOT / "data/processed/int_ns_h/nomc_jump_profiles.csv")
feat_pub = [c for c in mc.columns if c.startswith("harmony_")]
pub = pd.concat([mc, nomc]).groupby("Metadata_JCP2022")[feat_pub].median()
common = [c for c in ORDER if c in pub.index]
diff = np.abs(profiles[PUBLISHED].loc[common].values - pub.loc[common].values).max()
assert diff < 1e-6, "rebuilt 'int' profiles do not match the published ones"
print(f"'int' profiles reproduce the published ones (max abs. difference {diff:.1e})")


# ------------------------------------------------------------------ GBA LOOCV (as in the notebook)
def tree_cut_labels(arr, metric="correlation"):
    lm = linkage(arr, method="complete", metric=metric)
    dist = squareform(pdist(arr, metric=metric))
    return cutreeHybrid(link=lm, distM=dist, minClusterSize=2, deepSplit=1,
                        pamRespectsDendro=True, verbose=0)["labels"]


def centroids(arr, labels):
    return pd.DataFrame(arr).assign(c=labels).groupby("c").mean().values


def cosine_sim(a, B):
    a = a / (np.linalg.norm(a) + 1e-12)
    B = B / (np.linalg.norm(B, axis=1, keepdims=True) + 1e-12)
    return B @ a


def gba_centroid_score(q, mc_arr, nomc_arr):
    mc_c = centroids(mc_arr, tree_cut_labels(mc_arr))
    nomc_c = centroids(nomc_arr, tree_cut_labels(nomc_arr))
    return float((cosine_sim(q, mc_c).max() - cosine_sim(q, nomc_c).max()) / ALPHA_COSINE)


def gba_loocv(X):
    """PCA fitted once on the 51 compounds (as in the study), then leave-one-out scoring."""
    pca = PCA(random_state=RANDOM_STATE).fit(X)
    k = int(np.argmax(pca.explained_variance_ratio_.cumsum() >= N_VAR) + 1)
    Z = PCA(n_components=k, random_state=RANDOM_STATE).fit(X).transform(X)
    out = np.empty(len(Z))
    for i in range(len(Z)):
        tr = np.delete(np.arange(len(Z)), i)
        out[i] = gba_centroid_score(Z[i], Z[tr][y[tr] == 1], Z[tr][y[tr] == 0])
    return out


# ------------------------------------------------------------------ comparison
rows = {}
for tag, slug in VARIANTS.items():
    X = profiles[tag].values
    auc = roc_auc_score(y, gba_loocv(X))

    dmso = pd.read_parquet(PROT / f"{slug}_dmso.parquet")
    feat = [c for c in dmso.columns if not c.startswith("Metadata_")]
    sil = silhouette_score(dmso[feat].values, dmso.Metadata_Source.astype(str).values)

    rows[tag] = {"features": X.shape[1], "AUC-ROC": auc, "DMSO silhouette by source": sil}
    print(f"{tag:20s} features {X.shape[1]}  AUC-ROC {auc:.3f}  silhouette {sil:+.3f}")

comp = pd.DataFrame(rows).T
comp.index.name = "protocol"
comp.round(4).to_csv(RES / "protocol_comparison.csv")
print("\nwrote", RES / "protocol_comparison.csv")
