"""Sensitivity test: refit protein UMAP + k-means with all 13 LR proteins
included, then compare to current cluster assignments.

Output: scratchpad/umap_refit_test/{refit_report.md, refit_coords.tsv}
"""
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import umap
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from collections import Counter
import time

MAIN_H5 = Path("/home/adsiordia/steroid_core_classifier/embeddings/all_steroid_uniprot_comprehensive_v2.h5")
LR_H5   = Path("/home/adsiordia/steroid_atlas/literature/embeddings/literature_recruited.h5")
PROTEINS_CSV = Path("/home/adsiordia/steroid_atlas/data/proteins.csv")
OUT = Path("/tmp/claude-1495249958/-home-adsiordia-marimo-visualizer--claude/d6376d72-5376-4d2d-9877-54e5ead21c67/scratchpad/umap_refit_test")
OUT.mkdir(exist_ok=True, parents=True)

UMAP_PARAMS = dict(n_neighbors=15, min_dist=0.1, metric="cosine", random_state=42)
K = 82
RS, NI = 42, 10

print("Loading atlas proteins list...")
p = pd.read_csv(PROTEINS_CSV, low_memory=False,
                usecols=["accession","is_literature_recruited","cluster","umap_1","umap_2"])
print(f"  atlas proteins: {len(p)}")

# Build accession → h5-key map by prefix match
print("\nIndexing main H5 keys by accession prefix...")
t0 = time.time()
with h5py.File(MAIN_H5, "r") as f:
    all_keys = list(f.keys())
# h5 key format: "<acc> <entry_name> | <organism>"
acc_to_key = {k.split(" ")[0]: k for k in all_keys}
print(f"  indexed {len(acc_to_key):,} keys in {time.time()-t0:.1f}s")

# Pull embeddings for the 14,087 atlas proteins
print("\nPulling embeddings...")
V = np.zeros((len(p), 1024), dtype=np.float32)
missing = []
found_in_main = 0
with h5py.File(MAIN_H5, "r") as f_main:
    with h5py.File(LR_H5, "r") as f_lr:
        # Index LR h5 too
        lr_keys = list(f_lr.keys())
        lr_acc_to_key = {k.split("|")[0]: k for k in lr_keys}
        for i, acc in enumerate(p["accession"]):
            if acc in acc_to_key:
                V[i] = f_main[acc_to_key[acc]][:]
                found_in_main += 1
            elif acc in lr_acc_to_key:
                V[i] = f_lr[lr_acc_to_key[acc]][:]
            else:
                missing.append(acc)
print(f"  found in main H5:    {found_in_main}")
print(f"  found in LR H5:      {len(p) - found_in_main - len(missing)}")
print(f"  MISSING embeddings:  {len(missing)}")
if missing:
    print(f"  first 10 missing:    {missing[:10]}")
    # Drop missing rows from analysis
    keep = ~p["accession"].isin(missing)
    V = V[keep.values]
    p = p[keep].reset_index(drop=True)
    print(f"  proceeding with {len(p)} proteins")

# L2-normalize
norms = np.linalg.norm(V, axis=1, keepdims=True)
V = V / np.clip(norms, 1e-10, None)

# Refit UMAP
print(f"\nRefitting UMAP ({UMAP_PARAMS})...")
t0 = time.time()
reducer = umap.UMAP(**UMAP_PARAMS)
coords_new = reducer.fit_transform(V)
print(f"  done in {time.time()-t0:.1f}s")

# Refit k-means on 2D coords
print(f"\nRefitting KMeans(k={K})...")
t0 = time.time()
km = KMeans(n_clusters=K, random_state=RS, n_init=NI).fit(coords_new)
cluster_new = km.labels_
print(f"  done in {time.time()-t0:.1f}s")

# Compare to current
cluster_old = p["cluster"].astype(int).values
ari = adjusted_rand_score(cluster_old, cluster_new)
print(f"\nARI (new clusters vs current deployed clusters): {ari:.4f}")

# Per-protein: did their cluster "effectively" change?
# Because k-means label ids are arbitrary, we need to compute the best bijection
# between old and new labels using the contingency matrix, then count mismatches.
from scipy.optimize import linear_sum_assignment
cont = pd.crosstab(cluster_old, cluster_new)
cost = -cont.values  # want max assignment → negate
row_ind, col_ind = linear_sum_assignment(cost)
# Map new_cluster → old_cluster via best match
new_to_old = dict(zip(cont.columns[col_ind], cont.index[row_ind]))
cluster_new_remap = np.array([new_to_old.get(c, -1) for c in cluster_new])
agree = (cluster_new_remap == cluster_old).sum()
print(f"\nAfter optimal label alignment:")
print(f"  proteins in SAME cluster: {agree:,} / {len(p):,}  ({100*agree/len(p):.1f}%)")
print(f"  proteins in DIFFERENT cluster: {len(p)-agree:,}  ({100*(len(p)-agree)/len(p):.1f}%)")

# Save per-protein outputs
out_df = p[["accession","cluster"]].copy()
out_df.columns = ["accession","cluster_old"]
out_df["cluster_new_raw"] = cluster_new
out_df["cluster_new_aligned"] = cluster_new_remap
out_df["umap_1_new"] = coords_new[:,0]
out_df["umap_2_new"] = coords_new[:,1]
out_df["cluster_changed"] = (cluster_new_remap != cluster_old).astype(int)
out_df.to_csv(OUT/"refit_coords.tsv", sep="\t", index=False)

# Build a markdown report
lines = []
lines.append("# Protein UMAP refit test — all 13 LR proteins included in fit\n")
lines.append(f"- Proteins fit: **{len(p):,}** (missing embeddings: {len(missing)})\n")
lines.append(f"- UMAP params: `{UMAP_PARAMS}`\n")
lines.append(f"- k-means: `KMeans(n_clusters={K}, random_state={RS}, n_init={NI})`\n\n")
lines.append(f"## Agreement with current deployed clusters\n\n")
lines.append(f"- **ARI** (new vs current): **{ari:.4f}**\n")
lines.append(f"- Proteins in SAME cluster after optimal label alignment: "
             f"**{agree:,} / {len(p):,} ({100*agree/len(p):.1f}%)**\n")
lines.append(f"- Proteins in DIFFERENT cluster: "
             f"**{len(p)-agree:,} ({100*(len(p)-agree)/len(p):.1f}%)**\n\n")

# Specifically: where did the 13 LR proteins land in the new map?
lr_df = out_df[p["is_literature_recruited"].values == 1]
lines.append(f"## The 13 literature-recruited proteins — new cluster vs old\n\n")
lines.append(f"| Accession | old cluster | new cluster (aligned) | same? | new UMAP (x, y) |\n")
lines.append(f"|---|---:|---:|:---:|---|\n")
for _, r in lr_df.iterrows():
    same = "✓" if r["cluster_old"] == r["cluster_new_aligned"] else "✗"
    lines.append(f"| {r['accession']} | C{int(r['cluster_old'])+1} | "
                 f"C{int(r['cluster_new_aligned'])+1 if r['cluster_new_aligned']>=0 else '?'} "
                 f"| {same} | ({r['umap_1_new']:.2f}, {r['umap_2_new']:.2f}) |\n")

# Per-cluster size change
cl_sizes_old = Counter(cluster_old)
cl_sizes_new = Counter(cluster_new_remap)
size_delta = sorted(
    [(c, cl_sizes_old[c], cl_sizes_new.get(c,0),
      cl_sizes_new.get(c,0) - cl_sizes_old[c]) for c in cl_sizes_old],
    key=lambda x: -abs(x[3]))
lines.append(f"\n## Top 15 clusters by size change\n\n")
lines.append(f"| cluster | n (old) | n (new) | Δ |\n|---:|---:|---:|---:|\n")
for c, no, nn, d in size_delta[:15]:
    lines.append(f"| C{c+1} | {no} | {nn} | {d:+d} |\n")

(OUT/"refit_report.md").write_text("".join(lines))
print(f"\nWrote {OUT/'refit_report.md'}")
