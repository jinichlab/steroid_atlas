# Protein UMAP refit test — all 13 LR proteins included in fit
- Proteins fit: **14,087** (missing embeddings: 0)
- UMAP params: `{'n_neighbors': 15, 'min_dist': 0.1, 'metric': 'cosine', 'random_state': 42}`
- k-means: `KMeans(n_clusters=82, random_state=42, n_init=10)`

## Agreement with current deployed clusters

- **ARI** (new vs current): **0.7144**
- Proteins in SAME cluster after optimal label alignment: **10,388 / 14,087 (73.7%)**
- Proteins in DIFFERENT cluster: **3,699 (26.3%)**

## The 13 literature-recruited proteins — new cluster vs old

| Accession | old cluster | new cluster (aligned) | same? | new UMAP (x, y) |
|---|---:|---:|:---:|---|
| P0DXD2 | C12 | C69 | ✗ | (10.64, 17.29) |
| C8WL28 | C62 | C28 | ✗ | (3.74, 13.41) |
| C8WL29 | C62 | C28 | ✗ | (3.73, 13.41) |
| C8WL30 | C62 | C28 | ✗ | (3.73, 13.41) |
| C8WL31 | C74 | C74 | ✓ | (-1.11, -10.28) |
| MFU7515415 | C62 | C28 | ✗ | (3.91, 13.65) |
| MFU7516964 | C62 | C28 | ✗ | (3.73, 13.41) |
| MFU7517346 | C62 | C28 | ✗ | (3.70, 13.38) |
| dw0526 | C62 | C28 | ✗ | (3.73, 13.41) |
| cp1309 | C62 | C28 | ✗ | (3.73, 13.41) |
| mf2052 | C62 | C28 | ✗ | (3.74, 13.41) |
| mf0519 | C62 | C28 | ✗ | (3.73, 13.41) |
| Q5LF84 | C12 | C69 | ✗ | (10.64, 17.29) |

## Top 15 clusters by size change

| cluster | n (old) | n (new) | Δ |
|---:|---:|---:|---:|
| C11 | 572 | 260 | -312 |
| C33 | 563 | 356 | -207 |
| C6 | 713 | 513 | -200 |
| C61 | 212 | 376 | +164 |
| C1 | 224 | 62 | -162 |
| C56 | 33 | 177 | +144 |
| C32 | 41 | 183 | +142 |
| C78 | 9 | 150 | +141 |
| C10 | 388 | 252 | -136 |
| C45 | 385 | 252 | -133 |
| C7 | 50 | 176 | +126 |
| C81 | 58 | 184 | +126 |
| C15 | 383 | 263 | -120 |
| C73 | 58 | 176 | +118 |
| C35 | 82 | 195 | +113 |
