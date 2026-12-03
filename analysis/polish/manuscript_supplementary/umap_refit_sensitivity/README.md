# UMAP refit — sensitivity check

**Not a paper figure.** This folder documents a sensitivity analysis: *what would the atlas look like if we had refit UMAP + k-means with all 14,087 proteins at once (including the 13 literature-recruited proteins), instead of placing the 12 non-atlas ones by cosine nearest-neighbour inheritance in the ProtT5 embedding space?*

The published atlas uses NN-inheritance (see Methods). The refit is reported here to document that:

- **Biological neighbourhoods are preserved** — the 10 steroid-hormone reductases (Elen_2451–53, OsrA/B/C, Arp dw0526 / cp1309 / mf0519 / mf2052) co-cluster in a single cluster; both BSHs (P0DXD2, Q5LF84) co-cluster in a single cluster; C8WL31 remains an outlier.
- **Cluster identity is preserved at the ARI = 0.71 level** (73.7% of all proteins in the same cluster after Hungarian-algorithm label alignment).
- **Numerical UMAP coordinates differ** because UMAP's global layout rotates / reflects between refits — this is an artefact of UMAP's stochasticity, not of the integration method.

## Contents

| File | Description |
|---|---|
| `refit_protein_umap.py` | Script that refits UMAP + k-means with all 14,087 proteins and reports ARI vs. the deployed atlas |
| `refit_coords.tsv` | Per-protein refit coords + old/new cluster assignments + Hungarian-aligned IDs |
| `refit_report.md` | Human-readable summary (ARI, same-cluster %, top cluster size changes, 13 LR protein shifts) |
| `umap_refit_view.png` / `umap_refit_view.pdf` | Scatter of the refit UMAP, 13 LR proteins marked as red stars |

## Reproducing

```bash
LD_LIBRARY_PATH=/home/adsiordia/miniconda3/lib \
  python analysis/polish/manuscript_supplementary/umap_refit_sensitivity/refit_protein_umap.py
```

Expects `data/embeddings/prott5.h5` (main atlas) + `literature/embeddings/literature_recruited.h5` (recruited vectors). Takes ~30 seconds on a laptop CPU.
