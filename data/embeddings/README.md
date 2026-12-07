# ProtT5 embeddings for the Steroid Atlas

## `prott5_atlas.h5`

Slim, deployed-atlas subset of ProtT5 embeddings — **14,087 proteins**,
keyed by bare UniProt accession or paper-specific ID (matches the
`accession` column of `data/proteins.csv`).

- Model: `Rostlab/prot_t5_xl_half_uniref50-enc`
- Pooling: per-residue mean pool → 1,024-D float32 vector
- Compression: gzip (level 4)
- File-level attributes (read with `h5py` `f.attrs`): record model id,
  dimension, pooling, fit-set size, and — critically — **which
  accessions are literature-recruited** so the fit-set / recruited-set
  split can be recovered from the H5 alone.

### Fit-set vs literature-recruited

The 14,087 entries are not homogeneous. 14,075 proteins are from the
original ProtT5 bank and were used to fit the published UMAP; 12 are
literature-recruited proteins whose UMAP coordinates were inherited
post-hoc from their cosine-nearest neighbour in the fit set (see main
Methods). A thirteenth literature-recruited protein (P0DXD2) was already
part of the original fit set — its LR flag is annotation-only (Rimal
2024 credits a newly characterised amine N-acyltransferase activity).

Two H5 attributes document this split:

| Attribute | Content |
|---|---|
| `literature_recruited_nn_projected` | 12 accessions whose UMAP coord came from NN-inheritance |
| `literature_recruited_in_original_fit` | 1 accession (P0DXD2) already in the fit set |

### Minimal example — correct NN-inheritance against the fit set only

```python
import h5py, numpy as np, pandas as pd

with h5py.File("data/embeddings/prott5_atlas.h5", "r") as f:
    # Accessions to EXCLUDE from the NN-candidate pool (post-hoc placed LR)
    lr_projected = {a.decode() for a in f.attrs["literature_recruited_nn_projected"]}

    # The fit set = all keys minus the 12 NN-projected LR entries
    fit_accs = [k for k in f.keys() if k not in lr_projected]
    V_fit    = np.stack([f[a][:] for a in fit_accs]).astype("float32")

    # L2-normalise so cosine == Euclidean on the unit sphere
    V_fit /= np.linalg.norm(V_fit, axis=1, keepdims=True)

    # Example: find the nearest fit-set neighbour of literature-recruited Q5LF84
    v = f["Q5LF84"][:]; v /= np.linalg.norm(v)
    top = int((V_fit @ v).argmax())
    print(fit_accs[top], (V_fit @ v)[top])   # → P0DXD2  ≈ 0.93
```

### Not tracked here

The full 162 MB pre-curation ProtT5 bank (37,391 entries, including the
23,316 non-atlas proteins that were dropped during curation) lives on
the lab server at:

```
/home/adsiordia/steroid_core_classifier/embeddings/all_steroid_uniprot_comprehensive_v2.h5
```

If a reviewer needs it we can publish it separately as a Hugging Face
dataset; the deployed-atlas subset in this folder is sufficient to
reproduce every placement and cluster assignment that appears in the
paper.
