# external/

Holds the data deposited on Zenodo (DOI: 10.5281/zenodo.XXXXXXX). Download the archives and unpack them here, or make
`external` a symbolic link to the folder that holds them:

```
external/
  edgelist/{Dipeptide,Tripeptide,Tetrapeptide}/   per-sequence contact edgelists (monomer/, dimer/) and network statistics (*.rda)
  nhm/NHM_out/{monomer,dimer}/                    fitted NHM parameters, one CSV per sequence
  nhm/nhm_analysis.db                             NHM screening database (SQLite)
  ml/models/iteration1/Transformer_lr_0.2_bs_1024.pt
  ml/models/iteration2/Transformer_curriculum_lr_0.2_bs_1024.pt   final transformer
```

The pipeline also writes here when it is rerun: MARTINI trajectories under `external/md/`, cluster-size outputs under
`external/csizedist/`.
