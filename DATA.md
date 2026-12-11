# Data availability

**In this repository** (small, regenerable from the pipeline): target and conformer PDBs, loop
ensembles and basin analysis, per-arm ranked tables with binder sequences for the re-folded
designs, Chai-1 and cross-species scores, and structures of the 19 shortlisted designs.
See [`docs/fullscale_campaign_report.md`](docs/fullscale_campaign_report.md).

**Not in git** (too large or intermediate):

| Item | Size | Status |
|---|---:|---|
| Full screened library: 447,242 designs with Boltz-2 scores and binder sequences (4 CSV.gz) | ~28 MB | TODO: deposit on Zenodo, then add the DOI here |
| Boltz-2 models of the top 100 designs per arm (gzip PDB) | ~14 MB | TODO: same deposit |
| All RFdiffusion backbones (89k PDB, 9 archives) | ~1.3 GB | TODO: same deposit |
| Boltz-2 re-fold models (model_0 + confidence JSONs, 12,102 designs), Chai-1 five-model predictions (1,212 designs), cross-species Boltz models | ~0.7 GB | TODO: same deposit |
| Raw MD / AlphaFlow loop ensembles, loop movies, Slurm accounting export (~3,370 GPU-h) | ~25 MB | TODO: same deposit |
| Run trees, MSAs, MD trajectories, per-design RFdiffusion and ProteinMPNN output | ~1.2 TB on the cluster | Discarded, regenerable with the pipeline and configs |

Table columns: `design` is `<arm>_<conformer>_<backbone>_s<k>`, where `s<k>` is ProteinMPNN sample
k+1 for that backbone. `binder_sequence` was checked against the folded sequence for all 24,204
designs that had a Boltz input file (0 mismatches).
