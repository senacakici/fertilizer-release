# Raw data (not included)

The analysis uses the source data of Boarino et al. (2026), *Biomacromolecules* 27, 3176–3187,
deposited on Zenodo: https://doi.org/10.5281/zenodo.19659130. The record states no license, so the files are
not redistributed in this repository.

Download the archive from the record and unzip it here, so that the folder layout is:

```
data/raw/Zenodo/
    Figure 4_P release/Figure 4B_P release.xlsx      phosphate release (required)
    Figure 5_size distribution/Figure 5A.xlsx ... 5D.xlsx   DLS of the retentate
    Figure S2_Z potential/Z potential.xlsx           zeta potential of the retentate
    ...                                              other folders are listed in data/processed/zenodo_inventory.csv
```

To keep the data elsewhere, pass `--zenodo PATH` to `run_analysis.py`, or set the environment variable
`ZENODO_DIR` before running the notebook.
