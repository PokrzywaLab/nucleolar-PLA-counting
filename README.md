# PLA spot assignment and counting

This repository contains the Python script we used in Piechota et al. (2027) to count nucleolar proximity ligation assay (PLA) spots in individual nuclei.

The analysis starts with three files exported from Imaris, one each for nuclei, nucleoli and PLA spots. Using the 3D coordinates in these files, `assign_to_nuclei.py` assigns each nucleolus and each spot to the nearest nucleus. It then reports how many nucleoli and PLA spots were assigned to each nucleus.

## Inputs

Use three Imaris **Detailed** position CSV exports from the same image, all in the same coordinate system and units:

- `nuclei.csv` — DAPI-defined nuclei.
- `nucleoli.csv` — NPM1-defined nucleoli.
- `spots.csv` — PLA spots detected in the NPM1-masked channel in Imaris.

Each file must contain `Position X`, `Position Y`, `Position Z` and `ID` columns. Apply the NPM1 mask in Imaris before exporting spots. Run one matching set of exports at a time.

## Run

```sh
python -m pip install numpy pandas scipy
python assign_to_nuclei.py nuclei.csv nucleoli.csv spots.csv -o nucleus_summary.csv
```

The summary contains one row per nucleus, including nuclei with zero spots. Its columns are `Nucleus_ID`, `Num_Nucleoli` and `Num_Spots`. The two detailed output CSVs list the assigned nucleus and distance for each nucleolus or spot.

The optional `--max-distance` value sets a threshold for a warning, in the coordinate units of the exports. Objects above the threshold remain assigned to the nearest nucleus and are included in the counts.

## How to cite

If you use this script in your research, please cite the following publication:

TBA

## Acknowledgements

This research used the IIMCB IN-MOL-CELL Infrastructure, funded by the European Union through NextGenerationEU under the National Recovery and Resilience Plan. The infrastructure also received support from the European Union through Horizon Europe (grant 101059801, RACE) and from the RACE-PRIME project, carried out under the International Research Agendas Programme of the Foundation for Polish Science and co-financed by the European Union under the European Funds for Smart Economy 2021–2027 (FENG).

This work was primarily supported by the National Science Centre, Poland, through SONATA BIS grant 2021/42/E/NZ1/00190 (to W.P.), and additionally supported by the National Science Centre, Poland, through SONATA BIS grant 2018/30/E/NZ7/00614 (to W.S.). The early stages of the project were supported by the Foundation for Polish Science, co-financed by the European Union under the European Regional Development Fund (grant POIR.04.04.00-00-5EAB/18-00, to W.P.), and by the Norwegian Financial Mechanism 2014–2021, administered by the National Science Centre, Poland (project contract UMO-2019/34/H/NZ3/00691, to W.P.).
