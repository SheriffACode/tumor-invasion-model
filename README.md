# Collective tumor invasion | From cell behavior to invasion patterns

**When do cells leave a simulated tumor individually, advance in groups, or do both?** I use a Cellular Potts model in CompuCell3D to study how variation in adhesion, migration and proliferation changes the organization of a tumor boundary.

[Published paper](https://doi.org/10.1371/journal.pcbi.1014747) · [Model and installation](MODEL.md) · [Simulation source](code/) · [Data](data/) · [Results](results/)

## Start with the biological question

In the simulation, cells can move away from the main mass, remain connected in protrusions or join detached clusters. The [model notes](MODEL.md) describe the parameter scan and output conventions. For the main scan open [cclc.cc3d](code/Main_Simulation_Scan/cclc_math_path/cclc.cc3d) with the corresponding simulation directory intact. The [original dependencies](simulation-requirements.txt) remain separate from the small analysis environment.

## Explore an endpoint dataset

The 2025 classification project supplied **15,771 endpoint records across 7,999 distinct parameter triples**. The report describes 8,400 settings in the overall scan. The smaller count here uses only distinct triples in the labeled endpoint file. This separate course dataset lets readers explore morphology without rerunning the full simulation scan. It should not be used as the sample size of the published paper.

![Median counts from the archived endpoint table](results/phenotype-study/phenotypes.png)

The median bulk-invasion record has three fingers and no detached cells. Single-cell invasion shows the opposite pattern, with a median of 230.5 detached cells and no fingers. Multimodal invasion has both. These are summaries of the assigned classes. The measurements also contributed to classification, so the comparison is descriptive.

[View the data dictionary](data/phenotype-study/) · [Summary table](results/phenotype-study/summary.csv) · [Deep Learning - Invasion Phenotype Classification](https://github.com/SheriffACode/deep-learning-invasion-phenotype-classification)

## Run it on GitHub

[Open Run project](https://github.com/SheriffACode/tumor-invasion-model/actions/workflows/run-project.yml) and select **Run workflow** on `main`. Open the completed run and download the results under **Artifacts**. The workflow runs the endpoint analysis on the archived course dataset. It has read-only access to the repository. If you are visiting the project, fork it and run the workflow from the Actions tab of your fork.

For a local run, use Python 3.11 in a fresh environment at the repository root.

```bash
python -m pip install -r requirements.txt
python run.py
```

[run.py](run.py) writes to `outputs/`. The [saved results](results/) remain available for comparison.

The [analysis](code/summary.py) also writes class frequencies for each parameter setting. A frequency based on one observation carries less information than one based on many replicates.

## From raw output to plots

Run [ResultExtraction](code/analysis_2025/ResultExtraction.ipynb) first on the archived simulation directory. Use its CSV files in [ClusterData](code/analysis_2025/ClusterData.ipynb), [Phenotypes](code/analysis_2025/Phenotypes.ipynb), [Parameter trends](code/analysis_2025/Parameter_trends.ipynb) and [3D plots](code/analysis_2025/3DPlots.ipynb). The [complete model guide](MODEL.md) describes the expected directories. Keep the raw run archive external to Git.
