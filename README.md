# Sarcoplasmic Reticulum Calcium Loading Encodes Short-Term Memory in Cardiac Pacemaker Cells

[![Movie S1. Membrane voltage and calcium in the network sarcoplasmic reticulum during and after stimulation at 3 Hz.](preview/Movie_S1.gif)](preview/Movie_S1.mp4)

**Movie S1. Effect of sarcoplasmic reticulum (SR) volume on post-stimulus firing.** At half, normal and double the original network SR volume, the model cell fired once per cycle during 10 s of stimulation at 3 Hz. The same 30 evoked action potentials (APs) were followed by **2, 17 and 19 additional APs**, respectively, in the next 10 s.

[Watch Movie S1 in full resolution](preview/Movie_S1.mp4)

## Setup

On Windows, install 64-bit Python 3.12 with the Python launcher. A full run also requires an NVIDIA GPU, [CUDA and Visual Studio Build Tools](simulations/README.md#simulation-environment), and [FFmpeg with libx264 and Arial](simulations/RENDERING.md#rendering-environment). The first run sets up Python packages automatically.

## Run everything

Open PowerShell in the repository folder and run

~~~powershell
.\reproduce.cmd
~~~

This runs the simulations, analyzes the recordings and produces **Figures 7–13, Tables 1–3 and Movies S1–S2**. Each run has its own folder under `reproductions`. Allow at least a day on a shared GPU and tens of GB of disk space.

## Jupyter notebooks

For an interactive analysis, run `.\reproduce.cmd --notebooks`. Each notebook opens with the published recordings. Change `source` to `'simulate'` to run that study or enter the folder of a completed run. Work through the cells to analyze the data and save the figures and tables. [Notebook instructions](notebooks/README.md)

| Paper | Notebook | What it shows |
|---|---|---|
| Figure 7 · Table 1 | [Parameter search](notebooks/01_parameter_search.ipynb) | How often stimulation elicited memory in three common-pool models |
| Figure 8 | [Induction of dormancy](notebooks/02_induced_dormancy.ipynb) | Firing at 4 Hz and at the frequency nearest the original rate |
| Figure 9 · Table 2 | [Holding current](notebooks/03_holding_current.ipynb) | Effects of changing the outward current when stimulation ends |
| Figures 10–11 · Table 3 | [SR calcium restoration and transfer](notebooks/04_sr_exchange.ipynb) | Voltage traces and AP counts in stimulated and unstimulated cells |
| Figure 12A · Movie S1 | [Network SR volume](notebooks/05_sr_volume.ipynb) | APs in each stimulus cycle and during the next 10 seconds |
| Figure 12B–C | [L-type calcium current](notebooks/06_calcium_channels.ipynb) | Effects of conductance and voltage dependence of activation |
| Figure 13 · Movie S2 | [Local acetylcholine exposure](notebooks/07_local_ach.ipynb) | Firing and current flow between central and peripheral cells |

[Simulation methods and commands](simulations/README.md) · [Movie S1](preview/Movie_S1.mp4) · [Movie S2](preview/Movie_S2.mp4) · [Captions](preview/Movie_captions.txt)

## Citation and sources

[Earlier preprint](https://www.biorxiv.org/content/10.64898/2026.12.17.774833v1) · [Citation](CITATION.cff) · [Sources and attribution](THIRD_PARTY_NOTICES.md)

## License

[![License: CC0](https://img.shields.io/badge/license-CC0--1.0-blue)](LICENSE)

The original code and materials in this repository are released under the [CC0 1.0 Universal dedication](LICENSE). Third-party data, models and other materials retain their original terms. See [sources and attribution](THIRD_PARTY_NOTICES.md).
