# Sarcoplasmic Reticulum Calcium Loading Encodes Short-Term Memory in Cardiac Pacemaker Cells

[![Movie S1. Membrane voltage and calcium in the network sarcoplasmic reticulum during and after stimulation at 3 Hz.](preview/Movie_S1.gif)](preview/Movie_S1.mp4)

**Movie S1. Effect of sarcoplasmic reticulum (SR) volume on post-stimulus firing.** At half, normal and double the original network SR volume, the model cell fired once per cycle during 10 s of stimulation at 3 Hz. The same 30 evoked action potentials (APs) were followed by **2, 17 and 19 additional APs**, respectively, in the next 10 s.

[Watch Movie S1 in full resolution](preview/Movie_S1.mp4)

## Run the complete study

From the repository root in Windows PowerShell, run

~~~powershell
.\reproduce.cmd
~~~

This command runs the simulations for Figures 7–13, calculates Tables 1–3, checks the results and renders Movies S1 and S2. Each run creates a new folder under `reproductions`. It contains the figures, CSV tables, MP4 movies, a log and the simulation files. The original recordings remain unchanged.

Install 64-bit Python 3.12 with the Windows Python launcher, the [CUDA and Visual Studio build tools](simulations/README.md#simulation-environment), and [FFmpeg with libx264 and Arial](simulations/RENDERING.md#rendering-environment). The command creates a local Python environment and installs the required packages. Allow several hours and tens of GB of free disk space. Use `.\reproduce.cmd --check` to check the setup before starting.

To regenerate the figures, tables and movies from the published recordings without a GPU or compiler, run `.\reproduce.cmd --saved`. To choose a new output folder, append `--output E:\SANC-run`.

## From isolated cells to coupled cells

This repository contains the simulations for Figures 7–13, Tables 1–3 and Movies S1 and S2. We examined how SR calcium accumulated during stimulation contributes to subsequent firing in isolated and coupled sinoatrial node cells.

In [Movie S2](preview/Movie_S2.mp4), spontaneously firing cells excite their dormant neighbors. When we applied acetylcholine to the central cells, the previously dormant cells helped sustain firing. The central cell still fired first.

## Jupyter notebooks

Open a notebook below to view the saved results on GitHub. To run the analyses locally, follow the [Jupyter setup instructions](notebooks/README.md). All seven notebooks use the files in this repository and run without a GPU.

| Paper | Notebook | What it shows |
|---|---|---|
| Figure 7 · Table 1 | [Parameter search](notebooks/01_parameter_search.ipynb) | How often stimulation elicited memory in three common-pool models |
| Figure 8 | [Induction of dormancy](notebooks/02_induced_dormancy.ipynb) | Firing at 4 Hz and at the frequency nearest the original rate |
| Figure 9 · Table 2 | [Holding current](notebooks/03_holding_current.ipynb) | Effects of changing the outward current when stimulation ends |
| Figures 10–11 · Table 3 | [SR calcium restoration and transfer](notebooks/04_sr_exchange.ipynb) | Voltage traces and AP counts in stimulated and unstimulated cells |
| Figure 12A · Movie S1 | [Network SR volume](notebooks/05_sr_volume.ipynb) | APs in each stimulus cycle and during the next 10 seconds |
| Figure 12B–C | [L-type calcium current](notebooks/06_calcium_channels.ipynb) | Effects of conductance and voltage dependence of activation |
| Figure 13 · Movie S2 | [Local acetylcholine exposure](notebooks/07_local_ach.ipynb) | Firing and current flow between central and peripheral cells |

## Repository guide

To run a single pacemaker cell on the CPU, start with the [Figure 10 example](simulations/README.md#run-a-single-cell). To recreate Figures 7–13 from the saved data, follow the [plotting instructions](simulations/README.md#reproduce-the-figures).

| Directory | Contents |
|---|---|
| [notebooks](notebooks/) | Python analyses with saved plots and numerical checks |
| [simulations](simulations/README.md) | Model code, dependencies and instructions for checking the results |
| [simulations/results](simulations/results/) | Parameter searches, AP counts, voltage and SR calcium recordings |
| [simulations/common_pool_extension](simulations/common_pool_extension/README.md) | Single-cell and coupled-cell simulations for the holding-current, channel and acetylcholine experiments |
| [simulations/controls](simulations/controls/README.md) | Numerical controls for SR cycling and the timing of post-stimulus APs |
| [preview](preview/) | Both movies and their [captions](preview/Movie_captions.txt) |

[Run the CUDA parameter search](simulations/GRID.md) · [Render the movies](simulations/RENDERING.md) · [Data and reproducibility](simulations/README.md#data-and-reproducibility)

## Citation and sources

[Earlier preprint](https://www.biorxiv.org/content/10.64898/2026.12.17.774833v1) · [Citation](CITATION.cff) · [Sources and attribution](THIRD_PARTY_NOTICES.md)

## License

[![License: CC0](https://img.shields.io/badge/license-CC0--1.0-blue)](LICENSE)

The original code and materials in this repository are released under the [CC0 1.0 Universal dedication](LICENSE). Third-party data, models and other materials retain their original terms. See [sources and attribution](THIRD_PARTY_NOTICES.md).
