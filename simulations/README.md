# Pacemaker cell simulations

The common-pool models describe membrane currents and intracellular calcium cycling in rabbit sinoatrial node cells. This directory contains code and data for Figures 7–13, Tables 1–3 and Movies S1 and S2.

## Check the supplied results

From the repository root, open Windows Command Prompt and run the following commands. These checks use saved results and require neither a compiler nor a GPU.

~~~bat
cd simulations
py -3.12 -m venv .venv
call .venv\Scripts\activate.bat
python -m pip install -r requirements.txt
python -B verify_files.py
python -B verify_table1.py
python -B verify_exchange.py
python -B controls\summary.py
~~~

The Table 1 check counts 219 four-component cells, 399 cells lacking the background sodium and calcium currents and the sustained inward current and 69 full-model cells exhibiting memory. The exchange check verifies Figure 11 and Table 3. The last command recalculates 21 comparisons of holding current and L-type calcium conductance.

## Simulation environment

The original grid used 64-bit Windows, an NVIDIA RTX A6000 (compute capability 8.6), CUDA Toolkit 11.8 (nvcc 11.8.89), and Visual Studio 2022 Build Tools with the x64 C++ toolchain and Windows SDK. We tested the build with MSVC tools 14.44.35207. We used 64-bit Python 3.12.10 with NumPy 2.5.2, SciPy 1.18.1, Matplotlib 3.11.1 and Pillow 12.2.0. Versions are pinned in [requirements.txt](requirements.txt).

- **GPU simulations.** Install an NVIDIA driver and toolkit suitable for your GPU. Check `nvidia-smi`, `where nvcc` and `nvcc --version`. Add the toolkit bin directory to PATH if needed. The default is `-arch=sm_86`. Set SANC_ARCH to a target supported by your GPU and compiler.
- **C++ builds.** The default setup script is `C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat`. Set SANC_VCVARS to its actual location if you have a different edition or installation directory. The CPU extension requires only the C++ toolchain and Python.
- **Compiler settings.** The CUDA build disables floating-point contraction and overrides the compiler compatibility check for the tested toolchain. Prefer a supported pairing when adapting the build and recheck the counts. Do not enable fast math.

For example, the following settings select Visual Studio Community and a GPU with compute capability 8.0 for the current session. Use the path and target appropriate for your computer.

~~~bat
set "SANC_VCVARS=C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat"
set "SANC_ARCH=sm_80"
~~~

## Run a single cell

With the Python environment active and a C++17 compiler installed, run the following command from this directory.

~~~bat
python -B one_cell.py
~~~

The program builds the four-component model and repeats the Figure 10 experiment with parameter set 3355. The cell fires 20 action potentials (APs) during 4 Hz stimulation and 11 afterward. The program compares AP times and SR calcium concentrations with the reference recordings. It writes traces to `build/one_cell.csv` and `build/one_cell_volume.csv` and the comparison to `build/one_cell.json`.

## Reproduce the figures

The plotting scripts use saved data and require no compiler. Run these commands from the simulations directory.

~~~bat
python -B redraw.py
cd common_pool_extension
python -B verify_recordings.py
python -B newfigs.py
python -B local_ach.py
cd ..
~~~

The first command writes Figures 8, 10 and 11 to `figures_rebuilt`. The remaining commands check voltage recordings, calculate the junctional current in Figure 13G and write Figures 7, 9, 12 and 13 to `common_pool_extension/figures_rebuilt`.

## Data and reproducibility

| Study | Data | Protocol |
|---|---|---|
| 4 Hz stimulation in three models | [Parameter sets and outcomes](results/) | [CUDA workflow](GRID.md) |
| SR calcium restoration and transfer | [Paired counts and voltage traces](paired_exchange/) | [Comparison criteria](paired_exchange/Readme.txt) |
| Holding current and calcium channel activation | [Single-cell results](common_pool_extension/results/) | [CPU simulations](common_pool_extension/README.md#single-cell-experiments) |
| Local acetylcholine exposure | [Current across junctions](common_pool_extension/results/fig13_junctions.csv) | [Coupled cells](common_pool_extension/README.md#local-ach-experiments) |
| SR uptake, release and AP timing | [Numerical controls](controls/additional_controls.csv) | [Control protocols](controls/README.md) |
| Movies S1 and S2 | [Recordings](common_pool_extension/results/) | [Rendering instructions](RENDERING.md) |

Use the model name and parameter key together to identify a cell. The 4 Hz search tested 10,000 parameter sets per model. The 3 Hz study used a [selected subset](analysis/followup.md). The [numerical checks](analysis/numerical_controls.md) compare integration steps and solvers.

Run the simulations in a separate working copy because they write to `results` and reuse completed runs. Check the file hashes before regenerating results.
