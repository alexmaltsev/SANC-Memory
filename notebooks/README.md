# Jupyter notebooks

The notebooks run independently. They share [analysis_tools.py](analysis_tools.py) for reading data, formatting tables and plots, and detecting action potentials. Open one on GitHub to read the saved results, or download the entire repository to rerun it. Keep the notebooks and simulations directories together.

## Run locally

From the repository root, open Windows Command Prompt and run the following commands.

~~~bat
py -3.12 -m venv .venv
call .venv\Scripts\activate.bat
python -m pip install -r notebooks/requirements.txt
python -m jupyter lab
~~~

Open the notebooks folder, choose a notebook and select **Run → Run All Cells**. Start with [SR volume](05_sr_volume.ipynb) for Movie S1 or [local acetylcholine exposure](07_local_ach.ipynb) for Movie S2.

## Scope

The seven notebooks calculate AP counts and plot recordings from the simulations in Figures 7–13. They use saved data and run without a GPU.

To generate new recordings, see the [simulation guide](../simulations/README.md). The [repository overview](../README.md#jupyter-notebooks) maps each notebook to the paper.
