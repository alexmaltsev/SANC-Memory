# Jupyter notebooks

From the repository folder, run `.\reproduce.cmd --notebooks` in Windows PowerShell. The first launch installs JupyterLab in the same Python environment as the simulations.

Choose a [notebook by figure or table](../README.md#jupyter-notebooks). Set `source` in the first cell, then run the cells in order or select **Run → Run All Cells**.

| Source | Data |
|---|---|
| `'published'` | Analyze the supplied recordings without a compiler or GPU. |
| `'simulate'` | Run the simulations needed for the selected study, including prerequisite calculations. |
| A folder such as `r'E:\SANC-run'` | Analyze the results of a completed run of `reproduce.cmd`. |

Each notebook displays its results inline and saves files under `reproductions/notebooks`. Notebooks 5 and 7 can render Movies S1 and S2. Set `render = True` in the final cell. Notebook 6 exports the complete Figure 12, including the volume comparison in notebook 5.

Run one simulation notebook at a time. The notebooks share completed calculations so the 30,000 parameter sets need only be simulated once. Notebook 7 runs independently on the CPU. To repeat all calculations in a new folder, use `.\reproduce.cmd` from the repository root.

## Command options

- `.\reproduce.cmd --check` checks the full simulation environment.
- `.\reproduce.cmd --saved` generates all figures, tables and movies from the published recordings. It requires FFmpeg and Arial.
- `.\reproduce.cmd --output E:\SANC-run` runs the full study in a new folder of your choice.
