# Reproduce the 4 Hz parameter search

Use a separate writable copy of the simulations folder. Run the commands below from the directory containing cell_batch.py in Windows Command Prompt. Use the environment in [README.md](README.md#simulation-environment). The calculations write to build, runs, checks and results. Finished GPU runs are reused after a configuration check. Start with a fresh copy before changing the protocol. Allow hours of GPU time and tens of GB for binary recordings. The commands below do not require movie software.

## Original grid and primary interventions

Run `run_grid.cmd` or execute these commands in order. The script stops if a command fails.

~~~bat
call build_cells.cmd
python -B cell_batch.py minimal minus3 full
python -B screen_analysis.py minimal minus3 full
python -B compare_models.py
python -B controls.py
python -B additional_controls.py full minus3
python -B extract_one.py
python -B robustness.py
python -B thresholds.py
~~~

## Protocol and outputs

Each model tests the same 10 × 10 × 10 × 10 grid of L-type and rapid delayed rectifier conductance, maximal Na/Ca exchange current and maximal SR uptake. Each parameter ranges from 20 to 200% of its reference value in 20% increments. The minimal model retains three membrane currents and calcium cycling. The minus3 model omits the two background currents and the sustained inward current. The full model retains all currents.

The first stage integrates 35 s without stimulation. After 5 s of equilibration, the cell must remain below 0 mV for 30 s. From the saved state at 15 s, the second branch receives a 10-s sine wave at 4 Hz and 20 pA peak followed by 10 s without stimulation. A cell must fire during stimulation and at least twice afterward to qualify.

Inspect runs/grid_MODEL and runs/sine_MODEL for raw outputs, replacing MODEL with an argument above. The analysis writes results/screen_MODEL.csv and the intervention scripts write results/single_controls.csv, results/single_controls_minus3.csv and results/single_controls_full.csv. The endpoint and threshold checks follow the interventions. Expected numbers with memory are 219, 399 and 69 in command order. See [selection and follow-up](analysis/followup.md).

## Time-step and parameter controls

Continue in the same working copy after the primary block. The fine-step controls produce results/step_controls.csv for the adaptive analysis.

~~~bat
python -B fine.py minimal
python -B fine_grid.py
python -B fine_controls.py
python -B modifiers.py
python -B modifier_analysis.py
python -B matched.py
python -B matched_check.py
python -B volume_grid.py
python -B volume_example.py extract
~~~

## Independent integration and checks

~~~bat
call build_reference.cmd
python -B verify_cell.py
python -B duration.py
python -B volume_example.py adaptive
python -B volume_followup.py
call build_generic.cmd
python -B independent.py
python -B withdrawal.py
python -B boundary_checks.py
python -B adaptive_controls.py 5
python -B verify_table1.py
python -B verify_exchange.py
~~~

The argument 5 in `adaptive_controls.py 5` specifies the number of worker processes. Read [numerical controls](analysis/numerical_controls.md) for the comparison criteria. The verification scripts compare the calculated counts with the archived results for Tables 1 and 3 and Figure 11. Run the checksum test before regenerating results, since the simulations overwrite files.
