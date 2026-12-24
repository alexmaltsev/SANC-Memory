# Additional numerical controls

## Interpretation

Figure 12B uses four-component cells selected for memory in the original 4-Hz search. We tested a separate question in these same 219 cells before stimulation. We increased each cell's original L-type conductance by 20% and then compared otherwise identical simulations with SR calcium cycling intact or with both uptake and release disabled. We repeated the comparison at the original conductance. Neither a stimulus nor a holding current was applied. Thus, these are checks of spontaneous AP generation, not additional memory trials.

The counts use the interval from 5 to 35 s after initialization and the original upward 0 mV crossing criterion with a minimum interval of 100 ms. The first 5 s were excluded throughout. At the higher conductance, the intact CPU replay reproduced the AP counts from the original runs for each of the 219 parameter sets. Of these, 204 fired. With uptake and release disabled from initialization, no cell reached 0 mV at the higher conductance at either 0.01 or 0.005 ms. This finding is specific to the tested conductances, initialization, AP threshold, observation interval and model. Subthreshold depolarization can still occur.

At the original conductance with SR cycling disabled, one cell (key 8110) fired 51 APs in the 30-s recording. Repeating this cell at 0.005 ms confirmed the count. Thus the negative result at the increased conductance does not establish a universal requirement for SR calcium cycling in all pacemaker models.

## Files and reproduction

The table additional_controls.csv also gives counts with and without the first 250 ms after stimulation. The current-switch comparison concerns the 13 cells that showed memory at constant 5 pA and lost it at constant 10 pA, among the 15 cells dormant at both currents. The primary analysis counts all APs in the 10 s after stimulation.

Run python -B summary.py from this directory with NumPy to reproduce the summary from the included results. Input files include results/matched_raw.csv and common_pool_extension/results/at_offset.csv relative to the simulations directory. No solver build is required for this check.

To repeat the simulations, use a working copy on Windows with Visual Studio 2022 Build Tools and NumPy. Keep the original directory structure. In this folder run `compile.cmd` to build the intact solver. Then change to sr_check and run the following commands in that directory.

    compile.cmd
    python -B intact.py 100
    python -B run.py 100
    python -B fine.py 200
    python -B single.py 200

The argument is the number of integration steps per millisecond. Both solvers use the same double precision Euler update and record voltage at 1-ms intervals. The intact source is in controls. The release-disabled header in sr_check changes only the release constant ks to zero. The scripts for this arm also set Pup (state slot 31) to zero before integration. Free network and junctional SR calcium were initialized at 1 mM with equilibrated calsequestrin. The scripts check that both concentrations remain constant in the disabled runs.

The starting.npz arrays x, p and key retain the exact initial states, settings and model identifiers for the reference and gCaL1.2 arms of the matched study, in that order. The first 219 rows have the original conductance. Each remaining row differs from its paired row only in gCaL. The files intact_100.csv, counts_100.csv, counts_200.csv and original_8110_200.csv give individual results. A guard of zero means that the solver detected no numerical error. AP_5_35 and AP_25_35 count events during the final 30 and 10 s, respectively. last_ms includes initial equilibration. The optional negative-threshold counts are raw crossings and do not define APs.
