# Additional tests for the common-pool model

## Scope

The single-cell tests compare post-stimulus firing after a reduction in L-type calcium conductance or application of a holding current. The coupled-cell tests examine how peripheral cells contribute to firing during local acetylcholine exposure.

## Reproduce the study

Start in `simulations/common_pool_extension` with the [Python environment](../README.md#check-the-supplied-results) active. To check the recordings and draw Figures 7, 9, 12 and 13, run these commands.

~~~bat
python -B verify_recordings.py
python -B newfigs.py
python -B local_ach.py
~~~

The verification step calculates the junctional current in Figure 13G from the voltage traces. The plots are written to `figures_rebuilt`. Figure 7 and the SR volume comparison read grid data from [results](../results/).

### Recalculate the recordings

Use a working copy and the [Windows C++ toolchain](../README.md#simulation-environment). The solver uses double precision. The single-cell analysis starts from 129 parameter sets selected in [switch_protocol.csv](switch_protocol.csv).

~~~bat
call compile.cmd
python -B trial.py
python -B fine_hold.py
python -B extended.py
python -B at_offset.py
python -B volume3.py
~~~

To compare calcium channel activation curves, build the solver with a variable fraction of Cav1.3 conductance.

~~~bat
python -B build_iso.py
call iso.cmd
python -B iso_scan.py
python -B iso_fine.py
~~~

For local acetylcholine exposure, use the following commands after `compile.cmd`.

~~~bat
python -B confirm.py
python -B second.py
python -B dose.py
~~~

The optional parameter searches are in `array_test.py`, `isol.py` and `pilot2.py`. Repeat the recording checks and plotting commands above after recalculation.

## Single-cell experiments

* three_hz.csv lists records for the full model, the variant without three currents (minus3) and the four-component model (minimal). Identify cells by model and key together. At bias 0, gCaL was lowered after the 35-s spontaneous interval. At 5 or 10 pA, gCaL remained 0.464 nS/pF and the constant holding current was introduced then maintained. A control was followed in the absence of sine-wave stimulation. The dormancy check includes the 10 s before the stimulus and 20 s of the parallel control. The full model had 61 distinct spontaneous reference configurations. Two four-component parameter sets share a reference configuration when gCaL is restored. All counts are simulations, not independent experimental replicates.
* In three_hz.csv, valid=0 denotes a numerical exclusion, not an absence of memory. The numerical checks flag a nonfinite state, calcium at or below zero, membrane potential outside −160 to 100 mV, or an error in release-channel occupancy. Blank AP counts were not evaluated. Trials of holding current in the four-component model and the variant lacking three currents frequently failed the numerical checks. Table 2 reports the reduction of gCaL for all three models and both holding currents for the full model.
* For a valid dormant cell, evoked counts APs during the 10-s stimulus and every indicates a single AP in every cycle. Post counts the first 10 s after cessation and delayed omits the first 250 ms. Reset_nsr replaces network SR free calcium alone. Reset_both replaces free network and junctional calcium and the calcium-bound fraction of calsequestrin. Transfer assigns the stimulated values of these three variables to the unstimulated cell. Off means uptake was set to zero at the start of the sine wave. The intervention columns are populated for responders and selected examples.
* fine_full.csv repeats the full-model tests at 0.005 ms. The only difference in eligibility was key 2686 at 10 pA. That case was also examined at 0.0025 ms in borderline.csv. extended.csv compares the illustrated responses with parallel controls over a longer period. It also includes the full-model reference configuration (4444), selected 4 Hz replays and a volume check after prior spontaneous firing. In the latter protocol doubling the volume left the cell firing before stimulation. That result is separate from Figure 10, in which the conductance was reduced at initialization.
* at_offset.csv contains 15 matched full-model parameter sets, four combinations of holding current during and after stimulation, and two integration steps. Control_APs counts events after the identical change in holding current with no sine wave. In set 2667, changing from 10 to 5 pA without stimulation triggered firing. Sets 2667 and 2859 were excluded from the 13 pairs differing in memory at the two constant currents. Within each pair, the cells had identical stimulation histories up to the instant the holding current changed.
* isoforms.csv and iso_fine.csv give the post-stimulus AP counts for Figure 12C at two time steps. The comparison includes cells that fired spontaneously before the intervention and became dormant afterward. See [Maltsev et al., 2022](https://doi.org/10.1085/jgp.202113061) for the channel parameters.

## Local ACh experiments

We selected the example in Figure 13 after varying array geometry, cell properties, coupling and acetylcholine (ACh) concentration. The range-finding results are supplied as pilot.csv, pilot2.csv and isolated.csv. No prevalence or optimal concentration can be inferred.

* The full-model cell parameters in array_test.py are fg, fp, fk and fn for the central cells and dg, dp, dk and dn for the peripheral cells. In order these are gCaL (nS/pF), Pup (mM/s), gKr multiplier and NCX multiplier. The gap parameter is conductance in nS per pair. The central square and surrounding cells initially evolve separately for 15 s with 1 mM initial free calcium in both SR compartments. For the peripheral cells without uptake, Pup=0 throughout, including initialization. No sine wave is applied. The central square alone receives ACh (µM) for 4 s after 10 s of coupling. Application and removal are instantaneous. The four ACh effects in step.h act directly on IKACh, ICaL, If and uptake. Nearest neighbors are coupled across shared edges, and outer boundaries have no flux.
* confirm.csv contains the 5 × 5 comparisons. The intact, pump-off, and uncoupled traces in Figure 13 are from map.npz, the direct simulation of all 25 cells. Finer halves the step, strong tests 10 µM, and the three timing checks delay ACh by 75, 150 and 225 ms. Offsets also delay the end of the pulse. Normal_pre and no_pump_pre refer to the last 5 s before the pulse. Wash covers the next 4 s after removal. Counts with suffix fc or dc refer to the central and corner cells in the array. Acute denotes blocking peripheral uptake at ACh onset only. Disconnected denotes uncoupling at ACh onset. In the isolated branch of confirm.csv only the central cells were returned to their isolated state. Use dose_5.csv and dose_7.csv for the two fully isolated controls.
* dose_5.csv and dose_7.csv compare intact coupling, isolated cells, restoration of network SR calcium alone, and restoration of both SR compartments to the time-matched quiescent peripheral state (25 s). For the timing and step controls in confirm.csv and second.csv, the peripheral reset used the quiescent state immediately before coupling (15 s). The second array has 5 × 5 central cells with gCaL 0.464, Pup 12, and both multipliers at unity. The 24 peripheral cells have the same parameters as in the smaller array. See second.csv and dose_7.csv. The 0.6 nS case is reported in the main text.
* fig13_junctions.csv gives the mean inward current per connection across the 12 central–peripheral edges. For each connection the current in pA equals 0.6 times the difference between peripheral and central Vm in mV. We averaged this current over the interval from 150 to 50 ms before the center crossed zero, then across all connections. We used all 16 crossings in the last 5 s before ACh and the nine crossings whose entire analysis interval fell inside the pulse. This descriptive measurement is not a direct measurement of ionic current in experimental SAN cells.
### Recording format

The drivers save voltage (mV), free network SR calcium (mM) and free junctional SR calcium (mM) at 1 ms intervals. The files in this repository retain the variables and time windows used in the figures, movies and checks at their original precision. For coupled cells, the second dimension indexes sites. The `ref` array in `map.npz` maps row-major cell indices to sites. The last number in each extended recording filename denotes integration steps per millisecond.

## Comparing the same cell at two holding currents

The paired_currents.csv file combines three_hz.csv and at_offset.csv by full-model key at the original 0.01 ms step. Of 61 selected firing cells, 31 were dormant at 10 pA. Fifteen of these were also dormant at 5 pA. The other 16 became dormant only at 10 pA. The 18 cells with memory at 10 pA comprised two of the former and all 16 of the latter.

In AP_X_Y, X is the holding current in pA before and during the sine wave and Y the holding current during the following 10 s. Counts refer to those 10 s. Control_X_Y refers to the same protocol without the sine wave. Blank cells denote comparisons outside the matched group. At 0.005 ms, one additional parameter set was dormant and exhibited memory at 10 pA. The 15 paired classifications were unchanged.
