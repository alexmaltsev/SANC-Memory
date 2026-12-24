# Inducing dormancy in spontaneously firing cells

In the 4 Hz screen, each cell had the same L-type calcium conductance throughout the calculation. To follow the transition from spontaneous firing to dormancy, we selected cells that exhibited memory at reduced conductance and fired regularly at the reference conductance. The selection yielded 66 four-component cells, two cells lacking three currents and 61 full-model cells.

## Stimulation after a reduction in conductance

We used the CellML equations and LSODA to simulate 35 s at 0.464 nS/pF. During the last 10 s, regular firing required at least 15 action potentials, a rate of 1.5–4.5 Hz, a cycle length coefficient of variation below 0.10, a minimum voltage below −40 mV and a peak above 0 mV.

After reducing conductance, we allowed 20 s for equilibration and recorded a 10-s baseline. From that state, we simulated 10 s with or without a sine wave, followed by 10 s without stimulation. We extended selected recordings by 30 s to assess persistence.

The initial stimulus was 4 Hz at 20 pA peak. We also used the frequency closest to the original firing rate of each cell (2, 3 or 4 Hz), either maintaining the 20 pA peak or adjusting it to 5 pA per Hz to keep charge per half-cycle constant. We counted action potentials in each cycle separately. The results are in [switch_protocol.csv](../results/switch_protocol.csv).

## Matched parameter changes

We varied one parameter at a time in the 219 four-component cells that exhibited memory in the initial screen. After each change, we reassessed spontaneous firing, the response to stimulation and subsequent firing. Cells that resumed spontaneous firing before stimulation no longer qualified for the dormant-cell test. These selected cells cannot estimate the prevalence of memory in the entire grid. The separate analysis of 108 parameter combinations per model did not select cells on the basis of their response.
