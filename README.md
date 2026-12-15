# flashmatch
A maximum likelihood-approach to match charge and light signals in DUNE-FD

## "fm" macros
You should run in sequence the following macros:
```
fm_distributions.cpp
fm_parametrizer.cpp
fm_ana.cpp
```

All the parameters are defined in **config.json**.
Here is a brief description of the parameters:
`max_nfiles`: the maximum number of files to be processed. Set it to a large number to process all the files in the input directory.
`n_opdet`: number of optical detector (it should be removed).
`input_dir`: the directory where the input files are located.

The reconstructed energy of a cluster with charge $Q$ [ADC·tick] and drift time $dt$ [us] is
$E = Q\,e^{dt/\tau}\,k$, with the `ana_config.json` parameters:
`electron_lifetime` ($\tau$, [us]), the electron lifetime of the simulation;
`charge_to_energy` ($k$, [MeV/(ADC·tick)]), $C_{cal} W_{ion}/(\beta R_c)$ with $C_{cal}=195.85$, $W_{ion}=23.6$ eV, $\beta=0.83$, $R_c=0.63$ (from Maritza);
`drift_velocity` [cm/us], used to reconstruct the drift coordinate.
They replace the deprecated `fm_calibrator.cpp` and its `MLL_Calibrator_*.root` file.
Output files are named `MLL_<Step>_<geom_identifier>[...].root` (before Dec 2026 they also
carried a `_charge` tag after the geometry).


**fm_distributions:** The script produces the *Reconstruction Probability vs Expcted #PE* plot, which
describes the probability of registering a hit and clusterise that hit in a Flash given the expected number of photoelectrons.
In addition, it constructs alsto the *Expected #PE vs Reco #PE* plot, which describes the relationship between the expected and reconstructed number of photoelectrons in a flash.
For convenience, it creates a TTree with the Cluster-Flash infos to be used in the next step of the analysis.

**fm_parametrizer:** it fits the *Reconstruction Probability vs Expcted #PE* plot with a sigmoid function, and the *Expected #PE vs Reco #PE* plot with a sigmoid-like
function, and the projection of the *Expected #PE vs Reco #PE* plot with a lognormal fognormal function.

**fm_ana:** This macro complutes the loglikelihood on (true)Cluster-(true)Flash pairs and compare it with a random
matching given by another CLuster with the same Flash.
