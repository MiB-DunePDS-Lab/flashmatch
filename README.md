# flashmatch
A maximum likelihood-approach to match charge and light signals in DUNE-FD

## Workflow
Every step reads `./configs/ana_config.json` from the working directory, which names the
sample config; inputs and outputs are in the sample's `input_dir`.
`launch_workflow.sh` runs the whole chain:

| Step | Reads | Writes |
|---|---|---|
| `fm_distributions.cpp` | `SolarNuAnaMerged.root`, visibility map | `MLL_Distributions_<geom>.root` |
| `fm_parametrizer.cpp` | Distributions | `MLL_Parametrizer_<geom>.root` |
| `fm_ana.cpp` | Distributions (cluster-flash tree), Parametrizer | `MLL_AnaOutput_<geom>_LoopOn{TPC,PDS}Clusters.root` |
| `fm_Offline.cpp` | `SolarNuAnaMerged.root`, Parametrizer | `MLL_Offline_<geom>.root` |
| `fm_maker.cpp` | `SolarNuAnaMerged.root`, Parametrizer | `MLL_Features_<geom>[_preselected].root` |
| `fm_LightGBM.py` | Features | `MLL_LightGBM_<tag>_*` |
| `fm_match_quality.py` | Features, LightGBM model | `MLL_MatchQuality_<tag>*` |

`<geom>` is the `geom_identifier` of the sample and `<tag>` = `<geom>[_preselected]`.
Before Dec 2026 every name also carried a `_charge` tag after the geometry.
`MLL_Parametrizer_<geom>.root` is the file LArSoft's `LikelihoodInputDir` expects.

Optional ML steps: `fm_optimization.py` (hyperparameter search,
`MLL_LightGBM_optimization_<tag>.csv/_best.json`) and `fm_test.py` (final model with the
best parameters, `MLL_LightGBM_final_<tag>_*`).

**fm_distributions:** The script produces the *Reconstruction Probability vs Expected #PE* plot, which
describes the probability of registering a hit and clusterise that hit in a Flash given the expected number of photoelectrons.
In addition, it constructs also the *Expected #PE vs Reco #PE* plot, which describes the relationship between the expected and reconstructed number of photoelectrons in a flash.
For convenience, it creates a TTree with the Cluster-Flash infos to be used in the next step of the analysis.

**fm_parametrizer:** it fits each expected-PE projection of the *Expected #PE vs Reco #PE*
plot with a lognormal, then fits the trends of its two parameters (log MPV and sigma)
versus the expected PE between `fit_trend_low` and `fit_trend_up`. The lognormal is the
only model. The file also stores the sample's `trend_thr` and the `charge_to_energy` of
`ana_config.json` as `TParameter<double>` objects: the parametrization is valid only with
them, and LArSoft reads them from the file.

**fm_ana:** This macro computes the loglikelihood on (true)Cluster-(true)Flash pairs and compares it with a random
matching given by another Cluster with the same Flash.

**fm_Offline:** likelihood matching on every candidate flash of the event, compared with
the cheat and max-PE choices (efficiency versus drift).

**fm_maker:** one feature row per (cluster, candidate flash) pair (`feature_tree`) and
one row per event (`event_tree`), the input of the ML steps.

**fm_LightGBM.py:** LambdaRank ranker of the candidate flashes. Outputs: `_model.txt`,
`_test_events.csv`, `_performance.txt`, `_thesis_objects.root` and the PDF figures
(GBDT schematic, SHAP beeswarm and dependence; the first tree needs Graphviz).

**fm_match_quality.py:** stage-2 classifier accepting or rejecting the ranker's choice.
Outputs: `.root`, `_classifier_{any,target}.txt`, `_eff_vs_purity.pdf`,
`_working_points.{csv,txt}`, `_test_events.csv`.

## Configs
`configs/ana_config.json`:
- `ana_file_name`, `visibility_dir` (holds `dunevis_<geom>.root`), `sample_config_file`;
- `light_yield` [photons/MeV], `arapuca_pde`, `min_visibility` (floor of the visibility);
- `electron_lifetime`, `charge_to_energy`, `drift_velocity` (energy reconstruction, below);
- `pe_up` (PE range of the distributions), `yz_fiducial_cut`, `x_fiducial_cut` [cm]
  (fiducial volume of `fm_distributions`), `q_cut_high` (cluster charge upper cut);
- `n_combinations` (fake clusters per event in `fm_ana`), `loop_on_tpc_clusters`;
- `use_preselection` (candidates must pass `AdjOpFlashPreselection`);
- `target_flash`: the target ("cheat") flash of a cluster, among its own adjacent flashes
  that are preselected, on plane 0 and with purity > 0: `max_pe` (largest total PE, as
  SolarNuAna's cheat) or `max_signal_pe` (largest PE × purity, default). It feeds the likelihood
  inputs (`fm_distributions`), label 2 (`fm_maker`) and the cheat of `fm_Offline`.
  SolarNuAna's `MatchedOpFlash*` is not used: in cheat mode it is not reset between the
  clusters of an event;
- optional, feature maker: `close_abs_dt`, `near_dt_min`, `near_dt_max` [us],
  `hit_exp_threshold` [PE], `min_flash_nhits` (offline NHits cut on candidates, 0 = off);
- optional, offline adjacency ellipse (off by default; `fm_distributions`, `fm_Offline`,
  `fm_maker`): the adjacent flashes are cut as if SolarNuAna had used a smaller ellipse, before
  the target is chosen, so it can only shrink the production one.
  - `adj_ellipse_r` [cm]: maximum Y–Z distance between cluster and cathode (plane 0) flash. One
    value is a fixed radius. More values are radii at the `adj_ellipse_dt` nodes [us] of
    dT = t_cluster − t_flash, linear in between and constant outside: a radius that depends
    on the drift the pair implies (dT = 0 at the anode).
  - `adj_ellipse_r_other` [cm]: 3D radius for membrane and end-cap flashes (0 = keep them all).
  - `adj_cathode_only` (true/false, default false): drop every membrane and end-cap flash, so
    only cathode flashes are candidates. The likelihood is fitted on the cathode OpDets only.

  In dune10kt `adj_ellipse_r` applies to every flash.
- optional, ML steps: `split_key`, how events go to train/validation/test (70/15/15):
  `event_id` (default, seeded shuffle of the event index) or `truth` (by a hash of the rounded
  true energy and position, so samples that share events share the split and their
  comparisons are paired).

Sample configs (`configs/<sample>.json`): `input_dir`, `geom_identifier`,
`fit_trend_low`, `fit_trend_up` (expected-PE range of the trend fits), `trend_thr`
(above it the likelihood uses the fitted trends, below the per-bin fits), `q_cut_low`.

Geometry configs (`configs/<geom>.json`): `n_opdet`, `anode_x`, `reflected_light`,
`xe_light`, `opdets_per_plane`.

The reconstructed energy of a cluster with charge $Q$ [ADC·tick] and drift time $dt$ [us] is
$E = Q\,e^{dt/\tau}\,k$, with the `ana_config.json` parameters:
`electron_lifetime` ($\tau$, [us]), the electron lifetime of the simulation;
`charge_to_energy` ($k$, [MeV/(ADC·tick)]), $C_{cal} W_{ion}/(\beta R_c)$ with $C_{cal}=195.85$, $W_{ion}=23.6$ eV, $\beta=0.83$, $R_c=0.63$ (from Maritza);
`drift_velocity` [cm/us], used to reconstruct the drift coordinate.
They replace the deprecated `fm_calibrator.cpp` and its `MLL_Calibrator_*.root` file.

## Studies
`studies/<topic>/` holds the scripts of a study documented in the analyses notes;
each has its own README.
