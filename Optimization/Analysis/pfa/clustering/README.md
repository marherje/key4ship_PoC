# 3D clustering and cluster-description studies

The scripts behind the ClusterOnset / ShowerVariables study (docs/snd_pfa_progress.md, phase 6)
and the 3D-clustering comparison (Claude Doc "3D Clustering in the SND", rounds 1 and 2).
Everything here runs from the repository; nothing depends on where it is checked out.

- Code paths are taken from the script's own location.
- Data paths come from `SND_PFA_DATA` (default `/eos/experiment/ship/user/marquezh/snd_pfa`).
  Inputs are read from `$SND_PFA_DATA/genie`, `$SND_PFA_DATA/calib` and `$SND_PFA_DATA/scratch/...`,
  and outputs are written there. Nothing large goes to AFS.

Environment: `source init_key4ship.sh` (key4hep 2026-04-08 since 2026-10-24; the studies of 2026-10-21 to 24 ran on 2026-02-01). The MOBO metrics also need
`Optimization/mobo/.venv`. Heavy steps submit to HTCondor (`launch_*.sh`). The `run_*.sh`
drivers run locally, one process at a time, under `nice`: check
`/sys/fs/cgroup/user.slice/user-$(id -u).slice/cpu.pressure` before and after (CLAUDE.md).
Do not rebuild while HTCondor jobs are running: they use the installed libraries.

## Algorithms under test

`SNDHadronicClusterer.Algorithm`, chosen in job6 with `PFA_HADRONIC_ALGORITHM`:

| Value | What |
| --- | --- |
| `cluemod` | CLUE3D adapted to the SND (default) |
| `cybercluster` | CyberPFA cone linking + AxisMerging |
| `cyberclustermod` | the same with the cone axis fitted on the shower itself (`ConeAxisMode`), not pointed from the vertex |
| `k4clue` | official key4hep CLUE3D |
| `arbor` | Arbor on the layer points |
| `arborhits` | Arbor on hits; also writes root and trunk for ClusterOnset |
| `choose` | Classify, then choose: NuCLUE (EM specialist) and NuCLUE + axis merge (hadronic specialist), an EM/hadron logistic regression per shower (`classifier_em_hadron.json`, loaded by job6) |
| `hybrid` | per-cluster hybrid (round 4 negative result) |
| `nuclue` | NuCLUE: CLUE3D in shower units (transverse in R_M,eff, depth in X0) with the sampling gap, a far halo and the vertex-pointing merge (`SNDNuClue.h`; defaults = round 3's choice) |
| `truth` | ceiling: points grouped by their dominant MC particle |

Properties that k4run cannot take on its command line (lists) are set through `job6_scan.py`:
`JOB6=<job6 options file> SCAN_PROPS='{"Alg.Property": value}' k4run job6_scan.py`.

## Files

| Script | Role |
| --- | --- |
| `layer_depth.py` | Cumulative X0 / lambda_I along the beam axis of a compact, and the materials' Moliere radii |
| `cluster_descr_study.py`, `cluster_descr_report.py` | Python prototype of the shower and onset variables per 3D cluster, and the AUC tables |
| `launch_descr_reco.sh`, `launch_descr_study.sh` | HTCondor: job1 -> job4 -> job6 on calibration guns; the prototype study per sample |
| `axis_proto.py`, `axis_proto2.py` | Prototypes of the shower-axis fit (resolution on e- guns) |
| `run_dcscan.sh`, `dcscan_guns.py` | CLUE3D critical-distance scan in Moliere radii; completeness of single-particle showers |
| `onset_eval.py` | ClusterOnset classes and AUCs on a GENIE PFA file, by truth label |
| `cone_compare.py` | Purity, completeness, unclustered energy, pointing, E_had / E_nu per algorithm (GENIE) |
| `run_clustering_study.sh`, `run_clustering_analysis.sh` | Round 1: four algorithms on GENIE and on guns on two geometries; the figures of merit |
| `launch_variant_guns.sh`, `geo_compare.py` | Guns on a geometry variant (HTCondor); leading-cluster classes, AUCs and axis per gun |
| `invariance.py`, `invariance_stat.py` | Fixed-layout check: the same geometry shifted along z gives the same reconstruction |
| `launch_scan.sh`, `scan_summary.py` | Round 2: one HTCondor job per configuration; the summary table |
| `launch_zone_sims.sh`, `launch_zone_reco.sh`, `zone_summary.py` | Round 2 zone study: guns in the middle, 20 and 10 layers before the end of the SiTarget; reconstruction with every algorithm; the summary |
| `run_quick.sh`, `quick_eval.py`, `nuclue_batch.sh` | Local iteration (~1 min per configuration): job6 + job7 + figures of merit from the RNTuples alone (`EXACT=1` adds `cone_compare.py`: quick_eval's completeness does not see unclustered energy); the NuCLUE parameter batches |
| `efound_zone.py` | Electron-cluster finding and direction in nu_e CC by vertex detector |
| `edir_proj.py` | Electron direction error by projection (x, y slope) and vertex detector; the MTC's y slope is the weak one. Studies of `AxisOnsetX0` (worse) and `AxisBeamPrior` (beam prior 0.07 rad: 108 -> 81 mrad for NuCLUE) via `nuclue_batch.sh onset|prior` |
| `launch_topo_sims.sh`, `topo_eval.py`, `topo_plots.py`, `props_topo.json` | Round 5: standardized neutrino-like topologies T1-T7 (several particles from one vertex, 4 angles x 3 depths x 2 geometries); per-particle purity/completeness/F1 and separation; figures into plots/round5 |
| `merge_diag.py` | Which axis merges are right or wrong on GENIE truth, and type-aware rules |
| `genie_variant.py` | GENIE generated and simulated on any geometry (MOBO's generation step), files kept |
| `props_round4.json`, `props_round4b.json`, `props_axis.json`, `props_choose*.json` | Round 4 configurations (zones2: base20 + t00184, guns 40/20/10 planes before the SiPad, GENIE on base20); `launch_zone_reco.sh` with `RUN_TAG=r4` (`REUSE=1` keeps the tracks) |
| `classify_study.py`, `make_choose_props.py`, `classifier_em_hadron.json` | EM/hadron classifier for `choose` |
| `fragments.py`, `gun_quick.sh` | Where a gun's energy goes outside its leading cluster; one configuration on one gun sample locally |
| `paper_plots_r3.py` | Round-3 figures (paper_plots.py is round 4) |
| `props_v3.json`, `paper_style.py`, `nuclue_topo_test.sh` | Paper v3 (current): the five configurations (truth, NuCLUE, k4CLUE, CyberClusterMod, ArborMod) run with `RUN_TAG=r6`; the shared figure style (reds and blues, a marker and line style per algorithm, readable in black and white); local NuCLUE variant test on seven topology samples |
| `shower_dir_eval.py` | Round 7 (2026-10-27): direction of the shower (everything visible but the muon; tau -> mu counts as the muon) and missing p_T, from the EventPFA columns `shw_*` / `ptmiss_*` of PFASummaryWriter; six estimators (all hits / 3D-cluster hits / PFO, reco or true vertex, true-muon-free ceiling), paired across configurations, per category incl. nu_tau CC by decay channel. Run on `zones2/base20/G/{genie,nutau}` with `ZONES=G RUN_TAG=r7 REUSE=1 launch_zone_reco.sh ... props_v3.json` |
| `launch_round3_prior.sh` | Round 3b: NuCLUE with its defaults and every algorithm with `AxisBeamPrior = 0.07` |
| `props_round3.json` | Round-3 configurations for the zone study (`RUN_TAG=r3 launch_zone_reco.sh <geometry dir> props_round3.json`; key `alg@label` runs an algorithm twice) |
| `paper_plots.py` | The paper figures (guns per depth, scorecard, GENIE summary, E_reco/E_true, electron direction, paired tests), 68 % bootstrap errors, into `$SND_PFA_DATA/plots/$RUN_TAG` (default r6; `topo_plots.py` likewise) |
| `launch_round3.sh` | Round 3 (key4hep 2026-04-08): best configuration of every algorithm + CyberClusterMod + NuCLUE ablation on HTCondor, into `scratch/scan3` |
| `merge_pairs.py` | Which pairs of 3D clusters are fragments of one particle (vertex angle, distance to the ray, depth); greedy-merge gain |
| `k4clue_repro/` | Standalone reproducer of the k4CLUE 01-00-09 heap corruption (fixed in 01-01-00) and the key4hep-spack fix (patch + PR text) |

## Reproducing the results

**Round 1** (four algorithms, GENIE ref_a e11 + guns on the baseline and MOBO trial t00184):

```bash
Optimization/Analysis/pfa/clustering/run_clustering_study.sh     # job6 + job7, ~40 min, local
Optimization/Analysis/pfa/clustering/run_clustering_analysis.sh  # -> $SND_PFA_DATA/scratch/clustering/analysis
```

**Round 2, parameter scan** (one job per configuration; the grid used on 2026-10-24):

```bash
L=Optimization/Analysis/pfa/clustering/launch_scan.sh
$L cluemod_f1 cluemod '{"SNDHadronicClusterer.CriticalDistanceMoliere": [1.0, 1.0, 1.8]}'
$L arbor_w3_r1.5 arbor '{"SNDHadronicClusterer.ArborDepthX0": 3, "SNDHadronicClusterer.ArborRadiusMoliere": [1.5, 1.5, 1.5]}'
$L k4clue_dc2_rc0.01 k4clue '{"K4CLUE3D.CriticalDistance": 2, "K4CLUE3D.FollowerDistance": 2, "K4CLUE3D.MinLocalDensity": 0.01}'
$L truth truth '{}'
# ... the full grid is in the Claude Doc, section 8
python3 Optimization/Analysis/pfa/clustering/scan_summary.py $SND_PFA_DATA/scratch/scan summary.json
```

**Round 2, zone study** (fixed MOBO layout; geometries rendered with
`Optimization/Simulation/geometry/config.py --output $SND_PFA_DATA/scratch/zones/<geo>/geometry.xml`):

```bash
C=Optimization/Analysis/pfa/clustering; Z=$SND_PFA_DATA/scratch/zones
$C/launch_zone_sims.sh $Z/base e-:5 e-:20 gamma:5 pi+:10 mu-:10 proton:1.5 e-:5:30
$C/launch_zone_sims.sh $Z/t00184 e-:5 e-:20 gamma:5 pi+:10 mu-:10 proton:1.5 e-:5:30
# props.json: the configuration of each algorithm (the one kept by the scan)
$C/launch_zone_reco.sh $Z/base $Z/props.json
$C/launch_zone_reco.sh $Z/t00184 $Z/props.json
python3 $C/zone_summary.py $Z $Z/zone_summary.json
```

The `props.json` of 2026-10-24:

```json
{"cluemod": {"SNDHadronicClusterer.CriticalDistanceMoliere": [1.0, 1.0, 1.8]},
 "cybercluster": {"SNDHadronicClusterer.MergeRadiusMoliere": [3.0, 3.0, 5.4], "SNDHadronicClusterer.MergeAngle": 0.6},
 "k4clue": {"K4CLUE3D.CriticalDistance": 2.0, "K4CLUE3D.FollowerDistance": 2.0, "K4CLUE3D.MinLocalDensity": 0.01},
 "arbor": {"SNDHadronicClusterer.ArborDepthX0": 3.0, "SNDHadronicClusterer.ArborRadiusMoliere": [1.5, 1.5, 1.5]},
 "arborhits": {"SNDHadronicClusterer.ArborDepthX0": 3.0, "SNDHadronicClusterer.ArborRadiusMoliere": [1.0, 1.0, 1.0]},
 "truth": {}}
```

## Known issues

- k4CLUE: on key4hep 2026-02-01 (k4CLUE 01-00-09) it needed three workarounds. Since the move to
  2026-04-08 (k4CLUE 01-01-00):
  * padding is no longer needed (the heap corruption is fixed): `SNDClusterPoints.K4CluePadTo`
    stays a property, 0 = off. The round-2 k4CLUE figures were taken WITH padding, which biased
    them (exact completeness 0.46 instead of 0.73); they are redone in round 3;
  * the extra encoding key is STILL needed: 01-01-00 still reads the cellID encoding under CLD's
    `ECalBarrelCollection`, whatever its input is called, so `K4ClueEncodingKey` defaults to it;
  * `lib64` on the library path in `init_key4ship.sh` stays until the key4hep-spack fix in
    `k4clue_repro/` is merged.
- A Gaudi job sometimes aborts at teardown (`free(): invalid pointer`) after every event has been
  processed. job7 then has to be rerun for that output.
