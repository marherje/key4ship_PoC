#!/bin/bash
# NuCLUE parameter study on GENIE ref_a: one run_quick.sh after the other (never in parallel).
#   nuclue_batch.sh <batch>     batch = metric | passes
# Each run writes $SND_PFA_DATA/scratch/quick/<tag>/quick.json; compare with
#   quick_eval.py or the summary printed at the end.
S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
Q=$S/run_quick.sh
H=SNDHadronicClusterer
nu() {  # tag dc dm T [extra json]
  $Q $1 nuclue "{\"$H.NuClueCriticalDistance\": $2, \"$H.NuClueFollowerDistance\": $3, \"$H.NuClueDepthScaleX0\": $4${5:+, $5}}"
}
case ${1:-metric} in
  metric)
    nu nu_d1_m1_T1 1 1 1
    nu nu_d1_m1_T2 1 1 2
    nu nu_d1_m1_T0.5 1 1 0.5
    nu nu_d1_m1_T4 1 1 4
    nu nu_d1.5_m1.5_T2 1.5 1.5 2
    nu nu_d0.7_m0.7_T2 0.7 0.7 2
    nu nu_d1_m2_T2 1 2 2
    nu nu_d1_m1.5_T2 1 1.5 2
    ;;
  gap)      # sampling gap: consecutive layers at zero depth distance
    G="\"$H.NuClueDepthGap\": 1"
    nu nu_g1_d1_T1 1 1 1 "$G"
    nu nu_g1_d1_T2 1 1 2 "$G"
    nu nu_g1_d1_T0.5 1 1 0.5 "$G"
    nu nu_g1_d1.5_T1 1.5 1.5 1 "$G"
    ;;
  cyber)    # CyberCluster (vertex axis) vs CyberClusterMod (own-fit axis)
    M3="\"$H.MergeRadiusMoliere\": [3, 3, 5.4], \"$H.MergeAngle\": 0.6"
    M2="\"$H.MergeRadiusMoliere\": [2, 2, 3.6], \"$H.MergeAngle\": 0.3"
    $Q cc_r3_a0.6 cybercluster "{$M3}"
    $Q ccm2_r3_a0.6 cyberclustermod "{$M3}"
    $Q ccm1_r3_a0.6 cyberclustermod "{$M3, \"$H.ConeAxisMode\": 1}"
    $Q ccm2_r2_a0.3 cyberclustermod "{$M2}"
    $Q ccm2_r3_a0.6_c0.2 cyberclustermod "{$M3, \"$H.ConeAngle\": 0.2}"
    ;;
  weak)     # weak points (unpaired views, cells wider than R_M,eff) only follow
    G="\"$H.NuClueDepthGap\": 1, \"$H.NuClueWeakFollow\": true"
    nu nu_w_d1_T1 1 1 1 "$G"
    nu nu_w_d1.5_T1 1.5 1.5 1 "$G"
    nu nu_w_d2_T1 2 2 1 "$G"
    nu nu_w_d1.5_T1_merge 1.5 1.5 1 "$G, \"$H.NuClueMergeAngle\": 0.05"
    nu nu_w_d1_T1_merge 1 1 1 "$G, \"$H.NuClueMergeAngle\": 0.05"
    ;;
  weakseed) # ... but an isolated weak point may seed
    G="\"$H.NuClueDepthGap\": 1, \"$H.NuClueWeakFollow\": true, \"$H.NuClueWeakSeed\": true"
    nu nu_ws_d1_T1 1 1 1 "$G"
    nu nu_ws_d1_T1_merge 1 1 1 "$G, \"$H.NuClueMergeAngle\": 0.05"
    nu nu_ws_d1.5_T1_merge 1.5 1.5 1 "$G, \"$H.NuClueMergeAngle\": 0.05"
    nu nu_ws_d1_T2_merge 1 1 2 "$G, \"$H.NuClueMergeAngle\": 0.05"
    ;;
  exact)    # leftover weak pass and halo, with the exact cone_compare (EXACT=1)
    export EXACT=1
    G="\"$H.NuClueDepthGap\": 1"
    W="$G, \"$H.NuClueWeakFollow\": true"
    nu nu_x_gap_halo2 1 1 1 "$G, \"$H.NuClueHaloDistance\": 2"
    nu nu_x_weak 1 1 1 "$W"
    nu nu_x_weak_halo2 1 1 1 "$W, \"$H.NuClueHaloDistance\": 2"
    nu nu_x_weak_halo2_merge 1 1 1 "$W, \"$H.NuClueHaloDistance\": 2, \"$H.NuClueMergeAngle\": 0.05"
    nu nu_x_weak_d1.5_halo2_merge 1.5 1.5 1 "$W, \"$H.NuClueHaloDistance\": 2, \"$H.NuClueMergeAngle\": 0.05"
    ;;
  exact2)   # wider dc and a far-reaching halo, so no energy is left out
    export EXACT=1
    G="\"$H.NuClueDepthGap\": 1, \"$H.NuClueMergeAngle\": 0.05"
    nu nu_x2_d2_halo4 2 2 1 "$G, \"$H.NuClueHaloDistance\": 4"
    nu nu_x2_d2_halo8 2 2 1 "$G, \"$H.NuClueHaloDistance\": 8"
    nu nu_x2_d1.5_halo8 1.5 1.5 1 "$G, \"$H.NuClueHaloDistance\": 8"
    nu nu_x2_d2_T2_halo8 2 2 2 "$G, \"$H.NuClueHaloDistance\": 8"
    ;;
  onset)    # cluster direction fitted on the onset only (AxisOnsetX0, AxisOnsetMinLayers)
    CM="\"$H.CriticalDistanceMoliere\": [2.0, 2.0, 3.6]"
    for x in 3 6 10; do
      $Q on_nu_x$x nuclue "{\"$H.AxisOnsetX0\": $x}"
      $Q on_cm_x$x cluemod "{$CM, \"$H.AxisOnsetX0\": $x}"
      $Q on_truth_x$x truth "{\"$H.AxisOnsetX0\": $x}"
    done
    $Q on_nu_x6_l2 nuclue "{\"$H.AxisOnsetX0\": 6, \"$H.AxisOnsetMinLayers\": 2}"
    $Q on_nu_x6_l5 nuclue "{\"$H.AxisOnsetX0\": 6, \"$H.AxisOnsetMinLayers\": 5}"
    ;;
  prior)    # fitted slopes combined with a beam-axis prior (AxisBeamPrior, rad per projection)
    CM="\"$H.CriticalDistanceMoliere\": [2.0, 2.0, 3.6]"
    for sp in ${PRIORS:-0.05 0.1 0.2}; do
      $Q pr_nu_$sp nuclue "{\"$H.AxisBeamPrior\": $sp}"
      $Q pr_cm_$sp cluemod "{$CM, \"$H.AxisBeamPrior\": $sp}"
    done
    $Q pr_truth_0.1 truth "{\"$H.AxisBeamPrior\": 0.1}"
    ;;
  passes)   # on the best metric point: BEST="dc dm T", with the sampling gap
    set -- ${BEST:-1.5 1.5 1}
    G="\"$H.NuClueDepthGap\": 1"
    nu() { $Q $1 nuclue "{\"$H.NuClueCriticalDistance\": $2, \"$H.NuClueFollowerDistance\": $3, \"$H.NuClueDepthScaleX0\": $4, $G${5:+, $5}}"; }
    nu nu_best_d2 2 2 $3
    nu nu_best_d1.5_m2 $1 2 $3
    nu nu_best_halo1 $1 $2 $3 "\"$H.NuClueHaloDistance\": 1"
    nu nu_best_halo2 $1 $2 $3 "\"$H.NuClueHaloDistance\": 2"
    nu nu_best_merge $1 $2 $3 "\"$H.NuClueMergeAngle\": 0.05, \"$H.NuClueMergeRayMoliere\": 4"
    nu nu_best_halo2_merge $1 $2 $3 "\"$H.NuClueHaloDistance\": 2, \"$H.NuClueMergeAngle\": 0.05"
    nu nu_best_rhoc_lo $1 $2 $3 "\"$H.NuClueCriticalDensity\": [0.01, 0.02, 0.1]"
    nu nu_best_rhoc_hi $1 $2 $3 "\"$H.NuClueCriticalDensity\": [0.04, 0.08, 0.4]"
    ;;
esac
