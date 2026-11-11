#!/bin/bash
# Round 3 (key4hep 2026-04-08, tracker e11r): the best configuration of every algorithm from
# rounds 2-3, plus CyberClusterMod and NuCLUE, one HTCondor job each (launch_scan.sh) into
# $SND_PFA_DATA/scratch/scan3. Summary: scan_summary.py on that directory.
S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
L=$S/launch_scan.sh
H=SNDHadronicClusterer
M3="\"$H.MergeRadiusMoliere\": [3, 3, 5.4], \"$H.MergeAngle\": 0.6"
NU="\"$H.NuClueCriticalDistance\": 1, \"$H.NuClueFollowerDistance\": 1, \"$H.NuClueDepthScaleX0\": 1"
$L truth truth '{}'
$L cluemod_f1 cluemod "{\"$H.CriticalDistanceMoliere\": [1.0, 1.0, 1.8]}"
$L cluemod_f2 cluemod "{\"$H.CriticalDistanceMoliere\": [2.0, 2.0, 3.6]}"
$L cyber_r3_a0.6 cybercluster "{$M3}"
$L cybermod_r3_a0.6 cyberclustermod "{$M3, \"$H.ConeAxisMode\": 1}"
$L k4clue_dc1_rc0.04 k4clue '{"K4CLUE3D.CriticalDistance": 1, "K4CLUE3D.FollowerDistance": 1, "K4CLUE3D.MinLocalDensity": 0.04}'
$L k4clue_dc2_rc0.04 k4clue '{"K4CLUE3D.CriticalDistance": 2, "K4CLUE3D.FollowerDistance": 2, "K4CLUE3D.MinLocalDensity": 0.04}'
$L arbor_w2_r1.5 arbor "{\"$H.ArborDepthX0\": 2, \"$H.ArborRadiusMoliere\": [1.5, 1.5, 1.5]}"
$L arborhits_w2_r1 arborhits "{\"$H.ArborDepthX0\": 2, \"$H.ArborRadiusMoliere\": [1, 1, 1]}"
# NuCLUE ablation: plain metric -> + sampling gap -> + weak points -> + vertex-pointing merge
$L nuclue_plain nuclue "{$NU}"
$L nuclue_gap nuclue "{$NU, \"$H.NuClueDepthGap\": 1}"
$L nuclue_gap_weak nuclue "{$NU, \"$H.NuClueDepthGap\": 1, \"$H.NuClueWeakFollow\": true}"
$L nuclue_full nuclue "{$NU, \"$H.NuClueDepthGap\": 1, \"$H.NuClueWeakFollow\": true, \"$H.NuClueMergeAngle\": 0.05}"
