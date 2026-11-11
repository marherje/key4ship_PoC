#!/bin/bash
# Round 3b (key4hep 2026-04-08, tracker e11r): NuCLUE with its final defaults, and every algorithm
# with the beam prior on the cluster direction (AxisBeamPrior = 0.07 rad, the 68 % core of the
# true electron slopes in nu_e CC). One HTCondor job each (launch_scan.sh) into scratch/scan3.
S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
L=$S/launch_scan.sh
H=SNDHadronicClusterer
P="\"$H.AxisBeamPrior\": 0.07"
M3="\"$H.MergeRadiusMoliere\": [3, 3, 5.4], \"$H.MergeAngle\": 0.6"
K="\"K4CLUE3D.MinLocalDensity\": 0.04"
$L nuclue_default nuclue '{}'
$L nuclue_default_prior nuclue "{$P}"
$L truth_prior truth "{$P}"
$L cluemod_f1_prior cluemod "{\"$H.CriticalDistanceMoliere\": [1.0, 1.0, 1.8], $P}"
$L cluemod_f2_prior cluemod "{\"$H.CriticalDistanceMoliere\": [2.0, 2.0, 3.6], $P}"
$L k4clue_dc1_rc0.04_prior k4clue "{\"K4CLUE3D.CriticalDistance\": 1, \"K4CLUE3D.FollowerDistance\": 1, $K, $P}"
$L k4clue_dc2_rc0.04_prior k4clue "{\"K4CLUE3D.CriticalDistance\": 2, \"K4CLUE3D.FollowerDistance\": 2, $K, $P}"
$L cyber_r3_a0.6_prior cybercluster "{$M3, $P}"
$L cybermod_r3_a0.6_prior cyberclustermod "{$M3, \"$H.ConeAxisMode\": 1, $P}"
$L arbor_w2_r1.5_prior arbor "{\"$H.ArborDepthX0\": 2, \"$H.ArborRadiusMoliere\": [1.5, 1.5, 1.5], $P}"
$L arborhits_w2_r1_prior arborhits "{\"$H.ArborDepthX0\": 2, \"$H.ArborRadiusMoliere\": [1, 1, 1], $P}"
