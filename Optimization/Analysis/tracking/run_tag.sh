#!/bin/bash
# MTC refit q/p prior loosened (MTCRefitVarQOverP=1.0). job4 + job6 AtFirstHit + scoring; then guns.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
O=$DATA/genie
A=$R/Optimization/Analysis/pfa
T_OUT=$DATA/scratch/tracking; mkdir -p $T_OUT
S=$R/Optimization/Analysis/tracking
T=${TAG:-e6}
EXTRA="$@"
cd $R && source init_key4ship.sh >/dev/null 2>&1
cd $R/gaudi_jobs/genie_pipeline
date; OUTPUT_FILE=$O/tracks_pfa_ref_a_$T.root nice -n 19 k4run ${JOB4:-job4_tracking_seq.py} $EXTRA > $O/job4_ref_a_$T.log 2>&1; echo job4 $?
INPUT_FILE=$O/tracks_pfa_ref_a_$T.root OUTPUT_FILE=$O/pfa_pfa_ref_a_${T}_AtFirstHit.root nice -n 19 k4run job6_pfa.py > $O/job6_pfa_ref_a_${T}_AtFirstHit.log 2>&1; echo job6 $?
nice -n 19 python3 $A/muon_perf.py $O/pfa_pfa_ref_a_${T}_AtFirstHit.root > $O/muon_perf_ref_a_${T}_AtFirstHit.txt 2>&1
nice -n 19 python3 $A/enu_perf.py $O/pfa_pfa_ref_a_${T}_AtFirstHit.root > $O/enu_perf_ref_a_${T}_AtFirstHit.txt 2>&1
nice -n 19 python3 $A/check_qop.py $O/tracks_pfa_ref_a_$T.root > $O/check_qop_ref_a_$T.txt 2>&1
nice -n 19 python3 $S/planes.py $O/tracks_pfa_ref_a_$T.root $T_OUT/planes_$T.pkl
date; echo GENIEDONE
C=$DATA/calib/reco
G=$DATA/scratch/eloss_guns
for e in 10 30 100; do
  INPUT_FILE=$C/events_calib_mu-_${e}GeV.root OUTPUT_FILE=$G/tracks_${T}_mu-_${e}GeV.root nice -n 19 k4run ${JOB4:-job4_tracking_seq.py} --ACTSSequentialTracker.OutputLevel 3 $EXTRA > $G/job4_${T}_mu-_${e}GeV.log 2>&1; echo job4 gun $e $?
  INPUT_FILE=$G/tracks_${T}_mu-_${e}GeV.root OUTPUT_FILE=$G/pfa_${T}_mu-_${e}GeV.root nice -n 19 k4run job6_pfa.py > $G/job6_${T}_mu-_${e}GeV.log 2>&1; echo job6 gun $e $?
done
date; echo ALLDONE
