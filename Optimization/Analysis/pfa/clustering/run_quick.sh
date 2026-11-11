#!/bin/bash
# One clustering configuration on GENIE ref_a, locally (~1 min): job6 + job7 + quick_eval.py.
# For iterating on an algorithm; the exact figures come from launch_scan.sh.
#   run_quick.sh <tag> <algorithm> '<json properties>'   (TRACKS=<tracks file>, NEV=<events>)
# EXACT=1 also runs cone_compare.py (exact purity/completeness, unclustered energy, E_had; ~minutes).
# quick_eval's completeness only sees clustered energy: check EXACT before trusting a gain.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
S=$R/Optimization/Analysis/pfa/clustering
TRACKS=${TRACKS:-$DATA/genie/tracks_pfa_ref_a_e11r.root}
W=$DATA/scratch/quick/$1; mkdir -p $W
echo "$2 $3" > $W/config.txt
cd $R && source init_key4ship.sh >/dev/null 2>&1
cd $R/gaudi_jobs/genie_pipeline
JOB6=$R/gaudi_jobs/genie_pipeline/job6_pfa.py PFA_HADRONIC_ALGORITHM=$2 PFA_HADRONIC_CLUSTERS=HadronicClusters \
  SCAN_PROPS="$3" INPUT_FILE=$TRACKS OUTPUT_FILE=$W/pfa_genie.root \
  nice -n 19 k4run $S/job6_scan.py ${NEV:+-n $NEV} > $W/job6.log 2>&1 || { echo "job6 failed: $W/job6.log"; exit 1; }
INPUT_FILE=$W/pfa_genie.root PFA_RNTUPLE_FILE=$W/ShipPFA_genie.root nice -n 19 k4run job7_pfa_rntuple.py > $W/job7.log 2>&1
nice -n 19 python3 $S/quick_eval.py $1=$W/ShipPFA_genie.root --json $W/quick.json | tail -1
[ -n "$EXACT" ] && nice -n 19 python3 $S/cone_compare.py $W/compare.json $1=$W/pfa_genie.root > $W/compare.txt 2>&1 \
  && grep -E "unclustered|purity|NC |nue CC  " $W/compare.txt
[ -n "$KEEP" ] || rm -f $W/pfa_genie.root   # 300 MB; KEEP=1 keeps it for cone_compare.py
