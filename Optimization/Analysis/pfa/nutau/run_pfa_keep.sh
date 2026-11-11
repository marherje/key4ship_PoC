#!/bin/bash
# job6 (the PFA) on one reconstructed sample, KEEPING its output for the inventory study:
#   run_pfa_keep.sh <sample dir> <algorithm>      -> <sample dir>/x/pfa_<algorithm>.edm4hep.root
# The configuration is the algorithm's entry in clustering/props_v3.json; the beam prior is off
# for topology and gun samples (as launch_zone_reco.sh). One local process; for many samples
# submit it to HTCondor.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
S=$R/Optimization/Analysis/pfa/clustering
W=$1; alg=$2
cd $R && source init_key4ship.sh >/dev/null 2>&1
export SND_COMPACT=$(cd $W/../.. && pwd)/geometry.xml SND_OUTPUT_LEVEL=INFO JOB6=$R/Optimization/Analysis/job6_pfa.py
export PFA_AXIS_BEAM_PRIOR=0 PFA_HADRONIC_ALGORITHM=$alg
export SCAN_PROPS="$(python3 -c "import json; print(json.dumps(json.load(open('$S/props_v3.json'))['$alg']))")"
cd $W && mkdir -p x
nice -n 19 k4run $S/job6_scan.py > x/job6_keep_$alg.log 2>&1
[ -s pfa_seq.edm4hep.root ] || { echo "job6 failed: $W/x/job6_keep_$alg.log"; exit 1; }
mv pfa_seq.edm4hep.root x/pfa_$alg.edm4hep.root
