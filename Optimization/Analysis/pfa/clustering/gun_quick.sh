#!/bin/bash
# One clustering configuration on one reconstructed gun sample, locally (~30 s): job6 + job7 +
# dcscan_guns, on the tracks a zone job left (launch_zone_reco.sh). For iterating on an algorithm.
#   gun_quick.sh <geometry dir> <zone> <gun> <tag> <algorithm> '<json properties>'
# Writes <gun dir>/x/ShipPFA_<tag>.root and prints the completeness line.
# GENIE=1 (a GENIE sample, e.g. <geometry dir> G genie): beam prior on, cone_compare + quick_eval
# (exact purity / completeness / F1, electron direction) instead of dcscan_guns.
# TOPO=1: also topo_eval.py (standardized topologies).
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
S=$R/Optimization/Analysis/pfa/clustering
V=$1; W=$V/$2/$3; tag=$4
cd $R && source init_key4ship.sh >/dev/null 2>&1
export SND_COMPACT=$V/geometry.xml SND_OUTPUT_LEVEL=INFO JOB6=$R/Optimization/Analysis/job6_pfa.py
[ -n "$GENIE" ] || export PFA_AXIS_BEAM_PRIOR=0
export PFA_HADRONIC_ALGORITHM=$5 SCAN_PROPS="$6"
cd $W && mkdir -p x
nice -n 19 k4run $S/job6_scan.py > x/job6_$tag.log 2>&1 || { echo "job6 failed: $W/x/job6_$tag.log"; exit 1; }
nice -n 19 k4run $R/Optimization/Analysis/job7_pfa_rntuple.py > x/job7_$tag.log 2>&1
mv -f ShipPFA.root x/ShipPFA_$tag.root
if [ -n "$GENIE" ]; then
  nice -n 19 python3 $S/cone_compare.py x/compare_$tag.json $tag=pfa_seq.edm4hep.root > x/compare_$tag.txt 2>&1
  echo "$tag: $(grep -h 'purity' x/compare_$tag.txt)"
  nice -n 19 python3 $S/quick_eval.py $tag=x/ShipPFA_$tag.root | tail -1
else
  echo "$3 $2 $tag: $(nice -n 19 python3 $S/dcscan_guns.py pfa_seq.edm4hep.root 2>&1 | tail -1 | sed 's/.*3D/3D/')"
fi
[ -n "$TOPO" ] && nice -n 19 python3 $S/topo_eval.py x/topo_$tag.json pfa_seq.edm4hep.root | sed "s/^/$tag topo: /"
rm -f pfa_seq.edm4hep.root
