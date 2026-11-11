#!/bin/bash
# The second half of table1_chain.sh, for a sample whose tracks are already on EOS: job6/job7 PFA
# with NuCLUE in both vertex modes, then table1_events.py, pairing_oracle.py and shared_hits.py.
#
#   table1_pfa.sh <geometry.xml> <sample dir holding tracks_seq.edm4hep.root> <seed>
#   env OUTNAME (default pfa): name of the new output subdirectory; SKIP_EXTRA=1 skips
#   pairing_oracle/shared_hits (already in a previous pass).
#
# The tracks file is only read (copied to the job's scratch). Outputs go to <sample dir>/pfa, a new
# directory: the script stops if it exists, so nothing on EOS is moved, overwritten or deleted.
R=/afs/cern.ch/user/m/marquezh/public/key4ship/key4ship_PoC
GEO=$1; SD=$2; SEED=$3
OUT=$SD/${OUTNAME:-pfa}
[ -f "$SD/tracks_seq.edm4hep.root" ] || { echo "no tracks in $SD"; exit 1; }
[ -e "$OUT" ] && { echo "$OUT exists, not touching it"; exit 1; }
mkdir -p "$OUT" || exit 1
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/p$SEED
mkdir -p $W
cd $R && source init_key4ship.sh >/dev/null 2>&1
export SND_COMPACT=$GEO SND_OUTPUT_LEVEL=WARNING
export PFA_HADRONIC_ALGORITHM=nuclue SND_SITARGET_VERTEX=1 JOB6=$R/Optimization/Analysis/job6_pfa.py
S=$R/Optimization/Analysis/pfa
log() { echo "$(date +%T) $*"; }

log "copy tracks"
cp $SD/tracks_seq.edm4hep.root $W/ || exit 2
for mode in clusters tracker; do
  log "job6/job7 PFA NuCLUE, vertex mode $mode"
  mkdir -p $W/$mode && cd $W/$mode
  ln -sf $W/tracks_seq.edm4hep.root tracks_seq.edm4hep.root
  export SCAN_PROPS="{\"SNDHadronicClusterer.AxisBeamPrior\": 0.0, \"SNDPFOBuilder.VertexMode\": \"$mode\"}"
  k4run $S/clustering/job6_scan.py > job6.log 2>&1 || { cp job6.log $OUT/job6_$mode.log; exit 5; }
  k4run $R/Optimization/Analysis/job7_pfa_rntuple.py > job7.log 2>&1 || { cp job7.log $OUT/job7_$mode.log; exit 6; }
  cp ShipPFA.root $OUT/ShipPFA_$mode.root; cp job6.log $OUT/job6_$mode.log; cp job7.log $OUT/job7_$mode.log
  [ $mode = clusters ] && rm -f pfa_seq.edm4hep.root
done

log "analysis"
cd $W
SAMPLE_TAG=s$SEED python3 $S/nutau/table1_events.py tracker/pfa_seq.edm4hep.root clusters/ShipPFA.root \
  tracker/ShipPFA.root $GEO table1_events.jsonl > table1_events.log 2>&1
cp table1_events.jsonl table1_events.log $OUT/
if [ -z "$SKIP_EXTRA" ]; then
ZR=$(python3 -c "import sys; sys.path.insert(0,'$R/simulation/geometry'); from parse_geometry import SNDGeometry; c=SNDGeometry('$GEO').constants; print(c['SiTarget_z_position']-c['SiTarget_dim_z']/2, c['SiTarget_z_position']+c['SiTarget_dim_z']/2)")
ZMIN=${ZR% *} ZMAX=${ZR#* } python3 $S/nutau/pairing_oracle.py tracks_seq.edm4hep.root > $OUT/pairing_oracle.txt 2>&1
ZMIN=${ZR% *} ZMAX=${ZR#* } python3 $S/nutau/shared_hits.py tracks_seq.edm4hep.root > $OUT/shared_hits.txt 2>&1
fi
echo done > $OUT/DONE
log "done"
