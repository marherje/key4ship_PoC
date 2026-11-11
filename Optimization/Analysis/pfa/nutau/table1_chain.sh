#!/bin/bash
# One HTCondor job of the Table-1 production on one geometry: GENIE nu_tau / anti-nu_tau
# (KEEP_ALL, the 2026-10-22 final-target flux, as nutau4k) -> ddsim -> job1 overlay -> job4 SiTarget
# tracking with the vertex from the strip hits (SND_SITARGET_VERTEX=1, the installed libraries, as
# MOBO) -> job6/job7 PFA with NuCLUE in both vertex modes (clusters, tracker; as pfa_vtx.sh) ->
# table1_events.py, pairing_oracle.py, shared_hits.py.
#
#   table1_chain.sh <geometry.xml> <out dir (new)> <n interactions> <seed>
#
# Everything heavy runs in the job's own scratch directory; only small outputs (per-event records,
# EventPFA ntuples, logs) and the tracks file are copied to <out dir>, which must not exist yet:
# nothing on EOS is moved, overwritten or deleted.
# No `set -u`: the key4hep setup sourced below reads unset variables and would abort the job
# silently (its output goes to /dev/null) -- which is how the first submission died.
R=/afs/cern.ch/user/m/marquezh/public/key4ship/key4ship_PoC
GEO=$1; OUT=$2; N=$3; SEED=$4
[ -e "$OUT" ] && { echo "$OUT exists, not touching it"; exit 1; }
mkdir -p "$OUT" || exit 1
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/w$SEED
mkdir -p $W
cd $R && source init_key4ship.sh >/dev/null 2>&1
export SND_COMPACT=$GEO SND_OUTPUT_LEVEL=WARNING
S=$R/Optimization/Analysis/pfa
log() { echo "$(date +%T) $*"; }

log "GENIE + ddsim, $N interactions, seed $SEED"
export GENIE_FLUX=/eos/experiment/ship/user/aiuliano/inputs_gevgen_fnal/flux_gsimple_2026_10_22_finaltargetproduction/shuffled_Mbias2026_finaltarget_Cascade2026P8_merged_nuflux_gsimple.root
export GENIE_FLAVOURS=16,-16 KEEP_ALL=1
python3 $S/clustering/genie_variant.py $W/gen $GEO $N $SEED > $W/genie_variant.log 2>&1 || { cp $W/genie_variant.log $OUT/; exit 2; }
cp $W/genie_variant.log $W/gen/genie.log $W/gen/ddsim.log $OUT/ 2>/dev/null

log "job1 overlay"
cd $R/gaudi_jobs/calib_pipeline
INPUT_FILE=$W/gen/output_genie.edm4hep.root OUTPUT_FILE=$W/events.edm4hep.root k4run job1_overlay.py > $W/job1.log 2>&1 || { cp $W/job1.log $OUT/; exit 3; }
rm -f $W/gen/output_genie.edm4hep.root

log "job4 tracking (vertex from hits)"
cd $W
SND_SITARGET_VERTEX=1 k4run $R/Optimization/Analysis/job4_tracking_seq.py > job4.log 2>&1 || { cp job4.log $OUT/; exit 4; }
rm -f events.edm4hep.root
cp job1.log job4.log $OUT/
cp tracks_seq.edm4hep.root $OUT/

export PFA_HADRONIC_ALGORITHM=nuclue SND_SITARGET_VERTEX=1 JOB6=$R/Optimization/Analysis/job6_pfa.py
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
ZMAX=$(python3 -c "import sys; sys.path.insert(0,'$R/simulation/geometry'); from parse_geometry import SNDGeometry; c=SNDGeometry('$GEO').constants; print(c['SiTarget_z_position']+c['SiTarget_dim_z']/2)")
ZMIN=$(python3 -c "import sys; sys.path.insert(0,'$R/simulation/geometry'); from parse_geometry import SNDGeometry; c=SNDGeometry('$GEO').constants; print(c['SiTarget_z_position']-c['SiTarget_dim_z']/2)")
ZMIN=$ZMIN ZMAX=$ZMAX python3 $S/nutau/pairing_oracle.py tracks_seq.edm4hep.root > $OUT/pairing_oracle.txt 2>&1
ZMIN=$ZMIN ZMAX=$ZMAX python3 $S/nutau/shared_hits.py tracks_seq.edm4hep.root > $OUT/shared_hits.txt 2>&1
echo done > $OUT/DONE
log "done"
