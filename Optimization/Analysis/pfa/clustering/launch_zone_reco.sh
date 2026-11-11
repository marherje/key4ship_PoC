#!/bin/bash
# Reconstruction of the zone guns (launch_zone_sims.sh) with every 3D clustering, on HTCondor:
# one job per (geometry, zone, gun): job1 -> job4 (MOBO versions, $SND_COMPACT) once, then per
# algorithm job6 -> job7 -> dcscan_guns (completeness), the big PFA file deleted afterwards.
#   launch_zone_reco.sh <geometry dir> <props.json>
# props.json: {"<algorithm>": {"Alg.Property": value, ...}, ...} -- the configuration of each
# algorithm (empty dict = its defaults); its keys are the algorithms run. A key "alg@label" runs
# algorithm alg under the name alg_label (the same algorithm twice, e.g. with and without a prior).
# LABELS=<glob>: only the samples whose directory matches (e.g. LABELS="nutau*").
# REUSE=1: keep the tracks a previous run left (skip job1 + job4).
# TOPO_EVAL=1: also run topo_eval.py per configuration (standardized topologies, launch_topo_sims.sh).
# RUN_TAG=<dir>: the per-algorithm outputs go to <gun dir>/<dir> (round 3: RUN_TAG=r3).
# <geometry dir>/G/<label>/sim.edm4hep.root are GENIE samples (genie_variant.py): reconstructed
# with the beam prior on the cluster direction (PFA_AXIS_BEAM_PRIOR, job6 default 0.07) and
# scored with cone_compare.py + quick_eval.py as well; the guns run without the prior.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
S=$R/Optimization/Analysis/pfa/clustering
V=$1; PROPS=$2
ST=$R/simulation/run_script/steer; LG=$R/simulation/run_script/log
gname=$(basename $V)
ALGS=$(python3 -c "import json; print(' '.join(json.load(open('$PROPS'))))")
RT=${RUN_TAG:-.}
for W in $V/[${ZONES:-ABCG}]/${LABELS:-*}/; do
  W=${W%/}; [ -f $W/sim.edm4hep.root ] || continue
  zone=$(basename $(dirname $W)); lab=$(basename $W)
  tag=zreco_${gname}_${zone}_${lab}${RUN_TAG:+_$RUN_TAG}${JOB_SUFFIX:+_$JOB_SUFFIX}
  cat > $ST/$tag.sh <<EOS
#!/bin/bash
cd $R && source init_key4ship.sh >/dev/null 2>&1
export SND_COMPACT=$V/geometry.xml SND_OUTPUT_LEVEL=INFO JOB6=$R/Optimization/Analysis/job6_pfa.py
cd $R/gaudi_jobs/calib_pipeline
if [ -z "$REUSE" ] || [ ! -f $W/tracks_seq.edm4hep.root ]; then
INPUT_FILE=$W/sim.edm4hep.root OUTPUT_FILE=$W/events.edm4hep.root k4run job1_overlay.py > $W/job1.log 2>&1 || exit 1
fi
cd $W; mkdir -p $RT
GENIE=\$([ "$zone" = G ] && echo 1)
[ -n "\$GENIE" ] || export PFA_AXIS_BEAM_PRIOR=0
if [ -z "$REUSE" ] || [ ! -f tracks_seq.edm4hep.root ]; then
k4run $R/Optimization/Analysis/job4_tracking_seq.py > job4.log 2>&1 || exit 1
fi
for k in $ALGS; do
  a=\${k%%@*}; n=\${k/@/_}
  export PFA_HADRONIC_ALGORITHM=\$a
  export SCAN_PROPS="\$(python3 -c "import json; print(json.dumps(json.load(open('$PROPS'))['\$k']))")"
  k4run $S/job6_scan.py > $RT/job6_\$n.log 2>&1 || { echo "job6 \$n failed"; continue; }
  k4run $R/Optimization/Analysis/job7_pfa_rntuple.py > $RT/job7_\$n.log 2>&1
  mv -f ShipPFA.root $RT/ShipPFA_\$n.root
  python3 $S/dcscan_guns.py pfa_seq.edm4hep.root > $RT/compl_\$n.txt 2>&1
  if [ -n "$TOPO_EVAL" ]; then
    python3 $S/topo_eval.py $RT/topo_\$n.json pfa_seq.edm4hep.root > $RT/topo_\$n.txt 2>&1
  fi
  if [ -n "\$GENIE" ]; then
    python3 $S/cone_compare.py $RT/compare_\$n.json \$n=pfa_seq.edm4hep.root > $RT/compare_\$n.txt 2>&1
    python3 $S/quick_eval.py \$n=$RT/ShipPFA_\$n.root --json $RT/quick_\$n.json > $RT/quick_\$n.txt 2>&1
  fi
  rm -f pfa_seq.edm4hep.root
done
rm -f events.edm4hep.root
echo done > $RT/DONE
EOS
  chmod +x $ST/$tag.sh
  cat > $ST/$tag.sub <<EOS
executable = $ST/$tag.sh
log        = $LG/$tag.log
output     = $LG/$tag.out.txt
error      = $LG/$tag.err.txt
request_memory = 4 GB
+JobFlavour = "workday"
queue 1
EOS
  (cd $ST && condor_submit $tag.sub > /dev/null && echo "submitted $tag")
done
