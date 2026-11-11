#!/bin/bash
# One HTCondor job per clustering configuration: GENIE e11 (job6 + job7 + cone_compare + MOBO
# metrics) and the e-5 / pi+10 baseline guns (job6 + dcscan_guns).
#   launch_scan.sh <tag> <algorithm> '<json properties>'
# TRACKS = GENIE tracks file (default: e11r, release 2026-04-08), SCAN_DIR = output directory
# (default scratch/scan3; round 2 was scratch/scan on e11).
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
S=$R/Optimization/Analysis/pfa/clustering
O=$DATA/genie
G=$DATA/scratch/descr_guns
D=${SCAN_DIR:-$DATA/scratch/scan3}
TRACKS=${TRACKS:-$O/tracks_pfa_ref_a_e11r.root}
ST=$R/simulation/run_script/steer; LG=$R/simulation/run_script/log
mkdir -p $D
tag=$1; alg=$2; props=$3
W=$D/$tag; mkdir -p $W
echo "$alg $props" > $W/config.txt
cat > $ST/scan_$tag.sh <<EOS
#!/bin/bash
cd $R && source init_key4ship.sh >/dev/null 2>&1
cd $R/gaudi_jobs/genie_pipeline
export JOB6=$R/gaudi_jobs/genie_pipeline/job6_pfa.py PFA_HADRONIC_ALGORITHM=$alg PFA_HADRONIC_CLUSTERS=HadronicClusters
export SCAN_PROPS='$props'
t0=\$(date +%s)
INPUT_FILE=$TRACKS OUTPUT_FILE=$W/pfa_genie.root k4run $S/job6_scan.py > $W/job6_genie.log 2>&1 || exit 1
echo \$(( \$(date +%s) - t0 )) > $W/job6_seconds.txt
INPUT_FILE=$W/pfa_genie.root PFA_RNTUPLE_FILE=$W/ShipPFA_genie.root k4run job7_pfa_rntuple.py > $W/job7_genie.log 2>&1
python3 $S/cone_compare.py $W/compare.json $tag=$W/pfa_genie.root > $W/compare.txt 2>&1
python3 $S/quick_eval.py $tag=$W/ShipPFA_genie.root --json $W/quick.json > $W/quick.txt 2>&1
for g in e-_5GeV pi+_10GeV; do INPUT_FILE=$G/tracks_calib_\$g.root OUTPUT_FILE=$W/pfa_\$g.root k4run $S/job6_scan.py > $W/job6_\$g.log 2>&1; done
python3 $S/dcscan_guns.py $W/pfa_e-_5GeV.root $W/pfa_pi+_10GeV.root > $W/guns.txt 2>&1
source $R/Optimization/mobo/.venv/bin/activate
PYTHONPATH=$R/Optimization/mobo/src:\$PYTHONPATH python -c "import json; from mobo.ship.metrics import pfa_metrics; print(json.dumps(pfa_metrics('$W/ShipPFA_genie.root')))" > $W/mobo.json 2>/dev/null
rm -f $W/pfa_genie.root $W/pfa_e-_5GeV.root $W/pfa_pi+_10GeV.root
echo done > $W/DONE
EOS
chmod +x $ST/scan_$tag.sh
cat > $ST/scan_$tag.sub <<EOS
executable = $ST/scan_$tag.sh
log        = $LG/scan_$tag.log
output     = $LG/scan_$tag.out.txt
error      = $LG/scan_$tag.err.txt
request_memory = 4 GB
+JobFlavour = "workday"
queue 1
EOS
(cd $ST && condor_submit scan_$tag.sub > /dev/null && echo "submitted $tag")
