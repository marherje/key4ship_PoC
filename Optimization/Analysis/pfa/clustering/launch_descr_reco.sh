#!/bin/bash
# Shower-start / shower-shape study (ClusterOnset, 2026-10-21): one HTCondor job per
# calibration gun running job1 (overlay) -> job4 (sequential tracking) -> job6 (PFA,
# CLUE3D clusters written) on its ddsim output. Outputs to EOS scratch/descr_guns.
#   launch_descr_reco.sh calib_gamma_5GeV calib_e-_5GeV ...
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
C=$DATA/calib
O=$DATA/scratch/descr_guns
ST=$R/simulation/run_script/steer
LG=$R/simulation/run_script/log
mkdir -p $O $ST $LG
for label in "$@"; do
  in=$C/output_${label}.edm4hep.root
  [ -f $in ] || { echo "missing $in"; continue; }
  sh=$ST/descr_${label}.sh
  cat > $sh <<EOS
#!/bin/bash
set -e
cd $R && source init_key4ship.sh >/dev/null 2>&1
cd $R/gaudi_jobs/calib_pipeline
INPUT_FILE=$in OUTPUT_FILE=$O/events_${label}.root k4run job1_overlay.py > $O/${label}.job1.log 2>&1
cd $R/gaudi_jobs/genie_pipeline
INPUT_FILE=$O/events_${label}.root OUTPUT_FILE=$O/tracks_${label}.root k4run job4_tracking_seq.py --ACTSSequentialTracker.OutputLevel 3 > $O/${label}.job4.log 2>&1
INPUT_FILE=$O/tracks_${label}.root OUTPUT_FILE=$O/pfa_${label}.root k4run job6_pfa.py > $O/${label}.job6.log 2>&1
rm -f $O/events_${label}.root
echo done
EOS
  chmod +x $sh
  cat > $ST/descr_${label}.sub <<EOS
executable              = $sh
log                     = $LG/descr_${label}.log
output                  = $LG/descr_${label}.out.txt
error                   = $LG/descr_${label}.err.txt
request_memory          = 4 GB
+JobFlavour             = "workday"
queue 1
EOS
  (cd $ST && condor_submit descr_${label}.sub | tail -1)
done
