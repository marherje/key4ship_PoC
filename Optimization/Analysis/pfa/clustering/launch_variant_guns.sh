#!/bin/bash
# Guns on a geometry variant, full chain on HTCondor: ddsim (variant compact) -> job1 ->
# MOBO job4_tracking_seq / job6_pfa / job7_pfa_rntuple ($SND_COMPACT, bare names).
#   launch_variant_guns.sh <variant_dir with geometry.xml> <vertex_z_mm> part:E[:theta_mrad] ...
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
V=$1; VZ=$2; shift 2
ST=$R/simulation/run_script/steer; LG=$R/simulation/run_script/log
vname=$(basename $V)
for g in "$@"; do
  IFS=: read -r part E theta <<< "$g"; theta=${theta:-0}
  lab=${part}_${E}GeV; [ "$theta" != "0" ] && lab=${lab}_t${theta}
  W=$V/$lab; mkdir -p $W
  cat > $ST/var_${vname}_${lab}_steer.py <<EOS
import sys
sys.path.insert(0, "$R/simulation/run_script")
from DDSim.DD4hepSimulation import DD4hepSimulation
from multiplePG_base import configure
SIM = DD4hepSimulation()
configure(SIM, dict(physicsList="QGSP_BERT", numberOfEvents=500, particles=[("$part", $E)],
                    angleDeg=0.0, beamThetaMrad=$theta, beamPhiDeg=45.0,
                    position=(1, 1, $VZ), compactFile="$V/geometry.xml", randomSeed=${SEED:-12345},
                    outputFile="$W/sim.edm4hep.root"))
EOS
  cat > $ST/var_${vname}_${lab}.sh <<EOS
#!/bin/bash
set -e
cd $R && source init_key4ship.sh >/dev/null 2>&1
export SND_COMPACT=$V/geometry.xml SND_OUTPUT_LEVEL=INFO
rc=0; ddsim --steeringFile $ST/var_${vname}_${lab}_steer.py > $W/ddsim.log 2>&1 || rc=\$?
[ \$rc -eq 0 ] || grep -q "Finished run 0 after" $W/ddsim.log
cd $R/gaudi_jobs/calib_pipeline
INPUT_FILE=$W/sim.edm4hep.root OUTPUT_FILE=$W/events.edm4hep.root k4run job1_overlay.py > $W/job1.log 2>&1
cd $W
k4run $R/Optimization/Analysis/job4_tracking_seq.py > job4.log 2>&1
k4run $R/Optimization/Analysis/job6_pfa.py > job6.log 2>&1
k4run $R/Optimization/Analysis/job7_pfa_rntuple.py > job7.log 2>&1
rm -f sim.edm4hep.root events.edm4hep.root
echo done
EOS
  chmod +x $ST/var_${vname}_${lab}.sh
  cat > $ST/var_${vname}_${lab}.sub <<EOS
executable = $ST/var_${vname}_${lab}.sh
log        = $LG/var_${vname}_${lab}.log
output     = $LG/var_${vname}_${lab}.out.txt
error      = $LG/var_${vname}_${lab}.err.txt
request_memory = 4 GB
+JobFlavour = "workday"
queue 1
EOS
  (cd $ST && condor_submit var_${vname}_${lab}.sub | tail -1)
done
