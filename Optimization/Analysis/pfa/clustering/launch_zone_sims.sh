#!/bin/bash
# ddsim only, on HTCondor: guns fired in three zones of the SiTarget on a geometry, N layers
# before its end (= before the SiPad). Positions from the compact.
#   launch_zone_sims.sh <geometry dir with geometry.xml> part:E[:theta_mrad] ...
# ZONE_LAYERS="40 20 10" (default, round 4: zones A, B, C); round 2-3 used A = the middle of
# the SiTarget (ZONE_LAYERS="mid 20 10"). ZONES="B C" skips zone A (a 20-plane SiTarget has
# no plane 40 before its end).
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
V=$1; shift
ST=$R/simulation/run_script/steer; LG=$R/simulation/run_script/log
gname=$(basename $V)
read ZA ZB ZC <<< $(cd $R && python3 - $V/geometry.xml ${ZONE_LAYERS:-40 20 10} <<'PY'
import sys; sys.path.insert(0, "simulation/geometry")
from parse_geometry import SNDGeometry
c = SNDGeometry(sys.argv[1]).constants
N = int(c["SiTarget_NLayers"]); p = c["SiTarget_LayerThickness"]
f = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
before = [N // 2 if a == "mid" else int(a) for a in sys.argv[2:5]]
print(" ".join("%.3f" % (f + (N - b + 0.55) * p) for b in before))
PY
)
seed=100
for zone in ${ZONES:-A B C}; do
  case $zone in A) VZ=$ZA;; B) VZ=$ZB;; C) VZ=$ZC;; esac
  for g in "$@"; do
    IFS=: read -r part E theta <<< "$g"; theta=${theta:-0}
    lab=${part}_${E}GeV; [ "$theta" != "0" ] && lab=${lab}_t${theta}
    W=$V/$zone/$lab; mkdir -p $W; seed=$((seed+1))
    tag=zone_${gname}_${zone}_${lab}
    cat > $ST/${tag}_steer.py <<EOS
import sys
sys.path.insert(0, "$R/simulation/run_script")
from DDSim.DD4hepSimulation import DD4hepSimulation
from multiplePG_base import configure
SIM = DD4hepSimulation()
configure(SIM, dict(physicsList="QGSP_BERT", numberOfEvents=500, particles=[("$part", $E)],
                    angleDeg=0.0, beamThetaMrad=$theta, beamPhiDeg=45.0, randomSeed=$seed,
                    position=(1, 1, $VZ), compactFile="$V/geometry.xml",
                    outputFile="$W/sim.edm4hep.root"))
EOS
    cat > $ST/${tag}.sh <<EOS
#!/bin/bash
cd $R && source init_key4ship.sh >/dev/null 2>&1
rc=0; ddsim --steeringFile $ST/${tag}_steer.py > $W/ddsim.log 2>&1 || rc=\$?
[ \$rc -eq 0 ] || grep -q "Finished run 0 after" $W/ddsim.log
EOS
    chmod +x $ST/${tag}.sh
    cat > $ST/${tag}.sub <<EOS
executable = $ST/${tag}.sh
log        = $LG/${tag}.log
output     = $LG/${tag}.out.txt
error      = $LG/${tag}.err.txt
request_memory = 3 GB
+JobFlavour = "workday"
queue 1
EOS
    (cd $ST && condor_submit ${tag}.sub > /dev/null && echo "submitted $tag z=$VZ")
  done
done
