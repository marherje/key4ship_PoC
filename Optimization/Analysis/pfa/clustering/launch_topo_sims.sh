#!/bin/bash
# ddsim only, on HTCondor: standardized neutrino-like topologies -- several particles from one
# common vertex -- at three depths of the SiTarget (A/B/C = 40/20/10 planes before the SiPad,
# positions from the compact) and four opening angles. Energies at the GENIE medians (baseline).
#   launch_topo_sims.sh <geometry dir with geometry.xml> [topology ...]
# Writes <geometry dir>/<A|B|C>/<T>_<angle mrad>/sim.edm4hep.root (the layout launch_zone_reco.sh
# reads). Particle 0 goes along the beam, the others at the opening angle, spread in azimuth.
# ZONE_LAYERS="40 20 10" (default) and ZONES="A B C" (default; "B C" for a 20-plane SiTarget).
#   T1 e- 20 + pi+ 5                     nu_e CC core           T5 pi+ 5 + pi+ 5        two hadrons
#   T2 e- 20 + pi+ 5 + pi- 3 + pi0 3     nu_e CC                T6 e- 20 + gamma 3      electron + photon
#   T3 mu- 12 + pi+ 5 + pi- 3 + pi0 3    nu_mu CC               T7 tau- 30 + pi+ 5 + pi- 3 + pi0 3   nu_tau CC
#   T4 pi+ 5 + pi- 3 + pi0 3 + p 2       NC (hadronic jet)
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
V=$1; shift
TOPOS=${@:-T1 T2 T3 T4 T5 T6 T7}
ANGLES=${ANGLES:-50 100 250 500}
NEV=${NEV:-500}
ST=$R/simulation/run_script/steer; LG=$R/simulation/run_script/log
gname=$(basename $V)
declare -A PART=(
  [T1]='("e-", 20.0), ("pi+", 5.0)'
  [T2]='("e-", 20.0), ("pi+", 5.0), ("pi-", 3.0), ("pi0", 3.0)'
  [T3]='("mu-", 12.0), ("pi+", 5.0), ("pi-", 3.0), ("pi0", 3.0)'
  [T4]='("pi+", 5.0), ("pi-", 3.0), ("pi0", 3.0), ("proton", 2.0)'
  [T5]='("pi+", 5.0), ("pi+", 5.0)'
  [T6]='("e-", 20.0), ("gamma", 3.0)'
  [T7]='("tau-", 30.0), ("pi+", 5.0), ("pi-", 3.0), ("pi0", 3.0)'
)
read ZA ZB ZC <<< $(cd $R && python3 - $V/geometry.xml ${ZONE_LAYERS:-40 20 10} <<'PY'
import sys; sys.path.insert(0, "simulation/geometry")
from parse_geometry import SNDGeometry
c = SNDGeometry(sys.argv[1]).constants
N = int(c["SiTarget_NLayers"]); p = c["SiTarget_LayerThickness"]
f = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
print(" ".join("%.3f" % (f + (N - int(b) + 0.55) * p) for b in sys.argv[2:5]))
PY
)
seed=5000
for zone in ${ZONES:-A B C}; do
  case $zone in A) VZ=$ZA;; B) VZ=$ZB;; C) VZ=$ZC;; esac
  for t in $TOPOS; do
    for ang in $ANGLES; do
      lab=${t}_${ang}; W=$V/$zone/$lab; mkdir -p $W; seed=$((seed+1))
      # T7 keeps every particle, so the evaluator can tell the tau's decay products (by
      # default ddsim stores only the primaries and attributes their daughters' energy to them)
      KEEP=$([ $t = T7 ] && echo True || echo False)
      tag=topo_${gname}_${zone}_${lab}
      cat > $ST/${tag}_steer.py <<EOS
import sys
sys.path.insert(0, "$R/simulation/run_script")
from DDSim.DD4hepSimulation import DD4hepSimulation
from multiplePG_base import configure
SIM = DD4hepSimulation()
configure(SIM, dict(physicsList="QGSP_BERT", numberOfEvents=$NEV, particles=[${PART[$t]}],
                    angleDeg=$ang * 0.180 / 3.14159265358979, phiDeg=30.0, randomSeed=$seed,
                    position=(1, 1, $VZ), compactFile="$V/geometry.xml",
                    outputFile="$W/sim.edm4hep.root", keepAllParticles=$KEEP))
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
done
