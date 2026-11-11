#!/bin/bash
# Tracker variants on one reconstructed-input sample, on HTCondor: per variant job4
# (job4_variant.py) -> tracks_<tag>.edm4hep.root -> tracks_eval.py -> eval_<tag>.{json,txt}
# and own_hit_eff.py -> own_<tag>.txt.
#   launch_sitrk_variants.sh <sample dir> <snapshot> <tag>="SEQ_A=1 SEQ_B=2" [...]
# <sample dir> holds events.edm4hep.root (job1 output) and geometry.xml.
# <snapshot>: the build-tree libSND_reco + configurables are copied to build/devsnap/<snapshot>
# and put in front of the installed ones, so tracker code under test never replaces the
# install/ that running jobs load. An existing snapshot is reused, not overwritten.
# NO_SUBMIT=1 writes the submit files and prints their paths instead of submitting.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
W=$1; SNAP=$2; shift 2
ST=$R/simulation/run_script/steer; LG=$R/simulation/run_script/log
SD=$R/build/devsnap/$SNAP
if [ ! -d $SD ]; then
  mkdir -p $SD/lib $SD/python/key4ship_PoC
  cp $R/build/libSND_reco.so $R/build/SND_reco.components $SD/lib/
  cp $R/install/python/key4ship_PoC/*Conf.py $SD/python/key4ship_PoC/
  cp $R/build/genConfDir/key4ship_PoC/SND_recoConf.py $SD/python/key4ship_PoC/
  echo "snapshot $SD"
fi
for spec in "$@"; do
  tag=${spec%%=*}; envs=${spec#*=}
  job=sitrk_$(basename $W)_$tag
  cat > $ST/$job.sh <<EOS
#!/bin/bash
cd $R && source init_key4ship.sh >/dev/null 2>&1
export LD_LIBRARY_PATH=$SD/lib:\$LD_LIBRARY_PATH PYTHONPATH=$SD/python:\$PYTHONPATH
cd $W
env SND_COMPACT=$W/geometry.xml SND_OUTPUT_LEVEL=INFO JOB4_OUTPUT=tracks_$tag.edm4hep.root $envs \
  k4run $R/Optimization/Analysis/pfa/nutau/job4_variant.py > job4_$tag.log 2>&1 || exit 1
python3 $R/Optimization/Analysis/pfa/nutau/tracks_eval.py eval_$tag.json $W/geometry.xml \
  tracks_$tag.edm4hep.root > eval_$tag.txt 2>&1
python3 $R/Optimization/Analysis/pfa/nutau/own_hit_eff.py tracks_$tag.edm4hep.root > own_$tag.txt 2>&1
EOS
  chmod +x $ST/$job.sh
  cat > $ST/$job.sub <<EOS
executable = $ST/$job.sh
log        = $LG/$job.log
output     = $LG/$job.out.txt
error      = $LG/$job.err.txt
request_memory = 12 GB
+JobFlavour = "workday"
queue 1
EOS
  if [ -n "$NO_SUBMIT" ]; then echo "$ST/$job.sub"; continue; fi
  (cd $ST && condor_submit $job.sub > /dev/null && echo "submitted $job")
done
