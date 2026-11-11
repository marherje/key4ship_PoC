#!/bin/bash
# One HTCondor job per sample running cluster_descr_study.py -> rows_<label>.pkl
#   launch_descr_study.sh label=pfa.root[:vtxz] ...
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
S=$R/Optimization/Analysis/pfa/clustering
O=$DATA/scratch/descr_rows
ST=$R/simulation/run_script/steer; LG=$R/simulation/run_script/log
mkdir -p $O
for a in "$@"; do
  lab=${a%%=*}
  sh=$ST/study_${lab}.sh
  cat > $sh <<EOS
#!/bin/bash
cd $R && source init_key4ship.sh >/dev/null 2>&1
MAXEV=\${MAXEV:-2000} python3 $S/cluster_descr_study.py $O/rows_${lab}.pkl $S/layer_depth_ref.json "$a" > $O/rows_${lab}.log 2>&1
EOS
  chmod +x $sh
  cat > $ST/study_${lab}.sub <<EOS
executable = $sh
log        = $LG/study_${lab}.log
output     = $LG/study_${lab}.out.txt
error      = $LG/study_${lab}.err.txt
request_memory = 3 GB
+JobFlavour = "workday"
queue 1
EOS
  (cd $ST && condor_submit study_${lab}.sub | tail -1)
done
