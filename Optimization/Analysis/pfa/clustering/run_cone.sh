#!/bin/bash
# job6 on the e11 tracks: default (regression of the vertex refactor), then cone linking variants.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
O=$DATA/genie
cd $R && source init_key4ship.sh >/dev/null 2>&1
cd $R/gaudi_jobs/genie_pipeline
IN=$O/tracks_pfa_ref_a_e11.root
run() { tag=$1; shift; date; env "$@" INPUT_FILE=$IN OUTPUT_FILE=$O/pfa_pfa_ref_a_e11_AtFirstHit_$tag.root nice -n 19 k4run job6_pfa.py > $O/job6_pfa_ref_a_e11_AtFirstHit_$tag.log 2>&1; echo job6 $tag $?; }
run regr PFA_HADRONIC_ALGORITHM=clue3d
run cone0 PFA_HADRONIC_ALGORITHM=cone PFA_HADRONIC_CLUSTERS=HadronicClusters PFA_CONE_SEED_MIP=0
run cone5 PFA_HADRONIC_ALGORITHM=cone PFA_HADRONIC_CLUSTERS=HadronicClusters PFA_CONE_SEED_MIP=5
date; echo DONE
