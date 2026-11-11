#!/bin/bash
# CLUE3D critical distance in effective Moliere radii: guns + GENIE e11, sequential.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
G=$DATA/scratch/descr_guns
O=$DATA/scratch/dcscan
mkdir -p $O
cd $R && source init_key4ship.sh >/dev/null 2>&1
cd $R/gaudi_jobs/genie_pipeline
for k in "0.35,1.04,1.79" "0.7,0.7,0.7" "1,1,1" "1.5,1.5,1.5" "1,1,1.79"; do
  t=${k//,/_}
  for g in e-_5GeV e-_20GeV pi+_10GeV gamma_5GeV; do
    INPUT_FILE=$G/tracks_calib_$g.root OUTPUT_FILE=$O/pfa_${g}_$t.root PFA_CLUE_DC_MOLIERE=$k nice -n 19 k4run job6_pfa.py > $O/job6_${g}_$t.log 2>&1; echo $g $t $?
  done
  INPUT_FILE=$DATA/genie/tracks_pfa_ref_a_e11.root OUTPUT_FILE=$O/pfa_genie_$t.root PFA_CLUE_DC_MOLIERE=$k PFA_HADRONIC_CLUSTERS=HadronicClusters nice -n 19 k4run job6_pfa.py > $O/job6_genie_$t.log 2>&1; echo genie $t $?
done
echo DONE
