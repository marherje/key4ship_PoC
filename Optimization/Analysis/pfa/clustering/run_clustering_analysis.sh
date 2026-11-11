#!/bin/bash
# Figures of merit of the clustering study (sequential, one process at a time).
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
D=$DATA/scratch/clustering
S=$R/Optimization/Analysis/pfa/clustering
cd $R && source init_key4ship.sh >/dev/null 2>&1
ALGS="cluemod cybercluster k4clue arbor"
A=$D/analysis; mkdir -p $A
nice -n 19 python3 $S/cone_compare.py $A/genie_compare.json $(for a in $ALGS; do echo $a=$D/pfa_genie_$a.root; done) > $A/genie_compare.txt 2>&1; echo cone_compare $?
for a in $ALGS; do nice -n 19 python3 $S/onset_eval.py $D/pfa_genie_$a.root > $A/onset_eval_$a.txt 2>&1; echo onset_eval $a $?; done
source $R/Optimization/mobo/.venv/bin/activate
for a in $ALGS; do PYTHONPATH=$R/Optimization/mobo/src:$PYTHONPATH nice -n 19 python -c "
import json; from mobo.ship.metrics import pfa_metrics
print(json.dumps(pfa_metrics('$D/ShipPFA_genie_$a.root')))" > $A/mobo_$a.json 2>/dev/null; echo mobo $a $?; done
deactivate
for a in $ALGS; do nice -n 19 python3 $S/dcscan_guns.py $D/base/$a/pfa_e-_5GeV.root $D/base/$a/pfa_e-_20GeV.root $D/base/$a/pfa_gamma_5GeV.root $D/base/$a/pfa_pi+_10GeV.root \
   $D/t00184/$a/e-_5GeV/pfa_seq.edm4hep.root $D/t00184/$a/e-_20GeV/pfa_seq.edm4hep.root $D/t00184/$a/gamma_5GeV/pfa_seq.edm4hep.root $D/t00184/$a/pi+_10GeV/pfa_seq.edm4hep.root > $A/guns_compl_$a.txt 2>&1; echo guns $a $?
  nice -n 19 python3 $S/geo_compare.py "base=$D/base/$a/ShipPFA_{g}.root" "t00184=$D/t00184/$a/{g}/ShipPFA.root" > $A/geo_$a.txt 2>&1; echo geo $a $?
done
echo DONE
