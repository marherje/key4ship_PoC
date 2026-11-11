#!/bin/bash
# NuCLUE variants on a set of topology samples (baseline, vertex 20 planes before the SiPad),
# locally, one after the other, against the round-5 references (r5/topo_<config>.json).
#   nuclue_topo_test.sh "<tag>|<json props>" ...      (SAMPLES="T1_500 ..." to change the samples)
S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
V=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}/scratch/topo/base20
SAMPLES=${SAMPLES:-T1_100 T1_500 T2_250 T3_250 T4_250 T5_250 T6_500}
summ() { python3 -c "
import json,sys; j=json.load(open(sys.argv[1]))['summary']
print('%-12s %-14s F1 %.3f sep %.3f'%(sys.argv[2], sys.argv[3], j['f1'], j['particles_separated']), {k:round(v,2) for k,v in j['separated_by_type'].items()})" $1 $2 $3; }
for s in $SAMPLES; do
  for ref in k4clue cluemod nuclue; do summ $V/B/$s/r5/topo_$ref.json $s $ref; done
  for cfg in "$@"; do
    t=${cfg%%|*}
    TOPO=1 $S/gun_quick.sh $V B $s $t nuclue "${cfg#*|}" > /dev/null 2>&1
    summ $V/B/$s/x/topo_$t.json $s $t
  done
done
