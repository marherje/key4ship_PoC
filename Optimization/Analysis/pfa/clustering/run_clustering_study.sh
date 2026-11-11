#!/bin/bash
# Preliminary comparison of the 3D clusterings (2026-10-23): CLUEMod, CyberCluster, k4CLUE, Arbor.
# Sequential, one process at a time. GENIE ref_a e11 tracks (2000 events) and guns on two geometries.
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)
DATA=${SND_PFA_DATA:-/eos/experiment/ship/user/marquezh/snd_pfa}
D=$DATA/scratch/clustering
O=$DATA/genie
G=$DATA/scratch/descr_guns
V=$DATA/scratch/variant_t00184
cd $R && source init_key4ship.sh >/dev/null 2>&1
ALGS="cluemod cybercluster k4clue arbor"
for a in $ALGS; do
  cd $R/gaudi_jobs/genie_pipeline
  t0=$(date +%s)
  INPUT_FILE=$O/tracks_pfa_ref_a_e11.root OUTPUT_FILE=$D/pfa_genie_$a.root PFA_HADRONIC_ALGORITHM=$a PFA_HADRONIC_CLUSTERS=HadronicClusters nice -n 19 k4run job6_pfa.py > $D/job6_genie_$a.log 2>&1; rc=$?
  echo "genie $a job6 rc=$rc $(( $(date +%s) - t0 )) s"
  INPUT_FILE=$D/pfa_genie_$a.root PFA_RNTUPLE_FILE=$D/ShipPFA_genie_$a.root nice -n 19 k4run job7_pfa_rntuple.py > $D/job7_genie_$a.log 2>&1; echo "genie $a job7 rc=$?"
  for g in e-_5GeV e-_20GeV gamma_5GeV pi+_10GeV mu-_10GeV e-_5GeV_t30 proton_1.5GeV; do
    mkdir -p $D/base/$a $D/t00184/$a
    INPUT_FILE=$G/tracks_calib_$g.root OUTPUT_FILE=$D/base/$a/pfa_$g.root PFA_HADRONIC_ALGORITHM=$a nice -n 19 k4run job6_pfa.py > $D/base/$a/job6_$g.log 2>&1 && \
    INPUT_FILE=$D/base/$a/pfa_$g.root PFA_RNTUPLE_FILE=$D/base/$a/ShipPFA_$g.root nice -n 19 k4run job7_pfa_rntuple.py > $D/base/$a/job7_$g.log 2>&1; r1=$?
    W=$D/t00184/$a/$g; mkdir -p $W; ln -sf $V/$g/tracks_seq.edm4hep.root $W/tracks_seq.edm4hep.root
    (cd $W && SND_COMPACT=$V/geometry.xml PFA_HADRONIC_ALGORITHM=$a nice -n 19 k4run $R/Optimization/Analysis/job6_pfa.py > job6.log 2>&1 && \
      SND_COMPACT=$V/geometry.xml nice -n 19 k4run $R/Optimization/Analysis/job7_pfa_rntuple.py > job7.log 2>&1); r2=$?
    echo "guns $a $g base=$r1 t00184=$r2"
  done
done
echo DONE
