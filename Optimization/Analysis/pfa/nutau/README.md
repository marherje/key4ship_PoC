# nu_tau and event inventory studies

Can every visible particle of an event be reconstructed as an object of its own (ACTS track,
3D cluster), and is the tau's decay visible in the SiTarget? Outputs on EOS under
`$SND_PFA_DATA/scratch/nutau` (default `/eos/experiment/ship/user/marquezh/snd_pfa`).

| Script | What it does |
| --- | --- |
| `run_pfa_keep.sh <sample dir> <alg>` | job6 on a reconstructed sample (tracks of `launch_zone_reco.sh`), keeping its output as `<sample>/x/pfa_<alg>.edm4hep.root`; configuration from `clustering/props_v3.json` |
| `inventory.py <out.json> <pfa file> ...` | Per visible particle: separated 3D cluster (topo_eval.py's definition), dominated ACTS track, found; per tau: channel, flight length, and the impact parameter of its charged daughters at the true vertex (true / oracle on its own strip hits / reconstructed track) against the primary charged particles |

| `tracks_eval.py <out.json> <compact> <tracks_seq.edm4hep.root> [--pfa ShipPFA.root]` | What the ACTS tracks deliver, from job4's output alone: efficiency per charged particle (physics and visible denominators), fakes and clones per collection; a straight-line vertex from the first SiTarget hits (oracle: each particle's own hits; reco: the tracks) against the true vertex and the PFA's cluster vertex, split by the detector the interaction is in; prong multiplicity per event category (nu_tau CC by channel) |
| `own_hit_eff.py <tracks_seq.edm4hep.root> [MAXEV]` | SiTarget tracking on each particle's OWN hits (no folding of secondaries): charged primaries and tau daughters of SiTarget-vertex events with a track that is >= 50 % theirs / whose first 3 hits per view are theirs, by planes crossed; impact parameter of those tracks at the true vertex against the oracle |
| `head_stats.py <tracks_seq.edm4hep.root> <MAXEV>` | Where the first 3 hits per view of long primary-dominated SiTarget tracks come from (own / upstream / other primary / secondary e / noise), and whether the particle's own hit in that plane was free; status and results in `docs/sitarget_tracking_status.md` |
| `vtx_emulate.py <compact> <lines.log> <tracks.edm4hep.root> [MAXEV]` | The tracker's vertex search (PHASE 4.5) replayed on its DEBUG `[vtxline]` dump, scored against the true vertex for a grid of error models and cuts; "reach" = events with >= 2 lines within 0.5 mm of it |
| `launch_sitrk_variants.sh <sample dir> <snapshot> <tag>="SEQ_Prop=value ..." ...` | ACTSSequentialTracker variants on HTCondor, each job4 (`job4_variant.py`: tracker properties from `SEQ_*` environment variables) then `tracks_eval.py`; the build-tree tracker is copied to `build/devsnap/<snapshot>` and loaded ahead of `install/`, so code under test never replaces what running jobs use |

Samples: the topology T7 (tau- 30 GeV + jet, `clustering/launch_topo_sims.sh`, keeps every
particle) and a dedicated GENIE nu_tau sample on the baseline
(`simulation/run_script/steer/genie_nutau_base20.sh`: flux of the 2026-10-22 final-target
production with charm, `GENIE_FLAVOURS=16,-16`, `KEEP_ALL=1` in `clustering/genie_variant.py`).

```bash
T=$SND_PFA_DATA/scratch/topo/base20/B
for a in 50 100 250 500; do Optimization/Analysis/pfa/nutau/run_pfa_keep.sh $T/T7_$a nuclue; done
python3 Optimization/Analysis/pfa/nutau/inventory.py $SND_PFA_DATA/scratch/nutau/inventory_base20_B_T7_nuclue.json \
    $T/T7_{50,100,250,500}/x/pfa_nuclue.edm4hep.root
```
