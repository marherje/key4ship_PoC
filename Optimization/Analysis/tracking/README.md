# Tracking studies (ACTSSequentialTracker on GENIE and guns)

The scripts behind the tracker work of October 2026 (memory/docs: material and energy-loss
overhaul, versions e6 to e13; lost-muon studies), kept in the repository so they can be rerun.

- Code paths are taken from the script's location.
- Inputs and outputs are on EOS under `SND_PFA_DATA` (default `/eos/experiment/ship/user/marquezh/snd_pfa`):
  GENIE files in `$SND_PFA_DATA/genie`, calibration guns in `$SND_PFA_DATA/calib`, everything this
  folder produces in `$SND_PFA_DATA/scratch/tracking` (or next to its input).

Environment: `source init_key4ship.sh`. Run one process at a time on lxplus (CLAUDE.md).

| Script | What it measures |
| --- | --- |
| `run_tag.sh` | Driver for one tracker version `TAG`: job4 + job6 on GENIE ref_a, muon / E_nu / q/p scores, plane coverage, then the 10/30/100 GeV muon guns. `JOB4=` picks another job4 options file, extra arguments go to job4. |
| `job4_mtcbranch.py` | job4 with CKF branching in the MTC only (`MTC_BRANCH`, default 2); run from `gaudi_jobs/genie_pipeline` |
| `planes.py` | Planes crossed by each primary muon vs planes on its track (pickle for the lost-muon tables) |
| `mulost.py`, `lostlong.py` | nu_mu CC muons without a GlobalTrack, and the long ones (>= 8 MTC planes): where their hits went |
| `nomtc_mu.py` | Muons crossing <= 3 MTC planes: what the silicon sees of them and what E_nu would gain |
| `mtconly.py` | Why high-p GENIE muon tracks are MTC-only, and their momentum error |
| `frag.py` | MTC muon coverage by segment |
| `glbchi2.py`, `segchi2.py` | chi2/ndf of GlobalTracks and of pure muon segments vs true momentum (pulls) |
| `genie_fl.py` | First/last measured layers of GENIE tracks |

Example (the e11 configuration, as in the memory notes):

```bash
TAG=e11 Optimization/Analysis/tracking/run_tag.sh
python3 Optimization/Analysis/tracking/mulost.py $SND_PFA_DATA/genie/tracks_pfa_ref_a_e11.root
```
