# SiTarget tracking and vertex — status and handoff (2026-10-28)

Branch `feature/mtc-tracking`, **nothing committed** (the user said not to commit the ACTS
work yet). Everything below is in the working tree. The tracker under test is the build tree,
**not installed**.

## Why this work exists

The MOBO objectives are reconstruction quantities without ML, so they can be computed for
any geometry (user decision 2026-10-27, from a colleague's ν_τ BDT, see the memory note
`nutau-bdt-reference`):

- **Objectives:** cost, vertex Δz σ68, muon efficiency × resolution, shower dθ q68,
  missing-p_T σ68.
- **Recorded as diagnostics:** E_vis, EM/H parts, nparticles, `dtheta_e`.

None of these is in `Optimization/mobo/src/mobo/ship/metrics.py` yet.

**Clustering does not matter for these objectives.** In study r7b (16k ν_τ, 4 samples, all
channels including muonless), shower dθ and ptmiss come out identical with Truth, NuCLUE, the
other algorithms and no clustering. Results are in
`$SND_PFA_DATA/scratch/zones2/base20/G/nutau_all/shower_dir_r7b.{json,txt}`.

**The vertex dominates instead.** For τ→h, shower dθ is 517 mrad with the reconstructed
vertex and 59 mrad with the true one. So the work moved to SiTarget tracking and the vertex.
The SiTarget oracle (straight lines through each particle's own strip hits) gives
dz σ68 0.42 mm and dx/dy 0.06 mm. The tracker was at 6.5 mm with 7 % of vertices found.

**User decisions:**

- Fix this in **software**, not by interleaving SiPad planes with the SiTarget. A stereo U
  view would be the hardware option worth a MOBO parameter later.
- **The vertex finder goes INSIDE `ACTSSequentialTracker`** (answered 2026-10-28). It is
  not a separate algorithm, in line with the 2026-10-15 rule "improve the tracker itself,
  no post-algorithms".
- **No geometry fine-tuning:** every cut must be derived from the geometry or be statistical.

## Code changes (`gaudi_source/ACTSSequentialTracker.cpp`)

### Projective strip tracking (SiTarget, det 0, PHASE 2)

The code is in an anonymous namespace: `ProjHit`, `ProjConfig`, `ProjCandidate`, the
`proj::` helpers and `projectiveCandidates()`.

1. **Per view (X planes, Y planes):** Hough tracklets in sliding windows, using the
   detector's own seeding settings (22 layers, stride 11, residual window 2 mm).
2. **Road following** layer by layer, both ways, from each tracklet. The road is
   `roadMin + roadSlope·dz` around a line through the last `fitPoints` hits. A free hit is
   preferred, and a used one is taken only if no free hit is on the road.
3. **Pairing X tracks with Y tracks:**
   - by layer-set Jaccard overlap (`ProjPairMinOverlap`);
   - by start-layer gap (`ProjPairMaxStartGap`);
   - with an optional SiPad 2D confirmation for tracks that reach the end;
   - greedy unique assignment.
4. **Kalman refit** of the frozen hit list from the front surface, refit again from the
   smoothed front, then **iterative worst-hit removal** (`ProjOutlierChi2`, at most 1/3 of
   the hits). Optionally a momentum-hypothesis scan (`ProjMomentumScan`), keeping the fit
   whose χ²/ndf is closest to 1.
5. The result is accepted with the usual segment cuts and becomes a `SeqSegment`.
   `ProjectiveCKFFallback` decides whether the old X×Y-seed + CKF iterations still run on
   the leftover hits.
6. The PHASE 2.5 same-detector merge is **skipped for det 0** when projective is on. Its
   30 mm / 0.3 rad windows glued particles of one vertex together.

### New properties

All default to the old behaviour (projective off).

| Property | Default | Meaning |
|---|---|---|
| `ProjectiveStripTracking` | false | switch the projective pass on |
| `ProjectiveCKFFallback` | true | also run the old seeding + CKF on the leftover hits |
| `ProjRoadMin`, `ProjRoadSlope` | 0.5 mm, 0.03 | downstream road |
| `ProjHeadRoadMin`, `ProjHeadRoadSlope`, `ProjHeadFitPoints` | 0.5, 0.03, 3 | upstream road |
| `ProjMaxHoles`, `ProjMinLayers`, `ProjFitPoints`, `ProjMaxPeaks` | 3, 4, 3, 40 | following |
| **`ProjHeadRewalk`** | 0.0 | after a projection track is complete, drop this fraction at the upstream end and follow back again from the remainder |
| **`ProjHeadMaxHoles`** | −1 (= `ProjMaxHoles`) | holes allowed going upstream |
| `ProjPairMinOverlap`, `ProjPairMaxStartGap`, `ProjPairShareOverlap` | 0.5, −1 (off), 0 (off) | pairing |
| `ProjPadLayers`, `ProjPadWindow`, `ProjPadWeight` | 3, 8 mm, 0.5 | SiPad confirmation |
| `ProjDedxWeight` | 0 | penalty on the X/Y truncated-mean dE/dx mismatch |
| `ProjMomentumScan` | empty | q/p hypotheses for the refit [GeV] |
| `ProjOutlierChi2` | 16 | outlier-drop threshold |

## Tools (`Optimization/Analysis/pfa/nutau/`, see its README)

- `job4_variant.py`: runs `job4_tracking_seq.py` with tracker properties taken from
  `SEQ_<Prop>=value` environment variables. `JOB4_OUTPUT` sets the output file and
  `JOB4_EVTMAX` the event count.
- `launch_sitrk_variants.sh <sample dir> <snapshot> tag="SEQ_A=.. SEQ_B=.." ...`:
  - copies the build-tree `libSND_reco.so` and configurables to
    `build/devsnap/<snapshot>`, so code under test never replaces `install/`, which other
    jobs load;
  - runs one HTCondor job per variant (12 GB, workday): job4, then `tracks_eval.py` (to
    `eval_<tag>.txt`), then `own_hit_eff.py` (to `own_<tag>.txt`).
  - Snapshots are reused, never overwritten, so **use a new snapshot name after every
    rebuild**: s2 is the momentum scan, s3 the head re-walk.
- `tracks_eval.py`: track efficiency (folds Geant4 secondaries onto primaries), fakes,
  clones, funnel, and the vertex: oracle / `reco` / **`reco_up`** = the most upstream point
  where ≥2 track lines meet (`upstream_vertex()`).
- `own_hit_eff.py`: efficiency on each particle's OWN hits, with no folding. This is the
  honest number for the vertex: "own head" means the first 3 hits in both views are the
  particle's, plus the IP at the true vertex.
- `head_stats.py`: where the head hits of long tracks come from.

**Test sample:** `$SND_PFA_DATA/scratch/sitrk/nutau4k`
(`$SND_PFA_DATA = /eos/experiment/ship/user/marquezh/snd_pfa`):

- 4000 GENIE ν_τ events on base20, `KEEP_ALL`;
- `events.edm4hep.root` is the job1 output, alongside `geometry.xml`;
- 738 events have their vertex in the SiTarget;
- every `tracks_<tag>.edm4hep.root` is **15 GB**, so delete those no longer needed.

`nutau1k` holds the first 1000-event tests.

## Results (nutau4k, SiTarget-vertex events)

`p` = `ProjectiveStripTracking=1 ProjectiveCKFFallback=0 ProjPairMaxStartGap=3`.

| variant | own head, ≥40 planes | own IP median | IP < 0.5 mm | reco_up found | \|dz\|<1 mm | dz σ68 | dx σ68 |
|---|---|---|---|---|---|---|---|
| base (installed defaults) | 0.042 | 3.16 mm | 0.25 | 0.07 | 0.33 | 6.5 mm | 1.25 |
| p | 0.082 | 1.12 | 0.40 | 0.14 | 0.32 | 5.0 | 0.97 |
| pm = p + `ProjMomentumScan=0.5,1,2,4,8,16` | 0.075 | 1.31 | 0.35 | 0.29 | 0.20 | 13.3 | 3.8 |
| pmfb = pm + CKF fallback | 0.075 | 1.41 | 0.34 | 0.32 | 0.19 | 13.7 | 4.3 |
| pmo = pm + `ProjPairMinOverlap=0.7` | 0.074 | 1.22 | 0.36 | 0.16 | 0.30 | 8.7 | 2.0 |
| h1 = p + `ProjHeadMaxHoles=1` | 0.093 | 0.93 | 0.40 | 0.15 | 0.32 | 13.5 | 1.5 |
| **rw = p + `ProjHeadRewalk=0.5`** | **0.135** | **0.41** | **0.53** | **0.24** | **0.44** | **5.5** | 1.6 |
| rwh = rw + `ProjHeadMaxHoles=1` | 0.156 | 0.37 | 0.56 | 0.30 | 0.34 | 32.8 | 4.8 |
| rwht = rwh + `ProjHeadRoadMin=0.25 ProjHeadRoadSlope=0.015` | 0.187 | 0.41 | 0.52 | 0.43 | 0.23 | 44.3 | 6.4 |
| pmrwh = rwh + momentum scan | 0.153 | 0.33 | 0.59 | 0.41 | 0.27 | 41.5 | 6.6 |
| oracle | – | 0.06 | – | 0.78 | 0.88 | 0.42 | 0.06 |

Own-track efficiency for ≥40 planes is 0.40 for base, 0.57 for p and 0.61 for rw. Primaries
crossing fewer than 16 planes stay below 0.1 in every variant.

**Reading:**

- **`rw` is the current best configuration.** It is the candidate default for the SiTarget,
  but it is not yet in `job4_tracking_seq.py`.
- The momentum scan adds mostly secondary tracks, which hurts the vertex.
- **The bottleneck is now the vertex finder, not the tracks.** `rwh`, `rwht` and `pmrwh`
  give cleaner heads and better IPs, yet their vertex is worse (σ68 33–44 mm). They produce
  more tracks, and `upstream_vertex()` (most upstream crossing of any two lines) then picks
  pairs of secondaries or fakes that cross early.
- Folded efficiencies in `tracks_eval` look much better than the own-hit ones (τ hadrons
  0.59 → 0.75). In KEEP_ALL samples those gains are mostly secondaries (π0 conversion e±,
  interaction protons, D0 daughters) credited to primaries. Always check `own_hit_eff.py`.

**Head diagnosis** (`head_stats.py` on `tracks_p`, 2000 events, 74 long tracks):

- Only ~40 % of first hits are the particle's own. About 15–20 % are back-splash upstream
  of the vertex, ~20 % belong to another primary and ~20 % are secondary e±.
- In ~2/3 of the foreign head hits, the particle's own hit in that plane was **free and
  more than 0.5 mm away**. So the cause is not the free-hit preference: the Hough tracklet
  (22 layers, 2 mm residual) is taken whole and holds neighbours near the vertex.
  `ProjHeadRewalk` is the fix for that.

## Roadmap to usable MOBO objectives (agreed with the user 2026-10-28)

Status: `☐` pending · `◐` in progress · `☑` done.

| # | Step | Status |
|---|---|---|
| 1 | Vertex finder inside `ACTSSequentialTracker`, persisted in its output | ◐ code written 2026-10-28, **not yet compiled** (see below) |
| 2 | The PFA uses that vertex when it is in the SiTarget, then shower dθ and missing p_T are measured again (`shower_dir_eval.py`, r7b samples) | ☐ |
| 3 | Agreed objectives in `mobo/ship/metrics.py`: vertex Δz σ68, muon eff × p resolution, shower dθ q68, missing-p_T σ68 (cost exists) | ☐ |
| 4 | Check everything on a second geometry variant (no fine-tuning rule) | ☐ |
| – | MTC: vertex for interactions in the MTC (~70 %) and muon p resolution (σ68 ~50 %) remain the weak point, see the memory note `mtc-tracking-next` | ☐ |

Muon state at 2026-10-28, not touched by this work: τ→μ efficiency 0.76 (0.95 if the vertex is in
the SiTarget, 0.68 if it is in the MTC); p_μ σ68 ~0.5 above 5 GeV; 32 % of the muons cross fewer
than 8 MTC layers. `eff_muon_id` and `res_pmu` already exist in `metrics.py`, but the
efficiency × resolution product does not.

### Step 1 state: PHASE 4.5 vertex finder

Written in `ACTSSequentialTracker.cpp`, behind `VertexFinding` (default false):

- **Line per written track:** each written track (global, promoted, local) with at least
  `VtxMinHits` SiTarget measurements gives a straight line from its **most upstream smoothed
  SiTarget KF state**.
  - Position and slopes come from the smoothed parameters.
  - The variances are the KF ones (they include multiple scattering) projected upstream as
    `varPos + s²·varSlope`.
  - Everything is scaled by max(1, χ²/ndf).
- **`vtx::find`:**
  - every free pair of lines seeds a candidate;
  - the candidate gathers every compatible line (χ² < `VtxTrackChi2`, first hit at most
    `VtxMaxGapLayers` layer pitches downstream and at most half a pitch upstream) and is
    refitted, iterating;
  - candidates are ranked by **multiplicity first, then most upstream**;
  - the winner's lines are removed and the search repeats, up to `VtxMaxVertices`.
- **Layer pitch:** the median per-ordinal spacing of the event's SiTarget measurement
  surfaces, so there is no geometry constant.
- **Output `SiTargetVertices`** (`edm4hep::Vertex`):
  - the first has type 1 (primary candidate);
  - position and covariance are in DD4hep coordinates;
  - `parameters` = (collection, index) pairs of the members, collection 0/1/2/3 =
    SiTarget/SiPad/MTC/Global tracks.
- `tracks_eval.py` reports it as the `tracker` row when present.

**Compiled 2026-10-28 (snapshot s4).** Running on nutau4k as `rwv` / `rwhv` (= rw / rwh +
`SEQ_VertexFinding=1`; HTCondor clusters 21355169/70); compare their `tracker` row with
`reco_up`.

**Smoke test (60 events, build tree + DEBUG `[vtxline]` dump of every line, snapshot s5):**

- The lines are right: the KF line agrees with a straight line through the track's first
  three hits per view (positions to ~0.1 mm, slopes to ~0.01), and the frame is right (a line
  starting 1 mm downstream of the true vertex passes 0.23 mm from it).
- **The errors are too small.** The KF error at the first hit is the strip resolution
  (~25-50 µm), but even the best lines miss the true vertex by 0.2-0.4 mm (pull ~9), the head
  contamination of the projective tracker (only ~40 % of first hits are the particle's own,
  see the head diagnosis) that no fit error carries. With `VtxTrackChi2` 9 two good lines are
  rarely accepted together.
- **Most lines do not come from the vertex:** of the 51 lines starting within 35 mm
  downstream of the true vertex in 12 SiTarget events, only one passes within 0.5 mm of it
  (median 28 mm): secondaries (conversions, interactions) and tracks with foreign heads; a
  few lines start upstream of the vertex. On these events no search can do better than the
  input: "reach" (≥ 2 lines within 0.5 mm) was 0.
- `vtx_emulate.py` replays `vtx::find` on the dump and reproduces the compiled result (2/14
  events with a vertex); it scans error floors, an MS term, the χ² cut, the gap and the
  ranking. 4000-event dumps for rw and rwh in
  `$SND_PFA_DATA/scratch/sitrk/vtxdbg/lines_{rw,rwh}.log` (jobs `vtxdbg_*`).

**4000-event results (2026-10-29).** Compiled finder: `rwv` tracker found .20, |dz|<1 of found
.43, s68 13.6 mm (`reco_up` .24 / .44 / 5.5 mm); `rwhv` .24 / .39 / 36.5 mm. `vtx_emulate.py` on
the dumps (`vtxdbg/emu_{rw,rwh}.txt`), as fractions of all 738 SiTarget-vertex events:

| | rw | rwh |
|---|---|---|
| reach: >= 2 lines within 0.5 / 1 / 2 mm of the true vertex | .107 / .123 / .157 | .112 / .127 / .160 |
| best \|dx\|<1 mm over the 15 configurations | .11 | .11 |
| as compiled (floor 0, chi2 9, gap 3 layers) | .09 | .09 |
| floor .3 mm, gap 1 layer (cleanest: found .20, s68 dx 3.6 mm, dy/dz .67/.45 mm) | .10 | .10 |

- **The search is not the limit: the lines are.** Every configuration finds the true vertex
  within 1 mm in 9-11 % of the events, against 12 % that the lines allow at all (oracle .88).
  Error floor, MS term, chi2 cut and ranking only move how many *wrong* vertices are found.
- 610 of 738 events have >= 2 lines, but in only 1 in 8 do two of them pass within 1 mm of the
  vertex: the primaries' tracks start late or with foreign heads (the head diagnosis above).
- HeadMaxHoles 1 (rwh) gives the same reach as rw; its larger dz s68 is wrong vertices, not
  lost ones.
- ⇒ Next lever is the track heads near the vertex, not the vertex fit. The finder's settings
  only decide purity: a small gap (1 layer) and a 0.3 mm floor keep the found vertices clean.

**2026-10-30, snapshot s6:** new defaults `VtxPosFloor` 0.3 mm and `VtxMaxGapLayers` 1, and
`ProjVertexHeadLayers` (provisional vertex of the paired projective tracks, then each track's
head re-chosen on the line from it to the track's anchor hit, within the head road). nutau4k,
738 SiTarget-vertex events:

| variant | tracker found | dz median / s68 | dx / dy s68 | \|dz\|<1 (of found) | own head >= 40 planes | own IP median |
|---|---|---|---|---|---|---|
| rw, `reco_up` | .24 | -0.01 / 5.53 mm | 1.59 / 2.58 | .44 | .135 | .41 mm |
| rwv (old defaults) | .20 | 0.07 / 13.57 | 4.72 / 3.68 | .43 | .135 | .41 |
| **rwv2 (floor .3, gap 1)** | .20 | 0.26 / **3.57** | **0.45 / 0.67** | **.50** | .135 | .41 |
| rwvh3 (+ vertex head, 3 layers) | .21 | 0.20 / 3.82 | 0.50 / 0.68 | .48 | .132 | .42 |
| rwvh6 (+ vertex head, 6 layers) | .21 | 0.20 / 3.96 | 0.55 / 0.65 | .46 | .141 | .42 |

- Step 1 works as `vtx_emulate.py` predicted: same efficiency, far fewer wrong vertices
  (s68 5.5 → 3.6 mm along the beam, 1.6/2.6 → 0.45/0.67 mm across).
- **The vertex-constrained head does nothing measurable.** It needs the right vertex to pull
  the heads to, and the provisional vertex comes from the same contaminated heads (right in
  ~1 event in 10), so the compatibility checks reject the re-walk or it pulls to a wrong
  point. Left in the code, off by default.
- Bigger than the heads: charged primaries with fewer than 16 own planes (1113 of 2639, the
  hadrons that interact in the first few W plates) get an own track in under 8 % of cases.

**2026-10-31: vertex from the strip hits (`hit_vertex.py`, prototype in Python).** Full study
and every variant: artifact https://claude.ai/artifact/QTabC7pihKvwGYmQ5sSr19. On the 738 events
(`hitvtx/rwv2.npz` from `hit_vertex_extract.py`), fractions of all events:

| | found | \|dz\|<1 | \|dz\|<5 | \|dr\|<0.5 |
|---|---|---|---|---|
| tracker vertex rwv2 | .20 | .10 | .15 | .12 |
| **`xchain` + tracker x,y where both agree** | **.86** | **.38** | **.65** | **.32** |
| oracle (own truth hits) | .78 | .69 | .77 | – |

`xchain`: per plane the densest group of >= 2 hits within 1 mm that continues (>= 2 hits within
4 mm in the view's next plane), stepped upstream while the previous plane still has >= 2 hits
within 1 mm; the most upstream X-view group with a Y group within a pitch sets z = X plane -
0.26 pitch (W sits upstream of the X planes only; in C++ the offset must come from DD4hep);
transverse from hit-pair intercepts. Right plane in 64 % (hit ceiling 67-86 %); core s68 dz
1.14 mm (the 3.5 mm plate), dx/dy .36/.90 mm. Dead ends: onset, z-scan convergence, hybrid,
strip merging, activity ranking, z refinement by convergence. Even/odd split stable.

**Ported 2026-10-31 (snapshot s7):** `hitvtx::find` in PHASE 4.5, properties `VertexFromHits`
(default false), `VtxHitGroupMin` 2, `VtxHitGroupWidth` 1 mm, `VtxHitContinueWidth` 4 mm,
`VtxHitTrackMaxDr` 5 mm; z offset = W/2 + `SiTarget_module_offset` + sensor/2 from DD4hep (2.9 mm).
nutau4k `rwhit` (= rwv2 + `SEQ_VertexFromHits=1`): primary found .86, |dz|<1 .45 / <5 .75 of
found (.39 / .65 of all) — same as the prototype; no primary at all in the 3249 SiPad/MTC/upstream
events. Port details: the strip planes are taken BEFORE the PHASE 1 purge (1 mm window removes
>40 % of the strips around the vertex), and Y strips carry their coordinate in loc1 (the code
checks which global axis each view measures). C++ also merges with any coincident track vertex,
not only the first.

**Roadmap steps 2-4 done 2026-11-01** (artifact sections "Two more geometries", "What it does
for the PFA", "As MOBO objectives"):

- *Second and third geometry* (`sitrk/nutau4k_thickW`, `sitrk/nutau4k_t00184`, new 4000-event
  nu_tau samples in `zones2/<geom>/G/nutau_s2027`, jobs `nutau4k_chain_<geom>`): found .87 / .82,
  |dz|<5 .68 / .68 of all; |dz|<1 .20 / .16 (the 7-8 mm plate), offset 4.65 / 5.15 mm from DD4hep;
  no primary for interactions downstream of the SiTarget.
- *PFA*: `SNDPFOBuilder.VertexMode = "tracker"` (+ `VertexCollection`), cluster vertex as
  fallback. nutau4k SiTarget events (`nutau4k/pfa_vtx/`, `shower_dir_eval.py --zrange 0,1320`):
  vertex dz s68 38-50 -> 1.4-7.6 mm, shower dtheta q68 385-560 -> 80-243 mrad (true-vertex
  ceiling 62-205), ptmiss s68 5-13 -> 1.1-1.8 GeV.
- *MOBO*: `metrics.pfa_metrics(path, zrange)` adds `vtx_frac1mm_si`, `vtx_frac5mm_si`,
  `vtx_found_si`, `vtx_dz_s68_si`, `shw_dtheta_q68_si`, `ptmiss_s68_si` (tests in
  `test_pfa_metrics.py`); the payload passes the SiTarget extent. Evaluator option
  `sitarget_vertex` (default false) sets `SND_SITARGET_VERTEX=1`, read by
  `job4_tracking_seq.py` (projective tracking + VertexFinding + VertexFromHits) and
  `job6_pfa.py` (VertexMode tracker). Needs `make install` before a campaign.
- Muon check 2026-11-03 (`sitrk/mucheck_base20`, job `mucheck_base20`: MOBO chain on 2000
  fresh all-flavour GENIE interactions, base20, with/without `SND_SITARGET_VERTEX`, same
  events): eff_muon_id .647/.646, dpmu_q68 .348/.343, res_pmu .477/.490, res_enu .403/.404 --
  no effect beyond statistics; vtx_frac1mm_si 0/.36, shw_dtheta_q68_si 535/183 mrad,
  ptmiss_s68_si 10.2/1.9 GeV.
- Open: which metrics become objectives; `make install` before a campaign.
- `test_payload_smoke.py::test_every_step_left_its_artefacts` fails independently of this
  (expects intermediates that `drop_consumed` deletes).

Sandbox note: `condor_submit`/`condor_q` are excluded from the Claude Code sandbox only when the
command starts with them; called from a script (`launch_sitrk_variants.sh`) or after `cd ... &&`
they fail on DNS (`wtfis.cern.ch`). Use `NO_SUBMIT=1 launch_sitrk_variants.sh ...` and then a
bare `condor_submit <file>.sub`.

## Next steps (detail)

1. **Vertex finder inside `ACTSSequentialTracker`**, after the SiTarget segments exist and
   before the write. It replaces the evaluator's `upstream_vertex` logic and is what the
   MOBO objective should read. Ideas:
   - weight tracks by quality (hit count, χ²/ndf, own-like heads, the KF state at the first
     hit with its covariance rather than 3-point lines);
   - require ≥3 compatible tracks, or 2 with a high-quality pair;
   - adaptive / iterative reweighting, and rejection of isolated early crossings;
   - downweight tracks starting far downstream of the candidate.

   It needs a persisted output: a `Vertex` collection or the track reference points. Then
   `tracks_eval.py` / `PFASummaryWriter` should read it.
2. Re-test `rwh` and `rwht` with the new vertex finder. Their tracks are better, and they
   lost only because of the finder.
3. Short primaries (< 16 planes, own-track eff < 0.1) are untouched: the minimum layers and
   holes, and the seeding windows.
4. Then:
   - set the winning properties in `gaudi_jobs/genie_pipeline/job4_tracking_seq.py` and
     `Optimization/Analysis/job4*` (check which one MOBO uses);
   - `make install`, but only when `condor_q` shows no job using `install/`;
   - test a second geometry variant (no fine-tuning rule);
   - add the objective set to `mobo/ship/metrics.py`.

## Operational notes

- **lxplus is shared:** heavy work goes to HTCondor, at most one local process (under
  `nice`). See `CLAUDE.md`.
- Build with `cd build && make -j2 SND_reco`. Do not `make install` while jobs run from
  `install/`.
- A Configurable property that was never set is not an attribute. `job4_variant.py` uses
  `getValuedProperties()` / `getDefaultProperty()` for that.
- Background shell watchers on `condor_q` were killed by Claude Code under memory pressure.
  Check the queue by hand instead.
