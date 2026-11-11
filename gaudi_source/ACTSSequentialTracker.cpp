// ---------------------------------------------------------------------------
// ACTSSequentialTracker — sequential per-subdetector tracking + splicing.
//
// The alternative to ACTSProtoTracker's single global CKF. Instead of running
// one combinatorial fit across SiTarget + SiPad + MTC at once (and inflating
// the SiPad's information weight so its unambiguous 2D points anchor the
// trajectory in y), this algorithm:
//
//   1. finds track SEGMENTS independently inside each subdetector, with a CKF
//      that navigates only that subdetector's surfaces — two search iterations
//      per detector, each seed refined by a re-seed pass, with the hits of the
//      first iteration's winners removed before the second;
//   2. SPLICES segments of ADJACENT detectors (SiTarget<->SiPad, SiPad<->MTC)
//      whose ends extrapolate onto each other, and accepts the splice only if
//      a combined Kalman refit over the union of their hits fits;
//   3. writes the spliced chains to GlobalTracks and every segment that was
//      not absorbed into a chain to its own detector's local collection.
//
// There are no per-detector information weights and no annealing here, by
// design: those existed to resolve the SiTarget strip / MTC U-V ambiguity
// against the SiPad inside ONE fit. Per-detector fits do not have that
// ambiguity to resolve, so every measurement enters at its nominal variance.
//
// A track may be born anywhere — at the front, middle or back of the SiTarget,
// inside the SiPad, or inside the MTC. Nothing here requires a SiTarget segment
// to exist: each detector seeds itself, and a single-detector segment that
// splices with nothing is a legitimate local track, not a failure.
//
// ACTSProtoTracker is untouched and still selectable; the two live side by side
// and the job4 steering picks one. Everything below is in an anonymous
// namespace because both translation units define these helper types and both
// are linked into the same module (libSND_reco).
// ---------------------------------------------------------------------------

// DD4hep
#include "DD4hep/DD4hepUnits.h"
#include "DD4hep/Detector.h"

// Gaudi
#include "Gaudi/Algorithm.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/ServiceHandle.h"
#include "k4FWCore/DataHandle.h"

// DD4hep segmentation
#include "DDSegmentation/BitFieldCoder.h"

// edm4hep
#include "edm4hep/TrackerHit3DCollection.h"
#include "edm4hep/TrackCollection.h"
#include "edm4hep/MutableTrack.h"
#include "edm4hep/VertexCollection.h"

// ACTS
#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/Surfaces/Surface.hpp"
#include "Acts/Surfaces/PlaneSurface.hpp"

#include "Acts/Propagator/EigenStepper.hpp"
#include "Acts/Propagator/Propagator.hpp"
#include "Acts/Propagator/PropagatorOptions.hpp"
#include "Acts/Propagator/DirectNavigator.hpp"
#include "Acts/Propagator/ActorList.hpp"
#include "Acts/Propagator/MaterialInteractor.hpp"
#include "Acts/Propagator/VoidNavigator.hpp"
#include "Acts/Surfaces/BoundaryTolerance.hpp"
#include "Acts/Propagator/Navigator.hpp"

#include "Acts/TrackFitting/GainMatrixUpdater.hpp"
#include "Acts/TrackFitting/GainMatrixSmoother.hpp"
#include "Acts/TrackFitting/KalmanFitter.hpp"
#include "Acts/TrackFinding/CombinatorialKalmanFilter.hpp"
#include "Acts/TrackFinding/MeasurementSelector.hpp"
#include "Acts/TrackFinding/TrackStateCreator.hpp"
#include "Acts/EventData/Types.hpp"

#include "Acts/EventData/TrackContainer.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/EventData/TrackParameters.hpp"

#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/MagneticField/MagneticFieldProvider.hpp"

#include "Acts/Utilities/CalibrationContext.hpp"
#include "Acts/EventData/MeasurementHelpers.hpp"
#include "Acts/EventData/SubspaceHelpers.hpp"
#include "Acts/EventData/SourceLink.hpp"

// SND geometry service
#include "ISNDGeoSvc.h"

// Standard
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

// ---------------------------------------------------------------------------
// Measurement and source-link plumbing.
//
// Same shapes as ACTSProtoTracker's, deliberately re-declared here rather than
// shared through a header: the two trackers are independent by construction, so
// tuning one can never silently move the other. The anonymous namespace keeps
// the duplicate names from colliding at link time.
// ---------------------------------------------------------------------------

struct SeqMeasurement {
  const Acts::Surface* surface     = nullptr;
  double               localCoord  = 0.0;
  double               localCoord2 = 0.0;
  double               variance    = 0.0;
  double               variance2   = 0.0;
  bool                 is2D        = false;
  int                  detectorID  = -1;   // 0=SiTarget, 1=SiPad, 2=MTC
  int                  plane       = -1;
  float                time        = 0.0f;
  float                eDep        = 0.0f;
  // Carried through purely so a segment can be joined back to MC truth
  // offline: all three measurement converters copy the originating hit's
  // cellID onto their output, so it is a stable key into the *HitsWindowed
  // collections and their parallel *ContribParticleIDs frame parameter.
  uint64_t             cellID      = 0;
  // Index of the TrackerHit3D this came from, inside its own input
  // collection (SiTarget/SiPad/MTC, i.e. `detectorID` picks the collection).
  // It is what lets a written Track point back at its hits, which is how any
  // consumer -- MC-truth studies, SND-PFA's muon corridor -- finds out which
  // particle built a track. -1 when unknown.
  int                  srcIndex    = -1;

  SeqMeasurement(const Acts::Surface* sf, double lc, double lc2,
                 double var, double var2, bool twod, int detID, int pl,
                 float t, float e, uint64_t cid, int srcIdx = -1)
      : surface(sf), localCoord(lc), localCoord2(lc2),
        variance(var), variance2(var2), is2D(twod),
        detectorID(detID), plane(pl), time(t), eDep(e), cellID(cid),
        srcIndex(srcIdx) {}
};

struct SeqSourceLink {
  Acts::GeometryIdentifier geometryId() const { return m_geometryId; }
  std::size_t index = 0;
  void setGeometryId(Acts::GeometryIdentifier gid) { m_geometryId = gid; }
private:
  Acts::GeometryIdentifier m_geometryId;
};

// Range of source links on one surface. The vector must be sorted by geometryId.
struct SeqSourceLinkAccessor {
  const std::vector<Acts::SourceLink>* slinks = nullptr;
  std::pair<std::vector<Acts::SourceLink>::const_iterator,
            std::vector<Acts::SourceLink>::const_iterator>
  operator()(const Acts::Surface& surface) const {
    const auto geoId = surface.geometryId();
    auto lo = std::lower_bound(
        slinks->begin(), slinks->end(), geoId,
        [](const Acts::SourceLink& sl, const Acts::GeometryIdentifier& id) {
          return sl.get<SeqSourceLink>().geometryId() < id;
        });
    auto hi = std::upper_bound(
        lo, slinks->end(), geoId,
        [](const Acts::GeometryIdentifier& id, const Acts::SourceLink& sl) {
          return id < sl.get<SeqSourceLink>().geometryId();
        });
    return {lo, hi};
  }
};

// Resolves a source link back to its surface; required by KalmanFitterExtensions.
struct SeqSurfaceAccessor {
  const std::vector<SeqMeasurement>* meas = nullptr;
  const Acts::Surface* operator()(const Acts::SourceLink& sl) const {
    return (*meas)[sl.get<SeqSourceLink>().index].surface;
  }
};

// Wraps DirectNavigator and injects the surface list at makeState() time, so
// the CKF's setPlainOptions() (which only copies the NavigatorPlainOptions base
// fields) cannot erase it. Here the list is ONE detector's surfaces — that is
// what makes the per-detector search independent.
struct SeqFixedNavigator {
  std::vector<const Acts::Surface*> surfaces;

  struct Options : public Acts::NavigatorPlainOptions {
    explicit Options(const Acts::GeometryContext& gctx)
        : Acts::NavigatorPlainOptions(gctx) {}
    void setPlainOptions(const Acts::NavigatorPlainOptions& opts) {
      static_cast<Acts::NavigatorPlainOptions&>(*this) = opts;
    }
  };

  using State = Acts::DirectNavigator::State;

  State makeState(const Options& opts) const {
    Acts::DirectNavigator::Options dirOpts(opts.geoContext);
    static_cast<Acts::NavigatorPlainOptions&>(dirOpts) =
        static_cast<const Acts::NavigatorPlainOptions&>(opts);
    dirOpts.surfaces = surfaces;
    Acts::DirectNavigator inner;
    return inner.makeState(dirOpts);
  }

  Acts::Result<void> initialize(State& state, const Acts::Vector3& pos,
                                const Acts::Vector3& dir,
                                Acts::Direction propDir) const {
    Acts::DirectNavigator inner;
    return inner.initialize(state, pos, dir, propDir);
  }
  // `dir` is the direction of propagation, so the particle's own direction
  // along the beam is dir.x() signed by the propagation direction.
  static bool turnedBack(const State& state, const Acts::Vector3& dir) {
    const double sense = (state.direction == Acts::Direction::Forward()) ? 1.0 : -1.0;
    return sense * dir.x() < 0.0;
  }
  Acts::NavigationTarget nextTarget(State& state, const Acts::Vector3& pos,
                                    const Acts::Vector3& dir) const {
    // A particle that has turned back upstream (a CKF hypothesis ranging out
    // and curling in the magnetised iron) can reach none of the remaining
    // planes, all of which cross the beam: end the branch here as a normal
    // finish, keeping its measurements, rather than circling to the
    // step-count ceiling -- a failure that loses the whole CKF pass. See
    // SeqStepper for the KF side of the same thing.
    if (turnedBack(state, dir)) {
      state.navigationBreak = true;
      return Acts::NavigationTarget::None();
    }
    Acts::DirectNavigator inner;
    return inner.nextTarget(state, pos, dir);
  }
  bool checkTargetValid(const State& state, const Acts::Vector3& pos,
                        const Acts::Vector3& dir) const {
    if (turnedBack(state, dir)) return false;
    Acts::DirectNavigator inner;
    return inner.checkTargetValid(state, pos, dir);
  }
  void handleSurfaceReached(State& state, const Acts::Vector3& pos,
                            const Acts::Vector3& dir,
                            const Acts::Surface& sf) const {
    Acts::DirectNavigator inner;
    inner.handleSurfaceReached(state, pos, dir, sf);
  }
  const Acts::Surface* currentSurface(const State& s) const { return s.currentSurface; }
  const Acts::TrackingVolume* currentVolume(const State&) const { return nullptr; }
  const Acts::IVolumeMaterial* currentVolumeMaterial(const State&) const { return nullptr; }
  const Acts::Surface* startSurface(const State& s) const { return s.options.startSurface; }
  const Acts::Surface* targetSurface(const State& s) const { return s.options.targetSurface; }
  // The surface sequence IS this navigator's world: once it is exhausted the
  // CKF must finish, and "end of world" is the only aborter it has for that.
  // Acts::DirectNavigator answers false here and relies on the caller's path
  // limit instead. That was fine for beam-parallel tracks, which crossed the
  // last surface and then coasted 10 m to the loop-protection limit in ~100
  // steps of 100 mm. A track leaving the detector SIDEWAYS did not: it fell
  // off the field map into sub-mm stepping, hit the 100000-step ceiling, and
  // the whole CKF pass came back as PropagatorError::StepCountLimitReached --
  // with 130 clean measurements on it, thrown away as "no candidate". GENIE
  // event 9's SiTarget track (tx = 0.35, x from -55 to +66 mm) was lost to
  // exactly this, from every one of its twelve correct seeds, and the fit
  // then settled for a beam-parallel ghost through the Y strips.
  bool endOfWorldReached(State& s) const { return s.navigationBreak; }
  bool navigationBreak(const State& s) const { return s.navigationBreak; }
};

// EigenStepper that gives up on a track that has turned back upstream. Every
// surface this tracker navigates is a plane across the beam (ACTS x), crossed
// in beam order, so a particle moving against the beam can never reach the
// next one. That is what a muon ranging out does: the energy loss is applied
// on the surfaces, and once it is soft enough to curl inside the magnetised
// iron it circles there without losing more, until the step-count ceiling --
// 100000 steps and a PropagatorError either way. GENIE ref_a: ~9000 such
// propagations per 2000 events (KF refits, CKF branches, back-propagations).
// For a fit the outcome is the same failure, only without the 100000 steps.
// The CKF must NOT use it: there a failure loses the whole pass, every branch
// with it, so the CKF keeps the plain stepper and SeqFixedNavigator ends the
// curling branch normally instead.
struct SeqStepper : public Acts::EigenStepper<> {
  using Acts::EigenStepper<>::EigenStepper;
  Acts::Result<double> step(State& state, Acts::Direction propDir,
                            const Acts::IVolumeMaterial* material) const {
    auto res = Acts::EigenStepper<>::step(state, propDir, material);
    if (res.ok() && direction(state).x() < 0.0)
      return Acts::Result<double>::failure(
          Acts::make_error_code(Acts::PropagatorError::Failure));
    return res;
  }
};
using SeqCKFStepper    = Acts::EigenStepper<>;
using SeqCKFPropagator = Acts::Propagator<SeqCKFStepper, SeqFixedNavigator>;

using SeqTrackContainer = Acts::TrackContainer<
    Acts::VectorTrackContainer,
    Acts::VectorMultiTrajectory,
    std::shared_ptr>;

using SeqCKF = Acts::CombinatorialKalmanFilter<SeqCKFPropagator, SeqTrackContainer>;

// Refit fitter: the surface-sequence fit() overload needs a plain
// DirectNavigator, since the sequence is handed over per fit() call. Used both
// for the per-segment refit (that detector's surfaces) and for the combined
// refit of a spliced chain (all surfaces).
using SeqKFPropagator = Acts::Propagator<SeqStepper, Acts::DirectNavigator>;
using SeqKF           = Acts::KalmanFitter<SeqKFPropagator, Acts::VectorMultiTrajectory>;

// By inside the registered iron slabs, exactly zero everywhere else — so the
// same provider is correct for all three detectors and no special-casing is
// needed for the field-free SiTarget/SiPad region.
class SeqIronSlabBField : public Acts::MagneticFieldProvider {
public:
  struct Cache { explicit Cache(const Acts::MagneticFieldContext&) {} };
  struct Slab { double xlo, xhi, ylo, yhi, zlo, zhi, by; };

  explicit SeqIronSlabBField(std::vector<Slab> slabs) : m_slabs(std::move(slabs)) {}

  Acts::MagneticFieldProvider::Cache makeCache(
      const Acts::MagneticFieldContext& mctx) const override {
    return Acts::MagneticFieldProvider::Cache(std::in_place_type<Cache>, mctx);
  }

  Acts::Result<Acts::Vector3> getField(
      const Acts::Vector3& pos,
      Acts::MagneticFieldProvider::Cache&) const override {
    for (const auto& s : m_slabs) {
      if (pos.x() >= s.xlo && pos.x() <= s.xhi &&
          pos.y() >= s.ylo && pos.y() <= s.yhi &&
          pos.z() >= s.zlo && pos.z() <= s.zhi) {
        return Acts::Result<Acts::Vector3>::success(Acts::Vector3(0.0, s.by, 0.0));
      }
    }
    return Acts::Result<Acts::Vector3>::success(Acts::Vector3::Zero());
  }

private:
  std::vector<Slab> m_slabs;
};

// Measurement calibrator. Note what is NOT here: the per-detector weight
// division of ACTSProtoTracker's calibrator. Every measurement enters at its
// nominal variance, always — see the file header for why the weights are gone.
// THE SIGN OF loc0. Every flat surface ACTSGeoSvc builds carries the rot90Y
// transform, whose local axes expressed in ACTS global are
//     e0 = (0, 0, -1),  e1 = (0, 1, 0),  normal = (1, 0, 0)
// and ACTS global is (beam, DD4hep Y, DD4hep X). So on those surfaces
//     loc0 = -ddX,   loc1 = +ddY.
// A seed built with BoundTrackParameters::create() from a global position
// honours that (a point at ddX = -138 lands at loc0 = +138), and so does every
// localToGlobal() on a fitted state. The measurements did not: the converters
// hand over ddX in localCoord and this calibrator used to pass it straight
// through as loc0, i.e. with the wrong sign. Seed and measurements then sat in
// mirror-image frames, 2|ddX| apart.
//
// It went unnoticed for as long as the seeder could only find beam-parallel
// tracks near the axis, where 2|ddX| is a few mm and hides inside the 10 mm
// seed sigma. The rewritten seeder finds inclined tracks anywhere in +-300 mm,
// and there the mismatch is hundreds of mm: measured on GENIE event 1, a seed
// placed 1 mm from the muon's own hit was 274 mm from it in loc0, the selector
// took a pion hit 29 mm away instead, and no seed pointed along the muon ever
// produced a segment. That one sign is behind a large part of the MTC's
// fragmentation and impurity.
//
// Only loc0 flips; loc1 (= +ddY) was already right, which is why the SiTarget
// Y strips and the y of every 2D point never showed the problem.
struct SeqCalibrator {
  const std::vector<SeqMeasurement>* meas = nullptr;

  void operator()(const Acts::GeometryContext& /*gctx*/,
                  const Acts::CalibrationContext& /*cctx*/,
                  const Acts::SourceLink& sl,
                  Acts::VectorMultiTrajectory::TrackStateProxy ts) const {
    const auto& ssl = sl.get<SeqSourceLink>();
    const auto& m   = (*meas)[ssl.index];
    // TrackStateCreator leaves this to the calibrator (ACTS convention).
    // Without it the hit fingerprints — and therefore the frozen-hit refit,
    // the duplicate filter and the whole splice stage — come out empty.
    ts.setUncalibratedSourceLink(Acts::SourceLink{sl});

    if (m.is2D) {
      // SiPad (pixel) or MTC combined U+V surface: (loc0, loc1).
      constexpr std::array<Acts::BoundIndices, 2> indices = {
          Acts::eBoundLoc0, Acts::eBoundLoc1};
      ts.allocateCalibrated(2);
      ts.template calibrated<2>() = Acts::ActsVector<2>(-m.localCoord, m.localCoord2);
      ts.template calibratedCovariance<2>() =
          Acts::ActsSquareMatrix<2>{{m.variance, 0.0}, {0.0, m.variance2}};
      ts.setProjectorSubspaceIndices(indices);
      return;
    }
    if (m.detectorID == 2) {
      // MTC SciFi unpaired: 1D on the stereo-rotated U/V surface -> eBoundLoc0.
      // The converter delivers localCoord = cosα·s_raw = s_U (or s_V); the
      // tilted surface's loc0 is −s_U (resp. −s_V), same sign rule as the
      // flat surfaces (see the header comment).
      ts.allocateCalibrated(1);
      ts.template calibrated<1>() = Acts::ActsVector<1>(-m.localCoord);
      ts.template calibratedCovariance<1>() =
          Acts::ActsSquareMatrix<1>{{m.variance}};
      constexpr std::array<Acts::BoundIndices, 1> mtcIdx = {Acts::eBoundLoc0};
      ts.setProjectorSubspaceIndices(mtcIdx);
      return;
    }
    // SiTarget strip: plane=0 (StripX) -> eBoundLoc0, plane=1 (StripY) -> eBoundLoc1.
    // StripX measures ddX, which on this frame is -loc0; StripY measures ddY = +loc1.
    ts.allocateCalibrated(1);
    ts.template calibrated<1>() =
        Acts::ActsVector<1>(m.plane == 1 ? m.localCoord : -m.localCoord);
    ts.template calibratedCovariance<1>() = Acts::ActsSquareMatrix<1>{{m.variance}};
    if (m.plane == 1) {
      constexpr std::array<Acts::BoundIndices, 1> indices = {Acts::eBoundLoc1};
      ts.setProjectorSubspaceIndices(indices);
    } else {
      constexpr std::array<Acts::BoundIndices, 1> indices = {Acts::eBoundLoc0};
      ts.setProjectorSubspaceIndices(indices);
    }
  }
};

// One end of a segment: the fitted state at its most upstream or most
// downstream measurement, in ACTS global coordinates (x = beam).
struct SeqEndState {
  Acts::Vector3 pos{Acts::Vector3::Zero()};
  Acts::Vector3 dir{Acts::Vector3::UnitX()};
  double        qOverP = 0.0;
  const Acts::Surface* surface = nullptr;   // the measurement surface it sits on
};

// A track found inside ONE detector.
struct SeqSegment {
  int                   det       = -1;
  int                   iteration = 0;
  Acts::TrackIndexType  idx       = 0;    // into the event's track container
  std::set<std::size_t> fp;               // global measurement indices
  double                chi2      = 0.0;
  int                   ndf       = 1;
  SeqEndState           front;            // most upstream fitted state
  SeqEndState           back;             // most downstream fitted state
  double                seedX     = 0.0;  // DD4hep transverse X of its seed
  double                seedY     = 0.0;
  bool                  spliced   = false;  // absorbed into a global track
  bool                  extension = false;  // built by PHASE 2.7 from a
                                            // neighbour's track, never a
                                            // standalone find; dropped if it
                                            // ends up unspliced
};

// A candidate splice between an upstream and a downstream segment.
struct SeqLink {
  std::size_t up = 0, dn = 0;   // indices into the segment vector
  double dist  = 0.0;           // transverse mismatch at the boundary [mm]
  double angle = 0.0;           // 3D angle between the two directions [rad]
  double score = 0.0;           // dist^2 + w * angle^2 — lower is better
};

constexpr int kHelixParams = 5;  // loc0, loc1, phi, theta, q/p

}  // namespace

// ---------------------------------------------------------------------------
// ACTSSequentialTracker
// ---------------------------------------------------------------------------

class ACTSSequentialTracker : public Gaudi::Algorithm {
public:
  ACTSSequentialTracker(const std::string& name, ISvcLocator* svcLoc)
      : Gaudi::Algorithm(name, svcLoc) {}

  StatusCode initialize() override;
  StatusCode execute(const EventContext&) const override;
  StatusCode finalize() override;

private:
  // ---- Inputs -------------------------------------------------------------
  Gaudi::Property<std::string> m_inputSiTarget{
      this, "InputSiTarget", "SiTargetMeasurements",
      "SiTarget TrackerHit3DCollection from SiTargetMeasConverter"};
  Gaudi::Property<std::string> m_inputSiPad{
      this, "InputSiPad", "SiPadMeasurements",
      "SiPad TrackerHit3DCollection from SiPadMeasConverter"};
  Gaudi::Property<std::string> m_inputMTC{
      this, "InputMTC", "MTCSciFiMeasurements",
      "MTC SciFi TrackerHit3DCollection from MTCSciFiMeasConverter"};

  // ---- Outputs ------------------------------------------------------------
  Gaudi::Property<std::string> m_outSiTarget{
      this, "OutputSiTargetTracks", "SiTargetTracks",
      "Local SiTarget segments — those NOT absorbed into a global track"};
  Gaudi::Property<std::string> m_outSiPad{
      this, "OutputSiPadTracks", "SiPadTracks",
      "Local SiPad segments — those NOT absorbed into a global track"};
  Gaudi::Property<std::string> m_outMTC{
      this, "OutputMTCTracks", "MTCTracks",
      "Local MTC segments — those NOT absorbed into a global track"};
  Gaudi::Property<std::string> m_outGlobal{
      this, "OutputGlobalTracks", "GlobalTracks",
      "Spliced tracks (2 or 3 segments) after the combined Kalman refit, "
      "plus -- when PromoteUnspliced=true -- single-detector segments that "
      "had no candidate to splice against. Track::type is a composition "
      "bitmask: 1=SiTarget, 2=SiPad, 4=MTC, so 3=SiT+SiP, 6=SiP+MTC, "
      "7=full chain (a promoted segment keeps its own single bit)."};

  // ---- cellID decoding ----------------------------------------------------
  Gaudi::Property<std::string> m_siTargetBitFieldStr{
      this, "SiTargetBitField",
      "system:8,layer:8,slice:4,plane:1,column:2,row:2,strip:14",
      "BitField string for SiTarget cellID decoding. The layer and plane are "
      "decoded from the cellID and fed to ISNDGeoSvc::surfaceByAddress, which "
      "is exact — unlike a nearest-z scan, which needs a correct surface "
      "partition to even be well posed."};
  Gaudi::Property<std::string> m_mtcBitFieldStr{
      this, "MTCBitField",
      "system:8,station:2,layer:8,slice:4,plane:2,strip:14,x:9,y:9",
      "BitField string for MTC cellID decoding"};
  Gaudi::Property<double> m_mtcStereoAngle{
      this, "MTCStereoAngle", 5.0, "MTC SciFi stereo angle [degrees]"};

  // ---- Magnetic field -----------------------------------------------------
  Gaudi::Property<double> m_bFieldX{this, "BFieldX", 0.0, "BField X [T]"};
  Gaudi::Property<double> m_bFieldY{this, "BFieldY", 0.0, "BField Y [T]"};
  Gaudi::Property<double> m_bFieldZ{this, "BFieldZ", 0.0, "BField Z [T]"};
  Gaudi::Property<std::vector<double>> m_ironFieldRanges{
      this, "IronFieldRanges", {},
      "Per-slab field: [xlo,xhi, ylo,yhi, zlo,zhi, by] x N slabs in ACTS coords [mm, T]"};

  // ---- Propagation --------------------------------------------------------
  Gaudi::Property<double> m_seedMomentum{
      this, "SeedMomentum", 10.0, "Seed momentum magnitude [GeV]"};

  // The seed covariance is much more important here than in a global fit, and
  // for a reason worth stating. The Hough seeder votes in a purely transverse
  // (x, y) histogram, i.e. it already assumes a beam-parallel track, and it
  // seeds from a crossing found in THIS detector — so the seed position is
  // good. Left as loose as a global fit's seed (sigma_loc = 10 mm, sigma_angle
  // = 1 rad), the prior is so uninformative that over the SiTarget's ~2 m the
  // CKF can wander from one track onto another: with two tracks 114 mm apart it
  // picks track A's StripX and track B's StripY and fits the hybrid. The
  // SiTarget cannot resolve that pairing on its own — 1D strips, one
  // measurement per surface — so the prior has to do it.
  Gaudi::Property<double> m_seedVarLoc{
      this, "SeedVarLoc", 100.0,
      "Seed variance on loc0/loc1 [mm^2]. 100 = 10 mm, about two Hough bins; "
      "measured to work better than a tighter 25 on two-track events."};
  Gaudi::Property<double> m_seedVarAngle{
      this, "SeedVarAngle", 0.01,
      "Seed variance on phi/theta [rad^2]. 0.01 = 0.1 rad, which is wide "
      "compared to the tracks the transverse Hough can seed at all, and narrow "
      "enough that a fit cannot cross to a neighbouring track."};
  Gaudi::Property<double> m_seedVarQOverP{
      this, "SeedVarQOverP", 0.04, "Seed variance on q/p [(GeV^-1)^2]"};
  // ACTS logger level for the CKF/KF, as Acts::Logging::Level (0=VERBOSE ..
  // 4=WARNING). Diagnostic only: VERBOSE prints every surface the filter
  // visits, which is what settles "why did the CKF drop this seed".
  Gaudi::Property<int> m_actsLogLevel{
      this, "ActsLogLevel", static_cast<int>(Acts::Logging::WARNING),
      "Acts::Logging::Level for the CKF and KF loggers (0=VERBOSE, 4=WARNING)."};
  Gaudi::Property<int> m_maxPropSteps{
      this, "MaxPropSteps", 100000, "Maximum propagation steps per fit"};
  Gaudi::Property<double> m_maxStepSize{
      this, "MaxStepSize", 100.0, "Maximum single step size [mm]"};

  // ---- Seeding (Hough, per detector) --------------------------------------
  Gaudi::Property<int> m_maxSeeds{
      this, "MaxSeeds", 5, "Maximum number of Hough seeds per detector per iteration"};
  Gaudi::Property<double> m_houghBinSize{
      this, "HoughBinSize", 5.0, "Hough histogram bin size [mm]"};
  Gaudi::Property<double> m_houghHalfSize{
      this, "HoughHalfSize", 200.0, "Hough histogram transverse half-size [mm]"};
  Gaudi::Property<int> m_houghMinVotes{
      this, "HoughMinVotes", 3, "Minimum votes for a Hough peak to seed"};
  Gaudi::Property<double> m_seedCompatRadius{
      this, "SeedCompatRadius", 10.0,
      "UNUSED since the tracklet seeder replaced the transverse-position "
      "accumulator; superseded by SeedResidWindow. Kept declared so the "
      "existing steering files that set it still load."};
  Gaudi::Property<double> m_stripPitch{
      this, "SeedStripPitch", 0.0755,
      "UNUSED since the tracklet seeder replaced the transverse-position "
      "accumulator: the seed position now comes from a least-squares line fit "
      "to the supporting hits, not from a strip-frequency centroid. Kept "
      "declared so the existing steering files that set it still load."};

  // ---- Tracklet seeding ---------------------------------------------------
  // The lever arm is the one real tuning knob here, and it is bounded from
  // BOTH sides: too short and there is no direction resolution, too long and
  // multiple scattering in the MTC iron breaks the straight-line model. See
  // the measured residual table above findSeeds().
  Gaudi::Property<int> m_seedWindowLayers{
      this, "SeedWindowLayers", 6,
      "Layers spanned by one seeding window. 6 is ~400 mm in the MTC, where a "
      "1 GeV+ muon's straight-line residual is 2.8 mm (median) — a few SciFi "
      "channels. Raise it for a detector with less material."};
  Gaudi::Property<int> m_seedWindowStride{
      this, "SeedWindowStride", 3,
      "Layers between consecutive window starts. Below SeedWindowLayers the "
      "windows overlap, so a track crossing a window boundary is still found "
      "whole by the neighbouring window; duplicates are merged."};
  Gaudi::Property<int> m_seedMinLayers{
      this, "SeedMinLayers", 3,
      "Distinct layers a tracklet must span. 2 points always define a line, so "
      "3 is the smallest value that confirms rather than just fits."};
  Gaudi::Property<double> m_seedSlopeMax{
      this, "SeedSlopeMax", 1.5,
      "Half-range of the slope axis [dc/dz]. 1.5 is ~56 deg, comfortably "
      "beyond the GENIE final-state angular distribution (median 243 mrad for "
      "the most energetic charged particle of an event)."};
  Gaudi::Property<double> m_seedSlopeBin{
      this, "SeedSlopeBin", 0.01,
      "Slope bin [dc/dz]. Coupled to HoughBinSize: over a half-window of L the "
      "binning smears the intercept by SeedSlopeBin*L, which must stay below "
      "HoughBinSize or the peak spreads across bins and never reaches "
      "HoughMinVotes. Default: 0.01*200 mm = 2 mm < 5 mm."};
  // The four knobs above are all in units that only mean something RELATIVE TO
  // A DETECTOR'S LAYER PITCH, and the three detectors differ by almost an order
  // of magnitude: SiTarget 11 mm, SiPad 16.8 mm, MTC 80 mm. A single scalar
  // window of 4 layers is 240 mm in the MTC but 33 mm in the SiTarget, where it
  // cannot determine a slope at all. Same pattern as Chi2CutOffPerDet: empty
  // means "use the scalar", so a steering that sets neither is unchanged; a
  // non-empty vector must have 3 entries [SiTarget, SiPad, MTC].
  Gaudi::Property<std::vector<int>> m_seedWindowLayersPerDet{
      this, "SeedWindowLayersPerDet", {},
      "Per-detector override of SeedWindowLayers [SiTarget, SiPad, MTC]. Pick "
      "them so the window spans a comparable LENGTH in each detector, not a "
      "comparable number of layers."};
  Gaudi::Property<std::vector<int>> m_seedWindowStridePerDet{
      this, "SeedWindowStridePerDet", {},
      "Per-detector override of SeedWindowStride [SiTarget, SiPad, MTC]."};
  Gaudi::Property<std::vector<double>> m_seedResidWindowPerDet{
      this, "SeedResidWindowPerDet", {},
      "Per-detector override of SeedResidWindow [SiTarget, SiPad, MTC]. The "
      "MTC value is measured; a detector with 0.0755 mm strips has no business "
      "using the MTC's 8 mm."};
  Gaudi::Property<std::vector<double>> m_houghBinSizePerDet{
      this, "HoughBinSizePerDet", {},
      "Per-detector override of HoughBinSize [SiTarget, SiPad, MTC]."};
  Gaudi::Property<std::vector<double>> m_seedSlopeBinPerDet{
      this, "SeedSlopeBinPerDet", {},
      "Per-detector override of SeedSlopeBin [SiTarget, SiPad, MTC]. Keep the "
      "coupling: SeedSlopeBin * (window length / 2) < HoughBinSize."};

  Gaudi::Property<double> m_seedResidWindow{
      this, "SeedResidWindow", 5.0,
      "Residual [mm] within which a hit supports a tracklet. Sized from the "
      "measured straight-line residuals, not from the sensor pitch: at 6 MTC "
      "layers those are 2.8 mm median / 9.5 mm p90."};

  // ---- Shower cleaning (carried over unchanged) ---------------------------
  Gaudi::Property<double> m_houghMaxMultiplicity{
      this, "HoughMaxMultiplicity", 1e9,
      "Maximum crossing multiplicity per station for a Hough peak to be a "
      "track candidate. Peaks above this are classified as showers and "
      "skipped. 1e9 disables."};
  Gaudi::Property<double> m_isolationWindow{
      this, "IsolationWindow", 0.0,
      "2D distance [mm] for the seed-level crossing isolation filter. A "
      "crossing is kept only if fewer than IsolationMaxNeighbors other "
      "crossings of the same station lie within it. 0.0 disables."};
  Gaudi::Property<int> m_isolationMaxNeighbors{
      this, "IsolationMaxNeighbors", 2,
      "Neighbour budget for the isolation filter. Muon: 0. Shower: hundreds."};
  Gaudi::Property<std::vector<double>> m_hitPurgeWindow{
      this, "HitPurgeWindow", {0.0, 0.0, 0.0},
      "Distance [mm] per detector [SiTarget, SiPad, MTC] for the density-based "
      "shower-hit purge of the measurement pool, applied per surface before "
      "seeding and fitting. 0.0 disables that detector."};
  Gaudi::Property<std::vector<int>> m_hitPurgeMaxNeighbors{
      this, "HitPurgeMaxNeighbors", {8, 4, 0},
      "Same-surface neighbour budget within HitPurgeWindow, per detector. "
      "MIP + delta rays: a few. Shower core: tens."};
  Gaudi::Property<bool> m_hitPurgeMaskBorder{
      this, "HitPurgeMaskBorder", false,
      "Also drop every measurement within HitPurgeWindow of a purged one (the "
      "DBSCAN 'border' of the dense core), so a shower blob is removed whole "
      "and only measurements isolated in their own layer survive. Off: only "
      "the over-populated cores go, and the rim of a shower stays in the pool."};

  // ---- Per-detector segment finding ---------------------------------------
  Gaudi::Property<double> m_chi2CutOff{
      this, "Chi2CutOff", 70.0,
      "CKF MeasurementSelector: maximum local chi2 to attach a measurement to "
      "a surface, in the FIRST (tight) iteration."};
  Gaudi::Property<int> m_numMeasCutOff{
      this, "NumMeasCutOff", 1,
      "CKF MeasurementSelector: maximum measurements accepted per surface."};
  Gaudi::Property<double> m_looseChi2Scale{
      this, "LooseChi2Scale", 2.0,
      "Multiplier applied to Chi2CutOff in the SECOND iteration. The second "
      "pass runs on the hits the first one did not take, so it may be more "
      "permissive without competing with the tracks already found."};
  Gaudi::Property<double> m_segMaxChi2Tight{
      this, "SegMaxChi2Tight", 10.0,
      "Maximum chi2/ndf for a segment found in the first iteration."};
  Gaudi::Property<double> m_segMaxChi2Loose{
      this, "SegMaxChi2Loose", 20.0,
      "Maximum chi2/ndf for a segment found in the second iteration."};
  // Per-detector overrides for the four fit gates above. Empty (the default)
  // means "use the scalar", so every existing steering keeps its behaviour
  // byte-for-byte; a non-empty vector must have 3 entries [SiTarget, SiPad, MTC].
  //
  // These exist because the gates are needed at very different strengths per
  // detector. Measured on 500 GENIE events: of the segment candidates the cuts
  // reject, 4048 are MTC killed by chi2/ndf against SegMaxChi2Tight=10, versus
  // 740 for SiTarget and 384 for SiPad. Those MTC candidates are not wild —
  // their chi2/ndf runs p10=14.5, median=32.6, p90=87.3 — so the single scalar
  // is set by what SiTarget/SiPad need and silently throttles the MTC, which
  // supplies ~77% of all segments in GENIE.
  Gaudi::Property<std::vector<double>> m_chi2CutOffPerDet{
      this, "Chi2CutOffPerDet", {},
      "Per-detector override of Chi2CutOff [SiTarget, SiPad, MTC]. Empty uses "
      "the scalar."};
  Gaudi::Property<std::vector<int>> m_numMeasCutOffPerDet{
      this, "NumMeasCutOffPerDet", {},
      "Per-detector override of NumMeasCutOff [SiTarget, SiPad, MTC]. Empty "
      "uses the scalar."};
  Gaudi::Property<std::vector<double>> m_segMaxChi2TightPerDet{
      this, "SegMaxChi2TightPerDet", {},
      "Per-detector override of SegMaxChi2Tight [SiTarget, SiPad, MTC]. Empty "
      "uses the scalar."};
  Gaudi::Property<std::vector<double>> m_segMaxChi2LoosePerDet{
      this, "SegMaxChi2LoosePerDet", {},
      "Per-detector override of SegMaxChi2Loose [SiTarget, SiPad, MTC]. Empty "
      "uses the scalar."};

  Gaudi::Property<std::vector<int>> m_minMeasPerSegment{
      this, "MinMeasPerSegment", {4, 3, 4},
      "Minimum measurements for a segment, per detector [SiTarget, SiPad, MTC]. "
      "SiPad hits are 2D, so 3 of them already carry 6 degrees of freedom."};
  Gaudi::Property<int> m_minMeasPerProjection{
      this, "MinMeasPerProjection", 2,
      "For the 1D-strip detector (SiTarget): a candidate must hold at least "
      "this many measurements on StripX planes AND on StripY planes. A "
      "segment measured in one projection only is a line with one free "
      "coordinate -- the fit puts it anywhere (GENIE event 1678: 34 Y strips, "
      "no X strip, fitted x wandering from -66 to +748 mm, drawn as a zigzag "
      "outside the target). 0 disables."};
  Gaudi::Property<double> m_backfillMaxChi2Growth{
      this, "BackfillMaxChi2Growth", 1.5,
      "The backward fill (hits upstream of the seed, see the PHASE 2 code) is "
      "kept only if the refit chi2/ndf of the union stays below this factor "
      "times the segment's own, or below the tight gate."};
  Gaudi::Property<double> m_stateBoundsTolerance{
      this, "StateBoundsTolerance", 5.0,
      "A candidate is rejected when any of its fitted measurement states lies "
      "outside its surface's bounds by more than this [mm]. On a 1D stereo "
      "surface the fit is free along the fibre, and a shower ghost of a few "
      "crossings plus one unpaired fibre can be 'fitted' with y = 411 mm "
      "in a 300 mm plane (GENIE event 228) -- drawn outside the detector. "
      "Negative disables."};
  Gaudi::Property<std::vector<double>> m_minMeasFracPerSegment{
      this, "MinMeasFracPerSegment", {0.01, 0.01, 0.01},
      "Minimum fraction of layers a segment must hold a measurement on, per "
      "detector [SiTarget, SiPad, MTC], counted between its OWN first and last "
      "hit layer: completeness = layersHit / (lastLayer - firstLayer + 1). "
      "Unlike MinMeasPerSegment this is a completeness measure, so it does NOT "
      "penalise a track that stops inside the detector (common in MTC for "
      "hadronic showers) — it penalises gaps, and hybrid segments stitched "
      "from two different particles' hits. A segment must pass BOTH cuts. "
      "0 does not mean 'no cut': it means DO NOT TRACK this detector at all "
      "(a 0% requirement is meaningless, which frees the value as a bypass "
      "switch); the detectors it disables are listed at initialize(). The 0.01 "
      "default is below 1/nLayers for every detector, i.e. deliberately unable "
      "to reject anything — the real per-pipeline values are meant to be set "
      "from the measured completeness distribution, which is logged for every "
      "candidate at DEBUG."};
  // MinMeasPerSegment is a FLAT floor, and a flat floor is not neutral with
  // respect to where a track starts. A segment entering at MTC layer 39 of 42
  // can hold at most 4 layers of measurements, so a floor of 3 eats most of
  // what is achievable; one entering at layer 0 has 42 layers ahead and the
  // same floor is irrelevant. GENIE vertices are spread over the full
  // instrumented depth, so this asymmetry is not a corner case here.
  //
  // With this on, the floor is capped by the layers still AVAILABLE downstream
  // of where the thing being judged actually starts -- the event's entry layer
  // for the detector bypass, the segment's own first layer for the segment
  // acceptance. It can only ever LOWER the floor, never raise it, so a track
  // that crosses the whole detector is judged exactly as before.
  //
  // Default false: the five other pipelines wiring this tracker keep their
  // behaviour byte-for-byte until they opt in.
  Gaudi::Property<bool> m_scaleMinMeasByDepth{
      this, "ScaleMinMeasByDepth", false,
      "Cap MinMeasPerSegment by the layers available downstream of the entry "
      "point, so a track that starts near the end of a detector is not judged "
      "against a floor it could never reach. Never raises the floor."};

  Gaudi::Property<bool> m_dumpSegmentCellIDs{
      this, "DumpSegmentCellIDs", false,
      "Log the cellID of every measurement of each accepted segment, so a "
      "segment can be joined offline against MC truth (the *HitsWindowed "
      "collections and their parallel *ContribParticleIDs frame parameter) to "
      "count how many distinct MC particles it is built from. That is the "
      "measurement that says whether a low-completeness segment is a genuine "
      "track with gaps or a hybrid of several particles — which the "
      "completeness value alone cannot distinguish. Diagnostic only: it "
      "changes no reconstruction, and it is verbose, so default false."};
  Gaudi::Property<int> m_entryPointMinHits{
      this, "EntryPointMinHits", 1,
      "Measurements a layer needs before it can be taken as this event's entry "
      "point into a detector. Above 1 it stops a single stray upstream hit "
      "from dragging the entry point back to the front of the detector, which "
      "would undo the navigator trim."};
  Gaudi::Property<int> m_dupSharedCellIDs{
      this, "DuplicateSharedCellIDs", 0,
      "Two segments of one detector are duplicates when they share at least "
      "this many CELL IDs -- physical hits, not measurement indices. 0 "
      "disables. The distinction is the whole point: the per-seed hit masking "
      "already makes the segments of one iteration DISJOINT in measurement "
      "index, so a threshold on those can never fire. But with "
      "MTCSciFiMeasConverter's AllPairs one physical U strip produces one "
      "measurement per V partner, so two disjoint measurement sets routinely "
      "rest on the same physical hits. Measured on GENIE events 0-5: 148 "
      "segment pairs share 1 cellID, 18 share 2, 4 share 3, and zero share a "
      "measurement index."};
  Gaudi::Property<std::vector<double>> m_dupProxDistPerDet{
      this, "DuplicateProxDistPerDet", {0.3, 6.0, 10.0},
      "PHASE 2.4, per detector [mm]: two segments of one detector are "
      "duplicates when, on at least DuplicateProxSurfaces surfaces, each holds "
      "a measurement within this distance of the other's. Catches what the "
      "cellID test cannot: the SAME particle rebuilt from its OTHER fibres. A "
      "muon crossing a SciFi plane at an angle lights two adjacent fibres, "
      "and AllPairs turns each into its own family of crossings; the first "
      "segment masks one family, the loose iteration rebuilds the track from "
      "the second (GENIE event 66: one muon, three MTC segments, two of them "
      "sharing zero cellIDs with the first). Unlike the per-iteration filter "
      "this runs ACROSS iterations, before the merge. For the MTC a pair also "
      "counts when it sits on the same or an adjacent fibre in EITHER view "
      "(|ds_U| or |ds_V| < 1.5 mm), whatever the transverse distance; the "
      "10 mm transverse window is below the plane's own y resolution "
      "(1 mm / 2 tan 5 deg = 5.7 mm per fibre). Empty disables."};
  Gaudi::Property<int> m_dupProxSurfaces{
      this, "DuplicateProxSurfaces", 3,
      "Minimum number of coincident surfaces for DuplicateProxDistPerDet."};
  Gaudi::Property<double> m_dupOverlapFraction{
      this, "DuplicateOverlapFraction", 0.7,
      "Two segments of one detector are duplicates when they share more than "
      "this fraction of the smaller one's hits; the worse chi2/ndf is dropped."};

  // ---- Intra-detector merging ---------------------------------------------
  // The per-seed hit masking makes the segments of one iteration disjoint in
  // hits, which is right, but it also means a particle whose track the CKF
  // drops halfway is rebuilt by the NEXT seed from the hits that are left --
  // as a second, non-overlapping segment of the same particle. No duplicate
  // filter can see that: there is nothing shared to compare. Measured on GENIE
  // event 3, MTC: 34 segments belonging to just 6 MC particles, one of them
  // holding 14 segments of 3-7 measurements each.
  //
  // This is the same operation PHASE 3 performs between detectors, applied
  // WITHIN one: propose by a geometric window at the junction, let a combined
  // refit decide. Default off so the five other pipelines are unchanged.
  Gaudi::Property<bool> m_mergeSegments{
      this, "MergeSegments", false,
      "Merge segments of the same detector that are contiguous in beam z and "
      "compatible at their junction. Off by default."};
  Gaudi::Property<double> m_mergeMaxGap{
      this, "MergeMaxGap", 500.0,
      "Maximum beam-direction gap [mm] between the end of the upstream segment "
      "and the start of the downstream one for a merge to be proposed."};
  // Fragments of one particle OVERLAP in z; they are not consecutive pieces.
  // Measured on 1000 GENIE events with the contiguity-only rule: 15012 pairs
  // rejected on the gap against 198 reaching the geometric test -- the rule
  // could only ever see 1% of the problem. The per-seed hit masking is what
  // produces this: the second seed rebuilds the particle from the hits the
  // first one left, which are interleaved along the same z range, not
  // downstream of it.
  Gaudi::Property<double> m_mergeMaxOverlap{
      this, "MergeMaxOverlap", 0.0,
      "How far [mm] the downstream segment may START UPSTREAM of the other's "
      "end and still be proposed for merging. 0 keeps the strict "
      "end-to-end rule; a value comparable to a detector's depth lets two "
      "segments covering the same z range be tested against each other. The "
      "combined refit still decides."};
  Gaudi::Property<double> m_mergeMaxDist{
      this, "MergeMaxDist", 30.0,
      "Transverse miss distance [mm] at the junction, straight-line "
      "extrapolated. Looser than the inter-detector SpliceMaxDist because the "
      "extrapolation crosses MTC iron."};
  Gaudi::Property<double> m_mergeMaxAngle{
      this, "MergeMaxAngle", 0.3,
      "Maximum angle [rad] between the two segments' directions at the "
      "junction. Generous: a 3 GeV muon changes slope by dtx~0.24 over ten MTC "
      "layers, so a tight cut would forbid merging exactly the tracks that "
      "fragment."};
  Gaudi::Property<double> m_mergeMaxChi2PerNdf{
      this, "MergeMaxChi2PerNdf", 50.0,
      "Combined-refit acceptance for a merge. This, not the geometric window, "
      "is what decides whether two fragments are one particle."};
  Gaudi::Property<int> m_mergeMaxPasses{
      this, "MergeMaxPasses", 4,
      "How many times the merging sweep is repeated, so a track broken into "
      "three or more pieces can be rebuilt one junction at a time."};

  // ---- Splicing -----------------------------------------------------------
  Gaudi::Property<double> m_spliceMaxDist{
      this, "SpliceMaxDist", 15.0,
      "Maximum transverse distance [mm] at the inter-detector boundary between "
      "the straight-line extrapolations of an upstream segment's downstream end "
      "and a downstream segment's upstream end."};
  Gaudi::Property<double> m_spliceMaxAngle{
      this, "SpliceMaxAngle", 0.1,
      "Maximum 3D angle [rad] between those two segment directions."};
  Gaudi::Property<double> m_spliceAngleWeight{
      this, "SpliceAngleWeight", 100.0,
      "Weight [mm^2/rad^2] of the angular term in the splice score "
      "(score = dist^2 + w * angle^2); lower score = better match."};
  Gaudi::Property<double> m_globalMaxChi2PerNdf{
      this, "GlobalMaxChi2PerNdf", 10.0,
      "Maximum chi2/ndf of the combined Kalman refit for a chain to be "
      "accepted as a global track. This, not the geometric window, is what "
      "actually decides whether a splice is real."};

  // An unspliced segment normally stays in its own detector's local
  // collection. That is right when a splice was attempted and failed (a real
  // candidate existed in the neighbouring detector but missed the
  // dist/angle window or the combined refit) -- silently promoting THAT case
  // would hide genuine mismatches. It is wrong when the neighbouring
  // detector found no segments at all this event: there was nothing to even
  // attempt a splice against, so the segment is not "unmatched", it is the
  // whole track (e.g. a shower vertex that starts inside MTC, downstream of
  // SiTarget/SiPad's z-range -- expected to be common for GENIE interactions
  // spread across the full detector depth, unlike the single-vertex PG
  // samples this tracker was first tuned on).
  Gaudi::Property<bool> m_promoteUnspliced{
      this, "PromoteUnspliced", false,
      "When true, an unspliced segment is written to OutputGlobalTracks "
      "(Track::type = its own single-detector bit) instead of its local "
      "collection, IF EVERY detector it could have spliced through (its "
      "neighbour(s) in the SiTarget<->SiPad<->MTC chain) found zero "
      "segments this event -- i.e. there was no candidate to even attempt "
      "a splice against. A segment whose neighbour had candidates that "
      "simply failed the splice window or the combined refit is never "
      "promoted by this flag; it stays local, unchanged from today's "
      "behaviour. Default false: preserves the existing 5 pipelines "
      "wiring this tracker until they opt in."};

  // ---- Track extension into a neighbour (PHASE 2.7) -----------------------
  // A good segment whose neighbour detector holds nothing to splice with is
  // followed INTO that neighbour: its fitted end state, with the fit's own
  // (tight) covariance instead of a Hough seed's loose one, drives the
  // neighbour's CKF, and whatever it picks up becomes a small segment there,
  // which PHASE 3 then splices and refits like any other. This is what
  // recovers a muon that clips only two or three layers of the next detector
  // -- below that detector's MinMeasPerSegment, so never a standalone find,
  // but unambiguous when the track is already known.
  Gaudi::Property<bool> m_extendSegments{
      this, "ExtendSegments", false,
      "Enable PHASE 2.7: extend unmatched segments into the neighbouring "
      "detector(s) and let PHASE 3 splice the result."};
  Gaudi::Property<int> m_extendMinSourceMeas{
      this, "ExtendMinSourceMeas", 6,
      "A segment must hold at least this many measurements to be extended. "
      "Short segments carry too little direction to point into a neighbour."};
  Gaudi::Property<double> m_extendMaxSourceChi2PerNdf{
      this, "ExtendMaxSourceChi2PerNdf", 5.0,
      "... and fit at most this chi2/ndf."};
  Gaudi::Property<int> m_extendMinMeas{
      this, "ExtendMinMeas", 2,
      "Minimum measurements the neighbour's CKF must collect for the "
      "extension to be kept. Below the detector's MinMeasPerSegment on "
      "purpose: the source track is the evidence, not the hit count."};
  Gaudi::Property<double> m_extendChi2CutOff{
      this, "ExtendChi2CutOff", 30.0,
      "CKF per-measurement chi2 cut for the extension pass. Tighter than "
      "Chi2CutOff: the start parameters are a fitted track, not a seed."};
  Gaudi::Property<double> m_extendVarLoc{
      this, "ExtendVarLoc", 25.0,
      "Position variance [mm^2] given to the extension's start parameters "
      "on the neighbour's first surface. The straight-line hop across the "
      "boundary and the material there justify a few mm, not the fit's own "
      "sub-mm."};
  Gaudi::Property<double> m_extendVarAngle{
      this, "ExtendVarAngle", 4e-4,
      "Direction variance [rad^2] of the start parameters (20 mrad): the "
      "segment's own direction plus scattering at the boundary."};
  Gaudi::Property<bool> m_extendBackward{
      this, "ExtendBackward", true,
      "Also extend UPSTREAM (MTC -> SiPad, SiPad -> SiTarget), propagating "
      "backward from the segment's front state."};

  // ---- Hough seeding ------------------------------------------------------
  struct SeedCandidate {
    double x;        // DD4hep transverse x where the tracklet starts [mm]
    double y;        // DD4hep transverse y where the tracklet starts [mm]
    double z_start;  // beam coordinate the seed is defined at [mm]
    double tx;       // dx/dz — the whole point of the rewrite: seeds now
    double ty;       // dy/dz   carry a direction instead of assuming the beam
    int    nVotes;
    double multiplicity;
  };

  Gaudi::Property<double> m_ghostResolveWindow{
      this, "GhostResolveWindow", 0.0,
      "Transverse distance [mm] within which a SiTarget StripX x StripY "
      "crossing is 'confirmed' by an unambiguous SiPad 2D point. The "
      "strip-swapped ghosts of two confirmed crossings are then dropped from "
      "SiTarget seeding. With N tracks the SiTarget alone produces N^2 "
      "crossings of which N are real, and a ghost seed can build a hybrid "
      "segment out of strips belonging to two different tracks — which then "
      "extrapolates onto neither. Crossings that no SiPad point confirms are "
      "never dropped, so a track stopping inside the SiTarget keeps its "
      "crossing. This is a SEEDING aid only: it changes no variance and no "
      "fit. 0.0 disables."};

  // ---- Projective strip tracking (SiTarget) --------------------------------
  // See projectiveCandidates(). Replaces the X x Y seeding + CKF in the 1D
  // X/Y strip detector by per-projection track following and a pairing of
  // whole projection tracks; each pair is then a frozen-hit Kalman refit.
  Gaudi::Property<bool> m_projective{
      this, "ProjectiveStripTracking", false,
      "SiTarget: follow each strip projection on its own, pair the X and Y "
      "tracks by their shared layers (and the SiPad point they reach), and "
      "refit the pairs, instead of seeding X x Y tracklet crossings into the "
      "CKF. False keeps the CKF path unchanged."};
  Gaudi::Property<bool> m_projCKFFallback{
      this, "ProjectiveCKFFallback", true,
      "With ProjectiveStripTracking: still run the CKF iterations on the "
      "SiTarget hits the projective pass left unused."};
  Gaudi::Property<double> m_projRoadMin{
      this, "ProjRoadMin", 0.5,
      "Projective following: road half-width at the last hit [mm]."};
  Gaudi::Property<double> m_projRoadSlope{
      this, "ProjRoadSlope", 0.03,
      "Projective following: road growth per mm of beam distance from the "
      "last hit [rad] -- a few times the scattering angle of a ~1 GeV "
      "particle per X0 of absorber."};
  Gaudi::Property<double> m_projHeadRoadMin{
      this, "ProjHeadRoadMin", 0.5,
      "Projective following UPSTREAM (towards the vertex, where the "
      "particles converge): road half-width at the first hit [mm]."};
  Gaudi::Property<double> m_projHeadRoadSlope{
      this, "ProjHeadRoadSlope", 0.03,
      "Projective following upstream: road growth per mm [rad]."};
  Gaudi::Property<int> m_projHeadFitPoints{
      this, "ProjHeadFitPoints", 3,
      "Projective following upstream: hits behind the local line (a longer "
      "lever than downstream keeps the head on its own particle)."};
  Gaudi::Property<int> m_projMaxHoles{
      this, "ProjMaxHoles", 3,
      "Projective following: consecutive layers without a hit on the road "
      "before a projection track stops."};
  Gaudi::Property<int> m_projMinLayers{
      this, "ProjMinLayers", 4,
      "Projective following: minimum layers of one projection track."};
  Gaudi::Property<int> m_projFitPoints{
      this, "ProjFitPoints", 3,
      "Projective following: hits behind the local line that predicts the "
      "next layer."};
  Gaudi::Property<int> m_projHeadMaxHoles{
      this, "ProjHeadMaxHoles", -1,
      "Projective following upstream: consecutive layers without a hit "
      "before the head stops (< 0: ProjMaxHoles). Upstream of its vertex a "
      "particle leaves nothing, so every hole jumped there invites "
      "back-splash."};
  Gaudi::Property<double> m_projHeadRewalk{
      this, "ProjHeadRewalk", 0.0,
      "Projective following: once a projection track is complete, drop "
      "this fraction of its hits at the upstream end and follow it back "
      "again from what remains (0: off). The Hough tracklet a track grew "
      "from is taken whole, within the seeding residual window; near the "
      "vertex that window holds the neighbours too, and the re-walk "
      "re-chooses those hits from the track's own downstream lines."};
  Gaudi::Property<int> m_projVertexHeadLayers{
      this, "ProjVertexHeadLayers", 0,
      "Projective following: after pairing, find a provisional vertex of the "
      "paired tracks (within this many layer pitches of their first hits) "
      "and re-choose the head of every track that points back to it on the "
      "line from the vertex to the track, within the head road (0: off). "
      "Near the vertex every particle of the interaction converges, and a "
      "free road there picks its neighbours' hits."};
  Gaudi::Property<int> m_projMaxPeaks{
      this, "ProjMaxPeaks", 40,
      "Projective following: Hough tracklets per window and projection."};
  Gaudi::Property<double> m_projPairMinOverlap{
      this, "ProjPairMinOverlap", 0.5,
      "Pairing: minimum Jaccard overlap of the X and Y tracks' layer sets."};
  Gaudi::Property<int> m_projPairMaxStartGap{
      this, "ProjPairMaxStartGap", -1,
      "Pairing: maximum difference [layers] between the first layers of the "
      "X and Y tracks. Negative disables."};
  Gaudi::Property<double> m_projPairShareOverlap{
      this, "ProjPairShareOverlap", 0.0,
      "Pairing: an unpaired projection track may share an already paired "
      "partner when their layer overlap is at least this (two particles "
      "merged in one view). 0 disables."};
  Gaudi::Property<int> m_projPadLayers{
      this, "ProjPadLayers", 3,
      "Pairing: SiPad layers asked to confirm a pair reaching the SiTarget's end."};
  Gaudi::Property<double> m_projPadWindow{
      this, "ProjPadWindow", 8.0,
      "Pairing: transverse window [mm] around the extrapolated (x, y) for a "
      "SiPad point to confirm a pair."};
  Gaudi::Property<std::vector<double>> m_projMomentumScan{
      this, "ProjMomentumScan", {},
      "Refit of a projective pair: momentum hypotheses [GeV]; the fit whose "
      "chi2/ndf is closest to 1 is kept (multiple-scattering momentum in the "
      "field-free detector). Empty: SeedMomentum only."};
  // ---- Vertex finding (PHASE 4.5) -----------------------------------------
  Gaudi::Property<bool> m_vertexFinding{
      this, "VertexFinding", false,
      "Find vertices from the written tracks' upstream SiTarget states (see "
      "vtx::find) and write them to OutputVertices. Off: the collection is "
      "written empty."};
  Gaudi::Property<std::string> m_outVertices{
      this, "OutputVertices", "SiTargetVertices",
      "Vertex collection, best (primary candidate, type 1) first. Position "
      "and covariance in DD4hep coordinates [mm]; parameters hold the "
      "members as (collection, index) pairs, collection 0/1/2/3 = "
      "SiTarget/SiPad/MTC/Global tracks."};
  Gaudi::Property<int> m_vtxMinHits{
      this, "VtxMinHits", 6,
      "A track enters the vertex search with at least this many SiTarget "
      "measurements."};
  Gaudi::Property<double> m_vtxTrackChi2{
      this, "VtxTrackChi2", 9.0,
      "A track belongs to a vertex when its chi2 there (2 dof, KF state "
      "uncertainties projected upstream) is below this."};
  Gaudi::Property<double> m_vtxPosFloor{
      this, "VtxPosFloor", 0.3,
      "Added in quadrature to every line's position uncertainty [mm]. The KF "
      "error at a track's first hit is the strip resolution, but a head "
      "picked among converging particles misses the vertex by a few tenths "
      "of a mm (pull ~9 on nutau4k); vtx_emulate.py scans it."};
  Gaudi::Property<double> m_vtxMaxGapLayers{
      this, "VtxMaxGapLayers", 1.0,
      "A track belongs to a vertex only if its first SiTarget measurement is "
      "at most this many layer pitches downstream of it (and at most half a "
      "pitch upstream). The pitch is measured from the event's SiTarget "
      "measurement surfaces."};
  Gaudi::Property<int> m_vtxMaxVertices{
      this, "VtxMaxVertices", 5, "Vertices written per event at most."};
  Gaudi::Property<bool> m_vertexFromHits{
      this, "VertexFromHits", false,
      "With VertexFinding: the primary vertex (type 1) from the SiTarget strip "
      "hits (hitvtx::find): the most upstream group of hits that continues "
      "into the next plane, in both views. A track vertex at the same place "
      "gives it its transverse position and members. Needs no track, so it "
      "also sees the hadrons that interact in the first plates. Off: the "
      "first track vertex is the primary."};
  Gaudi::Property<int> m_vtxHitGroupMin{
      this, "VtxHitGroupMin", 2,
      "Hit vertex: hits a plane's group needs, and the next plane needs near it."};
  Gaudi::Property<double> m_vtxHitGroupWidth{
      this, "VtxHitGroupWidth", 1.0,
      "Hit vertex: width of a plane's group, and of the upstream extension "
      "window [mm]."};
  Gaudi::Property<double> m_vtxHitContinueWidth{
      this, "VtxHitContinueWidth", 4.0,
      "Hit vertex: the next plane of the view must hold VtxHitGroupMin hits "
      "within this distance of the group [mm]."};
  Gaudi::Property<double> m_vtxHitTrackMaxDr{
      this, "VtxHitTrackMaxDr", 5.0,
      "Hit vertex: a track vertex within one layer pitch along the beam and "
      "this far transversely [mm] replaces its transverse position."};
  Gaudi::Property<double> m_projOutlierChi2{
      this, "ProjOutlierChi2", 16.0,
      "Refit of a projective pair: the worst measurement is dropped while its "
      "chi2 exceeds this (up to a third of the hits)."};
  Gaudi::Property<double> m_projDedxWeight{
      this, "ProjDedxWeight", 0.0,
      "Pairing: score -= ProjDedxWeight * |ln(<dE>_X / <dE>_Y)|, truncated "
      "means: the two views of one particle sample the same dE/dx (a slow "
      "proton is several MIPs in both). 0 disables."};
  Gaudi::Property<double> m_projPadWeight{
      this, "ProjPadWeight", 0.5,
      "Pairing: score = layer overlap + ProjPadWeight * confirmed fraction."};

  // `pool` is the detector's own (possibly hit-masked) measurements; `allMeas`
  // is the full event, needed only for the SiPad points that resolve SiTarget
  // ghosts.
  std::vector<SeedCandidate> findSeeds(
      const std::vector<SeqMeasurement>& pool,
      const std::vector<SeqMeasurement>& allMeas,
      const Acts::GeometryContext& gctx,
      int detMask) const;

  mutable std::unique_ptr<k4FWCore::DataHandle<edm4hep::TrackerHit3DCollection>>
      m_siTargetHandle, m_siPadHandle, m_mtcHandle;
  mutable std::array<
      std::unique_ptr<k4FWCore::DataHandle<edm4hep::TrackCollection>>, 3>
      m_localHandles;                         // index = detID
  mutable std::unique_ptr<k4FWCore::DataHandle<edm4hep::TrackCollection>>
      m_globalHandle;
  mutable std::unique_ptr<k4FWCore::DataHandle<edm4hep::VertexCollection>>
      m_vertexHandle;

  mutable std::unique_ptr<dd4hep::DDSegmentation::BitFieldCoder> m_siTargetBitField;
  mutable std::unique_ptr<dd4hep::DDSegmentation::BitFieldCoder> m_mtcBitField;
  // Hit vertex: X sensor -> middle of the absorber in front of it [mm], and
  // the variance of the depth inside that absorber (uniform), from DD4hep.
  double m_hitVtxBack = 0.0, m_hitVtxDepthVar = 0.0;

  ServiceHandle<ISNDGeoSvc> m_geoSvc{
      this, "GeoSvc", "ACTSGeoSvc", "ACTS geometry service"};

  mutable std::atomic<long long> m_eventCount{0};
  mutable Acts::MagneticFieldContext m_mctx;
  mutable Acts::CalibrationContext   m_cctx;
};

// ---------------------------------------------------------------------------
// findSeeds() — local straight-line tracklets, per detector.
//
// WHAT THIS REPLACED, AND WHY. The previous seeder accumulated a 2D histogram
// of the transverse positions (x, y) of the detector's points, discarding z
// entirely. A peak therefore meant "many hits at the same transverse position
// at different z", i.e. it could only find tracks PARALLEL TO THE BEAM, and
// the seed it produced carried no direction at all (the CKF was started with
// a hardcoded along-beam unit vector). That was tenable for the single-vertex
// particle-gun samples this tracker was first tuned on. It is not tenable for
// GENIE: measured over 2000 events, the most energetic charged final-state
// particle of an event has a median angle of 243 mrad to the beam and only
// 4.6% of events have one below 30 mrad — which is roughly where the old
// accumulator stopped working (a 5 mm bin over the MTC's 80 mm layer pitch
// tolerates ~60 mrad before consecutive hits fall in different bins).
//
// THE MODEL HERE IS A STRAIGHT LINE OVER A SHORT WINDOW OF LAYERS, in both
// projections, and it is deliberately NOT a curvature fit. Measured on 199
// MC-truth muons above 1 GeV crossing the MTC (median RMS residual of a
// straight-line fit, MC truth positions):
//
//     layers   lever    RMS y (median/p90)   RMS x (median/p90)
//        3     160 mm      0.51 / 5.74 mm       1.81 / 6.06 mm
//        4     240 mm      1.11 / 6.79 mm       3.27 / 8.01 mm
//        6     400 mm      2.83 / 9.52 mm       4.51 / 11.00 mm
//       10     720 mm      4.28 / 11.19 mm      6.41 / 14.87 mm
//       20    1520 mm      6.82 / 12.39 mm      9.95 / 16.16 mm
//
// y is the field-free projection (B is along DD4hep Y, so the Lorentz force
// q v x B has no y component and y-z is exactly straight): its residual is
// pure multiple scattering, and the MTC scatters hard — 50 mm of iron per
// 80 mm layer. x adds the bending on top. The two are COMPARABLE, not
// separable: at 6 layers the field's sagitta contribution (~2.4 mm at 3 GeV)
// is already below the scattering (2.8 mm). That is why there is no
// curvature term and no q/p estimate here — over any lever short enough for
// the association to be reliable, the curvature signal is buried in
// scattering, and over a lever long enough to measure it the scattering has
// destroyed the association. Momentum stays the CKF's job: it propagates in
// the real per-slab field (IronFieldRanges) starting from SeedMomentum.
//
// STRUCTURE. Per detector, per sliding window of SeedWindowLayers layers:
//   * 2D detectors (SiPad; MTC with PairMethod=AllPairs) give full (x, y, z)
//     points. A linear Hough in the field-free y-z projection finds the
//     tracklets, then a second linear Hough in x-z runs ONLY on the points
//     supporting a given y peak. Because both projections come from the same
//     point, the x<->y association is exact and there is no ghost problem.
//   * 1D-strip detectors (SiTarget; MTC with PairMethod=None) measure the two
//     projections on separate planes, so each is Hough'd independently and the
//     peaks are combined. This is where the old seeder built explicit
//     StripX x StripY crossings — N^2 of them for N tracks, needing the whole
//     GhostResolveWindow machinery and a hard 500-crossings-per-station cap
//     that silently dropped busy stations. Hough'ing the projections instead
//     moves the ambiguity from pairs of HITS to pairs of TRACK CANDIDATES,
//     which is a far smaller and better-posed problem.
//
// Cost is O(N * nSlopeBins) per window — linear in the number of points, which
// is what keeps dense hadronic showers affordable (single GENIE events reach
// 9000+ measurements).
// ---------------------------------------------------------------------------

namespace {

// One 1D projection measurement: coordinate c on a plane at beam position z.
struct ViewPoint {
  double      c;
  double      z;
  int         weight;
  int         layer;
  std::size_t src;    // index into the caller's 3D point list, when there is one
};

// A straight line c = c0 + t * (z - zRef) found in one projection.
struct LinePeak {
  double                   c0 = 0.0;
  double                   t  = 0.0;
  double                   zRef = 0.0;
  int                      votes = 0;
  int                      nLayers = 0;
  std::vector<std::size_t> support;   // indices into the ViewPoint vector
};

// Weighted least-squares c = a + b*(z - zRef) over the supporting points.
bool refineLine(const std::vector<ViewPoint>& v,
                const std::vector<std::size_t>& sup,
                double zRef, double& a, double& b) {
  double sw = 0, sz = 0, sc = 0, szz = 0, szc = 0;
  for (std::size_t i : sup) {
    const double w = static_cast<double>(v[i].weight);
    const double dz = v[i].z - zRef;
    sw += w; sz += w * dz; sc += w * v[i].c;
    szz += w * dz * dz; szc += w * dz * v[i].c;
  }
  const double det = sw * szz - sz * sz;
  if (sw <= 0.0 || std::abs(det) < 1e-9) return false;
  b = (sw * szc - sz * sc) / det;
  a = (sc - b * sz) / sw;
  return true;
}

// Linear Hough over (intercept at zRef, slope) for one projection.
//
// Out-of-range intercepts are DROPPED, not clamped into the edge bin. The old
// seeder clamped, which piled every track outside its +-HoughHalfSize window
// into the border bins and manufactured peaks there — with HoughHalfSize left
// at 200 mm against an MTC station half-height of 300 mm, that was a live
// defect, not a corner case.
std::vector<LinePeak> houghLine(const std::vector<ViewPoint>& v, double zRef,
                                double halfSize, double posBin, double slopeMax,
                                double slopeBin, int minVotes, double residWin,
                                int minLayers, int maxPeaks) {
  std::vector<LinePeak> peaks;
  if (v.size() < 2) return peaks;

  const int nT = std::max(1, static_cast<int>(2.0 * slopeMax / slopeBin) + 1);
  const int nC = std::max(1, static_cast<int>(2.0 * halfSize / posBin) + 1);
  std::vector<int> histo(static_cast<std::size_t>(nT) * nC, 0);

  auto cBin = [&](double c) -> int {
    const double f = (c + halfSize) / posBin;
    if (f < 0.0 || f >= static_cast<double>(nC)) return -1;
    return static_cast<int>(f);
  };

  for (int it = 0; it < nT; ++it) {
    const double t = -slopeMax + (it + 0.5) * slopeBin;
    int* row = histo.data() + static_cast<std::size_t>(it) * nC;
    for (const auto& p : v) {
      const int b = cBin(p.c - t * (p.z - zRef));
      if (b >= 0) row[b] += p.weight;
    }
  }

  struct Cell { int it, ic, votes; };
  std::vector<Cell> cells;
  for (int it = 0; it < nT; ++it) {
    for (int ic = 0; ic < nC; ++ic) {
      const int val = histo[static_cast<std::size_t>(it) * nC + ic];
      if (val < minVotes) continue;
      bool isMax = true;
      for (int dt = -1; dt <= 1 && isMax; ++dt) {
        for (int dc = -1; dc <= 1 && isMax; ++dc) {
          if (dt == 0 && dc == 0) continue;
          const int jt = it + dt, jc = ic + dc;
          if (jt < 0 || jt >= nT || jc < 0 || jc >= nC) continue;
          if (histo[static_cast<std::size_t>(jt) * nC + jc] > val) isMax = false;
        }
      }
      if (isMax) cells.push_back({it, ic, val});
    }
  }
  std::sort(cells.begin(), cells.end(),
            [](const Cell& a, const Cell& b) { return a.votes > b.votes; });

  std::vector<std::vector<std::size_t>> taken;
  for (const auto& cell : cells) {
    if (static_cast<int>(peaks.size()) >= maxPeaks) break;
    double t  = -slopeMax + (cell.it + 0.5) * slopeBin;
    double c0 = -halfSize + (cell.ic + 0.5) * posBin;

    // Collect support around the bin centre, refit, collect again: the bin is
    // coarse on purpose (it only has to group the hits) and the fit is what
    // actually sets the seed's position and direction.
    std::vector<std::size_t> sup;
    for (int pass = 0; pass < 2; ++pass) {
      sup.clear();
      for (std::size_t i = 0; i < v.size(); ++i)
        if (std::abs(v[i].c - (c0 + t * (v[i].z - zRef))) < residWin)
          sup.push_back(i);
      if (sup.size() < 2) break;
      double a = c0, b = t;
      if (!refineLine(v, sup, zRef, a, b)) break;
      c0 = a; t = b;
    }
    if (sup.size() < 2) continue;

    std::set<int> layers;
    int votes = 0;
    for (std::size_t i : sup) { layers.insert(v[i].layer); votes += v[i].weight; }
    if (votes < minVotes || static_cast<int>(layers.size()) < minLayers) continue;

    // Two Hough cells often describe the same tracklet; keep the first.
    bool dup = false;
    for (const auto& prev : taken) {
      std::size_t shared = 0;
      for (std::size_t i : sup)
        if (std::find(prev.begin(), prev.end(), i) != prev.end()) ++shared;
      if (2 * shared > std::min(prev.size(), sup.size())) { dup = true; break; }
    }
    if (dup) continue;

    LinePeak pk;
    pk.c0 = c0; pk.t = t; pk.zRef = zRef;
    pk.votes = votes; pk.nLayers = static_cast<int>(layers.size());
    pk.support = sup;
    taken.push_back(sup);
    peaks.push_back(std::move(pk));
  }
  return peaks;
}

// ---------------------------------------------------------------------------
// Projective pattern recognition for a 1D X/Y strip detector (the SiTarget).
//
// WHY. The CKF on 1D strips mixes particles. A strip measures one coordinate
// and leaves the other free, so a candidate can take particle A's X strips and
// particle B's Y strips without paying any chi2: the free coordinate absorbs
// the jump. Seeding from every X tracklet x Y tracklet pair (N^2 crossings, N
// of them real) then hands the CKF ghost starts, and the per-seed hit masking
// lets the first ghost to be accepted consume the hits of BOTH particles.
// Measured on 4000 GENIE nu_tau interactions (tracks_eval.py, 2026-10-27):
// SiTargetTracks are 33 % fakes, 28 % of the charged hadrons from a SiTarget
// vertex end up inside another particle's track and 17 % are never used, while
// a straight line through each particle's own strips puts the vertex at
// 0.4 mm in z and 60 um transverse: the information is there.
//
// HOW. Each projection is a clean 2D problem with 75 um strips, so the
// particles are followed in X-z and in Y-z SEPARATELY (Hough tracklets per
// window, extended layer by layer on a road around the local line of the last
// few hits), and only whole projection tracks are paired afterwards. The
// pairing uses what the two planes of one particle share: the same layers
// (start, stop at an interaction, exit) and, for tracks reaching the end of
// the detector, the same unambiguous 2D point in the next detector (SiPad).
// Two particles that cross the same layers and leave the detector together
// stay ambiguous -- no two-view strip detector can resolve that -- but their
// projections, which is what a vertex is built from, are each right.
// ---------------------------------------------------------------------------

struct ProjHit {
  double      c;       // measured coordinate (X for view 0, Y for view 1) [mm]
  double      z;       // beam position of the plane [mm]
  int         layer;   // layer ordinal within the detector
  int         view;    // 0 = measures X, 1 = measures Y
  std::size_t mi;      // index into the event's measurement vector
  double      e = 0;   // deposited energy
};

struct ProjPadPoint { double x, y, z; };

// ---- Vertex finding (PHASE 4.5) -------------------------------------------
// A written track near its most upstream SiTarget measurement, as a straight
// line in ACTS global coordinates (x = beam; the SiTarget has no field):
//   (y, z) = (y0, z0) + (ty, tz) * (x - x0).
// The uncertainties are the smoothed KF ones there, which already carry the
// multiple scattering of the tungsten the track crossed; projected upstream
// they grow as varPos + s^2 * varSlope with s the distance travelled back.
struct VtxLine {
  double x0 = 0.0, y0 = 0.0, z0 = 0.0, ty = 0.0, tz = 0.0;
  double varPos = 0.0, varTy = 0.0, varTz = 0.0;
  int    coll = -1, index = -1;   // output collection code and position in it
};

struct VtxConfig {
  double trackChi2 = 9.0;   // a member's chi2 (2 dof) at the vertex
  double maxGap = 33.0;     // vertex at most this far upstream of a member's first hit [mm]
  double tol = 5.5;         // ... and at most this far downstream of it [mm]
  int    minTracks = 2, maxVertices = 5, iterations = 3;
};

struct VtxFit {
  Eigen::Vector3d pos = Eigen::Vector3d::Zero();   // ACTS global
  Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
  double chi2 = 0.0;
  std::vector<std::size_t> members;
};

namespace vtx {

double chi2(const VtxLine& l, const Eigen::Vector3d& v) {
  const double s  = std::max(0.0, l.x0 - v.x());
  const double ry = v.y() - (l.y0 + l.ty * (v.x() - l.x0));
  const double rz = v.z() - (l.z0 + l.tz * (v.x() - l.x0));
  return ry * ry / (l.varPos + s * s * l.varTy) + rz * rz / (l.varPos + s * s * l.varTz);
}

// Weighted least squares point of the lines `m`; the weights depend on how
// far upstream the point is, so the fit is iterated from `v`'s start value.
// False when the lines do not fix the beam coordinate (near-parallel).
bool fit(const std::vector<VtxLine>& L, const std::vector<std::size_t>& m,
         double maxSigmaX, VtxFit& f, int iterations) {
  for (int it = 0; it < iterations; ++it) {
    Eigen::Matrix3d A = Eigen::Matrix3d::Zero();
    Eigen::Vector3d b = Eigen::Vector3d::Zero();
    for (std::size_t i : m) {
      const auto& l = L[i];
      const double s  = std::max(0.0, l.x0 - f.pos.x());
      const double sy = l.varPos + s * s * l.varTy, sz = l.varPos + s * s * l.varTz;
      // y - ty*x = y0 - ty*x0 and z - tz*x = z0 - tz*x0, linear in the point.
      const Eigen::Vector3d gy(-l.ty, 1.0, 0.0), gz(-l.tz, 0.0, 1.0);
      A += gy * gy.transpose() / sy + gz * gz.transpose() / sz;
      b += gy * (l.y0 - l.ty * l.x0) / sy + gz * (l.z0 - l.tz * l.x0) / sz;
    }
    Eigen::FullPivLU<Eigen::Matrix3d> lu(A);
    if (!lu.isInvertible()) return false;
    f.cov = lu.inverse();
    if (!(f.cov(0, 0) > 0.0) || std::sqrt(f.cov(0, 0)) > maxSigmaX) return false;
    f.pos = f.cov * b;
  }
  f.chi2 = 0.0;
  for (std::size_t i : m) f.chi2 += chi2(L[i], f.pos);
  return true;
}

// Vertices, best first. Every pair of free lines seeds a candidate; it takes
// every free line that starts just downstream of it and is compatible, is
// refitted, and is ranked by multiplicity, then by how far upstream it is
// (secondary vertices -- conversions, interactions, decays -- lie downstream
// of the primary). The winner's lines are removed and the search repeats.
// Ranking on multiplicity first is what keeps two secondaries or fakes that
// happen to cross upstream from taking the primary's place.
std::vector<VtxFit> find(const std::vector<VtxLine>& L, const VtxConfig& c) {
  std::vector<VtxFit> out;
  std::vector<bool> taken(L.size(), false);
  auto compatible = [&](const VtxLine& l, const VtxFit& f) {
    return l.x0 >= f.pos.x() - c.tol && l.x0 <= f.pos.x() + c.maxGap &&
           chi2(l, f.pos) <= c.trackChi2;
  };
  const double maxSigmaX = c.maxGap;
  while (static_cast<int>(out.size()) < c.maxVertices) {
    std::optional<VtxFit> best;
    for (std::size_t i = 0; i < L.size(); ++i) {
      if (taken[i]) continue;
      for (std::size_t j = i + 1; j < L.size(); ++j) {
        if (taken[j]) continue;
        VtxFit f;
        f.members = {i, j};
        f.pos = Eigen::Vector3d(std::min(L[i].x0, L[j].x0), 0.5 * (L[i].y0 + L[j].y0),
                                0.5 * (L[i].z0 + L[j].z0));
        if (!fit(L, f.members, maxSigmaX, f, c.iterations)) continue;
        if (!compatible(L[i], f) || !compatible(L[j], f)) continue;
        for (int it = 0; it < c.iterations; ++it) {
          std::vector<std::size_t> mem;
          for (std::size_t k = 0; k < L.size(); ++k)
            if (!taken[k] && compatible(L[k], f)) mem.push_back(k);
          if (static_cast<int>(mem.size()) < c.minTracks) { f.members.clear(); break; }
          if (mem == f.members) break;
          VtxFit g = f;
          g.members = mem;
          if (!fit(L, g.members, maxSigmaX, g, c.iterations)) break;
          f = std::move(g);
        }
        if (static_cast<int>(f.members.size()) < c.minTracks) continue;
        const bool better = !best ||
            f.members.size() > best->members.size() ||
            (f.members.size() == best->members.size() && f.pos.x() < best->pos.x());
        if (better) best = std::move(f);
      }
    }
    if (!best) break;
    for (std::size_t k : best->members) taken[k] = true;
    out.push_back(std::move(*best));
  }
  return out;
}

}  // namespace vtx

// ---- Vertex from the SiTarget strip hits (PHASE 4.5) ------------------------
// Every charged particle of the interaction crosses the first planes
// downstream of the vertex within a few tenths of a mm of its transverse
// position, and the group spreads out plane by plane; upstream of it there
// are only stray hits (back-splash, overlay). No track is needed, so the
// hadrons that interact in the first plates -- 42 % of the charged primaries
// on nutau4k, almost never tracked -- still point at it. Prototype and study:
// Optimization/Analysis/pfa/nutau/hit_vertex.py (xchain).
struct HitVtxConfig {
  int    groupMin = 2;          // hits of a group
  double groupWidth = 1.0;      // [mm]
  double continueWidth = 4.0;   // next plane: >= groupMin hits this close [mm]
  double backWidth = 1.0;       // upstream extension window [mm]
  double pairWidth = 0.3;       // transverse refit: cluster of intercepts [mm]
  double slopeMax = 1.5;
  double pitch = 11.0;          // layer pitch [mm], measured per event
  double back = 2.9;            // X sensor -> middle of the absorber upstream [mm]
};

namespace hitvtx {

struct Plane { double z; std::vector<double> u; };   // one view's plane, u sorted

// Densest window of width w in sorted u: (size, median of its values).
std::pair<int, double> densest(const std::vector<double>& u, double w) {
  int best = 0;
  std::size_t k0 = 0;
  for (std::size_t i = 0, j = 0; i < u.size(); ++i) {
    while (j < u.size() && u[j] <= u[i] + w) ++j;
    if (static_cast<int>(j - i) > best) { best = static_cast<int>(j - i); k0 = i; }
  }
  if (best == 0) return {0, 0.0};
  return {best, 0.5 * (u[k0 + (best - 1) / 2] + u[k0 + best / 2])};
}

std::vector<double> near(const std::vector<double>& u, double c, double w) {
  std::vector<double> out;
  for (double x : u) if (std::abs(x - c) <= w) out.push_back(x);
  return out;
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const std::size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Groups of one view that continue into its next plane, each stepped
// upstream while the previous plane still holds groupMin hits near it
// (the first plane after the vertex often has too few to start one).
// (plane index, centre).
std::vector<std::pair<std::size_t, double>> chainGroups(const std::vector<Plane>& P,
                                                        const HitVtxConfig& c) {
  std::vector<std::pair<std::size_t, double>> out;
  for (std::size_t k = 0; k + 1 < P.size(); ++k) {
    const auto [n, ctr] = densest(P[k].u, c.groupWidth);
    if (n < c.groupMin) continue;
    if (static_cast<int>(near(P[k + 1].u, ctr, c.continueWidth).size()) < c.groupMin) continue;
    std::size_t kk = k;
    double cc = ctr;
    while (kk > 0) {
      const auto nb = near(P[kk - 1].u, cc, c.backWidth);
      if (static_cast<int>(nb.size()) < c.groupMin) break;
      --kk;
      cc = median(nb);
    }
    out.emplace_back(kk, cc);
  }
  return out;
}

// Transverse coordinate at zv: median of the densest cluster of intercepts of
// the hit pairs between the group's plane and the next; the centre otherwise.
double refine(const std::vector<Plane>& P, std::size_t k, double ctr, double zv,
              const HitVtxConfig& c) {
  if (k + 1 >= P.size()) return ctr;
  const auto ua = near(P[k].u, ctr, c.continueWidth);
  const auto ub = near(P[k + 1].u, ctr, 2.0 * c.continueWidth);
  const double dz = P[k + 1].z - P[k].z;
  std::vector<double> a;
  for (double x : ua)
    for (double y : ub) {
      const double s = (y - x) / dz;
      if (std::abs(s) <= c.slopeMax) a.push_back(x - s * (P[k].z - zv));
    }
  std::sort(a.begin(), a.end());
  const auto [n, m] = densest(a, c.pairWidth);
  return n >= 2 ? m : ctr;
}

// The vertex: the most upstream continuing X-view group (view 0, the planes
// with the absorber upstream) that has a Y-view group within one pitch, `back`
// upstream of its plane. A Y group may precede the vertex -- slow fragments
// go backwards into the Y plane just upstream -- so the Y view never sets z.
// ACTS global (beam, y = view 1, z = view 0).
std::optional<Eigen::Vector3d> find(const std::array<std::vector<Plane>, 2>& V,
                                    const HitVtxConfig& c) {
  const auto cx = chainGroups(V[0], c);
  const auto cy = chainGroups(V[1], c);
  std::optional<std::array<double, 4>> best;   // zx, ux, zy, uy
  std::size_t bx = 0, by = 0;
  for (const auto& [ix, ux] : cx) {
    const double zx = V[0][ix].z;
    for (const auto& [iy, uy] : cy) {
      const double zy = V[1][iy].z;
      if (zy < zx - c.pitch || zy > zx + c.pitch) continue;
      if (!best || zx < (*best)[0] ||
          (zx == (*best)[0] && std::abs(zy - zx) < std::abs(V[1][by].z - zx))) {
        best = std::array<double, 4>{zx, ux, zy, uy};
        bx = ix; by = iy;
      }
    }
  }
  if (!best) return std::nullopt;
  const double zv = (*best)[0] - c.back;
  return Eigen::Vector3d(zv, refine(V[1], by, (*best)[3], zv, c),
                         refine(V[0], bx, (*best)[1], zv, c));
}

}  // namespace hitvtx

struct ProjConfig {
  // Hough tracklets (the detector's own seeding settings).
  int    winLayers = 22, stride = 11, minVotes = 3, minLayersSeed = 3, maxPeaks = 40;
  double halfSize = 350.0, posBin = 1.0, slopeMax = 1.5, slopeBin = 0.005, residWin = 2.0;
  // Road following.
  double roadMin = 0.5, roadSlope = 0.03;   // tolerance = roadMin + roadSlope * dz [mm]
  int    maxHoles = 3, minLayers = 4, fitPoints = 3;
  // Upstream (towards the vertex), where every particle of the interaction
  // converges: a longer lever and a narrower road, so the head of a track is
  // not handed over to a neighbour. A shorter clean head beats a long wrong one.
  double headRoadMin = 0.5, headRoadSlope = 0.03;
  int    headFitPoints = 3, headMaxHoles = -1;   // < 0: maxHoles
  double headRewalk = 0.0;   // fraction of the head re-followed from downstream
  // Vertex-constrained head (projectiveCandidates): window [layers] around a
  // provisional vertex of the paired tracks; 0 disables.
  int    vertexHeadLayers = 0;
  // Pairing.
  double pairMinOverlap = 0.5, pairShareOverlap = 0.0;
  int    pairMaxStartGap = -1;   // layers; < 0 disables
  int    padLayers = 3;
  double padWindow = 8.0, padWeight = 0.5;
  double dedxWeight = 0.0;   // score -= dedxWeight * |ln(<dE>_X / <dE>_Y)|
};

// One X-view track and one Y-view track believed to be the same particle.
struct ProjCandidate {
  std::vector<std::size_t> mis;      // measurement indices, both views
  double x0 = 0, tx = 0, y0 = 0, ty = 0, z0 = 0;   // front lines
  double overlap = 0;                // layer Jaccard of the two views
  int    padLayers = 0;              // SiPad layers confirming the pairing
};

namespace proj {

struct Line {
  double a = 0.0, b = 0.0, zRef = 0.0;
  double at(double z) const { return a + b * (z - zRef); }
};

// Unweighted least squares through hits[idx], referenced at zRef.
bool fitLine(const std::vector<ProjHit>& h, const std::vector<std::size_t>& idx,
             double zRef, Line& out) {
  double sw = 0, sz = 0, sc = 0, szz = 0, szc = 0;
  for (std::size_t i : idx) {
    const double dz = h[i].z - zRef;
    sw += 1; sz += dz; sc += h[i].c; szz += dz * dz; szc += dz * h[i].c;
  }
  const double det = sw * szz - sz * sz;
  if (sw < 2 || std::abs(det) < 1e-9) return false;
  out.zRef = zRef;
  out.b = (sw * szc - sz * sc) / det;
  out.a = (sc - out.b * sz) / sw;
  return true;
}

// The line through the k hits at one end of a z-sorted track.
bool endLine(const std::vector<ProjHit>& h, const std::vector<std::size_t>& pts,
             int k, bool back, Line& out) {
  const std::size_t n = std::min<std::size_t>(std::max(2, k), pts.size());
  std::vector<std::size_t> sub = back
      ? std::vector<std::size_t>(pts.end() - n, pts.end())
      : std::vector<std::size_t>(pts.begin(), pts.begin() + n);
  return fitLine(h, sub, h[back ? pts.back() : pts.front()].z, out);
}

struct ViewTrack {
  std::vector<std::size_t> pts;   // indices into the hit vector, z-sorted, one per layer
  std::set<int> layers;
  Line front, back;
  double dedx = 0.0;              // truncated mean deposit (lowest 70 %)
};

// Landau tails make a plain mean useless over a few tens of planes.
double truncatedMean(const std::vector<ProjHit>& h, const std::vector<std::size_t>& pts) {
  std::vector<double> e;
  for (std::size_t j : pts) if (h[j].e > 0) e.push_back(h[j].e);
  if (e.empty()) return 0.0;
  std::sort(e.begin(), e.end());
  const std::size_t n = std::max<std::size_t>(1, (e.size() * 7) / 10);
  return std::accumulate(e.begin(), e.begin() + n, 0.0) / n;
}

// Walk from one end of `pts`, layer by layer, taking the hit nearest the
// local line. Unused hits are preferred; a used one is taken only when no
// unused hit is on the road (two particles merged in this projection).
void extend(const std::vector<ProjHit>& h,
            const std::map<int, std::vector<std::size_t>>& byLayer,
            const std::vector<int>& usedBy, std::vector<std::size_t>& pts,
            int dir, int loL, int hiL, const ProjConfig& cfg) {
  int holes = 0;
  int L = h[dir > 0 ? pts.back() : pts.front()].layer;
  const int    nFit  = dir > 0 ? cfg.fitPoints : cfg.headFitPoints;
  const double rMin  = dir > 0 ? cfg.roadMin : cfg.headRoadMin;
  const double rSlop = dir > 0 ? cfg.roadSlope : cfg.headRoadSlope;
  const int    maxH  = dir > 0 || cfg.headMaxHoles < 0 ? cfg.maxHoles : cfg.headMaxHoles;
  while (true) {
    L += dir;
    if (L < loL || L > hiL) break;
    const auto it = byLayer.find(L);
    if (it == byLayer.end()) {
      if (++holes > maxH) break;
      continue;
    }
    Line ln;
    if (!endLine(h, pts, nFit, dir > 0, ln)) break;
    const double zEnd = ln.zRef;
    std::size_t best = 0, bestUsed = 0;
    double dBest = std::numeric_limits<double>::max(), dUsed = dBest;
    for (std::size_t j : it->second) {
      const double d = std::abs(h[j].c - ln.at(h[j].z));
      if (d > rMin + rSlop * std::abs(h[j].z - zEnd)) continue;
      if (usedBy[j] == 0) { if (d < dBest) { dBest = d; best = j; } }
      else if (d < dUsed) { dUsed = d; bestUsed = j; }
    }
    const bool found = dBest < std::numeric_limits<double>::max() ||
                       dUsed < std::numeric_limits<double>::max();
    if (!found) {
      if (++holes > maxH) break;
      continue;
    }
    const std::size_t take =
        dBest < std::numeric_limits<double>::max() ? best : bestUsed;
    if (dir > 0) pts.push_back(take); else pts.insert(pts.begin(), take);
    holes = 0;
  }
}

// Every particle's track in one projection.
std::vector<ViewTrack> viewTracks(const std::vector<ProjHit>& h, int view,
                                  const ProjConfig& cfg) {
  std::vector<ViewTrack> out;
  std::map<int, std::vector<std::size_t>> byLayer;
  for (std::size_t i = 0; i < h.size(); ++i)
    if (h[i].view == view) byLayer[h[i].layer].push_back(i);
  if (byLayer.size() < static_cast<std::size_t>(cfg.minLayers)) return out;
  const int loL = byLayer.begin()->first, hiL = byLayer.rbegin()->first;

  // Tracklet seeds, window by window, one hit per layer: the support hit
  // nearest the fitted line.
  struct Seed { std::vector<std::size_t> pts; int votes; };
  std::vector<Seed> seeds;
  for (int wLo = loL; wLo <= hiL; wLo += std::max(1, cfg.stride)) {
    const int wHi = wLo + std::max(2, cfg.winLayers) - 1;
    std::vector<ViewPoint> v;
    double zSum = 0.0;
    for (auto it = byLayer.lower_bound(wLo); it != byLayer.end() && it->first <= wHi; ++it)
      for (std::size_t j : it->second) {
        v.push_back({h[j].c, h[j].z, 1, h[j].layer, j});
        zSum += h[j].z;
      }
    if (static_cast<int>(v.size()) < cfg.minLayersSeed) continue;
    const double zRef = zSum / v.size();
    for (const auto& pk : houghLine(v, zRef, cfg.halfSize, cfg.posBin, cfg.slopeMax,
                                    cfg.slopeBin, cfg.minVotes, cfg.residWin,
                                    cfg.minLayersSeed, cfg.maxPeaks)) {
      std::map<int, std::pair<double, std::size_t>> perLayer;
      for (std::size_t s : pk.support) {
        const double d = std::abs(v[s].c - (pk.c0 + pk.t * (v[s].z - zRef)));
        auto [it, fresh] = perLayer.try_emplace(v[s].layer, d, v[s].src);
        if (!fresh && d < it->second.first) it->second = {d, v[s].src};
      }
      Seed sd;
      for (const auto& [l, dp] : perLayer) sd.pts.push_back(dp.second);
      sd.votes = static_cast<int>(sd.pts.size());
      seeds.push_back(std::move(sd));
    }
  }
  std::stable_sort(seeds.begin(), seeds.end(),
                   [](const Seed& a, const Seed& b) { return a.votes > b.votes; });

  std::vector<int> usedBy(h.size(), 0);
  for (const auto& sd : seeds) {
    std::vector<std::size_t> pts;
    for (std::size_t j : sd.pts) if (usedBy[j] == 0) pts.push_back(j);
    if (static_cast<int>(pts.size()) < cfg.minLayersSeed) continue;
    extend(h, byLayer, usedBy, pts, +1, loL, hiL, cfg);
    extend(h, byLayer, usedBy, pts, -1, loL, hiL, cfg);
    const int drop = static_cast<int>(cfg.headRewalk * pts.size());
    if (drop > 0 && static_cast<int>(pts.size()) - drop >= std::max(2, cfg.headFitPoints)) {
      pts.erase(pts.begin(), pts.begin() + drop);
      extend(h, byLayer, usedBy, pts, -1, loL, hiL, cfg);
    }
    int unique = 0;
    for (std::size_t j : pts) if (usedBy[j] == 0) ++unique;
    const int n = static_cast<int>(pts.size());
    if (n < cfg.minLayers || unique < std::max(cfg.minLayersSeed, n / 2)) continue;
    ViewTrack t;
    t.pts = std::move(pts);
    for (std::size_t j : t.pts) { t.layers.insert(h[j].layer); ++usedBy[j]; }
    if (!endLine(h, t.pts, cfg.fitPoints + 1, false, t.front) ||
        !endLine(h, t.pts, cfg.fitPoints + 1, true, t.back)) continue;
    t.dedx = truncatedMean(h, t.pts);
    out.push_back(std::move(t));
  }
  return out;
}

// Re-choose the head of a projection track on the line from a vertex
// (zv, cv) to its anchor, its headFitPoints-th hit downstream of the
// vertex: in every layer in between, the hit nearest that line within the
// head road. Hits upstream of the vertex are dropped. The line is pinned at
// both ends, so it is far narrower than the free road that picked the head
// in the first place, where every particle of the interaction converges.
// False, and `pts` untouched, when the track does not point back to the
// vertex within the head road or fewer than half of those layers give a hit.
bool vertexHead(const std::vector<ProjHit>& h,
                const std::map<int, std::vector<std::size_t>>& byLayer,
                std::vector<std::size_t>& pts, double zv, double cv,
                const ProjConfig& cfg) {
  std::size_t i0 = 0;
  while (i0 < pts.size() && h[pts[i0]].z <= zv) ++i0;
  const std::size_t anchor = i0 + std::max(1, cfg.headFitPoints);
  if (anchor + 2 > pts.size()) return false;
  const auto& a = h[pts[anchor]];
  // The track's direction from beyond its head must point back to the vertex.
  std::vector<std::size_t> down(pts.begin() + anchor,
                                pts.begin() + std::min(pts.size(),
                                                       anchor + std::max(2, cfg.fitPoints)));
  Line ln;
  if (!fitLine(h, down, a.z, ln)) return false;
  if (std::abs(ln.at(zv) - cv) > cfg.headRoadMin + cfg.headRoadSlope * (a.z - zv)) return false;
  const double b = (a.c - cv) / (a.z - zv);
  std::vector<std::size_t> head;
  int layers = 0;
  for (auto it = byLayer.begin(); it != byLayer.end() && it->first < a.layer; ++it) {
    if (h[it->second.front()].z <= zv) continue;
    ++layers;
    std::size_t best = 0;
    double dBest = cfg.headRoadMin;
    bool ok = false;
    for (std::size_t j : it->second) {
      const double d = std::abs(h[j].c - (cv + b * (h[j].z - zv)));
      if (d <= dBest) { dBest = d; best = j; ok = true; }
    }
    if (ok) head.push_back(best);
  }
  if (2 * static_cast<int>(head.size()) < layers) return false;
  pts.erase(pts.begin(), pts.begin() + anchor);
  pts.insert(pts.begin(), head.begin(), head.end());
  return true;
}

}  // namespace proj

// X tracks x Y tracks -> particles. `nLayers` is the detector's layer count
// (pad confirmation is only asked of tracks that reach its end).
std::vector<ProjCandidate> projectiveCandidates(
    const std::vector<ProjHit>& hits, const std::vector<ProjPadPoint>& pads,
    int nLayers, const ProjConfig& cfg) {
  std::vector<ProjCandidate> out;
  auto tx = proj::viewTracks(hits, 0, cfg);
  auto ty = proj::viewTracks(hits, 1, cfg);
  if (tx.empty() || ty.empty()) return out;

  struct Pair { std::size_t a, b; double overlap; int pad; double score; };
  std::vector<Pair> pairs;
  const int endLayer = nLayers - 2 - cfg.maxHoles;
  // SiPad layers by z, so "first padLayers layers" needs no layer numbering.
  std::vector<double> padZ;
  for (const auto& p : pads) padZ.push_back(p.z);
  std::sort(padZ.begin(), padZ.end());
  padZ.erase(std::unique(padZ.begin(), padZ.end(),
                         [](double a, double b) { return std::abs(a - b) < 0.5; }),
             padZ.end());
  if (static_cast<int>(padZ.size()) > cfg.padLayers) padZ.resize(cfg.padLayers);

  for (std::size_t a = 0; a < tx.size(); ++a) {
    for (std::size_t b = 0; b < ty.size(); ++b) {
      std::size_t inter = 0;
      for (int l : tx[a].layers) inter += ty[b].layers.count(l);
      const double uni = static_cast<double>(tx[a].layers.size() + ty[b].layers.size() - inter);
      const double ov = uni > 0 ? inter / uni : 0.0;
      if (ov < cfg.pairMinOverlap) continue;
      // The X and Y planes of one layer share its ordinal, so the two views
      // of one particle start in the same layer (up to a missed plane).
      if (cfg.pairMaxStartGap >= 0 &&
          std::abs(*tx[a].layers.begin() - *ty[b].layers.begin()) > cfg.pairMaxStartGap)
        continue;
      int pad = 0;
      if (*tx[a].layers.rbegin() >= endLayer && *ty[b].layers.rbegin() >= endLayer) {
        for (double z : padZ) {
          const double x = tx[a].back.at(z), y = ty[b].back.at(z);
          for (const auto& p : pads) {
            if (std::abs(p.z - z) > 0.5) continue;
            if (std::hypot(p.x - x, p.y - y) < cfg.padWindow) { ++pad; break; }
          }
        }
      }
      double score = ov + cfg.padWeight * (padZ.empty() ? 0.0
                                           : static_cast<double>(pad) / padZ.size());
      if (cfg.dedxWeight > 0.0 && tx[a].dedx > 0.0 && ty[b].dedx > 0.0)
        score -= cfg.dedxWeight * std::abs(std::log(tx[a].dedx / ty[b].dedx));
      pairs.push_back({a, b, ov, pad, score});
    }
  }
  std::stable_sort(pairs.begin(), pairs.end(),
                   [](const Pair& p, const Pair& q) { return p.score > q.score; });

  // Vertex-constrained heads: a provisional vertex of the paired tracks'
  // front lines (vtx::find, each line as uncertain as the head road the
  // tracker itself allows), then every track that points back to it has its
  // head re-chosen on the line to the vertex (proj::vertexHead).
  auto vertexHeads = [&](const std::vector<Pair>& ps) {
    std::map<int, std::pair<double, int>> layerZ;   // ordinal -> (sum z, n)
    for (const auto& hh : hits) {
      auto& e = layerZ[hh.layer];
      e.first += hh.z;
      ++e.second;
    }
    std::vector<double> pitches;
    for (auto it = layerZ.begin(); std::next(it) != layerZ.end(); ++it) {
      const auto nx = std::next(it);
      pitches.push_back((nx->second.first / nx->second.second -
                         it->second.first / it->second.second) / (nx->first - it->first));
    }
    if (pitches.empty()) return;
    std::nth_element(pitches.begin(), pitches.begin() + pitches.size() / 2, pitches.end());
    const double pitch = std::abs(pitches[pitches.size() / 2]);
    std::vector<VtxLine> L;
    for (const auto& p : ps) {
      VtxLine l;
      l.x0 = std::min(hits[tx[p.a].pts.front()].z, hits[ty[p.b].pts.front()].z);
      l.y0 = tx[p.a].front.at(l.x0); l.ty = tx[p.a].front.b;
      l.z0 = ty[p.b].front.at(l.x0); l.tz = ty[p.b].front.b;
      l.varPos = std::pow(cfg.headRoadMin / 3.0, 2);
      l.varTy = l.varTz = std::pow(cfg.headRoadSlope / 3.0, 2);
      L.push_back(l);
    }
    VtxConfig vc;
    vc.maxGap = cfg.vertexHeadLayers * pitch;
    vc.tol = 0.5 * pitch;
    vc.maxVertices = 1;
    const auto found = vtx::find(L, vc);
    if (found.empty()) return;
    const Eigen::Vector3d v = found.front().pos;
    std::array<std::map<int, std::vector<std::size_t>>, 2> byLayer;
    for (std::size_t i = 0; i < hits.size(); ++i)
      if (hits[i].view == 0 || hits[i].view == 1)
        byLayer[hits[i].view][hits[i].layer].push_back(i);
    auto redo = [&](proj::ViewTrack& t, int view, double cv) {
      if (hits[t.pts.front()].z > v.x() + vc.maxGap) return;
      if (!proj::vertexHead(hits, byLayer[view], t.pts, v.x(), cv, cfg)) return;
      t.layers.clear();
      for (std::size_t j : t.pts) t.layers.insert(hits[j].layer);
      proj::endLine(hits, t.pts, cfg.fitPoints + 1, false, t.front);
    };
    for (const auto& p : ps) {
      redo(tx[p.a], 0, v.y());
      redo(ty[p.b], 1, v.z());
    }
  };

  std::vector<bool> takenA(tx.size(), false), takenB(ty.size(), false);
  auto emit = [&](const Pair& p) {
    ProjCandidate c;
    for (std::size_t j : tx[p.a].pts) c.mis.push_back(hits[j].mi);
    for (std::size_t j : ty[p.b].pts) c.mis.push_back(hits[j].mi);
    c.z0 = std::min(hits[tx[p.a].pts.front()].z, hits[ty[p.b].pts.front()].z);
    c.x0 = tx[p.a].front.at(c.z0); c.tx = tx[p.a].front.b;
    c.y0 = ty[p.b].front.at(c.z0); c.ty = ty[p.b].front.b;
    c.overlap = p.overlap; c.padLayers = p.pad;
    out.push_back(std::move(c));
  };
  std::vector<Pair> sel;
  for (const auto& p : pairs) {
    if (takenA[p.a] || takenB[p.b]) continue;
    takenA[p.a] = takenB[p.b] = true;
    sel.push_back(p);
  }
  if (cfg.vertexHeadLayers > 0 && sel.size() >= 2) vertexHeads(sel);
  for (const auto& p : sel) emit(p);
  // A projection track left without a partner may be a particle merged with
  // another one in the OTHER view: pair it with an already taken track, but
  // only on a near-identical layer pattern.
  if (cfg.pairShareOverlap > 0.0) {
    for (const auto& p : pairs) {
      if (p.overlap < cfg.pairShareOverlap) continue;
      if (takenA[p.a] && takenB[p.b]) continue;
      takenA[p.a] = takenB[p.b] = true;
      emit(p);
    }
  }
  return out;
}

}  // namespace

std::vector<ACTSSequentialTracker::SeedCandidate>
ACTSSequentialTracker::findSeeds(
    const std::vector<SeqMeasurement>& measurements,
    const std::vector<SeqMeasurement>& /*allMeas*/,
    const Acts::GeometryContext& gctx,
    int detMask) const
{
  std::vector<SeedCandidate> seeds;
  if (measurements.empty()) return seeds;

  // Empty override vector => the scalar, so existing steerings are unchanged.
  auto perDet = [detMask](const auto& vec, auto scalar) {
    return vec.empty() ? scalar : vec[detMask];
  };

  const double halfSize  = m_houghHalfSize.value();
  const double posBin    = perDet(m_houghBinSizePerDet.value(), m_houghBinSize.value());
  const double slopeMax  = m_seedSlopeMax.value();
  const double slopeBin  = perDet(m_seedSlopeBinPerDet.value(), m_seedSlopeBin.value());
  const int    minVotes  = m_houghMinVotes.value();
  const double residWin  = perDet(m_seedResidWindowPerDet.value(), m_seedResidWindow.value());
  const int    winLayers = std::max(2, perDet(m_seedWindowLayersPerDet.value(),
                                              m_seedWindowLayers.value()));
  const int    stride    = std::max(1, perDet(m_seedWindowStridePerDet.value(),
                                              m_seedWindowStride.value()));
  const int    minLayers = std::max(2, m_seedMinLayers.value());
  const int    maxS      = std::max(1, m_maxSeeds.value());
  const double maxMult   = m_houghMaxMultiplicity.value();

  // --- Points, split by how the detector measures them ---------------------
  struct P3 { double x, y, z; int weight; int layer; };
  std::vector<P3>        pts3;             // detectors giving a full (x,y,z)
  std::vector<ViewPoint> viewA, viewB;     // 1D strips: plane 0 and plane 1
  const bool stereo = (detMask == 2);      // MTC 1D planes are U/V, not X/Y

  const double isolWin  = m_isolationWindow.value();
  const int    isolMaxN = m_isolationMaxNeighbors.value();

  for (const auto& m : measurements) {
    if (m.detectorID != detMask) continue;
    const int    layer = m_geoSvc->layerOrdinalOf(m.surface);
    const double z     = m.surface->center(gctx).x();
    if (m.is2D) {
      pts3.push_back({m.localCoord, m.localCoord2, z, 2, layer});
    } else if (m.plane == 0) {
      viewA.push_back({m.localCoord, z, 1, layer, 0});
    } else if (m.plane == 1) {
      viewB.push_back({m.localCoord, z, 1, layer, 0});
    }
  }

  // Per-layer isolation filter on 2D points, carried over from the old seeder:
  // a point with too many same-layer neighbours is shower core, not a track.
  if (isolWin > 0.0 && !pts3.empty()) {
    const double w2 = isolWin * isolWin;
    std::vector<P3> kept;
    kept.reserve(pts3.size());
    for (std::size_t i = 0; i < pts3.size(); ++i) {
      int n = 0;
      for (std::size_t j = 0; j < pts3.size() && n <= isolMaxN; ++j) {
        if (i == j || pts3[j].layer != pts3[i].layer) continue;
        const double dx = pts3[j].x - pts3[i].x, dy = pts3[j].y - pts3[i].y;
        if (dx * dx + dy * dy < w2) ++n;
      }
      if (n <= isolMaxN) kept.push_back(pts3[i]);
    }
    pts3.swap(kept);
  }

  // --- Layer range the windows slide over -----------------------------------
  int loOrd = std::numeric_limits<int>::max(), hiOrd = std::numeric_limits<int>::min();
  auto noteLayer = [&](int l) {
    if (l < 0) return;
    loOrd = std::min(loOrd, l); hiOrd = std::max(hiOrd, l);
  };
  for (const auto& p : pts3)  noteLayer(p.layer);
  for (const auto& p : viewA) noteLayer(p.layer);
  for (const auto& p : viewB) noteLayer(p.layer);
  if (loOrd > hiOrd) return seeds;

  // A seed already found is not sought again in the next (overlapping) window.
  auto isDuplicate = [&](const SeedCandidate& s) {
    for (const auto& e : seeds) {
      const double dz = s.z_start - e.z_start;
      const double dx = s.x - (e.x + e.tx * dz);
      const double dy = s.y - (e.y + e.ty * dz);
      if (std::abs(s.tx - e.tx) < 2.0 * slopeBin &&
          std::abs(s.ty - e.ty) < 2.0 * slopeBin &&
          dx * dx + dy * dy < residWin * residWin) return true;
    }
    return false;
  };

  auto emit = [&](double x0, double y0, double z0, double tx, double ty,
                  int votes, int nLayers) {
    const double mult = (nLayers > 0)
        ? static_cast<double>(votes) / nLayers : 0.0;
    if (mult > maxMult) {
      debug() << "[ACTSSequentialTracker] det=" << detMask
              << " tracklet at (" << x0 << "," << y0 << "," << z0
              << ") -> SHOWER (multiplicity=" << mult << " > " << maxMult
              << "), skipped." << endmsg;
      return;
    }
    SeedCandidate s{x0, y0, z0, tx, ty, votes, mult};
    if (!isDuplicate(s)) seeds.push_back(s);
  };

  for (int wLo = loOrd; wLo <= hiOrd; wLo += stride) {
    const int wHi = wLo + winLayers - 1;

    // ---- 2D-point detectors: y first (field-free), then x on its support ---
    if (!pts3.empty()) {
      std::vector<ViewPoint> vy;
      double zSum = 0.0;
      for (std::size_t i = 0; i < pts3.size(); ++i) {
        const auto& p = pts3[i];
        if (p.layer < wLo || p.layer > wHi) continue;
        vy.push_back({p.y, p.z, p.weight, p.layer, i});
        zSum += p.z;
      }
      if (static_cast<int>(vy.size()) >= minLayers) {
        const double zRef = zSum / vy.size();
        for (const auto& yPk : houghLine(vy, zRef, halfSize, posBin, slopeMax,
                                         slopeBin, minVotes, residWin,
                                         minLayers, maxS)) {
          std::vector<ViewPoint> vx;
          for (std::size_t i : yPk.support) {
            const auto& p = pts3[vy[i].src];
            vx.push_back({p.x, p.z, p.weight, p.layer, vy[i].src});
          }
          for (const auto& xPk : houghLine(vx, zRef, halfSize, posBin, slopeMax,
                                           slopeBin, minVotes, residWin,
                                           minLayers, maxS)) {
            double z0 = std::numeric_limits<double>::max();
            for (std::size_t i : xPk.support) z0 = std::min(z0, vx[i].z);
            emit(xPk.c0 + xPk.t * (z0 - zRef), yPk.c0 + yPk.t * (z0 - zRef),
                 z0, xPk.t, yPk.t, std::min(xPk.votes, yPk.votes),
                 std::min(xPk.nLayers, yPk.nLayers));
          }
        }
      }
    }

    // ---- 1D-strip detectors: the two projections, then combined ------------
    if (!viewA.empty() && !viewB.empty()) {
      std::vector<ViewPoint> va, vb;
      double zSum = 0.0; std::size_t nz = 0;
      for (const auto& p : viewA)
        if (p.layer >= wLo && p.layer <= wHi) { va.push_back(p); zSum += p.z; ++nz; }
      for (const auto& p : viewB)
        if (p.layer >= wLo && p.layer <= wHi) { vb.push_back(p); zSum += p.z; ++nz; }
      if (nz > 0 && static_cast<int>(va.size()) >= minLayers &&
          static_cast<int>(vb.size()) >= minLayers) {
        const double zRef = zSum / nz;
        const auto aPk = houghLine(va, zRef, halfSize, posBin, slopeMax,
                                   slopeBin, minVotes, residWin, minLayers, maxS);
        const auto bPk = houghLine(vb, zRef, halfSize, posBin, slopeMax,
                                   slopeBin, minVotes, residWin, minLayers, maxS);
        // The x<->y (or U<->V) pairing a 1D-strip detector cannot resolve on
        // its own. Ranked by the weaker of the two projections and capped, so
        // a busy event cannot blow the combination up.
        const double tanStereo =
            std::tan(m_mtcStereoAngle.value() * M_PI / 180.0);
        for (const auto& a : aPk) {
          for (const auto& b : bPk) {
            double z0 = std::numeric_limits<double>::max();
            for (std::size_t i : a.support) z0 = std::min(z0, va[i].z);
            for (std::size_t i : b.support) z0 = std::min(z0, vb[i].z);
            const double ca = a.c0 + a.t * (z0 - zRef);
            const double cb = b.c0 + b.t * (z0 - zRef);
            double x0, y0, tx, ty;
            if (stereo) {
              // u = x - y*tan(theta), v = x + y*tan(theta)
              if (std::abs(tanStereo) < 1e-9) continue;
              x0 = 0.5 * (ca + cb);          tx = 0.5 * (a.t + b.t);
              y0 = (cb - ca) / (2.0 * tanStereo);
              ty = (b.t - a.t) / (2.0 * tanStereo);
            } else {
              x0 = ca; y0 = cb; tx = a.t; ty = b.t;
            }
            emit(x0, y0, z0, tx, ty, std::min(a.votes, b.votes),
                 std::min(a.nLayers, b.nLayers));
          }
        }
      }
    }
  }

  std::sort(seeds.begin(), seeds.end(),
            [](const SeedCandidate& a, const SeedCandidate& b) {
              return a.nVotes > b.nVotes;
            });
  if (static_cast<int>(seeds.size()) > maxS) seeds.resize(maxS);
  return seeds;
}

// ---------------------------------------------------------------------------
// initialize()
// ---------------------------------------------------------------------------

StatusCode ACTSSequentialTracker::initialize() {
  try {
    StatusCode sc = Gaudi::Algorithm::initialize();
    if (sc.isFailure()) return sc;

    m_siTargetHandle = std::make_unique<
        k4FWCore::DataHandle<edm4hep::TrackerHit3DCollection>>(
        m_inputSiTarget.value(), Gaudi::DataHandle::Reader, this);
    m_siPadHandle = std::make_unique<
        k4FWCore::DataHandle<edm4hep::TrackerHit3DCollection>>(
        m_inputSiPad.value(), Gaudi::DataHandle::Reader, this);
    m_mtcHandle = std::make_unique<
        k4FWCore::DataHandle<edm4hep::TrackerHit3DCollection>>(
        m_inputMTC.value(), Gaudi::DataHandle::Reader, this);

    m_localHandles[0] = std::make_unique<
        k4FWCore::DataHandle<edm4hep::TrackCollection>>(
        m_outSiTarget.value(), Gaudi::DataHandle::Writer, this);
    m_localHandles[1] = std::make_unique<
        k4FWCore::DataHandle<edm4hep::TrackCollection>>(
        m_outSiPad.value(), Gaudi::DataHandle::Writer, this);
    m_localHandles[2] = std::make_unique<
        k4FWCore::DataHandle<edm4hep::TrackCollection>>(
        m_outMTC.value(), Gaudi::DataHandle::Writer, this);
    m_globalHandle = std::make_unique<
        k4FWCore::DataHandle<edm4hep::TrackCollection>>(
        m_outGlobal.value(), Gaudi::DataHandle::Writer, this);
    m_vertexHandle = std::make_unique<
        k4FWCore::DataHandle<edm4hep::VertexCollection>>(
        m_outVertices.value(), Gaudi::DataHandle::Writer, this);

    m_siTargetBitField = std::make_unique<dd4hep::DDSegmentation::BitFieldCoder>(
        m_siTargetBitFieldStr.value());
    m_mtcBitField = std::make_unique<dd4hep::DDSegmentation::BitFieldCoder>(
        m_mtcBitFieldStr.value());

    if (!m_geoSvc.retrieve().isSuccess()) {
      error() << "[ACTSSequentialTracker] Failed to retrieve ACTSGeoSvc." << endmsg;
      return StatusCode::FAILURE;
    }

    // The SiTarget layer is W, module offset, X sensor, ...: an interaction
    // in the W is, on average, half the W, the offset and half the sensor
    // upstream of the X sensor's centre (SND_compact.xml slice order). The
    // geometry service has loaded the compact by now.
    if (m_vertexFromHits.value()) {
      auto& desc = dd4hep::Detector::getInstance();
      const double w   = desc.constant<double>("SiTarget_WThickness") / dd4hep::mm;
      const double off = desc.constant<double>("SiTarget_module_offset") / dd4hep::mm;
      const double si  = desc.constant<double>("SiTarget_sensor_thickness") / dd4hep::mm;
      m_hitVtxBack = 0.5 * w + off + 0.5 * si;
      m_hitVtxDepthVar = w * w / 12.0;
      info() << "[ACTSSequentialTracker] hit vertex: X sensor -> absorber middle "
             << m_hitVtxBack << " mm" << endmsg;
    }

    // The per-detector surface lists come from the geometry service, which
    // recorded them during the TGeo walk. There is deliberately no local
    // largest-z-gap heuristic here: with 40/20/90 surfaces the MTC
    // inter-station gaps exceed the inter-detector ones and such a heuristic
    // silently mis-partitions the geometry.
    std::size_t nTot = 0;
    for (int det = 0; det < 3; ++det) {
      const auto& sf = m_geoSvc->surfacesOf(det);
      if (sf.empty()) {
        error() << "[ACTSSequentialTracker] Geometry service reports no "
                << "surfaces for detector " << det
                << ". Sequential tracking needs all three." << endmsg;
        return StatusCode::FAILURE;
      }
      nTot += sf.size();
    }
    info() << "[ACTSSequentialTracker] Initialized. Surfaces: SiTarget="
           << m_geoSvc->surfacesOf(0).size()
           << " SiPad=" << m_geoSvc->surfacesOf(1).size()
           << " MTC="   << m_geoSvc->surfacesOf(2).size()
           << " (total " << nTot << " of " << m_geoSvc->allSurfaces().size()
           << ")" << endmsg;

    if (m_minMeasPerSegment.value().size() != 3) {
      error() << "[ACTSSequentialTracker] MinMeasPerSegment must have exactly "
              << "3 entries [SiTarget, SiPad, MTC]." << endmsg;
      return StatusCode::FAILURE;
    }
    if (m_minMeasFracPerSegment.value().size() != 3) {
      error() << "[ACTSSequentialTracker] MinMeasFracPerSegment must have "
              << "exactly 3 entries [SiTarget, SiPad, MTC]." << endmsg;
      return StatusCode::FAILURE;
    }
    // A per-detector override of the wrong size would otherwise be indexed out
    // of bounds; refuse at startup rather than read past the end.
    {
      const std::array<std::pair<const char*, std::size_t>, 9> overrides{{
          {"Chi2CutOffPerDet",      m_chi2CutOffPerDet.value().size()},
          {"NumMeasCutOffPerDet",   m_numMeasCutOffPerDet.value().size()},
          {"SegMaxChi2TightPerDet", m_segMaxChi2TightPerDet.value().size()},
          {"SegMaxChi2LoosePerDet", m_segMaxChi2LoosePerDet.value().size()},
          {"SeedWindowLayersPerDet", m_seedWindowLayersPerDet.value().size()},
          {"SeedWindowStridePerDet", m_seedWindowStridePerDet.value().size()},
          {"SeedResidWindowPerDet",  m_seedResidWindowPerDet.value().size()},
          {"HoughBinSizePerDet",     m_houghBinSizePerDet.value().size()},
          {"SeedSlopeBinPerDet",     m_seedSlopeBinPerDet.value().size()}}};
      for (const auto& [name, sz] : overrides) {
        if (sz != 0 && sz != 3) {
          error() << "[ACTSSequentialTracker] " << name << " must be empty "
                  << "(use the scalar) or have exactly 3 entries "
                  << "[SiTarget, SiPad, MTC]; got " << sz << "." << endmsg;
          return StatusCode::FAILURE;
        }
      }
    }

    info() << "[ACTSSequentialTracker] Layers per detector: SiTarget="
           << m_geoSvc->nLayersOf(0) << " SiPad=" << m_geoSvc->nLayersOf(1)
           << " MTC=" << m_geoSvc->nLayersOf(2) << endmsg;
    // A 0 in MinMeasFracPerSegment silently removes a whole detector from the
    // reconstruction, and "0 = no minimum" is the natural misreading. Say it
    // out loud at INFO so it can never be a surprise in the output.
    {
      static const std::array<const char*, 3> kDetNames{"SiTarget", "SiPad", "MTC"};
      for (int det = 0; det < 3; ++det) {
        if (m_minMeasFracPerSegment.value()[det] <= 0.0) {
          info() << "[ACTSSequentialTracker] " << kDetNames[det]
                 << " tracking is DISABLED (MinMeasFracPerSegment[" << det
                 << "]=0): no segments will be found in it." << endmsg;
        }
      }
    }

    return sc;
  } catch (const std::exception& e) {
    error() << "[ACTSSequentialTracker] Exception in initialize(): "
            << e.what() << endmsg;
    return StatusCode::FAILURE;
  } catch (...) {
    error() << "[ACTSSequentialTracker] Unknown exception in initialize()." << endmsg;
    return StatusCode::FAILURE;
  }
}

// ---------------------------------------------------------------------------
// execute()
// ---------------------------------------------------------------------------

StatusCode ACTSSequentialTracker::execute(const EventContext&) const {
  try {
    const long long evtNum = m_eventCount.fetch_add(1);

    // Create all four collections unconditionally, so downstream always finds
    // them even in an event where nothing was reconstructed.
    std::array<edm4hep::TrackCollection*, 3> localOut{};
    for (int det = 0; det < 3; ++det) localOut[det] = m_localHandles[det]->createAndPut();
    auto* globalOut = m_globalHandle->createAndPut();
    auto* vertexOut = m_vertexHandle->createAndPut();

    const auto& allSurfaces = m_geoSvc->allSurfaces();
    const auto& gctx        = m_geoSvc->geometryContext();

    // =====================================================================
    // PHASE 0 — assemble the measurement pool
    // =====================================================================
    // ONE vector for all three detectors, so a measurement index is globally
    // unique: fingerprints from different detectors are then directly
    // comparable, which is what makes the splice stage's set union trivial.
    std::vector<SeqMeasurement> measurements;

    const auto* stHits = m_siTargetHandle->get();
    if (stHits) {
      for (std::size_t i = 0; i < stHits->size(); ++i) {
        const auto& hit = (*stHits)[i];
        const auto& pos = hit.getPosition();
        const auto& cov = hit.getCovMatrix();
        const uint64_t cellID = hit.getCellID();
        const int layer = static_cast<int>((*m_siTargetBitField)["layer"].value(cellID));
        const int plane = static_cast<int>((*m_siTargetBitField)["plane"].value(cellID));

        const Acts::Surface* surf = m_geoSvc->surfaceByAddress(0, -1, layer, plane);
        if (!surf) {
          warning() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " SiTarget hit " << i << " layer=" << layer
                    << " plane=" << plane << " has no matching surface." << endmsg;
          continue;
        }
        // plane=0 (StripX) measures DD4hep X, plane=1 (StripY) measures Y.
        const double localCoord = (plane == 0) ? pos.x : pos.y;
        const double var        = (plane == 0) ? cov[0] : cov[3];
        measurements.emplace_back(surf, localCoord, 0.0, var, 0.0, false, 0, plane,
                                  hit.getTime(), hit.getEDep(), cellID,
                                  static_cast<int>(i));
      }
    }

    const auto* spHits = m_siPadHandle->get();
    if (spHits) {
      for (std::size_t i = 0; i < spHits->size(); ++i) {
        const auto& hit   = (*spHits)[i];
        const auto& pos   = hit.getPosition();
        const auto& cov   = hit.getCovMatrix();
        const int   layer = hit.getQuality();
        const uint64_t cellID = hit.getCellID();
        const Acts::Surface* surf = m_geoSvc->surfaceByAddress(1, -1, layer, -1);
        if (!surf) {
          warning() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " SiPad hit " << i << " layer=" << layer
                    << " has no matching surface." << endmsg;
          continue;
        }
        measurements.emplace_back(surf, pos.x, pos.y, cov[0], cov[3], true, 1, -1,
                                  hit.getTime(), hit.getEDep(), cellID,
                                  static_cast<int>(i));
      }
    }

    const auto* mtcHits = m_mtcHandle->get();
    if (mtcHits) {
      for (std::size_t i = 0; i < mtcHits->size(); ++i) {
        const auto& hit   = (*mtcHits)[i];
        const auto& pos   = hit.getPosition();
        const auto& cov   = hit.getCovMatrix();
        const int   plane = hit.getQuality();  // 0=U, 1=V, 3=combined 2D
        const uint64_t cellID = hit.getCellID();
        const int station = static_cast<int>((*m_mtcBitField)["station"].value(cellID));
        const int layer   = static_cast<int>((*m_mtcBitField)["layer"].value(cellID));

        const Acts::Surface* surf =
            m_geoSvc->surfaceByAddress(2, station, layer, plane);
        if (!surf) {
          warning() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " MTC hit " << i << " station=" << station
                    << " layer=" << layer << " plane=" << plane
                    << " has no matching surface." << endmsg;
          continue;
        }
        const bool is2D = (plane == 3);
        measurements.emplace_back(surf, pos.x, is2D ? pos.y : 0.0,
                                  cov[0], is2D ? cov[3] : 0.0, is2D, 2, plane,
                                  hit.getTime(), hit.getEDep(), cellID,
                                  static_cast<int>(i));
      }
    }

    if (measurements.empty()) {
      debug() << "[ACTSSequentialTracker] evt=" << evtNum << " no measurements." << endmsg;
      return StatusCode::SUCCESS;
    }

    std::sort(measurements.begin(), measurements.end(),
              [&](const SeqMeasurement& a, const SeqMeasurement& b) {
                return a.surface->center(gctx).x() < b.surface->center(gctx).x();
              });

    // The SiTarget strip planes for the hit vertex (PHASE 4.5), taken BEFORE
    // the purge below: the purge removes exactly the dense hits around the
    // vertex that the hit vertex is built from. Each strip's measured
    // coordinate in ACTS global, as the calibrator places it (X strips:
    // loc0 = -localCoord; Y strips: loc1 = +localCoord), on the global axis
    // that local axis runs along -- checked, not assumed.
    std::array<std::vector<hitvtx::Plane>, 2> hitVtxPlanes;
    std::array<int, 2> hitVtxAxis{-1, -1};
    if (m_vertexFinding.value() && m_vertexFromHits.value()) {
      std::array<std::map<int, hitvtx::Plane>, 2> planes;
      for (const auto& m : measurements) {
        if (m.detectorID != 0 || m.is2D || !m.surface || (m.plane != 0 && m.plane != 1))
          continue;
        const int ord = m_geoSvc->layerOrdinalOf(m.surface);
        if (ord < 0) continue;
        const Acts::Vector2 loc = m.plane == 0 ? Acts::Vector2(-m.localCoord, 0.0)
                                               : Acts::Vector2(0.0, m.localCoord);
        const Acts::Vector3 g = m.surface->localToGlobal(gctx, loc, Acts::Vector3::UnitX());
        if (hitVtxAxis[m.plane] < 0) {
          const Acts::Vector2 step = m.plane == 0 ? Acts::Vector2(1.0, 0.0)
                                                  : Acts::Vector2(0.0, 1.0);
          const Acts::Vector3 d =
              m.surface->localToGlobal(gctx, loc + step, Acts::Vector3::UnitX()) - g;
          hitVtxAxis[m.plane] = std::abs(d.y()) > std::abs(d.z()) ? 1 : 2;
        }
        auto& p = planes[m.plane][ord];
        p.z = m.surface->center(gctx).x();
        p.u.push_back(g[hitVtxAxis[m.plane]]);
      }
      for (int w = 0; w < 2; ++w)
        for (auto& [ord, p] : planes[w]) {
          std::sort(p.u.begin(), p.u.end());
          hitVtxPlanes[w].push_back(std::move(p));
        }
    }

    // =====================================================================
    // PHASE 1 — density purge of the measurement pool (shower cleaning)
    // =====================================================================
    // Per surface, a measurement with more than HitPurgeMaxNeighbors others
    // within HitPurgeWindow is shower-like and is removed BEFORE seeding and
    // fitting — so unlike the seed-level isolation filter, this keeps shower
    // cores out of the fit itself. Per detector, because the physical density
    // scales differ (75 um strips vs 5.5 mm pads vs U/V combinatorics).
    const std::size_t nBeforePurge = measurements.size();
    {
      const auto& purgeWin  = m_hitPurgeWindow.value();
      const auto& purgeMaxN = m_hitPurgeMaxNeighbors.value();
      const bool purgeActive =
          purgeWin.size() == 3 && purgeMaxN.size() == 3 &&
          (purgeWin[0] > 0.0 || purgeWin[1] > 0.0 || purgeWin[2] > 0.0);
      if (purgeActive) {
        std::unordered_map<const Acts::Surface*, std::vector<std::size_t>> bySurf;
        for (std::size_t i = 0; i < measurements.size(); ++i) {
          const int det = measurements[i].detectorID;
          if (det < 0 || det > 2 || purgeWin[det] <= 0.0) continue;
          bySurf[measurements[i].surface].push_back(i);
        }
        std::vector<bool> keep(measurements.size(), true);
        for (const auto& [surf, idxs] : bySurf) {
          const int    det  = measurements[idxs.front()].detectorID;
          const double win  = purgeWin[det];
          const int    maxN = purgeMaxN[det];
          if (static_cast<int>(idxs.size()) <= maxN) continue;
          for (std::size_t i : idxs) {
            const auto& a = measurements[i];
            int n = 0;
            for (std::size_t j : idxs) {
              if (j == i) continue;
              const auto& b = measurements[j];
              const double d = a.is2D
                  ? std::hypot(a.localCoord - b.localCoord,
                               a.localCoord2 - b.localCoord2)
                  : std::abs(a.localCoord - b.localCoord);
              if (d < win && ++n > maxN) break;
            }
            if (n > maxN) keep[i] = false;
          }
          if (m_hitPurgeMaskBorder.value()) {
            // One pass: a survivor within `win` of any core hit goes too.
            // Borders do not propagate (no chaining), so an isolated track
            // hit two windows away from the blob is untouched.
            std::vector<std::size_t> core;
            for (std::size_t i : idxs) if (!keep[i]) core.push_back(i);
            if (core.empty()) continue;
            for (std::size_t i : idxs) {
              if (!keep[i]) continue;
              const auto& a = measurements[i];
              for (std::size_t j : core) {
                const auto& b = measurements[j];
                const double d = a.is2D
                    ? std::hypot(a.localCoord - b.localCoord,
                                 a.localCoord2 - b.localCoord2)
                    : std::abs(a.localCoord - b.localCoord);
                if (d < win) { keep[i] = false; break; }
              }
            }
          }
        }
        std::vector<SeqMeasurement> purged;
        purged.reserve(measurements.size());
        for (std::size_t i = 0; i < measurements.size(); ++i)
          if (keep[i]) purged.push_back(measurements[i]);
        measurements.swap(purged);
        if (measurements.empty()) {
          debug() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " all measurements purged as shower-like." << endmsg;
          return StatusCode::SUCCESS;
        }
      }
    }

    debug() << "[ACTSSequentialTracker] evt=" << evtNum
            << " SiTarget=" << (stHits  ? stHits->size()  : 0)
            << " SiPad="    << (spHits  ? spHits->size()  : 0)
            << " MTC="      << (mtcHits ? mtcHits->size() : 0)
            << " measurements=" << measurements.size()
            << " (purged " << (nBeforePurge - measurements.size()) << ")" << endmsg;

    // =====================================================================
    // PHASE 1.5 — event topology scan
    // =====================================================================
    // Where does the activity actually BEGIN in each detector this event? The
    // fit criteria are derived from that instead of assuming a vertex at the
    // front of the detector. That assumption held for the PG samples this
    // tracker was tuned on and does not hold for GENIE, whose vertices are
    // spread over the full instrumented depth: a real track often starts in
    // the middle of a detector, and the detectors upstream of it see nothing
    // at all.
    struct DetTopology {
      int  nHits        = 0;
      int  entryLayer   = -1;  // layer ordinal; -1 = no entry point this event
      int  exitLayer    = -1;
      int  entrySurfIdx = 0;   // index into surfacesOf(det) where entryLayer starts
      bool active       = false;
    };
    std::array<DetTopology, 3> topo{};
    {
      // std::map keeps the ordinals ascending, which is beam order, so the
      // first qualifying layer found is the entry point and the last is the exit.
      std::array<std::map<int, int>, 3> hitsPerLayer;
      for (const auto& m : measurements) {
        const int det = m.detectorID;
        if (det < 0 || det > 2) continue;
        const int ord = m_geoSvc->layerOrdinalOf(m.surface);
        if (ord < 0) continue;
        ++topo[det].nHits;
        ++hitsPerLayer[det][ord];
      }

      const int minLayerHits = std::max(1, m_entryPointMinHits.value());
      for (int det = 0; det < 3; ++det) {
        for (const auto& [ord, n] : hitsPerLayer[det]) {
          if (n < minLayerHits) continue;
          if (topo[det].entryLayer < 0) topo[det].entryLayer = ord;
          topo[det].exitLayer = ord;
        }

        const auto& detSurfaces = m_geoSvc->surfacesOf(det);
        if (topo[det].entryLayer >= 0) {
          // Ordinals were assigned in beam order and surfacesOf() is in beam
          // order, so the first surface reaching the entry ordinal is where the
          // navigator should start.
          for (std::size_t i = 0; i < detSurfaces.size(); ++i) {
            if (m_geoSvc->layerOrdinalOf(detSurfaces[i]) >= topo[det].entryLayer) {
              topo[det].entrySurfIdx = static_cast<int>(i);
              break;
            }
          }
        }

        // Two independent bypasses. Static: the pipeline turned this detector
        // off. Dynamic: nothing to fit here this event — no hits at all, or
        // fewer than a segment could ever need. The dynamic one is what makes
        // a shower starting inside the MTC skip SiTarget and SiPad by itself,
        // with nothing configured. Compared in MEASUREMENTS, not layers: one
        // SiTarget layer yields up to two (StripX + StripY), so a layer count
        // would wrongly disable a track entering near the detector's end.
        const double frac    = m_minMeasFracPerSegment.value()[det];
        int          minMeas = m_minMeasPerSegment.value()[det];
        // Same cap as the segment acceptance, applied at the event's entry
        // layer: a detector the track only clips at its downstream end must
        // not be bypassed for holding fewer hits than a full crossing would.
        if (m_scaleMinMeasByDepth.value() && topo[det].entryLayer >= 0) {
          const int avail = m_geoSvc->nLayersOf(det) - topo[det].entryLayer;
          minMeas = std::max(1, std::min(minMeas, avail));
        }
        topo[det].active = (frac > 0.0) && (topo[det].entryLayer >= 0) &&
                           (topo[det].nHits >= minMeas) && !detSurfaces.empty();
      }

      debug() << "[ACTSSequentialTracker] evt=" << evtNum << " topology:"
              << " SiTarget[hits=" << topo[0].nHits << " layers="
              << topo[0].entryLayer << ".." << topo[0].exitLayer
              << " of " << m_geoSvc->nLayersOf(0)
              << " active=" << topo[0].active << "]"
              << " SiPad[hits=" << topo[1].nHits << " layers="
              << topo[1].entryLayer << ".." << topo[1].exitLayer
              << " of " << m_geoSvc->nLayersOf(1)
              << " active=" << topo[1].active << "]"
              << " MTC[hits=" << topo[2].nHits << " layers="
              << topo[2].entryLayer << ".." << topo[2].exitLayer
              << " of " << m_geoSvc->nLayersOf(2)
              << " active=" << topo[2].active << "]" << endmsg;
    }

    // =====================================================================
    // Shared fitting infrastructure (once per event)
    // =====================================================================
    std::shared_ptr<Acts::MagneticFieldProvider> bField;
    {
      const auto& ironRanges = m_ironFieldRanges.value();
      if (!ironRanges.empty() && ironRanges.size() % 7 == 0) {
        std::vector<SeqIronSlabBField::Slab> slabs;
        slabs.reserve(ironRanges.size() / 7);
        for (std::size_t i = 0; i < ironRanges.size(); i += 7) {
          slabs.push_back({ironRanges[i+0] * Acts::UnitConstants::mm,
                           ironRanges[i+1] * Acts::UnitConstants::mm,
                           ironRanges[i+2] * Acts::UnitConstants::mm,
                           ironRanges[i+3] * Acts::UnitConstants::mm,
                           ironRanges[i+4] * Acts::UnitConstants::mm,
                           ironRanges[i+5] * Acts::UnitConstants::mm,
                           ironRanges[i+6] * Acts::UnitConstants::T});
        }
        bField = std::make_shared<SeqIronSlabBField>(std::move(slabs));
      } else {
        bField = std::make_shared<Acts::ConstantBField>(
            Acts::Vector3(m_bFieldX.value() * Acts::UnitConstants::T,
                          m_bFieldY.value() * Acts::UnitConstants::T,
                          m_bFieldZ.value() * Acts::UnitConstants::T));
      }
    }

    SeqCalibrator calibrator;
    calibrator.meas = &measurements;

    Acts::GainMatrixUpdater  gainMatrixUpdater;
    Acts::GainMatrixSmoother kfSmoother;
    SeqSurfaceAccessor kfSurfaceAccessor;
    kfSurfaceAccessor.meas = &measurements;

    Acts::KalmanFitterExtensions<Acts::VectorMultiTrajectory> kfExtensions;
    kfExtensions.calibrator.template connect<&SeqCalibrator::operator()>(&calibrator);
    kfExtensions.updater
        .connect<&Acts::GainMatrixUpdater::operator()<Acts::VectorMultiTrajectory>>(
            &gainMatrixUpdater);
    kfExtensions.smoother
        .connect<&Acts::GainMatrixSmoother::operator()<Acts::VectorMultiTrajectory>>(
            &kfSmoother);
    kfExtensions.surfaceAccessor
        .connect<&SeqSurfaceAccessor::operator()>(&kfSurfaceAccessor);

    // One KF for the whole event: the surface sequence is a fit() argument, so
    // the same fitter serves the per-detector segment refits (that detector's
    // surfaces) and the combined refit of a spliced chain (all surfaces).
    SeqStepper kfStepper(bField);
    Acts::DirectNavigator kfNavigator;
    SeqKFPropagator kfPropagator(std::move(kfStepper), std::move(kfNavigator));
    SeqKF kf(std::move(kfPropagator),
             Acts::getDefaultLogger("SeqKF", static_cast<Acts::Logging::Level>(m_actsLogLevel.value())));

    Acts::PropagatorPlainOptions pOptions(gctx, m_mctx);
    pOptions.direction = Acts::Direction::Forward();
    pOptions.stepping.maxStepSize = m_maxStepSize.value();
    pOptions.maxSteps = static_cast<std::size_t>(m_maxPropSteps.value());

    Acts::KalmanFitterOptions<Acts::VectorMultiTrajectory> kfOptions(
        gctx, m_mctx, std::cref(m_cctx), kfExtensions, pOptions);

    // One track container for the whole event; only selected indices are written.
    auto trackBackend = std::make_shared<Acts::VectorTrackContainer>();
    auto trajBackend  = std::make_shared<Acts::VectorMultiTrajectory>();
    SeqTrackContainer tracks(trackBackend, trajBackend);

    // Seed covariance — see the SeedVar* properties for why this is not simply
    // "as loose as possible".
    Acts::BoundSquareMatrix seedCov = Acts::BoundSquareMatrix::Zero();
    seedCov(Acts::eBoundLoc0,   Acts::eBoundLoc0)   = m_seedVarLoc.value();
    seedCov(Acts::eBoundLoc1,   Acts::eBoundLoc1)   = m_seedVarLoc.value();
    seedCov(Acts::eBoundPhi,    Acts::eBoundPhi)    = m_seedVarAngle.value();
    seedCov(Acts::eBoundTheta,  Acts::eBoundTheta)  = m_seedVarAngle.value();
    seedCov(Acts::eBoundQOverP, Acts::eBoundQOverP) = m_seedVarQOverP.value();
    seedCov(Acts::eBoundTime,   Acts::eBoundTime)   = 1e9;

    // The refits, in contrast, must stay measurement-dominated: their starting
    // parameters come from a fit that already used these hits, so a tight prior
    // there would double-count the information.
    Acts::BoundSquareMatrix refitCov = Acts::BoundSquareMatrix::Zero();
    refitCov(Acts::eBoundLoc0,   Acts::eBoundLoc0)   = 1e2;
    refitCov(Acts::eBoundLoc1,   Acts::eBoundLoc1)   = 1e2;
    refitCov(Acts::eBoundPhi,    Acts::eBoundPhi)    = 1.0;
    refitCov(Acts::eBoundTheta,  Acts::eBoundTheta)  = 1.0;
    refitCov(Acts::eBoundQOverP, Acts::eBoundQOverP) = 0.04;
    refitCov(Acts::eBoundTime,   Acts::eBoundTime)   = 1e9;

    const double seedQoverP =
        -1.0 / (m_seedMomentum.value() * Acts::UnitConstants::GeV);

    // ---- Shared little helpers ---------------------------------------------
    auto chi2NdfOf = [&](const auto& track) -> double {
      const int ndf = std::max(1, static_cast<int>(track.nDoF()) - kHelixParams);
      return track.chi2() / static_cast<double>(ndf);
    };

    // TrackStateCreator sets MeasurementFlag on outlier states too, so outliers
    // must be excluded explicitly: they are not part of the fit and must never
    // reach a frozen-hit refit.
    auto fingerprintOf = [](const auto& track) -> std::set<std::size_t> {
      std::set<std::size_t> fp;
      for (const auto& ts : track.trackStatesReversed()) {
        if (ts.typeFlags().test(Acts::TrackStateFlag::MeasurementFlag) &&
            !ts.typeFlags().test(Acts::TrackStateFlag::OutlierFlag) &&
            ts.hasUncalibratedSourceLink()) {
          fp.insert(ts.getUncalibratedSourceLink().template get<SeqSourceLink>().index);
        }
      }
      return fp;
    };

    // Fitted states at the two ends of a track, in ACTS global coordinates.
    // Ordered by beam (ACTS x), so `first` is upstream and `second` downstream
    // regardless of the order ACTS happens to store the states in.
    // A state can report hasSmoothed() with the component allocated but never
    // written (seen with valgrind; on GENIE entry 1907 a smoothed front state
    // read loc0 = 1e17 with a negative covariance). Fed to a CKF as its start,
    // that crashes ACTS in TrackStateProxy::previous; fed to a refit, it is
    // a silent bad start. So every consumer of a state's parameters takes
    // them through this check, smoothed first, then filtered.
    auto saneParams = [](const Acts::BoundVector& bv,
                         const Acts::BoundSquareMatrix& cov) {
      if (!bv.allFinite() || !cov.allFinite()) return false;
      if (std::abs(bv[Acts::eBoundLoc0]) > 1e5 ||
          std::abs(bv[Acts::eBoundLoc1]) > 1e5) return false;
      const double th = bv[Acts::eBoundTheta];
      if (!(th > 0.0 && th < M_PI)) return false;
      if (std::abs(bv[Acts::eBoundQOverP]) > 1e3) return false;
      for (int i = 0; i < Acts::eBoundTime; ++i)
        if (!(cov(i, i) > 0.0)) return false;
      return true;
    };
    // Smoothed if sane, else filtered if sane, else nothing.
    auto stateParams = [&](const auto& ts)
        -> std::optional<std::pair<Acts::BoundVector, Acts::BoundSquareMatrix>> {
      if (ts.hasSmoothed()) {
        Acts::BoundVector bv = ts.smoothed();
        Acts::BoundSquareMatrix c = ts.smoothedCovariance();
        if (saneParams(bv, c)) return std::make_pair(bv, c);
      }
      if (ts.hasFiltered()) {
        Acts::BoundVector bv = ts.filtered();
        Acts::BoundSquareMatrix c = ts.filteredCovariance();
        if (saneParams(bv, c)) return std::make_pair(bv, c);
      }
      return std::nullopt;
    };

    auto endStatesOf = [&](const auto& track)
        -> std::optional<std::pair<SeqEndState, SeqEndState>> {
      std::vector<std::pair<double, SeqEndState>> states;
      for (const auto& ts : track.trackStatesReversed()) {
        if (!ts.typeFlags().test(Acts::TrackStateFlag::MeasurementFlag)) continue;
        if (ts.typeFlags().test(Acts::TrackStateFlag::OutlierFlag)) continue;
        const auto sp = stateParams(ts);
        if (!sp) continue;
        const Acts::BoundVector bv = sp->first;
        const double phi = bv[Acts::eBoundPhi], theta = bv[Acts::eBoundTheta];
        Acts::Vector3 dir(std::sin(theta) * std::cos(phi),
                          std::sin(theta) * std::sin(phi),
                          std::cos(theta));
        const auto& surf = ts.referenceSurface();
        Acts::Vector3 pos = surf.localToGlobal(
            gctx, Acts::Vector2(bv[Acts::eBoundLoc0], bv[Acts::eBoundLoc1]), dir);
        states.push_back({pos.x(), SeqEndState{pos, dir, bv[Acts::eBoundQOverP], &surf}});
      }
      if (states.empty()) return std::nullopt;
      std::sort(states.begin(), states.end(),
                [](const auto& a, const auto& b) { return a.first < b.first; });
      return std::make_pair(states.front().second, states.back().second);
    };

    // Straight-line back-extrapolation of an end state onto a surface, as
    // BoundTrackParameters at the loose seed covariance. Used both to re-seed a
    // CKF pass and to start a refit.
    auto paramsAtSurface = [&](const SeqEndState& st, const Acts::Surface* target,
                               const Acts::BoundSquareMatrix& cov)
        -> std::optional<Acts::BoundTrackParameters> {
      if (target == nullptr || std::abs(st.dir.x()) < 1e-6) return std::nullopt;
      const double xT = target->center(gctx).x();
      Acts::Vector3 pos = st.pos + st.dir * ((xT - st.pos.x()) / st.dir.x());
      Acts::Vector4 pos4(pos.x(), pos.y(), pos.z(), 0.0);
      // q/p is unmeasured in the field-free silicon and can drift there (a
      // refit start of q/p = -100, i.e. 10 MeV, was seen). Harmless without
      // energy loss; with it, such a start ranges out in the first tungsten
      // and the propagation fails. No muon worth tracking is below 0.5 GeV.
      constexpr double kMaxAbsQoP = 1.0 / (0.5 * Acts::UnitConstants::GeV);
      const double qop = (std::abs(st.qOverP) > kMaxAbsQoP)
                             ? std::copysign(kMaxAbsQoP, st.qOverP)
                             : st.qOverP;
      auto res = Acts::BoundTrackParameters::create(
          gctx, target->getSharedPtr(), pos4, st.dir, qop, cov,
          Acts::ParticleHypothesis::muon());
      if (!res.ok()) return std::nullopt;
      return *res;
    };

    // Frozen-hit Kalman refit over a given surface sequence. `fp` is the hit
    // set; nothing is re-selected. Returns the new track index on success.
    auto refit = [&](const std::set<std::size_t>& fp,
                     const Acts::BoundTrackParameters& start,
                     const std::vector<const Acts::Surface*>& surfaces)
        -> std::optional<Acts::TrackIndexType> {
      if (fp.size() < 3) return std::nullopt;
      std::vector<Acts::SourceLink> fitSLinks;
      fitSLinks.reserve(fp.size());
      for (std::size_t mIdx : fp) {
        SeqSourceLink ssl;
        ssl.index = mIdx;
        ssl.setGeometryId(measurements[mIdx].surface->geometryId());
        fitSLinks.emplace_back(ssl);
      }
      auto res = kf.fit(fitSLinks.begin(), fitSLinks.end(), start, kfOptions,
                        surfaces, tracks);
      if (!res.ok()) return std::nullopt;
      if ((*res).nMeasurements() < 3) return std::nullopt;
      return (*res).index();
    };

    // Fitted parameters carried UPSTREAM through the material, gaining the
    // energy the fit's own model says the muon lost there (mean Bethe +
    // radiative; multiple scattering only grows the covariance). Used to give
    // a spliced chain the MTC-measured momentum where the momentum is not
    // measured: as the combined refit's start, and for AtFirstHit.
    using SeqBackProp = Acts::Propagator<SeqStepper, Acts::DirectNavigator>;
    SeqBackProp backProp{SeqStepper(bField), Acts::DirectNavigator{}};
    auto backPropagate = [&](const Acts::BoundTrackParameters& from,
                             const Acts::Surface& target)
        -> std::optional<Acts::BoundTrackParameters> {
      const double xT = target.center(gctx).x();
      const double xF = from.referenceSurface().center(gctx).x();
      std::vector<const Acts::Surface*> seq;
      for (const auto* sf : allSurfaces) {
        const double x = sf->center(gctx).x();
        if (x >= xT - 1e-3 && x <= xF + 1e-3) seq.push_back(sf);
      }
      SeqBackProp::Options<Acts::ActorList<Acts::MaterialInteractor>> bo(
          gctx, m_mctx);
      bo.direction = Acts::Direction::Backward();
      bo.navigation.surfaces = seq;
      bo.maxSteps  = static_cast<std::size_t>(m_maxPropSteps.value());
      bo.stepping.maxStepSize = m_maxStepSize.value();
      auto& mi = bo.actorList.template get<Acts::MaterialInteractor>();
      mi.multipleScattering = true;
      mi.energyLoss         = true;
      auto res = backProp.propagate(from, target, bo);
      if (!res.ok() || !res->endParameters) return std::nullopt;
      return *res->endParameters;
    };

    // Fitted parameters (smoothed, else filtered) at a track's most upstream
    // or most downstream measurement.
    auto endParamsOf = [&](Acts::TrackIndexType idx, bool upstream)
        -> std::optional<Acts::BoundTrackParameters> {
      std::optional<Acts::BoundTrackParameters> best;
      double bestX = 0.0;
      for (const auto& ts : tracks.getTrack(idx).trackStatesReversed()) {
        if (!ts.typeFlags().test(Acts::TrackStateFlag::MeasurementFlag)) continue;
        if (ts.typeFlags().test(Acts::TrackStateFlag::OutlierFlag)) continue;
        const double x = ts.referenceSurface().center(gctx).x();
        if (best && (upstream ? x >= bestX : x <= bestX)) continue;
        const auto sp = stateParams(ts);
        if (!sp) continue;
        best.emplace(ts.referenceSurface().getSharedPtr(), sp->first, sp->second,
                     Acts::ParticleHypothesis::muon());
        bestX = x;
      }
      return best;
    };
    auto frontParamsOf = [&](Acts::TrackIndexType idx) {
      return endParamsOf(idx, true);
    };

    // =====================================================================
    // PHASE 2 — per-detector segment finding, two iterations each
    // =====================================================================
    std::vector<SeqSegment> segments;

    for (int det = 0; det < 3; ++det) {
      const auto& allDetSurfaces = m_geoSvc->surfacesOf(det);
      if (allDetSurfaces.empty()) continue;

      if (!topo[det].active) {
        debug() << "[ACTSSequentialTracker] evt=" << evtNum << " det=" << det
                << " skipped: hits=" << topo[det].nHits
                << " entryLayer=" << topo[det].entryLayer
                << " frac=" << m_minMeasFracPerSegment.value()[det] << endmsg;
        continue;
      }

      // The detector as this event sees it: everything from the entry layer
      // downstream. Trimming the head off is what stops the CKF from starting
      // on a surface the track never crossed and dragging a tail of holes
      // behind its first real hit.
      const std::vector<const Acts::Surface*> detSurfaces(
          allDetSurfaces.begin() + topo[det].entrySurfIdx, allDetSurfaces.end());

      // Global indices of this detector's measurements, minus the ones already
      // taken by an accepted segment of the same detector.
      std::set<std::size_t> used;
      const int    minMeas = m_minMeasPerSegment.value()[det];
      const double minFrac = m_minMeasFracPerSegment.value()[det];

      // Per-detector override, falling back to the scalar when the vector is
      // empty (validated to be size 3 or empty at initialize()).
      auto perDet = [det](const auto& vec, auto scalar) {
        return vec.empty() ? scalar : vec[det];
      };
      const double chi2CutBase   = perDet(m_chi2CutOffPerDet.value(),
                                          m_chi2CutOff.value());
      const double segChi2Tight  = perDet(m_segMaxChi2TightPerDet.value(),
                                          m_segMaxChi2Tight.value());
      const double segChi2Loose  = perDet(m_segMaxChi2LoosePerDet.value(),
                                          m_segMaxChi2Loose.value());
      const int    numMeasCut    = perDet(m_numMeasCutOffPerDet.value(),
                                          m_numMeasCutOff.value());

      // See ScaleMinMeasByDepth. `firstLayer` is where the thing being judged
      // begins; the cap is the layer count still ahead of it. Never raises the
      // floor, and never drops below 1.
      auto effMinMeas = [&](int firstLayer) {
        if (!m_scaleMinMeasByDepth.value() || firstLayer < 0) return minMeas;
        const int avail = m_geoSvc->nLayersOf(det) - firstLayer;
        return std::max(1, std::min(minMeas, avail));
      };

      // ---- Projective pass (1D X/Y strip detector) ------------------------
      if (det == 0 && m_projective.value()) {
        auto perDetS = [](const auto& vec, auto scalar) {
          return vec.empty() ? scalar : vec[0];
        };
        ProjConfig pc;
        pc.winLayers = perDetS(m_seedWindowLayersPerDet.value(), m_seedWindowLayers.value());
        pc.stride    = perDetS(m_seedWindowStridePerDet.value(), m_seedWindowStride.value());
        pc.residWin  = perDetS(m_seedResidWindowPerDet.value(), m_seedResidWindow.value());
        pc.posBin    = perDetS(m_houghBinSizePerDet.value(), m_houghBinSize.value());
        pc.slopeBin  = perDetS(m_seedSlopeBinPerDet.value(), m_seedSlopeBin.value());
        pc.slopeMax  = m_seedSlopeMax.value();
        pc.halfSize  = m_houghHalfSize.value();
        pc.minVotes  = m_houghMinVotes.value();
        pc.minLayersSeed = std::max(2, m_seedMinLayers.value());
        pc.maxPeaks  = m_projMaxPeaks.value();
        pc.roadMin   = m_projRoadMin.value();
        pc.roadSlope = m_projRoadSlope.value();
        pc.headRoadMin   = m_projHeadRoadMin.value();
        pc.headRoadSlope = m_projHeadRoadSlope.value();
        pc.headFitPoints = m_projHeadFitPoints.value();
        pc.headMaxHoles  = m_projHeadMaxHoles.value();
        pc.headRewalk    = m_projHeadRewalk.value();
        pc.vertexHeadLayers = m_projVertexHeadLayers.value();
        pc.maxHoles  = m_projMaxHoles.value();
        pc.minLayers = m_projMinLayers.value();
        pc.fitPoints = m_projFitPoints.value();
        pc.pairMinOverlap   = m_projPairMinOverlap.value();
        pc.pairShareOverlap = m_projPairShareOverlap.value();
        pc.pairMaxStartGap  = m_projPairMaxStartGap.value();
        pc.padLayers = m_projPadLayers.value();
        pc.padWindow = m_projPadWindow.value();
        pc.padWeight = m_projPadWeight.value();
        pc.dedxWeight = m_projDedxWeight.value();

        std::vector<ProjHit> phits;
        std::vector<ProjPadPoint> pads;
        for (std::size_t i = 0; i < measurements.size(); ++i) {
          const auto& m = measurements[i];
          if (m.detectorID == 1 && m.is2D) {
            pads.push_back({m.localCoord, m.localCoord2, m.surface->center(gctx).x()});
          } else if (m.detectorID == 0 && !m.is2D && (m.plane == 0 || m.plane == 1)) {
            const int ord = m_geoSvc->layerOrdinalOf(m.surface);
            if (ord < 0) continue;
            phits.push_back({m.localCoord, m.surface->center(gctx).x(), ord, m.plane, i,
                             static_cast<double>(m.eDep)});
          }
        }
        const auto cands = projectiveCandidates(phits, pads, m_geoSvc->nLayersOf(0), pc);

        int nAcc = 0;
        for (const auto& cd : cands) {
          std::set<std::size_t> fp(cd.mis.begin(), cd.mis.end());
          if (fp.size() < 3) continue;
          const Acts::Surface* sfFront = nullptr;
          for (std::size_t mIdx : fp) {
            const auto* sf = measurements[mIdx].surface;
            if (sfFront == nullptr || sf->center(gctx).x() < sfFront->center(gctx).x())
              sfFront = sf;
          }
          const double zF = sfFront->center(gctx).x();
          // DD4hep (x, y, z=beam) -> ACTS (beam, dd_y, dd_x), as for a seed.
          Acts::Vector4 pos4;
          pos4[Acts::ePos0] = zF;
          pos4[Acts::ePos1] = cd.y0 + cd.ty * (zF - cd.z0);
          pos4[Acts::ePos2] = cd.x0 + cd.tx * (zF - cd.z0);
          pos4[Acts::eTime] = 0.0;
          Acts::Vector3 dir(1.0, cd.ty, cd.tx);
          dir.normalize();
          // The detector has no field, so q/p is not measured by curvature and
          // the KF's scattering model rests on an assumed momentum. At the
          // 3 GeV prior a 0.5-1 GeV hadron scatters several times more per
          // tungsten plate than the fit allows and is rejected on chi2. With
          // ProjMomentumScan the pair is fitted at each hypothesis and the one
          // whose chi2/ndf is closest to 1 is kept: a multiple-scattering
          // momentum estimate, taken from the material model ACTS already has.
          auto fitAt = [&](double qop)
              -> std::optional<std::pair<Acts::TrackIndexType, double>> {
            auto start = Acts::BoundTrackParameters::create(
                gctx, sfFront->getSharedPtr(), pos4, dir, qop, refitCov,
                Acts::ParticleHypothesis::muon());
            if (!start.ok()) return std::nullopt;
            auto r = refit(fp, *start, detSurfaces);
            if (!r) return std::nullopt;
            // Once more from the refit's own smoothed front state.
            if (auto e2 = endStatesOf(tracks.getTrack(*r)))
              if (auto s2 = paramsAtSurface(e2->first, sfFront, refitCov))
                if (auto r2 = refit(fp, *s2, detSurfaces)) r = r2;
            return std::make_pair(*r, chi2NdfOf(tracks.getTrack(*r)));
          };
          std::optional<Acts::TrackIndexType> rIdx;
          double bestDev = std::numeric_limits<double>::max();
          std::vector<double> hyps = m_projMomentumScan.value();
          if (hyps.empty()) hyps.push_back(m_seedMomentum.value());
          for (double pGeV : hyps) {
            auto r = fitAt(-1.0 / (pGeV * Acts::UnitConstants::GeV));
            if (!r) continue;
            const double dev = std::abs(std::log(std::max(r->second, 1e-6)));
            if (dev < bestDev) { bestDev = dev; rIdx = r->first; }
          }
          if (!rIdx) {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " projective pair (" << fp.size() << " hits): refit failed" << endmsg;
            continue;
          }
          // The road is far wider than a strip's resolution (it has to follow
          // scattering), so it can pick up a neighbour's strip, a delta ray
          // or a shower hit where the particle's own is missing. Drop the
          // worst measurement while it is above ProjOutlierChi2, up to a
          // third of the hits, refitting each time.
          const std::size_t maxDrop = fp.size() / 3;
          for (std::size_t nDrop = 0; nDrop < maxDrop; ++nDrop) {
            double worst = m_projOutlierChi2.value();
            std::optional<std::size_t> worstIdx;
            for (const auto& ts : tracks.getTrack(*rIdx).trackStatesReversed()) {
              if (!ts.typeFlags().test(Acts::TrackStateFlag::MeasurementFlag)) continue;
              if (!ts.hasUncalibratedSourceLink()) continue;
              if (ts.chi2() > worst) {
                worst = ts.chi2();
                worstIdx = ts.getUncalibratedSourceLink().template get<SeqSourceLink>().index;
              }
            }
            if (!worstIdx) break;
            fp.erase(*worstIdx);
            auto ends0 = endStatesOf(tracks.getTrack(*rIdx));
            if (!ends0) break;
            const Acts::Surface* sfF = nullptr;
            for (std::size_t mIdx : fp) {
              const auto* sf = measurements[mIdx].surface;
              if (sfF == nullptr || sf->center(gctx).x() < sfF->center(gctx).x()) sfF = sf;
            }
            auto s3 = paramsAtSurface(ends0->first, sfF, refitCov);
            if (!s3) break;
            auto r3 = refit(fp, *s3, detSurfaces);
            if (!r3) break;
            rIdx = r3;
          }
          // The hypothesis was chosen with the outliers in; choose again.
          if (hyps.size() > 1) {
            bestDev = std::numeric_limits<double>::max();
            for (double pGeV : hyps) {
              auto r = fitAt(-1.0 / (pGeV * Acts::UnitConstants::GeV));
              if (!r) continue;
              const double dev = std::abs(std::log(std::max(r->second, 1e-6)));
              if (dev < bestDev) { bestDev = dev; rIdx = r->first; }
            }
          }

          auto trk = tracks.getTrack(*rIdx);
          const int    ndf   = std::max(1, static_cast<int>(trk.nDoF()) - kHelixParams);
          const double c2n   = trk.chi2() / static_cast<double>(ndf);
          const int    nMeas = static_cast<int>(trk.nMeasurements());
          auto tfp = fingerprintOf(trk);
          std::set<int> segLayers;
          for (std::size_t mIdx : tfp) {
            const int ord = m_geoSvc->layerOrdinalOf(measurements[mIdx].surface);
            if (ord >= 0) segLayers.insert(ord);
          }
          const int segSpan = segLayers.empty()
              ? 0 : (*segLayers.rbegin() - *segLayers.begin() + 1);
          const double completeness = segSpan > 0
              ? static_cast<double>(segLayers.size()) / segSpan : 1.0;
          const int minMeasHere = effMinMeas(segLayers.empty() ? -1 : *segLayers.begin());
          if (nMeas < minMeasHere || c2n > segChi2Loose || completeness < minFrac) {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " projective pair rejected: nMeas=" << nMeas << " (min "
                    << minMeasHere << ") chi2/ndf=" << c2n << " (max " << segChi2Loose
                    << ") completeness=" << completeness << " overlap=" << cd.overlap
                    << " pad=" << cd.padLayers << endmsg;
            continue;
          }
          auto ends = endStatesOf(trk);
          if (!ends) continue;
          SeqSegment seg;
          seg.det   = det;
          seg.iteration = 0;
          seg.idx   = *rIdx;
          seg.fp    = std::move(tfp);
          seg.chi2  = trk.chi2();
          seg.ndf   = ndf;
          seg.front = ends->first;
          seg.back  = ends->second;
          seg.seedX = cd.x0;
          seg.seedY = cd.y0;
          used.insert(seg.fp.begin(), seg.fp.end());
          segments.push_back(std::move(seg));
          ++nAcc;
        }
        debug() << "[ACTSSequentialTracker] evt=" << evtNum << " projective: "
                << phits.size() << " strips, " << cands.size() << " pairs, "
                << nAcc << " segments" << endmsg;
        if (!m_projCKFFallback.value()) continue;
      }

      for (int iteration = 0; iteration < 2; ++iteration) {
        const double chi2Cut = (iteration == 0)
            ? chi2CutBase
            : chi2CutBase * m_looseChi2Scale.value();
        const double segMaxChi2 = (iteration == 0)
            ? segChi2Tight
            : segChi2Loose;

        // Remaining pool of this detector, as a standalone vector for the
        // seeder, plus the source links the CKF may use.
        std::vector<SeqMeasurement> pool;
        std::vector<Acts::SourceLink> slinks;
        for (std::size_t i = 0; i < measurements.size(); ++i) {
          if (measurements[i].detectorID != det) continue;
          if (used.count(i)) continue;
          pool.push_back(measurements[i]);
          SeqSourceLink ssl;
          ssl.index = i;
          ssl.setGeometryId(measurements[i].surface->geometryId());
          slinks.push_back(Acts::SourceLink(ssl));
        }
        if (static_cast<int>(pool.size()) < minMeas) {
          debug() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " det=" << det << " iter=" << iteration
                  << " pool=" << pool.size() << " below MinMeasPerSegment="
                  << minMeas << ", stopping this detector." << endmsg;
          break;
        }

        std::sort(slinks.begin(), slinks.end(),
                  [](const Acts::SourceLink& a, const Acts::SourceLink& b) {
                    return a.get<SeqSourceLink>().geometryId() <
                           b.get<SeqSourceLink>().geometryId();
                  });

        auto seeds = findSeeds(pool, measurements, gctx, det);
        if (seeds.empty()) {
          // Logged because this, not a rejected fit, is the most common way a
          // GENIE event ends up with no segment: it used to be a bare
          // `continue` and the detector then produced no output line at all,
          // which made the dominant failure mode invisible in the logs.
          debug() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " det=" << det << " iter=" << iteration
                  << " pool=" << pool.size()
                  << ": seeder found no tracklet, detector yields nothing."
                  << endmsg;
          continue;
        }

        // ---- CKF for this (detector, iteration) --------------------------
        SeqSourceLinkAccessor slAccessor;
        slAccessor.slinks = &slinks;

        Acts::MeasurementSelectorCuts measCuts;
        measCuts.chi2CutOff            = {chi2Cut};
        measCuts.numMeasurementsCutOff =
            {static_cast<std::size_t>(numMeasCut)};
        Acts::MeasurementSelector measSelector(measCuts);

        using SLinkIter = std::vector<Acts::SourceLink>::const_iterator;
        Acts::TrackStateCreator<SLinkIter, SeqTrackContainer> tsc;
        tsc.sourceLinkAccessor.connect<&SeqSourceLinkAccessor::operator()>(&slAccessor);
        tsc.calibrator.template connect<&SeqCalibrator::operator()>(&calibrator);
        tsc.measurementSelector
            .connect<&Acts::MeasurementSelector::select<Acts::VectorMultiTrajectory>>(
                &measSelector);

        Acts::CombinatorialKalmanFilterExtensions<SeqTrackContainer> ckfExtensions;
        ckfExtensions.updater
            .connect<&Acts::GainMatrixUpdater::operator()<Acts::VectorMultiTrajectory>>(
                &gainMatrixUpdater);
        ckfExtensions.createTrackStates
            .connect<&Acts::TrackStateCreator<SLinkIter, SeqTrackContainer>::createTrackStates>(
                &tsc);

        // THE point of this algorithm: the navigator sees only this detector.
        SeqFixedNavigator ckfNavigator;
        ckfNavigator.surfaces.assign(detSurfaces.begin(), detSurfaces.end());

        SeqCKFStepper    ckfStepper(bField);
        SeqCKFPropagator ckfPropagator(std::move(ckfStepper), std::move(ckfNavigator));
        SeqCKF ckf(std::move(ckfPropagator),
                   Acts::getDefaultLogger("SeqCKF", static_cast<Acts::Logging::Level>(m_actsLogLevel.value())));

        Acts::CombinatorialKalmanFilterOptions<SeqTrackContainer> ckfOptions(
            gctx, m_mctx, std::cref(m_cctx), ckfExtensions, pOptions, true, true);
        // Same search, upstream: used to fill in the hits between the
        // detector's entry and the tracklet the seed came from.
        Acts::PropagatorPlainOptions pOptionsBwd = pOptions;
        pOptionsBwd.direction = Acts::Direction::Backward();
        Acts::CombinatorialKalmanFilterOptions<SeqTrackContainer> ckfOptionsBwd(
            gctx, m_mctx, std::cref(m_cctx), ckfExtensions, pOptionsBwd, true, true);

        auto runCKFPass = [&](const Acts::BoundTrackParameters& sp)
            -> std::optional<Acts::TrackIndexType> {
          auto res = ckf.findTracks(sp, ckfOptions, tracks);
          if (!res.ok()) return std::nullopt;
          std::optional<Acts::TrackIndexType> bestIdx;
          double best = std::numeric_limits<double>::max();
          for (const auto& t : *res) {
            if (t.nMeasurements() < 3) continue;
            const double c2n = chi2NdfOf(t);
            if (c2n < best) { best = c2n; bestIdx = t.index(); }
          }
          return bestIdx;
        };

        std::vector<SeqSegment> found;

        for (std::size_t iSeed = 0; iSeed < seeds.size(); ++iSeed) {
          const auto& sd = seeds[iSeed];

          // The CKF starts where the TRACKLET starts, not at the detector's
          // entry layer. Seeds are now found in sliding windows, so a track
          // born in the middle of the detector gets a start surface in the
          // middle of it; starting every seed at the front left a tail of
          // holes in front of the first real hit and paid for it in
          // propagation and in every hole-counting quantity.
          const Acts::Surface* sfSeed = detSurfaces.front();
          for (const auto* sf : detSurfaces) {
            if (sf->center(gctx).x() >= sd.z_start - 1.0) { sfSeed = sf; break; }
          }
          const double zSeed = sfSeed->center(gctx).x();

          // DD4hep (x=transverse X, y=transverse Y, z=beam) -> ACTS, where the
          // geometry's 90-degree Y rotation makes ACTS x the beam axis:
          // ePos1 = dd_y, ePos2 = dd_x. A unit step along the beam therefore
          // moves the ACTS vector by (1, ty, tx) — same axis mapping as the
          // position, which the previous comment here got wrong while the
          // hardcoded along-beam direction made it moot.
          const double ddx = sd.x + sd.tx * (zSeed - sd.z_start);
          const double ddy = sd.y + sd.ty * (zSeed - sd.z_start);

          Acts::Vector4 seedPos4;
          seedPos4[Acts::ePos0] = zSeed;
          seedPos4[Acts::ePos1] = ddy;
          seedPos4[Acts::ePos2] = ddx;
          seedPos4[Acts::eTime] = 0.0;
          Acts::Vector3 seedDir(1.0, sd.ty, sd.tx);
          seedDir.normalize();

          auto seedParamsRes = Acts::BoundTrackParameters::create(
              gctx, sfSeed->getSharedPtr(), seedPos4, seedDir, seedQoverP,
              seedCov, Acts::ParticleHypothesis::muon());
          if (!seedParamsRes.ok()) continue;

          // ---- Search, then refine by re-seeding ------------------------
          auto candIdx = runCKFPass(*seedParamsRes);
          if (!candIdx) {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " det=" << det << " iter=" << iteration
                    << " seed=" << iSeed << " at (" << ddx << "," << ddy
                    << ") mm tx=" << sd.tx << " ty=" << sd.ty
                    << ": CKF returned no candidate with >=3 measurements"
                    << endmsg;
            continue;
          }

          double bestC2n = chi2NdfOf(tracks.getTrack(*candIdx));
          auto   bestIdx = *candIdx;

          if (auto ends = endStatesOf(tracks.getTrack(*candIdx))) {
            // The re-seed takes the momentum the first pass MEASURED, not
            // SeedMomentum again: a CKF front state is only filtered and still
            // sits at the prior, while its back state has seen every hit.
            // Carried to the seed surface through the material, it is used
            // only where it is better known than the prior (in field-free
            // detectors it is not, and the prior stays). Its variance is
            // doubled because the pass re-uses the hits that measured it.
            SeqEndState from = ends->first;
            Acts::BoundSquareMatrix reseedCov = seedCov;
            if (auto bk = endParamsOf(*candIdx, false)) {
              if (auto up = backPropagate(*bk, *sfSeed); up && up->covariance()) {
                const double v =
                    2.0 * (*up->covariance())(Acts::eBoundQOverP, Acts::eBoundQOverP);
                if (v > 0.0 && v < seedCov(Acts::eBoundQOverP, Acts::eBoundQOverP)) {
                  from.qOverP = up->parameters()[Acts::eBoundQOverP];
                  reseedCov(Acts::eBoundQOverP, Acts::eBoundQOverP) = v;
                }
              }
            }
            if (auto reseed = paramsAtSurface(from, sfSeed, reseedCov)) {
              if (auto refIdx = runCKFPass(*reseed)) {
                const double c2n = chi2NdfOf(tracks.getTrack(*refIdx));
                if (c2n < bestC2n) { bestC2n = c2n; bestIdx = *refIdx; }
              }
            }
          }

          // ---- Frozen-hit refit at nominal variances --------------------
          auto fp = fingerprintOf(tracks.getTrack(bestIdx));
          // Refit `hits`, started from the fitted front state of `fromIdx`
          // carried to the most upstream surface among `hits`. Returns the new
          // index and its chi2/ndf.
          auto refitFrom = [&](const std::set<std::size_t>& hits,
                               Acts::TrackIndexType fromIdx)
              -> std::optional<std::pair<Acts::TrackIndexType, double>> {
            const Acts::Surface* sfFront = nullptr;
            for (std::size_t mIdx : hits) {
              const auto* sf = measurements[mIdx].surface;
              if (sfFront == nullptr ||
                  sf->center(gctx).x() < sfFront->center(gctx).x())
                sfFront = sf;
            }
            auto ends = endStatesOf(tracks.getTrack(fromIdx));
            if (!ends || sfFront == nullptr) return std::nullopt;
            SeqEndState from = ends->first;
            // In the MTC the refit linearises the energy loss in the iron at
            // its start momentum, so the start q/p must be the measured one.
            // A CKF result is only filtered: its FRONT state still carries
            // about the seed prior (3 GeV), which ranges out in the MTC iron,
            // and smoothing through those Jacobians left the written q/p
            // jumping by tens of GeV between a track's first and last hit
            // (GENIE MTC-only muons above 20 GeV: p_first < p_last in 31 %).
            // The BACK state has seen every hit; carry it to the front.
            if (det == 2) {
              if (auto bk = endParamsOf(fromIdx, false))
                if (auto up = backPropagate(*bk, *sfFront))
                  from.qOverP = up->parameters()[Acts::eBoundQOverP];
            }
            auto start = paramsAtSurface(from, sfFront, refitCov);
            if (!start) return std::nullopt;
            auto rIdx = refit(hits, *start, detSurfaces);
            if (!rIdx) return std::nullopt;
            // ...and once more around the refit's own smoothed front state.
            if (det == 2) {
              if (auto e2 = endStatesOf(tracks.getTrack(*rIdx)))
                if (auto s2 = paramsAtSurface(e2->first, sfFront, refitCov))
                  if (auto r2 = refit(hits, *s2, detSurfaces)) rIdx = r2;
            }
            return std::make_pair(*rIdx, chi2NdfOf(tracks.getTrack(*rIdx)));
          };
          double refitC2n = bestC2n;
          if (auto r = refitFrom(fp, bestIdx)) {
            bestIdx  = r->first;
            refitC2n = r->second;
            fp       = fingerprintOf(tracks.getTrack(bestIdx));
          }

          // ---- Backward fill: the hits upstream of the seed -------------
          // The CKF only ever runs downstream from the tracklet's start, so
          // a seed found deep in the detector left everything in front of it
          // on the table; the loose iteration then built a second, short
          // segment there, or nothing. GENIE event 895: the muon's MTC
          // segment began at layer 14, 1.1 m of magnetised iron after the
          // MTC's front, and its back-propagated front state missed the SiPad
          // by 58 mm -- the splice failed and a ghost took its place. Run the
          // same CKF backward from the fitted front state, refit the union,
          // and keep it only if the fit does not degrade: the upstream end
          // of a muon's segment is often where it leaves its own vertex
          // shower, and an unconditional union there cost 3.5 points of muon
          // efficiency while buying the cleanest multiplicity yet.
          if (auto ends = endStatesOf(tracks.getTrack(bestIdx))) {
            if (ends->first.surface != nullptr &&
                ends->first.surface != detSurfaces.front()) {
              // Started from the FITTED front state, with its covariance:
              // at the seed covariance (10 mm, 0.1 rad) the backward search
              // accepted hits 50 mm off the track in the vertex shower, and
              // a refit of that union typically took q/p to several 1/GeV,
              // ranged out in the iron and spun to the propagation step
              // limit -- 21 % of the MTC backward fills on GENIE failed so,
              // each burning 100000 steps.
              if (auto bstart = endParamsOf(bestIdx, true)) {
                if (auto bres = ckf.findTracks(*bstart, ckfOptionsBwd, tracks);
                    bres.ok()) {
                  std::set<std::size_t> bestUnion = fp;
                  for (const auto& t : *bres) {
                    auto bfp = fingerprintOf(t);
                    bfp.insert(fp.begin(), fp.end());
                    if (bfp.size() > bestUnion.size()) bestUnion = std::move(bfp);
                  }
                  if (bestUnion.size() > fp.size()) {
                    auto r = refitFrom(bestUnion, bestIdx);
                    const bool take = r && r->second <=
                        std::max(refitC2n * m_backfillMaxChi2Growth.value(),
                                 segChi2Tight);
                    debug() << "[ACTSSequentialTracker] evt=" << evtNum
                            << " det=" << det << " iter=" << iteration
                            << " seed=" << iSeed << " backward fill: +"
                            << (bestUnion.size() - fp.size()) << " measurements, chi2/ndf "
                            << refitC2n << " -> " << (r ? r->second : -1.0)
                            << (take ? " taken" : " rejected") << endmsg;
                    if (take) {
                      bestIdx  = r->first;
                      refitC2n = r->second;
                      fp       = fingerprintOf(tracks.getTrack(bestIdx));
                    }
                  }
                }
              }
            }
          }

          auto finalTrack = tracks.getTrack(bestIdx);
          const int    ndf  = std::max(
              1, static_cast<int>(finalTrack.nDoF()) - kHelixParams);
          const double chi2 = finalTrack.chi2();
          const double c2n  = chi2 / static_cast<double>(ndf);
          const int    nMeas = static_cast<int>(finalTrack.nMeasurements());

          // Completeness: of the layers between this segment's OWN first and
          // last hit, how many does it actually hold a measurement on? The span
          // being the segment's own is the point — a track that stops inside
          // the detector is not penalised (common in MTC for hadronic showers),
          // while gaps are, and a hybrid segment stitched from two different
          // particles' hits is mostly gaps.
          std::set<int> segLayers;
          for (std::size_t mIdx : fp) {
            const int ord = m_geoSvc->layerOrdinalOf(measurements[mIdx].surface);
            if (ord >= 0) segLayers.insert(ord);
          }
          const int segSpan = segLayers.empty()
              ? 0 : (*segLayers.rbegin() - *segLayers.begin() + 1);
          // Left at 1.0 when the span is unavailable, so a geometry lookup that
          // failed can never reject a candidate on its own.
          const double completeness = (segSpan > 0)
              ? static_cast<double>(segLayers.size()) / segSpan
              : 1.0;

          // Logged rather than silently dropped: "detector X found no segment"
          // is the single most common reason a global track fails to form
          // (a missing SiPad segment forbids BOTH of its neighbour links), so
          // the cut that rejected the candidate has to be visible.
          // Capped by what this segment could have reached from where it
          // actually starts, not by the detector's full depth.
          const int minMeasHere = effMinMeas(
              segLayers.empty() ? -1 : *segLayers.begin());

          // See MinMeasPerProjection.
          if (det == 0 && m_minMeasPerProjection.value() > 0) {
            int nX = 0, nY = 0;
            for (std::size_t mIdx : fp)
              (measurements[mIdx].plane == 0 ? nX : nY)++;
            if (nX < m_minMeasPerProjection.value() ||
                nY < m_minMeasPerProjection.value()) {
              debug() << "[ACTSSequentialTracker] evt=" << evtNum
                      << " det=" << det << " iter=" << iteration
                      << " seed=" << iSeed << " candidate rejected: single "
                      << "projection (X " << nX << ", Y " << nY << ")" << endmsg;
              continue;
            }
          }

          // See StateBoundsTolerance.
          int nOutside = 0;
          if (m_stateBoundsTolerance.value() >= 0.0) {
            const auto tol = Acts::BoundaryTolerance::AbsoluteEuclidean(
                m_stateBoundsTolerance.value());
            for (const auto& ts : finalTrack.trackStatesReversed()) {
              if (!ts.typeFlags().test(Acts::TrackStateFlag::MeasurementFlag)) continue;
              if (ts.typeFlags().test(Acts::TrackStateFlag::OutlierFlag)) continue;
              Acts::BoundVector bv;
              if      (ts.hasSmoothed()) bv = ts.smoothed();
              else if (ts.hasFiltered()) bv = ts.filtered();
              else continue;
              if (!ts.referenceSurface().bounds().inside(
                      Acts::Vector2(bv[Acts::eBoundLoc0], bv[Acts::eBoundLoc1]), tol))
                ++nOutside;
            }
          }
          if (nOutside > 0) {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " det=" << det << " iter=" << iteration
                    << " seed=" << iSeed << " candidate rejected: " << nOutside
                    << " fitted state(s) outside the surface bounds" << endmsg;
            continue;
          }
          if (nMeas < minMeasHere || c2n > segMaxChi2 || completeness < minFrac) {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " det=" << det << " iter=" << iteration
                    << " seed=" << iSeed << " candidate rejected: nMeas="
                    << nMeas << " (min " << minMeasHere << ") chi2/ndf=" << c2n
                    << " (max " << segMaxChi2 << ") completeness="
                    << completeness << " (" << segLayers.size() << "/" << segSpan
                    << ", min " << minFrac << ")" << endmsg;
            continue;
          }
          debug() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " det=" << det << " iter=" << iteration
                  << " seed=" << iSeed << " candidate accepted: nMeas=" << nMeas
                  << " chi2/ndf=" << c2n << " completeness=" << completeness
                  << " (" << segLayers.size() << "/" << segSpan << ")" << endmsg;

          if (m_dumpSegmentCellIDs.value()) {
            // One line per segment, parseable: the truth join is done offline
            // against the *ContribParticleIDs frame parameter, keyed by cellID.
            std::ostringstream cids;
            for (std::size_t mIdx : fp) cids << ' ' << measurements[mIdx].cellID;
            info() << "[SegDump] evt=" << evtNum << " det=" << det
                   << " completeness=" << completeness
                   << " nMeas=" << nMeas << " cellIDs:" << cids.str() << endmsg;
          }

          auto ends = endStatesOf(finalTrack);
          if (!ends) continue;

          // Mask this segment's hits from the pool the CKF may still use, so
          // the seeds after it cannot rebuild the same particle.
          //
          // This is not an optimisation, it is what makes multi-track events
          // work. The seed covariance is deliberately loose (phi/theta free to
          // ~1 rad), so a seed's transverse position barely constrains the fit:
          // without masking, a seed sitting on track B happily converges onto
          // track A and the two come out with an identical hit set — one of
          // them is then discarded as a duplicate and a real track is lost.
          // Masking between ITERATIONS is not enough; it has to happen between
          // seeds. `slinks` stays sorted under erase and the accessor holds a
          // pointer to it, so nothing needs re-wiring.
          slinks.erase(
              std::remove_if(slinks.begin(), slinks.end(),
                             [&seg_fp = std::as_const(fp)](const Acts::SourceLink& sl) {
                               return seg_fp.count(
                                          sl.get<SeqSourceLink>().index) > 0;
                             }),
              slinks.end());

          SeqSegment seg;
          seg.det       = det;
          seg.iteration = iteration;
          seg.idx       = bestIdx;
          seg.fp        = std::move(fp);
          seg.chi2      = chi2;
          seg.ndf       = ndf;
          seg.front     = ends->first;
          seg.back      = ends->second;
          seg.seedX     = ddx;
          seg.seedY     = ddy;
          found.push_back(std::move(seg));
        }

        // ---- Best-first duplicate filter within this iteration ----------
        // Best-first, and "best" is stated here rather than inherited from the
        // seed ordering. The duplicate filter below is first-wins, so whatever
        // order `found` is in decides which of two overlapping segments is
        // kept. That used to be the Hough peak's vote count, which was
        // harmless when one pass produced one seed per track. It is not
        // harmless now: the seeder sweeps OVERLAPPING WINDOWS, so one particle
        // is normally seeded several times, and a seed from a window deep in
        // the detector can carry more votes than the one at the entry while
        // producing a strictly shorter segment. Order by measurement count,
        // then by fit quality, so the most complete segment is the one that
        // survives and masks its hits.
        std::sort(found.begin(), found.end(),
                  [](const SeqSegment& a, const SeqSegment& b) {
                    if (a.fp.size() != b.fp.size()) return a.fp.size() > b.fp.size();
                    const double ca = a.chi2 / std::max(1, a.ndf);
                    const double cb = b.chi2 / std::max(1, b.ndf);
                    return ca < cb;
                  });

        const double dupFrac  = m_dupOverlapFraction.value();
        const int    dupCells  = m_dupSharedCellIDs.value();
        // Physical hits behind a segment. See DuplicateSharedCellIDs for why
        // the measurement index is the wrong unit to compare.
        auto cellsOf = [&](const SeqSegment& sg) {
          std::set<uint64_t> c;
          for (std::size_t h : sg.fp) c.insert(measurements[h].cellID);
          return c;
        };
        std::vector<std::set<uint64_t>> keptCells;
        std::vector<SeqSegment> survivors;
        for (auto& cand : found) {
          const auto candCells = cellsOf(cand);
          bool dup = false;
          for (std::size_t ki = 0; ki < survivors.size(); ++ki) {
            const auto& keep = survivors[ki];
            std::size_t nShared = 0;
            for (std::size_t h : cand.fp) if (keep.fp.count(h)) ++nShared;
            std::size_t nCells = 0;
            if (dupCells > 0)
              for (uint64_t c : candCells)
                if (keptCells[ki].count(c)) ++nCells;
            const double smaller =
                static_cast<double>(std::min(cand.fp.size(), keep.fp.size()));
            if ((dupCells > 0 && static_cast<int>(nCells) >= dupCells) ||
                (smaller > 0 && nShared / smaller > dupFrac)) {
              // Two seeds converging on one particle is normal; two seeds on
              // two DIFFERENT particles landing here means one real track is
              // being thrown away, so say which seeds were involved.
              debug() << "[ACTSSequentialTracker] evt=" << evtNum
                      << " det=" << det << " iter=" << iteration
                      << " segment from seed (" << cand.seedX << ","
                      << cand.seedY << ") dropped as duplicate of the one from ("
                      << keep.seedX << "," << keep.seedY << "): "
                      << nShared << "/" << smaller << " hits shared" << endmsg;
              dup = true;
              break;
            }
          }
          if (!dup) {
            keptCells.push_back(cellsOf(cand));
            survivors.push_back(std::move(cand));
          }
        }

        // Mask the survivors' hits so the next iteration works on what is left.
        for (const auto& s : survivors) {
          used.insert(s.fp.begin(), s.fp.end());
          segments.push_back(s);
        }

        debug() << "[ACTSSequentialTracker] evt=" << evtNum
                << " det=" << det << " iter=" << iteration
                << " pool=" << pool.size() << " seeds=" << seeds.size()
                << " segments=" << survivors.size() << endmsg;
      }
    }

    // ---- Boundary matching through the field -----------------------------
    // How well does the upstream segment's downstream end meet the
    // downstream segment's upstream end? Judged by PROPAGATING the downstream
    // segment's front state backward, in the real field, onto the surface the
    // upstream segment ends on, and comparing there. The old straight-line
    // meeting at the boundary plane was exact for SiTarget|SiPad (no field)
    // and wrong for SiPad|MTC: an MTC segment starting a few layers in has
    // curved through that much iron, its front direction extrapolated
    // straight back misses by tens of mm (GENIE event 895: 96 mm, so the
    // muon's own 24-hit MTC segment failed the 15 mm window and a ghost
    // family of the same fibres got spliced instead). The downstream segment
    // is the one propagated because it is the one that MEASURED the momentum
    // (the MTC has the field; the silicon's q/p is a prior).
    using SeqFreePropagator = Acts::Propagator<SeqStepper, Acts::VoidNavigator>;
    SeqFreePropagator freeProp{SeqStepper(bField), Acts::VoidNavigator{}};
    auto propagateTo = [&](const SeqEndState& from, const Acts::Surface* target,
                           Acts::Direction direction) -> std::optional<SeqEndState> {
      if (from.surface == nullptr || target == nullptr) return std::nullopt;
      Acts::Vector4 pos4(from.pos.x(), from.pos.y(), from.pos.z(), 0.0);
      auto start = Acts::BoundTrackParameters::create(
          gctx, from.surface->getSharedPtr(), pos4, from.dir, from.qOverP,
          std::nullopt, Acts::ParticleHypothesis::muon());
      if (!start.ok()) return std::nullopt;
      SeqFreePropagator::Options<> opts(gctx, m_mctx);
      opts.direction = direction;
      opts.maxSteps  = static_cast<std::size_t>(m_maxPropSteps.value());
      opts.stepping.maxStepSize = m_maxStepSize.value();
      auto res = freeProp.propagate(*start, *target, opts);
      if (!res.ok() || !res->endParameters) return std::nullopt;
      const auto& ep = *res->endParameters;
      return SeqEndState{ep.position(gctx), ep.direction(), ep.qOverP(), target};
    };
    // (dist [mm] transverse, angle [rad]) at the upstream segment's last
    // surface; straight-line fallback if the propagation fails.
    auto matchAtBoundary = [&](const SeqEndState& upBack, const SeqEndState& dnFront)
        -> std::optional<std::pair<double, double>> {
      if (auto p = propagateTo(dnFront, upBack.surface, Acts::Direction::Backward())) {
        const double dist  = std::hypot(p->pos.y() - upBack.pos.y(),
                                        p->pos.z() - upBack.pos.z());
        const double angle = std::acos(std::clamp(p->dir.dot(upBack.dir), -1.0, 1.0));
        return std::make_pair(dist, angle);
      }
      if (std::abs(upBack.dir.x()) < 1e-6 || std::abs(dnFront.dir.x()) < 1e-6)
        return std::nullopt;
      const double xB = 0.5 * (upBack.pos.x() + dnFront.pos.x());
      const Acts::Vector3 a = upBack.pos  + upBack.dir  * ((xB - upBack.pos.x())  / upBack.dir.x());
      const Acts::Vector3 b = dnFront.pos + dnFront.dir * ((xB - dnFront.pos.x()) / dnFront.dir.x());
      return std::make_pair(std::hypot(a.y() - b.y(), a.z() - b.z()),
                            std::acos(std::clamp(upBack.dir.dot(dnFront.dir), -1.0, 1.0)));
    };

    // =====================================================================
    // PHASE 2.4 — duplicates across iterations, BEFORE the merge
    // =====================================================================
    // See DuplicateProxDistPerDet. Best-first within each detector: longest,
    // then best chi2/ndf, survives; anything that runs along it on
    // DuplicateProxSurfaces surfaces, or shares DuplicateSharedCellIDs
    // physical hits with it, goes. Runs BEFORE the merge: the per-iteration
    // filter cannot see a loose-pass rebuild of a tight-pass segment, and the
    // merge would happily glue the two copies into one "26-measurement"
    // segment with every layer counted twice (GENIE event 1678).
    int nProxDup = 0;
    if (!m_dupProxDistPerDet.value().empty() && segments.size() > 1) {
      const int minSurf = m_dupProxSurfaces.value();
      std::vector<std::size_t> order(segments.size());
      std::iota(order.begin(), order.end(), 0);
      std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        const auto& A = segments[a]; const auto& B = segments[b];
        if (A.fp.size() != B.fp.size()) return A.fp.size() > B.fp.size();
        return A.chi2 / std::max(1, A.ndf) < B.chi2 / std::max(1, B.ndf);
      });
      // Per surface, the measurements of a segment.
      auto bySurface = [&](const SeqSegment& sg) {
        std::map<const Acts::Surface*, std::vector<std::size_t>> m;
        for (std::size_t h : sg.fp) m[measurements[h].surface].push_back(h);
        return m;
      };
      // "Close" means "on the same physical channel(s)". For the MTC that is
      // NOT a transverse distance: two crossings built on the same V fibre
      // and adjacent U fibres sit 0.5 mm apart in x but 5.7 mm apart in y
      // (1 mm / 2 tan 5 deg), so the test is done in fibre space -- the
      // stereo coordinates s_U = x cos(a) - y sin(a), s_V = x cos(a) + y
      // sin(a) -- and sharing EITHER fibre within `d` counts.
      const double alpha = m_mtcStereoAngle.value() * M_PI / 180.0;
      const double ca = std::cos(alpha), sa = std::sin(alpha);
      auto close = [&](const SeqMeasurement& a, const SeqMeasurement& b, double d) {
        if (a.detectorID == 2 && a.is2D) {
          const double dU = std::abs((a.localCoord - b.localCoord) * ca -
                                     (a.localCoord2 - b.localCoord2) * sa);
          const double dV = std::abs((a.localCoord - b.localCoord) * ca +
                                     (a.localCoord2 - b.localCoord2) * sa);
          if (std::min(dU, dV) < 1.5) return true;   // same/adjacent fibre
          return std::hypot(a.localCoord - b.localCoord,
                            a.localCoord2 - b.localCoord2) < d;
        }
        if (a.is2D)
          return std::hypot(a.localCoord - b.localCoord,
                            a.localCoord2 - b.localCoord2) < d;
        return std::abs(a.localCoord - b.localCoord) < d;
      };
      std::vector<char> dropped(segments.size(), 0);
      std::vector<std::size_t> kept;
      for (std::size_t ci : order) {
        const auto& cand = segments[ci];
        const double dist = m_dupProxDistPerDet.value()[cand.det];
        const auto candBy = bySurface(cand);
        for (std::size_t ki : kept) {
          const auto& keep = segments[ki];
          if (keep.det != cand.det) continue;
          const auto keepBy = bySurface(keep);
          int nCoinc = 0;
          for (const auto& [surf, hs] : candBy) {
            auto it = keepBy.find(surf);
            if (it == keepBy.end()) continue;
            bool hit = false;
            for (std::size_t a : hs) {
              for (std::size_t b : it->second)
                if (close(measurements[a], measurements[b], dist)) { hit = true; break; }
              if (hit) break;
            }
            if (hit && ++nCoinc >= minSurf) break;
          }
          std::size_t nCells = 0;
          if (m_dupSharedCellIDs.value() > 0) {
            std::set<uint64_t> kc;
            for (std::size_t h : keep.fp) kc.insert(measurements[h].cellID);
            std::set<uint64_t> seen;
            for (std::size_t h : cand.fp) {
              const uint64_t cid = measurements[h].cellID;
              if (kc.count(cid) && seen.insert(cid).second) ++nCells;
            }
          }
          if (nCoinc >= minSurf ||
              (m_dupSharedCellIDs.value() > 0 &&
               static_cast<int>(nCells) >= m_dupSharedCellIDs.value())) {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " det=" << cand.det << " segment (" << cand.fp.size()
                    << "m, iter " << cand.iteration << ") dropped: runs within "
                    << dist << " mm of a kept " << keep.fp.size() << "m segment on "
                    << nCoinc << " surfaces, " << nCells << " shared cellIDs" << endmsg;
            dropped[ci] = 1;
            ++nProxDup;
            break;
          }
        }
        if (!dropped[ci]) kept.push_back(ci);
      }
      if (nProxDup > 0) {
        std::vector<SeqSegment> left;
        for (std::size_t i = 0; i < segments.size(); ++i)
          if (!dropped[i]) left.push_back(std::move(segments[i]));
        segments.swap(left);
      }
    }

    // =====================================================================
    // PHASE 2.5 — merge contiguous segments of the SAME detector
    // =====================================================================
    int nMerged = 0;
    if (m_mergeSegments.value() && segments.size() > 1) {
      const double maxGap     = m_mergeMaxGap.value();
      const double maxOverlap = m_mergeMaxOverlap.value();
      const double maxDist  = m_mergeMaxDist.value();
      const double maxAngle = m_mergeMaxAngle.value();
      const double maxC2n   = m_mergeMaxChi2PerNdf.value();
      const double angleW   = m_spliceAngleWeight.value();

      for (int pass = 0; pass < m_mergeMaxPasses.value(); ++pass) {
        struct MergeCand { std::size_t up, dn; double score; };
        std::vector<MergeCand> cands;
        int nGapRejected = 0;
        for (std::size_t i = 0; i < segments.size(); ++i) {
          for (std::size_t j = 0; j < segments.size(); ++j) {
            if (i == j || segments[i].det != segments[j].det) continue;
            // Projective SiTarget tracks are followed whole in each view; the
            // merge windows (sized for MTC iron: 30 mm, 0.3 rad) would glue
            // two particles of one vertex into one track there.
            if (segments[i].det == 0 && m_projective.value()) continue;
            const auto& A = segments[i];
            const auto& B = segments[j];
            const double gap = B.front.pos.x() - A.back.pos.x();
            if (gap < -maxOverlap || gap > maxGap) { ++nGapRejected; continue; }
            // Overlapping pairs are symmetric: (i,j) and (j,i) describe the
            // same merge, so only keep the ordering that starts furthest
            // upstream and halve the work.
            if (gap < 0.0 && A.front.pos.x() > B.front.pos.x()) continue;
            if (std::abs(A.back.dir.x()) < 1e-6) continue;
            const Acts::Vector3 at =
                A.back.pos + A.back.dir * (gap / A.back.dir.x());
            const double dist =
                std::hypot(at.y() - B.front.pos.y(), at.z() - B.front.pos.z());
            const double ang = std::acos(std::clamp(
                A.back.dir.dot(B.front.dir), -1.0, 1.0));
            // Every proposed pair is logged, passing or not: "the merge did
            // not happen" is otherwise indistinguishable from "no pair was
            // ever adjacent", and those need different fixes.
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " det=" << segments[i].det << " merge? seg" << i
                    << "(" << A.fp.size() << "m) -> seg" << j
                    << "(" << B.fp.size() << "m)"
                    << " gap=" << gap << " dist=" << dist
                    << " (max " << maxDist << ") angle=" << ang
                    << " (max " << maxAngle << ")"
                    << ((dist > maxDist || ang > maxAngle) ? " rejected"
                                                           : " CANDIDATE")
                    << endmsg;
            if (dist > maxDist || ang > maxAngle) continue;
            cands.push_back({i, j, dist * dist + angleW * ang * ang});
          }
        }
        debug() << "[ACTSSequentialTracker] evt=" << evtNum
                << " merge pass " << pass << ": " << segments.size()
                << " segments, " << nGapRejected
                << " pairs rejected on the z gap, " << cands.size()
                << " candidates" << endmsg;
        if (cands.empty()) break;
        std::sort(cands.begin(), cands.end(),
                  [](const MergeCand& a, const MergeCand& b) {
                    return a.score < b.score;
                  });

        std::vector<char> consumed(segments.size(), 0);
        std::vector<SeqSegment> mergedOut;
        for (const auto& mc : cands) {
          if (consumed[mc.up] || consumed[mc.dn]) continue;
          const auto& A = segments[mc.up];
          const auto& B = segments[mc.dn];
          std::set<std::size_t> fp = A.fp;
          fp.insert(B.fp.begin(), B.fp.end());

          const auto& allSurf = m_geoSvc->surfacesOf(A.det);
          if (allSurf.empty()) continue;
          const std::vector<const Acts::Surface*> surf(
              allSurf.begin() + topo[A.det].entrySurfIdx, allSurf.end());
          if (surf.empty()) continue;

          auto start = paramsAtSurface(A.front, surf.front(), refitCov);
          if (!start) continue;
          auto idx = refit(fp, *start, surf);
          if (!idx) continue;
          auto t = tracks.getTrack(*idx);
          const double c2n = chi2NdfOf(t);
          if (c2n > maxC2n) continue;
          auto ends = endStatesOf(t);
          if (!ends) continue;

          SeqSegment m;
          m.det       = A.det;
          m.iteration = std::min(A.iteration, B.iteration);
          m.idx       = *idx;
          m.fp        = std::move(fp);
          m.chi2      = t.chi2();
          m.ndf       = std::max(1, static_cast<int>(t.nDoF()) - kHelixParams);
          m.front     = ends->first;
          m.back      = ends->second;
          m.seedX     = A.seedX;
          m.seedY     = A.seedY;
          debug() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " det=" << A.det << " merged " << A.fp.size() << "+"
                  << B.fp.size() << " -> " << m.fp.size()
                  << " measurements, chi2/ndf=" << c2n << endmsg;
          consumed[mc.up] = consumed[mc.dn] = 1;
          mergedOut.push_back(std::move(m));
          ++nMerged;
        }
        if (mergedOut.empty()) break;
        for (std::size_t i = 0; i < segments.size(); ++i)
          if (!consumed[i]) mergedOut.push_back(std::move(segments[i]));
        segments.swap(mergedOut);
      }
    }

    // =====================================================================
    // PHASE 2.7 — extend unmatched segments into their neighbours
    // =====================================================================
    // See the ExtendSegments property. Runs after the merge so a fragmented
    // segment has been made whole first, and before the splice so its output
    // is judged by the same combined refit as everything else.
    int nExtended = 0;
    if (m_extendSegments.value() && !segments.empty()) {
      const int    minSrc   = m_extendMinSourceMeas.value();
      const double maxSrcC2 = m_extendMaxSourceChi2PerNdf.value();
      const int    minExt   = m_extendMinMeas.value();
      const double maxDistE = m_spliceMaxDist.value();
      const double maxAngE  = m_spliceMaxAngle.value();

      Acts::BoundSquareMatrix extCov = Acts::BoundSquareMatrix::Zero();
      extCov(Acts::eBoundLoc0,   Acts::eBoundLoc0)   = m_extendVarLoc.value();
      extCov(Acts::eBoundLoc1,   Acts::eBoundLoc1)   = m_extendVarLoc.value();
      extCov(Acts::eBoundPhi,    Acts::eBoundPhi)    = m_extendVarAngle.value();
      extCov(Acts::eBoundTheta,  Acts::eBoundTheta)  = m_extendVarAngle.value();
      extCov(Acts::eBoundQOverP, Acts::eBoundQOverP) = m_seedVarQOverP.value();
      extCov(Acts::eBoundTime,   Acts::eBoundTime)   = 1e9;

      // Measurements already owned by any segment or by an earlier extension.
      std::set<std::size_t> owned;
      for (const auto& sg : segments) owned.insert(sg.fp.begin(), sg.fp.end());

      // Does `nb` already hold a segment that PHASE 3 could splice to `src`
      // across this boundary? Then the extension is not needed and would
      // only compete with it.
      auto hasSpliceMate = [&](const SeqSegment& src, int nb, bool forward) {
        for (const auto& other : segments) {
          if (other.det != nb) continue;
          auto m = forward ? matchAtBoundary(src.back, other.front)
                           : matchAtBoundary(other.back, src.front);
          if (m && m->first <= maxDistE && m->second <= maxAngE) return true;
        }
        return false;
      };

      // Sources in quality order, so the best track claims its hits first.
      std::vector<std::size_t> order(segments.size());
      std::iota(order.begin(), order.end(), 0);
      std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return segments[a].fp.size() > segments[b].fp.size();
      });

      std::vector<SeqSegment> extensions;
      for (std::size_t si : order) {
        const SeqSegment src = segments[si];   // copy: `segments` may grow
        if (src.extension) continue;
        if (static_cast<int>(src.fp.size()) < minSrc) continue;
        if (src.chi2 / std::max(1, src.ndf) > maxSrcC2) continue;

        for (int step : {+1, -1}) {
          const bool forward = (step > 0);
          if (!forward && !m_extendBackward.value()) continue;
          const int nb = src.det + step;
          if (nb < 0 || nb > 2) continue;
          const auto& nbSurfacesAll = m_geoSvc->surfacesOf(nb);
          if (nbSurfacesAll.empty()) continue;
          if (hasSpliceMate(src, nb, forward)) continue;

          // The neighbour's free measurements.
          std::vector<Acts::SourceLink> slinks;
          for (std::size_t i = 0; i < measurements.size(); ++i) {
            if (measurements[i].detectorID != nb || owned.count(i)) continue;
            SeqSourceLink ssl;
            ssl.index = i;
            ssl.setGeometryId(measurements[i].surface->geometryId());
            slinks.push_back(Acts::SourceLink(ssl));
          }
          if (static_cast<int>(slinks.size()) < minExt) continue;
          std::sort(slinks.begin(), slinks.end(),
                    [](const Acts::SourceLink& a, const Acts::SourceLink& b) {
                      return a.get<SeqSourceLink>().geometryId() <
                             b.get<SeqSourceLink>().geometryId();
                    });

          // The surface list stays in beam order: DirectNavigator walks it
          // backwards itself when the propagation direction is Backward. The
          // start surface is the neighbour's edge nearest to the source.
          std::vector<const Acts::Surface*> nbSurfaces(nbSurfacesAll.begin(),
                                                       nbSurfacesAll.end());
          const Acts::Surface* sfStart = forward ? nbSurfaces.front()
                                                 : nbSurfaces.back();

          const SeqEndState& from = forward ? src.back : src.front;
          auto start = paramsAtSurface(from, sfStart, extCov);
          if (!start) continue;

          SeqSourceLinkAccessor slAccessor;
          slAccessor.slinks = &slinks;
          Acts::MeasurementSelectorCuts measCuts;
          measCuts.chi2CutOff            = {m_extendChi2CutOff.value()};
          measCuts.numMeasurementsCutOff = {std::size_t{1}};
          Acts::MeasurementSelector measSelector(measCuts);
          using SLinkIter = std::vector<Acts::SourceLink>::const_iterator;
          Acts::TrackStateCreator<SLinkIter, SeqTrackContainer> tsc;
          tsc.sourceLinkAccessor.connect<&SeqSourceLinkAccessor::operator()>(&slAccessor);
          tsc.calibrator.template connect<&SeqCalibrator::operator()>(&calibrator);
          tsc.measurementSelector
              .connect<&Acts::MeasurementSelector::select<Acts::VectorMultiTrajectory>>(
                  &measSelector);
          Acts::CombinatorialKalmanFilterExtensions<SeqTrackContainer> ext;
          ext.updater
              .connect<&Acts::GainMatrixUpdater::operator()<Acts::VectorMultiTrajectory>>(
                  &gainMatrixUpdater);
          ext.createTrackStates
              .connect<&Acts::TrackStateCreator<SLinkIter, SeqTrackContainer>::createTrackStates>(
                  &tsc);
          SeqFixedNavigator nav;
          nav.surfaces = nbSurfaces;
          SeqCKFStepper stepper(bField);
          SeqCKFPropagator prop(std::move(stepper), std::move(nav));
          SeqCKF extCkf(std::move(prop),
                        Acts::getDefaultLogger("SeqCKFExt",
                            static_cast<Acts::Logging::Level>(m_actsLogLevel.value())));
          Acts::PropagatorPlainOptions extPOpts = pOptions;
          extPOpts.direction = forward ? Acts::Direction::Forward()
                                       : Acts::Direction::Backward();
          Acts::CombinatorialKalmanFilterOptions<SeqTrackContainer> extOpts(
              gctx, m_mctx, std::cref(m_cctx), ext, extPOpts, true, true);

          auto res = extCkf.findTracks(*start, extOpts, tracks);
          if (!res.ok()) continue;
          std::optional<Acts::TrackIndexType> bestIdx;
          std::size_t bestN = 0; double bestC2 = std::numeric_limits<double>::max();
          for (const auto& t : *res) {
            const std::size_t n = fingerprintOf(t).size();
            if (static_cast<int>(n) < minExt) continue;
            const double c2 = chi2NdfOf(t);
            if (n > bestN || (n == bestN && c2 < bestC2)) {
              bestN = n; bestC2 = c2; bestIdx = t.index();
            }
          }
          if (!bestIdx) {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " extend det" << src.det << " -> det" << nb
                    << (forward ? " fwd" : " bwd") << " from ("
                    << from.pos.z() << "," << from.pos.y() << ") mm: nothing picked up"
                    << endmsg;
            continue;
          }
          auto extTrack = tracks.getTrack(*bestIdx);
          auto fp = fingerprintOf(extTrack);
          auto ends = endStatesOf(extTrack);
          if (!ends) continue;

          SeqSegment e;
          e.det       = nb;
          e.iteration = 2;
          e.idx       = *bestIdx;
          e.fp        = fp;
          e.chi2      = extTrack.chi2();
          e.ndf       = std::max(1, static_cast<int>(extTrack.nDoF()) - kHelixParams);
          e.front     = ends->first;
          e.back      = ends->second;
          e.seedX     = src.seedX;
          e.seedY     = src.seedY;
          e.extension = true;
          owned.insert(fp.begin(), fp.end());
          debug() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " extend det" << src.det << "(" << src.fp.size() << "m) -> det"
                  << nb << (forward ? " fwd" : " bwd") << ": picked up "
                  << fp.size() << " measurements, chi2/ndf=" << bestC2 << endmsg;
          if (m_dumpSegmentCellIDs.value()) {
            std::ostringstream cids;
            for (std::size_t mIdx : fp) cids << ' ' << measurements[mIdx].cellID;
            info() << "[SegDump] evt=" << evtNum << " det=" << nb
                   << " completeness=1 nMeas=" << fp.size()
                   << " cellIDs:" << cids.str() << " extension" << endmsg;
          }
          extensions.push_back(std::move(e));
          ++nExtended;
        }
      }
      for (auto& e : extensions) segments.push_back(std::move(e));
    }

    // =====================================================================
    // PHASE 3 — splice adjacent segments and refit the chains
    // =====================================================================
    // Pairs are judged by matchAtBoundary (propagation through the field),
    // defined above PHASE 2.4.
    const double maxDist  = m_spliceMaxDist.value();
    const double maxAngle = m_spliceMaxAngle.value();
    const double angleW   = m_spliceAngleWeight.value();

    std::vector<SeqLink> links;
    for (int detUp = 0; detUp < 2; ++detUp) {         // 0->1 and 1->2 only
      const int detDn = detUp + 1;
      for (std::size_t i = 0; i < segments.size(); ++i) {
        if (segments[i].det != detUp) continue;
        for (std::size_t j = 0; j < segments.size(); ++j) {
          if (segments[j].det != detDn) continue;
          auto m = matchAtBoundary(segments[i].back, segments[j].front);
          if (!m) continue;
          const double dist  = m->first;
          const double angle = m->second;
          const bool ok = (dist <= maxDist && angle <= maxAngle);
          // Every considered pair is logged, passing or not. A missing global
          // track is almost always a pair that just failed one of these two
          // windows, and without the numbers there is no way to tell which.
          debug() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " splice det" << detUp << "seg" << i
                  << " -> det" << detDn << "seg" << j
                  << " dist=" << dist << " (max " << maxDist << ")"
                  << " angle=" << angle << " (max " << maxAngle << ")"
                  << (ok ? " CANDIDATE" : " rejected") << endmsg;
          if (!ok) continue;
          links.push_back({i, j, dist, angle,
                           dist * dist + angleW * angle * angle});
        }
      }
    }

    // Greedy by score. Each segment has one upstream and one downstream port;
    // a link is taken only if both of its ports are still free, so a SiPad
    // segment can pick up a SiTarget upstream AND an MTC downstream and form a
    // 3-chain, while two SiTarget segments can never claim the same SiPad one.
    std::sort(links.begin(), links.end(),
              [](const SeqLink& a, const SeqLink& b) { return a.score < b.score; });

    const std::size_t kNone = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> nextOf(segments.size(), kNone);
    std::vector<std::size_t> prevOf(segments.size(), kNone);
    std::vector<SeqLink>     takenLinks;
    for (const auto& lk : links) {
      if (nextOf[lk.up] != kNone || prevOf[lk.dn] != kNone) continue;
      nextOf[lk.up] = lk.dn;
      prevOf[lk.dn] = lk.up;
      takenLinks.push_back(lk);
    }

    // Chains: start from every segment with a successor and no predecessor.
    std::vector<std::vector<std::size_t>> chains;
    for (std::size_t i = 0; i < segments.size(); ++i) {
      if (prevOf[i] != kNone || nextOf[i] == kNone) continue;
      std::vector<std::size_t> chain{i};
      std::size_t cur = i;
      while (nextOf[cur] != kNone) { cur = nextOf[cur]; chain.push_back(cur); }
      chains.push_back(std::move(chain));
    }

    // Combined refit of one chain over ALL surfaces. Accepts or rejects.
    struct AcceptedGlobal {
      Acts::TrackIndexType idx;
      double chi2; int ndf;
      double seedX, seedY;
      int typeMask;
      std::vector<std::size_t> members;
    };
    std::vector<AcceptedGlobal> globals;

    auto tryChain = [&](const std::vector<std::size_t>& chain)
        -> std::optional<AcceptedGlobal> {
      if (chain.size() < 2) return std::nullopt;
      std::set<std::size_t> unionFp;
      int mask = 0;
      for (std::size_t s : chain) {
        unionFp.insert(segments[s].fp.begin(), segments[s].fp.end());
        mask |= (1 << segments[s].det);
      }
      // Start from the chain's most upstream state, taken back to the very
      // first surface of the geometry — the sequence handed to the fitter.
      // Its q/p needs care now that the fit has energy loss. The upstream
      // segments sit outside the field, so their q/p is the seed prior, and a
      // 3 GeV start loses ~2 GeV in the target and SiPad tungsten and ranges
      // out in the iron: 30 GeV gun muons' 3-chain refits failed on the
      // propagation step limit and fell back to SiTarget+SiPad. Starting from
      // the MTC's measured p instead (carried back through the material) is
      // physically right but rejects most 3-chains, clean gun muons included
      // (chi2/ndf 14-101): the SiTarget hits are not compatible with the
      // multiple scattering of a 30 GeV muon at their 22 um strip errors, and
      // the old 3 GeV hypothesis -- ten times the scattering -- is what the
      // chain acceptance was tuned on. So keep that tolerance: start at the
      // seed momentum PLUS the upstream loss, which reaches the MTC with
      // about the seed momentum as before energy loss was on, or at the
      // measured p when that is lower. The momentum written out does not
      // come from this fit (see writeTrack).
      SeqEndState from = segments[chain.front()].front;
      for (std::size_t s : chain) {
        if (segments[s].det != 2) continue;
        auto mf = frontParamsOf(segments[s].idx);
        if (!mf) continue;
        auto up = backPropagate(*mf, *allSurfaces.front());
        if (!up) continue;
        const double pMtc  = mf->absoluteMomentum();
        const double pBack = up->absoluteMomentum();
        const double pStart = std::min(
            pBack, m_seedMomentum.value() * Acts::UnitConstants::GeV + (pBack - pMtc));
        from.qOverP = std::copysign(1.0 / pStart, mf->parameters()[Acts::eBoundQOverP]);
      }
      auto start = paramsAtSurface(from, allSurfaces.front(), refitCov);
      if (!start) return std::nullopt;
      auto idx = refit(unionFp, *start, allSurfaces);
      if (!idx) return std::nullopt;

      auto t = tracks.getTrack(*idx);
      const int    ndf  = std::max(1, static_cast<int>(t.nDoF()) - kHelixParams);
      const double chi2 = t.chi2();
      const double c2n  = chi2 / static_cast<double>(ndf);
      debug() << "[ACTSSequentialTracker] evt=" << evtNum
              << " chain of " << chain.size() << " (mask=" << mask << ")"
              << " hits=" << unionFp.size()
              << " combined refit chi2/ndf=" << c2n
              << " (max " << m_globalMaxChi2PerNdf.value() << ")"
              << (c2n > m_globalMaxChi2PerNdf.value() ? " REJECTED" : " accepted")
              << endmsg;
      if (c2n > m_globalMaxChi2PerNdf.value()) return std::nullopt;

      return AcceptedGlobal{*idx, chi2, ndf,
                            segments[chain.front()].seedX,
                            segments[chain.front()].seedY,
                            mask, chain};
    };

    for (const auto& chain : chains) {
      if (auto g = tryChain(chain)) { globals.push_back(std::move(*g)); continue; }

      // A 3-chain that does not fit as a whole may still hold a real 2-chain.
      // Try both sub-chains, better-scored link first; the odd segment out
      // stays local.
      if (chain.size() == 3) {
        auto scoreOf = [&](std::size_t up, std::size_t dn) {
          for (const auto& lk : takenLinks)
            if (lk.up == up && lk.dn == dn) return lk.score;
          return std::numeric_limits<double>::max();
        };
        std::vector<std::vector<std::size_t>> subs{
            {chain[0], chain[1]}, {chain[1], chain[2]}};
        std::sort(subs.begin(), subs.end(),
                  [&](const auto& a, const auto& b) {
                    return scoreOf(a[0], a[1]) < scoreOf(b[0], b[1]);
                  });
        for (const auto& sub : subs) {
          if (auto g = tryChain(sub)) { globals.push_back(std::move(*g)); break; }
        }
      }
    }

    for (const auto& g : globals)
      for (std::size_t s : g.members) segments[s].spliced = true;

    // =====================================================================
    // PHASE 4 — write out
    // =====================================================================
    // The TrackState encoding is deliberately identical to ACTSProtoTracker's:
    // job5 (EDM4HEP2RNTuple), the event display and diagnose_mtc_curvature.py
    // all decode it, and they are reused as-is on the new collections.
    //   state[0]      location=AtIP,    D0 = seed x,  Z0 = seed y
    //   state[1..N]   location=AtOther, referencePoint = fitted global position,
    //                 D0 = raw loc0, Z0 = per-state chi2, omega = stereo tilt.
    //   MTC U/V partners are averaged into one state with omega = 0.
    // On top of those, two states carry the FITTED MOMENTUM, which the AtOther
    // states do not: location=AtFirstHit and location=AtLastHit, with
    //   omega     = q/p [1/GeV] of the smoothed parameters (NOT a curvature:
    //               same local convention as omega=stereo tilt above),
    //   phi, tanLambda, referencePoint = direction and position there,
    //   covMatrix(phi,phi), (omega,omega), (tanLambda,tanLambda) from the
    //               smoothed covariance.
    // q/p is what the KF measures in the MTC iron field, and SND-PFA's muon
    // momentum comes from it; without these two states it was fitted and then
    // dropped. Consumers that decode AtIP/AtOther (EDM4HEP2RNTuple, the event
    // display) filter on `location` and are unaffected.
    auto writeTrack = [&](edm4hep::TrackCollection* out,
                          Acts::TrackIndexType idx, double chi2, int ndf,
                          double ddx, double ddy, int typeMask,
                          std::optional<Acts::TrackIndexType> momIdx = std::nullopt) {
      auto finalTrack = tracks.getTrack(idx);
      auto track = out->create();
      track.setType(typeMask);
      track.setChi2(static_cast<float>(chi2));
      track.setNdf(ndf);

      {
        edm4hep::TrackState seedState{};
        seedState.location = edm4hep::TrackState::AtIP;
        seedState.D0       = static_cast<float>(ddx);
        seedState.Z0       = static_cast<float>(ddy);
        track.addToTrackStates(seedState);
      }

      try {
        auto tipIdx = finalTrack.tipIndex();
        auto& mutableTraj = tracks.trackStateContainer();
        std::vector<edm4hep::TrackState> collected;
        // Most upstream / most downstream smoothed state along the beam, for
        // the AtFirstHit/AtLastHit momentum states written after the loop.
        struct MomState {
          bool  valid = false;
          float beamZ = 0.f, ddX = 0.f, ddY = 0.f;
          float phi = 0.f, tanLambda = 0.f, qOverP = 0.f;
          float varPhi = 0.f, varQoP = 0.f, varTanL = 0.f;
        };
        MomState firstHit, lastHit;
        // Momentum state from smoothed parameters on a surface (all units and
        // the sign convention in one place).
        auto momFrom = [&](const Acts::Surface& surf, const Acts::BoundVector& bv,
                           const Acts::BoundSquareMatrix& cov, float beamZ) {
          const double theta = bv[Acts::eBoundTheta];
          // var(tanLambda) from var(theta): tanLambda = cot(theta), so
          // d(tanLambda)/d(theta) = -1/sin^2(theta).
          const double s2 = std::sin(theta) * std::sin(theta);
          const auto g = surf.localToGlobal(
              gctx, Acts::Vector2(bv[Acts::eBoundLoc0], bv[Acts::eBoundLoc1]),
              Acts::Vector3::UnitX());
          MomState m;
          m.valid  = true;
          m.beamZ  = beamZ;
          m.ddX    = static_cast<float>(g.z());
          m.ddY    = static_cast<float>(g.y());
          m.phi    = static_cast<float>(bv[Acts::eBoundPhi]);
          m.tanLambda =
              static_cast<float>(std::tan(M_PI / 2.0 - theta));
          // q/p in 1/GeV (ACTS native energy unit is already GeV; the
          // factor documents the unit rather than changing the number).
          //
          // The SIGN is flipped on purpose. This tracking geometry maps
          // DD4hep (x, y, z) onto ACTS (z, y, x) — beam along ACTS x —
          // which is an odd permutation, i.e. a reflection. A magnetic
          // field is a pseudovector, so the physical By = -1.9 T of the
          // MTC iron corresponds to +1.9 T in this frame; the fit is
          // given -1.9 T and is self-consistent with the equally
          // reflected measurements (the calibrator's loc0 = -ddX), so
          // the trajectory and |q/p| come out right and nothing about
          // the fit needs changing — but the CHARGE it infers is the
          // mirror image of the real one. Measured on the 2000-event
          // GENIE sample before this flip: q/p was negative for 99 % of
          // true mu+ and for only 13 % of true mu-. Flipping it here
          // keeps the convention where a consumer expects it: q/p < 0
          // means a negative particle.
          m.qOverP = static_cast<float>(-bv[Acts::eBoundQOverP] *
                                        Acts::UnitConstants::GeV);
          m.varPhi = static_cast<float>(
              cov(Acts::eBoundPhi, Acts::eBoundPhi));
          m.varQoP = static_cast<float>(
              cov(Acts::eBoundQOverP, Acts::eBoundQOverP) *
              Acts::UnitConstants::GeV * Acts::UnitConstants::GeV);
          m.varTanL = (s2 > 1e-12)
              ? static_cast<float>(
                    cov(Acts::eBoundTheta, Acts::eBoundTheta) / (s2 * s2))
              : 0.f;
          return m;
        };
        // Detector of the most upstream state, and the smoothed parameters of
        // the most upstream MTC state: see the AtFirstHit note after the loop.
        int firstHitDet = -1;
        const Acts::Surface* firstHitSurf = nullptr;
        std::optional<Acts::BoundTrackParameters> mtcFront;
        float mtcFrontZ = 0.f;
        while (true) {
          auto ts = mutableTraj.getTrackState(tipIdx);
          if (ts.hasCalibrated()) {
            int stateDet = -1;
            // Point the Track at the TrackerHit3D this state was fitted to.
            // Without it a written track carries only geometry, and nothing
            // downstream can say which particle built it: MC-truth studies had
            // to parse the [SegDump] log lines, and SND-PFA's muon corridor
            // needs the same join at run time. The hit objects live in the
            // input measurement collections, which job4 also writes out, so
            // the relation resolves when the file is read back.
            try {
              const std::size_t mIdx =
                  ts.getUncalibratedSourceLink().template get<SeqSourceLink>().index;
              if (mIdx < measurements.size()) {
                const auto& m = measurements[mIdx];
                stateDet = m.detectorID;
                const edm4hep::TrackerHit3DCollection* srcColl =
                    (m.detectorID == 0) ? stHits :
                    (m.detectorID == 1) ? spHits : mtcHits;
                if (srcColl && m.srcIndex >= 0 &&
                    static_cast<std::size_t>(m.srcIndex) < srcColl->size()) {
                  track.addToTrackerHits((*srcColl)[m.srcIndex]);
                }
              }
            } catch (const std::exception&) {
              // A state without a usable source link is not fatal here: the
              // geometry of the track is still written.
            }

            edm4hep::TrackState edm4ts;
            edm4ts.location = edm4hep::TrackState::AtOther;
            edm4ts.D0       = 0.0f;
            edm4ts.Z0       = static_cast<float>(ts.chi2());
            const auto& surf  = ts.referenceSurface();
            const float beamZ = static_cast<float>(surf.center(gctx).x());

            // Stereo detection: R * localY projected on ACTS z is sin(+-alpha);
            // zero on the flat SiTarget/SiPad/combined-MTC surfaces.
            const Acts::Vector3 localYinGlobal =
                surf.transform(gctx).rotation() * Acts::Vector3::UnitY();
            const double stereoTiltZ = localYinGlobal.z();
            edm4ts.omega = static_cast<float>(stereoTiltZ);

            // Local -> DD4hep through the surface's own transform. ACTS global
            // is (beam, ddY, ddX), so ddX = g.z(), ddY = g.y(). This used to be
            // hand-written trig with ddX = +loc0*cos(alpha), the mirror image
            // of the real frame (loc0 = -ddX, see SeqCalibrator): every track
            // was drawn reflected in x, invisible while the fit only ever
            // found near-axis tracks and glaring once it found the GENIE
            // event-1 muon at x = -138 mm.
            auto toDD = [&](double l0, double l1) {
              const Acts::Vector3 g = surf.localToGlobal(
                  gctx, Acts::Vector2(l0, l1), Acts::Vector3::UnitX());
              return std::pair<float, float>{static_cast<float>(g.z()),
                                             static_cast<float>(g.y())};
            };

            if (ts.hasSmoothed() || ts.hasFiltered()) {
              const Acts::BoundVector bv =
                  ts.hasSmoothed() ? ts.smoothed() : ts.filtered();
              if (ts.hasSmoothed() &&
                  saneParams(ts.smoothed(), ts.smoothedCovariance())) {
                const auto cov = ts.smoothedCovariance();
                const MomState m = momFrom(surf, bv, cov, beamZ);
                if (!firstHit.valid || m.beamZ < firstHit.beamZ) {
                  firstHit = m;
                  firstHitDet = stateDet;
                  firstHitSurf = &surf;
                }
                if (stateDet == 2 && (!mtcFront || beamZ < mtcFrontZ)) {
                  mtcFront.emplace(surf.getSharedPtr(), bv,
                                   Acts::BoundSquareMatrix(cov),
                                   Acts::ParticleHypothesis::muon());
                  mtcFrontZ = beamZ;
                }
                if (!lastHit.valid  || m.beamZ > lastHit.beamZ)  lastHit  = m;
              }
              edm4ts.phi = static_cast<float>(bv[Acts::eBoundPhi]);
              edm4ts.tanLambda = ts.hasSmoothed()
                  ? static_cast<float>(std::tan(M_PI / 2.0 - bv[Acts::eBoundTheta]))
                  : 0.0f;
              const double l0 = bv[Acts::eBoundLoc0];
              const double l1 = bv[Acts::eBoundLoc1];
              edm4ts.D0 = static_cast<float>(l0);
              const auto [ddX, ddY] = toDD(l0, l1);
              edm4ts.referencePoint = edm4hep::Vector3f{ddX, ddY, beamZ};
            } else {
              edm4ts.phi = 0.0f;
              edm4ts.tanLambda = 0.0f;
              edm4ts.referencePoint = edm4hep::Vector3f{0.f, 0.f, beamZ};
            }
            collected.push_back(edm4ts);
          }
          if (!ts.hasPrevious()) break;
          tipIdx = ts.previous();
        }

        // Pair-average MTC U/V partners. On a SciFi strip surface only loc0 is
        // updated; the bound-to-global rotation then maps the untouched loc1
        // into +-sin(alpha) in global x with the sign flipping between U and V
        // — the visible zigzag. Averaging the partners cancels it to first
        // order. omega=0 marks the result as "already paired".
        std::sort(collected.begin(), collected.end(),
                  [](const edm4hep::TrackState& a, const edm4hep::TrackState& b) {
                    return a.referencePoint.z < b.referencePoint.z;
                  });
        for (std::size_t i = 0; i < collected.size(); ) {
          bool didPair = false;
          if (i + 1 < collected.size()) {
            const auto& a = collected[i];
            const auto& b = collected[i + 1];
            const float dz = std::abs(a.referencePoint.z - b.referencePoint.z);
            if (std::abs(a.omega) > 0.01f && std::abs(b.omega) > 0.01f &&
                a.omega * b.omega < 0.0f && dz < 5.0f) {
              edm4hep::TrackState avg;
              avg.location  = edm4hep::TrackState::AtOther;
              avg.D0        = 0.0f;
              avg.Z0        = a.Z0 + b.Z0;
              avg.omega     = 0.0f;
              avg.phi       = 0.5f * (a.phi + b.phi);
              avg.tanLambda = 0.5f * (a.tanLambda + b.tanLambda);
              avg.referencePoint = edm4hep::Vector3f{
                  0.5f * (a.referencePoint.x + b.referencePoint.x),
                  0.5f * (a.referencePoint.y + b.referencePoint.y),
                  0.5f * (a.referencePoint.z + b.referencePoint.z)};
              track.addToTrackStates(avg);
              i += 2;
              didPair = true;
            }
          }
          if (!didPair) { track.addToTrackStates(collected[i]); ++i; }
        }

        auto addMomState = [&track](const MomState& m, int location) {
          if (!m.valid) return;
          edm4hep::TrackState ms{};
          ms.location  = location;
          ms.D0        = 0.0f;
          ms.Z0        = 0.0f;
          ms.phi       = m.phi;
          ms.tanLambda = m.tanLambda;
          ms.omega     = m.qOverP;   // q/p [1/GeV], see the note above
          ms.referencePoint = edm4hep::Vector3f{m.ddX, m.ddY, m.beamZ};
          ms.setCovMatrix(m.varPhi,  edm4hep::TrackParams::phi,
                          edm4hep::TrackParams::phi);
          ms.setCovMatrix(m.varQoP,  edm4hep::TrackParams::omega,
                          edm4hep::TrackParams::omega);
          ms.setCovMatrix(m.varTanL, edm4hep::TrackParams::tanLambda,
                          edm4hep::TrackParams::tanLambda);
          track.addToTrackStates(ms);
        };
        // A spliced track takes its MOMENTUM from its MTC segment's own fit,
        // not from the combined refit. The combined refit linearises the
        // energy loss in the upstream tungsten at its start momentum; started
        // from the seed prior, that dragged q/p in the MTC too (30 GeV gun
        // muons: 2.4-11 GeV at the MTC front). It now starts from the MTC
        // q/p (see tryChain), but the MTC segment remains the one fit whose
        // q/p is measured with nothing unmeasured upstream to bias it.
        if (momIdx) {
          const auto mt = tracks.getTrack(*momIdx);
          MomState mFirst, mLast;
          std::optional<Acts::BoundTrackParameters> mFront;
          float mFrontZ = 0.f;
          for (const auto& ts : mt.trackStatesReversed()) {
            if (!ts.typeFlags().test(Acts::TrackStateFlag::MeasurementFlag)) continue;
            if (ts.typeFlags().test(Acts::TrackStateFlag::OutlierFlag)) continue;
            if (!ts.hasSmoothed()) continue;
            if (!saneParams(ts.smoothed(), ts.smoothedCovariance())) continue;
            const auto& sf = ts.referenceSurface();
            const float z = static_cast<float>(sf.center(gctx).x());
            const MomState m = momFrom(sf, ts.smoothed(), ts.smoothedCovariance(), z);
            if (!mFirst.valid || z < mFirst.beamZ) {
              mFirst = m;
              mFront.emplace(sf.getSharedPtr(), ts.smoothed(),
                             Acts::BoundSquareMatrix(ts.smoothedCovariance()),
                             Acts::ParticleHypothesis::muon());
              mFrontZ = z;
            }
            if (!mLast.valid || z > mLast.beamZ) mLast = m;
          }
          if (mLast.valid) {
            lastHit   = mLast;
            mtcFront  = mFront;
            mtcFrontZ = mFrontZ;
            if (firstHitDet == 2) firstHit = mFirst;
          }
        }

        // AtFirstHit of a track that begins upstream of the MTC. There is no
        // field there, so the combined refit's smoothed q/p is not a
        // measurement (from a seed-prior start, an 84 GeV muon came out at
        // 1.6 GeV). The momentum IS measured from the first MTC state on, so
        // carry that state back to the first hit with the same material
        // model the fit uses (mean Bethe + radiative loss,
        // multiple scattering for the covariance). Single muons through the
        // full target: the loss between the gun and the end of the MTC is
        // 5.5 / 6.1 / 7.5 GeV at 10 / 30 / 100 GeV, which the PFA's MIP
        // corridor estimate (3.3-3.9 GeV) under-counts by half.
        if (mtcFront && firstHitSurf != nullptr && firstHitDet != 2) {
          const double xFirst = firstHitSurf->center(gctx).x();
          auto res = backPropagate(*mtcFront, *firstHitSurf);
          if (res && res->covariance()) {
            const auto& ep = *res;
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " AtFirstHit back-prop: MTC front x=" << mtcFrontZ
                    << " q/p=" << mtcFront->parameters()[Acts::eBoundQOverP]
                    << " -> first hit x=" << xFirst
                    << " q/p=" << ep.parameters()[Acts::eBoundQOverP] << endmsg;
            firstHit = momFrom(*firstHitSurf, ep.parameters(), *ep.covariance(),
                               firstHit.beamZ);
          } else {
            debug() << "[ACTSSequentialTracker] evt=" << evtNum
                    << " AtFirstHit back-propagation from the MTC failed; "
                    << "state left at the combined fit's" << endmsg;
          }
        }
        addMomState(firstHit, edm4hep::TrackState::AtFirstHit);
        addMomState(lastHit,  edm4hep::TrackState::AtLastHit);
      } catch (const std::exception& e) {
        warning() << "[ACTSSequentialTracker] evt=" << evtNum
                  << " trackStates iteration failed: " << e.what() << endmsg;
      }
    };

    // The line a written track gives the vertex search (PHASE 4.5): its most
    // upstream smoothed SiTarget state. `coll`/`index` say where it was written.
    std::vector<VtxLine> vtxLines;
    auto addVtxLine = [&](Acts::TrackIndexType idx, double chi2, int ndf,
                          int coll, std::size_t index) {
      if (!m_vertexFinding.value()) return;
      const auto t = tracks.getTrack(idx);
      int nSiT = 0;
      std::optional<VtxLine> line;
      for (const auto& ts : t.trackStatesReversed()) {
        if (!ts.typeFlags().test(Acts::TrackStateFlag::MeasurementFlag)) continue;
        if (ts.typeFlags().test(Acts::TrackStateFlag::OutlierFlag)) continue;
        if (!ts.hasSmoothed() || !ts.hasCalibrated()) continue;
        std::size_t mIdx = measurements.size();
        try {
          mIdx = ts.getUncalibratedSourceLink().template get<SeqSourceLink>().index;
        } catch (const std::exception&) { continue; }
        if (mIdx >= measurements.size() || measurements[mIdx].detectorID != 0) continue;
        ++nSiT;
        if (!saneParams(ts.smoothed(), ts.smoothedCovariance())) continue;
        const auto& surf = ts.referenceSurface();
        const double x = surf.center(gctx).x();
        if (line && x >= line->x0) continue;
        const auto& bv  = ts.smoothed();
        const auto& cov = ts.smoothedCovariance();
        const Acts::Vector3 g = surf.localToGlobal(
            gctx, Acts::Vector2(bv[Acts::eBoundLoc0], bv[Acts::eBoundLoc1]),
            Acts::Vector3::UnitX());
        const double phi = bv[Acts::eBoundPhi], theta = bv[Acts::eBoundTheta];
        const Acts::Vector3 d = Acts::makeDirectionFromPhiTheta(phi, theta);
        if (std::abs(d.x()) < 1e-3) continue;
        // ty = tan(phi), tz = cot(theta) / cos(phi): first-order propagation.
        const double cphi = std::cos(phi), sth = std::sin(theta);
        VtxLine l;
        l.x0 = x; l.y0 = g.y(); l.z0 = g.z();
        l.ty = d.y() / d.x(); l.tz = d.z() / d.x();
        l.varPos = 0.5 * (cov(Acts::eBoundLoc0, Acts::eBoundLoc0) +
                          cov(Acts::eBoundLoc1, Acts::eBoundLoc1));
        l.varTy = cov(Acts::eBoundPhi, Acts::eBoundPhi) / std::pow(cphi, 4);
        l.varTz = cov(Acts::eBoundTheta, Acts::eBoundTheta) /
                  (std::pow(sth, 4) * cphi * cphi);
        line = l;
      }
      if (!line || nSiT < m_vtxMinHits.value()) return;
      // A fit worse than its errors say: its errors are too small.
      const double scale = std::max(1.0, chi2 / std::max(1, ndf));
      line->varPos *= scale; line->varTy *= scale; line->varTz *= scale;
      line->varPos += std::pow(m_vtxPosFloor.value(), 2);
      line->coll = coll;
      line->index = static_cast<int>(index);
      vtxLines.push_back(*line);
    };

    for (const auto& g : globals) {
      std::optional<Acts::TrackIndexType> mtcSeg;
      for (std::size_t si : g.members)
        if (segments[si].det == 2) mtcSeg = segments[si].idx;
      writeTrack(globalOut, g.idx, g.chi2, g.ndf, g.seedX, g.seedY, g.typeMask,
                 mtcSeg);
      addVtxLine(g.idx, g.chi2, g.ndf, 3, globalOut->size() - 1);
    }

    // PromoteUnspliced: a segment is eligible only if EVERY detector it could
    // have spliced through found zero segments this event -- "nothing to
    // match against", not "a match was attempted and lost". SiTarget(0) and
    // MTC(2) each have one neighbour (SiPad); SiPad(1) has two, and needs
    // both empty (a segment that could have linked upstream but failed while
    // its downstream neighbour is genuinely empty is still a failed match,
    // not an absent one).
    std::array<std::size_t, 3> nSegByDet{0, 0, 0};
    for (const auto& s : segments) if (!s.extension) ++nSegByDet[s.det];
    static const std::array<std::vector<int>, 3> kNeighbours{
        std::vector<int>{1}, std::vector<int>{0, 2}, std::vector<int>{1}};
    auto hasNoSpliceCandidate = [&](int det) {
      for (int n : kNeighbours[det])
        if (nSegByDet[n] != 0) return false;
      return true;
    };

    std::array<int, 3> nLocal{0, 0, 0};
    int nPromoted = 0;
    for (const auto& s : segments) {
      if (s.spliced) continue;
      if (s.extension) continue;   // only meaningful as part of a chain
      if (m_promoteUnspliced.value() && hasNoSpliceCandidate(s.det)) {
        writeTrack(globalOut, s.idx, s.chi2, s.ndf, s.seedX, s.seedY,
                   1 << s.det);
        addVtxLine(s.idx, s.chi2, s.ndf, 3, globalOut->size() - 1);
        ++nPromoted;
        continue;
      }
      writeTrack(localOut[s.det], s.idx, s.chi2, s.ndf, s.seedX, s.seedY,
                 1 << s.det);
      addVtxLine(s.idx, s.chi2, s.ndf, s.det, localOut[s.det]->size() - 1);
      ++nLocal[s.det];
    }

    // =====================================================================
    // PHASE 4.5 — vertices from the written tracks (see vtx::find)
    // =====================================================================
    // The windows are in layer pitches of the SiTarget as this event's
    // measurements see it, so a geometry with other spacing needs no retune.
    std::size_t nVertices = 0;
    bool hitVertex = false;
    if (m_vertexFinding.value()) {
      std::map<int, std::pair<double, int>> layerX;   // ordinal -> (sum x, n)
      for (const auto& m : measurements) {
        if (m.detectorID != 0 || !m.surface) continue;
        auto& e = layerX[m_geoSvc->layerOrdinalOf(m.surface)];
        e.first += m.surface->center(gctx).x();
        ++e.second;
      }
      std::vector<double> pitches;
      for (auto it = layerX.begin(); it != layerX.end(); ++it) {
        const auto nx = std::next(it);
        if (nx == layerX.end()) break;
        pitches.push_back((nx->second.first / nx->second.second -
                           it->second.first / it->second.second) /
                          (nx->first - it->first));
      }
      if (!pitches.empty()) {
        std::nth_element(pitches.begin(), pitches.begin() + pitches.size() / 2,
                         pitches.end());
        const double pitch = std::abs(pitches[pitches.size() / 2]);
        VtxConfig vc;
        vc.trackChi2   = m_vtxTrackChi2.value();
        vc.maxGap      = m_vtxMaxGapLayers.value() * pitch;
        vc.tol         = 0.5 * pitch;
        vc.maxVertices = m_vtxMaxVertices.value();
        if (msgLevel(MSG::DEBUG))
          for (const auto& l : vtxLines)
            debug() << "[vtxline] evt=" << evtNum << " pitch=" << pitch << " x0=" << l.x0
                    << " y0=" << l.y0 << " z0=" << l.z0 << " ty=" << l.ty << " tz=" << l.tz
                    << " varPos=" << l.varPos << " varTy=" << l.varTy << " varTz=" << l.varTz
                    << " coll=" << l.coll << endmsg;
        std::vector<VtxFit> found;
        if (vtxLines.size() >= 2) found = vtx::find(vtxLines, vc);

        // The vertex from the strip hits (hitvtx::find), for the primary.
        std::optional<VtxFit> primary;
        std::size_t mergedTrackVertex = found.size();
        if (m_vertexFromHits.value()) {
          auto& V = hitVtxPlanes;
          const auto& axis = hitVtxAxis;
          // hitvtx::find returns (beam, view-1 coordinate, view-0 coordinate).
          // (A view without hits leaves its axis at -1: nothing to find, not a fault.)
          if (axis[0] >= 0 && axis[1] >= 0 && (axis[0] != 2 || axis[1] != 1))
            warning() << "[ACTSSequentialTracker] hit vertex skipped: strip views measure "
                      << "ACTS axes " << axis[0] << "/" << axis[1] << ", expected 2/1" << endmsg;
          if (axis[0] == 2 && axis[1] == 1) {
            HitVtxConfig hc;
            hc.groupMin      = m_vtxHitGroupMin.value();
            hc.groupWidth    = m_vtxHitGroupWidth.value();
            hc.continueWidth = m_vtxHitContinueWidth.value();
            hc.backWidth     = m_vtxHitGroupWidth.value();
            hc.slopeMax      = m_seedSlopeMax.value();
            hc.pitch         = pitch;
            hc.back          = m_hitVtxBack;
            const auto hv = hitvtx::find(V, hc);
            if (msgLevel(MSG::DEBUG)) {
              std::size_t n0 = 0, n1 = 0;
              for (const auto& p : V[0]) n0 += p.u.size();
              for (const auto& p : V[1]) n1 += p.u.size();
              debug() << "[hitvtx] evt=" << evtNum << " hits=" << n0 << "/" << n1
                      << " planes=" << V[0].size() << "/" << V[1].size();
              if (hv) debug() << " vertex=" << hv->x() << "," << hv->y() << "," << hv->z();
              debug() << endmsg;
            }
            if (hv) {
              VtxFit f;
              f.pos = *hv;
              f.cov = Eigen::Matrix3d::Zero();
              f.cov(0, 0) = m_hitVtxDepthVar;
              f.cov(1, 1) = f.cov(2, 2) = std::pow(m_vtxHitGroupWidth.value(), 2) / 12.0;
              // A track vertex at the same place has the better transverse
              // position (long lever arms): take it, and its members.
              for (std::size_t k = 0; k < found.size(); ++k) {
                const auto& t = found[k];
                if (std::abs(t.pos.x() - f.pos.x()) < pitch &&
                    std::hypot(t.pos.y() - f.pos.y(), t.pos.z() - f.pos.z()) <
                        m_vtxHitTrackMaxDr.value()) {
                  f.pos.y() = t.pos.y(); f.pos.z() = t.pos.z();
                  f.cov.block<2, 2>(1, 1) = t.cov.block<2, 2>(1, 1);
                  f.chi2 = t.chi2;
                  f.members = t.members;
                  mergedTrackVertex = k;
                  break;
                }
              }
              primary = std::move(f);
            }
          }
        }

        auto writeVertex = [&](const VtxFit& f, int type) {
          auto v = vertexOut->create();
          v.setType(type);
          v.setChi2(static_cast<float>(f.chi2));
          v.setNdf(f.members.size() >= 2 ? static_cast<int>(2 * f.members.size()) - 3 : 0);
          // ACTS global (beam, ddY, ddX) -> DD4hep (x, y, z).
          v.setPosition(edm4hep::Vector3f{static_cast<float>(f.pos.z()),
                                          static_cast<float>(f.pos.y()),
                                          static_cast<float>(f.pos.x())});
          const int dd[3] = {2, 1, 0};   // DD4hep axis -> ACTS axis
          edm4hep::CovMatrix3f cm;
          for (int i = 0, n = 0; i < 3; ++i)
            for (int j = 0; j <= i; ++j, ++n)
              cm.values[n] = static_cast<float>(f.cov(dd[i], dd[j]));
          v.setCovMatrix(cm);
          for (std::size_t i : f.members) {
            v.addToParameters(static_cast<float>(vtxLines[i].coll));
            v.addToParameters(static_cast<float>(vtxLines[i].index));
          }
          ++nVertices;
        };
        if (primary) {
          writeVertex(*primary, 1);
          hitVertex = true;
        }
        for (std::size_t k = 0; k < found.size(); ++k)
          if (k != mergedTrackVertex) writeVertex(found[k], !primary && k == 0 ? 1 : 0);
      }
    }

    info() << "[ACTSSequentialTracker] evt=" << evtNum
           << " measurements=" << measurements.size()
           << " segments=" << segments.size()
           << " merged=" << nMerged
           << " extended=" << nExtended
           << " proxdup=" << nProxDup
           << " links=" << takenLinks.size() << "/" << links.size()
           << " global=" << globals.size()
           << " promoted=" << nPromoted
           << " local(SiT/SiP/MTC)=" << nLocal[0] << "/" << nLocal[1]
           << "/" << nLocal[2]
           << " vertices=" << nVertices << (hitVertex ? " (hit primary)" : "") << endmsg;

    return StatusCode::SUCCESS;
  } catch (const std::exception& e) {
    error() << "[ACTSSequentialTracker] Exception in execute(): "
            << e.what() << endmsg;
    return StatusCode::FAILURE;
  } catch (...) {
    error() << "[ACTSSequentialTracker] Unknown exception in execute()." << endmsg;
    return StatusCode::FAILURE;
  }
}

// ---------------------------------------------------------------------------
// finalize()
// ---------------------------------------------------------------------------

StatusCode ACTSSequentialTracker::finalize() {
  try {
    m_siTargetHandle.reset();
    m_siPadHandle.reset();
    m_mtcHandle.reset();
    for (auto& h : m_localHandles) h.reset();
    m_globalHandle.reset();
    m_vertexHandle.reset();
    info() << "[ACTSSequentialTracker] Done. Total events processed: "
           << m_eventCount.load() << endmsg;
    return Gaudi::Algorithm::finalize();
  } catch (const std::exception& e) {
    error() << "[ACTSSequentialTracker] Exception in finalize(): "
            << e.what() << endmsg;
    return StatusCode::FAILURE;
  } catch (...) {
    error() << "[ACTSSequentialTracker] Unknown exception in finalize()." << endmsg;
    return StatusCode::FAILURE;
  }
}

DECLARE_COMPONENT(ACTSSequentialTracker)
