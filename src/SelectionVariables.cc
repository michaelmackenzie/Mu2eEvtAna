//
// Variable registry for the JSON selection sets: names --> accessors on the analyzer's event and track structures.
// To add a variable, add one line to the list in Variables() and a row to the README table.
//
#include "Mu2eEvtAna/inc/SelectionConfig.hh"
#include "Mu2eEvtAna/inc/ConvAna.hh"
#include "Mu2eEvtAna/inc/Track_t.hh"
#include "Mu2eEvtAna/inc/PartnerDts.hh"

#include <cmath>

namespace Mu2eEvtAna {
  namespace {
    using Ctx = SelectionContext;
    using Vec = std::vector<double>;

    SelectionVariable Scalar(const char* name, const char* units, const char* desc, std::function<double(const Ctx&)> fn) {
      SelectionVariable v;
      v.name = name; v.units = units; v.description = desc; v.scalar = std::move(fn);
      return v;
    }
    SelectionVariable Multi(const char* name, const char* units, const char* desc, std::function<void(const Ctx&, Vec&)> fn) {
      SelectionVariable v;
      v.name = name; v.units = units; v.description = desc; v.is_vector = true; v.vector = std::move(fn);
      return v;
    }

    // Another good downstream/upstream track in the event that vetoes the candidate (same definitions as the track IDs)
    bool UpstreamVeto(const Ctx& c) {
      const auto* ana = c.ana;
      for(int i = 0; i < ana->evt_.ntracks_; ++i) {
        const Track_t* alt = &ana->tracks_[i];
        if(alt == c.trk || !alt->IsGood()) continue;
        if(alt->PZFront() < 0.f) {
          const float dt = c.trk->TFront() - alt->TFront();
          if(!(dt < 40.f || dt > 110.f)) return true; // reflection candidate
        }
      }
      return false;
    }
    // Nearest-in-time other good upstream track: the signed time difference (track minus other, ns) with the smallest
    // magnitude among good tracks with negative pz at the tracker front that are more than 25 ns earlier than the
    // candidate. Read from the value the analyzer stores per downstream electron track (-10000 if there is no such track).
    // Same quantity as the per-track tree branch of the sparse trees.
    double UpstreamDt(const Ctx& c) { return c.trk->min_upstream_dt_; }
    // Same for the nearest other good downstream track of the same particle hypothesis (any time, either sign).
    double MultiTrackDt(const Ctx& c) { return c.trk->min_multitrk_dt_; }

    // Track time minus the time of the CRV coincidence clusters: the value of smallest magnitude in each definition
    // (-10000 if the event has no CRV cluster, so it never falls in a window around zero).
    struct CRVDts { float raw = -10000.f, prior = -10000.f, propagated = -10000.f; };
    CRVDts CRVTimeDiffs(const Ctx& c) {
      CRVDts d;
      const float t0 = c.trk->TFront();
      for(int i = 0; i < c.ana->evt_.ncrv_clusters_; ++i) {
        const CRVCluster_t* stub = &c.ana->crv_clusters_[i];
        const float raw_dt = t0 - stub->Time();
        if(std::fabs(raw_dt) < std::fabs(d.raw)) d.raw = raw_dt;
        if(raw_dt > 0.f && (d.prior < 0.f || raw_dt < d.prior)) d.prior = raw_dt; // latest cluster before the track
        const float dt_cal = t0 - stub->TimeViaCaloFront(); // CRV time propagated to the calorimeter front
        const float dt_st  = t0 - stub->TimeViaSTBack();    // and to the stopping target
        const float dt = (std::fabs(dt_cal) < std::fabs(dt_st)) ? dt_cal : dt_st;
        if(std::fabs(dt) < std::fabs(d.propagated)) d.propagated = dt;
      }
      return d;
    }
    // Every partner within the storage window (PartnerDts.hh), as in the array branches of the sparse tree
    template<typename F> void Partners(const Ctx& c, Vec& out, F fill) {
      std::vector<float> v;
      fill(v);
      for(float x : v) out.push_back(x);
    }
    bool MultiTrack(const Ctx& c) {
      const auto* ana = c.ana;
      for(int i = 0; i < ana->evt_.ntracks_; ++i) {
        const Track_t* alt = &ana->tracks_[i];
        if(alt == c.trk || !alt->IsGood()) continue;
        if(std::abs(alt->FitPDG()) == 11 && alt->PZFront() > 0.f) {
          const float dt = c.trk->TFront() - alt->TFront();
          if(!(std::fabs(dt) > 150.)) return true; // another electron-like track in time
        }
      }
      return false;
    }
  }

  const std::vector<SelectionVariable>& SelectionConfig::Variables() {
    static const std::vector<SelectionVariable> vars = {
      // Candidate track (reconstructed quantities at the tracker front unless noted)
      Scalar("trk.p"          , "MeV/c", "momentum at the tracker front"                    , [](const Ctx& c) { return c.trk->PFront(); }),
      Scalar("trk.pt"         , "MeV/c", "transverse momentum at the tracker front"         , [](const Ctx& c) { return c.trk->PTFront(); }),
      Scalar("trk.pz"         , "MeV/c", "longitudinal momentum at the tracker front"       , [](const Ctx& c) { return c.trk->PZFront(); }),
      Scalar("trk.t0"         , "ns"   , "track time at the tracker front"                  , [](const Ctx& c) { return c.trk->TFront(); }),
      Scalar("trk.t0err"      , "ns"   , "track time uncertainty at the tracker middle"     , [](const Ctx& c) { return c.trk->TErrMiddle(); }),
      Scalar("trk.charge"     , ""     , "fit charge (+1 or -1)"                            , [](const Ctx& c) { return c.trk->Charge(); }),
      Scalar("trk.fit_pdg"    , ""     , "fit particle hypothesis PDG ID"                   , [](const Ctx& c) { return c.trk->FitPDG(); }),
      Scalar("trk.d0"         , "mm"   , "transverse impact parameter at the tracker front" , [](const Ctx& c) { return c.trk->D0Front(); }),
      Scalar("trk.rmax"       , "mm"   , "maximum helix radius at the tracker front"        , [](const Ctx& c) { return c.trk->RMaxFront(); }),
      Scalar("trk.tdip"       , ""     , "tan(dip angle) at the tracker front"              , [](const Ctx& c) { return c.trk->TanDipFront(); }),
      Scalar("trk.cos_theta"  , ""     , "cos(polar angle) at the tracker front"            , [](const Ctx& c) { return c.trk->CosThetaFront(); }),
      Scalar("trk.nactive"    , ""     , "number of active hits in the fit"                 , [](const Ctx& c) { return c.trk->NActive(); }),
      Scalar("trk.fitcon"     , ""     , "fit consistency (chi^2 probability)"              , [](const Ctx& c) { return c.trk->FitCon(); }),
      Scalar("trk.trkqual"    , ""     , "official track quality (EventNtuple)"             , [](const Ctx& c) { return c.trk->TrkQual(); }),
      Scalar("trk.alt_trkqual", ""     , "locally evaluated track quality MVA"              , [](const Ctx& c) { return c.trk->AltTrkQual(); }),
      Scalar("trk.pid"        , ""     , "official track + calorimeter PID score"           , [](const Ctx& c) { return c.trk->PID(); }),
      Scalar("trk.alt_pid"    , ""     , "locally evaluated track + calorimeter PID MVA"    , [](const Ctx& c) { return c.trk->AltPID(); }),
      Scalar("trk.trkpid"     , ""     , "official tracker-only PID score"                  , [](const Ctx& c) { return c.trk->TrkPID(); }),
      Scalar("trk.alt_trkpid" , ""     , "locally evaluated tracker-only PID MVA"           , [](const Ctx& c) { return c.trk->AltTrkPID(); }),
      Scalar("trk.cosmic_id"  , ""     , "locally evaluated cosmic-ID MVA"                  , [](const Ctx& c) { return c.trk->CosmicID(); }),
      Scalar("trk.cluster_e"  , "MeV"  , "energy of the associated calorimeter cluster (0 if none)", [](const Ctx& c) { return c.trk->ECluster(); }),
      Scalar("trk.cluster_dt" , "ns"   , "time of the associated calorimeter cluster minus the track time at the calorimeter (-1e6 if no cluster)", [](const Ctx& c) { return c.trk->Dt(); }),
      Scalar("trk.ep"         , ""     , "calorimeter cluster energy / track momentum"      , [](const Ctx& c) { return c.trk->EPFront(); }),
      Scalar("trk.tz_slope"   , ""     , "slope of the track time vs z"                     , [](const Ctx& c) { return c.trk->TZSlope(); }),
      Scalar("trk.st_boundary", ""     , "1 if the track crosses the stopping target boundary, else 0", [](const Ctx& c) { return c.trk->STBoundary() ? 1. : 0.; }),
      Scalar("trk.n_st_inter" , ""     , "number of stopping-target foil intersections"     , [](const Ctx& c) { return c.trk->NSTInter(); }),
      Scalar("trk.opa_inter"  , ""     , "1 if the track intersects the OPA, else 0"        , [](const Ctx& c) { return c.trk->OPAInter() ? 1. : 0.; }),
      Scalar("trk.tsda_inter" , ""     , "1 if the track intersects the TSDA, else 0"       , [](const Ctx& c) { return c.trk->TSDAInter() ? 1. : 0.; }),
      Scalar("trk.upstream_veto", ""   , "1 if an upstream track makes this a reflection candidate (dt in [40,110] ns), else 0", [](const Ctx& c) { return UpstreamVeto(c) ? 1. : 0.; }),
      Scalar("trk.multi_trk"  , ""     , "1 if another downstream electron-like track is within 150 ns, else 0", [](const Ctx& c) { return MultiTrack(c) ? 1. : 0.; }),
      Scalar("trk.crv_best_dt", "ns"   , "track t0 minus the time of the best-matched CRV cluster (-10000 if none)", [](const Ctx& c) {
        const auto* stub = c.trk->BestCRVStub(0);
        return stub ? double(c.trk->TFront() - stub->Time()) : -10000.;
      }),
      // Continuous veto-window variables: a window is a cut such as {"var": "trk.upstream_dt", "outside": [40, 110]}
      Scalar("trk.upstream_dt", "ns"   , "track t0 minus the t0 of the nearest other good upstream track more than 25 ns earlier (-10000 if none)", [](const Ctx& c) { return UpstreamDt(c); }),
      Scalar("trk.multitrk_dt", "ns"   , "track t0 minus the t0 of the nearest other good downstream track of the same hypothesis (-10000 if none)", [](const Ctx& c) { return MultiTrackDt(c); }),
      Scalar("trk.crv_raw_dt" , "ns"   , "track t0 minus the time of the CRV cluster nearest in time (-10000 if no CRV cluster)", [](const Ctx& c) { return CRVTimeDiffs(c).raw; }),
      Scalar("trk.crv_prior_dt", "ns"  , "track t0 minus the time of the latest CRV cluster before the track, > 0 (-10000 if none)", [](const Ctx& c) { return CRVTimeDiffs(c).prior; }),
      Scalar("trk.crv_dt"     , "ns"   , "track t0 minus the CRV cluster time propagated to the calorimeter front or stopping target, nearest in time (-10000 if no CRV cluster)", [](const Ctx& c) { return CRVTimeDiffs(c).propagated; }),
      Multi ("crv.dt"         , "ns"   , "track t0 minus the time of each CRV coincidence cluster within 1000 ns (one value per cluster)",
             [](const Ctx& c, Vec& out) { Partners(c, out, [&](std::vector<float>& v) { PartnerDts::CRVRaw(c.trk, c.ana->crv_clusters_, c.ana->evt_.ncrv_clusters_, v); }); }),

      // Every partner within the storage window: a window is a cut such as {"var": "trk.upstream_dts", "quant": "none", "min": 40, "max": 110}
      Multi ("trk.upstream_dts", "ns"  , "track t0 minus the t0 of each other good upstream track within 1000 ns (one value per track)",
             [](const Ctx& c, Vec& out) { Partners(c, out, [&](std::vector<float>& v) { PartnerDts::Upstream(c.trk, c.ana->tracks_, c.ana->evt_.ntracks_, v); }); }),
      Multi ("trk.multitrk_dts", "ns"  , "track t0 minus the t0 of each other good downstream track of the same hypothesis within 1000 ns (one value per track)",
             [](const Ctx& c, Vec& out) { Partners(c, out, [&](std::vector<float>& v) { PartnerDts::MultiTrack(c.trk, c.ana->tracks_, c.ana->evt_.ntracks_, v); }); }),
      Multi ("crv.prop_dt"     , "ns"  , "track t0 minus the CRV cluster time propagated to the calorimeter front or stopping target, for each cluster within 1000 ns",
             [](const Ctx& c, Vec& out) { Partners(c, out, [&](std::vector<float>& v) { PartnerDts::CRVPropagated(c.trk, c.ana->crv_clusters_, c.ana->evt_.ncrv_clusters_, v); }); }),

      // Event
      Scalar("evt.apr"        , ""     , "1 if the APR trigger fired, else 0"               , [](const Ctx& c) { return c.ana->evt_.passed_apr_ ? 1. : 0.; }),
      Scalar("evt.cpr"        , ""     , "1 if the CPR trigger fired, else 0"               , [](const Ctx& c) { return c.ana->evt_.passed_cpr_ ? 1. : 0.; }),
      Scalar("evt.trigger"    , ""     , "1 if the APR or CPR trigger fired, else 0"        , [](const Ctx& c) { return (c.ana->evt_.passed_apr_ || c.ana->evt_.passed_cpr_) ? 1. : 0.; }),
      Scalar("evt.is_offspill", ""     , "1 for an off-spill sample (no upper t0 edge applies), else 0", [](const Ctx& c) { return c.ana->is_offspill_ ? 1. : 0.; }),
      Scalar("evt.is_dio_like", ""     , "1 for DIO, flat e- and mock-data ensemble samples, else 0", [](const Ctx& c) {
        const auto d = c.ana->dataset_;
        return (d == ConvAna::kDIO || d == ConvAna::kFlatMinus || d == ConvAna::kEnsemble) ? 1. : 0.;
      }),
      Scalar("evt.ntracks"    , ""     , "number of tracks in the event"                    , [](const Ctx& c) { return c.ana->evt_.ntracks_; }),
      Scalar("evt.ngood_tracks", ""    , "number of well-fit tracks"                        , [](const Ctx& c) { return c.ana->evt_.ngoodtrks_; }),
      Scalar("evt.nde_tracks" , ""     , "number of downstream electron tracks"             , [](const Ctx& c) { return c.ana->evt_.nde_tracks_; }),
      Scalar("evt.ncalo_clusters", ""  , "number of calorimeter clusters"                   , [](const Ctx& c) { return c.ana->evt_.ncalo_clusters_; }),
      Scalar("evt.ncrv_clusters", ""   , "number of CRV coincidence clusters"               , [](const Ctx& c) { return c.ana->evt_.ncrv_clusters_; }),
      Scalar("evt.inst_lumi"  , ""     , "instantaneous luminosity (POT per pulse)"         , [](const Ctx& c) { return c.ana->evt_.inst_lum_; }),

      // Simulation truth (undefined, i.e. the cut fails, for data)
      Scalar("mc.pdg"         , ""     , "PDG ID of the main MC particle of the track"      , [](const Ctx& c) { return c.trk->MCPDG(); }),
      Scalar("mc.p"           , "MeV/c", "true momentum at the tracker front"               , [](const Ctx& c) { return c.trk->MCPFront(); }),
      Scalar("mc.t0"          , "ns"   , "true time at the tracker front"                   , [](const Ctx& c) { return c.trk->MCTFront(); }),
      Scalar("mc.delta_p"     , "MeV/c", "reconstructed minus true momentum at the front"  , [](const Ctx& c) { return c.trk->MCDeltaPFront(); }),
    };
    return vars;
  }
}
