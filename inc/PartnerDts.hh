//
// Every time difference between a candidate track and its possible veto partners (other tracks, CRV clusters) within
// a storage window. Shared by the per-candidate sparse tree (array branches) and the multi-valued selection
// variables, so a veto window applied to either one gives the same answer as the flag computed in the analyzer.
//
#ifndef MU2EEVTANA_PARTNERDTS_HH
#define MU2EEVTANA_PARTNERDTS_HH

#include "Mu2eEvtAna/inc/Track_t.hh"
#include "Mu2eEvtAna/inc/CRVCluster_t.hh"

#include <cmath>
#include <vector>

namespace Mu2eEvtAna {
  namespace PartnerDts {
    // Storage windows (ns): a partner is kept if |dt| is below the window. A veto window must lie inside it.
    constexpr float kTrackWindow = 1000.f; // other tracks
    constexpr float kCRVWindow   = 1000.f; // CRV clusters

    // Other good tracks with negative pz at the tracker front: candidate t0 minus partner t0
    inline void Upstream(const Track_t* trk, const Track_t* tracks, int ntracks, std::vector<float>& out) {
      out.clear();
      for(int i = 0; i < ntracks; ++i) {
        const Track_t* alt = &tracks[i];
        if(alt == trk || !alt->IsGood() || !(alt->PZFront() < 0.f)) continue;
        const float dt = trk->TFront() - alt->TFront();
        if(std::fabs(dt) < kTrackWindow) out.push_back(dt);
      }
    }
    // Other good downstream (pz > 0) tracks of the same particle hypothesis
    inline void MultiTrack(const Track_t* trk, const Track_t* tracks, int ntracks, std::vector<float>& out) {
      out.clear();
      for(int i = 0; i < ntracks; ++i) {
        const Track_t* alt = &tracks[i];
        if(alt == trk || !alt->IsGood() || !(alt->PZFront() > 0.f)) continue;
        if(std::abs(alt->FitPDG()) != std::abs(trk->FitPDG())) continue;
        const float dt = trk->TFront() - alt->TFront();
        if(std::fabs(dt) < kTrackWindow) out.push_back(dt);
      }
    }
    // One value per CRV cluster: candidate t0 minus the cluster time (raw), or minus the time propagated to the
    // calorimeter front or stopping target (the one of smaller magnitude)
    inline void CRVRaw(const Track_t* trk, const CRVCluster_t* clusters, int nclusters, std::vector<float>& out) {
      out.clear();
      for(int i = 0; i < nclusters; ++i) {
        const float dt = trk->TFront() - clusters[i].Time();
        if(std::fabs(dt) < kCRVWindow) out.push_back(dt);
      }
    }
    inline void CRVPropagated(const Track_t* trk, const CRVCluster_t* clusters, int nclusters, std::vector<float>& out) {
      out.clear();
      for(int i = 0; i < nclusters; ++i) {
        const float dt_cal = trk->TFront() - clusters[i].TimeViaCaloFront();
        const float dt_st  = trk->TFront() - clusters[i].TimeViaSTBack();
        const float dt = (std::fabs(dt_cal) < std::fabs(dt_st)) ? dt_cal : dt_st;
        if(std::fabs(dt) < kCRVWindow) out.push_back(dt);
      }
    }
  }
}
#endif
