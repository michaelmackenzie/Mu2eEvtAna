//
// Slim tree information
// Michael MacKenzie (2026)

#ifndef MU2EEVTANA_TREE_T_HH
#define MU2EEVTANA_TREE_T_HH

#include "TTree.h"

#include <array>
#include <vector>

namespace Mu2eEvtAna {

  struct Tree_t {

    // Trigger paths stored as trig_<path> (1: fired; 0: not fired, or the path is not in the input)
    static constexpr int kNTrigPaths = 17;
    static constexpr const char* kTrigPaths[kNTrigPaths] = {
      "apr_TrkDe_75m70p", "apr_TrkDe_75m70p_D0200", "apr_TrkDe_75", "apr_TrkDe_75_D0200",
      "apr_TrkDe_80m70p", "apr_TrkDe_80m70p_D0200",
      "cpr_TrkDe_75m70p", "cpr_TrkDe_75m70p_D0200", "cpr_TrkDe_75", "cpr_TrkDe_75_D0200",
      "cpr_TrkDe_80m70p", "cpr_TrkDe_80m70p_D0200",
      "calo_NNCE", "calo_RMC", "calo_photon", "calo_cluster_70", "calo_cluster_80"
    };
    std::array<int, kNTrigPaths> trig;

    // Event info
    int   run;
    int   subrun;
    int   event;
    float weight;
    float train;

    // Track information
    float trk_p;
    float trk_t0;
    float trk_d0;
    float trk_tandip;
    float trk_cos;
    float trk_cluster;
    float trk_ep;
    float trk_dt;
    float trk_rmax;
    float trk_nactive;
    float trk_active_ratio;
    float trk_null_ratio;
    float trk_active_mat_ratio;
    float trk_fitcon;
    float trk_logfitcon;
    float trk_momerr;
    float trk_t0err;
    float trk_tzslope;
    float trk_tzslope_sig;
    float trk_tzslope_ratio;
    float trk_ttslope; // dt_hit vs dt_track slope (EventNtuple trkdtdt), 0 if not available
    float trk_ttslope_unc;
    float trk_pexit_diff;
    float trk_qual;
    float trk_pid;
    float trk_trkonlypid;
    float trk_altqual;
    float trk_altpid;
    float trk_cosmicid;
    float trk_charge;
    int   trk_nst_down; // intersections
    int   trk_nst_up;
    int   trk_stboundary;
    int   trk_nipa;
    int   trk_opa;
    int   trk_tsda;
    float trk_tsda_r; // radius of the TSDA intersection (mm), -1 if none
    float trk_tsda_p; // kinematics at the TSDA intersection (defaults if none, see Track_t::TSDA*)
    float trk_tsda_pt;
    float trk_tsda_cos;
    float trk_tsda_pr;
    float trk_tsda_dt;
    float trk_tsda_dp;
    int   trk_tsda_inbounds;
    float trk_mc_dp; // MC info
    float trk_mc_pdg;
    int   trk_id; // selection ID bits (Track_t ID index hist_track_id_), 0 if all cuts pass
    float trk_multitrk_dt; // associations
    float trk_upstream_dt;
    int   trk_upstream_refl; // N(upstream tracks 40-110 ns before the track): reflection veto if > 0
    float trk_crv_dt;
    float trk_crv_raw_dt;
    float trk_crv_cal_dt; // CRV time propagated via the calorimeter front
    float trk_crv_st_dt;  // CRV time propagated via the stopping target
    float trk_crv_x; // position and sector type of the CRV cluster closest in raw time (trk_crv_raw_dt)
    float trk_crv_y;
    float trk_crv_z;
    int   trk_crv_sector;
    // Every partner time difference within the storage window (PartnerDts.hh), one entry per partner
    std::vector<float> trk_upstream_dts;  // other good upstream tracks (pz < 0)
    std::vector<float> trk_multitrk_dts;  // other good downstream tracks of the same hypothesis
    std::vector<float> trk_crv_raw_dts;   // CRV clusters, raw time
    std::vector<float> trk_crv_dts;       // CRV clusters, time propagated to the calorimeter front or stopping target
    float trk_crv_prior_dt; // smallest positive raw track - CRV cluster time (latest cluster before the track), -10000 if none

    // CRV information
    float crv_z;
    float crv_deltat;
    float crv_npulses;
    float crv_npe;
    float crv_npepp;

    //----------------------------------------------------------
    // Track quality info

    float trkqual_nactive;
    float trkqual_activehitsfraction;
    float trkqual_nullhitsfraction;
    float trkqual_activematsitesfraction;
    float trkqual_fitcons;
    float trkqual_momerr;
    float trkqual_t0err;

    //----------------------------------------------------------
    // Specific for TReflectionAna

    // Upstream track info
    float refl_p_us;
    float refl_pt_us;
    float refl_cos_us;
    float refl_d0_us;
    float refl_r_us;
    float refl_rmax_us;
    float refl_rmin_us;
    float refl_ep_us;
    int refl_nhits_us;
    int refl_q_us;
    int refl_stboundary_us;
    int refl_stinters_us;
    int refl_triggered_us;

    // Downstream track info
    float refl_p_ds;
    float refl_pt_ds;
    float refl_cos_ds;
    float refl_d0_ds;
    float refl_r_ds;
    float refl_rmax_ds;
    float refl_rmin_ds;
    float refl_ep_ds;
    int refl_nhits_ds;
    int refl_q_ds;
    int refl_stboundary_ds;
    int refl_stinters_ds;
    int refl_triggered_ds;

    // Comparison info
    float refl_dp;
    float refl_dt0;
    float refl_dtfront;

    // Photon CNN info
    std::vector<float> crystal_e;
    std::vector<float> crystal_t;

    // TTree
    TTree* tree = nullptr;

    Tree_t() { Reset(); }

    void Reset() {

      run = 0;
      subrun = 0;
      event = 0;
      weight = 1.f;
      train = 0.f;

      trk_p = 0.f;
      trk_t0 = 0.f;
      trk_d0 = 0.f;
      trk_tandip = 0.f;
      trk_cluster = 0.f;
      trk_ep = 0.f;
      trk_dt = 0.f;
      trk_rmax = 0.f;
      trk_nactive = 0.f;
      trk_active_ratio = 0.f;
      trk_null_ratio = 0.f;
      trk_active_mat_ratio = 0.f;
      trk_fitcon = 0.f;
      trk_logfitcon = 0.f;
      trk_momerr = 0.f;
      trk_t0err = 0.f;
      trk_tzslope = 0.f;
      trk_tzslope_sig = 0.f;
      trk_tzslope_ratio = 0.f;
      trk_ttslope = 0.f;
      trk_ttslope_unc = -1.f;
      trk_tsda_r = -1.f;
      trk_tsda_p = 0.f; trk_tsda_pt = -1.f; trk_tsda_cos = -2.f; trk_tsda_pr = -1000.f;
      trk_tsda_dt = -1.e4f; trk_tsda_dp = -1000.f; trk_tsda_inbounds = -1;
      trk_mc_dp = 0.f;
      trk_mc_pdg = 0.f;
      trk_id = 0;
      trk_upstream_refl = 0;
      trk_upstream_dts.clear(); trk_multitrk_dts.clear(); trk_crv_raw_dts.clear(); trk_crv_dts.clear();
      trk_crv_prior_dt = -10000.f;
      trig.fill(0);

      crv_z = 0.f;
      crv_deltat = 0.f;
      crv_npulses = 0.f;
      crv_npe = 0.f;
      crv_npepp = 0.f;

      trkqual_nactive = 0.f;
      trkqual_activehitsfraction = 0.f;
      trkqual_nullhitsfraction = 0.f;
      trkqual_activematsitesfraction = 0.f;
      trkqual_fitcons = 0.f;
      trkqual_momerr = 0.f;
      trkqual_t0err = 0.f;

      refl_p_us = 0.f;
      refl_pt_us = 0.f;
      refl_cos_us = 0.f;
      refl_d0_us = 0.f;
      refl_r_us = 0.f;
      refl_rmax_us = 0.f;
      refl_rmin_us = 0.f;
      refl_ep_us = 0.f;
      refl_nhits_us = 0;
      refl_q_us = 0;
      refl_stboundary_us = 0;
      refl_stinters_us = 0;
      refl_triggered_us = 0;
      refl_p_ds = 0.f;
      refl_pt_ds = 0.f;
      refl_cos_ds = 0.f;
      refl_d0_ds = 0.f;
      refl_r_ds = 0.f;
      refl_rmax_ds = 0.f;
      refl_rmin_ds = 0.f;
      refl_ep_ds = 0.f;
      refl_nhits_ds = 0;
      refl_q_ds = 0;
      refl_stboundary_ds = 0;
      refl_stinters_ds = 0;
      refl_triggered_ds = 0;
      refl_dp = 0.f;
      refl_dt0 = 0.f;
      refl_dtfront = 0.f;

      crystal_e.clear();
      crystal_t.clear();
    }
  };
} // namespace ConvAna
#endif
