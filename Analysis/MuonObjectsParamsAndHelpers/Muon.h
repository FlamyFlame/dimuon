#pragma once
#include <vector>

// -------------------- Muon base --------------------
struct MuonBase {
  	int   ind{-1}, ev_num{-1};
};

// -------------------- Muon reco --------------------
struct MuonRecoExtra{
    float pt{-1e6}, eta{1e6}, phi{1e6}; // reco kinematics
    int   charge{0};

   	float   dP_overP{1e6}, z0{1e6}, d0{1e6};
   	int     quality{-1};
	bool    passmu4{};
    bool    passmu4noL1{}; // passes the mu4noL1 (unseeded) leg of the mu4_mu4noL1 dimuon trigger
    bool    pass_tight{};

    float   trk_pt{-1e6}, trk_eta{1e6}, trk_phi{1e6};
    int     trk_charge{};
};

struct MuonPbPbExtra{
   	int ev_centrality{-1};
   	float ev_FCal_Et{-1e6};
   	// event N_trk^{HI Tight} (trk_numqual[3], pT > 400 MeV), = the pair-level MuonPairPbPb::ntrk_HItight; needed by the
   	// HIJING-overlay event-geometry weight on single-muon products (hijing_overlay_pbpb24_full_sample_ntp_qa.md D8, 2026-11-26).
   	// -1 = not filled (Run 2, or files written before 2026-11-26).
   	int ev_ntrk_HItight{-1};
};

struct MuonPP: MuonBase, MuonRecoExtra{};
struct MuonPbPb: MuonBase, MuonRecoExtra, MuonPbPbExtra{};

struct MuonMCTruthKinExtra {
    float truth_pt{-1e6}, truth_eta{1e6}, truth_phi{1e6};
    int   truth_bar{-1}, truth_charge{0};
    float ev_weight{0.0f};
};

struct MuonFullsimExtra {
    bool pass_medium{};
    // Per-muon L1 leg for the MC trigger-efficiency L1/HLT split (mc_trigger_efficiency.md
    // round-5 change #3): true iff the offline muon matched an L1_MU3V muon RoI
    // (skim branch muon_match_L1MU3V). Filled only in store_mc_trigger mode, and only when
    // the skim carries the branch (re-skimmed NTUPs); default false otherwise. Prescale-free.
    // eff(L1) = P[pass_l1 | offline]; eff(HLT|L1) = P[passmu4 (full chain) | pass_l1].
    bool pass_l1{};
    bool reco_match{}; // matched with a reco muon with prob > 0.5
    int  reco_ind{-1}; // index of the matched reco muon in the raw-NTUP muon block (-1 = unmatched);
                       // needed to look up per-muon and per-pair trigger-matching branches
    // reco/ID efficiency scale factors (skim MuonEfficiencyScaleFactors tools, WP-dependent;
    // the skim fills them only for muons passing that WP, <=0 otherwise). Unfilled -> 1
    // (counted in the NTP printout). Filled only in store_mc_trigger mode; default 1.
    float eff_sf_medium{1.f};
    float eff_sf_tight{1.f};
    // Number of RECONSTRUCTED, TRACK-BEARING primary vertices in the event (round 7,
    // mc_trigger_efficiency.md §3.5 sanity check): count of `vtx_ntrk >= 2` entries in the
    // skim's PrimaryVertices dump. The skim stores the container unfiltered, so it always
    // ALSO contains exactly one dummy beamspot vertex with ntrk = 0, which is NOT counted.
    // n_vtx == 1 selects pile-up-free events. Measured on the raw NTUPs: pp24 fullsim has
    // genuine pile-up -- N(track-bearing vtx) = 1:5.0%, 2:14.7%, 3:21.8%, 4:22.7%, 5:17.1%,
    // 6:10.3%, 7:5.2%, 8:2.1% -- while the HIJING overlay (and r17663) have exactly ONE
    // track-bearing vertex in 100% of events, so the requirement is automatically satisfied
    // there (a no-op, for the correct physical reason: the overlay has no pile-up).
    // Filled only in store_mc_trigger mode; -1 otherwise.
    int n_vtx{-1};
};

// Reco-muon provenance class, filled ONLY in the reco-seeded mode
// (PythiaAlgCoreT::store_reco_seeded_pairs: HIJING overlay or pp-conditions fullsim);
// -1 (unset) in every other mode.
// Criterion (the repo's ONE real/hadronic/fake definition; HIJING muons ARE real):
//   fake        : muon_truth_prob <= 0.5
//   hadronic    : prob > 0.5 && (|muon_truth_id| != 13 || !muon_truth_IsPrimary)
//   real_pythia : prob > 0.5 && |id| == 13 && IsPrimary && matched truth particle is a
//                 nominal Pythia truth muon (Pythia generator block)
//   real_hijing : prob > 0.5 && |id| == 13 && IsPrimary && NOT in the Pythia block
namespace RecoMuonProv {
    constexpr int unset = -1, real_pythia = 0, real_hijing = 1, hadronic = 2, fake = 3;
}
// Generator of the matched truth particle (a SEPARATE axis from the real/hadronic/fake class above,
// which never depends on it). Set by the particle's position in the truth container, whose layout is
// [Pythia generator][Pythia Geant4][HIJING generator][HIJING Geant4] (overlay; verified 2026-10-15 on
// pbpb24 pTH14_24: exactly one barcode restart per event, Geant4 barcodes before it in 1981/2000
// events) or [Pythia generator][Pythia Geant4] (pp-conditions fullsim, no restart):
//   pythia : index < first barcode restart into the generator range (Pythia generator OR its Geant4
//            secondaries, e.g. the decay muon of a Pythia pion)
//   hijing : index >= that restart (HIJING generator OR its Geant4 secondaries)
//   none   : not truth-matched (prob <= 0.5) or the matched index is not in the container
// Template-fit categories (template_fit_analysis_decisions.md TF4) use it to split hadronic muons.
namespace TruthMatchGen {
    constexpr int none = -1, pythia = 0, hijing = 1;
}
struct MuonRecoProvExtra {
    int   reco_prov{-1};          // RecoMuonProv code
    float truth_match_prob{-1.f}; // muon_truth_prob of the reco muon
    int   truth_match_id{0};      // muon_truth_id (pdgId of the matched truth particle; 0 if none)
    int   truth_match_gen{-1};    // TruthMatchGen code of the matched truth particle
};

struct MuonPythiaExtra {
    // pythia-only fields (placeholder)
};

struct MuonPowhegExtra {
    // powheg-only fields (placeholder)
};

struct MuonPythiaTruth : MuonBase, MuonMCTruthKinExtra, MuonPythiaExtra {};
struct MuonPowhegTruth : MuonBase, MuonMCTruthKinExtra, MuonPowhegExtra {};

struct MuonPythiaFullSimNoTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPythiaExtra {};
struct MuonPowhegFullSimNoTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPowhegExtra {};

struct MuonPythiaFullSimWTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPythiaExtra, MuonRecoProvExtra {};
struct MuonPowhegFullSimWTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPowhegExtra {};

struct MuonPythiaFullSimOverlayNoTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPythiaExtra, MuonPbPbExtra {};
struct MuonPowhegFullSimOverlayNoTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPowhegExtra, MuonPbPbExtra {};

// HIJING-overlay FULL production: per-event production configuration + event vertex, so QA and
// downstream code can split / reweight by (vertex z, impact parameter b, isospin beam, pT-hat slice)
// (docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md). -1 / 0 defaults = not set (test samples).
struct MuonOverlayCfgExtra {
    int   ev_cfg_vtxz{-1};  // index into OverlayPbPb24VtxZmm()  (FullSimSampleType.h)
    int   ev_cfg_b{-1};     // index into OverlayPbPb24BTags()   (3 = "12+", b = 0 fm in truth)
    int   ev_beam{-1};      // 0 pp, 1 pn, 2 np, 3 nn
    int   ev_kin{-1};       // pT-hat slice index (kinRanges)
    float ev_w_vtxz{1.f};   // vertex-z weight already folded into ev_weight / pair weight
    float ev_w_b{1.f};      // b-interval weight (N_kb / (n_b N_kb,b), uniform b: pbpb_overlay_full_efficiencies.md D1), folded in too
    float ev_vtx_x{1e6}, ev_vtx_y{1e6}, ev_vtx_z{1e6};  // reco vertex [0] (mm)
    float ev_truth_vtx_z{1e6};                          // truth vertex [0] (mm)
};

struct MuonPythiaFullSimOverlayWTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPythiaExtra, MuonPbPbExtra, MuonRecoProvExtra, MuonOverlayCfgExtra {};
struct MuonPowhegFullSimOverlayWTruth : MuonBase, MuonRecoExtra, MuonFullsimExtra, MuonMCTruthKinExtra, MuonPowhegExtra, MuonPbPbExtra {};

