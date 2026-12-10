#include "PPExtras.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "TSystem.h"
#include "../Utilities/AllVertexIPSelection.h"
#include "../Utilities/tchain_helpers.h"

template <class Derived>
void PPExtras<Derived>::InitParamsExtra(){
    self().isPbPb = false;
    self().cutLabels.assign(cutLabelsPP.begin(), cutLabelsPP.end());
    self().numCuts = static_cast<int>(CutsPP::nCuts_pp_data);

    if (self().run_year != 24) {
        std::cerr << "Error:: pp run_year must be 24" << std::endl;
        throw std::exception();
    }

    evsel_bad_lbs_ = PPBadLBRanges(self().run_year);
    for (const auto& r : evsel_bad_lbs_)
        std::cout << "PPExtras: excluding run " << r.run << " LB " << r.lb_lo << "-" << r.lb_hi << std::endl;

    // parts 1-12 + part13 (Sep-2026 recovery of run 488534, 0 duplicate events); jet-triggered sample: its own parts
    const int file_batch_max = self().jettrig_sample ? kJetTrigFileBatchMax : 13;
    if (self().file_batch <= 0 || self().file_batch > file_batch_max) {
        std::cerr << "Error:: pp file_batch invalid! Must be 1-"
                  << file_batch_max
                  << " for 20" << self().run_year << " data" << std::endl;
        throw std::exception();
    }
}

//initialize the TChain
template <class Derived>
void PPExtras<Derived>::PerformTChainFill(){

    self().fChainRef() = new TChain("HeavyIonD3PD","HeavyIonD3PD");
    self().fChainRef()->SetMakeClass(1);

    // jet-triggered sample: grid_monitor names its merged parts data_pp24jet_partN.root (skim doc D3)
    std::string file_path = self().data_dir + "data_pp" + std::to_string(self().run_year)
                          + (self().jettrig_sample ? "jet" : "")
                          + "_part" + std::to_string(self().file_batch) + ".root";

    if (!gSystem->AccessPathName(file_path.c_str())) {
        self().fChainRef()->Add(file_path.c_str());
    } else {
        std::cerr << "File does not exist: " << file_path << std::endl;
        throw std::exception();
    }
}


template <class Derived>
bool PPExtras<Derived>::PassEventSelExtra(){
    if (self().jettrig_sample) {   // event-level values of the jet mode, written beside every pair / muon of this event
        ev_pass_HLT_mu4_  = self().b_HLT_mu4;
        ev_pass_HLT_2mu4_ = self().b_HLT_2mu4;
        ev_mu4_prescale_  = have_mu4_prescale_ ? in_mu4_prescale_ : -1.f;
    }
    return !PPIsBadRunLB(evsel_bad_lbs_, static_cast<int>(self().RunNumber), self().lbn);
}

// Jet mode only: three event-level branches beside the MuonObj / MuonPairObj branch of every output tree.
template <class Derived>
void PPExtras<Derived>::InitOutputTreesExtra(){
    if (!self().jettrig_sample) return;
    std::vector<TTree*> trees;
    if (self().output_single_muon_tree) trees.push_back(self().muonOutTree);
    else for (unsigned k = 0; k < ParamsSet::nSigns; ++k) trees.push_back(self().muonPairOutTree[k]);
    for (TTree* t : trees) {
        if (!t) throw std::runtime_error("PPExtras::InitOutputTreesExtra: output tree missing");
        t->Branch("ev_pass_HLT_mu4" , &ev_pass_HLT_mu4_ , "ev_pass_HLT_mu4/O");
        t->Branch("ev_pass_HLT_2mu4", &ev_pass_HLT_2mu4_, "ev_pass_HLT_2mu4/O");
        t->Branch("ev_mu4_prescale" , &ev_mu4_prescale_ , "ev_mu4_prescale/F");
    }
}


// =========================================================================================
// ALL-VERTEX impact-parameter selection (pp DATA).
// The algorithm itself lives in Utilities/AllVertexIPSelection.h and is SHARED with the
// pp-conditions fullsim MC, so the data selection and the eps_reco it is corrected by can
// never drift apart. Read that header for the physics, the z0_v identity and the branch-binding
// order this file depends on.
//
// NOTE: these branches are enabled and bound only on the DIMUON path. On the (currently dead)
// isMinBias / single-muon path InitInputBranchesDimuonAnalysisExtra never runs, so vtx_z stays
// null and AllVertexIP::CheckVertexArrays THROWS -- deliberately, rather than silently
// rejecting every pair against an unread vertex list.
// =========================================================================================

template <class Derived>
void PPExtras<Derived>::InitInputBranchesDimuonAnalysisExtra(){
    // Runs AFTER InitInputBranchesDimuonAnalysis_DataCore, i.e. after its
    // SetBranchStatus("*",0) and after the chain's first tree has been loaded (GetBranch()
    // loads it). ENABLE BEFORE BINDING -- that order is what makes the binding work here, and
    // it is not cosmetic: measured on this very chain, SetBranchAddress on an STL-collection
    // branch of a SetMakeClass(1) TChain leaves the pointer NULL when the branch is still
    // disabled AND the first tree is already loaded, which is exactly the situation at this
    // point. Enabled first it allocates normally. Full truth table in
    // Utilities/AllVertexIPSelection.h (BRANCH BINDING).
    auto* ch = self().fChainRef();

    if (!ch->GetBranch("vtx_z") || !ch->GetBranch("vtx_ntrk"))
        throw std::runtime_error("PPExtras: the pp NTUP has no vtx_z/vtx_ntrk branches, so the "
                                 "all-vertex impact-parameter selection cannot be applied. "
                                 "Re-skim with m_store_Vtx enabled.");

    // enable_and_bind enables THEN binds -- the order that matters here -- and checks the
    // SetBranchAddress return code, which a raw SetBranchAddress pair would silently discard.
    // Same helper as both MC mirrors, so the three sites cannot drift.
    enable_and_bind(ch, "vtx_z"   , &vtx_z);
    enable_and_bind(ch, "vtx_ntrk", &vtx_ntrk);

    // Jet mode: the per-event total mu4 prescale (skim pp2024jet StorePrescaleChains; doc D4, placeholder P2). The direct
    // mu4 efficiency (single-muon tree) cannot be formed without it -> throw there; the pair modes only carry it along.
    if (self().jettrig_sample) {
        const char* psb = "f_HLT_mu4_L1MU3V_prescale";
        if (ch->GetBranch(psb)) {
            enable_and_bind(ch, psb, &in_mu4_prescale_);
            have_mu4_prescale_ = true;
        } else if (self().output_single_muon_tree) {
            throw std::runtime_error(std::string("PPExtras: jet-triggered single-muon mode needs the mu4 prescale branch ")
                                     + psb + " (HLT_mu4_L1MU3V is prescaled; docs/tracking/pp24_jettrig_mu4_dr_data_check.md §3a)");
        } else {
            std::cerr << "WARNING: jet-triggered input has no " << psb << "; ev_mu4_prescale = -1 (pair mode, not used)" << std::endl;
        }
    }

    std::cout << "INFO: pp all-vertex impact-parameter selection ENABLED "
                 "(pairs may come from secondary vertices)." << std::endl;
}


template <class Derived>
bool PPExtras<Derived>::PassD0Z0Extra(){
    auto& pair = *self().mpairRef();
    const auto& pms = self().pmsRef();

    pair.matched_vtx_ind = AllVertexIP::BestCommonVertex(
        pair.m1.d0, pair.m1.z0, pair.m1.eta,
        pair.m2.d0, pair.m2.z0, pair.m2.eta,
        vtx_z, vtx_ntrk, pms.d0cut, pms.z0cut,
        &pair.pass_primary_vtx);

    return (pair.matched_vtx_ind >= 0);
}
