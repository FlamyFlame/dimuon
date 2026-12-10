#pragma once

#include "../MuonObjectsParamsAndHelpers/MuonPairReco.h"
#include "../MuonObjectsParamsAndHelpers/muon_pair_enums_data.h"
#include "DimuonAlgCoreT.c"

template <class Derived>
class PPExtras;

template <class Derived>
class PbPbExtras;


template <class PairT, class MuonT, class Derived, class... Extras>
class DimuonDataAlgCoreT
    : public DimuonAlgCoreT<PairT, MuonT, Derived>
{
    template<class> friend class PPExtras;
    template<class> friend class PbPbExtras;

public:
    using pair_t = PairT;
    // PUBLIC: set by run macros to switch on single-muon-tree production. The base
    // DimuonAlgCoreT declares it public; it MUST stay public here (a protected
    // re-exposure silently breaks `analysis.output_single_muon_tree = true;` in cling,
    // which then runs in default pair-output mode — see incident 2026-06-22).
    using DimuonAlgCoreT<PairT, MuonT, Derived>::output_single_muon_tree;

protected:
    using Base = DimuonAlgCoreT<PairT, MuonT, Derived>;
    using Base::self;
    using Base::fChainRef;
    using Base::mpairRef;
    using Base::pmsRef;
    using Base::h_cutAcceptanceRef;
    using Base::debug_mode;
    using Base::muon_raw_ptr;
    using Base::nentries;
    using Base::FillSingleMuonTree;
    using Base::FillMuonPairTree;
    using Base::ResonanceTagging;
    using Base::ResonanceTaggingV2;
    using Base::muon_pair_list_cur_event_pre_resonance_cut;
    using Base::resonance_tagged_muon_index_list;
    using Base::resonance_tagged_muon_index_list_v2;
    using Base::pms;
    using Base::output_file_path;
    using Base::output_hist_file_path;
    using Base::m_outHistFile;

    DimuonDataAlgCoreT(int run_year_input, int file_batch_input)
        : run_year (run_year_input), file_batch (file_batch_input){}

// --------------------- general settings ---------------------------
    std::string trig_suffix = "";
    std::string data_dir;

    int run_year; // used (only) by PbPb
    int file_batch;
    bool isRun3{false};

    bool isPbPb{false}; // true for PbPb, false for pp

    bool trigger_effcy_calc{false}; // if true, not care about physics origin, e.g, skip photoproduction + resonance cuts to gain more statistics
    bool use_mu6_for_trg_eff{false}; // if true (now only for Pb+Pb 23), use mu6 as a supporting trigger for P[dimuon trg | supporting] efficiency analysis
    bool use_mu8_for_trg_eff{false}; // if true (now only for Pb+Pb 23), use mu6 as a supporting trigger for P[dimuon trg | supporting] efficiency analysis
// --------------------- input files & trees & data for setting branches---------------------------

    // Declaration of leaf types
    UInt_t          RunNumber;
    UInt_t          lbn;
    UInt_t          bcid;

    Bool_t               b_HLT_mu4; // single muon 4GeV trigger
    std::vector<bool>    *muon_b_HLT_mu4     =nullptr; // single muon 4GeV trigger

    Bool_t               b_HLT_mu6_L1MU3V; // single muon 6GeV trigger (same L1 trigger as mu4)
    std::vector<bool>    *muon_b_HLT_mu6_L1MU3V     =nullptr; // single muon 6GeV trigger (same L1 trigger as mu4)

    Bool_t               b_HLT_mu8_L1MU5VF; // single muon 6GeV trigger (same L1 trigger as mu4)
    std::vector<bool>    *muon_b_HLT_mu8_L1MU5VF     =nullptr; // single muon 6GeV trigger (same L1 trigger as mu4)

    Bool_t               b_HLT_2mu4;
    std::vector<bool>    *dimuon_b_HLT_2mu4    =nullptr;

    Bool_t               b_HLT_mu4_mu4noL1;
    std::vector<bool>    *dimuon_b_HLT_mu4_mu4noL1    =nullptr; // fallback: old branch without mindR

    // --- mu4_mu4noL1: leg branches with mindR (highest quality) ---
    std::vector<bool>    *dimuon_b_mu4_mu4noL1_mu1passLeg1 =nullptr; // mu1 passes seeded leg in result1 ordering
    std::vector<bool>    *dimuon_b_mu4_mu4noL1_mu1passLeg2 =nullptr; // mu1 passes unseeded (noL1) leg in result2 ordering
    std::vector<bool>    *dimuon_b_mu4_mu4noL1_mu2passLeg1 =nullptr; // mu2 passes seeded leg in result2 ordering
    std::vector<bool>    *dimuon_b_mu4_mu4noL1_mu2passLeg2 =nullptr; // mu2 passes unseeded (noL1) leg in result1 ordering

    // --- mu4_mu4noL1: mindR-only branch (fallback level 1: no per-leg info) ---
    std::vector<bool>    *dimuon_b_mu4_mu4noL1_mindR_only =nullptr;

    // --- 2mu4: mindR branch ---
    std::vector<bool>    *dimuon_b_2mu4_mindR =nullptr;

    // --- flags set during InitInputBranchesDimuonAnalysis ---
    bool use_leg_branches_mu4_mu4noL1     = false; // leg branches with mindR found and in use
    bool use_mindR_only_branch_mu4_mu4noL1 = false; // mindR-only branch found (no leg info)
    bool use_mindR_branch_2mu4             = false; // mindR branch found for 2mu4
    bool use_mindR_suffix_in_output        = false; // append _mindR_X_XX to output file names

    std::vector<float>   *muon_deltaP_overP           =nullptr;

    std::vector<float>   *muon_pt          =nullptr; // only used for mu4 trigger-efficiency study
    std::vector<float>   *muon_eta         =nullptr; // only used for mu4 trigger-efficiency study
    std::vector<float>   *muon_phi         =nullptr; // only used for mu4 trigger-efficiency study
    std::vector<int>     *muon_quality     =nullptr; // only used for mu4 trigger-efficiency study
    std::vector<float>   *muon_d0          =nullptr; // only used for mu4 trigger-efficiency study
    std::vector<float>   *muon_z0          =nullptr; // only used for mu4 trigger-efficiency study
    // per-muon ID-track branches: only used in the single_muon_only_events mode
    std::vector<float>   *muon_trk_pt      =nullptr;
    std::vector<float>   *muon_trk_eta     =nullptr;
    std::vector<float>   *muon_trk_phi     =nullptr;
    std::vector<int>     *muon_trk_charge  =nullptr;
  
    std::vector<int>     *muon_pair_muon1_index       =nullptr;
    std::vector<float>   *muon_pair_muon1_pt          =nullptr;
    std::vector<float>   *muon_pair_muon1_eta         =nullptr;
    std::vector<float>   *muon_pair_muon1_phi         =nullptr;
    std::vector<int>     *muon_pair_muon1_quality     =nullptr;
    std::vector<float>   *muon_pair_muon1_d0          =nullptr;
    std::vector<float>   *muon_pair_muon1_z0          =nullptr;
    std::vector<float>   *muon_pair_muon1_trk_pt          =nullptr;
    std::vector<float>   *muon_pair_muon1_trk_eta         =nullptr;
    std::vector<float>   *muon_pair_muon1_trk_phi         =nullptr;
    std::vector<int>     *muon_pair_muon1_trk_charge      =nullptr;

    std::vector<int>     *muon_pair_muon2_index       =nullptr;
    std::vector<float>   *muon_pair_muon2_pt          =nullptr;
    std::vector<float>   *muon_pair_muon2_eta         =nullptr;
    std::vector<float>   *muon_pair_muon2_phi         =nullptr;
    std::vector<int>     *muon_pair_muon2_quality     =nullptr;
    std::vector<float>   *muon_pair_muon2_d0          =nullptr;
    std::vector<float>   *muon_pair_muon2_z0          =nullptr;
    std::vector<float>   *muon_pair_muon2_trk_pt          =nullptr;
    std::vector<float>   *muon_pair_muon2_trk_eta         =nullptr;
    std::vector<float>   *muon_pair_muon2_trk_phi         =nullptr;
    std::vector<int>     *muon_pair_muon2_trk_charge      =nullptr;

// --------------------- output file, histograms & trees ---------------------------

// --------------------- private class methods ---------------------------

    void TrigModeToSuffixMap();
    bool TrigMatch(int pair_ind, int m1_ind, int m2_ind);

    void InitInputBranchesDimuonAnalysis(); // set branches for muon-pair variables
    void InitInputBranchesSingleMuonAnalysis(); // set branches for single-muon variables (for MB-data mu4-trigger-efficiency study)
    void TChainFill(){ return self().TChainFillHook(); }

    bool IsPhotoProduction();

    // --------------- single_muon_only_events mode (template_fit_analysis_decisions.md TF10, §4c) ---------------
    void InitInputBranchesSingleMuonOnlyEvents();       // per-muon branches (called after SetBranchStatus("*",0))
    bool PassSingleMuonSel(int imu, bool tight) const;  // per-muon mirror of PassCuts_DataCore + PassD0Z0_DataCore
    void ProcessSingleMuonOnlyEvent(Long64_t jentry);
    MuonT single_muon_buf{};                            // the stored single muon (muon_raw_ptr points here)
    TH1D* h_single_mu_only_evt_counts{nullptr};         // event bookkeeping, written to the hist file
    enum SingleMuOnlyCount { kEvSel = 0, kZeroMedium, kOneMedium, kMultiMedium, kFailMu4, kFailTight, kWritten, kNSingleMuOnlyCount };

    // --------------- FillSingleMuonImpl (event-level fields of the single muon, e.g. Pb+Pb centrality) ---------------
    template <class E>
    void CallFillSingleMuon(MuonT& mu) {
        if constexpr (requires(E& e, MuonT& m) { e.FillSingleMuonExtra(m); }) {
            static_cast<E&>(self()).FillSingleMuonExtra(mu);
        }
    }


    // --------------- TChainFillImpl ---------------
        template <class E>
    void CallTChainFill() {
        // Evaluate access in Derived context so Extras may keep TChainFill(int) protected
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PerformTChainFill(); }) {
            static_cast<E&>(self()).PerformTChainFill();
        }
    }

    // --------------- InitInputImpl ---------------
    template <class E>
    void CallInitInput() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitInputExtra(); }) {
            static_cast<E&>(self()).InitInputExtra();
        }
    }

    void InitInput_DataCore();

    // --------------- InitInputBranchesSingleMuonAnalysisImpl ---------------
    template <class E>
    void CallInitInputBranchesSingleMuonAnalysis() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitInputBranchesSingleMuonAnalysisExtra(); }) {
            static_cast<E&>(self()).InitInputBranchesSingleMuonAnalysisExtra();
        }
    }

    void InitInputBranchesSingleMuonAnalysis_DataCore();

    // --------------- InitInputBranchesDimuonAnalysisImpl ---------------
    template <class E>
    void CallInitInputBranchesDimuonAnalysis() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitInputBranchesDimuonAnalysisExtra(); }) {
            static_cast<E&>(self()).InitInputBranchesDimuonAnalysisExtra();
        }
    }

    void InitInputBranchesDimuonAnalysis_DataCore();

    // --------------- InitTempVariablesImpl ---------------
    template <class E>
    void CallInitTempVariables() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitTempVariablesExtra(); }) {
            static_cast<E&>(self()).InitTempVariablesExtra();
        }
    }

    void InitTempVariables_DataCore(){}

    // --------------- InitParamsImpl ---------------
    template <class E>
    void CallInitParams() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitParamsExtra(); }) {
            static_cast<E&>(self()).InitParamsExtra();
        }
    }

    void InitParams_DataCore();

    // --------------- InitOutputSettingsImpl ---------------
    template <class E>
    void CallInitOutputSettings() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitOutputSettingsExtra(); }) {
            static_cast<E&>(self()).InitOutputSettingsExtra();
        }
    }

    void InitOutputSettings_DataCore();

    // --------------- InitOutputTreesExtraImpl ---------------
    template <class E>
    void CallInitOutputTreesExtra() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitOutputTreesExtra(); }) {
            static_cast<E&>(self()).InitOutputTreesExtra();
        }
    }

    // --------------- InitOutputHistsExtraImpl ---------------
    template <class E>
    void CallInitOutputHistsExtra() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitOutputHistsExtra(); }) {
            static_cast<E&>(self()).InitOutputHistsExtra();
        }
    }

    // --------------- InitializeExtraImpl ---------------
    template <class E>
    void CallInitializeExtra() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitializeExtra(); }) {
            static_cast<E&>(self()).InitializeExtra();
        }
    }

    void InitializeExtra_DataCore(){
        if (!single_muon_only_events) return;
        m_outHistFile->cd();
        h_single_mu_only_evt_counts = new TH1D("h_single_mu_only_evt_counts", "single-muon-only events", kNSingleMuOnlyCount, 0, kNSingleMuOnlyCount);
        const char* labels[kNSingleMuOnlyCount] = {"pass event sel", "0 Medium muons", "1 Medium muon", ">=2 Medium muons",
                                                   "1 Medium, not mu4-matched", "1 Medium+mu4, not Tight (Tight tree only)", "written"};
        for (int i = 0; i < kNSingleMuOnlyCount; i++) h_single_mu_only_evt_counts->GetXaxis()->SetBinLabel(i+1, labels[i]);
    }

    // --------------- PassCutsImpl ---------------
    template <class E>
    bool CallPassCuts() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PassCutsExtra(); }) {
            return static_cast<E&>(self()).PassCutsExtra();
        } else {
            return true;
        }
    }

    bool PassCuts_DataCore(bool requireTight);

    // --------------- PassD0Z0Impl ---------------
    // The impact-parameter (|d0|, |z0 sin(theta)|) decision, made DISPATCHABLE.
    //
    // It cannot be an ordinary PassCutsExtra: PassCutsHook is
    //     PassCuts_DataCore(requireTight) && (CallPassCuts<Extras>(), ...)
    // so DataCore runs FIRST and short-circuits -- an Extra can only ever REMOVE pairs, never
    // rescue one that the primary-vertex cut has already rejected. pp needs exactly that rescue
    // (pairs from secondary/pile-up vertices), so the decision itself is delegated.
    //
    // Default (used by Pb+Pb, which rejects pile-up at event level): the primary vertex only,
    // i.e. the z0 stored by the skim, which is already referenced to vertex 0. pp overrides it
    // with PPExtras::PassD0Z0Extra(). At most ONE Extra may implement the override.
    bool PassD0Z0_DataCore();

    template <class E>
    void CallPassD0Z0(bool& handled, bool& result) {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PassD0Z0Extra(); }) {
            if (handled) throw std::runtime_error("More than one Extra implements PassD0Z0Extra()");
            handled = true;
            result  = static_cast<E&>(self()).PassD0Z0Extra();
        }
    }

    // --------------- PassEventSelImpl ---------------
    template <class E>
    bool CallPassEventSel() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PassEventSelExtra(); }) {
            return static_cast<E&>(self()).PassEventSelExtra();
        } else {
            return true;
        }
    }

    // --------------- FillMuonPairTreeImpl ---------------
    template <class E>
    void CallFillMuonPairTree() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).FillMuonPairTreeExtra(); }) {
            static_cast<E&>(self()).FillMuonPairTreeExtra();
        }
    }

    // --------------- FillSingleMuonTreeImpl ---------------
    template <class E>
    void CallFillSingleMuonTree() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).FillSingleMuonTreeExtra(); }) {
            static_cast<E&>(self()).FillSingleMuonTreeExtra();
        }
    }

    // --------------- FillMuonPairImpl ---------------
    template <class E>
    void CallFillMuonPair(int pair_ind) {
        if constexpr (requires(E& e, int ind) { e.FillMuonPairExtra(ind); }) {
            static_cast<E&>(self()).FillMuonPairExtra(pair_ind);
        }
    }

    void FillMuonPair_DataCore(int pair_ind);

    // --------------- HistAdjustImpl ---------------
    template <class E>
    void CallHistAdjust() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).HistAdjustExtra(); }) {
            static_cast<E&>(self()).HistAdjustExtra();
        }
    }

    void HistAdjust_DataCore(){}
    void PrintSingleMuonOnlyCounts() const {
        // called at the end of ProcessDataHook: base HistAdjust returns before the hooks when the (unused,
        // empty) pair cut-acceptance histograms cannot be normalized, which is always the case in this mode.
        std::cout << "single_muon_only_events bookkeeping (requireTight = " << requireTight << "):" << std::endl;
        for (int i = 1; i <= kNSingleMuOnlyCount; i++)
            std::cout << "  " << h_single_mu_only_evt_counts->GetXaxis()->GetBinLabel(i) << ": "
                      << (Long64_t)h_single_mu_only_evt_counts->GetBinContent(i) << std::endl;
    }

   // --------------- PrintInstructionsImpl ---------------
    template <class E>
    void CallPrintInstructions() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PrintInstructionsExtra(); }) {
            static_cast<E&>(self()).PrintInstructionsExtra();
        }
    }

    void PrintInstructions_DataCore();

    // --------------- PerformAdditionalPairAnalysisImpl ---------------
    template <class E>
    void CallAdditionalPairAnalysis() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PerformAdditionalPairAnalysis(); }) {
            static_cast<E&>(self()).PerformAdditionalPairAnalysis();
        }
    }

    // --------------- FinalizeImpl ---------------
    template <class E>
    void CallFinalize() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).FinalizeExtra(); }) {
            static_cast<E&>(self()).FinalizeExtra();
        }
    }

    void Finalize_DataCore(){}

public:
    int trigger_mode = 1; // default to single-muon trigger
    double mindR_trig = 0.02; // min dR for dimuon trigger matching; must be 0.01 or 0.02; use corresponding branches if available

    bool isMinBias = false; // whether use MinBias data for single-muon trigger efficiency

    bool requireTight = false;
    int resonance_cut_mode = 1; // only applies to nominal (not-trigger-efficiency) analysis

    bool pbpb_run3_mu4_force_nominal = false; // PbPb Run3: set true for nominal/crossx analysis with single mu4 (skips trigger efficiency derivation)

    // Single-muon trees from SINGLE-MUON-ONLY events (Pb+Pb Run 3 only; template_fit_analysis_decisions.md
    // TF10 §4c, user 2026-11-13): input of the data-driven mixed-event combinatoric template. An event is kept iff
    // EXACTLY ONE muon passes the full NTP single-muon selection with the MEDIUM WP (regardless of requireTight,
    // so the trees are exclusive from both the Tight and the Medium pair samples) AND that muon is matched to
    // HLT_mu4_L1MU3V. requireTight then additionally requires that muon to be Tight (Tight events ⊂ Medium events).
    // Requires output_single_muon_tree = true, pbpb_run3_mu4_force_nominal = true, trigger_mode = 1.
    // Output suffix "_single_mu_only_evts" (never clobbers the nominal single_muon_trees).
    bool single_muon_only_events = false;

    // pp24 JET-TRIGGERED sample (docs/tracking/pp24_jettrig_mu4_dr_data_check.md D1; skim pp24_jet_triggered_dimuon_skim.md):
    // events selected by the OR of jet-only chains + >= 2 reco muons, i.e. by NO muon trigger. pp 24 only, trigger_mode
    // 0 (no trigger requirement: eps_dR pairs + direct-mu4 single muons) or 1 (nominal mu4 tag-and-probe). Switches ONLY
    // the I/O (input pp_2024_jettrig/data_pp24jet_partN.root, outputs in pp_2024_jettrig/ with run suffix
    // _pp_2024_jettrig, mode-0 suffix _notrig) and adds the event-level branches ev_pass_HLT_mu4 / ev_pass_HLT_2mu4 /
    // ev_mu4_prescale (PPExtras). Every selection is the nominal trig-eff one.
    bool jettrig_sample = false;

    bool turn_on_track_charge = false; // turn on if track charge is stored

    bool filter_out_photo_resn_for_trig_effcy = true; // if true: filter out pairs from photoproduction or resonance decay for trigger efficiency study as well

    // Per-leg trigger matching for mu4_mu4noL1.
    // Default false: use pair-level branch (safe for old skims where per-leg branches
    // may have been filled with the unfiltered-container (wrong) algorithm).
    // Set true only for skims produced with the corrected TDT-navigation per-leg matching.
    bool use_per_leg_matching = false;
// --------------------- public class methods ---------------------------
	~DimuonDataAlgCoreT(){}
    void PrintInstructions();
    void ProcessDataHook();
    void OutputTreePathHook(){}
    void OutputHistPathHook(){}

    // --------------- TChainFillHook ---------------
    void TChainFillHook(){
        (CallTChainFill<Extras>(), ...);
    }

    // --------------- InitInputHook ---------------
    void InitInputHook(){
        InitInput_DataCore();
        (CallInitInput<Extras>(), ...);
    }

    // --------------- InitInputBranchesSingleMuonAnalysisHook ---------------
    void InitInputBranchesSingleMuonAnalysisHook(){
        InitInputBranchesSingleMuonAnalysis_DataCore();
        (CallInitInputBranchesSingleMuonAnalysis<Extras>(), ...);
    }

    // --------------- InitInputBranchesDimuonAnalysisHook ---------------
    void InitInputBranchesDimuonAnalysisHook(){
        InitInputBranchesDimuonAnalysis_DataCore();
        (CallInitInputBranchesDimuonAnalysis<Extras>(), ...);
    }

    // --------------- InitTempVariablesHook ---------------
    void InitTempVariablesHook(){
        InitTempVariables_DataCore();
        (CallInitTempVariables<Extras>(), ...);
    }

    // --------------- InitParamsHook ---------------
    void InitParamsHook(){
        (CallInitParams<Extras>(), ...);
        InitParams_DataCore();
        PrintInstructions();
    }

    // --------------- InitOutputSettingsHookHook ---------------
    void InitOutputSettingsHook(){
        InitOutputSettings_DataCore();
        (CallInitOutputSettings<Extras>(), ...);
    }

    // --------------- InitOutputTreesExtraHook ---------------
    void InitOutputTreesExtraHook(){
        (CallInitOutputTreesExtra<Extras>(), ...);
    }

    // --------------- InitOutputHistsExtraHook ---------------
    void InitOutputHistsExtraHook(){
        (CallInitOutputHistsExtra<Extras>(), ...);
    }

    // --------------- InitializeExtraHook ---------------
    void InitializeExtraHook(){
        InitializeExtra_DataCore();
        (CallInitializeExtra<Extras>(), ...);
    }

    // --------------- PassCutsHook ---------------
    bool PassCutsHook(){
        return (PassCuts_DataCore(requireTight) && (CallPassCuts<Extras>(), ...));
    }

    // --------------- PassD0Z0Hook ---------------
    bool PassD0Z0Hook(){
        bool handled = false, result = true;
        (CallPassD0Z0<Extras>(handled, result), ...);
        return handled ? result : PassD0Z0_DataCore();
    }

    // --------------- PassEventSelHook ---------------
    bool PassEventSelHook(){
        return (CallPassEventSel<Extras>() && ...);
    }

    // --------------- FillMuonPairTreeHook ---------------
    void FillMuonPairTreeHook(){
        (CallFillMuonPairTree<Extras>(), ...);
    }

    // --------------- FillSingleMuonTreeHook ---------------
    void FillSingleMuonTreeHook(){
        (CallFillSingleMuonTree<Extras>(), ...);
    }

    // --------------- FillMuonPairHook ---------------
    void FillMuonPairHook(int pair_ind){
        FillMuonPair_DataCore(pair_ind);
        (CallFillMuonPair<Extras>(pair_ind), ...);
    }

    // --------------- HistAdjustHook ---------------
    void HistAdjustHook(){
        HistAdjust_DataCore();
        (CallHistAdjust<Extras>(), ...);
    }

   // --------------- PrintInstructionsHook ---------------
    void PrintInstructionsHook(){
        PrintInstructions_DataCore();
        (CallPrintInstructions<Extras>(), ...);
    }

    // --------------- PerformAdditionalPairAnalysisHook ---------------
    void PerformAdditionalPairAnalysisHook(){
        (CallAdditionalPairAnalysis<Extras>(), ...);
    }

    // --------------- FinalizeHook ---------------
    void FinalizeHook(){
        Finalize_DataCore();
        (CallFinalize<Extras>(), ...);
    }

};
