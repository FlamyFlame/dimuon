#pragma once

#include <map>
#include <string>
#include <vector>
#include <unordered_map>
#include <fstream>
#include "../MuonObjectsParamsAndHelpers/struct_particle.h"
#include "../MuonObjectsParamsAndHelpers/muon_pair_enums_MC.h"
#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TInterpreter.h"
#include "TLorentzVector.h"

template <class PairT, class Derived>
class PythiaTruthExtras {
    template <class, class, class, class...> friend class PythiaAlgCoreT;

public:
    using pair_t = PairT;

    // public flags / settings - must be set before Run()
    bool isPrivate = false;

    // TEMPORARY (barcode investigation): when true, restrict barcode cache
    // to Pythia-only truth particles (indices before the first bc > 200000).
    // This excludes HIJING truth from ancestor tracing lookups.
    bool pythia_only_barcode_cache = false;

    // Centre-of-mass energy in TeV. Allowed values: 5.02, 5.36 (default).
    // Used for non-private I/O path selection only; ignored for private samples.
    double E_COM = 5.36;

    bool print_prt_history = false;
    bool print_HF_pair_origin_others_history = false;
    bool print_other_flavor_history = false;
    bool print_unspecified_parent = false;
    bool print_bad_warnings = false;
    bool print_low_minv_resonances = false;
    bool print_FE = false;

    // Debug dump flags: set > 0 before Run() to enable file output
    int debug_print_history_nevents    = 0;  // print full muon history for first N events
    int debug_print_bhadron_id_nevents = 0;  // print m_eldest_bhadron_barcode truth_id for first N events

    // ---- Pythia truth index guard ----------------------------------------------------
    // Number of PYTHIA (signal-generator) truth muons, used to bound the truth-muon list
    // so that HIJING-overlay truth muons never enter the analysis (they would contaminate
    // the reco-efficiency denominator and the truth-pair/origin analysis).
    //
    // The merged TruthParticles container is laid out as contiguous blocks:
    //     [Pythia generator][Pythia Geant4][HIJING generator][HIJING Geant4]
    // Geant4 particles carry barcode > 200000; each GENERATOR block numbers its barcodes
    // from 1 upward. So the Pythia block ends at the first index that is EITHER
    //   (a) a Geant4 particle (barcode > 200000), OR
    //   (b) a barcode RESTART (barcode < previous barcode) -> the HIJING block begins.
    //
    // Condition (b) is essential: in ~1.2% of overlay events the Pythia Geant4 block is
    // EMPTY, so the container is [Pythia][HIJING][HIJING Geant4] and criterion (a) alone
    // lands on the *HIJING* Geant4 block, swallowing the whole HIJING generator block.
    // (Measured on r17618 pTH8_14: 117/10000 events, 643 HIJING truth muons admitted, 4 of
    // them fiducial. With (b) the fiducial Pythia truth-muon count becomes 15800, exactly
    // matching the collision-free r17662 reference.)
    //
    // Non-overlay samples (pp fullsim): generator barcodes increase monotonically and the
    // Geant4 block follows, so (b) never fires and the result is unchanged.
    int GetNPythiaTruthMuons(size_t n_truth_muons) const {
        if (!truth_barcode || !truth_id || !truth_status)
            return static_cast<int>(n_truth_muons);

        int n_pythia_truth = static_cast<int>(truth_barcode->size());
        for (size_t i = 0; i < truth_barcode->size(); ++i) {
            if (truth_barcode->at(i) > 200000 ||                       // (a) Geant4 block
                (i > 0 && truth_barcode->at(i) < truth_barcode->at(i - 1))) { // (b) barcode restart
                n_pythia_truth = static_cast<int>(i);
                break;
            }
        }
        // No boundary at all => the container holds only the signal generator block; every
        // truth muon in it is Pythia. (Counting below is then equivalent to n_truth_muons.)
        int count = 0;
        for (int i = 0; i < n_pythia_truth; ++i) {
            if (truth_status->at(i) == 1 && abs(truth_id->at(i)) == 13)
                ++count;
        }
        return count;
    }

    // Truth-container index where the HIJING block begins: the first index whose barcode RESTARTS
    // into the generator range (barcode < previous AND <= 200000). Everything before it is the Pythia
    // event (generator + its Geant4 secondaries), everything from it on is HIJING (generator + its
    // Geant4 secondaries). Unlike GetNPythiaTruthMuons this does NOT stop at the first Geant4 barcode:
    // it is the generator split of Muon.h TruthMatchGen, not the Pythia GENERATOR block. No restart
    // (pp-conditions fullsim: generator barcodes rise, Geant4 > 200000 follow) => container size.
    int GetHijingBlockStartIndex() const {
        if (!truth_barcode) throw std::runtime_error("GetHijingBlockStartIndex: truth_barcode not bound");
        for (size_t i = 1; i < truth_barcode->size(); ++i)
            if (truth_barcode->at(i) < truth_barcode->at(i - 1) && truth_barcode->at(i) <= 200000)
                return static_cast<int>(i);
        return static_cast<int>(truth_barcode->size());
    }
    int TruthContainerSize() const { return truth_barcode ? static_cast<int>(truth_barcode->size()) : 0; }

protected:
    Derived& self() { return static_cast<Derived&>(*this); }
    const Derived& self() const { return static_cast<const Derived&>(*this); }

// --------------------- truth particle branches ---------------------------

    // always int
    std::vector<int>* truth_id       = nullptr;
    std::vector<int>* truth_barcode  = nullptr;
    std::vector<int>* truth_status   = nullptr;

    // private sample: double; non-private: float
    std::vector<double>* truth_m    = nullptr;
    std::vector<double>* truth_pt   = nullptr;
    std::vector<double>* truth_eta  = nullptr;
    std::vector<double>* truth_phi  = nullptr;
    std::vector<float>*  truth_m_f  = nullptr;
    std::vector<float>*  truth_pt_f = nullptr;
    std::vector<float>*  truth_eta_f = nullptr;
    std::vector<float>*  truth_phi_f = nullptr;

    // private: truth_mother1/2; non-private: truth_parents
    std::vector<int>*                truth_mother1  = nullptr;
    std::vector<int>*                truth_mother2  = nullptr;
    std::vector<std::vector<int>>*   truth_parents  = nullptr;

// --------------------- kinematic accessors ---------------------------

    int GetParticleIndex(int barcode) const;

    double TruthPtAt(size_t i)  const;
    double TruthEtaAt(size_t i) const;
    double TruthPhiAt(size_t i) const;
    double TruthMAt(size_t i)   const;

    mutable const std::vector<int>* barcode_lookup_source = nullptr;
    mutable size_t barcode_lookup_size = 0;
    mutable int barcode_lookup_back = -1;
    mutable std::unordered_map<int, int> barcode_to_index_cache;

// --------------------- resonance data ---------------------------

    std::vector<int> resonance_ids;
    std::map<int, std::pair<std::string, double>> resonance_id_to_name_and_crossx_map;

// --------------------- tracing state ---------------------------

    float low_minv_threshold = 0.6f;

    int m1_youngest_non_chadron_parent_barcode = -10;
    int m2_youngest_non_chadron_parent_barcode = -10;
    int m1_eldest_bhadron_barcode = -10;
    int m2_eldest_bhadron_barcode = -10;

    bool m1_ancestor_is_incoming = false;
    bool m2_ancestor_is_incoming = false;
    bool m1_from_tau = false;
    bool m2_from_tau = false;
    bool m1_c_tag = false;
    bool m2_c_tag = false;
    bool m1_osc = false;
    bool m2_osc = false;

    int m1_resonance_barcode = -10;
    int m2_resonance_barcode = -10;

    bool m1_from_hard_scatt_before_gs = false;
    bool m1_from_hard_scatt_after_gs  = false;
    bool m2_from_hard_scatt_before_gs = false;
    bool m2_from_hard_scatt_after_gs  = false;
    int  m1_hard_scatt_in_bar1 = -10;
    int  m2_hard_scatt_in_bar1 = -10;
    double m1_hard_scatt_Q = -10.;
    double m2_hard_scatt_Q = -10.;

    int m1_earliest_parent_id = 0;
    int m2_earliest_parent_id = 0;

    bool from_same_gluon_photon_splitting_or_both_HQ_incoming = false;
    bool skip_event_origin_analysis = false;

    // 4-vectors for gluon splitting kinematics
    TLorentzVector vg, vQ1, vQ2, vm1out1, vm1out2, vm2out1, vm2out2;

    // History vectors (storage keeps them alive; pointers point into storage)
    std::vector<std::vector<int>>      m1_history_storage;
    std::vector<std::vector<int>>      m2_history_storage;
    std::vector<std::vector<Particle>> m1_history_particle_storage;
    std::vector<std::vector<Particle>> m2_history_particle_storage;

    std::vector<std::vector<int>>*      m1_history          = nullptr;
    std::vector<std::vector<int>>*      m2_history          = nullptr;
    std::vector<std::vector<Particle>>* m1_history_particle = nullptr;
    std::vector<std::vector<Particle>>* m2_history_particle = nullptr;

    std::vector<int> m1_parton_ancestor_ids;
    std::vector<int> m2_parton_ancestor_ids;
    std::vector<int> m1_parton_ancestor_bars;
    std::vector<int> m2_parton_ancestor_bars;

    std::vector<int> m1_multi_hf_quark_ids;
    std::vector<int> m2_multi_hf_quark_ids;

    // Per-muon first HF hadron kinematics (stored in TruthExtras since they belong to tracing)
    std::vector<float>  m1_first_hf_hadron_prt_pt_eta_phi_m_storage;
    std::vector<float>  m2_first_hf_hadron_prt_pt_eta_phi_m_storage;
    std::vector<float>* m1_first_hf_hadron_prt_pt_eta_phi_m = nullptr;
    std::vector<float>* m2_first_hf_hadron_prt_pt_eta_phi_m = nullptr;

// --------------------- cross-section tracking ---------------------------

    int    pair_counter = 0;
    double total_crossx = 0.;

    // truncated-history diagnostics
    long long m_n_bhadron_muons           = 0;  // muons that entered B-hadron tracing
    long long m_n_truncated_bhadron_muons = 0;  // of those, FindHeavyQuarks returned -1
    int       m_truncated_bc_min          = -1; // barcode range of truncated eldest B-hadrons
    int       m_truncated_bc_max          = -1;
    int       m_truncated_mu_bc_min       = -1; // barcode range of the muons with truncated B-hadron history
    int       m_truncated_mu_bc_max       = -1;
    double from_resonance_total_crossx = 0.;
    double from_same_b_total_crossx = 0.;
    double either_from_tau_total_crossx = 0.;
    double both_incoming_total_crossx = 0.;
    double both_incoming_FE_QQ_from_same_b_total_crossx = 0.;
    double FE_total_crossx = 0.;
    double from_same_gluon_spitting_total_crossx = 0.;
    double hard_QQ_scatt_total_crossx = 0.;
    double FE_from_same_b_total_crossx = 0.;
    double FE_from_same_GS_total_crossx = 0.;
    double FE_from_diff_ancestors_total_crossx = 0.;
    double FE_from_same_ancestors_not_same_b_or_gs_total_crossx = 0.;
    double skipped_event_crossx = 0.;

// --------------------- histogram & category labels ---------------------------

    std::vector<std::string> parentGroupLabels = {
        "direct b","b to c","direct c","s/light","direct photon","Drell-Yan"};
    int nParentGroups = static_cast<int>(parentGroupLabels.size());

    std::vector<std::string> HardScattCategoryLabels = {
        "gg->gg","qqbar->gg","gq->gq","flavor creation","flavor excitation","QQ'->QQ'","gg->qqbar","qq'->qq'"};
    int nHardScattCategories = static_cast<int>(HardScattCategoryLabels.size());

    std::vector<std::string> HFMuonPairOriginCategoryLabels = {
        "flavor creation","same G(/#gamma)S FSR","same GS ISR 0 hard scatt",
        "same GS ISR 1 hard scatt","same GS ISR both hard scatt","diff GS same hard scatt","others"};
    int nHFMuonPairOriginCategories = static_cast<int>(HFMuonPairOriginCategoryLabels.size());

// --------------------- output histograms ---------------------------

    TH1D* h_numMuonPairs = nullptr;

    TH2D* h_parent_groups[ParamsSet::nSigns][2] = {};
    TH2D* h_hard_scatt_categr_vs_origin_categr[ParamsSet::nSigns][2] = {};
    TH2D* h_both_from_b_hard_scatt_categr_vs_origin_categr[ParamsSet::nSigns][2] = {};
    TH2D* h_both_from_c_hard_scatt_categr_vs_origin_categr[ParamsSet::nSigns][2] = {};
    TH2D* h_one_from_b_one_from_c_hard_scatt_categr_vs_origin_categr[ParamsSet::nSigns][2] = {};

    TH1D* h_muon_pair_origin_categr[ParamsSet::nSigns][2] = {};
    TH1D* h_both_from_b_muon_pair_origin_categr[ParamsSet::nSigns][2] = {};
    TH1D* h_both_from_c_muon_pair_origin_categr[ParamsSet::nSigns][2] = {};
    TH1D* h_one_from_b_one_from_c_muon_pair_origin_categr[ParamsSet::nSigns][2] = {};

    TH1D* h_Qsplit_gs_ISR_one_hard_scatt[ParamsSet::nSigns][2] = {};
    TH1D* h_Qsplit_gs_FSR[ParamsSet::nSigns][2] = {};
    TH1D* h_Qsplit_to_mHard_gs_ISR_one_hard_scatt[ParamsSet::nSigns][2] = {};
    TH1D* h_Qsplit_to_mHard_gs_FSR[ParamsSet::nSigns][2] = {};

// --------------------- output log files ---------------------------

    std::ofstream* m_crossx_summary_file = nullptr;
    std::ofstream* m_unspecified_parent_file = nullptr;
    std::ofstream* m_FE_file = nullptr;
    std::ofstream* m_very_bad_warning_file = nullptr;
    std::ofstream* m_very_low_minv_resonance_file = nullptr;
    std::ofstream* m_hard_scattering_warning_file = nullptr;
    std::ofstream* m_HF_pair_origin_others_category_file = nullptr;
    std::ofstream* m_other_flavor_category_file = nullptr;
    std::ofstream* m_b_parent_file[ParamsSet::nSigns][2] = {};
    std::ofstream* m_c_parent_file[ParamsSet::nSigns][2] = {};
    std::ofstream* m_debug_history_file    = nullptr;
    std::ofstream* m_debug_bhadron_id_file = nullptr;

// --------------------- method declarations ---------------------------

    void InitParamsExtra();
    void InitInputExtra();
    void InitTempVariablesExtra();
    void InitOutputHistsExtra();
    void InitOutputExtra();
    void HistAdjustExtra();
    void FinalizeExtra();

    void PerformTruthPairAnalysis();
    void PerPairCrossxUpdate();

    void ResonanceNameMap();
    void FillNumMuonPairsHist(int nPairsAfter, double weight) {
        if (h_numMuonPairs) h_numMuonPairs->Fill(nPairsAfter - 0.5, weight);
    }

    void MuonPairAncestorTracing();
    void MuonPairTagsReinit();
    void SingleMuonAncestorTracing(bool isMuon1);
    std::pair<int,int> UpdateCurParents(bool isMuon1, std::vector<int>& cur_prt_bars,
                                        std::vector<int>& cur_prt_ids, bool before_gs,
                                        bool& prev_out_hard_scatt, int hf_quark_index = -1000000);
    int FindHeavyQuarks(std::vector<int>& cur_prt_ids, std::vector<int>& cur_prt_bars,
                        int quark_type, bool isMuon1, int prev_hq_bar, int hadron_child_id = 0);
    int GluonHistoryTracking(int gluon_bar, bool isMuon1);
    int HardAnalysisCategr(int in_bar1, int in_bar2);
    int ParentGrouping(std::vector<int>& parent_ids, bool c_tag, bool prev_is_lepton);
    void GetPtEtaPhiMFromBarcode(int barcode, std::vector<float>* pt_eta_phi_m);
    void HFMuonPairAnalysis();
    void FillCategoryHistograms(TH1D* horig, TH2D* hhard_vs_orig);
    void CrossxClear();
    void WriteCrossxSummary();
    void PrintHistory(std::ostream* f, bool print_single, bool muon1_sameancestor,
                      bool print_category = false);
};
