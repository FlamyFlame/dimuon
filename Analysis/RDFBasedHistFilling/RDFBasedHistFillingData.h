#pragma once
#include "../MuonObjectsParamsAndHelpers/PbPbBaseClass.h"
#include "../MuonObjectsParamsAndHelpers/PPBaseClass.h"
#include "../MuonObjectsParamsAndHelpers/DatasetTriggerMap.h"
#include "../Utilities/HistFillUtils.h"
#include "CommonEffcyConfig.h"
#include "CorrectionStages.h"
#include "RDFBasedHistFillingBaseClass.cxx"

class RDFBasedHistFillingData : public virtual RDFBasedHistFillingBaseClass{
protected:
// --------------------- class variables ---------------------------

    int run_year;
    bool isForSoumya;

    std::string isForSoumya_suffix;
    std::string qEtaBin_suffix;
    std::string trig_suffix;       // includes _no_trg_plots suffix when doTrigEffcy=false; used for output path
    std::string base_trig_suffix;  // trigger type only, no _no_trg_plots; used for input ntuple paths
    std::string input_mindR_suffix; // e.g. "_mindR_0_02" appended between trig_suffix and _res_cut_v2 in input paths; "" for old files

    std::string out_file_suffix;

    bool trigger_effcy_calc = false;  // derived in TriggerModeSettings(): true iff trigger_mode ∈ {0,1} AND NOT (isPbPb && isRun3 && mu4_nominal_pbpb_NO_trig_calc)
    bool use_mu6_for_trg_eff = false; // derived: true when trigger_effcy_calc && trigger_mode == 1

    std::vector<std::string> categories_essential;
    std::vector<std::string> trigs;
    std::map<std::string, std::string> trig_to_filter_str_map;
    std::vector<std::pair<std::string, std::string>> trigs_pair;

    std::vector<std::string> trg_effcy_biases;

    std::map<std::string, TGraphAsymmErrors*> graph_map;
    std::vector<std::string> graphs_to_not_write {};

    // pt2nd/eta2nd/phi2nd/q_eta2nd: probe-muon 1D num/denom hists for the data-vs-MC
    // singles-efficiency comparison (mc_trigger_efficiency.md §3.1)
    std::vector<std::string> single_muon_trig_effcy_var1Ds = {"Deta", "Deta_zoomin", "Dphi", "Dphi_zoomin", "DR", "DR_zoomin", "DR_0_2", "minv_zoomin", "pair_pt_log", "pt2nd", "eta2nd", "phi2nd", "q_eta2nd"};
    std::vector<std::array<std::string, 2>> single_muon_trig_effcy_var2Ds = {{"phi2nd","pt2nd"}, {"q_eta2nd","pt2nd"}, {"q_eta2nd","phi2nd"}, {"pt2nd", "DR_zoomin"}, {"pair_pt_log", "DR_zoomin"}};
    std::vector<std::array<std::string, 3>> single_muon_trig_effcy_var3Ds = {{"phi2nd","q_eta2nd","pt2nd"}};

    // --- levels of trigger efficiency filter to be summed, pre- & post sum ---
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_1D_pre_sum;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_2D_3D_pre_sum;

    std::vector<std::string> trg_effcy_filters_1D_pre_sum;
    std::vector<std::string> trg_effcy_filters_2D_3D_pre_sum;

    std::vector<int> levels_trg_effcy_to_be_summed = {0,1}; // HARD-CODED for now: arbitrary leveling is very complicated; for Pb+Pb, meaning mu1/mu2 pass mu4 MUST precede centrality binning
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_to_be_summed;
    std::vector<std::string> trg_effcy_filters_to_be_summed;

    std::vector<std::vector<std::string>> levels_trg_effcy_filters_1D_post_sum;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_2D_3D_post_sum;

    std::vector<std::string> trg_effcy_filters_1D_post_sum;
    std::vector<std::string> trg_effcy_filters_2D_3D_post_sum;

// --------------------- kinematics configuration ---------------------------

    using QEtaBinning = std::vector<std::pair<float, float>>;
    QEtaBinning q_eta_proj_ranges;

    std::vector<std::string> q_eta_ranges_str;

    std::vector<std::pair<float, float>> pair_pT_ranges_for_weighted_effcy_dR_fitting = {
        {8, 12},
        {12, 24},
        {24, 80}
    };


// --------------------- protected class methods ---------------------------

    RDFBasedHistFillingData(int run_year_input, bool isForSoumya_input);

    virtual void    InitOutput() override;
    virtual void    InitAnalysisSettingsHook() override{
        return InitializeDataImpl();
    }

    void    InitializeDataImpl(); // initializations common for all data types
    void    InitializeDataCommon(); // initializations common for all data types
    virtual void    InitializeDataExtra(){} // initializations for specific child-class data types
    virtual void    TriggerModeSettings();

    void            BuildHistBinningMapDataImpl();
    void            BuildHistBinningMapDataCommon();
    virtual void    BuildHistBinningMapDataExtraHook(){}
    virtual void    BuildHistBinningMapExtra() override{
        return BuildHistBinningMapDataImpl();
    }

    void            BuildFilterToVarListMapDataImpl();
    virtual void    BuildFilterToVarListMapExtra() override{ 
        return BuildFilterToVarListMapDataImpl();
    }
    void            BuildFilterToVarListMapDataCommon();
    void            BuildTrgEffcyFilterToVarListMap();
    virtual void    BuildFilterToVarListMapDataExtraHook(){}

    void            FlattenTrigEffcyFilters();
    void            FlattenTrigEffcyFiltersDataCommon();
    virtual void    FlattenTrigEffcyFiltersExtra();

    void            BuildFlattenedTrgEffcyFilterToVarListMap();
    void            BuildFlattenedTrgEffcyFilterToVarListMapDataCommon();
    virtual void    BuildFlattenedTrgEffcyFilterToVarListMapExtra(){}

    virtual bool    IsPbPb() const { return false; } // avoids dynamic_cast<PbPb*> cross-dependency when compiling PP and PbPb separately
    std::string     generic_weight_col;
    // Weight column for the "_jacobian_corrected" twins of the generic histograms, i.e. the SAME
    // correction as generic_weight_col divided by dR (the dR Jacobian, d/ddR). It MUST be a
    // different column from generic_weight_col: until 2026-08-25 the "_jacobian_corrected"
    // booking below was handed generic_weight_col itself, so h_DR_op and
    // h_DR_op_jacobian_corrected came out bit-identical -- the name promised a 1/dR weighting
    // that was never applied. Set by the subclass that sets generic_weight_col
    // (RDFBasedHistFillingPP::FillHistogramsGeneric -> "w_reco_trig_over_dr").
    std::string     generic_jacobian_weight_col;
    virtual void    FillHistograms() override;
    virtual void    FillHistogramsGeneric();
    // Books the "_jacobian_corrected" twins of the generic histograms with
    // generic_jacobian_weight_col (never with generic_weight_col -- see there).
    void            BookJacobianCorrectedGeneric(const std::string& category,
                                                 ROOT::RDF::RNode df,
                                                 const std::vector<std::string>& e1D,
                                                 const std::vector<std::array<std::string,2>>& e2D,
                                                 const std::vector<std::array<std::string,3>>& e3D);
    virtual void    FillHistogramsCrossx() = 0; // trigger_mode == 2 crossx filling (opposite-sign only, with signal cuts)
    virtual void    FillHistogramsSingleMuonEffcy() = 0;
    virtual void    FillHistogramsDimuTrigGivenMu4() = 0;
    virtual void    FillHistogramsMu4GivenMB() = 0;
    virtual void    FillTrigEffcyHistsInvWeightedbySingleMuonEffcies() = 0;
    // bool            PassSingleMuonGapCut(float meta, float mpt, int mcharge);

    virtual void    OpenEffcyPtFitFile() = 0;

    void            HistPostProcessDataImpl();
    virtual void    HistPostProcessExtra() override{
        HistPostProcessDataImpl();
    }
    void            HistPostProcessDataCommon();
    virtual void    HistPostProcessDataExtra(){}

    void            SumSingleMuonTrigEffHists();
    void            SumSingleMuonTrigEffHistsDataCommon();
    virtual void    SumSingleMuonTrigEffHistsExtra(){}

    virtual void    CalculateSingleMuonTrigEffcyRatios() = 0;
    void            CalculateSingleMuonTrigEffcyRatiosHelper(const std::vector<std::string>& categories);
    
    virtual void    MakeAndWriteSingleMuonTrigEffPtGraphs() = 0;
    void            MakeAndWriteSingleMuonTrigEffPtGraphsHelper(const std::vector<std::string>& categories);
    virtual void    MakeAndWriteDRTrigEffGraphs() = 0;
    void            MakeAndWriteDRTrigEffGraphsHelper(const std::vector<std::string>& categories);

    static std::string      FindBinReturnStr(float number, const std::vector<std::pair<float, float>>& ranges);
    static std::string      FindCtrSuffix(int centrality);
    static float            EvaluateSingleMuonEffcyPtFitted(const std::string& ctr_suffix, bool charge_positive, float pt, float q_eta);
    static float            EvaluateSingleMuonEffcy(const std::string& ctr_suffix, bool charge_positive, float pt, float q_eta);

    // --- Run 2 single-muon reconstruction-efficiency PLACEHOLDER (eps1*eps2 proxy) ---
    // Loads EfficiencyCorrs/EffFiles/run2_reco_eff_placeholder.root. PbPb: the
    // colleague's Run 2 Medium-mu reco-eff logistic TF1 fits (eps_reco vs pT) per
    // q*eta slice and centrality, evaluated at the exact muon pT. pp: barrel/endcap
    // TGraphs (HF R_AA Fig.31). This is a temporary stand-in until the proper 3D
    // pair efficiency exists (task_05).
    // See docs/tracking/reco_eff_placeholder_run2.md.
    // use_tight selects the WP-matched reco-eff placeholder keys (tf1_reco_eff_{wp}_pbpb_*,
    // gr_reco_eff_{wp}_pp_*). NOMINAL = tight (must match the DATA crossx WP; a Tight-selected
    // spectrum MUST get the Tight reco-eff, never the Medium one). See docs/muon_wp_registry.md §4.
    static void             OpenRecoEffPlaceholderFile(bool use_tight = true);
    // centrality < 0 => pp (barrel/endcap by |q_eta|); otherwise PbPb (F.2 ctr interval).
    static float            EvaluateSingleMuonRecoEffPlaceholder(int centrality, float pt, float q_eta);

    virtual void     WriteOutputExtra() override;
    virtual void     CleanupExtra() override;

public:
enum HistFillingCycle{
    generic = 1,
    inv_weight_by_single_mu_effcy = 2,
    inv_weight_by_dR_effcy_corr = 3
};
    // Public method to run histogram filling
    void RunFillHistograms() { FillHistograms(); }

    // ROUND 8 (user): the COARSE, gap-INCLUSIVE q*eta binning is the NOMINAL one for the
    // single-muon turn-on fits. It is contiguous, so there are no unfitted holes, no 2D
    // fallback and no -1 'no efficiency' sentinel (that sentinel is what silently dropped
    // pairs from the corrected crossx -- pp_trig_eff_highpt_jump.md). Set false to fall
    // back to the LEGACY fine, gap-EXCLUSIVE binning.
    bool useCoarseQEtaBin = true;
    int hist_filling_cycle = generic;
    int trigger_mode = 1;
    bool useMu4NoL1Leg = true;  // if true, require the probe muon to pass the mu4noL1 (unseeded) leg for _mu4_mu4noL1 filters
    double mindR_trig = 0.02;   // > 0: search input files with _mindR_X_XX suffix; <= 0: use old input files (no suffix)
    bool isScram = false;
    bool isTight = true;  // NOMINAL muon working point = TIGHT (2026-07-07). When true, the DATA
                          // crossx path applies Filter("pair_pass_tight") to df_op/df_ss and the
                          // Tight reco-eff placeholder keys are used. Set false to recover Medium
                          // (WP systematic; routed to a distinct _medium_wp output so it never
                          // clobbers the Tight nominal). Only the quality bit (8 Medium -> 16 Tight)
                          // differs. See docs/muon_wp_registry.md §3-4.
    bool doTrigEffcy = true; // default true; derived from trigger_effcy_calc in TriggerModeSettings()
    bool mu4_nominal_pbpb_NO_trig_calc = false; // PbPb nominal pipeline: use mu4 trigger for event selection only (no trig effcy derivation)
    // PUBLIC (set from run_template_fit_* macros). Low-mass dimuon TEMPLATE-FIT pass: read the
    // _no_res_cut ntuples (resonances PRESENT) and produce ONLY the 0-4 GeV minv template spectra
    // D_OS/D_SS (1D + 2D vs pair pT/eta), to a DISTINCT output (out_file_suffix += "_template_fit").
    // Use the SAME trigger_mode/mu4_nominal flags as nominal crossx. MUST stay public so the cling
    // macro assignment compiles (a protected member silently fails -> runs in nominal mode and
    // overwrites the nominal output; cf. the 2026-06-22 output_single_muon_tree incident). Not to be
    // combined with trigger_effcy_calc. See docs/tracking/low_mass_dimuon_template_fit.md.
    bool low_mass_template_calc = false;
    // PUBLIC sub-flag of low_mass_template_calc: when BOTH are true, read the SCRAMBLED muon_pairs
    // (ScrambGen mixed-event output, *_scrambled.root) instead of _no_res_cut, and write the
    // mixed-event combinatoric template T_mix to a distinct *_template_fit_mixed_event output. Same
    // 0-4 GeV OS+SS minv fill as the data D_OS/D_SS. Must stay public (cling-macro set; cf. incident).
    bool mixed_event_template = false;
    // PUBLIC sub-flag of mixed_event_template (Pb+Pb only; template_fit_analysis_decisions.md TF10 §4c, Step 7):
    // read the mixed pairs built by ScrambGen::RunSingleMuOnly from SINGLE-MUON-ONLY events
    // (muon_pairs_pbpb_20YY_single_mu4_single_mu_only_evts[_tight]_scrambled.root, WP from isTight) and write a
    // distinct *_template_fit_mixed_event_single_mu_only output. In this mode the template-fit histograms carry the
    // weight 1/(eps1*eps2) (TF11, user 2026-11-13): each muon's mu4 efficiency at its own pT, q*eta and own-event
    // centrality -- each muon passed mu4 independently in its own event, so no same-event dR trigger correlation.
    bool mixed_event_single_mu_only = false;
    // PUBLIC (cling-macro set; must stay public, cf. the incident above). OS-SS SUBTRACTION crossx pass
    // (Pb+Pb): books ONLY the TAA-weighted + counts families that the combined crossx plotter draws
    // (pT-eta, pT-m_mumu, pT-dR 2Ds, dR-eta-pT 3D; nominal pT_bins_150 and opt-in pT_bins_120), each as
    // an OS histogram under its NOMINAL name plus an SS twin ("h2d_ss_..."/"h3d_ss_...") filled with
    // identical cuts, binning and weight chain from df_ss, to a DISTINCT output
    // (out_file_suffix += "_ss_subtr_crossx") so the nominal crossx file is never rewritten.
    // Reads the same V1 input as nominal: set mu4_nominal_pbpb_NO_trig_calc too. Not for trigger_effcy_calc.
    bool ss_subtr_crossx = false;
    // PUBLIC. Pb+Pb trigger-efficiency pass only: fill the centrality-dependent probe q*eta axes UNREBINNED
    // (makeEtaTrigEffcyBinning(1) in every class) to a DISTINCT output ("_unrebinned_q_eta"). The default axes of
    // 30-50 / 50-80 % (rebin 2 / 4) have bins straddling the 0.1 edges of Mu4FineQEta (muons counted in two cells);
    // docs/tracking/pbpb_mu4_year_combined_baseline.md R1.
    bool unrebinned_ctr_q_eta = false;

    bool save_non_sepr_trg_hists = false; // save trigger efficiency histograms without separation requirement
    bool save_good_accept_trg_hists = false; // save trigger efficiency histograms with good acceptance requirement

    // Explicit defaults: these were UNINITIALISED and are read in FillHistograms* by the
    // trigger-efficiency pipelines, which never assign them -- undefined behaviour that
    // decided whether a whole histogram family was produced. Nominal = generic on,
    // the legacy `_wgapcut` diagnostic off.
    bool output_generic_hists = true;
    bool output_gapcut_hists = false;

    // ROUND 8 (user): apply ParamsSet::single_mu_fiducial_gap_cuts to the tag-and-probe
    // PROBE, so the data single-muon efficiency is measured on the same fiducial region
    // the analysis applies it to. PROBE ONLY (user decision): eps^nc is a per-muon
    // efficiency and is only ever evaluated for muons outside the gaps, so the tag's
    // location does not enter its definition; cutting the tag as well would only cost
    // statistics. Output carries a distinct suffix so nominal is never clobbered.
    bool apply_fiducial_gap_cut = true;

    bool filter_out_photo_resn_for_trig_effcy = true;
    bool use_3D_2nd_muon = false; // if true, use 3D kinematics (phi, q*eta, pT) for single (2nd) muon trigger efficiencies
    bool use_pT_fitting_single_muon_effcy = true;


    ~RDFBasedHistFillingData(){}
    
};


// ----------------------------------------------------------------------------------------------------------------
class RDFBasedHistFillingPP : public RDFBasedHistFillingData{

protected:
// --------------------- protected class variables ---------------------------
    double pp_crossx_lumi_factor = -1.; // set in InitializePPExtra(); -1 = not set / not applicable

    // --- muon working-point (WP) filter bookkeeping -------------------------------------------
    // The Tight-WP Filter on df_op/df_ss must be applied EXACTLY ONCE, and it must be applied
    // BEFORE any histogram is booked off those dataframes. See ApplyMuonWorkingPointFilter().
    bool wp_filter_applied = false;

    std::vector<int> levels_trg_effcy_to_be_summed_w_musign_summing;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_to_be_summed_w_musign_summing;
    std::vector<std::string> trg_effcy_filters_to_be_summed_w_musign_summing;
    
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_1D_post_sum_w_musign_summing;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_2D_3D_post_sum_w_musign_summing;

    std::vector<std::string> trg_effcy_filters_1D_post_sum_w_musign_summing;
    std::vector<std::string> trg_effcy_filters_2D_3D_post_sum_w_musign_summing;

// --------------------- protected class methods ---------------------------

    virtual void        SetIOPathsHook() override;
    void                InitializePPExtra();
    virtual void        InitializeDataExtra() override{ return InitializePPExtra(); }
    virtual void        FlattenTrigEffcyFiltersExtra() override;
    
    virtual void        FillHistogramsSingleMuonEffcy() override;
    virtual void        FillHistogramsDimuTrigGivenMu4() override;
    virtual void        FillHistogramsMu4GivenMB() override;
    virtual void        FillTrigEffcyHistsInvWeightedbySingleMuonEffcies() override;
    virtual void        FillHistogramsCrossx() override;
    virtual void        FillHistogramsGeneric() override;

    // Applies the NOMINAL Tight muon working point to df_op/df_ss, once, before anything is
    // booked from them. Idempotent (guarded by wp_filter_applied) and a no-op when isTight is
    // false (the Medium WP-systematic escape hatch). See the definition in
    // RDFBasedHistFillingPP.cxx for the physics.
    void                ApplyMuonWorkingPointFilter();

    virtual void        OpenEffcyPtFitFile() override;

    // --- the per-pair efficiency weight chain (2026-08-17) -------------------------------------
    // Opens the two MC-derived pair corrections the pp24 crossx applies on top of the DATA
    // single-muon turn-ons, and adds the weight columns. Both were previously written out FIVE
    // times, verbatim, in FillHistogramsGeneric/FillHistogramsCrossx; they are factored here so
    // the crossx, the same-sign crossx, the no-minv passes and the generic histograms can never
    // drift apart. See docs/tracking/pp24_trig_eff_hybrid_application.md Physics Procedure §2.
    //   eps_trig -- the HYBRID per-pair 2mu4 efficiency (Utilities/PairTrigEffCrossxEvaluator.h):
    //               data singles x MC dR correlation correction below the last two coarse
    //               pair-pT bins, single-value MC pair efficiency x SF1 SF2 in them -- LEGACY:
    //               (SINCE 2026-12-03, USER D11 FINAL: eps1 eps2 eps_dR over 9-150 GeV for both signs, cascade own 9-eta -> own 3-|eta| -> other sign 9-eta -> other sign 3-|eta| -> eps_dR = 1 + warning; the single-value region B is OBSOLETE -- pp24_dr_fit_plateau_reach_highpt.md § 3f)
    //   eps_reco -- pp24-fullsim 3D bin-by-bin PAIR reco efficiency x muon SF product, at the reco
    //               (pT, eta^pair, m) (Utilities/PairRecoEffRecoBinnedEvaluator.h, SF product)
    void                OpenPairEfficiencyInputs();
    ROOT::RDF::RNode    AddPairEfficiencyWeightColumns(ROOT::RDF::RNode df);
    void                PrintPairEfficiencyStats();
    // Runs AFTER the RDF event loop has been materialised, which is where the per-pair census of
    // the two MC corrections becomes meaningful.
    // Also records the applied pair-reco-efficiency product in the output file (provenance TNamed).
    virtual void        HistPostProcessDataExtra() override;

    void                SumSingleMuonTrigEffHistsPP();
    virtual void        SumSingleMuonTrigEffHistsExtra() override{ return SumSingleMuonTrigEffHistsPP();}

    virtual void        CalculateSingleMuonTrigEffcyRatios() override;
    virtual void        MakeAndWriteSingleMuonTrigEffPtGraphs() override;
    void                MakeAndWriteDRTrigEffGraphs() override;

public:

    int RunYear() const { return run_year; }

    // VERSION of the applied pair reco efficiency: "" = no truth eta^pair reweighting (unsuffixed output, R_AA input; D2),
    // "rw_smooth" | "rw_interp" = reweighted (output suffix _<version>). docs/tracking/pp_crossx_propagation_202611.md.
    // Nominal crossx pass only.
    std::string pair_reco_eff_rw = "";

    // pp24 JET-TRIGGERED sample (docs/tracking/pp24_jettrig_mu4_dr_data_check.md D2): trigger_mode 1 ONLY = the NOMINAL
    // mu4 tag-and-probe P(2mu4 | mu4, dR > 0.8) on the jet-sample pairs (method 2). Switches ONLY the I/O to
    // JetTrigCfg::Dir() (Utilities/PPJetTrigConfig.h); every selection is the nominal one.
    bool jettrig_sample = false;

    explicit RDFBasedHistFillingPP(int run_year_input, bool isForSoumya_input = false)
    : RDFBasedHistFillingData (run_year_input, isForSoumya_input){
        std::cout << "constructor for pp called" << std::endl; 
    }
    ~RDFBasedHistFillingPP(){
        std::cout << "destructor for pp called" << std::endl;
    }

};

// ----------------------------------------------------------------------------------------------------------------
class RDFBasedHistFillingPbPb : public RDFBasedHistFillingData, public PbPbBaseClass<RDFBasedHistFillingPbPb>{
protected:

// --------------------- protected class variables ---------------------------

    std::vector<std::string> ctr_musign_categories;
    
    std::vector<std::string>                var1D_list_no_ctr_rebin; // list of 1D variables for which we apply NO ctr rebinning
    std::map<std::string, std::vector<int>> var1D_excep_ctr_rebin_factor_map; // map of 1D variables to exception ctr rebinning

    std::vector<std::vector<std::string>> levels_trg_effcy_filters_ctr_dep_pre_sum;
    std::vector<std::string> trg_effcy_filters_ctr_dep_1D_pre_sum;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_ctr_dep_post_sum;
    std::vector<std::string> trg_effcy_filters_ctr_dep_1D_post_sum;
    
    std::vector<float> pT_bins_edges_for_trg_effcy_ctr_dep = {4, 6, 8, 12, 30}; // pT binning for centrality dependence of single-muon trigger efficiencies
    std::vector<std::string> pT_bins_for_trg_effcy_ctr_dep;
    
    //-------------- levels of trigger efficiency filter pre- & post sum, with mu sign & ctr summing --------------
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_1D_pre_sum_w_musign_ctr_summing;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing;

    std::vector<std::string> trg_effcy_filters_1D_pre_sum_w_musign_ctr_summing;
    std::vector<std::string> trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing;

    std::vector<std::vector<std::string>> levels_trg_effcy_filters_1D_post_sum_w_musign_ctr_summing;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_2D_3D_post_sum_w_musign_ctr_summing;

    std::vector<std::string> trg_effcy_filters_1D_post_sum_w_musign_ctr_summing;
    std::vector<std::string> trg_effcy_filters_2D_3D_post_sum_w_musign_ctr_summing;

    //-------------- levels of trigger efficiency filter pre- & post sum, with ctr summing --------------
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_1D_pre_sum_w_ctr_summing;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing;

    std::vector<std::string> trg_effcy_filters_1D_pre_sum_w_ctr_summing;
    std::vector<std::string> trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing;

    std::vector<std::vector<std::string>> levels_trg_effcy_filters_1D_post_sum_w_ctr_summing;
    std::vector<std::vector<std::string>> levels_trg_effcy_filters_2D_3D_post_sum_w_ctr_summing;

    std::vector<std::string> trg_effcy_filters_1D_post_sum_w_ctr_summing;
    std::vector<std::string> trg_effcy_filters_2D_3D_post_sum_w_ctr_summing;

// --------------------- protected class methods ---------------------------

    bool                IsPbPb() const override { return true; }
    virtual void        SetIOPathsHook() override;
    void                InitializePbPbExtra();
    virtual void        InitializeDataExtra() override{ return InitializePbPbExtra(); }
    void                BuildHistBinningMapPbPbExtra();
    virtual void        BuildHistBinningMapDataExtraHook() override{ return BuildHistBinningMapPbPbExtra();}
    virtual void        BuildFlattenedTrgEffcyFilterToVarListMapExtra() override;
    virtual void        FlattenTrigEffcyFiltersExtra() override;

    void                CreateBaseRDFsPbPbExtra();
    virtual void        CreateBaseRDFsExtra() override{ return CreateBaseRDFsPbPbExtra(); }
    virtual void        FillHistogramsSingleMuonEffcy() override;
    virtual void        FillHistogramsDimuTrigGivenMu4() override;
    virtual void        FillHistogramsDimuTrigGivenMu4CtrDep();
    virtual void        FillHistogramsMu4GivenMB() override;
    virtual void        FillHistogramsMu4GivenMBCtrDep();
    virtual void        FillTrigEffcyHistsInvWeightedbySingleMuonEffcies() override;
    virtual void        FillHistogramsCrossx() override;

    virtual void        OpenEffcyPtFitFile() override;

    void                HistPostProcessPbPb();
    virtual void        HistPostProcessDataExtra() override{ return HistPostProcessPbPb();}
    void                SumSingleMuonTrigEffHistsPbPb();
    virtual void        SumSingleMuonTrigEffHistsExtra() override{ return SumSingleMuonTrigEffHistsPbPb();}

    virtual void        CalculateSingleMuonTrigEffcyRatios() override;
    virtual void        MakeAndWriteSingleMuonTrigEffPtGraphs() override;
    void                MakeAndWriteDRTrigEffGraphs() override;
    void                MakeAndWriteSingleMuonTrigEffCtrGraphs();

    AxisInfo            GetAxisInfo(const var1D& v, const std::string& filter) const override;
    void                ReadVar1DJson() override;

public:
    int RunYear() const { return run_year; }
    explicit RDFBasedHistFillingPbPb(int run_year_input, std::string ctr_binning_version_input = "default")
    : RDFBasedHistFillingData (run_year_input, false){
        isForSoumya = false;
        ctr_binning_version = ctr_binning_version_input;
        std::cout << "constructor for PbPb called, run year: " << run_year << ", isForSoumya: " << isForSoumya << ", ctr_binning_version: " << ctr_binning_version << std::endl; 
    }

    explicit RDFBasedHistFillingPbPb(int run_year_input, bool isForSoumya_input)
    : RDFBasedHistFillingData (run_year_input, isForSoumya_input){
        std::cout << "constructor for PbPb called, run year: " << run_year << ", isForSoumya: " << isForSoumya << ", ctr_binning_version: " << ctr_binning_version << std::endl; 
    }

    ~RDFBasedHistFillingPbPb(){
        std::cout << "destructor for PbPb called" << std::endl;
    }
};
