#include "RDFBasedHistFillingData.h"
#include <TF1.h>
#include <TH2D.h>
#include <TGraph.h>
#include <TKey.h>
#include "../Utilities/Mu4EffLowPtStitch.h"
#include <cmath>
#include <type_traits>

static TFile* s_effcy_pT_fit_file = nullptr;
// Mirrors of the instance q*eta configuration, so the STATIC efficiency evaluator below can
// use the SAME binning the graphs were produced with. Set once in the constructor.
static QEtaBinning s_q_eta_proj_ranges;
static bool        s_use_coarse_q_eta = true;

static std::map<std::string, TF1*> s_effcy_pT_fit_map;
// pp24 mu4 APPLIED eps (mu4_fine_q_eta_no_dr_scale.md D36; Utilities/Mu4EffLowPtStitch.h): the fitted graphs of any
// interpolation unit (MC-only, so none for data) keyed by their TF1 name, and the switch. Set ONLY by the pp loader
// (RDFBasedHistFillingPP::OpenEffcyPtFitFile); Pb+Pb keeps the pure fit.
static std::map<std::string, TGraph*> s_effcy_pT_graph_map;
static bool s_mu4_low_pt_interp = false;
static std::map<std::string, Mu4FineQEta::InterpRange> s_mu4_interp_range;   // per TF1 (D36; data: none)
// pp24 0.1 q*eta fits: the log slope may be negative, so the formula must not be extrapolated above
// the fit range, where it can fall to 0 (docs/tracking/mu4_fine_q_eta_no_dr_scale.md D11). The same clamp
// as SingleMuEffEvaluator, the denominator of the region-B SF.
static bool s_mu4_clamp_to_fit_range = false;
// Pb+Pb data mu4 (raa_real_pbpb_efficiencies_202612.md §2): the applied curve starts at the fit's first MEASURED point
// (Mu4FineQEta::FitEvalMin = max(TF1 xmin, first x of the g_ graph)), exactly as Split::AppliedFit evaluates it; filled by
// RDFBasedHistFillingPbPb::OpenEffcyPtFitFile only (empty = no lower clamp, every other consumer unchanged).
static std::map<std::string, double> s_mu4_eval_min;
static TFile* s_effcy_2D_hist_file = nullptr;
static std::map<std::string, TH2D*> s_effcy_2D_hist_map;

// Run 2 single-muon reco-efficiency PLACEHOLDER graphs (see header).
static TFile* s_reco_eff_ph_file = nullptr;
static std::map<std::string, TGraph*> s_reco_eff_ph_map;       // pp barrel/endcap (digitized points)
static std::map<std::string, TF1*>    s_reco_eff_ph_tf1_map;   // PbPb per (ctr, q*eta): colleague's Run 2 fit
// Muon WP for the reco-eff placeholder lookup: NOMINAL = tight (set in OpenRecoEffPlaceholderFile
// from the caller's isTight). Selects tf1_reco_eff_{tight,medium}_pbpb_* / gr_reco_eff_{...}_pp_*.
// MUST match the DATA crossx WP: a Tight-selected spectrum must get the Tight reco-eff correction.
static bool s_reco_eff_use_tight = true;

RDFBasedHistFillingData::RDFBasedHistFillingData(int run_year_input, bool isForSoumya_input)
: run_year (run_year_input), isForSoumya (isForSoumya_input){
    std::cout << " Histogram filling for data:" << std::endl << std::endl;

    std::cout << "The following public variable(s) **MUST** be checked:" << std::endl;
    std::cout << "--> trigger_mode: [INT] default 1 (single_mu4)" << std::endl;
    std::cout << "--> hist_filling_cycle: [INT] default generic" << std::endl;
    std::cout << "--> mu4_nominal_pbpb_NO_trig_calc: [BOOL] default false (set true for PbPb nominal pipeline)" << std::endl << std::endl;
    std::cout << "--> isForSoumya: [BOOL] default false" << std::endl;
    std::cout << "--> useCoarseQEtaBin: [BOOL] default true" << std::endl << std::endl;

    std::cout << "The following public variable(s) **SHOULD** be checked:" << std::endl;
    std::cout << "--> isScram: [BOOL] default false" << std::endl;
    std::cout << "--> isTight: [BOOL] default true (NOMINAL muon WP = Tight; set false for Medium systematic)" << std::endl;
    std::cout << "--> output_generic_hists: [BOOL] default false" << std::endl;
    std::cout << "--> save_non_sepr_trg_hists: [BOOL] default false" << std::endl;
    std::cout << "--> save_good_accept_trg_hists: [BOOL] default false" << std::endl;
    std::cout << std::endl;
}

void RDFBasedHistFillingData::InitializeDataImpl(){
    InitializeDataCommon();
    InitializeDataExtra();
}

void RDFBasedHistFillingData::InitializeDataCommon(){
    run_year %= 2000;

    isForSoumya_suffix = isForSoumya? "_for_soumya" : "";

    useCoarseQEtaBin |= isForSoumya;

    qEtaBin_suffix = isForSoumya    ? ""
                                    : (useCoarseQEtaBin  ? "_coarse_q_eta_bin"
                                                        : "_fine_q_eta_bin");

    SetQEtaProjRanges(run_year, q_eta_proj_ranges, q_eta_ranges_str, useCoarseQEtaBin);

    // BLOCKING COUPLING, checked at STARTUP rather than trusted to a comment.
    // The coarse q*eta binning's top edge and the fiducial gap cut's forward window MUST be the
    // same number. If they diverge, muons in between survive the cut with no fitted turn-on: the
    // evaluator does throw, but only if such a muon actually occurs -- arbitrarily late in a
    // multi-hour job, and never at all if that region happens to be empty in a given sample.
    // Fail here instead, before any event is read.
    if (useCoarseQEtaBin && !ParamsSet::single_mu_fiducial_gap_cuts.empty()) {
        const float qeta_top = q_eta_proj_ranges.back().second;
        const float gap_lo   = ParamsSet::single_mu_fiducial_gap_cuts.back().first;
        if (std::fabs(qeta_top - gap_lo) > 1e-4f)
            throw std::runtime_error(Form(
                "RDFBasedHistFillingData: coarse q*eta top edge (%.3f, CommonEffcyConfig.h) does "
                "not match the fiducial gap cut's forward window (%.3f, ParamsSet.h). Muons "
                "between them would survive the cut with no fitted turn-on. Fix one of the two.",
                qeta_top, gap_lo));
    }

    s_q_eta_proj_ranges = q_eta_proj_ranges;   // for the static evaluator
    s_use_coarse_q_eta  = useCoarseQEtaBin;

    if (isForSoumya){
        single_muon_trig_effcy_var1Ds = {};
        single_muon_trig_effcy_var2Ds = {{"q_eta2nd","pt2nd"}};
        single_muon_trig_effcy_var3Ds = {};
    }

    // Compute input_mindR_suffix: > 0 means use new files with mindR suffix; <= 0 means old files (no suffix)
    if (mindR_trig > 0) {
        std::string mindR_str = (mindR_trig == 0.01) ? "0_01" : "0_02";
        input_mindR_suffix = "_mindR_" + mindR_str;
    } else {
        input_mindR_suffix = "";
    }
    std::cout << "RDFBasedHistFillingData: mindR_trig=" << mindR_trig
              << ", input_mindR_suffix='" << input_mindR_suffix << "'"
              << ", useMu4NoL1Leg=" << useMu4NoL1Leg << std::endl;

    trig_to_filter_str_map["_mu4"] = "";
    if (useMu4NoL1Leg) {
        trig_to_filter_str_map["_mu4_mu4noL1"]           = "passmu4mu4noL1 && mu2nd_passmu4noL1";
        trig_to_filter_str_map["_2mu4_AND_mu4_mu4noL1"]  = "pass2mu4 && passmu4mu4noL1 && mu2nd_passmu4noL1";
    } else {
        trig_to_filter_str_map["_mu4_mu4noL1"]           = "passmu4mu4noL1";
        trig_to_filter_str_map["_2mu4_AND_mu4_mu4noL1"]  = "pass2mu4 && passmu4mu4noL1";
    }
    trig_to_filter_str_map["_2mu4"] = "pass2mu4";

    trg_effcy_biases = {"_sepr"};
    if (save_non_sepr_trg_hists) trg_effcy_biases.push_back("");
    if (save_good_accept_trg_hists) trg_effcy_biases.push_back("_good_accept");

    TriggerModeSettings();

    if (!trigger_effcy_calc) {
        qEtaBin_suffix = "_nominal";
    }

    // Fiducial-gap-cut variant gets its own token so it can never overwrite a no-gap-cut
    // output (round 8). Placed right after the q*eta-binning token, before the WP token.
    const std::string gap_suffix = (trigger_effcy_calc && apply_fiducial_gap_cut)
                                 ? "_qeta_fid" : "";
    out_file_suffix = trig_suffix + isForSoumya_suffix + qEtaBin_suffix + gap_suffix;
    if (save_non_sepr_trg_hists) out_file_suffix += "_w_nonsepr";
    if (save_good_accept_trg_hists) out_file_suffix += "_w_good_accept";
    // Muon working-point (WP) routing for the DATA crossx spectrum: NOMINAL = Tight
    // (isTight=true) keeps the un-suffixed nominal filename that downstream crossx plots
    // read; the Medium WP-systematic variant gets a DISTINCT _medium_wp output so the two
    // never clobber each other. Applied to EVERY Medium run (crossx AND trigger-eff graph
    // output AND template-fit) so a Medium systematic run never overwrites the Tight nominal
    // (the trig-eff graph file must be WP-suffixed too, else Medium clobbers the Tight turn-on
    // graphs). See docs/muon_wp_registry.md §3/§5. Nominal Tight stays unsuffixed.
    if (!isTight) out_file_suffix += "_medium_wp";
    // Low-mass template-fit pass writes to a DISTINCT output so it never overwrites the
    // nominal crossx histograms (it reads _no_res_cut, not V1). See low_mass_template_calc.
    if (low_mass_template_calc) out_file_suffix += "_template_fit";
    // Mixed-event combinatoric template (T_mix) goes to a further-distinct output so it never
    // overwrites the _no_res_cut template-fit (D_OS/D_SS) nor the nominal crossx.
    if (low_mass_template_calc && mixed_event_template) out_file_suffix += "_mixed_event";
    if (mixed_event_single_mu_only) {
        if (!(low_mass_template_calc && mixed_event_template))
            throw std::runtime_error("mixed_event_single_mu_only requires low_mass_template_calc && mixed_event_template");
        out_file_suffix += "_single_mu_only";
    }
    // OS-SS subtraction crossx pass: distinct output, never the nominal crossx file.
    if (ss_subtr_crossx) out_file_suffix += "_ss_subtr_crossx";
    if (unrebinned_ctr_q_eta) {
        if (!trigger_effcy_calc) throw std::runtime_error("unrebinned_ctr_q_eta requires trigger_effcy_calc");
        out_file_suffix += "_unrebinned_q_eta";
    }
}

void RDFBasedHistFillingData::FillHistograms(){
    std::cout << "Calling FillHistograms (cycle=" << hist_filling_cycle
              << ", trigger_effcy_calc=" << trigger_effcy_calc << ")" << std::endl;

    if (hist_filling_cycle == generic) {
        if (output_generic_hists) {
            FillHistogramsGeneric();
        }

        if (!trigger_effcy_calc) {
            // Pipeline 1 (nominal): crossx for signal pairs
            FillHistogramsCrossx();
        }

        if (trigger_effcy_calc) {
            // Pipeline 2 (trig effcy loop 1): single-muon no-correlation efficiency
            FillHistogramsSingleMuonEffcy();
        }
    } else if (hist_filling_cycle == inv_weight_by_single_mu_effcy && trigger_effcy_calc) {
        // Pipeline 3 (trig effcy loop 2): inverse-weighted dR corrections
        FillTrigEffcyHistsInvWeightedbySingleMuonEffcies();
    }
}

bool PassSingleMuonGapCut(float meta, float mpt, int mcharge){
    // parameters: eta and pT of the same muon
    if (fabs(meta) < ParamsSet::eta_gap_cut1) return false;
    if (mpt < 6){
        for (array<float,2> charge_eta_gap_cut : ParamsSet::charge_eta_gap_cuts){
            if (mcharge * meta > charge_eta_gap_cut[0] && mcharge * meta < charge_eta_gap_cut[1]) return false;
        }
    }
    // if (mpt < 6 && fabs(meta) > ParamsSet::eta_gap_cut2[0] && fabs(meta) < ParamsSet::eta_gap_cut2[1]) return false;
    return true;
}

bool MuPairPassGapCut(float m1eta, float m1pt, int m1charge, float m2eta, float m2pt, int m2charge){
    return PassSingleMuonGapCut(m1eta, m1pt, m1charge) && PassSingleMuonGapCut(m2eta, m2pt, m2charge);
}

// Books the "_jacobian_corrected" twins of the generic histograms: the SAME variables, node and
// selection as the un-suffixed generic set, but weighted by generic_jacobian_weight_col
// (= generic_weight_col / dR, the dR Jacobian). The two weight columns MUST differ; a subclass
// that sets generic_weight_col without setting generic_jacobian_weight_col gets no jacobian
// histograms at all, which is the honest outcome -- the alternative (falling back to
// generic_weight_col) is precisely the silent bug this replaced.
void RDFBasedHistFillingData::BookJacobianCorrectedGeneric(
        const std::string& category,
        ROOT::RDF::RNode df,
        const std::vector<std::string>& e1D,
        const std::vector<std::array<std::string,2>>& e2D,
        const std::vector<std::array<std::string,3>>& e3D){

    if (generic_jacobian_weight_col.empty()) {
        std::cerr << "Warning: BookJacobianCorrectedGeneric: generic_jacobian_weight_col is not "
                  << "set while generic_weight_col = '" << generic_weight_col
                  << "'; SKIPPING the '_jacobian_corrected' histograms for '" << category
                  << "' (they would otherwise be identical clones of the un-suffixed ones)."
                  << std::endl;
        return;
    }
    if (generic_jacobian_weight_col == generic_weight_col) {
        throw std::runtime_error(
            "BookJacobianCorrectedGeneric: generic_jacobian_weight_col == generic_weight_col ('"
            + generic_weight_col + "'); the '_jacobian_corrected' histograms would be identical "
            "clones of the un-suffixed ones.");
    }

    std::pair<std::string,std::string> jk(category, "_jacobian_corrected");
    auto jit1D = df_filter_and_weight_to_var1D_list_map.find(jk);
    auto jit2D = df_filter_and_weight_to_var2D_list_map.find(jk);
    auto jit3D = df_filter_and_weight_to_var3D_list_map.find(jk);
    FillHistogramsSingleDataFrame(category + "_jacobian_corrected", df, generic_jacobian_weight_col,
        (jit1D != df_filter_and_weight_to_var1D_list_map.end() ? jit1D->second : e1D),
        (jit2D != df_filter_and_weight_to_var2D_list_map.end() ? jit2D->second : e2D),
        (jit3D != df_filter_and_weight_to_var3D_list_map.end() ? jit3D->second : e3D));
}

void RDFBasedHistFillingData::FillHistogramsGeneric(){
    static const std::vector<std::string> e1D;
    static const std::vector<std::array<std::string,2>> e2D;
    static const std::vector<std::array<std::string,3>> e3D;

    for (std::string category : categories_essential){
        std::string df_name = "df" + category;
        ROOT::RDF::RNode& df = map_at_checked(df_map, df_name, Form("FillHistogramsGeneric: df_map.at(%s)", df_name.c_str()));

        if (generic_weight_col.empty()) {
            FillHistogramsSingleDataFrame(category, df);
            FillHistogramsSingleDataFrame(category, "_jacobian_corrected", df);
        } else {
            auto it1D  = df_filter_to_var1D_list_map.find(category);
            auto it2D  = df_filter_to_var2D_list_map.find(category);
            auto it3D  = df_filter_to_var3D_list_map.find(category);
            FillHistogramsSingleDataFrame(category, df, generic_weight_col,
                (it1D != df_filter_to_var1D_list_map.end() ? it1D->second : e1D),
                (it2D != df_filter_to_var2D_list_map.end() ? it2D->second : e2D),
                (it3D != df_filter_to_var3D_list_map.end() ? it3D->second : e3D));

            // "_jacobian_corrected" MUST be filled with generic_jacobian_weight_col
            // (= generic_weight_col / dR), NOT with generic_weight_col. Until 2026-08-25 it was
            // handed generic_weight_col, so h_DR_op and h_DR_op_jacobian_corrected were
            // bit-identical (verified: integral 1.2727e7, bin5 = 264460 in both) -- the suffix
            // named a 1/dR Jacobian that no weight ever applied. Booking is SKIPPED, loudly,
            // rather than silently re-cloning, if the subclass forgot to define the column.
            BookJacobianCorrectedGeneric(category, df, e1D, e2D, e3D);
        }

        if (output_gapcut_hists){
            ROOT::RDF::RNode df_wgapcut = df.Filter(MuPairPassGapCut, {"m1.eta", "m1.pt", "m1.charge", "m2.eta", "m2.pt", "m2.charge"});
            df_map.emplace(df_name + "_wgapcut", df_wgapcut);

            if (generic_weight_col.empty()) {
                FillHistogramsSingleDataFrame(category + "_wgapcut", df_wgapcut);
                FillHistogramsSingleDataFrame(category + "_wgapcut", "_jacobian_corrected", df_wgapcut);
            } else {
                std::string cat_gc = category + "_wgapcut";
                auto it1D_gc  = df_filter_to_var1D_list_map.find(cat_gc);
                auto it2D_gc  = df_filter_to_var2D_list_map.find(cat_gc);
                auto it3D_gc  = df_filter_to_var3D_list_map.find(cat_gc);
                FillHistogramsSingleDataFrame(cat_gc, df_wgapcut, generic_weight_col,
                    (it1D_gc != df_filter_to_var1D_list_map.end() ? it1D_gc->second : e1D),
                    (it2D_gc != df_filter_to_var2D_list_map.end() ? it2D_gc->second : e2D),
                    (it3D_gc != df_filter_to_var3D_list_map.end() ? it3D_gc->second : e3D));

                BookJacobianCorrectedGeneric(cat_gc, df_wgapcut, e1D, e2D, e3D);
            }
        }
    }
}

//--------- TRIGGER SETTINGS FROM TRIGGER MODE VARIABLE ---------
void RDFBasedHistFillingData::TriggerModeSettings(){

    switch(trigger_mode){
    case 0:
        base_trig_suffix = "_min_bias";
        trigs = {"_MB", "_mu4"};
        trigs_pair = {{"_mu4","_MB"}};
        break;
    case 1:
        // mu4_mu4noL1 histograms still filled but not currently plotted (not maintained; subject to future change)
        trigs = {"_mu4", "_mu4_mu4noL1", "_2mu4", "_2mu4_AND_mu4_mu4noL1"};
        trigs_pair = {{"_mu4_mu4noL1","_mu4"},{"_2mu4","_mu4"},{"_2mu4_AND_mu4_mu4noL1","_mu4"}};
        break;
    case 2:
        base_trig_suffix = "_mu4_mu4noL1";
        break;
    case 3:
        base_trig_suffix = "_2mu4";
        break;
    default:
        std::cerr << "Trigger mode INVALID: must be 0 / 1 / 2 / 3!" << std::endl;
        throw std::exception();
    }

    // --- Derive trigger_effcy_calc, use_mu6_for_trg_eff ---
    const bool isRun3 = (run_year >= 22);
    trigger_effcy_calc = (trigger_mode == 0 || trigger_mode == 1)
        && !(IsPbPb() && isRun3 && mu4_nominal_pbpb_NO_trig_calc);
    use_mu6_for_trg_eff = trigger_effcy_calc && (trigger_mode == 1);
    doTrigEffcy = trigger_effcy_calc;

    if (trigger_mode == 1) {
        base_trig_suffix = "_single_mu4";
    }

    // base_trig_suffix: trigger type used for input ntuple paths
    // trig_suffix: output-only, adds markers when trig effcy is off
    trig_suffix = base_trig_suffix;
    if (!doTrigEffcy && (trigger_mode == 0 || trigger_mode == 1)) trig_suffix += "_no_trg_plots";

    if (!filter_out_photo_resn_for_trig_effcy) trig_suffix += "_no_photo_resn_cuts";

    std::cout << "TriggerModeSettings: trigger_mode=" << trigger_mode
              << ", mu4_nominal_pbpb_NO_trig_calc=" << mu4_nominal_pbpb_NO_trig_calc
              << ", trigger_effcy_calc=" << trigger_effcy_calc
              << ", use_mu6_for_trg_eff=" << use_mu6_for_trg_eff
              << ", base_trig_suffix='" << base_trig_suffix << "'"
              << ", trig_suffix='" << trig_suffix << "'" << std::endl;

}

// ---------- ----------
void RDFBasedHistFillingData::InitOutput(){
    std::string file_mode = (hist_filling_cycle == generic)? "recreate" : "update";
    m_outfile = new TFile(output_file.c_str(), file_mode.c_str());
}

// ---------- ----------
void RDFBasedHistFillingData::BuildHistBinningMapDataImpl(){
    BuildHistBinningMapDataCommon();
    BuildHistBinningMapDataExtraHook();
}

void RDFBasedHistFillingData::BuildHistBinningMapDataCommon(){

    // ------- pT binning for single-muon trigger efficieny -------

    std::vector<double> pT_bins_single_muon (pms.pT_bins_8); // make a copy of a suitable set of single-muon pT bins (adjustable) --> use the copy for histogram settings

    pT_bins_single_muon.insert(pT_bins_single_muon.end(), pms.pT_bins_60.begin(), pms.pT_bins_60.end());

    hist_binning_map["pT_bins_single_muon"] = pT_bins_single_muon;

    // ------- eta binning for single-muon trigger efficiency -------

    std::vector<double> eta_bins_trig_effcy = ParamsSet::makeEtaTrigEffcyBinning(1);
    hist_binning_map["eta_bins_trig_effcy"] = eta_bins_trig_effcy;
    
    // ------- phi binning for single-muon trigger efficiency -------

    // Build uniform phi edges so we can use the (xbins, ybins, zbins) TH3D ctor
    int nphi_bins_trig_effcy = 128; // phi 2nd muon
    
    std::vector<double> phi2nd_bins(nphi_bins_trig_effcy + 1);
    for (int i = 0; i <= nphi_bins_trig_effcy; ++i) {
        phi2nd_bins[i] = -pms.PI + (2.0 * pms.PI) * (static_cast<double>(i) / nphi_bins_trig_effcy);
    }

    hist_binning_map["phi2nd_bins"] = phi2nd_bins;

    // ------- eta binning for single-muon trigger efficiency (probe eta 1D, uniform) -------

    int neta2nd_bins = 48; // eta 2nd muon, uniform (unlike eta_bins_trig_effcy which is variable)

    std::vector<double> eta2nd_bins(neta2nd_bins + 1);
    for (int i = 0; i <= neta2nd_bins; ++i) {
        eta2nd_bins[i] = -2.4 + 4.8 * (static_cast<double>(i) / neta2nd_bins);
    }

    hist_binning_map["eta2nd_bins"] = eta2nd_bins;
}

// ---------- ----------
void RDFBasedHistFillingData::BuildFilterToVarListMapDataImpl(){
    // data-common filter to variable list maps
    BuildFilterToVarListMapDataCommon();
    // extras
    BuildFilterToVarListMapDataExtraHook();

    // trigger-efficiency specific filter to variable list map
    BuildTrgEffcyFilterToVarListMap();
}

void RDFBasedHistFillingData::BuildFilterToVarListMapDataCommon(){
    for (std::string sign : pair_signs){

        // The GENERIC 1D list -- these are the efficiency-corrected (w_reco_trig) distributions
        // the pp-data/MC comparison reads. Extended 2026-08-18 (user): it held only
        // {Dphi, DR, DR_zoomin}, which is why every other PNG in plots/mc_data_compr/ was an
        // orphan from the Run-2-era macro -- the data histogram behind it simply did not exist.
        // Every variable added here is ALREADY defined in var1D_pp.json with a fixed binning and
        // already exists under the SAME name on the Pythia side, so nothing is re-invented and
        // the two can be overlaid (hist_helper scales by "width", so unequal bin counts between
        // data and MC are densities and compare correctly).
        df_filter_to_var1D_list_map[sign + ""]         = {"Dphi", "Dphi_zoomin", "DR", "DR_zoomin",
                                                          "Deta_zoomin", "minv_zoomin"};
        df_filter_to_var1D_list_map[sign + "_wgapcut"] = {"Dphi", "Dphi_zoomin", "DR", "DR_zoomin",
                                                          "Deta_zoomin", "minv_zoomin"};

        df_filter_and_weight_to_var1D_list_map[{sign + ""           , "_jacobian_corrected"}] = {"DR", "DR_zoomin"};
        df_filter_and_weight_to_var1D_list_map[{sign + "_wgapcut"   , "_jacobian_corrected"}] = {"DR", "DR_zoomin"};

    }
}

void RDFBasedHistFillingData::BuildTrgEffcyFilterToVarListMap(){
    FlattenTrigEffcyFilters();
    BuildFlattenedTrgEffcyFilterToVarListMap();
}

void RDFBasedHistFillingData::BuildFlattenedTrgEffcyFilterToVarListMap(){
    BuildFlattenedTrgEffcyFilterToVarListMapDataCommon();
    BuildFlattenedTrgEffcyFilterToVarListMapExtra();
}

void RDFBasedHistFillingData::BuildFlattenedTrgEffcyFilterToVarListMapDataCommon(){
    for (auto filter : trg_effcy_filters_1D_pre_sum)    df_filter_to_var1D_list_map[filter] = single_muon_trig_effcy_var1Ds;
    for (auto filter : trg_effcy_filters_2D_3D_pre_sum) df_filter_to_var2D_list_map[filter] = single_muon_trig_effcy_var2Ds;
    for (auto filter : trg_effcy_filters_2D_3D_pre_sum) df_filter_to_var3D_list_map[filter] = single_muon_trig_effcy_var3Ds;
    // ----- ADD INVERSE WEIGHTING ONES!! WITH _mu4_mu4noL1_denom, _2mu4_denom (paired with additional filtering) -----

}

// Default no-op: all concrete derived classes override this.
// Needed explicitly by cling's JIT linker even though a compiled linker elides it
// for abstract classes whose virtual functions are all overridden.
void RDFBasedHistFillingData::FlattenTrigEffcyFiltersExtra() {}

void RDFBasedHistFillingData::FlattenTrigEffcyFilters()
{
    FlattenTrigEffcyFiltersDataCommon();
    FlattenTrigEffcyFiltersExtra();
}

void RDFBasedHistFillingData::FlattenTrigEffcyFiltersDataCommon()
{
    // flatten pre-sum levels
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_1D_pre_sum, trg_effcy_filters_1D_pre_sum);
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_2D_3D_pre_sum, trg_effcy_filters_2D_3D_pre_sum);

    // build post-sum levels
    HistFillUtils::write_post_sum_levels(levels_trg_effcy_filters_1D_pre_sum,
                          levels_trg_effcy_to_be_summed,
                          levels_trg_effcy_filters_1D_post_sum);

    HistFillUtils::write_post_sum_levels(levels_trg_effcy_filters_2D_3D_pre_sum,
                          levels_trg_effcy_to_be_summed,
                          levels_trg_effcy_filters_2D_3D_post_sum);

    // flatten post-sum levels
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_1D_post_sum, trg_effcy_filters_1D_post_sum);
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_2D_3D_post_sum, trg_effcy_filters_2D_3D_post_sum);

    // build to-be-summed levels
    for (int level_ind = 0;
         level_ind < static_cast<int>(levels_trg_effcy_filters_2D_3D_pre_sum.size());
         ++level_ind)
    {
        if (std::find(levels_trg_effcy_to_be_summed.begin(),
                      levels_trg_effcy_to_be_summed.end(),
                      level_ind) != levels_trg_effcy_to_be_summed.end())
        {
            levels_trg_effcy_filters_to_be_summed.push_back(
                levels_trg_effcy_filters_2D_3D_pre_sum.at(level_ind)
            );
        }
    }

    // flatten to-be-summed levels
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_to_be_summed, trg_effcy_filters_to_be_summed);
}

//--------- DATA HIST POST PROCESSING ---------
void RDFBasedHistFillingData::HistPostProcessDataImpl(){
    HistPostProcessDataCommon();
    HistPostProcessDataExtra();
}

void RDFBasedHistFillingData::HistPostProcessDataCommon(){
    if (!trigger_effcy_calc) return; // Pipeline 1 (nominal): no trigger efficiency post-processing

    if (hist_filling_cycle == generic) {
        // Pipeline 2: project & divide trigger efficiency histograms
        SumSingleMuonTrigEffHists();
        MakeAndWriteSingleMuonTrigEffPtGraphs();
        if (!isForSoumya) CalculateSingleMuonTrigEffcyRatios();
    } else if (hist_filling_cycle == inv_weight_by_single_mu_effcy) {
        // Pipeline 3: dR correction graphs from inverse-weighted histograms
        MakeAndWriteDRTrigEffGraphs();
    }
}

//--------- SUMMING 1,2,3D TRIGGER EFFICIENCY HISTOGRAMS ---------
void RDFBasedHistFillingData::SumSingleMuonTrigEffHists(){
    SumSingleMuonTrigEffHistsDataCommon();
    SumSingleMuonTrigEffHistsExtra();
}

void RDFBasedHistFillingData::SumSingleMuonTrigEffHistsDataCommon(){

    // 1D
    HistFillUtils::SumTrigEffHistsGeneric<TH1D, std::string>(
        single_muon_trig_effcy_var1Ds,
        trg_effcy_filters_1D_post_sum,
        trg_effcy_filters_to_be_summed,
        hist1D_map,
        [](const std::string& var) {
            return "h_" + var;
        }
    );

    // 2D
    HistFillUtils::SumTrigEffHistsGeneric<TH2D, std::array<std::string,2>>(
        single_muon_trig_effcy_var2Ds,
        trg_effcy_filters_2D_3D_post_sum,
        trg_effcy_filters_to_be_summed,
        hist2D_map,
        [](const std::array<std::string,2>& vars) {
            const std::string& varx = vars[0];
            const std::string& vary = vars[1];
            return "h_" + vary + "_vs_" + varx;
        }
    );

    // 3D
    HistFillUtils::SumTrigEffHistsGeneric<TH3D, std::array<std::string,3>>(
        single_muon_trig_effcy_var3Ds,
        trg_effcy_filters_2D_3D_post_sum,
        trg_effcy_filters_to_be_summed,
        hist3D_map,
        [](const std::array<std::string,3>& vars) {
            const std::string& varx = vars[0];
            const std::string& vary = vars[1];
            const std::string& varz = vars[2];
            return "h_" + varz + "_vs_" + vary + "_vs_" + varx;
        }
    );
}

//--------- MAKE & WRITE SINGLE-MUON TRIG EFFICIENCY GRAPHS AS FUNCTION OF PT ---------
void RDFBasedHistFillingData::MakeAndWriteSingleMuonTrigEffPtGraphsHelper(const std::vector<std::string>& categories){
	std::cout << "Calling MakeAndWriteSingleMuonTrigEffPtGraphs" << std::endl;

    if (categories.empty()){

        TH2D* h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr  = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr",    "MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr)");
        TH2D* h_pt2nd_vs_q_eta2nd_mu4_sepr          = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd_mu4_sepr",            "MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(h_pt2nd_vs_q_eta2nd_mu4_sepr)");
        TH2D* h_pt2nd_vs_q_eta2nd_2mu4_sepr         = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd_2mu4_sepr",           "MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(h_pt2nd_vs_q_eta2nd_2mu4_sepr)");
        TH2D* h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr         = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr",           "MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr)");

        if (!h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr || !h_pt2nd_vs_q_eta2nd_mu4_sepr || !h_pt2nd_vs_q_eta2nd_2mu4_sepr || !h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr){
            std::cout << "MakeAndWriteSingleMuonTrigEffPtGraphsHelper: Histogram pointers are nullptr! Return without making graphs!" << std::endl;
            return;
        }

        // ----- extract q-eta bins (might be category dependent) -----
        std::vector<double> eta_bins_trig_effcy = {};

        const TAxis* xaxis = h_pt2nd_vs_q_eta2nd_mu4_sepr->GetXaxis();
        int nbins = xaxis->GetNbins();
        const double* arr = xaxis->GetXbins()->GetArray();
        eta_bins_trig_effcy.assign(arr, arr + nbins + 1);

        for (auto range : q_eta_proj_ranges){
            int bin_first = bin_number(range.first, eta_bins_trig_effcy) + 1; // + 1 pushes into next bin (bin lower end agree with range edge if range edge founded)
            int bin_last = bin_number(range.second, eta_bins_trig_effcy); // bin higher end agree with range edge if range edge founded
            
            std::string proj_suffix = pairToSuffix(range);

            if (isForSoumya){
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_mu4_sepr,                    true, bin_first, bin_last, proj_suffix, &hist1D_map);
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr,            true, bin_first, bin_last, proj_suffix, &hist1D_map);
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_2mu4_sepr,                   true, bin_first, bin_last, proj_suffix, &hist1D_map);
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr,   true, bin_first, bin_last, proj_suffix, &hist1D_map);
            } else{

                HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr,           h_pt2nd_vs_q_eta2nd_mu4_sepr, true, bin_first, bin_last, proj_suffix, &graph_map);
                HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_2mu4_sepr,                  h_pt2nd_vs_q_eta2nd_mu4_sepr, true, bin_first, bin_last, proj_suffix, &graph_map);
                HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr,  h_pt2nd_vs_q_eta2nd_mu4_sepr, true, bin_first, bin_last, proj_suffix, &graph_map);                
            }
        }

        return;
    }

    for (std::string category : categories){
        TH2D* h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr  = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd" + category + "_mu4_mu4noL1_sepr",    Form("MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(%s)", ("h_pt2nd_vs_q_eta2nd" + category + "_mu4_mu4noL1_sepr").c_str()));
        TH2D* h_pt2nd_vs_q_eta2nd_mu4_sepr          = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd" + category + "_mu4_sepr",            Form("MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(%s)", ("h_pt2nd_vs_q_eta2nd" + category + "_mu4_sepr").c_str()));
        TH2D* h_pt2nd_vs_q_eta2nd_2mu4_sepr         = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd" + category + "_2mu4_sepr",           Form("MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(%s)", ("h_pt2nd_vs_q_eta2nd" + category + "_2mu4_sepr").c_str()));
        TH2D* h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr         = map_at_checked(hist2D_map, "h_pt2nd_vs_q_eta2nd" + category + "_2mu4_AND_mu4_mu4noL1_sepr",           Form("MakeAndWriteSingleMuonTrigEffPtGraphs: hist2D_map.at(%s)", ("h_pt2nd_vs_q_eta2nd" + category + "_2mu4_AND_mu4_mu4noL1_sepr").c_str()));

        if (!h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr || !h_pt2nd_vs_q_eta2nd_mu4_sepr || !h_pt2nd_vs_q_eta2nd_2mu4_sepr || !h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr) continue;

        // HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr,           h_pt2nd_vs_q_eta2nd_mu4_sepr, &graph_map);
        // HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_2mu4_sepr,                  h_pt2nd_vs_q_eta2nd_mu4_sepr, &graph_map);
        // HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr,  h_pt2nd_vs_q_eta2nd_mu4_sepr, &graph_map);

        // ----- extract q-eta bins (might be category dependent) -----
        std::vector<double> eta_bins_trig_effcy = {};

        const TAxis* xaxis = h_pt2nd_vs_q_eta2nd_mu4_sepr->GetXaxis();
        int nbins = xaxis->GetNbins();
        const double* arr = xaxis->GetXbins()->GetArray();
        eta_bins_trig_effcy.assign(arr, arr + nbins + 1);

        for (auto range : q_eta_proj_ranges){
            int bin_first = bin_number(range.first, eta_bins_trig_effcy) + 1; // + 1 pushes into next bin (bin lower end agree with range edge if range edge founded)
            int bin_last = bin_number(range.second, eta_bins_trig_effcy); // bin higher end agree with range edge if range edge founded
            std::string proj_suffix = pairToSuffix(range);

            if (isForSoumya){
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_mu4_sepr,                    true, bin_first, bin_last, proj_suffix, &hist1D_map);
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr,            true, bin_first, bin_last, proj_suffix, &hist1D_map);
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_2mu4_sepr,                   true, bin_first, bin_last, proj_suffix, &hist1D_map);
                HistFillUtils::proj_and_write(h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr,   true, bin_first, bin_last, proj_suffix, &hist1D_map);
            } else{
                HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_mu4_mu4noL1_sepr,           h_pt2nd_vs_q_eta2nd_mu4_sepr, true, bin_first, bin_last, proj_suffix, &graph_map);
                HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_2mu4_sepr,                  h_pt2nd_vs_q_eta2nd_mu4_sepr, true, bin_first, bin_last, proj_suffix, &graph_map);
                HistFillUtils::proj_divide_and_write(h_pt2nd_vs_q_eta2nd_2mu4_AND_mu4_mu4noL1_sepr,  h_pt2nd_vs_q_eta2nd_mu4_sepr, true, bin_first, bin_last, proj_suffix, &graph_map);
            }
        }
    }
}

void RDFBasedHistFillingData::CalculateSingleMuonTrigEffcyRatiosHelper(
    const std::vector<std::string>& categories)
{
    auto makeTrigEffRatios = [this, &categories](const std::string& base,
                                                 auto& hist_map)
    {
        using MapT = std::decay_t<decltype(hist_map)>;           // remove & and cv
        using PtrT = typename MapT::mapped_type;                 // TH2D* or TH3D*
        using TH   = std::remove_pointer_t<PtrT>;                // TH2D or TH3D

        for (const auto& trg_pair : trigs_pair) {
            for (const auto& category : categories) {
                std::string hname_num = base + category + trg_pair.first  + "_sepr";
                std::string hname_dom = base + category + trg_pair.second + "_sepr";

                TH* h_num = map_at_checked(hist_map, hname_num,
                    Form("CalculateSingleMuonTrigEffcyRatios: hist_map.at(%s)",
                         hname_num.c_str()));

                TH* h_dom = map_at_checked(hist_map, hname_dom,
                    Form("CalculateSingleMuonTrigEffcyRatios: hist_map.at(%s)",
                         hname_dom.c_str()));

                TH* h_divided = static_cast<TH*>(
                    h_num->Clone(Form("%s_divided", hname_num.c_str()))
                );
                h_divided->Divide(h_dom);

                hist_map[h_divided->GetName()] = h_divided;
            }
        }
    };

    std::string h2d_base = "h_pt2nd_vs_q_eta2nd";
    std::string h3d_base = "h_pt2nd_vs_q_eta2nd_vs_phi2nd";

    makeTrigEffRatios(h2d_base, hist2D_map);  // MapT::mapped_type = TH2D*
    makeTrigEffRatios(h3d_base, hist3D_map);  // MapT::mapped_type = TH3D*
}


std::string RDFBasedHistFillingData::FindBinReturnStr(float number, const std::vector<std::pair<float, float>>& ranges) {
    for (const auto& range : ranges) {
        if (number >= range.first && number < range.second) {
            return pairToSuffix(range);
        }
    }
    return "";
}

std::string RDFBasedHistFillingData::FindCtrSuffix(int centrality) {
    if (centrality < 0) return "";
    static const std::vector<std::pair<int, int>> ctr_edges = {
        {0, 5}, {5, 10}, {10, 20}, {20, 30}, {30, 50}, {50, 80}
    };
    for (const auto& [lo, hi] : ctr_edges) {
        if (centrality >= lo && centrality < hi)
            return "_ctr" + std::to_string(lo) + "_" + std::to_string(hi);
    }
    return "";
}

float RDFBasedHistFillingData::EvaluateSingleMuonEffcyPtFitted(const std::string& ctr_suffix, bool charge_positive, float pt, float q_eta) {
    static const CommonEffcyConfig cfg{};
    std::string musign = charge_positive ? "_sign1" : "_sign2";
    // ROUND 8: read the binning the graphs were actually PRODUCED with. This used to hardcode
    // the FINE list while the producer honoured useCoarseQEtaBin -- so switching the producer to
    // coarse silently left every lookup missing. `q_eta_proj_ranges` is set by SetQEtaProjRanges
    // from the same flag, which makes producer and reader impossible to desynchronise.
    std::string q_eta_suffix = FindBinReturnStr(q_eta, s_q_eta_proj_ranges);

    if (!q_eta_suffix.empty()) {
        std::string key = "f_pt2nd_vs_q_eta2nd" + ctr_suffix + musign + "_2mu4_sepr_py_" + q_eta_suffix + "_divided";
        auto it = s_effcy_pT_fit_map.find(key);
        if (it != s_effcy_pT_fit_map.end()) {
            // The turn-on fits are now TFormula-based TF1s (analytic formula
            // persisted on Write), so evaluate the CONTINUOUS function at the EXACT
            // pt — never a nearest sampled point. Above the fit range the formula extrapolates
            // the plateau (the log term can push it above 1, hence the min(.,1) cap), except
            // for the pp24 0.1 q*eta fits, which are clamped to the fit range (see the flag).
            double x_eval = s_mu4_clamp_to_fit_range ? std::min<double>(pt, it->second->GetXmax()) : pt;
            if (!s_mu4_eval_min.empty()) x_eval = std::max(x_eval, s_mu4_eval_min.at(key));
            double val = it->second->Eval(x_eval);
            // pp24: the fit everywhere (doc D45: Mu4FineQEta::InterpUnits is empty; D36-era hook kept dormant).
            if (s_mu4_low_pt_interp) {
                const auto r = s_mu4_interp_range.at(key);
                if (r != Mu4FineQEta::InterpRange::kNone) val = Mu4Stitch::Apply(s_effcy_pT_graph_map.at(key), r, pt, val);
            }
            if (val > 1.0) val = 1.0;   // cap: efficiency ≤ 1
            if (val < 0.01) val = 0.01; // defensive floor (below-threshold extrapolation)
            return static_cast<float>(val);
        }
    }

    // LEGACY fine-binning path ONLY: the fine q*eta list has holes (the gap regions), so a muon
    // landing in one has no fitted turn-on and falls back to the unfitted 2D ratio.
    // This fallback is the origin of a REAL BUG (pp_trig_eff_highpt_jump.md): when the 2D bin is
    // also empty -- which happens at high pT -- the function returned -1, the caller turned that
    // into w_trig = 0, and the pair was SILENTLY DROPPED from every trigger-corrected histogram,
    // pulling corrected/uncorrected below 1 (to 0.37 in pp24, to exactly 0 in PbPb).
    // With the NOMINAL coarse binning the list is contiguous and the fiducial gap cut removes
    // q*eta > 2.2, so this branch is unreachable and no pair can be dropped.
    if (!s_use_coarse_q_eta) {
        std::string h2d_key = "h_pt2nd_vs_q_eta2nd" + ctr_suffix + musign + "_2mu4_sepr_divided";
        auto it2d = s_effcy_2D_hist_map.find(h2d_key);
        if (it2d != s_effcy_2D_hist_map.end()) {
            int bin = it2d->second->FindBin(q_eta, pt);
            double val = it2d->second->GetBinContent(bin);
            if (val > 0.01 && val <= 1.0) return static_cast<float>(val);
        }
        return -1.0f;   // legacy sentinel -> w_trig = 0 -> pair dropped (the known bug)
    }

    // Coarse (nominal) binning: no holes, so getting here means the fits and the selection
    // disagree -- a configuration error. Fail LOUDLY instead of returning a sentinel that
    // silently deletes data from a physics result.
    throw std::runtime_error(
        Form("EvaluateSingleMuonEffcyPtFitted: no fitted turn-on for q_eta=%.3f pt=%.2f "
             "(ctr='%s', %s) on the CONTIGUOUS coarse q*eta binning. The turn-on fits and the "
             "selection disagree -- were the fits made with the legacy fine binning?",
             q_eta, pt, ctr_suffix.c_str(), musign.c_str()));
}

float RDFBasedHistFillingData::EvaluateSingleMuonEffcy(const std::string& ctr_suffix, bool charge_positive, float pt, float q_eta) {
    return EvaluateSingleMuonEffcyPtFitted(ctr_suffix, charge_positive, pt, q_eta);
}

// =============================================================================
// Run 2 single-muon reconstruction-efficiency PLACEHOLDER (eps1*eps2 proxy)
//
// PLACEHOLDER: this is a temporary stand-in for the proper Run 3 pair
// reconstruction efficiency eps_reco(pair pT, pair eta, dR), which does NOT
// factorize into single-muon products for our nearby signal muons. Replace once
// Pythia fullsim (pp) + HIJING overlay (PbPb) samples land (task_05, roadmap Q4).
// See docs/tracking/reco_eff_placeholder_run2.md.
// =============================================================================
void RDFBasedHistFillingData::OpenRecoEffPlaceholderFile(bool use_tight) {
    s_reco_eff_use_tight = use_tight;  // WP for the key lookup (nominal tight); must match the crossx WP
    std::cout << "OpenRecoEffPlaceholderFile: reco-eff WP = "
              << (s_reco_eff_use_tight ? "TIGHT" : "MEDIUM") << std::endl;
    if (!s_reco_eff_ph_map.empty() || !s_reco_eff_ph_tf1_map.empty()) {
        std::cout << "OpenRecoEffPlaceholderFile: reco-eff placeholder already loaded ("
                  << s_reco_eff_ph_tf1_map.size() << " PbPb TF1s, "
                  << s_reco_eff_ph_map.size() << " pp graphs)" << std::endl;
        return;
    }
    const std::string ph_path =
        "/gpfs/mnt/atlasgpfs01/usatlas/workarea/yuhanguo/dimuon_codes/Analysis/"
        "EfficiencyCorrs/EffFiles/run2_reco_eff_placeholder.root";
    s_reco_eff_ph_file = TFile::Open(ph_path.c_str(), "READ");
    if (!s_reco_eff_ph_file || s_reco_eff_ph_file->IsZombie()) {
        std::cerr << "OpenRecoEffPlaceholderFile: FAILED to open " << ph_path
                  << " -- reco-eff placeholder will be a no-op (w_reco=1)" << std::endl;
        return;
    }
    // PbPb: colleague's Run 2 Medium fits (TF1, evaluated at the exact muon pT).
    // pp: digitized barrel/endcap points (TGraph). Load both by class.
    TIter next(s_reco_eff_ph_file->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next())) {
        const std::string cls = key->GetClassName();
        if (cls == "TF1") {
            TF1* f = (TF1*)key->ReadObj();
            s_reco_eff_ph_tf1_map[f->GetName()] = f;
        } else if (cls == "TGraph") {
            TGraph* g = (TGraph*)key->ReadObj();
            s_reco_eff_ph_map[g->GetName()] = g;
        }
    }
    std::cout << "OpenRecoEffPlaceholderFile: loaded " << s_reco_eff_ph_tf1_map.size()
              << " PbPb reco-eff PLACEHOLDER fits + " << s_reco_eff_ph_map.size()
              << " pp graphs from " << ph_path << std::endl;
}

float RDFBasedHistFillingData::EvaluateSingleMuonRecoEffPlaceholder(int centrality, float pt, float q_eta) {
    if (s_reco_eff_ph_map.empty() && s_reco_eff_ph_tf1_map.empty())
        return -1.0f;  // file missing -> caller treats as no-op

    // q*eta slice uses the Run 2 "coarse, gap-included" binning (must match the
    // builder). Clamp pT to [4,19]: above ~8 GeV the fits plateau; the mu4 trigger
    // means signal muons are >~4 GeV, so we do not extrapolate the turn-on below 4.
    static const CommonEffcyConfig cfg{};
    double x = pt;
    if (x < 4.0)  x = 4.0;
    if (x > 19.0) x = 19.0;

    // WP-matched key prefix (nominal tight). The placeholder file carries BOTH key sets;
    // pick the one matching the crossx WP (a Tight spectrum must use the Tight reco-eff).
    const std::string wp = s_reco_eff_use_tight ? "tight" : "medium";

    double val;
    if (centrality < 0) {
        // pp: barrel (|q*eta|<1.05) vs endcap, no centrality (HF R_AA Fig.31).
        // Digitized points -> TGraph linear interpolation.
        const std::string key = (std::fabs(q_eta) < 1.05f) ? ("gr_reco_eff_" + wp + "_pp_barrel")
                                                            : ("gr_reco_eff_" + wp + "_pp_endcap");
        auto it = s_reco_eff_ph_map.find(key);
        if (it == s_reco_eff_ph_map.end()) return -1.0f;
        val = it->second->Eval(x);
    } else {
        // PbPb: map event centrality onto the F.2 7 intervals, then q*eta slice,
        // and evaluate the colleague's Run 2 Medium logistic fit AT the exact pT.
        int lo = 60, hi = 80;  // most-peripheral default (>=60%, incl. >=80 clamp)
        if      (centrality <  10) { lo =  0; hi = 10; }
        else if (centrality <  20) { lo = 10; hi = 20; }
        else if (centrality <  30) { lo = 20; hi = 30; }
        else if (centrality <  40) { lo = 30; hi = 40; }
        else if (centrality <  50) { lo = 40; hi = 50; }
        else if (centrality <  60) { lo = 50; hi = 60; }
        const std::string qeta_suf = FindBinReturnStr(q_eta, cfg.q_eta_proj_ranges_coarse_incl_gap_run2);
        if (qeta_suf.empty()) return -1.0f;
        const std::string key = "tf1_reco_eff_" + wp + "_pbpb_ctr" + std::to_string(lo) + "_" + std::to_string(hi)
                              + "_q_eta_" + qeta_suf;
        auto it = s_reco_eff_ph_tf1_map.find(key);
        if (it == s_reco_eff_ph_tf1_map.end()) return -1.0f;
        val = it->second->Eval(x);  // exact fit value, no resampling
    }

    if (val < 0.01) val = 0.01;  // clamp efficiency to (0,1]
    if (val > 1.0)  val = 1.0;
    return static_cast<float>(val);
}

void RDFBasedHistFillingData::MakeAndWriteDRTrigEffGraphsHelper(const std::vector<std::string>& categories) {
    std::vector<std::string> invw_var1Ds = {
        "DR", "DR_zoomin", "DR_0_2", "Deta", "Deta_zoomin",
        "Dphi", "Dphi_zoomin", "pair_pt_log", "minv_zoomin"
    };

    struct PtSlice { double lo, hi; std::string label; };
    std::vector<PtSlice> pt_slices = {
        {8.0, 12.0, "_pt8_12"}, {12.0, 20.0, "_pt12_20"},
        {20.0, 40.0, "_pt20_40"}, {40.0, 120.0, "_pt40_120"}
    };

    auto divideAndProject = [&](const std::string& suffix, const std::string& pair_sign, const std::string& cat) {
        for (const auto& var : invw_var1Ds) {
            std::string hn = "h_" + var + pair_sign + suffix + "_invw_num" + cat;
            std::string hd = "h_" + var + pair_sign + suffix + "_denom" + cat;
            TH1D* h_num = map_at_checked(hist1D_map, hn, Form("MakeAndWriteDRTrigEffGraphsHelper: %s", hn.c_str()));
            TH1D* h_den = map_at_checked(hist1D_map, hd, Form("MakeAndWriteDRTrigEffGraphsHelper: %s", hd.c_str()));
            if (h_num && h_den) HistFillUtils::ratio_divide_and_write(h_num, h_den, &graph_map);
        }
        for (const std::string& dr_var : {"DR_zoomin", "DR"}) {
            std::string h2n = "h_pair_pt_log_vs_" + dr_var + pair_sign + suffix + "_invw_num" + cat;
            std::string h2d = "h_pair_pt_log_vs_" + dr_var + pair_sign + suffix + "_denom" + cat;
            auto it_n = hist2D_map.find(h2n);
            auto it_d = hist2D_map.find(h2d);
            if (it_n == hist2D_map.end() || it_d == hist2D_map.end()) continue;
            for (const auto& sl : pt_slices) {
                int ylo = it_n->second->GetYaxis()->FindBin(sl.lo + 0.001);
                int yhi = it_n->second->GetYaxis()->FindBin(sl.hi - 0.001);
                std::string pn = "h_" + dr_var + pair_sign + suffix + "_invw_num" + cat + sl.label;
                std::string pd = "h_" + dr_var + pair_sign + suffix + "_denom" + cat + sl.label;
                TH1D* hp_n = it_n->second->ProjectionX(pn.c_str(), ylo, yhi);
                TH1D* hp_d = it_d->second->ProjectionX(pd.c_str(), ylo, yhi);
                hist1D_map[pn] = hp_n;
                hist1D_map[pd] = hp_d;
                HistFillUtils::ratio_divide_and_write(hp_n, hp_d, &graph_map);
            }
        }
    };

    std::vector<std::string> cats = categories.empty() ? std::vector<std::string>{""} : categories;

    for (const std::string& cat : cats) {
        for (const std::string& pair_sign : {"_ss", "_op"}) {
            if (IsPbPb()) {
                // Cross-term only (single-muon and pair-level removed — see D9)
                divideAndProject("_cross_mu4", pair_sign, cat);
            } else {
                // PP: 2mu4 (§3c)
                divideAndProject("_2mu4", pair_sign, cat);
            }
        }
    }
}

void RDFBasedHistFillingData::WriteOutputExtra(){
    HistFillUtils::write_hist_map_vector(graph_map, graphs_to_not_write);
}

void RDFBasedHistFillingData::CleanupExtra(){
    for (auto g : graph_map) delete g.second;
}