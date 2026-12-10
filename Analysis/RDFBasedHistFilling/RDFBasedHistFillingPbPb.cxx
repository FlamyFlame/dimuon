#include <TSystem.h>
#include <TKey.h>
#include <algorithm>
#include "RDFBasedHistFillingData.cxx"
#include "../Utilities/PbPbSampledLumi.h"
#include "../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../Utilities/PbPbRecoEffScaledPlaceholderEvaluator.h"
#include "../Utilities/PbPbPairTrigEffCrossxEvaluator.h"
#include "../Utilities/PairRecoEffRecoBinnedEvaluator.h"
#include "../Utilities/Mu4FineQEta.h"
#include "../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"

// =================================================================================================
// REAL Run-3 Pb+Pb efficiencies (2026-12-03, docs/tracking/raa_real_pbpb_efficiencies_202612.md §2; PRELIMINARY; replaces the
// no-correlation trigger eps1+eps2-eps1 eps2 and the pp-anchored reco placeholder in EVERY weight chain of this file):
//   trigger: eps^pair = eps_dR^(4)(eps1+eps2) - eps1 eps2 eps_dR^(3) (PbPbPairTrigEffCrossxEvaluator, overlay FULL dR fits),
//            eps_i = the year's DATA mu4 iso fit, method kPbPbMu4IsoMethod (OpenEffcyPtFitFile);
//   reco:    eps^{reco,SF_2024}_k(reco pT, eta^pair, m) of the overlay FULL, per N_trk^{HI Tight} class k of the pair's event
//            (PbPbRecoEffNtrkBins.h; full-range N_trk weight tag; norw) -- crossx_raa_propagation_20261210.md §2 (USER 2026-12-10).
//            Trigger, acceptance, T_AA, N_evt stay in CENTRALITY classes.
// ONE definition each (PbPbPairTrigEff / PbPbRecoEffPair). Heap-held: RDF Defines are lazy.
// =================================================================================================
static PbPbPairTrigEffCrossxEvaluator* s_pbpb_pair_trig = nullptr;
static std::vector<PairRecoEffRecoBinnedEvaluator*> s_pbpb_reco_sf;   // [N_trk^{HI Tight} class, PbPbRecoEffNtrk]
static std::atomic<long long> s_pbpb_reco_ntrk_bad{0};                // pairs with ntrk_HItight < 0 (no reco weight; must stay 0)
// Pb+Pb DATA mu4 fit method read by the crossx (crossx_raa_propagation_20261210.md, USER 2026-12-10: full-pT joint monotonic fit,
// pbpb_mu4_fullpt_monotonic_fit.md; was split_sb_d03 of pbpb_mu4_ctr_isotonic_fit.md until 2026-12-10). Same file family/layout.
static const std::string kPbPbMu4IsoMethod = "fp_D_l8_w2_d03";
static std::vector<int> s_pbpb_ctr_edges;                             // ParamsSet::ctrbins
static std::string s_pbpb_mu4_fit_path;                               // the loaded mu4 fit file (stamped)
static bool s_pbpb_real_effs = true;
// The iso mu4 fits are the CROSSX's single-muon efficiency only (review it.1 #2): FillHistogramsCrossx sets this before loading;
// the trigger_effcy_calc pipeline (FillTrigEffcyHistsInvWeighted...) keeps its legacy coarse fits. One kind per process (checked).
static bool s_pbpb_mu4_iso_wanted = false;
static int  s_pbpb_mu4_loaded_kind = -1;   // -1 none, 0 legacy, 1 iso   // false = the legacy placeholder chain (kept for comparison only)

static int PbPbCtrClass(int ctr)
{
    for (size_t k = 0; k + 1 < s_pbpb_ctr_edges.size(); ++k)
        if (ctr >= s_pbpb_ctr_edges[k] && ctr < s_pbpb_ctr_edges[k + 1]) return (int)k;
    return -1;
}

static void OpenPbPbRealEfficiencies(bool use_tight)
{
    if (s_pbpb_pair_trig) return;
    s_pbpb_ctr_edges.assign(ParamsSet::ctrbins.begin(), ParamsSet::ctrbins.end());
    s_pbpb_pair_trig = new PbPbPairTrigEffCrossxEvaluator();
    s_pbpb_pair_trig->Load(use_tight);
    // the overlay classes the dR fits / reco products are binned in must be the data crossx classes
    if ((int)s_pbpb_ctr_edges.size() - 1 != s_pbpb_pair_trig->n_classes)
        throw std::runtime_error("OpenPbPbRealEfficiencies: overlay centrality classes != ParamsSet::ctrbins");
    for (int k = 0; k + 1 < (int)s_pbpb_ctr_edges.size(); ++k) {   // trigger classes = data crossx classes
        const DrCorrCtrBin cb = GetDrCorrCtrBin(k, PbPbPairTrigEffCrossxEvaluator::kOverlayYear);
        if (cb.lo != s_pbpb_ctr_edges[k] || cb.hi != s_pbpb_ctr_edges[k + 1])
            throw std::runtime_error("OpenPbPbRealEfficiencies: overlay class " + std::to_string(k) + " != data crossx class");
    }
    // reco: one SF_2024 product per N_trk^{HI Tight} class (pbpb_reco_eff_ntrk_binning.md §4); class + weights tag checked by stamp
    const std::string reco_dir = FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::hijing, /*is_test_sample=*/false));
    for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) {
        const std::string path = reco_dir + "pair_reco_eff_reco_binned_sf_hijing_overlay_pbpb24_full" + PbPbRecoEffNtrk::Tag(k) + ".root";
        auto* ev = new PairRecoEffRecoBinnedEvaluator();
        ev->Load(path, use_tight, /*use_sf=*/true, /*want_rw=*/"");
        std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("OpenPbPbRealEfficiencies: cannot open " + path);
        // exact stamps: the N_trk class (title starts with Provenance(k)) and the full-range weights tag
        auto* tc = dynamic_cast<TNamed*>(f->Get("ntrk_class"));
        auto* tw = dynamic_cast<TNamed*>(f->Get("overlay_event_geometry_weight"));
        if (!tc || std::string(tc->GetTitle()).rfind(PbPbRecoEffNtrk::Provenance(k), 0) != 0
            || !tw || std::string(tw->GetTitle()) != PbPbRecoEffNtrk::kWeightsTag)
            throw std::runtime_error("OpenPbPbRealEfficiencies: " + path + " is not stamped '" + PbPbRecoEffNtrk::Provenance(k)
                                     + "' + weights '" + PbPbRecoEffNtrk::kWeightsTag + "'");
        s_pbpb_reco_sf.push_back(ev);
    }
}

// eps^pair (trigger) for one data pair; -1 if a single-muon efficiency is missing (-> w_trig = 0, as before; cannot happen
// inside the fiducial region: EvaluateSingleMuonEffcyPtFitted throws instead).
static double PbPbPairTrigEff(float dr, float pair_pt, float pair_eta, float e1, float e2, int ctr, int q1, int q2)
{
    if (!(e1 > 0 && e2 > 0)) return -1.0;
    if (!s_pbpb_real_effs) return (double)(e1 + e2 - e1 * e2);
    const int c = PbPbCtrClass(ctr);
    if (c < 0) return -1.0;   // outside 0-80 %: excluded upstream by the centrality acceptance
    return s_pbpb_pair_trig->Eval(dr, pair_pt, pair_eta, e1, e2, c, q1 * q2 > 0);
}

// =================================================================================================
// Pb+Pb pair reco-efficiency PLACEHOLDER, anchored to pp24 (2026-10-13,
// docs/tracking/crossx_raa_reco_binned_propagation_20261013.md §2, D4):
//   eps_PbPb = C_Run2(pair-pT bin, centrality interval) * eps^{reco,SF}_j(reco pT, eta^pair, m)
// C_Run2 = E_Run2(p,c)/E_Run2(p,60-80%), E_Run2 = the Run-2 single-muon MC placeholder product (colleague's
// fits) averaged over eta^pair on the pp24 fullsim truth signal pairs -> Run 2 supplies ONLY the centrality
// dependence; level, pT, eta^pair (gap acceptance), m and the data/MC SFs are the pp24 correction's. REPLACES
// the per-pair eps_Run2(1)*eps_Run2(2) (no gap acceptance, wrong eta^pair dependence, no SFs, Run-2 level).
// ONE definition (PbPbRecoEffPair) for every pull. Heap-held: RDF Defines are lazy.
// =================================================================================================
static PbPbRecoEffScaledPlaceholderEvaluator* s_pbpb_reco_eff = nullptr;
static int s_pbpb_reco_eff_wp = -1;

static void OpenPbPbRecoEffScaledPlaceholder(bool use_tight)
{
    if (s_pbpb_reco_eff_wp >= 0 && s_pbpb_reco_eff_wp != (use_tight ? 1 : 0))
        throw std::runtime_error("OpenPbPbRecoEffScaledPlaceholder: already loaded for the OTHER working point. "
                                 "Run one WP per process.");
    if (!s_pbpb_reco_eff) {
        s_pbpb_reco_eff = new PbPbRecoEffScaledPlaceholderEvaluator();
        s_pbpb_reco_eff->Load(FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/false))
                              + "pbpb_reco_eff_scaled_placeholder.root", use_tight);
    }
    s_pbpb_reco_eff_wp = use_tight ? 1 : 0;
}

// THE per-pair reco efficiency (floored at 0.05 inside the evaluator), used by every Define of
// effcy_reco_pair below (with w_reco = 1/effcy_reco_pair). ctr < 0 (failed centrality; excluded upstream
// by the centrality acceptance) -> -1 = no correction, as before.
// Real efficiencies: the product of the event's N_trk^{HI Tight} class (ctr only gates the 0-80 % acceptance, as before).
static double PbPbRecoEffPair(float pair_pt, float pair_eta, float minv, int ctr, int ntrk)
{
    if (ctr < 0) return -1.0;
    if (!s_pbpb_real_effs) return s_pbpb_reco_eff->Eval(pair_pt, pair_eta, minv, ctr);
    if (PbPbCtrClass(ctr) < 0) return -1.0;
    const int k = PbPbRecoEffNtrk::Find(ntrk);
    if (k < 0) { ++s_pbpb_reco_ntrk_bad; return -1.0; }   // counted; checked after the event loop
    return s_pbpb_reco_sf[k]->Eval(pair_pt, pair_eta, minv);
}

void RDFBasedHistFillingPbPb::SetIOPathsHook(){
	infile_var1D_json = "var1D_pbpb.json";

	std::string run_year_str = std::to_string(run_year);

	if (run_year == 23 || run_year == 24 || run_year == 25 || run_year == 26){
        std::string base = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20" + run_year_str + "/muon_pairs_pbpb_20" + run_year_str + base_trig_suffix;
        std::string in_path;
        if (low_mass_template_calc) { // low-mass template-fit pass
            // mixed_event_template -> scrambled muon_pairs (ScrambGen mixed-event combinatoric T_mix);
            // else -> _no_res_cut (data D_OS/D_SS with resonances present).
            const std::string tmpl_path = mixed_event_template
                ? (mixed_event_single_mu_only
                       ? base + "_single_mu_only_evts" + (isTight ? "_tight" : "") + "_scrambled.root"
                       : base + "_scrambled.root")
                : base + "_no_res_cut.root";
            if (gSystem->AccessPathName(tmpl_path.c_str())) {
                throw std::runtime_error(
                    "RDFBasedHistFillingPbPb: low-mass template-fit input not found: " + tmpl_path +
                    " (run_year=20" + run_year_str + "). " +
                    (mixed_event_template ? "mixed_event_template requires the *_scrambled.root (ScrambGen output)."
                                          : "the template-fit pass requires the _no_res_cut ntuples."));
            }
            in_path = tmpl_path;
        } else if (mu4_nominal_pbpb_NO_trig_calc) { // nominal / crossx -> V1 ONLY (no fallback; see PP hook)
            const std::string v1_path = base + input_mindR_suffix + ".root";
            if (gSystem->AccessPathName(v1_path.c_str())) {
                throw std::runtime_error(
                    "RDFBasedHistFillingPbPb: nominal/crossx V1 input not found: " + v1_path +
                    " (run_year=20" + run_year_str + "). Nominal requires the V1 _mindR_0_02 file;"
                    " the obsolete _res_cut_v2 / _no_res_cut fallback has been removed.");
            }
            in_path = v1_path;
        } else {
            std::vector<std::string> input_candidates = {
                base + input_mindR_suffix + "_res_cut_v2.root",
                base + input_mindR_suffix + ".root",
                base + "_no_res_cut.root",
                base + ".root"
            };
            for (const auto& cand : input_candidates) {
                if (!gSystem->AccessPathName(cand.c_str())) {
                    in_path = cand;
                    break;
                }
            }
            if (in_path.empty()) {
                throw std::runtime_error("RDFBasedHistFillingPbPb: input file not found for run_year=20" + run_year_str + " and base_trig_suffix=" + base_trig_suffix);
            }
        }
		input_files.push_back(in_path);
        output_file = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20" + run_year_str + "/histograms_real_pairs_pbpb_20" + run_year_str + out_file_suffix + ".root";
	} else if (run_year == 15 || run_year == 18){
        if (mixed_event_single_mu_only)
            throw std::runtime_error("RDFBasedHistFillingPbPb: mixed_event_single_mu_only is Run 3 only");
        std::string base = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_run2/muon_pairs_pbpb_20" + run_year_str + base_trig_suffix;
        std::string in_path;
        if (low_mass_template_calc) { // low-mass template-fit pass
            // mixed_event_template -> scrambled muon_pairs (ScrambGen mixed-event combinatoric T_mix);
            // else -> _no_res_cut (data D_OS/D_SS with resonances present).
            const std::string tmpl_path = mixed_event_template
                ? base + "_scrambled.root"
                : base + "_no_res_cut.root";
            if (gSystem->AccessPathName(tmpl_path.c_str())) {
                throw std::runtime_error(
                    "RDFBasedHistFillingPbPb: low-mass template-fit input not found: " + tmpl_path +
                    " (run_year=20" + run_year_str + "). " +
                    (mixed_event_template ? "mixed_event_template requires the *_scrambled.root (ScrambGen output)."
                                          : "the template-fit pass requires the _no_res_cut ntuples."));
            }
            in_path = tmpl_path;
        } else if (mu4_nominal_pbpb_NO_trig_calc) { // nominal / crossx -> V1 ONLY (no fallback; see PP hook)
            const std::string v1_path = base + input_mindR_suffix + ".root";
            if (gSystem->AccessPathName(v1_path.c_str())) {
                throw std::runtime_error(
                    "RDFBasedHistFillingPbPb: nominal/crossx V1 input not found: " + v1_path +
                    " (run_year=20" + run_year_str + "). Nominal requires the V1 _mindR_0_02 file;"
                    " the obsolete _res_cut_v2 / _no_res_cut fallback has been removed.");
            }
            in_path = v1_path;
        } else {
            std::vector<std::string> input_candidates = {
                base + input_mindR_suffix + "_res_cut_v2.root",
                base + input_mindR_suffix + ".root",
                base + "_no_res_cut.root",
                base + ".root"
            };
            for (const auto& cand : input_candidates) {
                if (!gSystem->AccessPathName(cand.c_str())) {
                    in_path = cand;
                    break;
                }
            }
            if (in_path.empty()) {
                throw std::runtime_error("RDFBasedHistFillingPbPb: input file not found for run_year=20" + run_year_str + " and base_trig_suffix=" + base_trig_suffix);
            }
        }
		input_files.push_back(in_path);
		output_file = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_run2/histograms_real_pairs_pbpb_20" + run_year_str + out_file_suffix + ".root";
	} else{
	    throw std::runtime_error("Run year must be 15/18 (Run 2) or 23/24/25/26 (Run 3 Pb+Pb)! Current input invalid: " + run_year_str);
	}
}

void RDFBasedHistFillingPbPb::InitializePbPbExtra(){

	PbPbBaseClass::InitializePbPb();

    levels_trg_effcy_filters_1D_pre_sum = {{"_ss", "_op"}, // add a level of ctr bins for Pb+Pb
                                        {"_mu1passmu4", "_mu2passmu4"},
                                        ctr_bins,
                                        musigns,
                                        trigs,
                                        trg_effcy_biases};

    levels_trg_effcy_filters_2D_3D_pre_sum = {{"_ss", "_op"}, // add a level of ctr bins for Pb+Pb
                                        {"_mu1passmu4", "_mu2passmu4"},
                                        ctr_bins,
                                        musigns,
                                        trigs,
                                        trg_effcy_biases};

	levels_trg_effcy_filters_1D_pre_sum_w_musign_ctr_summing 
									=  {{"_ss", "_op"}, // add a level of ctr bins for Pb+Pb
                                        {"_mu1passmu4", "_mu2passmu4"},
                                        trigs,
                                        trg_effcy_biases};

	levels_trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing
									=  {{"_ss", "_op"}, // add a level of ctr bins for Pb+Pb
                                        {"_mu1passmu4", "_mu2passmu4"},
                                        trigs,
                                        trg_effcy_biases};

	levels_trg_effcy_filters_1D_pre_sum_w_ctr_summing
									=  {{"_ss", "_op"}, // add a level of ctr bins for Pb+Pb
                                        {"_mu1passmu4", "_mu2passmu4"},
                                        musigns,
                                        trigs,
                                        trg_effcy_biases};

	levels_trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing
									=  {{"_ss", "_op"}, // add a level of ctr bins for Pb+Pb
                                        {"_mu1passmu4", "_mu2passmu4"},
                                        musigns,
                                        trigs,
                                        trg_effcy_biases};


    for (int ipt = 0; ipt < pT_bins_edges_for_trg_effcy_ctr_dep.size() - 1; ipt++){
        int pt_bin_low_edge = pT_bins_edges_for_trg_effcy_ctr_dep.at(ipt);
        int pt_bin_high_edge = pT_bins_edges_for_trg_effcy_ctr_dep.at(ipt + 1);
        pT_bins_for_trg_effcy_ctr_dep.push_back("_pt" + std::to_string(pt_bin_low_edge) + "_" + std::to_string(pt_bin_high_edge));
    }

    levels_trg_effcy_filters_ctr_dep_pre_sum = {{"_ss", "_op"}, // add a level of ctr bins for Pb+Pb
                                        {"_mu1passmu4", "_mu2passmu4"},
                                        pT_bins_for_trg_effcy_ctr_dep,
										q_eta_ranges_str,
                                        trigs,
                                        trg_effcy_biases};

	for (std::string ctr : ctr_bins){
    	for (std::string sign : {"_sign1", "_sign2"}){
    		ctr_musign_categories.push_back(ctr + sign);
	    }
	}

    for (std::string pair_sign : pair_signs){
		for (std::string ctr : ctr_bins){
    		categories_essential.push_back(pair_sign + ctr);
	    }
	}
}

// ---------- ----------
void RDFBasedHistFillingPbPb::BuildHistBinningMapPbPbExtra(){

	hist_binning_map["ctr_bins"] = ctr_bin_edges_double;

	for (int ictr = 0; ictr < ctr_bins.size(); ictr++){
		auto ctr = ctr_bins.at(ictr);
		int ctr_rebin_factor = ctr_rebin_scale_factors.at(ictr);

	    // ------- ctr-dep eta binning for single-muon trigger efficiency -------

	    std::vector<double> eta_bins_trig_effcy = ParamsSet::makeEtaTrigEffcyBinning(unrebinned_ctr_q_eta ? 1 : ctr_rebin_factor);
	    hist_binning_map["eta_bins_trig_effcy" + ctr] = eta_bins_trig_effcy;
	    
	    // ------- ctr-dep phi binning for single-muon trigger efficiency -------

	    // Build uniform phi edges so we can use the (xbins, ybins, zbins) TH3D ctor
	    int nphi_bins_trig_effcy = 128 / ctr_rebin_factor;
	    
	    std::vector<double> phi2nd_bins(nphi_bins_trig_effcy + 1);
	    for (int i = 0; i <= nphi_bins_trig_effcy; ++i) {
	        phi2nd_bins[i] = -pms.PI + (2.0 * pms.PI) * (static_cast<double>(i) / nphi_bins_trig_effcy);
	    }

	    hist_binning_map["phi2nd_bins" + ctr] = phi2nd_bins;

	    // ------- ctr-dep eta binning for single-muon trigger efficiency (probe eta 1D, uniform) -------

	    int neta2nd_bins = 48 / ctr_rebin_factor; // rebin factors {1,1,1,1,2,4} all divide 48

	    std::vector<double> eta2nd_bins(neta2nd_bins + 1);
	    for (int i = 0; i <= neta2nd_bins; ++i) {
	        eta2nd_bins[i] = -2.4 + 4.8 * (static_cast<double>(i) / neta2nd_bins);
	    }

	    hist_binning_map["eta2nd_bins" + ctr] = eta2nd_bins;
	}
}

// ---------- ----------
void RDFBasedHistFillingPbPb::BuildFlattenedTrgEffcyFilterToVarListMapExtra(){
    for (auto filter : trg_effcy_filters_1D_pre_sum_w_ctr_summing)    df_filter_to_var1D_list_map[filter] = single_muon_trig_effcy_var1Ds;
    for (auto filter : trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing) df_filter_to_var2D_list_map[filter] = single_muon_trig_effcy_var2Ds;
    for (auto filter : trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing) df_filter_to_var3D_list_map[filter] = single_muon_trig_effcy_var3Ds;

    for (auto filter : trg_effcy_filters_1D_pre_sum_w_musign_ctr_summing)    df_filter_to_var1D_list_map[filter] = single_muon_trig_effcy_var1Ds;
    for (auto filter : trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing) df_filter_to_var2D_list_map[filter] = single_muon_trig_effcy_var2Ds;
    for (auto filter : trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing) df_filter_to_var3D_list_map[filter] = single_muon_trig_effcy_var3Ds;

    for (auto filter : trg_effcy_filters_ctr_dep_1D_pre_sum) df_filter_to_var1D_list_map[filter] = std::vector<std::string>({"ctr"});
}

//--------- BUILD & FLATTERN PRE-SUM, POST-SUM, TO-BE-SUMMED LEVELS ---------
void RDFBasedHistFillingPbPb::FlattenTrigEffcyFiltersExtra()
{
    // build post-sum levels, ctr dep
    HistFillUtils::write_post_sum_levels(levels_trg_effcy_filters_ctr_dep_pre_sum,
                          levels_trg_effcy_to_be_summed,
                          levels_trg_effcy_filters_ctr_dep_post_sum);

    // flatten pre-sum & post-sum levels, ctr dep
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_ctr_dep_pre_sum,	trg_effcy_filters_ctr_dep_1D_pre_sum);
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_ctr_dep_post_sum, 	trg_effcy_filters_ctr_dep_1D_post_sum);

    // flatten pre-sum levels, with ctr (+ musign) summing
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_1D_pre_sum_w_musign_ctr_summing, trg_effcy_filters_1D_pre_sum_w_musign_ctr_summing);
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing, trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing);

    HistFillUtils::flatten_levels(levels_trg_effcy_filters_1D_pre_sum_w_ctr_summing, trg_effcy_filters_1D_pre_sum_w_ctr_summing);
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing, trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing);

    // build post-sum levels, with ctr (+ musign) summing
    HistFillUtils::write_post_sum_levels(levels_trg_effcy_filters_1D_pre_sum_w_musign_ctr_summing,
                          levels_trg_effcy_to_be_summed,
                          levels_trg_effcy_filters_1D_post_sum_w_musign_ctr_summing);

    HistFillUtils::write_post_sum_levels(levels_trg_effcy_filters_2D_3D_pre_sum_w_musign_ctr_summing,
                          levels_trg_effcy_to_be_summed,
                          levels_trg_effcy_filters_2D_3D_post_sum_w_musign_ctr_summing);

    HistFillUtils::write_post_sum_levels(levels_trg_effcy_filters_1D_pre_sum_w_ctr_summing,
                          levels_trg_effcy_to_be_summed,
                          levels_trg_effcy_filters_1D_post_sum_w_ctr_summing);

    HistFillUtils::write_post_sum_levels(levels_trg_effcy_filters_2D_3D_pre_sum_w_ctr_summing,
                          levels_trg_effcy_to_be_summed,
                          levels_trg_effcy_filters_2D_3D_post_sum_w_ctr_summing);

    // flatten post-sum levels, with ctr (+ musign) summing
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_1D_post_sum_w_musign_ctr_summing, trg_effcy_filters_1D_post_sum_w_musign_ctr_summing);
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_2D_3D_post_sum_w_musign_ctr_summing, trg_effcy_filters_2D_3D_post_sum_w_musign_ctr_summing);

    HistFillUtils::flatten_levels(levels_trg_effcy_filters_1D_post_sum_w_ctr_summing, trg_effcy_filters_1D_post_sum_w_ctr_summing);
    HistFillUtils::flatten_levels(levels_trg_effcy_filters_2D_3D_post_sum_w_ctr_summing, trg_effcy_filters_2D_3D_post_sum_w_ctr_summing);
}

// ---------- create essential RDFs ----------
void RDFBasedHistFillingPbPb::CreateBaseRDFsPbPbExtra(){	
	// create ctr-divided RDFs
	for (std::string pair_sign : {"_ss", "_op"}){
		std::string df_name = "df" + pair_sign;
		ROOT::RDF::RNode& node = map_at_checked(df_map, df_name, Form("CreateBaseRDFsPbPbExtra: df_map.at(%s)", df_name.c_str()));
	    
	    for (int ictr = 0; ictr < nCtrBins; ictr++){

	        int ctr_bin_low_edge = ctr_bin_edges.at(ictr);
	        int ctr_bin_high_edge = ctr_bin_edges.at(ictr + 1);

		std::string ctr = "_ctr" + std::to_string(ctr_bin_low_edge) + "_" + std::to_string(ctr_bin_high_edge);

        // Use string filter to avoid capturing-lambda JIT linkage issues in cling
        std::string ctr_filter;
        if (ctr_binning_version == "include_upc" && ctr_bin_high_edge == 100)
            ctr_filter = Form("avg_centrality >= %d || avg_centrality == -1", ctr_bin_low_edge);
        else
            ctr_filter = Form("avg_centrality >= %d && avg_centrality < %d", ctr_bin_low_edge, ctr_bin_high_edge);

		df_map.emplace (df_name + ctr, 
						node.Filter(ctr_filter)
					    );
	    }
	}
}

void RDFBasedHistFillingPbPb::FillHistogramsSingleMuonEffcy(){
	if (trigger_mode == 1){ // trigger efficiencies: mu4_mu4noL1 | mu4 & 2mu4 | mu4
		FillHistogramsDimuTrigGivenMu4();
		FillHistogramsDimuTrigGivenMu4CtrDep();
	} else if (trigger_mode == 0){
		FillHistogramsMu4GivenMB();
		FillHistogramsMu4GivenMBCtrDep();
	}
}

void RDFBasedHistFillingPbPb::FillHistogramsDimuTrigGivenMu4(){
	try{
	   	for (std::string pair_sign : {"_ss", "_op"}){
	       	std::string df_name = "df" + pair_sign; // e.g, df_ss_mu1passmu4
			ROOT::RDF::RNode& node = map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str()));

			// WP config var: nominal = TIGHT — measure the trigger turn-on on TIGHT tag+probe pairs
			// (matches the tight signal selection); Medium (systematic, isTight=false) uses all medium pairs.
			if (isTight) { df_map.at(df_name) = df_map.at(df_name).Filter("pair_pass_tight", "tight_tag_and_probe"); }

	       	for (auto mu4sel : {"_mu1passmu4", "_mu2passmu4"}){ // mu4 selection
	           	std::string df_name = "df" + pair_sign + mu4sel; // e.g, df_ss_mu1passmu4

				std::string ind1st = (std::string(mu4sel) == "_mu1passmu4")? "1" : "2";
	           	std::string ind2nd = (std::string(mu4sel) == "_mu1passmu4")? "2" : "1";
				
			df_map.emplace(df_name, node.Filter("m" + ind1st + ".passmu4"));
			df_map.at(df_name) = df_map.at(df_name).Define("pt1st",	"m" + ind1st + ".pt");
			df_map.at(df_name) = df_map.at(df_name).Define("pt2nd",	"m" + ind2nd + ".pt");
			df_map.at(df_name) = df_map.at(df_name).Define("charge2nd","m" + ind2nd + ".charge");
			df_map.at(df_name) = df_map.at(df_name).Define("eta2nd",	"m" + ind2nd + ".eta");
			df_map.at(df_name) = df_map.at(df_name).Define("phi2nd",	"m" + ind2nd + ".phi");
			df_map.at(df_name) = df_map.at(df_name).Define("q_eta2nd",	"charge2nd * eta2nd");
                // PROBE-side fiducial gap cut (round 8, user decision): the data single-muon
                // efficiency is measured on the SAME fiducial region the analysis applies it to.
                // PROBE ONLY -- the tag is deliberately left uncut: eps^nc is a per-muon
                // efficiency, so the tag's q*eta does not enter its definition, and cutting the
                // tag too would only cost statistics. Windows come from ParamsSet, never retyped.
                if (apply_fiducial_gap_cut)
                    df_map.at(df_name) = df_map.at(df_name)
                        .Filter(ParamsSet::FiducialGapCutExpr("q_eta2nd"), "probe fiducial gap cut");
			df_map.at(df_name) = df_map.at(df_name).Define("mu2nd_passmu4noL1", "m" + ind2nd + ".passmu4noL1");
           	df_map.at(df_name) = df_map.at(df_name).Define("mu2nd_good_acceptance",  "pt2nd >= 6 && ((eta2nd > 1.1 && eta2nd < 2.3) || (eta2nd > -2.3 && eta2nd < -1.2))");
				
				// ----------- no musign / ctr ----------- 

	            for (auto trg : {"_mu4", "_mu4_mu4noL1", "_2mu4", "_2mu4_AND_mu4_mu4noL1"}){
	            	std::string trg_filter = map_at_checked(trig_to_filter_str_map, trg, Form("trig_to_filter_str_map.at(%s)", trg));
	            	if (trg_filter.empty()) df_map.emplace(df_name + trg, map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())));
	            	else 					df_map.emplace(df_name + trg, map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())).Filter(trg_filter));
	               	
	               	std::string df_name_new = "df" + pair_sign + mu4sel + trg;
	               	df_map.emplace(df_name_new + "_sepr", map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name_new.c_str())).Filter("passSeparated"));
	                
	               	for (auto bias : trg_effcy_biases){ // additional selection / bias in data sample
	                   	std::string df_name_new = "df" + pair_sign + mu4sel + trg + bias;
	                   	std::string filter = df_name_new.substr(2);

	                   	FillHistogramsSingleDataFrame(filter, map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())), false); // do not write the sub-dataframe histograms in output file
	                }
	            }
				// ----------- with musign, no ctr ----------- 
				df_map.emplace(df_name + "_sign1", map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())).Filter("charge2nd > 0")); // e.g, df_ss_mu1passmu4_sign1
				df_map.emplace(df_name + "_sign2", map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())).Filter("charge2nd < 0"));

				for (auto mu_sign : {"_sign1", "_sign2"}){
	               	std::string df_name = "df" + pair_sign + mu4sel + mu_sign;

	               	for (auto trg : {"_mu4", "_mu4_mu4noL1", "_2mu4", "_2mu4_AND_mu4_mu4noL1"}){
		            	std::string trg_filter = map_at_checked(trig_to_filter_str_map, trg, Form("trig_to_filter_str_map.at(%s)", trg));
	            		if (trg_filter.empty()) df_map.emplace(df_name + trg, map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())));
		            	else 					df_map.emplace(df_name + trg, map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())).Filter(trg_filter));

	                   	std::string df_name_new = "df" + pair_sign + mu4sel + mu_sign + trg;
	                   	df_map.emplace(df_name_new + "_sepr", map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name_new.c_str())).Filter("passSeparated"));
	                    
	                   	for (auto bias : trg_effcy_biases){ // additional selection / bias in data sample
	                       	std::string df_name_new = "df" + pair_sign + mu4sel + mu_sign + trg + bias;
	                       	std::string filter = df_name_new.substr(2);

	                       	FillHistogramsSingleDataFrame(filter, map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name_new.c_str())), false); // do not write the sub-dataframe histograms in output file
	                    }
	                }
				}

				// ----------- with musign & ctr ----------- 
			   	for (int ictr = 0; ictr < nCtrBins; ictr++){

			       	int ctr_bin_low_edge = ctr_bin_edges.at(ictr);
			       	int ctr_bin_high_edge = ctr_bin_edges.at(ictr + 1);

					std::string ctr = "_ctr" + std::to_string(ctr_bin_low_edge) + "_" + std::to_string(ctr_bin_high_edge);

					df_map.emplace (df_name + ctr, 
									map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())).Filter(
			            					[ctr_bin_low_edge, ctr_bin_high_edge](int centrality) {return centrality >= ctr_bin_low_edge && centrality < ctr_bin_high_edge;},
			            					{"avg_centrality"})
								    );

					df_map.emplace(df_name + ctr + "_sign1", map_at_checked(df_map, df_name + ctr, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", (df_name + ctr).c_str())).Filter("charge2nd > 0")); // e.g, df_ss_mu1passmu4_sign1
					df_map.emplace(df_name + ctr + "_sign2", map_at_checked(df_map, df_name + ctr, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", (df_name + ctr).c_str())).Filter("charge2nd < 0"));

					for (auto mu_sign : {"_sign1", "_sign2"}){
	                   	std::string df_name = "df" + pair_sign + mu4sel + ctr + mu_sign;

	                   	for (auto trg : {"_mu4", "_mu4_mu4noL1", "_2mu4", "_2mu4_AND_mu4_mu4noL1"}){
	                    	std::string trg_filter = map_at_checked(trig_to_filter_str_map, trg, Form("trig_to_filter_str_map.at(%s)", trg));
	            			if (trg_filter.empty()) df_map.emplace(df_name + trg, map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())));
		            		else 		            df_map.emplace(df_name + trg, map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name.c_str())).Filter(trg_filter));

	                       	std::string df_name_new = "df" + pair_sign + mu4sel + ctr + mu_sign + trg;
	                       	df_map.emplace(df_name_new + "_sepr", map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name_new.c_str())).Filter("passSeparated"));
	                        
	                       	for (auto bias : trg_effcy_biases){ // additional selection / bias in data sample
	                           	std::string df_name_new = "df" + pair_sign + mu4sel + ctr + mu_sign + trg + bias;
	                           	std::string filter = df_name_new.substr(2);

	                           	FillHistogramsSingleDataFrame(filter, map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4: df_map.at(%s)", df_name_new.c_str())), false); // do not write the sub-dataframe histograms in output file
	                        }
	                    }
					}
				} // end loop ctr
			} // end loop mu4 selection
	   	} // end loop pair sign
	} catch(const std::out_of_range& e){
		std::cerr << "FillHistogramsDimuTrigGivenMu4:: out_of_range exception caught: " << e.what() << std::endl;
    } catch (const std::runtime_error& e) {
       	std::cerr << "FillHistogramsDimuTrigGivenMu4:: RDF runtime error: " << e.what() << std::endl;
    }
}

void RDFBasedHistFillingPbPb::FillHistogramsDimuTrigGivenMu4CtrDep(){
	try{
	   	for (std::string pair_sign : {"_ss", "_op"}){

	       	for (auto mu4sel : {"_mu1passmu4", "_mu2passmu4"}){ // mu4 selection
	           	std::string df_name = "df" + pair_sign + mu4sel; // e.g, df_ss_mu1passmu4
				ROOT::RDF::RNode& node = map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4CtrDep: df_map.at(%s)", df_name.c_str()));
				
				for (int ipt = 0; ipt < pT_bins_edges_for_trg_effcy_ctr_dep.size()-1; ipt++){

				   	int pt_bin_low_edge = pT_bins_edges_for_trg_effcy_ctr_dep.at(ipt);
				   	int pt_bin_high_edge = pT_bins_edges_for_trg_effcy_ctr_dep.at(ipt + 1);

					std::string pt_bin = "_pt" + std::to_string(pt_bin_low_edge) + "_" + std::to_string(pt_bin_high_edge);
					
				df_map.emplace (df_name + pt_bin, 
								map_at_checked(df_map, df_name, Form("FillHistogramsDimuTrigGivenMu4CtrDep: df_map.at(%s)", df_name.c_str()))
								.Filter(Form("pt2nd >= %d && pt2nd < %d", pt_bin_low_edge, pt_bin_high_edge))
								    );

					for (auto q_eta_pair : q_eta_proj_ranges){
		               	
						std::string q_eta_bin = "_q_eta_" + pairToSuffix(q_eta_pair);

					df_map.emplace(	df_name + pt_bin + q_eta_bin, 
									map_at_checked(df_map, df_name + pt_bin, 
										Form("FillHistogramsDimuTrigGivenMu4CtrDep: df_map.at(%s)", 
											(df_name + pt_bin).c_str()))
									.Filter(Form("q_eta2nd >= %f && q_eta2nd < %f",
										(double)q_eta_pair.first, (double)q_eta_pair.second))
									);
						
		               	std::string df_name_new = "df" + pair_sign + mu4sel + pt_bin + q_eta_bin;

		               	for (auto trg : {"_mu4", "_mu4_mu4noL1", "_2mu4", "_2mu4_AND_mu4_mu4noL1"}){
			            	std::string trg_filter = map_at_checked(trig_to_filter_str_map, trg, Form("trig_to_filter_str_map.at(%s)", trg));
	            			if (trg_filter.empty()) df_map.emplace(df_name_new + trg, map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4CtrDep: df_map.at(%s)", df_name_new.c_str())));
			            	else 			        df_map.emplace(df_name_new + trg, map_at_checked(df_map, df_name_new, Form("FillHistogramsDimuTrigGivenMu4CtrDep: df_map.at(%s)", df_name_new.c_str())).Filter(trg_filter));

		                   	std::string df_name_final = "df" + pair_sign + mu4sel + pt_bin + q_eta_bin + trg;
		                   	df_map.emplace(df_name_final + "_sepr", map_at_checked(df_map, df_name_final, Form("FillHistogramsDimuTrigGivenMu4CtrDep: df_map.at(%s)", df_name_final.c_str())).Filter("passSeparated"));
		                    
		                   	for (auto bias : trg_effcy_biases){ // additional selection / bias in data sample
		                       	std::string df_name_final = "df" + pair_sign + mu4sel + pt_bin + q_eta_bin + trg + bias;
		                       	std::string filter = df_name_final.substr(2);

		                       	FillHistogramsSingleDataFrame(filter, map_at_checked(df_map, df_name_final, Form("FillHistogramsDimuTrigGivenMu4CtrDep: df_map.at(%s)", df_name_final.c_str())), false); // do not write the sub-dataframe histograms in output file
		                    }
		                }
					} // end loop 2nd-muon q * eta
				} // end loop 2nd-muon pt
			} // end loop mu4 selection
	   	} // end loop pair sign
	} catch(const std::out_of_range& e){
		std::cerr << "FillHistogramsDimuTrigGivenMu4CtrDep:: out_of_range exception caught: " << e.what() << std::endl;
    } catch (const std::runtime_error& e) {
       	std::cerr << "FillHistogramsDimuTrigGivenMu4CtrDep:: RDF runtime error: " << e.what() << std::endl;
    }
}

void RDFBasedHistFillingPbPb::FillHistogramsMu4GivenMB(){}

void RDFBasedHistFillingPbPb::FillHistogramsMu4GivenMBCtrDep(){}

void RDFBasedHistFillingPbPb::FillTrigEffcyHistsInvWeightedbySingleMuonEffcies() {
    s_pbpb_mu4_iso_wanted = false;   // legacy coarse fits for the trigger_effcy_calc pipeline
    OpenEffcyPtFitFile();

    std::vector<std::string> invw_var1Ds = {
        "DR", "DR_zoomin", "DR_0_2", "Deta", "Deta_zoomin",
        "Dphi", "Dphi_zoomin", "pair_pt_log", "minv_zoomin"
    };
    std::vector<std::array<std::string, 2>> invw_var2Ds = {
        {{"DR_zoomin", "pair_pt_log"}},
        {{"DR", "pair_pt_log"}}
    };
    static const std::vector<std::array<std::string, 3>> empty3D;

    static const std::vector<std::pair<int, int>> ctr_bins = {
        {0, 5}, {5, 10}, {10, 20}, {20, 30}, {30, 50}, {50, 80}
    };

    auto fillInvWeightedHists = [&](ROOT::RDF::RNode node, const std::string& pair_sign, const std::string& cat_suffix) {
        // Cross-term: P(both muons fire mu4), inverse-weighted by 1/(ε₁·ε₂).
        // NOTE: on a mu4-selected sample this ratio is biased high by 1/P(at least one fires),
        // because the denominator only contains triggered events. Kept as reference for
        // unbiased MC samples where no trigger selection exists.
        auto df_cross_den = node.Filter("valid_both");
        FillHistogramsSingleDataFrame(pair_sign + "_cross_mu4_denom" + cat_suffix, df_cross_den, "",
            invw_var1Ds, invw_var2Ds, empty3D, true, {true, true, false});
        auto df_cross_num = df_cross_den.Filter("m1.passmu4 && m2.passmu4");
        FillHistogramsSingleDataFrame(pair_sign + "_cross_mu4_invw_num" + cat_suffix, df_cross_num, "invw_cross",
            invw_var1Ds, invw_var2Ds, empty3D, true, {true, true, false});
    };

    try {
        for (std::string pair_sign : {"_ss", "_op"}) {
            std::string df_name = "df" + pair_sign;
            ROOT::RDF::RNode& base_node = map_at_checked(df_map, df_name,
                Form("FillTrigEffcyHistsInvWeighted: df_map.at(%s)", df_name.c_str()));

            auto node = base_node
                .Define("q_eta1", "(float)(m1.charge * m1.eta)")
                .Define("q_eta2", "(float)(m2.charge * m2.eta)")
                .Define("ctr_suf", [](int ctr) { return RDFBasedHistFillingData::FindCtrSuffix(ctr); }, {"avg_centrality"})
                .Define("effcy1", [](const std::string& cs, int q, float pt, float qe) {
                    return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
                }, {"ctr_suf", "m1.charge", "m1.pt", "q_eta1"})
                .Define("effcy2", [](const std::string& cs, int q, float pt, float qe) {
                    return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
                }, {"ctr_suf", "m2.charge", "m2.pt", "q_eta2"})
                .Define("valid1", "effcy1 > 0")
                .Define("valid2", "effcy2 > 0")
                .Define("valid_both", "valid1 && valid2")
                .Define("invw_cross", "valid_both ? (double)(1.0f / (effcy1 * effcy2)) : 0.0");

            fillInvWeightedHists(node, pair_sign, "");

            for (const auto& [lo, hi] : ctr_bins) {
                std::string ctr_filter = "avg_centrality >= " + std::to_string(lo) + " && avg_centrality < " + std::to_string(hi);
                std::string ctr_suffix = "_ctr" + std::to_string(lo) + "_" + std::to_string(hi);
                auto node_ctr = node.Filter(ctr_filter);
                fillInvWeightedHists(node_ctr, pair_sign, ctr_suffix);
            }
        }
    } catch (const std::out_of_range& e) {
        std::cerr << "FillTrigEffcyHistsInvWeighted:: out_of_range: " << e.what() << std::endl;
    } catch (const std::runtime_error& e) {
        std::cerr << "FillTrigEffcyHistsInvWeighted:: runtime error: " << e.what() << std::endl;
    }
}

//--------- DATA HIST POST PROCESSING ---------
void RDFBasedHistFillingPbPb::HistPostProcessPbPb(){
    // After the event loop: census of the scaled reco-eff placeholder (clamps, fallbacks, floor).
    if (s_pbpb_reco_eff) s_pbpb_reco_eff->PrintStats();
    if (s_pbpb_pair_trig) s_pbpb_pair_trig->PrintStats();
    for (auto* ev : s_pbpb_reco_sf) { std::cout << "[Pb+Pb reco eps^{reco,SF}] " << ev->path << ":" << std::endl; ev->PrintStats(); }
    if (s_pbpb_reco_ntrk_bad > 0)
        throw std::runtime_error("Pb+Pb crossx: " + std::to_string(s_pbpb_reco_ntrk_bad.load()) + " pairs with ntrk_HItight < 0 (no reco weight)");
    if (s_pbpb_pair_trig && m_outfile) {   // provenance (raa_real_pbpb_efficiencies_202612.md)
        m_outfile->cd();
        TNamed("pbpb_trig_eff_pair", s_pbpb_pair_trig->Describe().c_str()).Write("", TObject::kOverwrite);
        TNamed("pbpb_mu4_fit_file", s_pbpb_mu4_fit_path.c_str()).Write("", TObject::kOverwrite);
        TNamed("pbpb_dr_fit_dir", DrCorrFitDirStamp(GetDrCorrSampleCtrUnit("overlay", isTight, PbPbPairTrigEffCrossxEvaluator::kOverlayYear, 0)).c_str())
            .Write("", TObject::kOverwrite);
        std::string rp;
        for (auto* ev : s_pbpb_reco_sf) rp += ev->path + ";";
        TNamed("pbpb_reco_eff_products", rp.c_str()).Write("", TObject::kOverwrite);
        TNamed("pbpb_reco_eff_version", (std::string("SF_2024, norw, overlay FULL per N_trk^HI-Tight class (")
               + PbPbRecoEffNtrk::kWeightsTag + ")").c_str()).Write("", TObject::kOverwrite);
    }
    if (!trigger_effcy_calc) return; // Pipeline 1 (nominal): no PbPb-specific trigger efficiency post-processing

    if (hist_filling_cycle == generic) {
        MakeAndWriteSingleMuonTrigEffCtrGraphs();
    }
}

// Named helpers to avoid non-capturing-lambda JIT linkage issues in cling
static std::string pbpb_make_hist1D_name(const std::string& var) { return "h_" + var; }
static std::string pbpb_make_hist2D_name(const std::array<std::string,2>& vars)
    { return "h_" + vars[1] + "_vs_" + vars[0]; }
static std::string pbpb_make_hist3D_name(const std::array<std::string,3>& vars)
    { return "h_" + vars[2] + "_vs_" + vars[1] + "_vs_" + vars[0]; }

void RDFBasedHistFillingPbPb::SumSingleMuonTrigEffHistsPbPb(){
    // sum centrality-dependent trigger-efficiency histograms
    HistFillUtils::SumTrigEffHistsGeneric<TH1D, std::string>(
        std::vector<std::string>({"ctr"}),
        trg_effcy_filters_ctr_dep_1D_post_sum,
        trg_effcy_filters_to_be_summed,
        hist1D_map,
        pbpb_make_hist1D_name
    );

    // 1D, with musign + ctr binning
    HistFillUtils::SumTrigEffHistsGeneric<TH1D, std::string>(
        single_muon_trig_effcy_var1Ds,
        trg_effcy_filters_1D_post_sum_w_musign_ctr_summing,
        trg_effcy_filters_to_be_summed,
        hist1D_map,
        pbpb_make_hist1D_name
    );

    // 1D, with ctr binning
    HistFillUtils::SumTrigEffHistsGeneric<TH1D, std::string>(
        single_muon_trig_effcy_var1Ds,
        trg_effcy_filters_1D_post_sum_w_ctr_summing,
        trg_effcy_filters_to_be_summed,
        hist1D_map,
        pbpb_make_hist1D_name
    );

    // 2D, with musign + ctr binning
    HistFillUtils::SumTrigEffHistsGeneric<TH2D, std::array<std::string,2>>(
        single_muon_trig_effcy_var2Ds,
        trg_effcy_filters_2D_3D_post_sum_w_musign_ctr_summing,
        trg_effcy_filters_to_be_summed,
        hist2D_map,
        pbpb_make_hist2D_name
    );

    // 2D, with ctr binning
    HistFillUtils::SumTrigEffHistsGeneric<TH2D, std::array<std::string,2>>(
        single_muon_trig_effcy_var2Ds,
        trg_effcy_filters_2D_3D_post_sum_w_ctr_summing,
        trg_effcy_filters_to_be_summed,
        hist2D_map,
        pbpb_make_hist2D_name
    );

    // 3D, with musign + ctr binning
    HistFillUtils::SumTrigEffHistsGeneric<TH3D, std::array<std::string,3>>(
        single_muon_trig_effcy_var3Ds,
        trg_effcy_filters_2D_3D_post_sum_w_musign_ctr_summing,
        trg_effcy_filters_to_be_summed,
        hist3D_map,
        pbpb_make_hist3D_name
    );

    // 3D, with ctr binning
    HistFillUtils::SumTrigEffHistsGeneric<TH3D, std::array<std::string,3>>(
        single_muon_trig_effcy_var3Ds,
        trg_effcy_filters_2D_3D_post_sum_w_ctr_summing,
        trg_effcy_filters_to_be_summed,
        hist3D_map,
        pbpb_make_hist3D_name
    );
}

void RDFBasedHistFillingPbPb::CalculateSingleMuonTrigEffcyRatios(){
    CalculateSingleMuonTrigEffcyRatiosHelper(ctr_musign_categories);
}

void RDFBasedHistFillingPbPb::MakeAndWriteSingleMuonTrigEffPtGraphs(){
    // The charge-integrated form ({}) exists for the obsolete isForSoumya output. The trigger
    // efficiency itself is ALWAYS per charge -- the toroid bends mu+ and mu- oppositely, which is
    // why the axis is q*eta at all, and the lookup key carries _sign1/_sign2. Before round 8 this
    // branched on useCoarseQEtaBin, so making the coarse binning nominal would have silently
    // produced NO per-charge graphs and left every efficiency lookup missing.
	if (isForSoumya)	MakeAndWriteSingleMuonTrigEffPtGraphsHelper({});
	else{
		MakeAndWriteSingleMuonTrigEffPtGraphsHelper(ctr_musign_categories);
		MakeAndWriteSingleMuonTrigEffPtGraphsHelper(musigns);
	} 					
}

void RDFBasedHistFillingPbPb::MakeAndWriteSingleMuonTrigEffCtrGraphs(){

	for (auto pT_bin : pT_bins_for_trg_effcy_ctr_dep){
		for (auto q_eta_bin : q_eta_ranges_str){
	        TH1D* h_ctr_mu4_mu4noL1_sepr  = map_at_checked(hist1D_map, 	Form("h_ctr%s%s_mu4_mu4noL1_sepr", pT_bin.c_str(), q_eta_bin.c_str()),    
	        															Form("MakeAndWriteSingleMuonTrigEffCtrGraphs: hist1D_map.at(h_ctr%s%s_mu4_mu4noL1_sepr)", pT_bin.c_str(), q_eta_bin.c_str()));
	        TH1D* h_ctr_mu4_sepr          = map_at_checked(hist1D_map, 	Form("h_ctr%s%s_mu4_sepr", pT_bin.c_str(), q_eta_bin.c_str()),            
	        															Form("MakeAndWriteSingleMuonTrigEffCtrGraphs: hist1D_map.at(h_ctr%s%s_mu4_sepr)", pT_bin.c_str(), q_eta_bin.c_str()));
    	    TH1D* h_ctr_2mu4_sepr         = map_at_checked(hist1D_map, 	Form("h_ctr%s%s_2mu4_sepr", pT_bin.c_str(), q_eta_bin.c_str()),           
    	    															Form("MakeAndWriteSingleMuonTrigEffCtrGraphs: hist1D_map.at(h_ctr%s%s_2mu4_sepr)", pT_bin.c_str(), q_eta_bin.c_str()));
        	TH1D* h_ctr_2mu4_AND_mu4_mu4noL1_sepr   = map_at_checked(hist1D_map, 	Form("h_ctr%s%s_2mu4_AND_mu4_mu4noL1_sepr", pT_bin.c_str(), q_eta_bin.c_str()),           
        																			Form("MakeAndWriteSingleMuonTrigEffCtrGraphs: hist1D_map.at(h_ctr%s%s_2mu4_AND_mu4_mu4noL1_sepr)", pT_bin.c_str(), q_eta_bin.c_str()));

		    HistFillUtils::divide_and_write(h_ctr_mu4_mu4noL1_sepr,           h_ctr_mu4_sepr, &graph_map);
		    HistFillUtils::divide_and_write(h_ctr_2mu4_sepr,                  h_ctr_mu4_sepr, &graph_map);
		    HistFillUtils::divide_and_write(h_ctr_2mu4_AND_mu4_mu4noL1_sepr,  h_ctr_mu4_sepr, &graph_map);
		}
	}
}

void RDFBasedHistFillingPbPb::OpenEffcyPtFitFile() {
    if (s_pbpb_mu4_loaded_kind >= 0 && s_pbpb_mu4_loaded_kind != (s_pbpb_mu4_iso_wanted ? 1 : 0))
        throw std::runtime_error("OpenEffcyPtFitFile (Pb+Pb): the mu4 fits are already loaded as the OTHER kind (iso vs legacy) -- "
                                 "run the crossx and the trigger_effcy_calc pipeline in separate processes");
    s_pbpb_mu4_loaded_kind = s_pbpb_mu4_iso_wanted ? 1 : 0;
    if (!s_effcy_pT_fit_map.empty()) {
        std::cout << "OpenEffcyPtFitFile: TF1 map already loaded (" << s_effcy_pT_fit_map.size() << " entries)" << std::endl;
        return;
    }
    std::string yr = std::to_string(run_year);
    std::string base_dir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20" + yr;
    std::string wpsuf = isTight ? "" : "_medium_wp";   // WP-matched trig-eff fit (nominal tight unsuffixed)
    if (s_pbpb_mu4_iso_wanted) {
        // raa_real_pbpb_efficiencies_202612.md §2 (USER 2026-12-03, D1): the YEAR's Pb+Pb DATA mu4 T&P fits per centrality class,
        // charge and 0.1 q*eta -- joint centrality fit, method kPbPbMu4IsoMethod (2026-12-10: fp_D_l8_w2_d03, full-pT monotonic).
        // Applied as every Mu4FineQEta fit (Split::AppliedFit): pT clamped to [first measured point, TF1 xmax], min(eps, 1).
        if (!isTight) throw std::runtime_error("OpenEffcyPtFitFile (Pb+Pb): the iso mu4 fits exist for the Tight WP only");
        const std::string fit_path = base_dir + "/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_iso_" + kPbPbMu4IsoMethod + ".root";
        s_effcy_pT_fit_file = TFile::Open(fit_path.c_str(), "READ");
        if (!s_effcy_pT_fit_file || s_effcy_pT_fit_file->IsZombie())
            throw std::runtime_error("OpenEffcyPtFitFile: cannot open " + fit_path);
        auto* tm = dynamic_cast<TNamed*>(s_effcy_pT_fit_file->Get("iso_method"));
        if (!tm || std::string(tm->GetTitle()) != kPbPbMu4IsoMethod)
            throw std::runtime_error("OpenEffcyPtFitFile: " + fit_path + " is not stamped iso_method " + kPbPbMu4IsoMethod);
        auto* ts = dynamic_cast<TNamed*>(s_effcy_pT_fit_file->Get("sample"));
        if (!ts || std::string(ts->GetTitle()) != "data" + yr)
            throw std::runtime_error("OpenEffcyPtFitFile: " + fit_path + " is not stamped sample = data" + yr);
        TIter next(s_effcy_pT_fit_file->GetListOfKeys());
        TKey* key;
        while ((key = (TKey*)next())) {
            if (std::string(key->GetClassName()) != "TF1") continue;
            TF1* func = (TF1*)key->ReadObj();
            const std::string name = func->GetName();
            if (name.rfind("f_", 0) != 0) throw std::runtime_error("OpenEffcyPtFitFile: unexpected TF1 " + name);
            auto* g = dynamic_cast<TGraph*>(s_effcy_pT_fit_file->Get(("g" + name.substr(1)).c_str()));
            s_mu4_eval_min[name] = Mu4FineQEta::FitEvalMin(func, g);   // throws without the graph
            s_effcy_pT_fit_map[name] = func;
        }
        s_q_eta_proj_ranges = Mu4FineQEta::RangesOf(s_effcy_pT_fit_file);
        if (!Mu4FineQEta::IsStamped(s_effcy_pT_fit_file))
            throw std::runtime_error("OpenEffcyPtFitFile: " + fit_path + " carries no 0.1 q*eta stamp");
        // every unit present: 6 classes x 2 charges x the 0.1 q*eta bins
        const size_t want = (ParamsSet::ctrbins.size() - 1) * 2 * s_q_eta_proj_ranges.size();
        if (s_effcy_pT_fit_map.size() != want)
            throw std::runtime_error("OpenEffcyPtFitFile: " + fit_path + " holds " + std::to_string(s_effcy_pT_fit_map.size())
                                     + " TF1s, expected " + std::to_string(want));
        s_mu4_clamp_to_fit_range = true;
        s_mu4_low_pt_interp = false;
        s_pbpb_mu4_fit_path = fit_path;
        std::cout << "OpenEffcyPtFitFile: loaded " << s_effcy_pT_fit_map.size() << " iso " << kPbPbMu4IsoMethod << " TF1s ("
                  << s_q_eta_proj_ranges.size() << " q*eta bins) from " << fit_path << std::endl;
        return;
    }
    std::string fit_path = base_dir + "/trg_effcy_pT_fitting_to_fermi_plus_log/single_mu_effcy_pT_fit" + wpsuf + ".root";
    s_effcy_pT_fit_file = TFile::Open(fit_path.c_str(), "READ");
    if (!s_effcy_pT_fit_file || s_effcy_pT_fit_file->IsZombie()) {
        std::cerr << "OpenEffcyPtFitFile: FAILED to open " << fit_path << std::endl;
        return;
    }
    TIter next_tf1(s_effcy_pT_fit_file->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next_tf1())) {
        if (std::string(key->GetClassName()) == "TF1") {
            TF1* func = (TF1*)key->ReadObj();
            s_effcy_pT_fit_map[func->GetName()] = func;
        }
    }
    std::cout << "OpenEffcyPtFitFile: loaded " << s_effcy_pT_fit_map.size() << " TF1s from " << fit_path << std::endl;

    std::string hist_path = base_dir + "/histograms_real_pairs_pbpb_20" + yr + "_single_mu4_coarse_q_eta_bin_qeta_fid" + wpsuf + ".root";
    s_effcy_2D_hist_file = TFile::Open(hist_path.c_str(), "READ");
    if (!s_effcy_2D_hist_file || s_effcy_2D_hist_file->IsZombie()) {
        std::cerr << "OpenEffcyPtFitFile: FAILED to open 2D hist file " << hist_path << std::endl;
        return;
    }
    TIter next_h2d(s_effcy_2D_hist_file->GetListOfKeys());
    int n2d = 0;
    while ((key = (TKey*)next_h2d())) {
        std::string name = key->GetName();
        if (std::string(key->GetClassName()) == "TH2D" && name.find("_divided") != std::string::npos
            && name.find("pt2nd_vs_q_eta2nd") != std::string::npos) {
            TH2D* h = (TH2D*)key->ReadObj();
            s_effcy_2D_hist_map[h->GetName()] = h;
            n2d++;
        }
    }
    std::cout << "OpenEffcyPtFitFile: loaded " << n2d << " 2D efficiency histograms from " << hist_path << std::endl;
}

void RDFBasedHistFillingPbPb::MakeAndWriteDRTrigEffGraphs() {
    MakeAndWriteDRTrigEffGraphsHelper({});
    MakeAndWriteDRTrigEffGraphsHelper({"_ctr0_5", "_ctr5_10", "_ctr10_20", "_ctr20_30", "_ctr30_50", "_ctr50_80"});
}


AxisInfo RDFBasedHistFillingPbPb::GetAxisInfo(const var1D& v,
                                              const std::string& filter) const {
    // Start from base-class behavior (global / ss / op)
    AxisInfo b = RDFBasedHistFillingBaseClass::GetAxisInfo(v, filter);

    // Now overlay PbPb centrality binning if applicable
    for (int ictr = 0; ictr < ctr_bins.size(); ictr++) {
    	auto ctr = ctr_bins.at(ictr);
        if (filter.find(ctr) == std::string::npos) continue; // current ctr not substring of filter

        auto it_bins = v.bins_ctr.find(ctr);
        if (it_bins == v.bins_ctr.end()) break;          // no special binning for this ctr

        const auto& edges = it_bins->second;
        if (edges.empty()) break;                        // treat empty as "no override"

        auto it_nbins = v.nbins_ctr.find(ctr);
        int nb_ctr = 0;
        if (it_nbins != v.nbins_ctr.end())
            nb_ctr = it_nbins->second;
        else
            nb_ctr = static_cast<int>(edges.size()) - 1;    // fallback if you didn't fill nbins_ctr

        if (nb_ctr <= 0 || static_cast<int>(edges.size()) != nb_ctr + 1) {
            std::ostringstream oss;
            oss << "GetAxisInfo (PbPb): inconsistent centrality binning for variable '"
                << v.name << "', ctr='" << ctr << "'";
            throw std::runtime_error(oss.str());
        }

        // override axis info with centrality-dependent binning
        b.nbins    = nb_ctr;
        b.bin_edges = edges.data();
        b.min      = 0.;
        b.max      = 0.;

        // we assume only one ctr suffix per filter, so we can break
        break;
    }

    // second loop - rebinning for the (nbins, min, max) case
    for (int ictr = 0; ictr < ctr_bins.size(); ictr++) {
    	auto ctr = ctr_bins.at(ictr);
        if (filter.find(ctr) == std::string::npos) continue; // current ctr not substring of filter

	    if (!(b.min == 0 && b.max == 0)){ // no special ctr-dependent binning found, (nbins, min, max) format used --> apply rebin
	        if (std::find(var1D_list_no_ctr_rebin.begin(), var1D_list_no_ctr_rebin.end(), v.name)
	        		 != var1D_list_no_ctr_rebin.end()) 	break; // do not apply rebin

		    if (var1D_excep_ctr_rebin_factor_map.find(v.name)!= var1D_excep_ctr_rebin_factor_map.end()) { // special rebin required
		        if (var1D_excep_ctr_rebin_factor_map.at(v.name).size() == ctr_bins.size()
		        	&&  var1D_excep_ctr_rebin_factor_map.at(v.name).at(ictr) > 0) { // sanity check
		    		b.nbins /= var1D_excep_ctr_rebin_factor_map.at(v.name).at(ictr);
		    	}
			} else{ // apply automatic rebinning
				b.nbins /= ctr_rebin_scale_factors.at(ictr);
			}
	    }
	}

    return b;
}

void RDFBasedHistFillingPbPb::ReadVar1DJson() {
    // Open file
    std::ifstream in(infile_var1D_json);
    if (!in) {
        throw std::runtime_error(
            "ReadVar1DJson: cannot open JSON file '" + infile_var1D_json + "'");
    }

    // Parse JSON
    json j;
    try {
        in >> j;
    } catch (const std::exception& e) {
        throw std::runtime_error(
            "ReadVar1DJson: failed to parse JSON file '" + infile_var1D_json +
            "': " + e.what());
    }

    // Check that "variables1D" exists and is an array
    if (!j.contains("variables1D") || !j["variables1D"].is_array()) {
        throw std::runtime_error(
            "ReadVar1DJson: mandatory top-level field 'variables1D' "
            "is missing or is not an array");
    }

    // Loop over entries
    for (const auto& jv : j["variables1D"]) {
        // hist_name (mandatory, non-empty string)
        std::string histName;
        if (jv.contains("hist_name") && jv["hist_name"].is_string()) {
            histName = jv["hist_name"].get<std::string>();
        }
        if (histName.empty()) {
            ThrowMissingField("hist_name", /*histName*/ "");
        }

        // Create var1D object
        auto* v = new var1D{};
        v->name = histName;

        // var_name: optional, default to name
        if (jv.contains("var_name") && jv["var_name"].is_string()) {
            std::string tmp = jv["var_name"].get<std::string>();
            if (!tmp.empty()) {
                v->var = tmp;
            }
        }
        if (v->var.empty()) {
            v->var = v->name;
        }

        // title: optional, default to name
        if (jv.contains("title") && jv["title"].is_string()) {
            std::string tmp = jv["title"].get<std::string>();
            if (!tmp.empty()) {
                v->title = tmp;
            }
        }
        if (v->title.empty()) {
            v->title = v->name;
        }

        // binning: mandatory
        if (!jv.contains("binning") || jv["binning"].is_null()) {
            delete v;
            ThrowMissingField("binning", histName);
        }

        const auto& jb = jv["binning"];

        if (jb.is_string()) {
            // ---------------- PbPb-specific string binning logic ----------------
            std::string binName = jb.get<std::string>();
            if (binName.empty()) {
                delete v;
                ThrowMissingField("binning", histName);
            }

            auto it     = hist_binning_map.find(binName);
            auto it_ss  = hist_binning_map.find(binName + "_ss");
            auto it_op  = hist_binning_map.find(binName + "_op");

			bool has_inclusive = (it != hist_binning_map.end());
            bool has_ssop      = (it_ss != hist_binning_map.end() &&
                                  it_op != hist_binning_map.end());

            // ss/op override (same logic as base)
            if (has_ssop) {
                v->bins_ss  = it_ss->second;
                v->nbins_ss = static_cast<int>(v->bins_ss.size()) - 1;
                v->bins_op  = it_op->second;
                v->nbins_op = static_cast<int>(v->bins_op.size()) - 1;
            } else if (has_inclusive) {
                v->bins  = it->second;
                v->nbins = static_cast<int>(v->bins.size()) - 1;
            }

            // Centrality-dependent binning: look for binName + ctr
            bool has_ctr_binning = false;
            for (const auto& ctr : ctr_bins) { // e.g. "_ctr0_5"
                auto it_ctr = hist_binning_map.find(binName + ctr);
                if (it_ctr == hist_binning_map.end()) continue;

                const auto& edges = it_ctr->second;
                if (edges.empty()) {
                    std::ostringstream oss;
                    oss << "ReadVar1DJson (PbPb): centrality binning for '"
                        << binName << "', ctr='" << ctr
                        << "' is empty (hist_name='" << histName << "')";
                    delete v;
                    throw std::runtime_error(oss.str());
                }

                v->bins_ctr[ctr] = edges;
                v->nbins_ctr[ctr] = static_cast<int>(edges.size()) - 1;
                has_ctr_binning = true;
            }

            if (!has_inclusive && !has_ssop && !has_ctr_binning) {
                delete v;
                std::ostringstream oss;
                oss << "ReadVar1DJson (PbPb): binning name '" << binName
                    << "' (referenced by hist_name='" << histName
                    << "') not found in hist_binning_map (including centralities)";
                throw std::runtime_error(oss.str());
            }

        } else if (jb.is_object()) {
            // binning as {nbins, min, max} --- same as base
            if (!jb.contains("nbins") || !jb.contains("min") || !jb.contains("max")) {
                delete v;
                ThrowMissingField("binning.nbins/min/max", histName);
            }

            if (!jb["nbins"].is_number_integer() ||
                !jb["min"].is_number() ||
                !jb["max"].is_number()) {
                delete v;
                std::ostringstream oss;
                oss << "ReadVar1DJson: binning object for hist_name='"
                    << histName
                    << "' must have integer 'nbins' and numeric 'min', 'max'";
                throw std::runtime_error(oss.str());
            }

            v->nbins = jb["nbins"].get<int>();
            v->vmin  = jb["min"].get<double>();
            v->vmax  = jb["max"].get<double>();

        } else {
            delete v;
            std::ostringstream oss;
            oss << "ReadVar1DJson: 'binning' for hist_name='" << histName
                << "' must be either a string or an object {nbins,min,max}";
            throw std::runtime_error(oss.str());
        }

        // Final validation using updated isValid()
        if (!v->isValid()) {
            std::ostringstream oss;
            oss << "ReadVar1DJson (PbPb): invalid binning specification for hist_name='"
                << histName << "'";
            delete v;
            throw std::runtime_error(oss.str());
        }

        // All good, store pointer in dictionary
        var1D_dict[v->name] = v;
    }
}

// ============================================================================
// FillHistogramsCrossx: Single B → J/psi crossx measurements (trigger_mode==2)
// ============================================================================

void RDFBasedHistFillingPbPb::FillHistogramsCrossx(){
    s_pbpb_mu4_iso_wanted = s_pbpb_real_effs;
    std::cout << "[PbPb] FillHistogramsCrossx: opposite-sign only, signal cuts, centrality-aware weighted crossx histograms" << std::endl;

    OpenEffcyPtFitFile();
    if (s_pbpb_real_effs) OpenPbPbRealEfficiencies(isTight);   // raa_real_pbpb_efficiencies_202612.md
    else OpenPbPbRecoEffScaledPlaceholder(isTight);  // legacy pp24-anchored reco-eff placeholder (C_Run2 * eps^{reco,SF}; WP-matched)

    // SIGNAL REGION. MIGRATED 2026-09-08 (user decision D1,
    // docs/tracking/mu_pt45_gap125_pairpt9_adoption.md) from the retired standalone per-muon
    // `q*eta < 2.2` onto the SAME definition pp24 has used since 2026-08-18: the single-muon
    // detector-gap fiducial windows on BOTH muons plus the pair-level |eta^pair| < 2.2. pp and
    // Pb+Pb therefore share a signal region again, which is what makes R_AA formable
    // (muon_gap_cuts_acceptance.md F17 open defects 1 and 2).
    // This ALSO removes the `-1.0f` "no fitted turn-on" sentinel of
    // EvaluateSingleMuonEffcyPtFitted by construction -- option (d) of
    // pp_trig_eff_highpt_jump.md: the forward window {2.20, 2.40} with the ntuple-level
    // |eta| < 2.4 makes the effective forward edge 2.20, exactly the top edge of the CONTIGUOUS
    // coarse q*eta turn-on binning, so every surviving muon has a fitted efficiency and no pair
    // can be silently dropped with w_trig = 0.
    // Pair-pT threshold read from ParamsSet (8 -> 9 GeV, user 2026-09-08); never retyped.
    const std::string signal_cuts =
        ParamsSet::SignalMinvCutExpr("minv") + " && "
        + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
        + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
        + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
        + ParamsSet::PairFiducialEtaCutExpr("pair_eta");

    // --- Muon working-point (WP) selection for the DATA crossx spectrum ---
    // NOMINAL WP = TIGHT (isTight=true). Tight ⊂ Medium and the pair-level Tight flag
    // (both muons quality&16) is already serialized in the data pair tree, so we select it
    // here with a Filter -- NO ntuple reprocessing. Setting isTight=false recovers the Medium
    // spectrum (WP systematic; distinct _medium_wp output). Applied to BOTH df_op and df_ss so
    // every downstream crossx pull inherits it; only the quality bit (8->16) changes.
    // (docs/muon_wp_registry.md §3; tight_wp_default_change.md S2.3)
    if (isTight) {
        df_map.at("df_op") = map_at_checked(df_map, "df_op", "FillHistogramsCrossx PbPb: df_op (tight WP)").Filter("pair_pass_tight");
        df_map.at("df_ss") = map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss (tight WP)").Filter("pair_pass_tight");
    }

    // --- Centrality acceptance of the measurement -------------------------------------------
    // The Pb+Pb measurement is defined over ParamsSet::ctrbins = {0,5,10,20,30,50,80}, i.e.
    // 0-80 % centrality. Two populations fall outside it: pairs at centrality >= 80 (the most
    // peripheral, ~0.10 % of signal-region OS pairs in every year) and pairs whose centrality
    // determination FAILED, avg_centrality < 0 (~0.7 %).
    //
    // They contribute to NOTHING as the code stands. FindCtrSuffix returns "" for both, so they
    // enter no `_ctr*` histogram; and the only centrality-INCLUSIVE histograms in this file, the
    // two h3d_{op,ss}_crossx_..._vs_centr_... , carry centrality as a Z axis spanning exactly
    // [0,80], so such pairs land in its over/underflow -- which every consumer excludes, R_AA
    // included (RAA_plotting projects an explicit centrality bin RANGE, never 0..nbins+1).
    // Verified on the pre-change 2023 output: all 164 keys are centrality-binned or carry a
    // centrality axis; 0 are centrality-inclusive without one.
    //
    // But the empty ctr_suffix still reaches EvaluateSingleMuonEffcyPtFitted, which correctly
    // refuses to invent an efficiency for a centrality it has no fit for and THROWS -- and ROOT's
    // TRint CATCHES that inside the RDF event loop and exits 0, leaving a fresh near-empty file.
    // That is exactly what destroyed pbpb_2024's crossx output on 2026-09-06 (851 bytes, 0 keys)
    // and pbpb_2023's on 2026-09-10. It was LATENT before: every Pb+Pb muon with q*eta in
    // [2.0,2.2) threw earlier for a different reason (the fits' retired `_2_00_TO_2_30` key), so
    // the event loop never reached these pairs. Curing that exposed this.
    //
    // Excluding them HERE, up front, is therefore a strict no-op on every filled histogram and
    // removes the throw. Edges are READ from ParamsSet::ctrbins, never retyped.
    const std::string centrality_acceptance =
        "avg_centrality >= " + std::to_string(ParamsSet::ctrbins.front())
        + " && avg_centrality < " + std::to_string(ParamsSet::ctrbins.back());
    df_map.at("df_op") = map_at_checked(df_map, "df_op", "FillHistogramsCrossx PbPb: df_op (centrality acceptance)")
                             .Filter(centrality_acceptance, "centrality acceptance (OS)");
    df_map.at("df_ss") = map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss (centrality acceptance)")
                             .Filter(centrality_acceptance, "centrality acceptance (SS)");
    std::cout << "[PbPb] FillHistogramsCrossx: centrality acceptance = " << centrality_acceptance
              << "  (pairs outside it enter no histogram; see the comment above)" << std::endl;

    ROOT::RDF::RNode df_op_base = map_at_checked(df_map, "df_op", "FillHistogramsCrossx PbPb: df_op");
    ROOT::RDF::RNode df_single_b_crossx = df_op_base.Filter(signal_cuts);
    if (df_map.find("df_single_b_crossx") == df_map.end()) {
        df_map.emplace("df_single_b_crossx", df_single_b_crossx);
    }

    // Per-pair trigger efficiency (raa_real_pbpb_efficiencies_202612.md §2): ε_pair = ε_ΔR^(4)(ε₁+ε₂) − ε₁ε₂ ε_ΔR^(3)
    // (PbPbPairTrigEff; the legacy no-correlation ε₁+ε₂−ε₁ε₂ only with s_pbpb_real_effs = false)
    ROOT::RDF::RNode df_with_trig = df_single_b_crossx
        .Define("q_eta1", "(float)(m1.charge * m1.eta)")
        .Define("q_eta2", "(float)(m2.charge * m2.eta)")
        .Define("ctr_suf", [](int ctr) { return RDFBasedHistFillingData::FindCtrSuffix(ctr); }, {"avg_centrality"})
        .Define("effcy1", [](const std::string& cs, int q, float pt, float qe) {
            return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
        }, {"ctr_suf", "m1.charge", "m1.pt", "q_eta1"})
        .Define("effcy2", [](const std::string& cs, int q, float pt, float qe) {
            return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
        }, {"ctr_suf", "m2.charge", "m2.pt", "q_eta2"})
        .Define("effcy_pair", PbPbPairTrigEff, {"dr", "pair_pt", "pair_eta", "effcy1", "effcy2", "avg_centrality", "m1.charge", "m2.charge"})
        .Define("w_trig", "effcy_pair > 0 ? 1.0 / effcy_pair : 0.0")
        // Per-pair reco-efficiency weight w_reco = 1/eps^{reco,SF_2024}_k(reco pT, eta^pair, m), the HIJING-overlay FULL product
        // of the pair's event N_trk^{HI Tight} class k (PbPbRecoEffPair, PbPbRecoEffNtrkBins.h; crossx_raa_propagation_20261210.md
        // §2); centrality only gates the 0-80 % acceptance. Cells with eps > 1 are
        // NOT capped (counted by the evaluator; open user item R3). Legacy placeholder only with s_pbpb_real_effs = false.
        .Define("effcy_reco_pair", PbPbRecoEffPair, {"pair_pt", "pair_eta", "minv", "avg_centrality", "ntrk_HItight"})
        .Define("w_reco", "effcy_reco_pair > 0 ? 1.0 / effcy_reco_pair : 1.0")
        // PLACEHOLDER: unfolding identity until det-response unfolding lands (roadmap Q4).
        // NOTE: real unfolding is NOT a per-pair weight — it is a SPECTRUM-LEVEL
        // operation (response matrix / iterative Bayes on the histogram). Implementing
        // it requires a STRUCTURAL change (unfold the trigger-corrected reco spectrum,
        // THEN apply reco-eff binned in TRUTH kinematics), not just replacing this 1.0.
        .Define("w_unfold", "1.0");

    // Per-year differential-cross-section luminosity factor 1/L_year [nb] (L in nb^-1).
    const double dsigma_lumi_factor = 1.0 / PbPbMu4SampledLumiNb(run_year);

    // --- LOW-MASS TEMPLATE-FIT pass (low_mass_template_calc) --- (see header / PP hook)
    // Reads _no_res_cut (resonances PRESENT; selected in SetIOPathsHook), distinct output.
    // Produces ONLY the per-centrality 0-4 GeV minv template spectra D_OS/D_SS (1D + 2D vs
    // pair pT/eta) for the low-mass dimuon template fit. Returns early so the signal-region
    // crossx (minv in [1.08,2.9], WRONG from _no_res_cut due to resonance leakage) is NOT
    // produced. Selection = signal_cuts MINUS minv window. Weight = TRIGGER-ONLY reco-level
    // dsigma (1/L_year * w_trig, NO reco-eff): the minv fit runs at RECO, AFTER trigger-eff but
    // BEFORE reco-eff/unfolding (correction-ordering reversal 2026-07-01,
    // low_mass_dimuon_template_fit.md 3e). Reco-eff + unfolding are applied to the extracted
    // signal yield AFTER the fit. The nominal signal-region crossx (below) stays reco+trig.
    if (low_mass_template_calc) {
        // signal_cuts MINUS the minv window; the gap cuts are kept IDENTICAL to signal_cuts
        // (migrated onto the fiducial + pair-level windows 2026-09-08 with the signal region).
        const std::string signal_cuts_no_minv =
            ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
            + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
            + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
            + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
        // Centrality suffix of the single-muon efficiency map for a mixed-event muon at its OWN event centrality c:
        // FindCtrSuffix(c), or, if c lies beyond the last map, the map of the nearest centrality below. "" for c < 0.
        auto own_ctr_suffix = [](int c) -> std::string {
            for (int cc = c; cc >= 0; --cc) {
                const std::string sfx = RDFBasedHistFillingData::FindCtrSuffix(cc);
                if (!sfx.empty()) return sfx;
            }
            return "";
        };
        auto attach_dsigma_weight = [&](ROOT::RDF::RNode node) -> ROOT::RDF::RNode {
            return node
                .Define("q_eta1", "(float)(m1.charge * m1.eta)")
                .Define("q_eta2", "(float)(m2.charge * m2.eta)")
                .Define("ctr_suf", [](int ctr) { return RDFBasedHistFillingData::FindCtrSuffix(ctr); }, {"avg_centrality"})
                .Define("effcy1", [](const std::string& cs, int q, float pt, float qe) { return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe); }, {"ctr_suf", "m1.charge", "m1.pt", "q_eta1"})
                .Define("effcy2", [](const std::string& cs, int q, float pt, float qe) { return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe); }, {"ctr_suf", "m2.charge", "m2.pt", "q_eta2"})
                .Define("effcy_pair", PbPbPairTrigEff, {"dr", "pair_pt", "pair_eta", "effcy1", "effcy2", "avg_centrality", "m1.charge", "m2.charge"})
                .Define("w_trig", "effcy_pair > 0 ? 1.0 / effcy_pair : 0.0")
                .Define("weight_for_dsigma_trig_only",
                    [dsigma_lumi_factor](double weight, double w_trig){ return weight * dsigma_lumi_factor * w_trig; }, {"weight", "w_trig"})
                // mixed_event_single_mu_only (TF10/TF11): weight 1/(eps1*eps2), each muon's mu4 efficiency at its OWN
                // event's centrality -- each muon independently passed mu4 in its own event; no same-event dR trigger
                // correlation. Lazily evaluated: unused (never computed) in the data modes.
                // A mixed pair with avg_centrality < 80 % can hold one muon from an 80-84 % event (|c1-c2| <= 4), beyond
                // the last efficiency map: that muon takes the NEAREST map below (the most peripheral one). Data pairs
                // never reach this (their lookup is at avg_centrality, already inside a map).
                .Define("ctr_suf1_own", own_ctr_suffix, {"m1.ev_centrality"})
                .Define("ctr_suf2_own", own_ctr_suffix, {"m2.ev_centrality"})
                .Define("effcy1_own", [](const std::string& cs, int q, float pt, float qe) { return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe); }, {"ctr_suf1_own", "m1.charge", "m1.pt", "q_eta1"})
                .Define("effcy2_own", [](const std::string& cs, int q, float pt, float qe) { return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe); }, {"ctr_suf2_own", "m2.charge", "m2.pt", "q_eta2"})
                .Define("w_mix_prod", "effcy1_own > 0 && effcy2_own > 0 ? 1.0 / ((double)effcy1_own * (double)effcy2_own) : 0.0")
                .Define("weight_tf_mix_prod",
                    [dsigma_lumi_factor](double weight, double w){ return weight * dsigma_lumi_factor * w; }, {"weight", "w_mix_prod"});
        };
        // Weight column of the template-fit histograms: data pairs (and the legacy T_mix) = trigger-only
        // 1/eps_union; single-muon-only mixed pairs = 1/(eps1*eps2) (TF11).
        const std::string w_tf = mixed_event_single_mu_only ? "weight_tf_mix_prod" : "weight_for_dsigma_trig_only";
        ROOT::RDF::RNode df_op_t = attach_dsigma_weight(map_at_checked(df_map, "df_op", "FillHistogramsCrossx PbPb: df_op (template)").Filter(signal_cuts_no_minv));
        ROOT::RDF::RNode df_ss_t = attach_dsigma_weight(map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss (template)").Filter(signal_cuts_no_minv));
        // "_nosel" (hijing_overlay_pbpb24_test_6slices.md D3, user 2026-10-15): NO pair-pT cut, NO
        // |eta^pair| cut, NO minv window -- the sanity view of what the signal-region pair cuts do
        // (the PP analog keeps |eta^pair|; this one does not, per the user's choice). The single-muon
        // fiducial gap cuts are KEPT: they are a prerequisite of the trigger weight (the mu4 turn-on
        // exists only inside the fiducial q*eta region), not a selection being switched off.
        const std::string fiducial_gap_cut_nosel =
            ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
            + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta");
        ROOT::RDF::RNode df_op_nosel = attach_dsigma_weight(map_at_checked(df_map, "df_op", "FillHistogramsCrossx PbPb: df_op (template nosel)").Filter(fiducial_gap_cut_nosel));
        ROOT::RDF::RNode df_ss_nosel = attach_dsigma_weight(map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss (template nosel)").Filter(fiducial_gap_cut_nosel));
        constexpr int    nM04 = 50;   // the 0-4 GeV template-fit mass axis (0.08 GeV bins), shared by every 0-4 view below
        constexpr double mM04 = 4.0;
        const int npt150 = (int)(pms.pT_bins_150.size() - 1);
        const double* ptb150 = pms.pT_bins_150.data();
        for (int ictr = 0; ictr < nCtrBins; ++ictr){
            const int ctr_lo = ctr_bin_edges.at(ictr);
            const int ctr_hi = ctr_bin_edges.at(ictr + 1);
            const std::string ctr = "ctr" + std::to_string(ctr_lo) + "_" + std::to_string(ctr_hi);
            const std::string ctr_filter = "avg_centrality >= " + std::to_string(ctr_lo) + " && avg_centrality < " + std::to_string(ctr_hi);
            ROOT::RDF::RNode df_op_c = df_op_t.Filter(ctr_filter);
            ROOT::RDF::RNode df_ss_c = df_ss_t.Filter(ctr_filter);
            // TEMPLATE-FIT input (template_fit_analysis_decisions.md TF1/TF2/TF5): the reco signal
            // selection INCLUDING the mass window, on the template-fit mass axis (26 bins; the 13-bin
            // view is Rebin(2)); 2D vs the coarse pair-pT bins for the per-bin fits.
            {
                const std::vector<double> mtf = ParamsSet::TemplateFitMinvBins();
                const int nmtf = (int)mtf.size() - 1;
                const int    nptc_tf = ParamsSet::N_COARSE_PAIR_PT_BINS;
                const double* ptc_tf = pms.pair_pt_coarse_bins.data();
                const std::string win = ParamsSet::SignalMinvCutExpr("minv");
                for (const auto& [sgn, node] : {std::pair<std::string, ROOT::RDF::RNode>{"op", df_op_c}, {"ss", df_ss_c}}) {
                    ROOT::RDF::RNode nw = ROOT::RDF::RNode(node).Filter(win);
                    const std::string h1 = "h1d_crossx_minv_tf_" + sgn + "_dsigma_" + ctr;
                    hist1d_rresultptr_map[h1] = nw.Histo1D(ROOT::RDF::TH1DModel(h1.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", nmtf, mtf.data()), "minv", w_tf);
                    const std::string h2 = "h2d_crossx_minv_tf_vs_pair_pt_coarse_" + sgn + "_dsigma_" + ctr;
                    hist2d_rresultptr_map[h2] = nw.Histo2D(ROOT::RDF::TH2DModel(h2.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", nptc_tf, ptc_tf, nmtf, mtf.data()), "pair_pt", "minv", w_tf);
                }
            }
            const std::string h_op = "h1d_crossx_minv_0_4_op_dsigma_" + ctr;
            hist1d_rresultptr_map[h_op] = df_op_c.Histo1D(ROOT::RDF::TH1DModel(h_op.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", nM04, 0.0, mM04), "minv", w_tf);
            const std::string h_ss = "h1d_crossx_minv_0_4_ss_dsigma_" + ctr;
            hist1d_rresultptr_map[h_ss] = df_ss_c.Histo1D(ROOT::RDF::TH1DModel(h_ss.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", nM04, 0.0, mM04), "minv", w_tf);
            if (!mixed_event_single_mu_only) { // input pre-cut (pair pT > 9, m < 4): no-selection view meaningless
            const std::string hn_op = "h1d_crossx_minv_0_4_op_dsigma_nosel_" + ctr;
            hist1d_rresultptr_map[hn_op] = df_op_nosel.Filter(ctr_filter).Histo1D(ROOT::RDF::TH1DModel(hn_op.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", nM04, 0.0, mM04), "minv", w_tf);
            const std::string hn_ss = "h1d_crossx_minv_0_4_ss_dsigma_nosel_" + ctr;
            hist1d_rresultptr_map[hn_ss] = df_ss_nosel.Filter(ctr_filter).Histo1D(ROOT::RDF::TH1DModel(hn_ss.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", nM04, 0.0, mM04), "minv", w_tf);
            }
            const std::string h2pt_op = "h2d_crossx_minv_0_4_vs_pair_pt_log_150_op_dsigma_" + ctr;
            hist2d_rresultptr_map[h2pt_op] = df_op_c.Histo2D(ROOT::RDF::TH2DModel(h2pt_op.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", npt150, ptb150, nM04, 0.0, mM04), "pair_pt", "minv", w_tf);
            const std::string h2pt_ss = "h2d_crossx_minv_0_4_vs_pair_pt_log_150_ss_dsigma_" + ctr;
            hist2d_rresultptr_map[h2pt_ss] = df_ss_c.Histo2D(ROOT::RDF::TH2DModel(h2pt_ss.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", npt150, ptb150, nM04, 0.0, mM04), "pair_pt", "minv", w_tf);
            const std::string h2eta_op = "h2d_crossx_minv_0_4_vs_pair_eta_op_dsigma_" + ctr;
            hist2d_rresultptr_map[h2eta_op] = df_op_c.Histo2D(ROOT::RDF::TH2DModel(h2eta_op.c_str(), ";#eta^{pair};m_{#mu#mu} [GeV]", 24, -2.4, 2.4, nM04, 0.0, mM04), "pair_eta", "minv", w_tf);
            const std::string h2eta_ss = "h2d_crossx_minv_0_4_vs_pair_eta_ss_dsigma_" + ctr;
            hist2d_rresultptr_map[h2eta_ss] = df_ss_c.Histo2D(ROOT::RDF::TH2DModel(h2eta_ss.c_str(), ";#eta^{pair};m_{#mu#mu} [GeV]", 24, -2.4, 2.4, nM04, 0.0, mM04), "pair_eta", "minv", w_tf);
            // EXTENDED-MASS 0-20 GeV (40 bins, matching the extended_mass_control_region MC), per
            // centrality: 1D pair-pT-integrated + 2D vs the nominal coarse pair-pT bins, for the
            // THStack data-vs-overlay + control-region study (mixed_event mode -> extended T_mix).
            const int    nptc = ParamsSet::N_COARSE_PAIR_PT_BINS;
            const double* ptc = pms.pair_pt_coarse_bins.data();
            // TEMPLATE-FIT SANITY set (TF10 Step 7, explorative): dphi, pair pT, eta^pair, minv integrated and
            // minv vs the 8 coarse pair-pT bins / the coarse eta^pair cells, in the 0-4 GeV range and in the
            // fit window, OS + SS. Canonical binnings only (pT_bins_150, pair_pt_coarse_bins,
            // pair_eta_proj_ranges_coarse_incl_gap, TemplateFitMinvBins, the 50-bin 0-4 axis of the hists above).
            {
                static const CommonEffcyConfig ecfg{};
                std::vector<double> eta_c;
                for (size_t ie = 0; ie < ecfg.pair_eta_proj_ranges_coarse_incl_gap.size(); ++ie) {
                    const auto& r = ecfg.pair_eta_proj_ranges_coarse_incl_gap[ie];
                    if (ie == 0) eta_c.push_back(r.first);
                    else if (std::fabs(r.first - ecfg.pair_eta_proj_ranges_coarse_incl_gap[ie-1].second) > 1e-6)
                        throw std::runtime_error("tfsc: non-contiguous pair_eta_proj_ranges_coarse_incl_gap");
                    eta_c.push_back(r.second);
                }
                const int neta_c = (int)eta_c.size() - 1;
                std::vector<double> m04(nM04 + 1); for (int ib = 0; ib <= nM04; ++ib) m04[ib] = mM04 * ib / nM04; // = the 0-4 GeV axis above
                const std::vector<double> mtf = ParamsSet::TemplateFitMinvBins();
                const std::string win_tf = ParamsSet::SignalMinvCutExpr("minv");
                for (const auto& [sgn, node] : {std::pair<std::string, ROOT::RDF::RNode>{"op", df_op_c}, {"ss", df_ss_c}}) {
                    for (const auto& [rng, sel, medges] : {std::tuple<std::string, std::string, const std::vector<double>*>{"m0_4", "minv < " + std::to_string(mM04), &m04},
                                                           {"mtf", win_tf, &mtf}}) {
                        ROOT::RDF::RNode nr = ROOT::RDF::RNode(node).Filter(sel);
                        const int nm = (int)medges->size() - 1;
                        const std::string tag = rng + "_" + sgn + "_" + ctr;
                        hist1d_rresultptr_map["h1d_tfsc_dphi_" + tag]     = nr.Histo1D(ROOT::RDF::TH1DModel(("h1d_tfsc_dphi_" + tag).c_str(), ";#Delta#phi;", 64, -M_PI, M_PI), "dphi", w_tf);
                        hist1d_rresultptr_map["h1d_tfsc_pair_pt_" + tag]  = nr.Histo1D(ROOT::RDF::TH1DModel(("h1d_tfsc_pair_pt_" + tag).c_str(), ";p_{T}^{pair} [GeV];", npt150, ptb150), "pair_pt", w_tf);
                        hist1d_rresultptr_map["h1d_tfsc_pair_eta_" + tag] = nr.Histo1D(ROOT::RDF::TH1DModel(("h1d_tfsc_pair_eta_" + tag).c_str(), ";#eta^{pair};", neta_c, eta_c.data()), "pair_eta", w_tf);
                        hist1d_rresultptr_map["h1d_tfsc_minv_" + tag]     = nr.Histo1D(ROOT::RDF::TH1DModel(("h1d_tfsc_minv_" + tag).c_str(), ";m_{#mu#mu} [GeV];", nm, medges->data()), "minv", w_tf);
                        hist2d_rresultptr_map["h2d_tfsc_minv_vs_pair_pt_coarse_" + tag]  = nr.Histo2D(ROOT::RDF::TH2DModel(("h2d_tfsc_minv_vs_pair_pt_coarse_" + tag).c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", nptc, ptc, nm, medges->data()), "pair_pt", "minv", w_tf);
                        hist2d_rresultptr_map["h2d_tfsc_minv_vs_pair_eta_coarse_" + tag] = nr.Histo2D(ROOT::RDF::TH2DModel(("h2d_tfsc_minv_vs_pair_eta_coarse_" + tag).c_str(), ";#eta^{pair};m_{#mu#mu} [GeV]", neta_c, eta_c.data(), nm, medges->data()), "pair_eta", "minv", w_tf);
                    }
                }
            }
            if (mixed_event_single_mu_only) continue; // 0-20 GeV views below: input pre-cut at m < 4
            const std::string h20_op = "h1d_crossx_minv_0_20_op_dsigma_" + ctr;
            hist1d_rresultptr_map[h20_op] = df_op_c.Histo1D(ROOT::RDF::TH1DModel(h20_op.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", 40, 0.0, 20.0), "minv", w_tf);
            const std::string h20_ss = "h1d_crossx_minv_0_20_ss_dsigma_" + ctr;
            hist1d_rresultptr_map[h20_ss] = df_ss_c.Histo1D(ROOT::RDF::TH1DModel(h20_ss.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", 40, 0.0, 20.0), "minv", w_tf);
            const std::string h2c_op = "h2d_crossx_minv_0_20_vs_pair_pt_coarse_op_dsigma_" + ctr;
            hist2d_rresultptr_map[h2c_op] = df_op_c.Histo2D(ROOT::RDF::TH2DModel(h2c_op.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", nptc, ptc, 40, 0.0, 20.0), "pair_pt", "minv", w_tf);
            const std::string h2c_ss = "h2d_crossx_minv_0_20_vs_pair_pt_coarse_ss_dsigma_" + ctr;
            hist2d_rresultptr_map[h2c_ss] = df_ss_c.Histo2D(ROOT::RDF::TH2DModel(h2c_ss.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", nptc, ptc, 40, 0.0, 20.0), "pair_pt", "minv", w_tf);
        }
        std::cout << "[PbPb] FillHistogramsCrossx (low-mass template mode, "
                  << (mixed_event_template ? "_scrambled/mixed-event" : "_no_res_cut") << ") completed" << std::endl;
        return;
    }

    // Base T_AA+lumi-weighted crossx weight and the sequential correction-stage
    // weights (raw -> unfolded -> +reco -> +reco+trig). See CorrectionStages.h.
    ROOT::RDF::RNode df_single_b_crossx_weighted = df_with_trig.Define(
        "weight_for_RAA",
        [this](int avg_centrality, double weight) {
            return this->CalculateWeightForRAA(avg_centrality, weight);
        },
        {"avg_centrality", "weight"}
    // NOMINAL corrected weight now INCLUDES the reco-eff PLACEHOLDER (w_reco):
    // every crossx histogram filled with weight_for_RAA_trig_corr (incl. the
    // R_AA 3D input h3d_op_..._vs_centr...) is reco+trig corrected. Equals the
    // _corr_unfolded_reco_trig stage by construction (w_unfold==1). To revert to
    // trig-only, drop the "w_reco *" factor. (docs/tracking/reco_eff_placeholder_run2.md)
    ).Define("weight_for_RAA_trig_corr", "weight_for_RAA * w_reco * w_trig")
     .Define("cw_raw",                "weight_for_RAA")
     .Define("cw_unfolded",           "cw_raw * w_unfold")
     .Define("cw_unfolded_reco",      "cw_unfolded * w_reco")
     .Define("cw_unfolded_reco_trig", "cw_unfolded_reco * w_trig")
     // TRIGGER-FIRST intermediate stage (2026-09-17, CorrectionStages.h): the stage figure shows
     // uncorrected -> + trigger -> + trigger + reco. Same final weight (the corrections commute).
     .Define("cw_unfolded_trig",      "cw_unfolded * w_trig")
    // GENUINE differential cross-section weight dsigma = (1/L_year)*dN, efficiency
    // corrected (w_reco*w_trig). This is the analysis observable d^2sigma/dpTdeta
    // [nb/GeV] (analysis_overview §2), distinct from weight_for_RAA_trig_corr which
    // is the T_AA-weighted R_AA-input yield dN_AA/T_AA. 1/L_year in nb (L in nb^-1);
    // per-year, combined later by the lumi-weighted plotter -> ΣN/ΣL.
     .Define("weight_for_dsigma_trig_corr",
        [dsigma_lumi_factor](double weight, double w_reco, double w_trig){
            return weight * dsigma_lumi_factor * w_reco * w_trig;
        }, {"weight", "w_reco", "w_trig"});
    if (df_map.find("df_single_b_crossx_weighted") == df_map.end()) {
        df_map.emplace("df_single_b_crossx_weighted", df_single_b_crossx_weighted);
    }

    // ROOT 6.34 TH3DModel has no mixed (variable/uniform) ctor; generate edge arrays for uniform axes.
    auto make_unif_edges = [](int n, double lo, double hi) {
        std::vector<double> e(n + 1);
        const double step = (hi - lo) / n;
        for (int i = 0; i <= n; ++i) e[i] = lo + i * step;
        return e;
    };
    const auto eta_edges  = make_unif_edges(ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX);
    const auto minv_edges = make_unif_edges(50,  1.0,  3.0);
    const auto dr_edges   = make_unif_edges(50,  0.0, 1.0);

    // Same-sign twin of the OS weight chain above (df_with_trig .. weight_for_RAA_trig_corr): SS muons
    // are real reco'd muons, so the identical per-muon trigger efficiency (OR logic) and the pair
    // reco-efficiency placeholder apply. Shared by the R_AA 3D below and the OS-SS subtraction pass.
    auto attach_ss_corr_weights = [this](ROOT::RDF::RNode df_ss_sel) -> ROOT::RDF::RNode {
        return df_ss_sel
            .Define("q_eta1", "(float)(m1.charge * m1.eta)")
            .Define("q_eta2", "(float)(m2.charge * m2.eta)")
            .Define("ctr_suf", [](int ctr) { return RDFBasedHistFillingData::FindCtrSuffix(ctr); }, {"avg_centrality"})
            .Define("effcy1", [](const std::string& cs, int q, float pt, float qe) {
                return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
            }, {"ctr_suf", "m1.charge", "m1.pt", "q_eta1"})
            .Define("effcy2", [](const std::string& cs, int q, float pt, float qe) {
                return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
            }, {"ctr_suf", "m2.charge", "m2.pt", "q_eta2"})
            .Define("effcy_pair", PbPbPairTrigEff, {"dr", "pair_pt", "pair_eta", "effcy1", "effcy2", "avg_centrality", "m1.charge", "m2.charge"})
            .Define("w_trig", "effcy_pair > 0 ? 1.0 / effcy_pair : 0.0")
            .Define("effcy_reco_pair", PbPbRecoEffPair, {"pair_pt", "pair_eta", "minv", "avg_centrality", "ntrk_HItight"})
            .Define("w_reco", "effcy_reco_pair > 0 ? 1.0 / effcy_reco_pair : 1.0")
            .Define("weight_for_RAA",
                [this](int avg_centrality, double weight) { return this->CalculateWeightForRAA(avg_centrality, weight); },
                {"avg_centrality", "weight"})
            .Define("weight_for_RAA_trig_corr", "weight_for_RAA * w_reco * w_trig");
    };

    // --- OS-SS SUBTRACTION pass (ss_subtr_crossx) ---------------------------------------------
    // Books the OS histograms of the combined crossx plotter's TAA-weighted + counts families under
    // their NOMINAL names, and an SS twin of each ("h2d_ss_..." / "h3d_ss_...": "ss_" inserted after
    // the dimensionality token) from df_ss with the IDENTICAL signal cuts, centrality filter, binning
    // and weight chain (attach_ss_corr_weights == the OS chain). The plotter draws OS - SS from these
    // (SingleBCrossxPlotterPbPbCombined, ss_subtract). Distinct output file (_ss_subtr_crossx), so the
    // nominal crossx histograms and plots are untouched. Both pair-pT axes (pT_bins_150 nominal,
    // pT_bins_120 opt-in) with the same observable coverage as the nominal OS families.
    if (ss_subtr_crossx) {
        ROOT::RDF::RNode df_ss_w_all = attach_ss_corr_weights(
            map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss (OS-SS subtraction)").Filter(signal_cuts));
        const auto eta_edges_s = eta_edges; // nominal and 120 views share the eta/dR axes
        for (int ictr = 0; ictr < nCtrBins; ++ictr) {
            const std::string ctr = "ctr" + std::to_string(ctr_bin_edges.at(ictr)) + "_" + std::to_string(ctr_bin_edges.at(ictr + 1));
            const std::string ctr_filter = "avg_centrality >= " + std::to_string(ctr_bin_edges.at(ictr))
                                         + " && avg_centrality < " + std::to_string(ctr_bin_edges.at(ictr + 1));
            ROOT::RDF::RNode df_sel[2] = {df_single_b_crossx_weighted.Filter(ctr_filter), df_ss_w_all.Filter(ctr_filter)};
            const char* sign_tok[2]  = {"", "ss_"};           // inserted after "h2d_"/"h3d_"
            const char* eta_name[2]  = {"op_", "ss_"};        // eta-vs-pT 2D already carries "op_"
            struct PtAxis { std::string tag; const double* edges; int n; bool full; };
            const PtAxis axes[2] = {
                {"pair_pt", pms.pT_bins_150.data(), (int)(pms.pT_bins_150.size() - 1), true},   // nominal
                {"pt_120",  pms.pT_bins_120.data(), (int)(pms.pT_bins_120.size() - 1), false},  // opt-in (partial family)
            };
            for (int is = 0; is < 2; ++is) {
                for (const auto& ax : axes) {
                    for (const bool counts : {false, true}) {
                        const char* w = counts ? "weight" : "weight_for_RAA_trig_corr";
                        const std::string cs = counts ? "_counts" : "";
                        const std::string h2e = std::string("h2d_") + eta_name[is] + "crossx_w_signal_cuts_vs_pair_eta_vs_" + ax.tag + "_" + ctr + cs;
                        hist2d_rresultptr_map[h2e] = df_sel[is].Histo2D(
                            ROOT::RDF::TH2DModel(h2e.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", ax.n, ax.edges, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
                            "pair_pt", "pair_eta", w);
                        const std::string h3d = std::string("h3d_") + sign_tok[is] + "crossx_dr_vs_pair_eta_vs_" + (ax.full ? "pair_pt" : "pt_120") + "_w_signal_cuts_" + ctr + cs;
                        hist3d_rresultptr_map[h3d] = df_sel[is].Histo3D(
                            ROOT::RDF::TH3DModel(h3d.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#DeltaR", ax.n, ax.edges, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges_s.data(), 50, dr_edges.data()),
                            "pair_pt", "pair_eta", "dr", w);
                        if (!ax.full) continue; // minv / dR 2Ds exist for the nominal axis only (as in nominal)
                        const std::string h2m = std::string("h2d_") + sign_tok[is] + "crossx_pair_pt_minv_w_signal_cuts_" + ctr + cs;
                        hist2d_rresultptr_map[h2m] = df_sel[is].Histo2D(
                            ROOT::RDF::TH2DModel(h2m.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", ax.n, ax.edges, 50, 1.0, 3.0),
                            "pair_pt", "minv", w);
                        const std::string h2d = std::string("h2d_") + sign_tok[is] + "crossx_pair_pt_dr_w_signal_cuts_" + ctr + cs;
                        hist2d_rresultptr_map[h2d] = df_sel[is].Histo2D(
                            ROOT::RDF::TH2DModel(h2d.c_str(), ";p_{T}^{pair} [GeV];#DeltaR", ax.n, ax.edges, 50, 0.0, 1.0),
                            "pair_pt", "dr", w);
                    }
                }
            }
        }
        std::cout << "[PbPb] FillHistogramsCrossx (OS-SS subtraction pass: OS + SS twins, both pT axes) booked" << std::endl;
        return;
    }

    // Store 3D global histogram as RResultPtr (will be evaluated during HistPostProcess)
    {
        // DEFAULT fine pair-pT crossx axis = pT_bins_150 (16 log bins 9 -> 150 GeV), D5.
        // Mirrors RDFBasedHistFillingPP.cxx; see the comment there for why the default lives
        // on the UNSUFFIXED (complete) family rather than on added _pt_150 twins.
        const int     npt    = (int)(pms.pT_bins_150.size() - 1);
        const double* ptbins = pms.pT_bins_150.data();
        hist3d_rresultptr_map["h3d_op_crossx_w_signal_cuts_vs_centr_vs_pair_eta_vs_pair_pt"] = df_single_b_crossx_weighted.Histo3D(
            ROOT::RDF::TH3DModel("h3d_op_crossx_w_signal_cuts_vs_centr_vs_pair_eta_vs_pair_pt", ";p_{T}^{pair} [GeV];#eta^{pair};Centrality",
                npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges.data(), nCtrBins, ctr_bin_edges_double.data()),
            "pair_pt", "pair_eta", "avg_centrality", "weight_for_RAA_trig_corr");

        // --- Same-sign (SS) signal-region 3D yield, for the OS-SS combinatorial
        // subtraction in R_AA (analysis_overview.md §4a). Mirrors the OS path with
        // identical cuts and corrected weight (weight_for_RAA · w_reco · w_trig).
        // SS muons are real reco'd muons, so the same per-muon efficiency weights apply.
        ROOT::RDF::RNode df_ss_weighted = attach_ss_corr_weights(
            map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss").Filter(signal_cuts));
        hist3d_rresultptr_map["h3d_ss_crossx_w_signal_cuts_vs_centr_vs_pair_eta_vs_pair_pt"] = df_ss_weighted.Histo3D(
            ROOT::RDF::TH3DModel("h3d_ss_crossx_w_signal_cuts_vs_centr_vs_pair_eta_vs_pair_pt", ";p_{T}^{pair} [GeV];#eta^{pair};Centrality",
                npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges.data(), nCtrBins, ctr_bin_edges_double.data()),
            "pair_pt", "pair_eta", "avg_centrality", "weight_for_RAA_trig_corr");
    }

    const std::vector<std::pair<float, float>> dr_ranges = {{0.0f, 0.2f}, {0.2f, 0.4f}, {0.4f, 0.6f}, {0.6f, 1.0f}};

    for (int ictr = 0; ictr < nCtrBins; ++ictr){
        const int ctr_lo = ctr_bin_edges.at(ictr);
        const int ctr_hi = ctr_bin_edges.at(ictr + 1);
        const std::string ctr = "ctr" + std::to_string(ctr_lo) + "_" + std::to_string(ctr_hi);
        const std::string ctr_filter = "avg_centrality >= " + std::to_string(ctr_lo) + " && avg_centrality < " + std::to_string(ctr_hi);

        ROOT::RDF::RNode df_crossx_ctr = df_single_b_crossx_weighted.Filter(ctr_filter);

        // Store 2D/3D histograms as RResultPtrs (lazy-evaluated, converted during HistPostProcess)
        // DEFAULT fine pair-pT crossx axis = pT_bins_150 (D5); the `_pt_120` block further
        // below is the opt-in alternative. This is the family the TAA-weighted AND counts
        // plots are drawn from, so it must carry the default.
        const int    npt    = (int)(pms.pT_bins_150.size() - 1);
        const double* ptbins = pms.pT_bins_150.data();

        // --- Version 1: TAA-weighted crossx histograms with trigger efficiency correction ---
        const std::string h2_eta_name = "h2d_op_crossx_w_signal_cuts_vs_pair_eta_vs_pair_pt_" + ctr;
        hist2d_rresultptr_map[h2_eta_name] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_eta_name.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
            "pair_pt", "pair_eta", "weight_for_RAA_trig_corr");

        const std::string h2_minv_name = "h2d_crossx_pair_pt_minv_w_signal_cuts_" + ctr;
        hist2d_rresultptr_map[h2_minv_name] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_minv_name.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", npt, ptbins, 50, 1.0, 3.0),
            "pair_pt", "minv", "weight_for_RAA_trig_corr");

        const std::string h2_dr_name = "h2d_crossx_pair_pt_dr_w_signal_cuts_" + ctr;
        hist2d_rresultptr_map[h2_dr_name] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_dr_name.c_str(), ";p_{T}^{pair} [GeV];#DeltaR", npt, ptbins, 50, 0.0, 1.0),
            "pair_pt", "dr", "weight_for_RAA_trig_corr");

        // --- Version 1b: GENUINE differential cross-section d^2sigma/.. [nb/GeV]
        // (1/L_year * dN, efficiency corrected) — the analysis observable, distinct
        // from the T_AA-weighted R_AA-input above. Combined lumi-weighted by the plotter.
        const std::string h2_eta_dsig = "h2d_op_crossx_dsigma_vs_pair_eta_vs_pair_pt_" + ctr;
        hist2d_rresultptr_map[h2_eta_dsig] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_eta_dsig.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
            "pair_pt", "pair_eta", "weight_for_dsigma_trig_corr");
        const std::string h2_minv_dsig = "h2d_crossx_pair_pt_minv_dsigma_" + ctr;
        hist2d_rresultptr_map[h2_minv_dsig] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_minv_dsig.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV]", npt, ptbins, 50, 1.0, 3.0),
            "pair_pt", "minv", "weight_for_dsigma_trig_corr");
        const std::string h2_dr_dsig = "h2d_crossx_pair_pt_dr_dsigma_" + ctr;
        hist2d_rresultptr_map[h2_dr_dsig] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_dr_dsig.c_str(), ";p_{T}^{pair} [GeV];#DeltaR", npt, ptbins, 50, 0.0, 1.0),
            "pair_pt", "dr", "weight_for_dsigma_trig_corr");

        const std::string h3_minv_name = "h3d_crossx_minv_vs_pair_eta_vs_pair_pt_w_signal_cuts_" + ctr;
        hist3d_rresultptr_map[h3_minv_name] = df_crossx_ctr.Histo3D(
            ROOT::RDF::TH3DModel(h3_minv_name.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};m_{#mu#mu} [GeV]", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges.data(), 50, minv_edges.data()),
            "pair_pt", "pair_eta", "minv", "weight_for_RAA_trig_corr");

        const std::string h3_dr_name = "h3d_crossx_dr_vs_pair_eta_vs_pair_pt_w_signal_cuts_" + ctr;
        hist3d_rresultptr_map[h3_dr_name] = df_crossx_ctr.Histo3D(
            ROOT::RDF::TH3DModel(h3_dr_name.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#DeltaR", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges.data(), 50, dr_edges.data()),
            "pair_pt", "pair_eta", "dr", "weight_for_RAA_trig_corr");

        // differential cross-section 3D (dr x eta x pt) for the dr-lines plot
        const std::string h3_dr_dsig = "h3d_crossx_dr_vs_pair_eta_vs_pair_pt_dsigma_" + ctr;
        hist3d_rresultptr_map[h3_dr_dsig] = df_crossx_ctr.Histo3D(
            ROOT::RDF::TH3DModel(h3_dr_dsig.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#DeltaR", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges.data(), 50, dr_edges.data()),
            "pair_pt", "pair_eta", "dr", "weight_for_dsigma_trig_corr");

        // --- No-trig-corr version: TAA-weighted but without trigger efficiency correction ---
        const std::string h2_eta_notc = "h2d_op_crossx_w_signal_cuts_vs_pair_eta_vs_pair_pt_" + ctr + "_no_trig_corr";
        hist2d_rresultptr_map[h2_eta_notc] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_eta_notc.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
            "pair_pt", "pair_eta", "weight_for_RAA");

        // --- Correction-stage histograms (raw -> unfolded -> +reco -> +reco+trig) ---
        // primary pair_pt x pair_eta differential, per centrality. See CorrectionStages.h.
        for (const auto& st : CrossxCorrectionStages()) {
            const std::string nm = "h2d_op_crossx_w_signal_cuts_vs_pair_eta_vs_pair_pt_" + ctr + st.suffix;
            hist2d_rresultptr_map[nm] = df_crossx_ctr.Histo2D(
                ROOT::RDF::TH2DModel(nm.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
                "pair_pt", "pair_eta", st.weight_col);
        }

        // --- Version 2: event-count histograms (raw weight, uniform = 1 for data) ---
        const std::string h2_eta_cnt = "h2d_op_crossx_w_signal_cuts_vs_pair_eta_vs_pair_pt_" + ctr + "_counts";
        hist2d_rresultptr_map[h2_eta_cnt] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_eta_cnt.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};N_{events}", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
            "pair_pt", "pair_eta", "weight");
        // SS twin of the OS counts above: same signal_cuts (+ Tight WP already on df_ss) and
        // centrality filter, same axes and weight -> raw SS pair counts per centrality bin, for
        // the data SS fraction SS/(SS+OS) vs pair pT (docs/tracking/ss_fraction_vs_pair_pt_data.md).
        const std::string h2_eta_cnt_ss = "h2d_ss_crossx_w_signal_cuts_vs_pair_eta_vs_pair_pt_" + ctr + "_counts";
        hist2d_rresultptr_map[h2_eta_cnt_ss] = map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss (counts)")
            .Filter(signal_cuts).Filter(ctr_filter).Histo2D(
            ROOT::RDF::TH2DModel(h2_eta_cnt_ss.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};N_{events}", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
            "pair_pt", "pair_eta", "weight");

        const std::string h2_minv_cnt = "h2d_crossx_pair_pt_minv_w_signal_cuts_" + ctr + "_counts";
        hist2d_rresultptr_map[h2_minv_cnt] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_minv_cnt.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV];N_{events}", npt, ptbins, 50, 1.0, 3.0),
            "pair_pt", "minv", "weight");

        const std::string h2_dr_cnt = "h2d_crossx_pair_pt_dr_w_signal_cuts_" + ctr + "_counts";
        hist2d_rresultptr_map[h2_dr_cnt] = df_crossx_ctr.Histo2D(
            ROOT::RDF::TH2DModel(h2_dr_cnt.c_str(), ";p_{T}^{pair} [GeV];#DeltaR;N_{events}", npt, ptbins, 50, 0.0, 1.0),
            "pair_pt", "dr", "weight");

        const std::string h3_minv_cnt = "h3d_crossx_minv_vs_pair_eta_vs_pair_pt_w_signal_cuts_" + ctr + "_counts";
        hist3d_rresultptr_map[h3_minv_cnt] = df_crossx_ctr.Histo3D(
            ROOT::RDF::TH3DModel(h3_minv_cnt.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};m_{#mu#mu} [GeV]", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges.data(), 50, minv_edges.data()),
            "pair_pt", "pair_eta", "minv", "weight");

        const std::string h3_dr_cnt = "h3d_crossx_dr_vs_pair_eta_vs_pair_pt_w_signal_cuts_" + ctr + "_counts";
        hist3d_rresultptr_map[h3_dr_cnt] = df_crossx_ctr.Histo3D(
            ROOT::RDF::TH3DModel(h3_dr_cnt.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#DeltaR", npt, ptbins, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges.data(), 50, dr_edges.data()),
            "pair_pt", "pair_eta", "dr", "weight");

        // --- OPT-IN `_pt_120` ALTERNATIVE VIEW (pT_bins_120 = 16 log bins 9 -> 120 GeV) ---
            // Display variant only; does NOT nest inside pair_pt_coarse_bins.
        {
            const int    npt120    = (int)(pms.pT_bins_120.size() - 1);
            const double* ptbins120 = pms.pT_bins_120.data();
            const auto eta_edges120 = make_unif_edges(ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX);
            const auto dr_edges120  = make_unif_edges(50, 0.0, 1.0);

            const std::string h2_eta_120 = "h2d_op_crossx_w_signal_cuts_vs_pair_eta_vs_pt_120_" + ctr;
            hist2d_rresultptr_map[h2_eta_120] = df_crossx_ctr.Histo2D(
                ROOT::RDF::TH2DModel(h2_eta_120.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", npt120, ptbins120, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
                "pair_pt", "pair_eta", "weight_for_RAA_trig_corr");
            const std::string h3_dr_120 = "h3d_crossx_dr_vs_pair_eta_vs_pt_120_w_signal_cuts_" + ctr;
            hist3d_rresultptr_map[h3_dr_120] = df_crossx_ctr.Histo3D(
                ROOT::RDF::TH3DModel(h3_dr_120.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#DeltaR", npt120, ptbins120, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges120.data(), 50, dr_edges120.data()),
                "pair_pt", "pair_eta", "dr", "weight_for_RAA_trig_corr");

            // pt_120 GENUINE differential cross-section (nb/GeV) variants
            const std::string h2_eta_120_dsig = "h2d_op_crossx_dsigma_vs_pair_eta_vs_pt_120_" + ctr;
            hist2d_rresultptr_map[h2_eta_120_dsig] = df_crossx_ctr.Histo2D(
                ROOT::RDF::TH2DModel(h2_eta_120_dsig.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", npt120, ptbins120, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
                "pair_pt", "pair_eta", "weight_for_dsigma_trig_corr");
            const std::string h3_dr_120_dsig = "h3d_crossx_dr_vs_pair_eta_vs_pt_120_dsigma_" + ctr;
            hist3d_rresultptr_map[h3_dr_120_dsig] = df_crossx_ctr.Histo3D(
                ROOT::RDF::TH3DModel(h3_dr_120_dsig.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#DeltaR", npt120, ptbins120, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges120.data(), 50, dr_edges120.data()),
                "pair_pt", "pair_eta", "dr", "weight_for_dsigma_trig_corr");

            const std::string h2_eta_120_cnt = "h2d_op_crossx_w_signal_cuts_vs_pair_eta_vs_pt_120_" + ctr + "_counts";
            hist2d_rresultptr_map[h2_eta_120_cnt] = df_crossx_ctr.Histo2D(
                ROOT::RDF::TH2DModel(h2_eta_120_cnt.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", npt120, ptbins120, ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
                "pair_pt", "pair_eta", "weight");
            const std::string h3_dr_120_cnt = "h3d_crossx_dr_vs_pair_eta_vs_pt_120_w_signal_cuts_" + ctr + "_counts";
            hist3d_rresultptr_map[h3_dr_120_cnt] = df_crossx_ctr.Histo3D(
                ROOT::RDF::TH3DModel(h3_dr_120_cnt.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#DeltaR", npt120, ptbins120, ParamsSet::N_PAIR_ETA_CROSSX_BINS, eta_edges120.data(), 50, dr_edges120.data()),
                "pair_pt", "pair_eta", "dr", "weight");
        }
    }

    // --- Low-mass dimuon template-fit inputs (docs/tracking/low_mass_dimuon_template_fit.md,
    // Physics Procedure §2,§3a,§4): OS and SS minv over 0–4 GeV with the dimuon mass
    // window REMOVED (all other single-b cuts kept), per centrality. Genuine
    // differential cross-section weight (weight_for_dsigma_trig_corr = 1/L_year·dN,
    // reco+trig corrected), lumi-combined at plot time (ΣN/ΣL). IDENTICAL selection/
    // binning/weight for OS and SS so D_OS - D_SS is a clean combinatoric subtraction.
    {
        // signal_cuts MINUS the minv window; the gap cuts are kept IDENTICAL to signal_cuts
        // (migrated onto the fiducial + pair-level windows 2026-09-08 with the signal region).
        const std::string signal_cuts_no_minv =
            ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
            + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
            + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
            + ParamsSet::PairFiducialEtaCutExpr("pair_eta");

        // Attach the full per-pair efficiency chain + differential cross-section weight.
        // Both OS and SS use the SAME OR-logic pair trigger ε₁+ε₂−ε₁·ε₂ and the
        // per-centrality reco placeholder (mirrors the OS chain at ~L929–986 and the
        // SS chain at L1016–1039). dsigma_lumi_factor (= 1/L_year [nb]) is in scope.
        auto attach_dsigma_weight = [&](ROOT::RDF::RNode node) -> ROOT::RDF::RNode {
            return node
                .Define("q_eta1", "(float)(m1.charge * m1.eta)")
                .Define("q_eta2", "(float)(m2.charge * m2.eta)")
                .Define("ctr_suf", [](int ctr) { return RDFBasedHistFillingData::FindCtrSuffix(ctr); }, {"avg_centrality"})
                .Define("effcy1", [](const std::string& cs, int q, float pt, float qe) {
                    return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
                }, {"ctr_suf", "m1.charge", "m1.pt", "q_eta1"})
                .Define("effcy2", [](const std::string& cs, int q, float pt, float qe) {
                    return RDFBasedHistFillingData::EvaluateSingleMuonEffcy(cs, q > 0, pt, qe);
                }, {"ctr_suf", "m2.charge", "m2.pt", "q_eta2"})
                .Define("effcy_pair", PbPbPairTrigEff, {"dr", "pair_pt", "pair_eta", "effcy1", "effcy2", "avg_centrality", "m1.charge", "m2.charge"})
                .Define("w_trig", "effcy_pair > 0 ? 1.0 / effcy_pair : 0.0")
                .Define("effcy_reco_pair", PbPbRecoEffPair, {"pair_pt", "pair_eta", "minv", "avg_centrality", "ntrk_HItight"})
                .Define("w_reco", "effcy_reco_pair > 0 ? 1.0 / effcy_reco_pair : 1.0")
                .Define("weight_for_dsigma_trig_corr",
                    [dsigma_lumi_factor](double weight, double w_reco, double w_trig){
                        return weight * dsigma_lumi_factor * w_reco * w_trig;
                    }, {"weight", "w_reco", "w_trig"});
        };

        ROOT::RDF::RNode df_op_no_minv = attach_dsigma_weight(
            map_at_checked(df_map, "df_op", "FillHistogramsCrossx PbPb: df_op (no-minv)").Filter(signal_cuts_no_minv));
        ROOT::RDF::RNode df_ss_no_minv = attach_dsigma_weight(
            map_at_checked(df_map, "df_ss", "FillHistogramsCrossx PbPb: df_ss (no-minv)").Filter(signal_cuts_no_minv));

        for (int ictr = 0; ictr < nCtrBins; ++ictr){
            const int ctr_lo = ctr_bin_edges.at(ictr);
            const int ctr_hi = ctr_bin_edges.at(ictr + 1);
            const std::string ctr = "ctr" + std::to_string(ctr_lo) + "_" + std::to_string(ctr_hi);
            const std::string ctr_filter = "avg_centrality >= " + std::to_string(ctr_lo) + " && avg_centrality < " + std::to_string(ctr_hi);

            const std::string h_op = "h1d_crossx_minv_0_4_op_dsigma_" + ctr;
            hist1d_rresultptr_map[h_op] = df_op_no_minv.Filter(ctr_filter).Histo1D(
                ROOT::RDF::TH1DModel(h_op.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", 50, 0.0, 4.0),
                "minv", "weight_for_dsigma_trig_corr");
            const std::string h_ss = "h1d_crossx_minv_0_4_ss_dsigma_" + ctr;
            hist1d_rresultptr_map[h_ss] = df_ss_no_minv.Filter(ctr_filter).Histo1D(
                ROOT::RDF::TH1DModel(h_ss.c_str(), ";m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb GeV^{-1}]", 50, 0.0, 4.0),
                "minv", "weight_for_dsigma_trig_corr");
        }
    }

    std::cout << "[PbPb] FillHistogramsCrossx completed for all centrality bins" << std::endl;
}
