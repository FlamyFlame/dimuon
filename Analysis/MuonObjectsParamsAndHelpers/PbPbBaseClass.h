#pragma once
#include <map>
#include <vector>
#include <string>
#include <stdexcept>
#include <iostream>
#include <algorithm>
#include <type_traits>
#include <limits>
#include "../Utilities/PbPbCentralityBins.h"
#include "../Utilities/PbPbPileupSurvival.h"

template <class Derived>
class PbPbBaseClass
{
protected:
	// -------- protected class variables --------
    Derived& self() { return static_cast<Derived&>(*this); }
    const Derived& self() const { return static_cast<const Derived&>(*this); }

    // --- analysis-specific ctr binnings ---
    // Given run year & ctr binning version, these can/will be auto-filled in InitializePbPb()
    std::vector<int> ctr_bin_edges; // e.g, {0,10,...,80}
    std::vector<double> ctr_bin_edges_double;
    std::vector<std::string> ctr_bins; // e.g, {"_ctr0_10", ..., "_ctr50_80"}
    int nCtrBins;

    // --- list of defined ctr binning versions ---
    std::vector<std::string> ctr_binning_versions_allowed = {"default","include_upc"};

    // --- helper maps ---
    // maps ctr binning version to actual binning
    std::map<std::string, std::vector<int>> ctr_binning_map; // map from binning versions to the binnings

    // these map (run year &) ctr binning version to quantities/settings needed for analyses
    std::map<std::pair<int, std::string>, std::vector<double>> run_yr_and_ctrbin_version_to_crossx_factors_map; // map from (run year, ctr binning version) to crossx factors
    std::map<std::string, std::vector<int>> ctr_rebin_scale_factor_map; // map from binning versions to rebin scales
    std::map<std::string, std::string> ctr_binning_file_suffix_map; // map from binning versions to the suffices

    // --- quantities/settings needed for analysis ---
    std::vector<int> ctr_rebin_scale_factors;
	std::vector<double> crossx_factors_ctr_binned;
	std::string ctr_suffix;

	// -------- protected class methods --------

    void SanityCheckPbPb();
    void BuildPbPbMaps();
    void InitializePbPb();

    void SetCrossxFactorsPbPbCtrBinned(int run_yr, const std::string& ctr_binning_v);
    double CalculateWeightForRAA(int centrality, double weight);

public:
	// -------- public variables for configuration --------
    std::string ctr_binning_version = "default"; // centrality binning version used in current analysis (if there are several)

	// -------- crossx factors for Pb+Pb years --------
    // Returned by private helper functions (not static data members) so that cling does not need to
    // JIT-link template-static guard variables (_ZGVN...) which it cannot materialize.
    static std::vector<double> make_crossx_factors_pbpb_run2() {
        return {
            1./(0.05 * 7.67 * 1000. * 26.2339 * (0.436882 + 1.3803) / 1000.),
            1./(0.05 * 7.67 * 1000. * 20.4707 * (0.436882 + 1.3803) / 1000.),
            1./(0.1  * 7.67 * 1000. * 14.3345 * (0.436882 + 1.3803) / 1000.),
            1./(0.1  * 7.67 * 1000. * 8.63844 * (0.436882 + 1.3803) / 1000.),
            1./(0.2  * 7.67 * 1000. * 3.79023 * (0.436882 + 1.3803) / 1000.),
            1./(0.3  * 7.67 * 1000. * 0.689695* (0.436882 + 1.3803) / 1000.)
        };
    }
    // sigma_PbPb = 7.8 (barn): total Pb+Pb hadronic cross-section at 5.36 TeV.
    // WARNING: UNVALIDATED GUESS. Not sourced from any reference we have (the 2023
    // centrality paper gives only Glauber sigma_NN, not the total hadronic sigma in
    // barns). Roadmap Q2.2 OPEN: needs a citable 5.36 TeV reference before final
    // results. (Run 2 used 7.66 b at 5.02 TeV.) Same caveat for the 2024/2025 funcs.
    // L_int below = 1.17576 nb^-1 (PbPb 2023 mu4, prescale-corrected sampled lumi
    // used in the R_AA / crossx normalization). Corrected 2026-06-19: the old value
    // 1.02426 was computed with a wrong/old GRL. The correct-GRL Prescale-Corrected
    // Total is 1183.650457 ub^-1 = 1.18365 nb^-1; the R_AA luminosity excludes the
    // TWO ZDC-problem bad runs 461674 (2.623332 ub^-1) and 462964 (5.262407 ub^-1) =>
    // 1183.650457 - 2.623332 - 5.262407 = 1175.764718 ub^-1 = 1.17576 nb^-1. (The
    // old 1.02426 used the old-GRL total and only excluded 462964 because 461674 was
    // below the old table's run range.) See
    // IntNotes/data/luminosity/pbpb_2023/lumitable_pbpb_23_HLT_mu4.csv and
    // IntNotes/analysis_metadata.md. MUST stay in sync with
    // Utilities/PbPbSampledLumi.h (year-combine cancellation).
    static std::vector<double> make_crossx_factors_pbpb_2023() {
        return {
            1./(0.05 * 7.8 * 1000. * 26.1428 * 1.17576 / 1000.),
            1./(0.05 * 7.8 * 1000. * 20.3241 * 1.17576 / 1000.),
            1./(0.1  * 7.8 * 1000. * 14.0502 * 1.17576 / 1000.),
            1./(0.1  * 7.8 * 1000. *  8.5074 * 1.17576 / 1000.),
            1./(0.2  * 7.8 * 1000. *  3.7733 * 1.17576 / 1000.),
            1./(0.3  * 7.8 * 1000. *  0.6716 * 1.17576 / 1000.)
        };
    }
    // PLACEHOLDER T_AA: the T_AA values below are the 2023 Glauber values
    // (data/centrality/TaaValues2023.txt in the IntNote repo) reused as a
    // placeholder -- official 2024 centrality/T_AA are not yet available. Only
    // the luminosity factor (0.85112 nb^-1, PbPb 2024 mu4 prescale-corrected) is
    // 2024-specific. Must be flagged as a 2023-T_AA placeholder in the internal
    // note. See IntNotes/analysis_metadata.md. (sigma_PbPb=7.8 b: see 2023 func note.)
    // L_int corrected 2026-06-19: 1.59663 -> 0.85112 nb^-1. The old value was
    // computed with a stale GRL that did not exclude bad runs before 489703; the
    // corrected GRL (physics_HI2024_50ns.xml, runs >=489703) gives Prescale
    // Corrected Total = 851.118101 ub^-1. The 2024 data skim already used the
    // correct GRL, so only the luminosity (not the event yield) was wrong. This
    // value MUST stay in sync with Utilities/PbPbSampledLumi.h (year-combine).
    static std::vector<double> make_crossx_factors_pbpb_2024() {
        return {
            1./(0.05 * 7.8 * 1000. * 26.1428 * 0.85112 / 1000.),
            1./(0.05 * 7.8 * 1000. * 20.3241 * 0.85112 / 1000.),
            1./(0.1  * 7.8 * 1000. * 14.0502 * 0.85112 / 1000.),
            1./(0.1  * 7.8 * 1000. *  8.5074 * 0.85112 / 1000.),
            1./(0.2  * 7.8 * 1000. *  3.7733 * 0.85112 / 1000.),
            1./(0.3  * 7.8 * 1000. *  0.6716 * 0.85112 / 1000.)
        };
    }
    // PLACEHOLDER T_AA: official 2025 centrality/T_AA are not yet available, so the
    // T_AA values below are the 2023 Glauber values (data/centrality/TaaValues2023.txt)
    // reused as a placeholder -- MUST be flagged as such in the internal note. The
    // luminosity factor (2.59933 nb^-1, PbPb 2025 mu4 prescale-corrected) IS the
    // 2025 value. See IntNotes/analysis_metadata.md. (sigma_PbPb=7.8 b: see 2023 func note.)
    static std::vector<double> make_crossx_factors_pbpb_2025() {
        return {
            1./(0.05 * 7.8 * 1000. * 26.1428 * 2.59933 / 1000.),
            1./(0.05 * 7.8 * 1000. * 20.3241 * 2.59933 / 1000.),
            1./(0.1  * 7.8 * 1000. * 14.0502 * 2.59933 / 1000.),
            1./(0.1  * 7.8 * 1000. *  8.5074 * 2.59933 / 1000.),
            1./(0.2  * 7.8 * 1000. *  3.7733 * 2.59933 / 1000.),
            1./(0.3  * 7.8 * 1000. *  0.6716 * 2.59933 / 1000.)
        };
    }
    // PLACEHOLDER T_AA: official 2026 centrality/T_AA are not yet available, so the
    // T_AA values below are the 2023 Glauber values (data/centrality/TaaValues2023.txt)
    // reused as a placeholder -- exactly as 2024 and 2025 do -- and MUST be flagged as
    // such in the internal note. The luminosity factor starts from the 2026
    // updated-GRL value 2.40869 nb^-1 (2026-10-12): Prescale-Corrected Total = 2408.69 ub^-1 from
    // IntNotes/data/luminosity/pbpb_2026/lumitable_pbpb_26_HLT_mu4.csv, regenerated from the
    // updated GRL physics_HI2026_50ns_noIBL_updated.xml (33 runs; bad runs 522384/522408 and
    // bad LBs of 522336 [344-521] / 522355 [>=448] excluded, same as PbPbEventSelConfig.h).
    // It replaces the full-GRL 2.62316 nb^-1 (35 runs, physics_HI2026_50ns_noIBL.xml).
    // D8 (2026-10-13, TEMPORARY): runs 522200 + 522041 also dropped (PbPbBadRuns(26)) ->
    // 2408.69 - 53.2021 ub^-1 = 2.35549 nb^-1 (31 runs).
    // See IntNotes/analysis_metadata.md. (sigma_PbPb=7.8 b: see 2023 func note.)
    // MUST stay in sync with Utilities/PbPbSampledLumi.h (year-combine cancellation).
    static constexpr double kLumiPbPb2026Nb = 2.35549;
    static std::vector<double> make_crossx_factors_pbpb_2026() {
        return {
            1./(0.05 * 7.8 * 1000. * 26.1428 * kLumiPbPb2026Nb / 1000.),
            1./(0.05 * 7.8 * 1000. * 20.3241 * kLumiPbPb2026Nb / 1000.),
            1./(0.1  * 7.8 * 1000. * 14.0502 * kLumiPbPb2026Nb / 1000.),
            1./(0.1  * 7.8 * 1000. *  8.5074 * kLumiPbPb2026Nb / 1000.),
            1./(0.2  * 7.8 * 1000. *  3.7733 * kLumiPbPb2026Nb / 1000.),
            1./(0.3  * 7.8 * 1000. *  0.6716 * kLumiPbPb2026Nb / 1000.)
        };
    }

    // -------- public class methods --------
     PbPbBaseClass(){
        BuildPbPbMaps();
     }
    ~ PbPbBaseClass(){}
	
};

template <class Derived>
void PbPbBaseClass<Derived>::BuildPbPbMaps(){
    // Building maps to map run year & ctr binning version to essential quantities/settings
    ctr_binning_map["default"] = PbPbCtrBinEdges("default");   // single source: Utilities/PbPbCentralityBins.h
    ctr_binning_map["include_upc"] = {0,5,10,20,30,50,100};

    ctr_binning_file_suffix_map["default"] = "";
    ctr_binning_file_suffix_map["include_upc"] = "_include_upc";
    
    ctr_rebin_scale_factor_map["default"] = {1,1,1,1,2,4};
    ctr_rebin_scale_factor_map["include_upc"] = {1,1,1,1,2,4};

    // 2015 + 2018 are combined --> use 2018 for Run2-combined crossx factors
    run_yr_and_ctrbin_version_to_crossx_factors_map[{18, "default"}] = make_crossx_factors_pbpb_run2();
    run_yr_and_ctrbin_version_to_crossx_factors_map[{23, "default"}] = make_crossx_factors_pbpb_2023();
    run_yr_and_ctrbin_version_to_crossx_factors_map[{24, "default"}] = make_crossx_factors_pbpb_2024();

    run_yr_and_ctrbin_version_to_crossx_factors_map[{25, "default"}]     = make_crossx_factors_pbpb_2025(); // 2025 lumi set; T_AA = 2023 placeholder until official
    run_yr_and_ctrbin_version_to_crossx_factors_map[{26, "default"}]     = make_crossx_factors_pbpb_2026(); // 2026 lumi = 2.35549 nb^-1 (updated-GRL lumitable minus D8 runs 522200/522041, 2026-10-13); T_AA = 2023 placeholder
    run_yr_and_ctrbin_version_to_crossx_factors_map[{18, "include_upc"}] = make_crossx_factors_pbpb_run2(); // WRONG!! 50-100% NEED TO BE CORRECTED
    run_yr_and_ctrbin_version_to_crossx_factors_map[{23, "include_upc"}] = make_crossx_factors_pbpb_2023(); // WRONG!! 50-100% NEED TO BE CORRECTED
    run_yr_and_ctrbin_version_to_crossx_factors_map[{24, "include_upc"}] = make_crossx_factors_pbpb_2024(); // WRONG!! 50-100% NEED TO BE CORRECTED
    run_yr_and_ctrbin_version_to_crossx_factors_map[{25, "include_upc"}] = make_crossx_factors_pbpb_2025(); // 2025 lumi set; T_AA = 2023 placeholder until official
    run_yr_and_ctrbin_version_to_crossx_factors_map[{26, "include_upc"}] = make_crossx_factors_pbpb_2026(); // 2026 lumi = 2.35549 nb^-1 (updated-GRL lumitable minus D8 runs 522200/522041, 2026-10-13); T_AA = 2023 placeholder

}

template <class Derived>
void PbPbBaseClass<Derived>::InitializePbPb(){
    // Initialize PbPb settings, assuming ctr_binning_version has been set by user
    
    // Run-year independent functionalities for Pb+Pb analyses 
    if (ctr_binning_version.empty() || 
        std::find(ctr_binning_versions_allowed.begin(), ctr_binning_versions_allowed.end(), ctr_binning_version) == ctr_binning_versions_allowed.end()){
        throw std::runtime_error("PbPbBaseClass::InitializePbPb: ctr_binning_version(" + ctr_binning_version + ") is NOT defined!");
    }

    ctr_bin_edges = ctr_binning_map[ctr_binning_version];

	ctr_suffix = ctr_binning_file_suffix_map[ctr_binning_version];
    ctr_rebin_scale_factors = ctr_rebin_scale_factor_map[ctr_binning_version];

    ctr_bin_edges_double = std::vector<double>(ctr_bin_edges.begin(), ctr_bin_edges.end());
    nCtrBins = ctr_bin_edges.size() - 1;

    for (int ictr = 0; ictr < nCtrBins; ictr++){
        int ctr_bin_low_edge = ctr_bin_edges.at(ictr);
        int ctr_bin_high_edge = ctr_bin_edges.at(ictr + 1);
        ctr_bins.push_back("_ctr" + std::to_string(ctr_bin_low_edge) + "_" + std::to_string(ctr_bin_high_edge));
    }
    
    // Optional: if Derived has an int-like member named run_year, set crossx factors & perform sanity checks
    if constexpr (requires (const Derived& d) { d.RunYear(); } &&
                  std::is_integral_v<std::remove_cvref_t<decltype(self().RunYear())>>) {

        const int ry = static_cast<int>(self().RunYear()) %2000;
        SetCrossxFactorsPbPbCtrBinned(ry, ctr_binning_version);
        SanityCheckPbPb();
    } else {
        std::cout   << "PbPbBaseClass::InitializePbPb: [WARNING] RunYear() not found in Derived; skipping crossx factors setting\n"
                    << "Crossx factors must be set manually by user!" << std::endl;
    }
}

template <class Derived>
void PbPbBaseClass<Derived>::SanityCheckPbPb(){
	if (crossx_factors_ctr_binned.size() != ctr_bin_edges.size() - 1){
        throw std::runtime_error("crossx_factors_ctr_binned MUST equal ctr_bin_edges size - 1");
    }
    if (ctr_rebin_scale_factors.size() != ctr_bin_edges.size() - 1){
        throw std::runtime_error("ctr_rebin_scale_factors MUST equal ctr_bin_edges size - 1");
    }
}

template <class Derived>
double PbPbBaseClass<Derived>::CalculateWeightForRAA(int centrality, double weight){
    for (int ictr = 0; ictr < nCtrBins; ictr++){

    	int ctr_bin_low_edge, ctr_bin_high_edge;
    	double crossx_factor;

    	try{
    		ctr_bin_low_edge = ctr_bin_edges.at(ictr);
			ctr_bin_high_edge = ctr_bin_edges.at(ictr + 1);
            crossx_factor = crossx_factors_ctr_binned.at(ictr);
        }catch (const std::out_of_range& e){
            std::cerr << "WARNING: out_of_range caught when accessing the " << ictr << "-th element of ctr_bin_edges and crossx_factors_ctr_binned elements" << std::endl;
            std::cerr << "ctr_bin_edges has size " << ctr_bin_edges.size() << std::endl;
            std::cerr << "crossx_factors_ctr_binned has size " << crossx_factors_ctr_binned.size() << std::endl;
            std::cerr << "Assigning ZERO weight to current event: will result in WRONG total crossx" << std::endl;
            return 0;
        }

        if (centrality >= ctr_bin_low_edge && centrality < ctr_bin_high_edge){
        	return weight * crossx_factor;
        }
    }
    return 0.; // assign weight = 0 to event if out of centrality-range of intere
}

template <class Derived>
void PbPbBaseClass<Derived>::SetCrossxFactorsPbPbCtrBinned(int run_yr, const std::string& ctr_binning_v){
    using Key = std::pair<int, std::string>;
    Key key{run_yr, ctr_binning_v};

    auto it = run_yr_and_ctrbin_version_to_crossx_factors_map.find(key);

    if (it != run_yr_and_ctrbin_version_to_crossx_factors_map.end()) {
        crossx_factors_ctr_binned = it->second;
        // N_events correction (user 2026-11-13): the factor is 1/(f*sigma*T_AA*L), i.e. N_evt = f*sigma*L counts the
        // events the 5-cut event selection removes (L is the recorded luminosity).  N_evt^sel = N_evt * S_bin ->
        // factor / S_bin, per run year and centrality bin (Utilities/PbPbPileupSurvival.h).  Run 2 (15/18) is NOT
        // corrected; "include_upc" (50-100 %, already flagged WRONG above) is NOT corrected (no survival there).
        if (run_yr > 20 && ctr_binning_v == "default") {
            const std::vector<double> S = PbPbPileupSurvival(run_yr, ctr_bin_edges);
            if (S.size() != crossx_factors_ctr_binned.size())
                throw std::runtime_error("SetCrossxFactorsPbPbCtrBinned: survival / crossx-factor size mismatch");
            for (size_t i = 0; i < S.size(); ++i) crossx_factors_ctr_binned[i] /= S[i];
        } else if (run_yr > 20) {
            std::cerr << "WARNING: Pb+Pb pileup-survival N_events correction NOT applied for ctr binning '"
                      << ctr_binning_v << "'" << std::endl;
        }
    }else{
        // Throw, never fall back to -1.  SanityCheckPbPb only checks the SIZE of this
        // vector, so a vector of -1 passed every check and produced NEGATIVE cross
        // sections from a warning that is trivial to miss in a long log.  A year with
        // no registered crossx factors is a configuration error, not a fallback case.
        throw std::runtime_error(
            "PbPbBaseClass::SetCrossxFactorsPbPbCtrBinned: no cross-section factors "
            "registered for run_yr=" + std::to_string(run_yr) +
            ", ctr_binning_v=\"" + ctr_binning_v + "\". Register them in "
            "BuildPbPbMaps() via make_crossx_factors_pbpb_<yr>(), and keep the "
            "luminosity in sync with Utilities/PbPbSampledLumi.h.");
    }
}


// (out-of-line static definitions removed: crossx_factors now use inline static in class body above)
