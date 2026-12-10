#include <TFile.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TSystem.h>
#include "AtlasStyle.C"   // ATLAS frame style (SetAtlasStyle); header AtlasStyle.h
#include <string>
#include <vector>
#include <iostream>
#include <cmath>
#include "MuonObjectsParamsAndHelpers/DatasetTriggerMap.h"
#include "Utilities/PbPbSampledLumi.h"
#include "MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "Utilities/PairEtaPanelBins.h"   // coarse pair-eta panels (crossx binning) + alignment guard
#include <TLine.h>
#include <TGraphErrors.h>
#include <TArrow.h>
#include <TPad.h>
#include <stdexcept>
#include <algorithm>

class RAAPlotting{
private:

	std::string pp_infile;
	std::string pbpb_infile;
	std::vector<std::string> pbpb_infiles; // if non-empty: combine these PbPb-year RDF files (luminosity-weighted, per HF R_AA note Eq.3)
	std::vector<double>      pbpb_lumis;   // per-year HLT_mu4 sampled lumi [nb^-1], parallel to pbpb_infiles (weights for the combine)
	// Cluster data area. Inputs are the RDFBasedHistFilling crossx outputs
	// (histograms_real_pairs_*), now reco+trig efficiency corrected.
	std::string base_dir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
	std::string out_dir;
	std::string run_year_trigger_suffix;
	std::string legend_pbpb_label;
	std::string legend_pp_label;

	// x: pair pt; y: pair eta; z: centrality
    std::string h3d_name_ss = "h3d_ss_crossx_w_signal_cuts_vs_centr_vs_pair_eta_vs_pair_pt";
    std::string h3d_name_op = "h3d_op_crossx_w_signal_cuts_vs_centr_vs_pair_eta_vs_pair_pt";

    std::string h2d_name    = "h2d_crossx_pair_pt_pair_eta_binned_w_signal_cuts";    // pp OS
    std::string h2d_name_ss = "h2d_ss_crossx_pair_pt_pair_eta_binned_w_signal_cuts"; // pp SS (combinatorial)

	int nctr_bins = 6;
	std::vector<std::vector<int>> ctr_rebins = {{1},{2},{3},{4},{5},{6}};
	std::vector<Color_t> ctr_colors = {kBlack, kBlue, kRed, kGreen+2, kMagenta, kOrange+2};
	std::vector<std::string> ctr_labels = {"Centrality: 0-5%", "Centrality: 5-10%", "Centrality: 10-20%", "Centrality: 20-30%", "Centrality: 30-50%", "Centrality: 50-80%"};
	
	// Group the FINE crossx pair-pT axis into 3 physics ranges covering EVERY bin.
	// DERIVED from ParamsSet, never retyped (.claude/CLAUDE.md Binnings rule 1). Until
	// 2026-09-08 this was a hardcoded 15-bin map with retyped edges
	// {8,10,11,14,16,20,24,28,34,41,49,58,70,84,100,120}; when the default crossx axis moved to
	// ParamsSet::pT_bins_150 (16 log bins 9 -> 150 GeV, decision D5) that map silently DROPPED
	// bin 16 (the top pair-pT decade) from R_AA and mislabelled all three groups. The two guards
	// in RunPlotting() could not catch it: they compare pp against Pb+Pb, and both axes moved
	// together. Deriving the grouping removes the whole failure mode.
	// The split is made over the COARSE correction cells, not over raw fine bins, and then each
	// coarse cell is expanded into its fine bins. That way every R_AA group boundary is also a
	// `pair_pt_coarse_bins` edge, so each group is a whole number of the cells the efficiency
	// corrections were actually MEASURED in -- rather than cutting a correction cell in half.
	// This relies on the 2:1 nesting (coarse edge k == fine edge 2k), which is asserted here
	// rather than assumed: the `_pt_120` alternative axis does NOT nest.
	static std::vector<std::vector<int>> MakePairPtGroups(const std::vector<double>& fine,
	                                                      const std::vector<double>& coarse,
	                                                      int ngroups = 3) {
		const int nfine = static_cast<int>(fine.size()) - 1;
		const int ncoarse = static_cast<int>(coarse.size()) - 1;
		if (ncoarse <= 0 || nfine != 2 * ncoarse)
			throw std::runtime_error(Form(
				"RAA_plotting MakePairPtGroups: the fine axis (%d bins) is not a 2:1 refinement of "
				"the coarse one (%d bins). The R_AA pair-pT grouping is defined on the correction "
				"cells, so it needs that nesting -- check ParamsSet::pT_bins_150 vs "
				"pair_pt_coarse_bins.", nfine, ncoarse));
		for (int k = 0; k <= ncoarse; ++k)
			if (std::fabs(coarse.at(k) - fine.at(2 * k)) > 1e-9 * std::max(1.0, coarse.at(k)))
				throw std::runtime_error(Form(
					"RAA_plotting MakePairPtGroups: coarse edge %d (%.6f) is not fine edge %d "
					"(%.6f).", k, coarse.at(k), 2 * k, fine.at(2 * k)));
		// near-equal split of the COARSE cells; the remainder goes to the LOW groups, where the
		// spectrum is steepest and the finer grouping is worth more
		std::vector<std::vector<int>> groups(ngroups);
		const int base = ncoarse / ngroups, rem = ncoarse % ngroups;
		int c = 0;
		for (int g = 0; g < ngroups; ++g)
			for (int k = 0; k < base + (g < rem ? 1 : 0); ++k, ++c) {
				groups[g].push_back(2 * c + 1);   // the two fine bins of coarse cell c
				groups[g].push_back(2 * c + 2);
			}
		if (c != ncoarse)
			throw std::runtime_error(Form("RAA_plotting MakePairPtGroups: covered %d of %d coarse "
			                              "cells", c, ncoarse));
		return groups;
	}
	static std::vector<std::string> MakePairPtLabels(const std::vector<std::vector<int>>& groups,
	                                                 const std::vector<double>& edges) {
		std::vector<std::string> labels;
		for (const auto& g : groups)
			labels.push_back(Form("%.3g-%.3g GeV",
			                      edges.at(g.front() - 1), edges.at(g.back())));
		return labels;
	}
	ParamsSet raa_pms;
	std::vector<std::vector<int>> pair_pt_rebins =
		MakePairPtGroups(raa_pms.pT_bins_150, raa_pms.pair_pt_coarse_bins,
		                 static_cast<int>(raa_pms.pair_pt_coarse_bins.size()) - 1);   // one line per coarse (efficiency) cell; 2 subplots x 4
	std::vector<Color_t> pair_pt_colors = {kBlack, kBlue, kRed, kGreen+2, kMagenta, kOrange+7, kCyan+2, kGray+2};   // one colour per pair-pT bin
	std::vector<std::string> pair_pt_labels = MakePairPtLabels(pair_pt_rebins, raa_pms.pT_bins_150);

	// the rebins, colors & labels for the variable showing up as different lines
	std::vector<std::vector<int>> line_var_rebins;
	std::vector<Color_t> line_var_colors;
	std::vector<std::string> line_var_labels;

    TFile* infile_pp = nullptr;
    TFile* infile_pbpb = nullptr;

	TH2D* h2d_crossx_pp = nullptr;
	TH3D* h3d_crossx_pbpb_ss = nullptr;
	TH3D* h3d_crossx_pbpb_op = nullptr;

	TH1D* hcrossx_pp_proj;
	std::vector<double> pp_crossx_intgr_in_pair_pT_bin;
	std::vector<TH1D*> hcrossx_pbpb_proj_list;
	std::vector<TH1D*> h_RAA_list;

	std::string obs_suffix;
	std::string ytitle;

	int mode;
	int run_year_trigger_mode;
	int nBinsThresh = 5;
	int nSubplots = 1;

	void InputOutputPrepare();
	void ModePrepare();
	void HistRetrieve();
	void HistProject();
	void CheckPairPtAxisEdges(const TAxis* ax, const char* what) const;
	// mode 2: sum a fine eta^pair projection onto the coarse crossx panels (one bin per panel)
	TH1D* ToCoarseEtaPanels(const TH1D* h_fine, const std::string& name) const;
	// mode 4: R_AA vs pair pT in the coarse eta^pair panels, one PNG per centrality bin
	void PlotPairPtInEtaPanels();
	// mode 5: R_AA vs coarse eta^pair in each coarse pair-pT cell, one PNG per centrality bin
	void PlotPairEtaInPtPanels();
	const char* SignLabel() const { return subtract_ss ? "opposite sign #minus same sign" : "opposite sign only"; }
public:
	// false: OS only, no combinatorial SS subtraction on either pp or Pb+Pb (comparison set; written to
	// RAA/no_SS_subtraction/, labels say "opposite sign only")
	bool subtract_ss = true;
	double pt_mode_ymax_fixed = -1.; // >0: fixed y max for the mode-1 (R_AA vs pair pT) plot; markers above it may fall off-range
	bool use_same_y_axis_range_23_24 = false;
	// OPT-IN (version comparison, plot_raa_version_compr.cxx; crossx_raa_propagation_20261210.md): read these inputs instead of the
	// mode-6 defaults (Pb+Pb list positionally paired with the default year list, which must match in length), and/or compute
	// the R_AA without writing any PNG (compute_only). Defaults = unchanged behaviour.
	std::string pp_infile_override;
	std::vector<std::string> pbpb_infiles_override;
	bool compute_only = false;
	const std::vector<TH1D*>& RAAList() const { return h_RAA_list; }
	const std::vector<std::string>& LineLabels() const { return line_var_labels; }
	vector<vector<double>> ymax_pt_mode_23_24_common = {{0.92, 1.2}, {2.4, 3}}; // top dim: trigger; 2nd dim: ctr-based subplot

	RAAPlotting(int mode_in, int run_year_trigger_mode_in): mode(mode_in), run_year_trigger_mode(run_year_trigger_mode_in){}
	~RAAPlotting();
	void RunPlotting();
	void PrintInstructions();
};

RAAPlotting::~RAAPlotting(){
	// infile_pbpb stays null in the combined (multi-file) path — year files are
	// opened and closed inside HistRetrieve. Guard both.
	if (infile_pp)   { infile_pp->Close();   delete infile_pp; }
	if (infile_pbpb) { infile_pbpb->Close(); delete infile_pbpb; }
}

void RAAPlotting::InputOutputPrepare(){
	switch(run_year_trigger_mode){
	case 1: // Run2 PbPb + pp data
		pp_infile = base_dir + "pp_run2/pp_run2_single_b_ana_hists.root";
		pbpb_infile = base_dir + "pbpb_run2/pbpb_run2_single_b_ana_hists.root";
		run_year_trigger_suffix = "_pbpbrun2_pp17_2mu4";
		out_dir = base_dir + "pbpb_run2/plots/";
		legend_pbpb_label = "PbPb Run2 data, mu4_mu4noL1";
		legend_pp_label   = "pp 2017 data, 2mu4";
		break;
	case 2: // 2023 PbPb, 2024 pp mu4mu4noL1
		pp_infile = base_dir + "pp_2024/pp_2024_single_b_ana_hists_mu4_mu4noL1.root";
		pbpb_infile = base_dir + "pbpb_2023/pbpb_2023_single_b_ana_hists.root";
		run_year_trigger_suffix = "_pbpb23_pp24_mu4mu4noL1";
		out_dir = base_dir + "pbpb_2023/plots/";
		legend_pbpb_label = "PbPb 2023 data, " + DatasetTriggerMap::GetTriggerLabel(23, "PbPb");
		legend_pp_label   = "pp 2024 data, "   + DatasetTriggerMap::GetTriggerLabel(24, "pp");
		break;
	case 3: // 2023 PbPb, 2024 pp 2mu4
		pp_infile = base_dir + "pp_2024/pp_2024_single_b_ana_hists_2mu4.root";
		pbpb_infile = base_dir + "pbpb_2023/pbpb_2023_single_b_ana_hists.root";
		run_year_trigger_suffix = "_pbpb23_pp24_2mu4";
		out_dir = base_dir + "pbpb_2023/plots/";
		legend_pbpb_label = "PbPb 2023 data, " + DatasetTriggerMap::GetTriggerLabel(23, "PbPb");
		legend_pp_label   = "pp 2024 data, "   + DatasetTriggerMap::GetTriggerLabel(24, "pp_2mu4");
		break;
	case 4: // 2024 PbPb, 2024 pp mu4mu4noL1
		pp_infile = base_dir + "pp_2024/pp_2024_single_b_ana_hists_mu4_mu4noL1.root";
		pbpb_infile = base_dir + "pbpb_2024/pbpb_2024_single_b_ana_hists.root";
		run_year_trigger_suffix = "_pbpb24_pp24_mu4mu4noL1";
		out_dir = base_dir + "pbpb_2024/plots/";
		legend_pbpb_label = "PbPb 2024 data, " + DatasetTriggerMap::GetTriggerLabel(24, "PbPb");
		legend_pp_label   = "pp 2024 data, "   + DatasetTriggerMap::GetTriggerLabel(24, "pp");
		break;
	case 5: // 2024 PbPb, 2024 pp 2mu4
		pp_infile = base_dir + "pp_2024/pp_2024_single_b_ana_hists_2mu4.root";
		pbpb_infile = base_dir + "pbpb_2024/pbpb_2024_single_b_ana_hists.root";
		run_year_trigger_suffix = "_pbpb24_pp24_2mu4";
		out_dir = base_dir + "pbpb_2024/plots/";
		legend_pbpb_label = "PbPb 2024 data, " + DatasetTriggerMap::GetTriggerLabel(24, "PbPb");
		legend_pp_label   = "pp 2024 data, "   + DatasetTriggerMap::GetTriggerLabel(24, "pp_2mu4");
		break;
	case 6: { // Run 3: all Pb+Pb years combined (single_mu4) + pp 2024 (2mu4), from RDF crossx outputs
		// The year set is discovered, not typed.  Each candidate year is probed on disk;
		// a year whose crossx output does not exist yet is skipped with an [INFO] line,
		// and the output-file suffix and the legend are then BUILT FROM THE YEARS THAT
		// ACTUALLY CONTRIBUTED -- so the figure can never claim a year it did not use,
		// and a year that is still being produced does not make the whole R_AA set
		// unproducible.  Same pattern as plot_single_b_crossx_pbpb.cxx.
		// pbpb_infiles and pbpb_lumis stay POSITIONALLY PAIRED by construction here
		// (both are appended in the same iteration); the size guard in HistRetrieve
		// enforces it for any other caller.
		pp_infile   = base_dir + "pp_2024/histograms_real_pairs_pp_2024_2mu4_nominal.root";

		pbpb_infiles.clear();
		pbpb_lumis.clear();
		std::string yrs_suffix, yrs_label;
		for (int yr : {23, 24, 25, 26}) {
			const std::string ys = std::to_string(yr);
			const std::string path = base_dir + "pbpb_20" + ys +
			                         "/histograms_real_pairs_pbpb_20" + ys +
			                         "_single_mu4_no_trg_plots_nominal.root";
			if (gSystem->AccessPathName(path.c_str())) {
				std::cout << "[INFO] RAA_plotting: no crossx output for PbPb 20" << ys
				          << " -- skipping (" << path << ")" << std::endl;
				continue;
			}
			pbpb_infiles.push_back(path);
			pbpb_lumis.push_back(PbPbMu4SampledLumiNb(yr));
			// Build the suffix so that the 23/24/25 set reproduces the historical
			// name "_pbpb23_24_25_combined_pp24_2mu4" EXACTLY -- no separator before
			// the first year -- otherwise every existing R_AA PNG is orphaned.
			yrs_suffix += (yrs_suffix.empty() ? "" : "_") + ys;
			yrs_label  += (yrs_label.empty() ? "" : "+") + ("20" + ys);
		}
		if (pbpb_infiles.empty())
			throw std::runtime_error("RAA_plotting mode 6: no Pb+Pb crossx outputs found for any year.");

		run_year_trigger_suffix = "_pbpb" + yrs_suffix + "_combined_pp24_2mu4";
		std::cout << "[INFO] RAA_plotting: combining " << pbpb_infiles.size()
		          << " Pb+Pb year(s) -> " << run_year_trigger_suffix << std::endl;
		out_dir = base_dir + "plots/single_b_analysis/RAA/";
		if (!subtract_ss) out_dir += "no_SS_subtraction/";
		legend_pbpb_label = "Pb+Pb " + yrs_label + ", HLT_mu4";
		legend_pp_label   = "pp 2024, HLT_2mu4";
		break;
	}

	default:
		std::cout << "Run year + trigger mode must be in range 1-6! Either not set or out of range!" << std::endl;
		throw std::exception();
	}
}


void RAAPlotting::ModePrepare(){
	if (mode == 1 || mode == 2 || mode == 4 || mode == 5){ // var1 (rebinned) = centrality
		line_var_rebins = ctr_rebins;
		line_var_colors = ctr_colors;
		line_var_labels = ctr_labels;
	}else{ // mode == 3: var1 (rebinned) = pair pT
		line_var_rebins = pair_pt_rebins;
		line_var_colors = pair_pt_colors;
		line_var_labels = pair_pt_labels;
	}

	switch (mode){
	case 1:
		obs_suffix = "pair_pt";
		ytitle = "RAA";
		break;
	case 2:
		obs_suffix = "pair_eta";
		ytitle = "RAA";
		break;
	case 3:
		obs_suffix = "ctr";
		ytitle = "RAA";
		break;
	case 4:
		obs_suffix = "pair_pt_in_eta_subplots";
		ytitle = "RAA";
		out_dir += obs_suffix + "/";   // one subdirectory per subplot set (6 centrality PNGs each)
		break;
	case 5:
		obs_suffix = "pair_eta_in_pair_pt_subplots";
		ytitle = "RAA";
		out_dir += obs_suffix + "/";
		break;
	default:
		throw std::runtime_error("INVALID MODE: mode must be 1, 2, 3, 4 or 5!");
	}
}

void RAAPlotting::HistRetrieve(){

    // ---- pp cross-section: OS - SS (combinatorial subtraction, analysis_overview §4a) ----
    infile_pp = TFile::Open(pp_infile.c_str());
    if (!infile_pp || infile_pp->IsZombie()) {
        std::cerr << "Error opening pp file: " << pp_infile << std::endl;
        throw std::exception();
    }
    TH2D* h2d_pp_os = dynamic_cast<TH2D*>(infile_pp->Get(h2d_name.c_str()));
    if (!h2d_pp_os) { std::cerr << "Error getting pp TH2D " << h2d_name << std::endl; throw std::exception(); }
    h2d_crossx_pp = dynamic_cast<TH2D*>(h2d_pp_os->Clone("h2d_crossx_pp_osmss"));
    h2d_crossx_pp->SetDirectory(nullptr);
    TH2D* h2d_pp_ss = dynamic_cast<TH2D*>(infile_pp->Get(h2d_name_ss.c_str()));
    if (!subtract_ss) std::cout << "[INFO] RAA_plotting: NO SS subtraction (OS only)" << std::endl;
    else if (h2d_pp_ss) h2d_crossx_pp->Add(h2d_pp_ss, -1.);
    else std::cerr << "WARNING: pp SS hist " << h2d_name_ss
                   << " missing -> OS-only pp (no combinatorial subtraction)" << std::endl;

    // ---- PbPb yield: LUMINOSITY-WEIGHTED combine over year files, then OS - SS ----
    // combined = Sum_y(L_y * h_y) / Sum_y(L_y)  (HF R_AA note HION-2019-58 §4.1 Eq.3).
    // Each h_y is already crossx_factor-weighted (~1/L_y), so L_y*h_y recovers the
    // year-independent (counts * K) and the result is the correct ΣN/(...·ΣL).
    std::vector<std::string> pbpb_files = pbpb_infiles.empty()
        ? std::vector<std::string>{pbpb_infile} : pbpb_infiles;
    // Legacy single-file modes (1-5) carry no pbpb_lumis and are weighted 1 (the single
    // year's normalization is already in its crossx factors).  But in a MULTI-file
    // combination a missing luminosity is a bug, not a default: it silently gave that year
    // weight 1.0 nb^-1 instead of its real L, biasing the combined result with no message.
    // Fail loudly instead.  (Loop-invariant -- checked once, before the loop.)
    if (pbpb_files.size() > 1 && pbpb_lumis.size() != pbpb_files.size()) {
        std::cerr << "RAAPlotting: " << pbpb_files.size() << " Pb+Pb input files but "
                  << pbpb_lumis.size() << " luminosities -- the two lists must be "
                     "positionally paired, one entry per year." << std::endl;
        throw std::runtime_error("RAAPlotting: pbpb_infiles / pbpb_lumis size mismatch");
    }
    bool any_pbpb_ss = false;
    double sumL = 0.;
    for (size_t iy = 0; iy < pbpb_files.size(); ++iy){
        const std::string& fpath = pbpb_files[iy];
        const double L = (iy < pbpb_lumis.size()) ? pbpb_lumis[iy] : 1.0; // legacy single-file -> weight 1
        TFile* f = TFile::Open(fpath.c_str());
        if (!f || f->IsZombie()) { std::cerr << "Error opening PbPb file: " << fpath << std::endl; throw std::exception(); }
        TH3D* op = dynamic_cast<TH3D*>(f->Get(h3d_name_op.c_str()));
        TH3D* ss = dynamic_cast<TH3D*>(f->Get(h3d_name_ss.c_str()));
        if (!op) { std::cerr << "Error getting TH3D " << h3d_name_op << " in " << fpath << std::endl; throw std::exception(); }
        if (!h3d_crossx_pbpb_op){
            h3d_crossx_pbpb_op = dynamic_cast<TH3D*>(op->Clone("h3d_op_comb"));
            h3d_crossx_pbpb_op->SetDirectory(nullptr);
            h3d_crossx_pbpb_op->Scale(L);
        } else h3d_crossx_pbpb_op->Add(op, L);
        if (ss){
            any_pbpb_ss = true;
            if (!h3d_crossx_pbpb_ss){
                h3d_crossx_pbpb_ss = dynamic_cast<TH3D*>(ss->Clone("h3d_ss_comb"));
                h3d_crossx_pbpb_ss->SetDirectory(nullptr);
                h3d_crossx_pbpb_ss->Scale(L);
            } else h3d_crossx_pbpb_ss->Add(ss, L);
        }
        sumL += L;
        f->Close(); delete f;
    }
    if (sumL > 0.){
        h3d_crossx_pbpb_op->Scale(1.0 / sumL);
        if (h3d_crossx_pbpb_ss) h3d_crossx_pbpb_ss->Scale(1.0 / sumL);
    }
    if (!subtract_ss) {}
    else if (any_pbpb_ss && h3d_crossx_pbpb_ss) h3d_crossx_pbpb_op->Add(h3d_crossx_pbpb_ss, -1.);
    else std::cerr << "WARNING: PbPb SS hist " << h3d_name_ss
                   << " missing -> OS-only PbPb (no combinatorial subtraction)" << std::endl;
}


// Identify the pair-pT axis by its EDGES against ParamsSet::pT_bins_150. Bin counts are not
// distinguishing here -- pT_bins_120 has the same 16 -- and the two axes share their low edge (9),
// so only the interior edges separate them. Tolerance is RELATIVE: the edges span 9 -> 150, and an
// absolute epsilon that is sane at 9 is meaningless at 150.
void RAAPlotting::CheckPairPtAxisEdges(const TAxis* ax, const char* what) const {
	const auto& want = raa_pms.pT_bins_150;
	if (!ax) return;
	if (ax->GetNbins() != (int)want.size() - 1)
		throw std::runtime_error(Form(
			"RAA_plotting mode 3: %s has %d bins, ParamsSet::pT_bins_150 has %d.",
			what, ax->GetNbins(), (int)want.size() - 1));
	for (int i = 0; i <= ax->GetNbins(); ++i){
		const double got = ax->GetBinLowEdge(i + 1);   // GetBinLowEdge(nbins+1) is the upper edge
		const double exp = want.at(i);
		if (std::fabs(got - exp) > 1e-6 * std::fabs(exp))
			throw std::runtime_error(Form(
				"RAA_plotting mode 3: %s edge %d is %.6g but ParamsSet::pT_bins_150 says %.6g. "
				"The input was filled on a DIFFERENT pair-pT axis (pT_bins_120 has the same bin "
				"count, so the count test cannot see this) -- refill it, do not reinterpret it.",
				what, i, got, exp));
	}
}

void RAAPlotting::HistProject(){
    if (mode == 4 || mode == 5) return;   // projected per panel inside PlotPairPtInEtaPanels() / PlotPairEtaInPtPanels()
    if (mode == 1 || mode == 3){
		hcrossx_pp_proj = h2d_crossx_pp->ProjectionX("h_pp_crossx_pair_pt");
    }else{ // mode == 2: RAA vs pair eta
		// The crossx eta^pair binning: the 48 fine bins summed onto the coarse panels
		// (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap), exactly as the crossx
		// pT-in-eta panels are formed (user 2026-10-13: R_AA uses the crossx binning).
		TH1D* h_fine = h2d_crossx_pp->ProjectionY("h_pp_crossx_pair_eta_fine", 0, -1, "e");
		hcrossx_pp_proj = ToCoarseEtaPanels(h_fine, "h_pp_crossx_pair_eta");
		delete h_fine;
    }
	
	hcrossx_pp_proj->Scale(1.,"width");

	// The pair-pT grouping is derived from ParamsSet, but the HISTOGRAM comes off disk and may
	// have been filled on an older axis. Assert the grouping actually tiles it, so a stale input
	// throws instead of silently dropping the bins the groups do not reach (which is exactly what
	// the retired hardcoded 15-bin map did once the axis moved to 16 bins).
	if (mode == 3){
		int covered = 0, maxbin = 0;
		for (const auto& g : line_var_rebins)
			for (int b : g){ ++covered; maxbin = std::max(maxbin, b); }
		if (covered != hcrossx_pp_proj->GetNbinsX() || maxbin != hcrossx_pp_proj->GetNbinsX())
			throw std::runtime_error(Form(
				"RAA_plotting mode 3: the pair-pT grouping covers %d bins (highest index %d) but "
				"the pp crossx histogram has %d bins. The input was filled on a different "
				"pair-pT axis than ParamsSet::pT_bins_150 -- refill it, do not reinterpret it.",
				covered, maxbin, hcrossx_pp_proj->GetNbinsX()));

		// A bin COUNT does not identify the axis. `pT_bins_120` is ALSO 16 bins (9 -> 120), so a
		// histogram filled on the opt-in alternative view passes the count test and is then drawn
		// with the 9-25.8 / 25.8-74.2 / 74.2-150 GeV labels while its real group edges are
		// ~9-19.9 / 19.9-44.1 / 44.1-120 -- a wrong published figure with no error. Compare the
		// EDGES, which is the only thing that identifies the binning.
		CheckPairPtAxisEdges(hcrossx_pp_proj->GetXaxis(), "pp crossx projection");
		if (h3d_crossx_pbpb_op) CheckPairPtAxisEdges(h3d_crossx_pbpb_op->GetXaxis(), "Pb+Pb crossx TH3 (OS) x-axis");
		if (h3d_crossx_pbpb_ss) CheckPairPtAxisEdges(h3d_crossx_pbpb_ss->GetXaxis(), "Pb+Pb crossx TH3 (SS) x-axis");
	}

	pp_crossx_intgr_in_pair_pT_bin.clear();

    for (int ibin = 0; ibin < line_var_rebins.size(); ibin++){
    	auto line_bins_cur_rebin = line_var_rebins.at(ibin);
    	int bin_num_first = line_bins_cur_rebin.at(0);
    	int bin_num_last  = line_bins_cur_rebin.at(line_bins_cur_rebin.size()-1);
    	TH1D* h_proj;
    	switch (mode){
    	case 1:
    		// project x-axis (pair pT) over rebinned z bin (ctr); sum over y axis (pair eta)
    		h_proj = h3d_crossx_pbpb_op->ProjectionX(Form("h_proj_bin%d", ibin),0,-1,bin_num_first,bin_num_last);
	    	h_proj->Scale(1.,"width");
    		hcrossx_pbpb_proj_list.push_back(h_proj);
    		break;
    	case 2:
    		// project y-axis (pair eta) over rebinned z bin (ctr); sum over x axis (pair pT)
    		{
    			TH1D* h_fine = h3d_crossx_pbpb_op->ProjectionY(Form("h_proj_fine_bin%d", ibin),0,-1,bin_num_first,bin_num_last,"e");
    			h_proj = ToCoarseEtaPanels(h_fine, Form("h_proj_bin%d", ibin));   // same coarse panels as pp
    			delete h_fine;
    		}
	    	h_proj->Scale(1.,"width"); 
    		hcrossx_pbpb_proj_list.push_back(h_proj);
    		break;
    	case 3:
    		// project z-axis (ctr) over rebinned x bin (pair pT); sum over x axis (pair eta)
    		h_proj = h3d_crossx_pbpb_op->ProjectionZ(Form("h_proj_bin%d", ibin),bin_num_first,bin_num_last,0,-1);
    		// divide by the pair-pT rebinned bin width
	    	// h_proj->Scale(1./(hcrossx_pp_proj->GetBinLowEdge(bin_num_last + 1) - hcrossx_pp_proj->GetBinLowEdge(bin_num_first)));
    		hcrossx_pbpb_proj_list.push_back(h_proj);

    		// integrate over pp crossx in pp_crossx_intgr_in_pair_pT_bin
			pp_crossx_intgr_in_pair_pT_bin.push_back(hcrossx_pp_proj->Integral(bin_num_first,bin_num_last,"width"));
    		break;
    	}
    }
}


TH1D* RAAPlotting::ToCoarseEtaPanels(const TH1D* h_fine, const std::string& name) const {
	static const CommonEffcyConfig cfg{};
	const auto& panels = cfg.pair_eta_proj_ranges_coarse_incl_gap;
	PairEtaPanels::CheckPanelsMatchFiducialCut();
	std::vector<double> edges{panels.front().first};
	for (const auto& p : panels) edges.push_back(p.second);
	TH1D* h = new TH1D(name.c_str(), "", (int)edges.size() - 1, edges.data());
	h->SetDirectory(nullptr);
	h->Sumw2();
	for (size_t i = 0; i < panels.size(); ++i) {
		const auto b = PairEtaPanels::Bins(h_fine->GetXaxis(), panels[i], "RAA_plotting (coarse eta^pair)");
		double err = 0.;
		const double v = h_fine->IntegralAndError(b.first, b.second, err);
		h->SetBinContent((int)i + 1, v);
		h->SetBinError((int)i + 1, err);
	}
	return h;
}

// R_AA vs pair pT on the crossx pair-pT axis (ParamsSet::pT_bins_150, 16 bins) in each coarse
// eta^pair panel (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap) -- the SAME cells as the
// crossx pT-in-eta^pair subplots (user 2026-10-13). pp (OS-SS) and Pb+Pb (OS-SS, luminosity-combined)
// are projected over the IDENTICAL eta bin range of each panel (PairEtaPanels::Bins guards that the
// panel edges are bin edges of both axes). One PNG per centrality bin.
void RAAPlotting::PlotPairPtInEtaPanels(){
	static const CommonEffcyConfig cfg{};
	const auto& panels = cfg.pair_eta_proj_ranges_coarse_incl_gap;
	PairEtaPanels::CheckPanelsMatchFiducialCut();
	const int npan = (int)panels.size();
	// grid: nrow >= ncol, nrow ~ sqrt(N)
	int ncol = (int)std::floor(std::sqrt((double)npan));
	if (ncol < 1) ncol = 1;
	int nrow = (npan + ncol - 1) / ncol;
	CheckPairPtAxisEdges(h2d_crossx_pp->GetXaxis(), "pp crossx TH2 x-axis");
	CheckPairPtAxisEdges(h3d_crossx_pbpb_op->GetXaxis(), "Pb+Pb crossx TH3 (OS-SS) x-axis");

	for (size_t ic = 0; ic < line_var_rebins.size(); ++ic){
		const int z1 = line_var_rebins[ic].front(), z2 = line_var_rebins[ic].back();
		const int clo = ParamsSet::ctrbins.at(z1 - 1), chi = ParamsSet::ctrbins.at(z2);
		// R_AA per cell as a GRAPH so undefined cells (pp OS-SS <= 0) are explicitly NOT drawn, while a
		// zero / negative Pb+Pb OS-SS over a positive pp IS drawn (it is information).
		std::vector<TGraphErrors*> gr(npan, nullptr);
		std::vector<TH1D*> frame(npan, nullptr);
		double ymax_prec = 0., ymin_draw = 0.;
		for (int ip = 0; ip < npan; ++ip){
			const auto bpp = PairEtaPanels::Bins(h2d_crossx_pp->GetYaxis(), panels[ip], "RAA_plotting mode 4 (pp)");
			const auto bpb = PairEtaPanels::Bins(h3d_crossx_pbpb_op->GetYaxis(), panels[ip], "RAA_plotting mode 4 (Pb+Pb)");
			TH1D* hpp = h2d_crossx_pp->ProjectionX(Form("hpp_c%zu_e%d", ic, ip), bpp.first, bpp.second, "e");
			TH1D* hpb = h3d_crossx_pbpb_op->ProjectionX(Form("hpb_c%zu_e%d", ic, ip), bpb.first, bpb.second, z1, z2, "e");
			hpp->Scale(1., "width");
			hpb->Scale(1., "width");
			TGraphErrors* g = new TGraphErrors();
			for (int ib = 1; ib <= hpb->GetNbinsX(); ++ib){
				const double a = hpb->GetBinContent(ib), ea = hpb->GetBinError(ib);
				const double b = hpp->GetBinContent(ib), eb = hpp->GetBinError(ib);
				if (!(b > 0.)) continue;   // pp OS-SS <= 0: R_AA undefined in this cell
				if (a == 0. && ea == 0.) continue;   // no Pb+Pb pair at all (OS = SS = 0): no information, not R_AA = 0
				const double r = a / b;
				const double er = std::sqrt(ea * ea / (b * b) + (r * r) * (eb * eb) / (b * b));
				const int n = g->GetN();
				g->SetPoint(n, hpb->GetXaxis()->GetBinCenter(ib), r);
				g->SetPointError(n, 0.5 * hpb->GetXaxis()->GetBinWidth(ib), er);
				if (er < 0.5 * std::fabs(r)) ymax_prec = std::max(ymax_prec, r + er);   // well-measured cells set the range
				ymin_draw = std::min(ymin_draw, r);
			}
			frame[ip] = (TH1D*)hpb->Clone(Form("hframe_c%zu_e%d", ic, ip));
			frame[ip]->SetDirectory(nullptr);
			frame[ip]->Reset();
			delete hpp; delete hpb;
			gr[ip] = g;
		}
		const double yhi = std::max(1.2, 1.6 * ymax_prec);   // linear R_AA; headroom for the panel label
		const double ylo = (ymin_draw < 0.) ? -0.3 * yhi : 0.;  // show negative OS-SS fluctuations when present
		// All labels go in a HEADER STRIP above the panel grid, outside every data frame: off-scale
		// points and large high-pT error bars can land in any panel corner (review-plot 2026-10-13).
		const double kHeadFrac = 0.13;
		TCanvas* c = new TCanvas(Form("c_raa_pt_eta_%zu", ic), "", 450 * ncol, (int)(350 * nrow / (1. - kHeadFrac)));
		c->cd();
		TPad* head = new TPad(Form("head_%zu", ic), "", 0., 1. - kHeadFrac, 1., 1.);
		TPad* grid = new TPad(Form("grid_%zu", ic), "", 0., 0., 1., 1. - kHeadFrac);
		head->Draw(); grid->Draw();
		head->cd();
		{
			TLatex a; a.SetNDC();
			a.SetTextFont(72); a.SetTextSize(0.24); a.DrawLatex(0.02, 0.62, "ATLAS");
			a.SetTextFont(42); a.DrawLatex(0.112, 0.62, "Internal");
			TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.17);
			t.DrawLatex(0.24, 0.70, Form("%s, centrality %d-%d%%;   %s", legend_pbpb_label.c_str(), clo, chi, legend_pp_label.c_str()));
			t.DrawLatex(0.24, 0.42, Form("m_{#mu#mu} #in (1.08, 2.9) GeV,  p_{T}^{pair} > %g GeV,  %s,  tight WP",
			                             ParamsSet::signal_pair_pt_min, SignLabel()));
			t.DrawLatex(0.24, 0.14, "T_{AA}: PLACEHOLDER");
		}
		grid->Divide(ncol, nrow);
		for (int ip = 0; ip < npan; ++ip){
			grid->cd(ip + 1);
			gPad->SetLogx();   // pT_bins_150 is log-binned (as in the crossx panels)
			gPad->SetLeftMargin(0.16);
			gPad->SetBottomMargin(0.18);
			gPad->SetRightMargin(0.04);
			TH1D* h = frame[ip];
			h->SetStats(0);
			h->SetTitle("");
			h->GetYaxis()->SetRangeUser(ylo, yhi);
			h->GetXaxis()->SetTitle("p_{T}^{pair} [GeV]");
			h->GetYaxis()->SetTitle("R_{AA}");
			h->GetXaxis()->SetTitleSize(0.06); h->GetYaxis()->SetTitleSize(0.06);
			h->GetXaxis()->SetLabelSize(0.05); h->GetYaxis()->SetLabelSize(0.05);
			h->GetXaxis()->SetTitleOffset(1.15);
			h->GetXaxis()->SetMoreLogLabels();
			h->Draw("AXIS");
			TLine* one = new TLine(h->GetXaxis()->GetXmin(), 1., h->GetXaxis()->GetXmax(), 1.);
			one->SetLineStyle(2); one->SetLineColor(kGray + 2);
			one->Draw();
			if (ylo < 0.) { TLine* zero = new TLine(h->GetXaxis()->GetXmin(), 0., h->GetXaxis()->GetXmax(), 0.); zero->SetLineColor(kGray); zero->Draw(); }
			TGraphErrors* g = gr[ip];
			g->SetLineColor(line_var_colors.at(ic));
			g->SetMarkerColor(line_var_colors.at(ic));
			g->SetMarkerStyle(20);
			g->SetMarkerSize(0.9);
			g->SetLineWidth(2);
			g->Draw("P same");
			// off-scale points: an arrow at the frame edge, pointing out
			for (int k = 0; k < g->GetN(); ++k){
				const double x = g->GetX()[k], y = g->GetY()[k];
				if (y <= yhi && y >= ylo) continue;
				const bool up = y > yhi;
				const double y0 = up ? yhi - 0.12 * (yhi - ylo) : ylo + 0.12 * (yhi - ylo);
				const double y1 = up ? yhi - 0.01 * (yhi - ylo) : ylo + 0.01 * (yhi - ylo);
				TArrow* ar = new TArrow(x, y0, x, y1, 0.012, "|>");
				ar->SetLineColor(line_var_colors.at(ic)); ar->SetFillColor(line_var_colors.at(ic)); ar->SetLineWidth(2);
				ar->Draw();
			}
			TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.055);
			t.DrawLatex(0.20, 0.84, Form("%.1f < #eta^{pair} < %.1f", panels[ip].first, panels[ip].second));
		}
		const std::string out = out_dir + "raa_" + obs_suffix + Form("_ctr%d_%d", clo, chi) + run_year_trigger_suffix + ".png";
		c->SaveAs(out.c_str());
		delete c;
	}
}

// R_AA vs eta^pair on the coarse crossx panels (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap) in
// each coarse pair-pT cell (ParamsSet::pair_pt_coarse_bins = 2:1 groups of pT_bins_150, see MakePairPtGroups)
// -- i.e. the mode-2 plot restricted to one pair-pT cell per subplot. One PNG per centrality bin, a fixed
// R_AA range 0-1.5 in every panel (user 2026-10-19), off-scale points marked by an arrow at the frame edge.
// Built to see whether the eta^pair W-shape of R_AA depends on pair pT (pair_eta_w_shape_reco_eff_closure.md).
// pp and Pb+Pb are projected over the IDENTICAL fine pT bins and the IDENTICAL eta bin range of each panel.
void RAAPlotting::PlotPairEtaInPtPanels(){
	CheckPairPtAxisEdges(h2d_crossx_pp->GetXaxis(), "pp crossx TH2 x-axis");
	CheckPairPtAxisEdges(h3d_crossx_pbpb_op->GetXaxis(), "Pb+Pb crossx TH3 (OS-SS) x-axis");
	const int npan = (int)pair_pt_rebins.size();   // one subplot per coarse pair-pT cell
	int ncol = (int)std::floor(std::sqrt((double)npan));   // grid: nrow >= ncol, nrow ~ sqrt(N)
	if (ncol < 1) ncol = 1;
	const int nrow = (npan + ncol - 1) / ncol;
	const double ylo = 0., yhi = 1.5;   // fixed R_AA range, all panels (user 2026-10-19)

	for (size_t ic = 0; ic < line_var_rebins.size(); ++ic){
		const int z1 = line_var_rebins[ic].front(), z2 = line_var_rebins[ic].back();
		const int clo = ParamsSet::ctrbins.at(z1 - 1), chi = ParamsSet::ctrbins.at(z2);
		std::vector<TGraphErrors*> gr(npan, nullptr);
		TH1D* frame = nullptr;
		for (int ip = 0; ip < npan; ++ip){
			const int x1 = pair_pt_rebins[ip].front(), x2 = pair_pt_rebins[ip].back();
			TH1D* hpp_f = h2d_crossx_pp->ProjectionY(Form("hppf_c%zu_p%d", ic, ip), x1, x2, "e");
			TH1D* hpp = ToCoarseEtaPanels(hpp_f, Form("hpp_c%zu_p%d", ic, ip));
			delete hpp_f;
			TH1D* hpb_f = h3d_crossx_pbpb_op->ProjectionY(Form("hpbf_c%zu_p%d", ic, ip), x1, x2, z1, z2, "e");
			TH1D* hpb = ToCoarseEtaPanels(hpb_f, Form("hpb_c%zu_p%d", ic, ip));
			delete hpb_f;
			if (!frame) { frame = (TH1D*)hpp->Clone(Form("hframe_eta_in_pt_c%zu", ic)); frame->SetDirectory(nullptr); frame->Reset(); }
			TGraphErrors* g = new TGraphErrors();
			for (int ib = 1; ib <= hpb->GetNbinsX(); ++ib){
				const double a = hpb->GetBinContent(ib), ea = hpb->GetBinError(ib);
				const double b = hpp->GetBinContent(ib), eb = hpp->GetBinError(ib);
				if (!(b > 0.)) continue;              // pp OS-SS <= 0: R_AA undefined in this cell
				if (a == 0. && ea == 0.) continue;    // no Pb+Pb pair at all: no information
				const double r = a / b;               // same bins on both sides -> bin widths cancel
				const double er = std::sqrt(ea * ea / (b * b) + (r * r) * (eb * eb) / (b * b));
				const int n = g->GetN();
				g->SetPoint(n, hpb->GetXaxis()->GetBinCenter(ib), r);
				g->SetPointError(n, 0.5 * hpb->GetXaxis()->GetBinWidth(ib), er);
			}
			delete hpb; delete hpp;
			gr[ip] = g;
		}

		const double kHeadFrac = 0.10;
		TCanvas* c = new TCanvas(Form("c_raa_eta_in_pt_%zu", ic), "", 520 * ncol, (int)(330 * nrow / (1. - kHeadFrac)));
		c->cd();
		TPad* head = new TPad(Form("head_eta_in_pt_%zu", ic), "", 0., 1. - kHeadFrac, 1., 1.);
		TPad* grid = new TPad(Form("grid_eta_in_pt_%zu", ic), "", 0., 0., 1., 1. - kHeadFrac);
		head->Draw(); grid->Draw();
		head->cd();
		{
			TLatex a; a.SetNDC();
			a.SetTextFont(72); a.SetTextSize(0.17); a.DrawLatex(0.02, 0.62, "ATLAS");
			a.SetTextFont(42); a.DrawLatex(0.135, 0.62, "Internal");
			TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.13);
			t.DrawLatex(0.30, 0.70, Form("%s, centrality %d-%d%%;   %s", legend_pbpb_label.c_str(), clo, chi, legend_pp_label.c_str()));
			t.DrawLatex(0.30, 0.42, Form("m_{#mu#mu} #in (1.08, 2.9) GeV,  p_{T}^{pair} > %g GeV,  %s,  tight WP",
			                             ParamsSet::signal_pair_pt_min, SignLabel()));
			t.DrawLatex(0.30, 0.14, "T_{AA}: PLACEHOLDER");
		}
		grid->Divide(ncol, nrow);
		for (int ip = 0; ip < npan; ++ip){
			grid->cd(ip + 1);
			gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.17); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.06);
			TH1D* h = (TH1D*)frame->Clone(Form("hframe_c%zu_p%d", ic, ip));
			h->SetDirectory(nullptr); h->SetStats(0); h->SetTitle("");
			h->GetYaxis()->SetRangeUser(ylo, yhi);
			h->GetXaxis()->SetTitle("#eta^{pair}");
			h->GetYaxis()->SetTitle("R_{AA}");
			h->GetXaxis()->SetTitleSize(0.065); h->GetYaxis()->SetTitleSize(0.065);
			h->GetXaxis()->SetLabelSize(0.055); h->GetYaxis()->SetLabelSize(0.055);
			h->GetYaxis()->SetTitleOffset(0.95);
			h->Draw("AXIS");
			TLine* one = new TLine(h->GetXaxis()->GetXmin(), 1., h->GetXaxis()->GetXmax(), 1.);
			one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->Draw();
			TGraphErrors* g = gr[ip];
			g->SetLineColor(line_var_colors.at(ic)); g->SetMarkerColor(line_var_colors.at(ic));
			g->SetMarkerStyle(20); g->SetMarkerSize(0.9); g->SetLineWidth(2);
			g->Draw("P same");
			for (int k = 0; k < g->GetN(); ++k){   // off-scale points (incl. negative OS-SS): arrow at the frame edge
				const double x = g->GetX()[k], y = g->GetY()[k];
				if (y <= yhi && y >= ylo) continue;
				const bool up = y > yhi;
				const double y0 = up ? yhi - 0.12 * (yhi - ylo) : ylo + 0.12 * (yhi - ylo);
				const double y1 = up ? yhi - 0.01 * (yhi - ylo) : ylo + 0.01 * (yhi - ylo);
				TArrow* ar = new TArrow(x, y0, x, y1, 0.012, "|>");
				ar->SetLineColor(line_var_colors.at(ic)); ar->SetFillColor(line_var_colors.at(ic)); ar->SetLineWidth(2);
				ar->Draw();
			}
			TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.065);
			t.DrawLatex(0.18, 0.86, Form("p_{T}^{pair}: %s", pair_pt_labels.at(ip).c_str()));
		}
		const std::string out = out_dir + "raa_" + obs_suffix + Form("_ctr%d_%d", clo, chi) + run_year_trigger_suffix + ".png";
		c->SaveAs(out.c_str());
		delete c;
	}
}

void RAAPlotting::PrintInstructions(){
	std::cout << "Class RAAPlotting: runs RAA plotting with one of the 3 modes" << std::endl; 
	std::cout << "Mode 1: plots RAA vs pair pT in given centrality bins (integrate over pair eta)" << std::endl;
	std::cout << "Mode 2: plots RAA vs pair eta in given centrality bins (integrate over pair pT)" << std::endl;
	std::cout << "Mode 3: plots RAA vs centrality in given pair pT bins (integrate over pair eta)" << std::endl;
	std::cout << "For a given run year: if run year < 2020, use run2 pp + PbPb data" << std::endl;
	std::cout << "else, check that (run year) % 2000 == 23 or 24, and uses corresponding data" << std::endl;
}


void RAAPlotting::RunPlotting(){
	SetAtlasStyle();   // apply ATLAS frame style before any object is created
	InputOutputPrepare();
	if (!pp_infile_override.empty()) pp_infile = pp_infile_override;
	if (!pbpb_infiles_override.empty()) {
		if (pbpb_infiles_override.size() != pbpb_infiles.size())
			throw std::runtime_error("RAAPlotting: pbpb_infiles_override must list the same years as the default inputs");
		pbpb_infiles = pbpb_infiles_override;
	}
	ModePrepare();   // may append the mode-4/5 subdirectory to out_dir
	gSystem->mkdir(out_dir.c_str(), true); // ensure the (cluster) output dir exists
	HistRetrieve();
	HistProject();
	if (mode == 4) { PlotPairPtInEtaPanels(); return; }
	if (mode == 5) { PlotPairEtaInPtPanels(); return; }

	Int_t canvas_width = (line_var_rebins.size() > nBinsThresh)? 1200 : 700;
    TCanvas* c_raa = new TCanvas(Form("c_raa_%s", obs_suffix.c_str()), Form("c_raa_%s", obs_suffix.c_str()), canvas_width, 500);

    if (line_var_rebins.size() > nBinsThresh){
    	nSubplots = 2;
	    c_raa->Divide(2,1);
	}

	cout << "pp_crossx_intgr_in_pair_pT_bin content: " << std::endl;
	for (auto pp_intgr : pp_crossx_intgr_in_pair_pT_bin){
	 	cout << pp_intgr << ", ";
	}
	cout << endl;

	// mode 3: the highest pair-pT bin (106-150 GeV) is not drawn (user 2026-10-13: low-stat outlier);
	// the remaining bins split over the subplots, first subplot taking the extra one (4+3).
	const int nLines = (mode == 3) ? (int)line_var_rebins.size() - 1 : (int)line_var_rebins.size();
	const int nFirst = (nLines + nSubplots - 1) / nSubplots;
	std::vector<TH1D*> h_first_list; std::vector<double> ymax_list;

	for (int subplot = 1; subplot <= nSubplots; subplot++){
	    c_raa->cd(subplot);
	    const int line_begin = (subplot-1) * nFirst;
	    const int line_end   = (subplot == nSubplots) ? nLines : subplot * nFirst;

	    // Upper-centre, compact: with the y-headroom below, the legend clears the
	    // data bulk everywhere; placing it in x∈[0.30,0.70] also avoids the tall
	    // low-stat error bars at the extreme eta acceptance edges (far left/right).
	    // right of the ATLAS/Internal block (x <= ~0.40), so the two never overlap. Mode 1 (vs pT): the
	    // sparse high-pT points with large errors fill the upper right, so the legend goes under the
	    // ATLAS label on the LEFT, between the low-pT points (bottom) and the ATLAS block (top).
	    TLegend* l = (mode == 1) ? new TLegend(0.18,0.50,0.62,0.80) : new TLegend(0.42,0.62,0.92,0.90);

		l->SetBorderSize(0);
		l->SetFillStyle(0);
		l->SetTextFont(42);
		l->SetTextSize(0.030);
		l->SetMargin(0.2);
		l->SetTextColor(1);

		if (mode == 3) l->SetHeader("p_{T}^{pair}", "L");
		double ylim = 0.;

	    for (int iline = line_begin; iline < line_end; iline++){
			TH1D* hcrossx_pbpb_centr_cur_ctr = hcrossx_pbpb_proj_list.at(iline);
	    	TH1D* h_RAA_cur_bin = (TH1D*) hcrossx_pbpb_centr_cur_ctr->Clone("h_RAA_cur_bin");
			if (mode == 1 || mode == 2){
				// Index-wise ratio R_AA = PbPb / pp, done explicitly (not TH1::Divide)
				// because one axis is an explicit edge array and the other uniform, which
				// makes TH1::Divide warn even when the edges agree. Independent ratio error.
				//
				// THE AXES ARE NOT MATCHED BY CONSTRUCTION -- this used to say they were,
				// and for mode 2 that was FALSE. Pb+Pb USED TO book its pair-eta axis as a
				// retyped `make_unif_edges(44, -2.4, 2.4)` while pp booked
				// ParamsSet::N_PAIR_ETA_CROSSX_BINS = 48 over the same range, so an
				// index-wise ratio paired Pb+Pb bin `ib` with a pp bin covering a DIFFERENT
				// eta interval -- at ib = 44, Pb+Pb [2.291, 2.4] over pp [1.9, 2.0]: a
				// silently wrong final-results figure.
				// MIGRATED 2026-09-08 (D1): RDFBasedHistFillingPbPb.cxx now books
				// N_PAIR_ETA_CROSSX_BINS too, so the producers agree. The guard STAYS, and
				// this is not belt-and-braces: the Pb+Pb histograms ON DISK keep the retired
				// 44-bin axis until the Pb+Pb crossx refill completes, and R_AA must not be
				// formed until pp and Pb+Pb are both refilled on the shared region
				// (docs/tracking/mu_pt45_gap125_pairpt9_adoption.md, negative constraint 6).
				// Until then, on stale inputs: THROW.
				if (hcrossx_pbpb_centr_cur_ctr->GetNbinsX() != hcrossx_pp_proj->GetNbinsX())
					throw std::runtime_error(Form(
						"RAA_plotting mode %d: Pb+Pb has %d bins and pp has %d -- an "
						"index-wise R_AA would divide different %s intervals. Bring Pb+Pb "
						"onto ParamsSet::N_PAIR_ETA_CROSSX_BINS and rerun its crossx hist "
						"filling (signal_selection_change_impact.md).",
						mode, hcrossx_pbpb_centr_cur_ctr->GetNbinsX(),
						hcrossx_pp_proj->GetNbinsX(), (mode == 2 ? "eta^pair" : "pair pT")));
				if (std::fabs(hcrossx_pbpb_centr_cur_ctr->GetXaxis()->GetBinUpEdge(
				                  hcrossx_pbpb_centr_cur_ctr->GetNbinsX())
				            - hcrossx_pp_proj->GetXaxis()->GetBinUpEdge(
				                  hcrossx_pp_proj->GetNbinsX())) > 1e-6)
					throw std::runtime_error(Form(
						"RAA_plotting mode %d: the two axes end at different upper edges, "
						"Pb+Pb %.6f vs pp %.6f.", mode,
						hcrossx_pbpb_centr_cur_ctr->GetXaxis()->GetBinUpEdge(
							hcrossx_pbpb_centr_cur_ctr->GetNbinsX()),
						hcrossx_pp_proj->GetXaxis()->GetBinUpEdge(hcrossx_pp_proj->GetNbinsX())));
				for (int ib = 1; ib <= h_RAA_cur_bin->GetNbinsX(); ++ib){
					if (std::fabs(hcrossx_pbpb_centr_cur_ctr->GetXaxis()->GetBinLowEdge(ib)
					            - hcrossx_pp_proj->GetXaxis()->GetBinLowEdge(ib)) > 1e-6)
						throw std::runtime_error(Form(
							"RAA_plotting mode %d: bin %d low edge differs, Pb+Pb %.6f vs "
							"pp %.6f -- the two axes are not the same binning.",
							mode, ib, hcrossx_pbpb_centr_cur_ctr->GetXaxis()->GetBinLowEdge(ib),
							hcrossx_pp_proj->GetXaxis()->GetBinLowEdge(ib)));
					double a = hcrossx_pbpb_centr_cur_ctr->GetBinContent(ib), ea = hcrossx_pbpb_centr_cur_ctr->GetBinError(ib);
					double b = hcrossx_pp_proj->GetBinContent(ib),           eb = hcrossx_pp_proj->GetBinError(ib);
					double r = (b != 0.) ? a / b : 0.;
					double er = (a != 0. && b != 0.) ? r * std::sqrt((ea/a)*(ea/a) + (eb/b)*(eb/b)) : 0.;
					h_RAA_cur_bin->SetBinContent(ib, r);
					h_RAA_cur_bin->SetBinError(ib, er);
				}
			}else{
				// mode 3 (R_AA vs centrality): PbPb yield (ProjectionZ over a pair-pT
				// group) divided by the pp cross-section integrated over the SAME
				// pair-pT group (a per-line scalar). Iterate REAL bins 1..N (bin 0 is
				// underflow); the denominator is constant, so the error scales by 1/pp_int.
				const double pp_int = (iline < (int)pp_crossx_intgr_in_pair_pT_bin.size())
					? pp_crossx_intgr_in_pair_pT_bin.at(iline) : 0.;
				for (int ib = 1; ib <= h_RAA_cur_bin->GetNbinsX(); ++ib){
					double a  = h_RAA_cur_bin->GetBinContent(ib);
					double ea = h_RAA_cur_bin->GetBinError(ib);
					h_RAA_cur_bin->SetBinContent(ib, (pp_int != 0.) ? a / pp_int : 0.);
					h_RAA_cur_bin->SetBinError(ib,   (pp_int != 0.) ? ea / pp_int : 0.);
				}
			}
			h_RAA_cur_bin->SetLineColor(line_var_colors.at(iline));
			h_RAA_cur_bin->SetMarkerColor(line_var_colors.at(iline));   // series distinguishable by marker too
			h_RAA_cur_bin->SetLineWidth(2);
			h_RAA_cur_bin->SetStats(0);

			// assume the last bin (largest pair pT has the largest statistical errorbar)
			// double max_plus_error = h_RAA_cur_bin->GetMaximum() + h_RAA_cur_bin->GetBinError(h_RAA_cur_bin->GetNbinsX());
			double max_plus_error = h_RAA_cur_bin->GetMaximum();
			if (max_plus_error> ylim) ylim = max_plus_error;
			h_RAA_cur_bin->SetTitle("");
			h_RAA_list.push_back(h_RAA_cur_bin);
			l->AddEntry(h_RAA_cur_bin, line_var_labels.at(iline).c_str(), "lp");
		}
		l->AddEntry("", legend_pbpb_label.c_str(), "");
		l->AddEntry("", legend_pp_label.c_str(), "");
		// Composed from ParamsSet: this legend published the retired "> 8 GeV" after the cut moved
		// to 9 (Binnings rule 5 -- label and axis must never be able to disagree).
		l->AddEntry("", Form("m_{#mu#mu}#in(1.08,2.9) GeV, p_{T}^{pair}>%g GeV",
		                     ParamsSet::signal_pair_pt_min), "");
		l->AddEntry("",Form("%s, tight WP", SignLabel()),"");
		l->AddEntry("","T_{AA}: PLACEHOLDER","");
	    

		double ymax = ylim * 1.7; // headroom so the upper-right legend/info block clears the data (esp. the ~flat eta distribution)
		if (mode == 1 && use_same_y_axis_range_23_24 && run_year_trigger_mode > 1){ // pt mode; use same range for 23 + 24; running 23/24 plotting
			ymax = ymax_pt_mode_23_24_common.at(run_year_trigger_mode % 2).at(subplot-1);
		}
		if (mode == 1 && pt_mode_ymax_fixed > 0.) ymax = pt_mode_ymax_fixed;
	    TH1D* h_first = h_RAA_list.at(line_begin);
	    h_first_list.push_back(h_first); ymax_list.push_back(ymax);
	    h_first->GetYaxis()->SetRangeUser(0,ymax);
	    h_first->GetYaxis()->SetTitle("R_{AA}");
	    h_first->GetXaxis()->SetTitle( (mode==1) ? "p_{T}^{pair} [GeV]" : (mode==2) ? "#eta^{pair}" : "Centrality [%]" );
	    // mode 2: restrict the displayed eta to the fiducial region. Since 2026-09-07 that
	    // IS the physics boundary, not a cosmetic one: the pair-level gap cut keeps
	    // |eta^pair| < ParamsSet::pair_eta_fiducial_max, so anything beyond it is outside the
	    // measurement. (It previously read a retyped 2.3, chosen because the |eta| ~ 2.3-2.4
	    // acceptance-edge bins were very low-stat and spiked into the legend.)
	    if (mode == 2) h_first->GetXaxis()->SetRangeUser(-ParamsSet::pair_eta_fiducial_max,
	                                                      ParamsSet::pair_eta_fiducial_max);
	    // mode 1: pT_bins_150 is LOG-binned -> log x (as the crossx and the mode-4 panels)
	    if (mode == 1) { gPad->SetLogx(); h_first->GetXaxis()->SetMoreLogLabels(); }
	    
	    for (int iline = line_begin; iline < line_end; iline++){
	    	TH1D* h_RAA_cur_bin = h_RAA_list.at(iline);
	    	std::string draw_options = (iline == 0)? "" : "same";
	    	h_RAA_cur_bin->Draw(draw_options.c_str());
		}
		l->Draw("same");

		// ATLAS-convention label for talks/slides: "ATLAS" (font 72, bold-italic)
		// + status word (font 42), stacked in the free upper-left strip (legend
		// starts at x=0.30). "Internal" is correct for unapproved results; switch
		// to "Preliminary" only if the result is approved for public showing.
		// Physics caveats remain in the legend (reco-eff + T_AA placeholders, OS-SS).
		TLatex* atlas = new TLatex();
		atlas->SetNDC();
		atlas->SetTextFont(72);           // ATLAS bold-italic
		atlas->SetTextColor(kBlack);
		atlas->SetTextSize(0.052);
		atlas->DrawLatex(0.185, 0.875, "ATLAS");
		TLatex* lab = new TLatex();
		lab->SetNDC();
		lab->SetTextFont(42);
		lab->SetTextColor(kBlack);
		lab->SetTextSize(0.044);
		lab->DrawLatex(0.185, 0.815, "Internal");
	}

	// mode 3: both subplots share one y range, set by the drawn pair-pT bins only
	if (mode == 3){
		const double ycommon = *std::max_element(ymax_list.begin(), ymax_list.end());
		for (int sp = 1; sp <= nSubplots; ++sp){
			h_first_list.at(sp-1)->GetYaxis()->SetRangeUser(0, ycommon);
			c_raa->cd(sp)->Modified();
		}
		c_raa->Update();
	}

	std::string use_same_y_axis_range_23_24_suffix = (mode == 1 && use_same_y_axis_range_23_24 && run_year_trigger_mode > 1)? "_same_23_24_ymax" : "";
	std::string outfile_path = out_dir + "raa_" + obs_suffix + run_year_trigger_suffix + use_same_y_axis_range_23_24_suffix + ".png";
	if (!compute_only) c_raa->SaveAs(outfile_path.c_str());
	c_raa->Close();
	delete c_raa;
}


void RAA_plotting_single_run_year_trigger_mode(int run_year_trigger_mode, bool use_same_y_axis_range_23_24_arg = false, bool subtract_ss = true){
	// std::vector raa_plotting_list;
	for (int mode = 1; mode <= 3; mode++){
		auto raa_plotting_local = RAAPlotting(mode, run_year_trigger_mode);
		raa_plotting_local.use_same_y_axis_range_23_24 = use_same_y_axis_range_23_24_arg;
		raa_plotting_local.subtract_ss = subtract_ss;
		if (run_year_trigger_mode == 6) raa_plotting_local.pt_mode_ymax_fixed = 1.5;
		raa_plotting_local.RunPlotting();
	} 
}

void RAA_plotting(){
	// -------------------- Run 3: PbPb 23+24+25+26 combined + pp24 2mu4, from RDF crossx --------------------
	// (overlay MC efficiencies, PRELIMINARY, raa_real_pbpb_efficiencies_202612.md; OS-SS combinatorial subtraction; T_AA 2023 placeholder)
	RAA_plotting_single_run_year_trigger_mode(6);
	{   // R_AA vs pair pT in the coarse eta^pair panels (crossx binning), one PNG per centrality
		auto raa_pt_eta = RAAPlotting(4, 6);
		raa_pt_eta.RunPlotting();
	}
	{   // R_AA vs coarse eta^pair in the 8 coarse pair-pT cells, one PNG per centrality (eta^pair W-shape vs pT)
		auto raa_eta_pt = RAAPlotting(5, 6);
		raa_eta_pt.RunPlotting();
	}
	// comparison: pT / eta^pair / centrality dependence WITHOUT SS subtraction (OS only) -> RAA/no_SS_subtraction/
	RAA_plotting_single_run_year_trigger_mode(6, false, false);

	// -------------------- legacy cases (SingleBAnalysis-era inputs; not maintained) --------------------
	// RAA_plotting_single_run_year_trigger_mode(2,true); // 2023 PbPb, 2024 pp mu4mu4noL1
	// RAA_plotting_single_run_year_trigger_mode(3,true); // 2023 PbPb, 2024 pp 2mu4
	// RAA_plotting_single_run_year_trigger_mode(4,true); // 2024 PbPb, 2024 pp mu4mu4noL1
	// RAA_plotting_single_run_year_trigger_mode(5,true); // 2024 PbPb, 2024 pp 2mu4
}