// =================================================================================================
// fill_pp24_data_pair_eta_reweight_target.C
//
// DATA TARGET of the pp24 reco-efficiency eta^pair reweighting (docs/tracking/pp_reco_eff_pair_eta_reweighting.md
// §3a): pp24 2mu4 data, the crossx selection and the crossx TRIGGER weight EXACTLY, NO reco-efficiency weight,
// reco eta^pair on the 0.1 axis PairEtaFineSmoothnessBins() (= ParamsSet::pair_eta_measured_bins), per coarse reco
// pair-pT bin (ParamsSet::pair_pt_coarse_bins) + integrated.
//
// MECHANISM = fill_pp24_data_pair_eta_smoothness.C (subclass of RDFBasedHistFillingPP): its own init, input
// (SetIOPathsHook: 2mu4 _mindR_0_02 ntuple), df_op, WP filter, trigger inputs (OpenEffcyPtFitFile,
// OpenPairEfficiencyInputs) and AddPairEfficiencyWeightColumns -> w_trig = the CURRENT pp hybrid pair trigger
// weight (PairTrigEffCrossxEvaluator: region A eps1 eps2 eps_dR on DrCorrCrossxMode() = nocorr_9eta (D50), D49
// screen, D43 fit-only singles; region B single-value pair eps x SF1SF2 -- LEGACY: (SINCE 2026-12-03, USER D11 FINAL: eps1 eps2 eps_dR over 9-150 GeV for both signs, cascade own 9-eta -> own 3-|eta| -> other sign 9-eta -> other sign 3-|eta| -> eps_dR = 1 + warning; the single-value region B is OBSOLETE -- pp24_dr_fit_plateau_reach_highpt.md § 3f)). Overrides ONLY SetIOPathsHook (own
// output file -- never the crossx hist file) and FillHistograms. The reco-eff product is NOT read (w_reco unused).
//
// Histograms: h_pair_eta_fine_<w>[_ptK], w in {counts (unweighted), raw (weight*lumi), trig (weight*lumi*w_trig)}.
// kde_tree = true (KDE study, tracking doc "KDE STUDY"): ALSO a per-pair TTree kde_pairs (pair_eta, pair_pt, w = the trig weight
//   above) for an unbinned kernel density estimate; output goes to the DISTINCT file ..._kde.root (nominal file untouched).
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'fill_pp24_data_pair_eta_reweight_target.C+(true)'          (nominal)
//   root -l -b -q 'fill_pp24_data_pair_eta_reweight_target.C+(true, true)'    (KDE study input)
// =================================================================================================
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPP.cxx"
#include "pair_eta_smoothness_common.h"

inline std::string ReweightDataDir() { return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/pair_eta_reweight/"; }
inline std::string ReweightTargetFile(bool tight, bool kde = false)
{
    return ReweightDataDir() + "pair_eta_reweight_target_pp24_2mu4" + WpSuffix(tight) + (kde ? "_kde" : "") + ".root";
}

class PairEtaReweightTargetPP : public RDFBasedHistFillingPP {
public:
    PairEtaReweightTargetPP(const std::string& out, bool kde_tree) : RDFBasedHistFillingPP(24), my_out(out), my_kde(kde_tree) {}

protected:
    std::string my_out;
    bool my_kde;
    ROOT::RDF::RResultPtr<std::vector<std::array<double, 3>>> kde_rows;   // (pair_eta, pair_pt, cw_trig)

    void SetIOPathsHook() override
    {
        RDFBasedHistFillingPP::SetIOPathsHook();
        output_file = my_out;   // NEVER the crossx hist file
        infile_var1D_json = "/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/RDFBasedHistFilling/var1D_pp.json";
        gSystem->mkdir(gSystem->DirName(my_out.c_str()), kTRUE);
        std::cout << "[rw-target] input " << input_files.front() << " -> output " << output_file << std::endl;
    }

    void FillHistograms() override
    {
        if (trigger_effcy_calc) throw std::runtime_error("rw-target: must run in the crossx mode (trigger_mode 3)");
        if (pp_crossx_lumi_factor < 0.) throw std::runtime_error("rw-target: pp_crossx_lumi_factor not set");
        OpenEffcyPtFitFile();
        OpenPairEfficiencyInputs();
        ApplyMuonWorkingPointFilter();

        // == RDFBasedHistFillingPP::FillHistogramsCrossx `signal_cuts` (same builders, same order)
        const std::string signal_cuts =
            ParamsSet::SignalMinvCutExpr("minv") + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
            + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
            + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
            + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
        std::cout << "[rw-target] signal_cuts = " << signal_cuts << std::endl;

        const double lumi_factor = pp_crossx_lumi_factor;
        ROOT::RDF::RNode df = AddPairEfficiencyWeightColumns(
                map_at_checked(df_map, "df_op", "rw-target: df_op").Filter(signal_cuts, "crossx signal_cuts"))
            .Define("crossx_weight", [lumi_factor](double w) { return w * lumi_factor; }, {"weight"})
            .Define("cw_raw", "crossx_weight")
            .Define("cw_trig", "crossx_weight * w_trig");

        const std::vector<double> fine = PairEtaFineSmoothnessBins();
        static const ParamsSet pms{};
        const std::vector<double>& ept = pms.pair_pt_coarse_bins;
        const std::vector<std::pair<std::string, std::string>> weights = {
            {"counts", ""}, {"raw", "cw_raw"}, {"trig", "cw_trig"}};
        auto book = [&](ROOT::RDF::RNode d, const std::string& tag) {
            for (const auto& w : weights) {
                const std::string n = "h_pair_eta_fine_" + w.first + tag;
                ROOT::RDF::TH1DModel m(n.c_str(), ";#eta^{pair};", (int)fine.size() - 1, fine.data());
                hist1d_rresultptr_map[n] = w.second.empty() ? d.Histo1D(m, "pair_eta") : d.Histo1D(m, "pair_eta", w.second);
            }
        };
        book(df, "");
        if (my_kde)
            kde_rows = df.Define("kde_row", "std::array<double, 3>{(double)pair_eta, (double)pair_pt, (double)cw_trig}")
                           .Take<std::array<double, 3>>("kde_row");
        for (size_t k = 0; k + 1 < ept.size(); ++k)
            book(df.Filter(Form("pair_pt >= %.10g && pair_pt < %.10g", ept[k], ept[k + 1])), Form("_pt%zu", k));
        std::cout << "[rw-target] booked " << hist1d_rresultptr_map.size() << " histograms" << std::endl;
    }

    void HistPostProcessDataExtra() override { PrintPairEfficiencyStats(); }

    void WriteOutputExtra() override
    {
        RDFBasedHistFillingPP::WriteOutputExtra();
        m_outfile->cd();
        TNamed("input", input_files.front().c_str()).Write();
        TNamed("working_point", isTight ? "tight" : "medium").Write();
        TNamed("dr_corr_mode", DrCorrCrossxMode()).Write();
        TParameter<double>("pp_crossx_lumi_factor", pp_crossx_lumi_factor).Write();
        if (my_kde) {
            double eta, pt, w;
            TTree t("kde_pairs", "pp24 2mu4 crossx-selected OS pairs: reco pair_eta, pair_pt, w = weight*lumi*w_trig");
            t.Branch("pair_eta", &eta); t.Branch("pair_pt", &pt); t.Branch("w", &w);
            for (const auto& r : *kde_rows) { eta = r[0]; pt = r[1]; w = r[2]; t.Fill(); }
            t.Write();
            std::cout << "[rw-target] kde_pairs entries " << t.GetEntries() << std::endl;
        }
        TNamed("definition",
               "pp24 2mu4 data, RDFBasedHistFillingPP crossx selection (df_op, WP filter, signal_cuts), weight*lumi; "
               "trig = * w_trig of AddPairEfficiencyWeightColumns (current crossx hybrid); NO reco weight; reco eta^pair on "
               "pair_eta_measured_bins; pT panels = pair_pt_coarse_bins (reco); "
               "docs/tracking/pp_reco_eff_pair_eta_reweighting.md 3a").Write();
    }
};

void fill_pp24_data_pair_eta_reweight_target(bool tight_WP = true, bool kde_tree = false)
{
    const std::string out = ReweightTargetFile(tight_WP, kde_tree);
    PairEtaReweightTargetPP pp(out, kde_tree);
    pp.trigger_mode = 3;          // 2mu4 crossx, as run_crossx_hist_filling_pp24.sh
    pp.isTight = tight_WP;
    pp.Run();
    std::cout << "[rw-target] done -> " << out << std::endl;
}
