// =================================================================================================
// fill_pp24_data_sf_decomposition.C
//
// pp24 DATA: the crossx-corrected yield WITH and WITHOUT the muon data/MC efficiency-SF product in the
// reco efficiency (docs/tracking/pair_eta_w_shape_reco_eff_closure.md, "SF lead"). Diagnosis.
//
// The crossx reco weight is w_reco = 1/eps^{reco,SF}(reco pT, eta^pair, m) with
//   eps^{reco,SF}_j = sum_{R_j} w SF_1 SF_2 / N[T_j]      (pre-D7 numerator, pair_reco_sf_cells_pp24_full.root)
// The SAME numerator without the SF is eps^{reco}_j = sum_{R_j} w / N[T_j], so per reco cell
//   eps^{reco,SF}_j / eps^{reco}_j = <SF_1 SF_2>_j = R^sf_j / R_j      (h_cell_minv_R_sf_<wp> / h_cell_minv_R_<wp>)
// and the no-SF reco weight is w_reco_noSF = w_reco * <SF_1 SF_2>_j. <SF_1 SF_2> is looked up with the
// evaluator's own fallback (3D cell with R > 0 -> the (pT, eta^pair) sum -> inclusive) and clamping.
//
// MECHANISM (== fill_pp24_data_pair_eta_smoothness.C): a subclass of RDFBasedHistFillingPP reusing its
// input selection, WP filter, trigger/reco inputs and weight columns (AddPairEfficiencyWeightColumns),
// the crossx signal_cuts builders and pp_crossx_lumi_factor; it overrides only the output path and
// FillHistograms. Histograms on the crossx axes (pT_bins_150 x pair_eta_crossx, as
// h2d_crossx_pair_pt_pair_eta_binned_w_signal_cuts):
//   h2d_trig_reco      = crossx_weight * w_trig * w_reco          (must equal the crossx nominal -> check)
//   h2d_trig_reco_noSF = crossx_weight * w_trig * w_reco_noSF
//   h2d_reco_noSF      = crossx_weight * w_reco_noSF               (no trigger correction)
//   h2d_sf_mean        = sum crossx_weight * w_trig * <SF1SF2>     (with h2d_trig: the data-weighted <SF1SF2>)
//   h2d_trig           = crossx_weight * w_trig
//   h2d_raw, h2d_reco  = crossx_weight, crossx_weight * w_reco  (so every stage comes from ONE run / one input set)
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'fill_pp24_data_sf_decomposition.C+(true)'
// =================================================================================================
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPP.cxx"
#include "pair_eta_smoothness_common.h"

namespace sfdec {
// <SF1 SF2> lookup per reco cell, fallback == PairRecoEffRecoBinnedEvaluator::Eval
std::vector<double> g_r3, g_r2;
double g_rI = 0.;
std::vector<double> g_ept, g_eeta, g_em;
int Idx(const std::vector<double>& e, double v)   // clamped into [0, n-1] like Eval's Clamp
{
    const int n = (int)e.size() - 1;
    int i = (int)(std::upper_bound(e.begin(), e.end(), v) - e.begin()) - 1;
    return i < 0 ? 0 : (i >= n ? n - 1 : i);
}
double SfMean(double pt, double eta, double m)
{
    const int neta = g_eeta.size() - 1, nm = g_em.size() - 1;
    const int ip = Idx(g_ept, pt), ie = Idx(g_eeta, eta), im = Idx(g_em, m);
    double r = g_r3[(ip * neta + ie) * nm + im];
    if (r <= 0) r = g_r2[ip * neta + ie];
    if (r <= 0) r = g_rI;
    return r;
}
}  // namespace sfdec

class SfDecompositionPP : public RDFBasedHistFillingPP {
public:
    explicit SfDecompositionPP(const std::string& out) : RDFBasedHistFillingPP(24), my_out(out) {}

protected:
    std::string my_out;

    void SetIOPathsHook() override
    {
        RDFBasedHistFillingPP::SetIOPathsHook();
        output_file = my_out;   // NEVER the crossx hist file
        infile_var1D_json = "/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/RDFBasedHistFilling/var1D_pp.json";
        gSystem->mkdir(gSystem->DirName(my_out.c_str()), kTRUE);
        std::cout << "[sfdec] input " << input_files.front() << " -> output " << output_file << std::endl;
    }

    void LoadSfMeans()
    {
        const std::string wp = isTight ? "tight" : "medium";
        const DrCorrSample mc = GetDrCorrSample("pp_full", isTight);
        const std::string path = FullSimRecoEffDir(mc.sample_dir) + "pair_reco_sf_cells_" + mc.mc_label + ".root";
        std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("sfdec: cannot open " + path);
        auto* R  = dynamic_cast<TH1D*>(f->Get(("h_cell_minv_R_" + wp).c_str()));
        auto* Rs = dynamic_cast<TH1D*>(f->Get(("h_cell_minv_R_sf_" + wp).c_str()));
        if (!R || !Rs) throw std::runtime_error("sfdec: missing R cells in " + path);
        sfdec::g_ept = PairRecoEffRecoBinnedEvaluator::PtEdges();
        sfdec::g_eeta = PairRecoEffRecoBinnedEvaluator::EtaEdges();
        sfdec::g_em = PairRecoEffRecoBinnedEvaluator::MinvEdges();
        const int npt = sfdec::g_ept.size() - 1, neta = sfdec::g_eeta.size() - 1, nm = sfdec::g_em.size() - 1;
        if (R->GetNbinsX() != npt * neta * nm || Rs->GetNbinsX() != npt * neta * nm)
            throw std::runtime_error("sfdec: SF cell count != canonical npt*neta*nm");
        sfdec::g_r3.assign(npt * neta * nm, 0.); sfdec::g_r2.assign(npt * neta, 0.);
        std::vector<double> a2(npt * neta, 0.), b2(npt * neta, 0.);
        double aI = 0, bI = 0;
        for (int c = 0; c < npt * neta * nm; ++c) {
            const double a = R->GetBinContent(c + 1), b = Rs->GetBinContent(c + 1);
            if (a > 0) sfdec::g_r3[c] = b / a;
            a2[c / nm] += a; b2[c / nm] += b; aI += a; bI += b;
        }
        for (int i = 0; i < npt * neta; ++i) if (a2[i] > 0) sfdec::g_r2[i] = b2[i] / a2[i];
        sfdec::g_rI = aI > 0 ? bI / aI : 0.;
        std::cout << "[sfdec] <SF1SF2> loaded from " << path << " (" << wp << "), inclusive " << sfdec::g_rI << std::endl;
        sf_path = path;
    }
    std::string sf_path;

    void FillHistograms() override
    {
        if (trigger_effcy_calc) throw std::runtime_error("sfdec: must run in the crossx mode (trigger_mode 3)");
        if (pp_crossx_lumi_factor < 0.) throw std::runtime_error("sfdec: pp_crossx_lumi_factor not set");
        OpenEffcyPtFitFile();
        OpenPairEfficiencyInputs();
        ApplyMuonWorkingPointFilter();
        LoadSfMeans();

        // == RDFBasedHistFillingPP::FillHistogramsCrossx `signal_cuts` (same builders, same order)
        const std::string signal_cuts =
            ParamsSet::SignalMinvCutExpr("minv") + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
            + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
            + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
            + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
        std::cout << "[sfdec] signal_cuts = " << signal_cuts << std::endl;

        const double lumi_factor = pp_crossx_lumi_factor;
        ROOT::RDF::RNode df = AddPairEfficiencyWeightColumns(
                map_at_checked(df_map, "df_op", "sfdec: df_op").Filter(signal_cuts, "crossx signal_cuts"))
            .Define("sf_mean", [](float pt, float eta, float m) { return sfdec::SfMean(pt, eta, m); },
                    {"pair_pt", "pair_eta", "minv"})
            .Define("w_reco_noSF", "w_reco * sf_mean")
            .Define("crossx_weight", [lumi_factor](double w) { return w * lumi_factor; }, {"weight"})
            .Define("cw_raw", "crossx_weight")
            .Define("cw_reco", "crossx_weight * w_reco")
            .Define("cw_trig", "crossx_weight * w_trig")
            .Define("cw_trig_reco", "crossx_weight * w_trig * w_reco")
            .Define("cw_trig_reco_noSF", "crossx_weight * w_trig * w_reco_noSF")
            .Define("cw_reco_noSF", "crossx_weight * w_reco_noSF")
            .Define("cw_trig_sf", "crossx_weight * w_trig * sf_mean");

        const std::vector<double>& ptb = map_at_checked(hist_binning_map, std::string("pT_bins_150"), "sfdec: pT_bins_150");
        for (const auto& w : std::vector<std::pair<std::string, std::string>>{
                 {"raw", "cw_raw"}, {"reco", "cw_reco"}, {"trig", "cw_trig"}, {"trig_reco", "cw_trig_reco"}, {"trig_reco_noSF", "cw_trig_reco_noSF"},
                 {"reco_noSF", "cw_reco_noSF"}, {"sf_mean", "cw_trig_sf"}}) {
            const std::string n = "h2d_" + w.first;
            hist2d_rresultptr_map[n] = df.Histo2D(
                ROOT::RDF::TH2DModel(n.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair}", (int)ptb.size() - 1, ptb.data(),
                                     ParamsSet::N_PAIR_ETA_CROSSX_BINS, ParamsSet::PAIR_ETA_CROSSX_MIN, ParamsSet::PAIR_ETA_CROSSX_MAX),
                "pair_pt", "pair_eta", w.second);
        }
        std::cout << "[sfdec] booked " << hist2d_rresultptr_map.size() << " histograms" << std::endl;
    }

    void WriteOutputExtra() override
    {
        RDFBasedHistFillingPP::WriteOutputExtra();
        m_outfile->cd();
        TNamed("input", input_files.front().c_str()).Write();
        TNamed("sf_cells", sf_path.c_str()).Write();
        TNamed("working_point", isTight ? "tight" : "medium").Write();
        TParameter<double>("pp_crossx_lumi_factor", pp_crossx_lumi_factor).Write();
        TNamed("definition",
               "pp24 2mu4 data, RDFBasedHistFillingPP crossx selection (df_op, WP filter, signal_cuts), weight*lumi; "
               "w_trig, w_reco = AddPairEfficiencyWeightColumns (crossx); w_reco_noSF = w_reco*<SF1SF2>_cell "
               "(R_sf/R of pair_reco_sf_cells, Eval fallback); docs/tracking/pair_eta_w_shape_reco_eff_closure.md SF lead").Write();
    }
};

void fill_pp24_data_sf_decomposition(bool tight_WP = true)
{
    // Study of the 2026-10-13 crossx (SF_2022, coarse cells); RDFBasedHistFillingPP now applies the SF_2024 fine product
    // (pp_crossx_propagation_202611.md). Refuse before the existing output is recreated.
    throw std::runtime_error("fill_pp24_data_sf_decomposition: frozen study of the 2026-10-13 crossx; not valid with the current w_reco");
    const std::string out = SmoothnessDataDir() + "pair_eta_sf_decomposition_pp24_2mu4" + WpSuffix(tight_WP) + ".root";
    SfDecompositionPP pp(out);
    pp.trigger_mode = 3;          // 2mu4 crossx, as run_crossx_hist_filling_pp24.sh
    pp.isTight = tight_WP;
    pp.Run();
    std::cout << "[sfdec] done -> " << out << std::endl;
}
