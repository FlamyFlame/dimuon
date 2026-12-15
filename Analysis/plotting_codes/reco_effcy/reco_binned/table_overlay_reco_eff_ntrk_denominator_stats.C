// =================================================================================================
// table_overlay_reco_eff_ntrk_denominator_stats.C
//
// Statistics of the DENOMINATOR of the Pb+Pb (HIJING-overlay FULL) pair reco efficiency per N_trk^{HI Tight} class
// (docs/tracking/pbpb_reco_eff_ntrk_binning.md §2, §4): T = truth signal region with truth (pT, eta^pair, m) inside the
// reco-binned axes, i.e. N[T] = sum over cells j of N[T_j] of eps^reco_j = N[R_j]/N[T_j] (same T for the 3+1D and the
// m-integrated 2+1D procedures). Population and weight = fill_pp24_fullsim_pair_bin_migration.C (overlay branch), verbatim:
// muon_pair_tree_sign2, OverlayEvGeo::ApplyPair (tag PbPbRecoEffNtrk::kWeightsTag, guarded by GetPairRecoEffSample), S.ClassFilter,
// sig_truth + inT. Rows: raw count of T pairs; Kish N_eff = (sum w)^2 / sum w^2. Columns: the 10 classes of PbPbRecoEffNtrkBins.h.
// Cross-check: sum w == integral of h_NT in the class's pair_reco_eff_reco_binned_*.root (throws if rel. diff > 1e-9).
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   OVERLAY_EVGEO_WEIGHT=<kWeightsTag> root -l -b -q 'table_overlay_reco_eff_ntrk_denominator_stats.C+'
// =================================================================================================
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TFile.h>
#include <TH3D.h>
#include <TROOT.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "../pair_reco_eff_sample_cfg.h"

namespace ovl_den {
struct BinIdx {   // == the migration filler's BinIdx
    TAxis ax;
    explicit BinIdx(const std::vector<double>& e) : ax((int)e.size() - 1, e.data()) {}
    int operator()(double v) const { const int b = ax.FindFixBin(v); return (b >= 1 && b <= ax.GetNbins()) ? b - 1 : -1; }
};
}  // namespace ovl_den

void table_overlay_reco_eff_ntrk_denominator_stats(std::string out_csv = "")
{
    using namespace ovl_den;
    if (gSystem->Getenv("OVERLAY_EVGEO_STUDY"))   // the nominal product population only (no D17 study variant)
        throw std::runtime_error("unset OVERLAY_EVGEO_STUDY: the table describes the nominal reco-eff denominator");
    ROOT::EnableImplicitMT();
    static const CommonEffcyConfig cfg{};
    const int nk = PbPbRecoEffNtrk::NBins();
    std::vector<std::string> head;
    std::vector<double> raw(nk), neff(nk);
    std::string in_file0;
    for (int k = 0; k < nk; ++k) {
        const PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, k);
        if (k == 0) in_file0 = S.ntup_path;
        // canonical axes == CanonicalAxes(S) of the migration filler
        std::vector<double> eta{cfg.pair_eta_proj_ranges_coarse_incl_gap.front().first};
        for (const auto& r : cfg.pair_eta_proj_ranges_coarse_incl_gap) eta.push_back(r.second);
        const BinIdx bpt(S.pt_edges), beta(eta), bm(ParamsSet::SignalMinvRecoEffcyBins());
        ROOT::RDataFrame df_all("muon_pair_tree_sign2", S.ntup_path);
        ROOT::RDF::RNode df0 = df_all;
        if (!S.evgeo_weighted) throw std::runtime_error("overlay_ntrk sample is not event-geometry weighted");
        df0 = OverlayEvGeo::ApplyPair(df0, S.ntup_path, S.evgeo_study);
        df0 = S.ClassFilter(df0);
        // ---- verbatim from fill_pp24_fullsim_pair_bin_migration.C ----
        const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                                    + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
        auto dT = df0.Define("pass_signal_truth", sig_truth)
                     .Define("t_pt",  [bpt](float v)  { return bpt(v);  }, {"truth_pair_pt"})
                     .Define("t_eta", [beta](float v) { return beta(v); }, {"truth_pair_eta"})
                     .Define("t_m",   [bm](float v)   { return bm(v);   }, {"truth_minv"})
                     .Define("inT", "pass_signal_truth && t_pt >= 0 && t_eta >= 0 && t_m >= 0")
        // ---- end verbatim ----
                     .Filter("inT")
                     .Define("wd", "double(weight)").Define("w2", "wd * wd");
        auto n = dT.Count();
        auto sw = dT.Sum<double>("wd");
        auto sw2 = dT.Sum<double>("w2");
        raw[k] = double(*n);
        neff[k] = *sw2 > 0 ? (*sw) * (*sw) / (*sw2) : 0.;
        // cross-check against the product's denominator
        std::unique_ptr<TFile> fp(TFile::Open(S.RecoBinnedFile().c_str(), "READ"));
        auto* hNT = fp ? dynamic_cast<TH3D*>(fp->Get("h_NT")) : nullptr;
        if (!hNT) throw std::runtime_error("no h_NT in " + S.RecoBinnedFile());
        const double I = hNT->Integral();
        if (std::fabs(I - *sw) > 1e-9 * std::fabs(*sw))
            throw std::runtime_error(Form("class %d: sum w %.10g != integral h_NT %.10g (%s)", k, *sw, I, S.RecoBinnedFile().c_str()));
        head.push_back("ntrk_" + std::to_string(S.class_lo) + "_" + S.class_hi_str);
        std::cout << "[class " << k << "] " << S.ClassRangeText() << ": T raw " << *n << ", sum w " << *sw
                  << " (== h_NT " << I << "), Kish N_eff " << neff[k] << "\n";
    }
    if (out_csv.empty()) {
        const PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, 0);
        out_csv = S.reco_dir + "ntrk_binning_study/reco_eff_ntrk_denominator_stats.csv";
    }
    if (out_csv.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0 && out_csv.rfind("/tmp/", 0) != 0)
        throw std::runtime_error("output must be in the data area: " + out_csv);
    gSystem->mkdir(gSystem->GetDirName(out_csv.c_str()), true);
    std::ofstream o(out_csv);
    if (!o) throw std::runtime_error("cannot open " + out_csv);
    o << "statistic";
    for (const auto& h : head) o << "," << h;
    o << "\nraw_count";
    for (double v : raw) o << "," << Form("%.0f", v);
    o << "\nN_effective";
    for (double v : neff) o << "," << Form("%.1f", v);
    o << "\n";
    o.close();
    if (!o) throw std::runtime_error("write failed: " + out_csv);
    std::cout << "[done] " << out_csv << " (input " << in_file0 << ", weights " << OverlayEvGeo::Get().tag << ")\n";
}
