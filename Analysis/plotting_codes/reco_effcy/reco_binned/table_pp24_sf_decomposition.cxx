// =================================================================================================
// table_pp24_sf_decomposition.cxx
//
// Pythia truth / pp24 corrected data per coarse eta^pair cell (pair_eta_proj_ranges_coarse_incl_gap),
// pT-integrated (9-150 GeV) and per coarse pair-pT bin (pair_pt_coarse_bins), for every correction
// stage of the data (docs/tracking/pair_eta_w_shape_reco_eff_closure.md, SF lead). Diagnosis table.
//   data stages : raw, trig, reco(SF), trig+reco(SF) (= crossx nominal weight), trig+reco(noSF), reco(noSF),
//                 <SF1SF2>_data -- ALL from ONE run of fill_pp24_data_sf_decomposition.C (current inputs)
//   MC          : the MC/data comparison's Pythia partner (truth single-b, _nogap, x nb->pb)
// Also prints, per coarse eta^pair cell (9-150 GeV), this run's trig+reco(SF) over the crossx deliverable's nominal
// (the deliverable may come from an older GRL / NTuple).
// Usage: root -l -b -q 'table_pp24_sf_decomposition.cxx+(true)'
// =================================================================================================
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH2D.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../Utilities/PairRecoEffRecoBinnedEvaluator.h"
#include "pair_eta_smoothness_common.h"

namespace {
TH2D* Get(TFile* f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f->Get(n.c_str()));
    if (!h) throw std::runtime_error("missing " + n + " in " + f->GetName());
    return h;
}
// sum over pT in [plo, phi) and eta in [elo, ehi) -- edges must be bin edges of the histogram
double Sum(TH2D* h, double plo, double phi, double elo, double ehi, double* err2 = nullptr)
{
    auto bin = [](const TAxis* a, double v, bool upper) {
        const int b = a->FindFixBin(v + (upper ? -1e-6 : 1e-6));
        const double edge = upper ? a->GetBinUpEdge(b) : a->GetBinLowEdge(b);
        if (std::fabs(edge - v) > 1e-6) throw std::runtime_error(Form("%g is not a bin edge of %s", v, a->GetName()));
        return b;
    };
    const int x1 = bin(h->GetXaxis(), plo, false), x2 = bin(h->GetXaxis(), phi, true);
    const int y1 = bin(h->GetYaxis(), elo, false), y2 = bin(h->GetYaxis(), ehi, true);
    double e = 0;
    const double s = h->IntegralAndError(x1, x2, y1, y2, e);
    if (err2) *err2 = e * e;
    return s;
}
}  // namespace

void table_pp24_sf_decomposition(bool tight_WP = true)
{
    const std::string wpsuf = WpSuffix(tight_WP);
    if (!tight_WP) throw std::runtime_error("table_pp24_sf_decomposition: Tight only (the MC/data comparison is Tight)");
    const std::string fdata = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/backup/histograms_real_pairs_pp_2024_2mu4_nominal_20261013.root";
    const std::string fdec = SmoothnessDataDir() + "pair_eta_sf_decomposition_pp24_2mu4" + wpsuf + ".root";
    const std::string fmc = FullSimSampleInputDir(FullSimSampleType::pp, false)
                          + "histograms_pythia_fullsim_pp24_no_data_resonance_cuts_full.root";
    std::unique_ptr<TFile> D(TFile::Open(fdata.c_str())), X(TFile::Open(fdec.c_str())), M(TFile::Open(fmc.c_str()));
    for (auto* f : {D.get(), X.get(), M.get()})
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open an input");
    const double kNbToPb = 1.0e3;   // AMI crossSection in nb, data in pb (as plot_mc_data_pair_pt_in_eta.cxx)
    const std::string base = "h2d_crossx_pair_pt_pair_eta_binned_w_signal_cuts";
    struct S { std::string name; TH2D* h; };
    // every stage from the decomposition file (ONE run, current inputs); the crossx file is only compared below
    const std::vector<S> st = {
        {"raw",            Get(X.get(), "h2d_raw")},
        {"trig",           Get(X.get(), "h2d_trig")},
        {"recoSF",         Get(X.get(), "h2d_reco")},
        {"trig+recoSF",    Get(X.get(), "h2d_trig_reco")},
        {"trig+recoNoSF",  Get(X.get(), "h2d_trig_reco_noSF")},
        {"recoNoSF",       Get(X.get(), "h2d_reco_noSF")}};
    TH2D* mc = Get(M.get(), "h_truth_pair_eta_crossx_vs_truth_pair_pt_log_150_single_b_pass_signal_truth_nogap");
    TH2D* xt = Get(X.get(), "h2d_trig");
    TH2D* xs = Get(X.get(), "h2d_sf_mean");

    // comparison with the crossx deliverable (may be an older GRL / older inputs): per coarse eta^pair cell, 9-150 GeV
    {
        TH2D* cx = Get(D.get(), base);
        const auto e = PairRecoEffRecoBinnedEvaluator::EtaEdges(), p = PairRecoEffRecoBinnedEvaluator::PtEdges();
        std::printf("this run / crossx file (trig+recoSF), 9-150 GeV per coarse eta^pair cell:");
        for (size_t k = 0; k + 1 < e.size(); ++k)
            std::printf(" %.5f", Sum(st[3].h, p.front(), p.back(), e[k], e[k + 1]) / Sum(cx, p.front(), p.back(), e[k], e[k + 1]));
        std::printf("\n");
    }

    const auto ept = PairRecoEffRecoBinnedEvaluator::PtEdges(), eeta = PairRecoEffRecoBinnedEvaluator::EtaEdges();
    const int neta = eeta.size() - 1;
    std::vector<std::pair<double, double>> pr = {{ept.front(), ept.back()}};
    for (size_t k = 0; k + 1 < ept.size(); ++k) pr.push_back({ept[k], ept[k + 1]});
    for (const auto& p : pr) {
        std::printf("\n=== pair pT %.4g-%.4g GeV  (MC/data per coarse eta^pair cell; last col = max/min)\n", p.first, p.second);
        std::printf("%-15s", "eta cell");
        for (int e = 0; e < neta; ++e) std::printf(" [%5.1f,%4.1f]", eeta[e], eeta[e + 1]);
        std::printf("\n");
        for (const auto& s : st) {
            std::printf("%-15s", s.name.c_str());
            double mx = 0, mn = 1e30;
            for (int e = 0; e < neta; ++e) {
                double ed2, em2;
                const double d = Sum(s.h, p.first, p.second, eeta[e], eeta[e + 1], &ed2);
                const double m = kNbToPb * Sum(mc, p.first, p.second, eeta[e], eeta[e + 1], &em2);
                const double r = d > 0 ? m / d : 0;
                const double er = (d > 0 && m > 0) ? r * std::sqrt(ed2 / (d * d) + em2 * kNbToPb * kNbToPb / (m * m)) : 0;
                std::printf("  %5.3f(%3.0f)", r, 1000 * er);
                if (r > 0) { mx = std::max(mx, r); mn = std::min(mn, r); }
            }
            std::printf("   %.3f\n", mn > 0 ? mx / mn : 0);
        }
        std::printf("%-15s", "<SF1SF2>data");
        for (int e = 0; e < neta; ++e) {
            const double t = Sum(xt, p.first, p.second, eeta[e], eeta[e + 1]);
            std::printf("  %10.3f", t > 0 ? Sum(xs, p.first, p.second, eeta[e], eeta[e + 1]) / t : 0);
        }
        std::printf("\n");
    }
}
