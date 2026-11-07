#ifndef MU4_FINE_Q_ETA_H
#define MU4_FINE_Q_ETA_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <TDirectory.h>
#include <TF1.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2.h>
#include <TNamed.h>
#include <TString.h>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../RDFBasedHistFilling/CommonEffcyConfig.h"

// =================================================================================================
// The pp24 single-muon mu4 efficiency binning (docs/tracking/mu4_fine_q_eta_no_dr_scale.md §3a-c):
// q*eta bins of width 0.1 and a coarser pT grouping, shared by the DATA fitter
// (SingleMuEffcyPtTurnOnFitter) and the MC fitter (FitMCSinglesEffcy), so the two cannot drift.
//
// WHY. eta^pair mixes muons from different q*eta regions and the efficiency moves fast with q*eta
// around the detector gaps; a coarse bin cannot follow it, and two close muons straddling a coarse
// edge get different efficiencies. The large-dR level of the Step-3 ratio then leaves 1.
//
// HOW CONSUMERS KNOW. A fit file made here carries a TNamed stamp; RangesOf(file) returns the fine
// list for a stamped file and the coarse list otherwise. The Pb+Pb, overlay and corrected-study
// files are unstamped and stay on the coarse path. There is no switch to get wrong.
//
// HOLES. A 0.1 bin lying wholly inside a ParamsSet::single_mu_fiducial_gap_cuts window has no
// muons and is not a bin. Nothing evaluates there: the gap cut precedes every evaluation in reco
// space, and truth space drops such legs in EvalDomain (MCTrigEffPairSelection.h).
//
// pT. The filled axis stays ParamsSet::pT_bins_8 + pT_bins_60 and the grouping takes a subset of
// its edges, so nothing is refilled. Chosen on the data statistics (doc D4): [4, 4.5) for data
// probes only, 6 log bins 4.5 -> 8 (6 GeV stays an edge, Mu4EffLowPtStitch.h needs it), 2 log bins
// 8 -> 60. MC, which has no point below 4.5 GeV and far more statistics, keeps the three filled
// bins of the first group: they pin the fit at the bottom of its range.
//
// FIT. Option EX0 (doc D5): ROOT's graph fit otherwise uses the effective variance
// ey^2 + (f' ex)^2, and a step placed inside a point's x width then costs nothing. On MC cells
// already at plateau at 4.5 GeV that gave a false step 58 % below the first point at chi2/ndf 2.5.
// =================================================================================================
namespace Mu4FineQEta {

constexpr int kTenthsPerUnit = 10;     // bin width 1/10 in q*eta
constexpr int kPtStrideLow   = 3;      // pT_bins_8 above 4.5 GeV: 18 log bins -> 6
constexpr int kPtStrideHigh  = 10;     // pT_bins_60: 20 log bins -> 2
constexpr double kSlopeMin   = -0.3;   // log-term slope: may fall (user 2026-11-06, doc D11)
constexpr double kSlopeMax   = 0.1;    // as the coarse fits
constexpr double kAnalysisMinPt = 4.5;
inline const char* FitOption() { return "QREX0"; }

inline const char* StampKey()   { return "mu4_q_eta_binning"; }
inline const char* StampValue() { return "q_eta_width_0p1"; }

inline void WriteStamp(TDirectory* d)
{
    TDirectory* prev = gDirectory;
    d->cd();
    TNamed(StampKey(), StampValue()).Write();
    if (prev) prev->cd();
}
inline bool IsStamped(TDirectory* d)
{
    auto* t = dynamic_cast<TNamed*>(d->Get(StampKey()));
    return t && std::string(t->GetTitle()) == StampValue();
}

// Width-0.1 bins over the coarse binning's full range, minus the bins inside a gap window.
inline const QEtaBinning& Ranges()
{
    static const QEtaBinning v = [] {
        static const CommonEffcyConfig cfg{};
        const auto& c = cfg.q_eta_proj_ranges_coarse_incl_gap;
        const int lo = (int)std::lround(c.front().first * kTenthsPerUnit);
        const int hi = (int)std::lround(c.back().second * kTenthsPerUnit);
        QEtaBinning out;
        for (int i = lo; i < hi; ++i) {
            const float a = (float)((double)i / kTenthsPerUnit);
            const float b = (float)((double)(i + 1) / kTenthsPerUnit);
            bool inside_gap = false;
            for (const auto& w : ParamsSet::single_mu_fiducial_gap_cuts)
                inside_gap |= (a >= w.first - 1e-4f && b <= w.second + 1e-4f);
            if (!inside_gap) out.emplace_back(a, b);
        }
        return out;
    }();
    return v;
}

inline const QEtaBinning& RangesOf(TDirectory* fit_file)
{
    static const CommonEffcyConfig cfg{};
    return IsStamped(fit_file) ? Ranges() : cfg.q_eta_proj_ranges_coarse_incl_gap;
}

// The 0.1 bins removed from the grid, as a condition on a q*eta expression (truth-space domain).
inline std::string NotInHoleExpr(const std::string& q_eta)
{
    static const CommonEffcyConfig cfg{};
    const auto& c = cfg.q_eta_proj_ranges_coarse_incl_gap;
    std::string e = "true";
    float prev = c.front().first;
    auto add = [&](float a, float b) {
        e += " && !(" + q_eta + " >= " + std::string(Form("%.10g", a)) + " && " + q_eta + " < "
           + std::string(Form("%.10g", b)) + ")";
    };
    for (const auto& r : Ranges()) {
        if (r.first > prev + 1e-4f) add(prev, r.first);
        prev = r.second;
    }
    return e;
}

// `for_data`: the data axis (adds [4, 4.5)); the MC axis keeps the first group's filled bins.
inline std::vector<double> PtEdges(bool for_data)
{
    static const ParamsSet pms{};
    const auto& lo = pms.pT_bins_8;
    const auto& hi = pms.pT_bins_60;
    size_t i0 = 0;
    while (i0 < lo.size() && std::fabs(lo[i0] - kAnalysisMinPt) > 1e-6) ++i0;
    if (i0 == lo.size() || (lo.size() - 1 - i0) % kPtStrideLow != 0 || (hi.size() - 1) % kPtStrideHigh != 0)
        throw std::runtime_error("Mu4FineQEta::PtEdges: the pT grouping does not divide pT_bins_8 / pT_bins_60");
    std::vector<double> e;
    if (for_data) e.push_back(lo.front());
    else for (size_t i = i0; i < i0 + kPtStrideLow; ++i) e.push_back(lo[i]);
    for (size_t i = for_data ? i0 : i0 + kPtStrideLow; i < lo.size(); i += kPtStrideLow) e.push_back(lo[i]);
    for (size_t i = kPtStrideHigh; i < hi.size(); i += kPtStrideHigh) e.push_back(hi[i]);
    return e;
}

namespace detail {
// One q*eta range of a (q*eta, pT) histogram, summed into the pT groups. `mean_pt` (optional) gets
// the content-weighted mean of the filled bin centres per group.
inline TH1D* Group(const TH2* h, const std::pair<float,float>& r, const std::vector<double>& edges,
                   const std::string& name, std::vector<double>* mean_pt)
{
    auto* o = new TH1D(name.c_str(), "", (int)edges.size() - 1, edges.data());
    o->SetDirectory(nullptr);
    o->Sumw2();
    const int b1 = h->GetXaxis()->FindBin(r.first + 1e-4);
    const int b2 = h->GetXaxis()->FindBin(r.second - 1e-4);
    std::vector<double> sw(edges.size() - 1, 0.), swx(edges.size() - 1, 0.), se2(edges.size() - 1, 0.);
    for (int k = 1; k <= h->GetNbinsY(); ++k) {
        if (h->GetYaxis()->GetBinWidth(k) < 1e-9) continue;     // the duplicated 8 GeV edge
        const double c = h->GetYaxis()->GetBinCenter(k);
        const int ob = o->FindBin(c);
        if (ob < 1 || ob > o->GetNbinsX()) continue;
        for (int i = b1; i <= b2; ++i) {
            const double v = h->GetBinContent(i, k), e = h->GetBinError(i, k);
            sw[ob - 1] += v; swx[ob - 1] += v * c; se2[ob - 1] += e * e;
        }
    }
    for (size_t j = 0; j < sw.size(); ++j) {
        o->SetBinContent((int)j + 1, sw[j]);
        o->SetBinError((int)j + 1, std::sqrt(se2[j]));
    }
    if (mean_pt) {
        mean_pt->assign(sw.size(), -1.);
        for (size_t j = 0; j < sw.size(); ++j) if (sw[j] > 0.) (*mean_pt)[j] = swx[j] / sw[j];
    }
    return o;
}
}  // namespace detail

// Efficiency points of one q*eta bin: BayesDivide of the grouped num/den (the estimator of
// HistFillUtils::proj_divide_and_write), x moved from the bin centre to the denominator's mean pT
// (the bins are wide on a falling spectrum, doc D6); x errors still span the bin.
inline TGraphAsymmErrors* MakeGraph(const TH2* num, const TH2* den, const std::pair<float,float>& r,
                                    const std::vector<double>& edges, const std::string& name)
{
    std::vector<double> xm;
    std::unique_ptr<TH1D> hn(detail::Group(num, r, edges, name + "_num", nullptr));
    std::unique_ptr<TH1D> hd(detail::Group(den, r, edges, name + "_den", &xm));
    auto* g = new TGraphAsymmErrors();
    g->BayesDivide(hn.get(), hd.get());
    g->SetName(name.c_str());
    for (int i = 0; i < g->GetN(); ++i) {
        const double x0 = g->GetX()[i];
        const int b = hd->FindBin(x0);
        const double x = xm[b - 1], lo = hd->GetBinLowEdge(b), hi = lo + hd->GetBinWidth(b);
        g->SetPoint(i, x, g->GetY()[i]);
        g->SetPointEXlow(i, x - lo);
        g->SetPointEXhigh(i, hi - x);
    }
    return g;
}

// Lower evaluation limit of a turn-on in a stamped file: the first measured point. Nothing constrains
// the fit below it. MC's first point is at ~4.57 GeV and data's at ~4.2 GeV, so this holds F only
// over 4.5-4.57 GeV in MC (doc D7).
inline double FitEvalMin(const TF1* f, const TGraph* g)
{
    if (!g || g->GetN() < 1) throw std::runtime_error(std::string("Mu4FineQEta: no graph for ") + f->GetName());
    return std::max(f->GetXmin(), g->GetX()[0]);
}

// erf+log turn-on fit from a grid of (plateau, mean, sigma) starts: the chi2 surface has local
// minima, and a fixed plateau start lands a flat cell at mean 0, sigma 50 with status 0 (doc D8).
// Lowest chi2 among converged fits; the graph keeps no stored function. Returns 0 if a start
// converged, else the lowest-chi2 fit's status.
inline int FitBest(TGraphAsymmErrors* g, TF1* f)
{
    f->SetParLimits(3, kSlopeMin, kSlopeMax);
    double best = std::numeric_limits<double>::max(), best_any = best;
    std::vector<double> best_par, any_par;
    int any_status = -1;
    for (double plateau : {0.6, 0.75, 0.9, 1.0})
        for (double mean : {1., 3., 4., 5.})
            for (double sigma : {0.5, 1., 2.5}) {
                f->SetParameters(mean, sigma, plateau, 0.);
                const int st = g->Fit(f, (std::string(FitOption()) + "N").c_str());
                const double chi2 = f->GetChisquare();
                if (st == 0 && chi2 < best) {
                    best = chi2; best_par.assign(f->GetParameters(), f->GetParameters() + f->GetNpar());
                }
                if (chi2 < best_any) {
                    best_any = chi2; any_status = st;
                    any_par.assign(f->GetParameters(), f->GetParameters() + f->GetNpar());
                }
            }
    const bool converged = !best_par.empty();
    const std::vector<double>& par = converged ? best_par : any_par;
    f->SetParameters(par.data());
    // A refit started on the minimum can report a non-zero status (a parameter at its limit); the
    // solution is the same either way, so restore it with its chi2.
    if (g->Fit(f, FitOption()) != 0) {
        f->SetParameters(par.data());
        f->SetChisquare(converged ? best : best_any);
    }
    g->GetListOfFunctions()->Clear();   // the TF1 is the product; a graph copy could differ from it
    return converged ? 0 : any_status;
}

}  // namespace Mu4FineQEta

#endif  // MU4_FINE_Q_ETA_H
