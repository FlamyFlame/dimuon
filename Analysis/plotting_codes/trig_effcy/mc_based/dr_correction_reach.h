// dr_correction_reach.h
//
// PLATEAU-REACH CONSTRAINT of the pp Step-3 eps_dR fits and the HIGH-pT fit tiers
// (docs/tracking/pp24_dr_fit_plateau_reach_highpt.md, Physics Procedure §3a/§3c; user 2026-12-03).
//
// REACH RADIUS. For the Step-3 expo  f = C + A exp[-(dR/lambda)^p]  with A <= 0 and p >= 1, the slope
// f'(x) = |A| (p/lambda) t^(p-1) e^(-t^p), t = x/lambda, has ONE maximum and decreases monotonically beyond it.
// "The curve has reached its plateau by R" (slope <= kSlopeTol for every dR >= R) is therefore f'(R) = kSlopeTol on
// the falling side. With tau = (R/lambda)^p that reads  |A| p tau e^(-tau) / R = kSlopeTol,  tau > 1  ->
//     lambda(A, R, p) = R / tau^(1/p),   tau = the root > 1 of tau e^(-tau) = kSlopeTol R / (|A| p).
// If kSlopeTol R / (|A| p) >= 1/e the whole curve is flatter than kSlopeTol (|A| tiny): tau = 1, lambda = R.
// The fit is done in (A, R, p, C) so the user's constraint "plateau reached at dR < T" is the BOX limit R <= T;
// the persisted TF1 is the unchanged TFormula expo in (A, lambda, p, C), so no consumer changes.
//
// T (user 2026-12-03): 0.5 for the cells inside |eta^pair| >= the OUTER interior boundary of the 3-group fold
// (DrEtaAbsMergeInteriorBoundaries().back(), i.e. the 2.0-2.2 cells), 0.5 for every other cell (0.4 until 2026-12-07, D12). polyu_fixedRp
// reaches C with zero slope at R_p by construction, so there R_p = T.
//
// HIGH-pT TIERS (pair pT above the region split = coarse edge N-2 of ParamsSet::pair_pt_coarse_bins), expo only:
//   H1  dR in [0, kHiPtFitHi], C free, R <= T            accepted if valid, physical, C PINNED and p >= kTierMinP
//   H2  (C not pinned) C == 1, same range, R <= T          accepted if valid, physical and p >= kTierMinP
//   H3  otherwise: R in [kH3RLo, kH3RHi], same range; C free if H1 pinned it, else C == 1  (last resort; GoF reported)
#ifndef DR_CORRECTION_REACH_H
#define DR_CORRECTION_REACH_H

#include <TF1.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TMath.h>
#include <TMatrixDSym.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>
#include <TFile.h>
#include <vector>

#include "dr_correction_cell_groups.h"
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"

namespace DrReach {

constexpr double kSlopeTol   = 1e-3;   // "slope -> 0 up to a small positive buffer" (user)
constexpr double kTForward   = 0.5;    // |eta^pair| >= outer fold boundary (2.0-2.2 cells)
constexpr double kTOther     = 0.5;    // every other cell (0.4 until 2026-12-07; USER: 0.4 nearly doubled chi2/ndf in the
                                       // low-pT central OS cells, doc R4 -> D12)
constexpr double kRMin       = 0.02;   // = the old lambda lower limit
constexpr double kHiPtFitHi  = 0.5;    // H tiers: fit dR in [0, 0.5] only
constexpr double kH3RLo      = 0.2;    // H3: reach the baseline between 0.2 and 0.3 (user's estimate ~0.25)
constexpr double kH3RHi      = 0.3;
constexpr double kPinnedMaxErrC = 0.10;   // "C pinned": sigma_C <= 0.10 ...
constexpr double kPinnedMaxDevC = 0.30;   // ... and |C - 1| <= 0.30 (doc D3)
constexpr double kTierMinP   = 1e-3;   // "difficult": GoF p-value below this (= kDrCorrFitMinPValue)
// D9 (agent, code review 2026-12-03; reported to the user): "C pinned" also needs >= kPinnedMinPointsBeyondR fitted points
// at dR >= R (otherwise C is an extrapolation of the rise, ndf ~ 1), and every delivered tier needs f(0) >= kMinF0OverFirst
// x f(first fitted dR) (no cliff below the first measured bin, e.g. f(0) = 0.019 next to a point at 0.54).
constexpr int    kPinnedMinPointsBeyondR = 2;
constexpr double kMinF0OverFirst = 0.5;

// Applies to the pp samples only (Pb+Pb overlay uses the D13 enhancement forms, untouched).
inline bool Applies(const std::string& sample_key) { return sample_key == "pp" || sample_key == "pp_full"; }

// |eta^pair| lower bound of a cell [lo, hi) (signed 9-bin cell, or an already-folded |eta| cell)
inline double AbsEtaLo(double lo, double hi) { return (lo < 0. && hi > 0.) ? 0. : std::min(std::fabs(lo), std::fabs(hi)); }
inline double Threshold(double eta_lo, double eta_hi)
{
    const double fwd = DrEtaAbsMergeInteriorBoundaries().back();
    return AbsEtaLo(eta_lo, eta_hi) >= fwd - 1e-6 ? kTForward : kTOther;
}
// The region split (coarse edge N-2): cells whose pair-pT LOW edge is at/above it get the H tiers.
inline double RegionSplit()
{
    static const ParamsSet pms{};
    const std::vector<double>& e = pms.pair_pt_coarse_bins;
    return e[e.size() - 3];
}
inline bool IsHighPtCell(double pt_lo) { return pt_lo >= RegionSplit() - 1e-6; }

inline double Tau(double A, double R, double p)
{
    const double y = kSlopeTol * R / (std::fabs(A) * p);
    if (!(y < std::exp(-1.0))) return 1.0;            // also catches A = 0 (y = inf)
    double lo = 1.0, hi = 1.0;
    while (hi * std::exp(-hi) > y) hi *= 2.0;        // tau e^-tau is decreasing on tau > 1
    for (int i = 0; i < 200; ++i) {
        const double m = 0.5 * (lo + hi);
        (m * std::exp(-m) > y ? lo : hi) = m;
    }
    return 0.5 * (lo + hi);
}
inline double Lambda(double A, double R, double p) { return R / std::pow(Tau(A, R, p), 1.0 / p); }

// The reach radius of a STORED expo (A, lambda, p): the largest dR with slope >= kSlopeTol (0 if never).
inline double ReachOf(double A, double lambda, double p)
{
    auto slope = [&](double x) { const double t = x / lambda;
        return std::fabs(A) * (p / lambda) * std::pow(t, p - 1.) * std::exp(-std::pow(t, p)); };
    const double xpk = (p > 1.) ? lambda * std::pow((p - 1.) / p, 1. / p) : 0.;
    if (slope(std::max(xpk, 1e-9)) < kSlopeTol) return 0.;
    double lo = std::max(xpk, 1e-9), hi = std::max(2. * lo, lambda);
    while (slope(hi) >= kSlopeTol) hi *= 2.;
    for (int i = 0; i < 200; ++i) { const double m = 0.5 * (lo + hi); (slope(m) >= kSlopeTol ? lo : hi) = m; }
    return 0.5 * (lo + hi);
}

inline double ExpoReachFunc(double* x, double* q)   // q = A, R, p, C
{
    return q[3] + q[0] * std::exp(-std::pow(x[0] / Lambda(q[0], q[1], q[2]), q[2]));
}

struct Fit {
    bool   valid = false, physical = false;
    double chi2 = -1.; int ndf = 0; double pval = -1.;
    double A = 0., eA = 0., R = 0., eR = 0., p = 0., ep = 0., C = 0., eC = 0., lam = 0., elam = 0.;
    bool   c_fixed = false, r_at_hi = false, r_at_lo = false;
    int    n_beyond_R = 0;      // fitted points with dR >= R (the points that actually measure the baseline)
    double f0_over_first = 0.;  // f(0) / f(first fitted dR): < kMinF0OverFirst = an extrapolated cliff below the data
    double xhi = 1., rlo = 0., rhi = 0.;
};

// Multi-seed fit of the reach-parametrized expo on the points of g with x < xhi (doc D5).
// A in [-5, 0], p in [1, 8] (the 2026-09-07 Step-3 shape restriction), R in [rlo, rhi], C in [clo, chi] or fixed.
inline Fit FitExpoReach(const TGraphErrors* g_all, double xhi, double rlo, double rhi,
                        bool fix_c, double c_fix, double c0, double clo, double chi, double a_seed)
{
    Fit out; out.xhi = xhi; out.rlo = rlo; out.rhi = rhi; out.c_fixed = fix_c;
    TGraphErrors g;
    for (int i = 0, k = 0; i < g_all->GetN(); ++i)
        if (g_all->GetX()[i] < xhi && g_all->GetEY()[i] > 0.) {
            g.SetPoint(k, g_all->GetX()[i], g_all->GetY()[i]); g.SetPointError(k, 0., g_all->GetEY()[i]); ++k;
        }
    const int nfree = fix_c ? 3 : 4;
    if (g.GetN() < nfree + 1) return out;
    TF1 f("f_expo_reach_tmp", ExpoReachFunc, 0., xhi, 4);
    f.SetParNames("A", "R", "p", "C");
    double best = -1.; std::vector<double> bp;
    const double as = (a_seed < -0.01 && a_seed > -4.9) ? a_seed : -0.5;
    for (double rs : {rlo + 0.5 * (rhi - rlo), rlo + 0.2 * (rhi - rlo), rhi - 0.05 * (rhi - rlo)})
        for (double ps : {1.5, 3.0, 6.0}) {
            f.SetParameters(as, rs, ps, fix_c ? c_fix : c0);
            f.SetParLimits(0, -5.0, 0.0); f.SetParLimits(1, rlo, rhi); f.SetParLimits(2, 1.0, 8.0);
            if (fix_c) f.FixParameter(3, c_fix); else f.SetParLimits(3, clo, chi);
            TFitResultPtr r = g.Fit(&f, "QRNS");
            if (!r.Get() || !r->IsValid()) continue;
            if (best < 0. || r->Chi2() < best) { best = r->Chi2(); bp.assign(f.GetParameters(), f.GetParameters() + 4); }
        }
    if (bp.empty()) return out;
    f.SetParameters(bp.data());
    TFitResultPtr r = g.Fit(&f, "QRNS");
    if (!r.Get() || !r->IsValid()) return out;
    out.valid = true;
    out.chi2 = r->Chi2(); out.ndf = (int)r->Ndf(); out.pval = out.ndf > 0 ? TMath::Prob(out.chi2, out.ndf) : -1.;
    out.A = f.GetParameter(0); out.eA = f.GetParError(0);
    out.R = f.GetParameter(1); out.eR = f.GetParError(1);
    out.p = f.GetParameter(2); out.ep = f.GetParError(2);
    out.C = f.GetParameter(3); out.eC = fix_c ? 0. : f.GetParError(3);
    out.lam = Lambda(out.A, out.R, out.p);
    // sigma(lambda) from the covariance of (A, R, p) and a numerical gradient
    {
        const TMatrixDSym cov = r->GetCovarianceMatrix();
        double grad[3];
        const double v[3] = {out.A, out.R, out.p};
        for (int k = 0; k < 3; ++k) {
            double u[3] = {v[0], v[1], v[2]}, d[3] = {v[0], v[1], v[2]};
            const double h = 1e-5 * std::max(1.0, std::fabs(v[k]));
            u[k] += h; d[k] -= h;
            grad[k] = (Lambda(u[0], u[1], u[2]) - Lambda(d[0], d[1], d[2])) / (2. * h);
        }
        double var = 0.;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) var += grad[a] * grad[b] * cov(a, b);
        out.elam = var > 0. ? std::sqrt(var) : 0.;
    }
    const double tol = 1e-4;
    out.r_at_hi = std::fabs(out.R - rhi) < tol; out.r_at_lo = std::fabs(out.R - rlo) < tol;
    out.physical = true;
    for (int k = 0; k <= 200; ++k) if (f.Eval(1.0 * k / 200.) <= 0.) { out.physical = false; break; }
    for (int i = 0; i < g.GetN(); ++i) if (g.GetX()[i] >= out.R) ++out.n_beyond_R;
    { const double ff = f.Eval(g.GetX()[0]); out.f0_over_first = ff > 0. ? f.Eval(0.) / ff : 0.; }
    return out;
}

// POINT GATE (user 2026-12-03, doc D6): a dR point whose DENOMINATOR has Kish N_eff = (sum w)^2 / sum w^2 below
// kMinPointNeff is made of ~1 heavy-weight MC event; its sample-estimated error is meaningless (conditional AND delta-
// method errors both come out tiny), so it would dominate chi2. Such points are EXCLUDED from every pp Step-3 fit / knot
// set and drawn as excluded points. Same projection as DrGroupCellRatio (sub-ranges summed before the ratio).
constexpr double kMinPointNeff = 5.0;
inline TH1D* CellDenNeff(TH3D* hd, const DrAxisGroups& Gpt, const DrAxisGroups& Geta, int iy, int iz, const char* nm)
{
    const int npt = hd->GetYaxis()->GetNbins(), neta = hd->GetZaxis()->GetNbins();
    std::vector<std::pair<int,int>> yr = (iy == 0) ? std::vector<std::pair<int,int>>{{1, npt}} : Gpt.ranges[iy - 1];
    std::vector<std::pair<int,int>> zr = (iz == 0) ? std::vector<std::pair<int,int>>{{1, neta}} : Geta.ranges[iz - 1];
    TH1D* d = nullptr; int idx = 0;
    for (const auto& y : yr) for (const auto& z : zr) {
        TH1D* p = hd->ProjectionX(Form("%s_sub%d", nm, idx++), y.first, y.second, z.first, z.second, "e");
        if (!d) { d = p; d->SetDirectory(nullptr); } else { d->Add(p); delete p; }
    }
    auto* out = (TH1D*)d->Clone(nm);
    out->SetDirectory(nullptr);
    out->Reset();
    for (int i = 1; i <= d->GetNbinsX(); ++i) {
        const double D = d->GetBinContent(i), e = d->GetBinError(i);
        out->SetBinContent(i, (D > 0. && e > 0.) ? (D / e) * (D / e) : 0.);
    }
    delete d;
    return out;
}
inline bool PointGateApplies(const std::string& sample_key, int step, bool nocorr, bool enh_method)
{
    return Applies(sample_key) && step == 3 && nocorr && !enh_method;
}

inline bool CPinned(const Fit& f)
{
    return f.valid && !f.c_fixed && f.eC > 0. && f.eC <= kPinnedMaxErrC && std::fabs(f.C - 1.) <= kPinnedMaxDevC
        && f.n_beyond_R >= kPinnedMinPointsBeyondR;
}
inline bool ShapeSane(const Fit& f) { return f.valid && f.physical && f.f0_over_first >= kMinF0OverFirst; }
inline bool TierGood(const Fit& f) { return ShapeSane(f) && f.pval >= kTierMinP; }

// ---------------------------------------------------------------------------------------------------------------------
// FIT-RANGE RULE tied to the DATA signal-region DeltaR window (pp24_dr_fit_plateau_reach_highpt.md Stage 3, D14; OPT-IN STUDY,
// the nominal fits keep [0, 1] / the tiers' [0, 0.5]). The window q(pT) = the one-sided 2.5 sigma upper-tail DeltaR quantile of
// pp24 data in the crossx signal region (opposite sign, eta^pair-integrated, R6), written by plot_dr_signal_region_quantiles.cxx.
// Per coarse pair-pT bin: x_hi = clamp(g(q), kWindowXhiMin, kWindowXhiMax), g = q + c ("window_add:c") or q * c ("window_mul:c").
// NOMINAL since 2026-12-10 (USER, D15): env MCTRIGEFF_DRFIT_RANGE unset/"" = kDefaultWindowRule; "none" = the pre-D15 ranges
// ([0, 1], tiers [0, kHiPtFitHi]); window_add:<c> / window_mul:<c> = studies. The D6 point gate is applied independently.
constexpr const char* kDefaultWindowRule = "window_add:0.4";
inline const char* SignalRegionDrQuantileFile()
{
    return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/dr_signal_region_quantiles_pp_2024_2mu4_tight.root";
}
constexpr double kWindowXhiMin = 0.5;   // never below the plateau-reach limit T (points beyond the turn-on must exist)
constexpr double kWindowXhiMax = 1.0;   // the measured / application domain
struct WindowFitRange {
    bool on = false;
    bool additive = true;
    double c = 0.;
    std::string token;                  // the env value, stamped into the fit file
    std::unique_ptr<TH1D> q;            // h_q_os_pt (pair_pt_coarse_bins axis)
    // x_hi for the coarse pair-pT bin whose LOW edge is pt_lo (axis checked by the caller against the fit cells)
    double XHi(double pt_lo) const
    {
        const int ib = q->GetXaxis()->FindBin(pt_lo + 1e-6);
        const double qv = q->GetBinContent(ib);
        if (!(qv > 0.)) throw std::runtime_error(Form("DrReach::WindowFitRange: no signal-region quantile for pT bin at %.2f GeV", pt_lo));
        const double g = additive ? qv + c : qv * c;
        return std::min(kWindowXhiMax, std::max(kWindowXhiMin, g));
    }
};
inline WindowFitRange LoadWindowFitRange()
{
    WindowFitRange r;
    const char* ev = std::getenv("MCTRIGEFF_DRFIT_RANGE");
    const std::string t = (ev && *ev) ? std::string(ev) : std::string(kDefaultWindowRule);
    if (t == "none") return r;
    const size_t colon = t.find(':');
    const std::string mode = t.substr(0, colon);
    if (colon == std::string::npos || (mode != "window_add" && mode != "window_mul"))
        throw std::invalid_argument("MCTRIGEFF_DRFIT_RANGE = '" + t + "': expected window_add:<c> or window_mul:<c>");
    r.on = true; r.additive = (mode == "window_add"); r.c = std::stod(t.substr(colon + 1)); r.token = t;
    std::unique_ptr<TFile> f(TFile::Open(SignalRegionDrQuantileFile(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error(std::string("DrReach: cannot open ") + SignalRegionDrQuantileFile());
    auto* h = dynamic_cast<TH1D*>(f->Get("h_q_os_pt"));
    if (!h) throw std::runtime_error(std::string("DrReach: h_q_os_pt missing in ") + SignalRegionDrQuantileFile());
    r.q.reset((TH1D*)h->Clone("drreach_h_q_os_pt"));
    r.q->SetDirectory(nullptr);
    return r;
}

// RATIO-ERROR MODEL of the pp Step-3 points (D16, 2026-12-10): "expected" (opt-in until USER adoption) = Var(N) over ALL pairs of the bin
// (errC/errD histograms, dr_correction_ratio.h SetExpectedRatioErrors); "fired" = the round-7 plug-in A - R*B over the fired pairs.
// Env MCTRIGEFF_DR_ERR_MODEL. Pb+Pb (not Applies) always "fired" (its histograms carry no errC/errD).
// default = the model of the INSTALLED crossx fit files; flip only together with refit + install (doc D16)
constexpr const char* kDefaultErrModel = "fired";
inline bool UseExpectedErrors(const std::string& sample_key)
{
    if (!Applies(sample_key)) return false;
    const char* ev = std::getenv("MCTRIGEFF_DR_ERR_MODEL");
    const std::string m = (ev && *ev) ? std::string(ev) : std::string(kDefaultErrModel);
    if (m != "expected" && m != "fired")
        throw std::invalid_argument("MCTRIGEFF_DR_ERR_MODEL = '" + m + "': expected | fired");
    return m == "expected";
}

}  // namespace DrReach

#endif  // DR_CORRECTION_REACH_H
