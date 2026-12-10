// =================================================================================================
// pair_eta_reweight_pspline.h -- the P-SPLINE eta^pair weight (version rw_pspline) of the pp24 reco-efficiency reweighting
// (docs/tracking/pp_reco_eff_pair_eta_reweighting.md R10). Included by build_pp24_pair_eta_reweight.cxx (after namespace rw)
// and, through it, by study_pp24_pair_eta_reweight_pspline.cxx. Per pT group:
//   f(eta) = sum_j a_j B_j(eta), cubic B-splines on uniform knots every 0.1 (= the canonical eta^pair edges), nb = nbins + 3.
//   Data: RAW (unmerged) 0.1-bin ratios r_i = (D_i/S_D)/(M_i/S_M), sigma_i/r_i = sqrt(1/Neff_D + 1/Neff_M) (rw::MakePoint).
//   Model: r_i = UNIFORM average of f over bin i (bin_average = false: f at the bin centre, comparison only). NOT the MC-weighted
//     average: inside gap bins the reco MC density vanishes over part of the bin, f is unconstrained there (w < 0 in the crack,
//     tried 2026-12-10) while w is applied at TRUTH eta^pair, where those sub-regions are populated.
//   Penalty: lambda sum_j s_j (a_j - 2 a_{j+1} + a_{j+2})^2; s_j = 1 between plateau bins, rho between gap bins (rw::Classify,
//     A/A_75% < 0.8), (1 + rho)/2 at a gap/plateau knot, 1 at the two boundary knots eta^pair = +-2.2.
//   (lambda, rho): minimum of AIC = chi^2 + 2 EDF (known errors), EDF = tr(H); lambda 1e-2..1e6 in 10^0.25 steps, rho in kRhoGrid.
//   Stat band: Cov(a) = G^-1 A'WA G^-1, G = A'WA + lambda P.
// =================================================================================================
#ifndef PAIR_ETA_REWEIGHT_PSPLINE_H
#define PAIR_ETA_REWEIGHT_PSPLINE_H
#include <TDecompChol.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>

namespace ps {
const std::vector<double> kRhoGrid = {1e-4, 1e-3, 1e-2, 3e-2, 0.1, 0.3, 1.};   // relative penalty at gap knots (AIC-scanned)

// uniform cubic B-spline j on knots t_k = lo + (k - 3) d, support [t_j, t_{j+4})
inline double B(int j, double x, double lo, double d)
{
    const double u = (x - (lo + (j - 3) * d)) / d;
    if (u < 0 || u >= 4) return 0;
    if (u < 1) return u * u * u / 6;
    if (u < 2) return (-3 * u * u * u + 12 * u * u - 12 * u + 4) / 6;
    if (u < 3) return (3 * u * u * u - 24 * u * u + 60 * u - 44) / 6;
    return (4 - u) * (4 - u) * (4 - u) / 6;
}

struct Fit {
    int nb = 0;
    double lo = 0, d = 0, lambda = -1, rho = -1, chi2 = 0, edf = 0, aic = 0;
    TVectorD coef;
    TMatrixD cov;
    std::vector<rw::Point> raw;   // the raw unmerged 0.1-bin ratios (fit input)
    std::vector<int> use;         // bins with r > 0
    std::string scan;             // best lambda per rho
    double Eval(double eta, double* err = nullptr) const   // unnormalised f(eta)
    {
        double f = 0;
        std::vector<std::pair<int, double>> bv;
        for (int j = 0; j < nb; ++j) { const double b = B(j, eta, lo, d); if (b != 0) { f += b * coef(j); bv.push_back({j, b}); } }
        if (err) { double v = 0; for (auto& x : bv) for (auto& y : bv) v += x.second * y.second * cov(x.first, y.first); *err = std::sqrt(v); }
        return f;
    }
};

inline Fit FitGroup(const rw::Group& q, const std::vector<double>& fine, bool bin_average = true,
                    double gap_frac = rw::kGapAccFracNominal)
{
    Fit F;
    const int nf = fine.size() - 1;
    F.lo = fine.front(); F.d = fine[1] - fine[0];
    for (int i = 0; i < nf; ++i)
        if (std::fabs(fine[i + 1] - fine[i] - F.d) > 1e-9) throw std::runtime_error("ps::FitGroup: eta^pair axis not uniform");
    if ((int)q.A.size() != nf) throw std::runtime_error("ps::FitGroup: group not classified");
    const int nb = F.nb = nf + 3;
    TMatrixD A(nf, nb);   // bin averages (midpoint rule, 200 sub-points) or bin-centre values of the basis
    for (int i = 0; i < nf; ++i) {
        if (!bin_average) { for (int j = i; j <= i + 3; ++j) A(i, j) = B(j, fine[i] + 0.5 * F.d, F.lo, F.d); continue; }
        for (int k = 0; k < 200; ++k) {
            const double x = fine[i] + (k + 0.5) * F.d / 200;
            for (int j = i; j <= i + 3; ++j) A(i, j) += B(j, x, F.lo, F.d) / 200;
        }
    }
    for (int i = 0; i < nf; ++i) { F.raw.push_back(rw::MakePoint(q, fine, i, i + 1)); if (F.raw[i].r > 0) F.use.push_back(i); }
    auto isgap = [&](int i) { i = std::max(0, std::min(nf - 1, i)); return q.A[i] < gap_frac; };
    auto Pen = [&](double rho) {
        TMatrixDSym P(nb);
        for (int j = 0; j + 2 < nb; ++j) {   // row j centred on knot x_j = lo + j d (between bins j-1 and j)
            const bool boundary = (j == 0 || j == nf);
            const double s = boundary ? 1. : 0.5 * ((isgap(j - 1) ? rho : 1.) + (isgap(j) ? rho : 1.));
            const double c[3] = {1, -2, 1};
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) P(j + a, j + b) += s * c[a] * c[b];
        }
        return P;
    };
    TMatrixDSym AWA(nb); TVectorD AWr(nb);
    for (int i : F.use) {
        const double wi = 1. / (F.raw[i].er * F.raw[i].er);
        for (int a = 0; a < nb; ++a) {
            AWr(a) += A(i, a) * wi * F.raw[i].r;
            for (int b = 0; b < nb; ++b) AWA(a, b) += A(i, a) * wi * A(i, b);
        }
    }
    auto solve = [&](double lam, double rho, TVectorD& coef, TMatrixD& Gi, double& chi2, double& edf) {
        TMatrixDSym Gm(AWA); Gm += Pen(rho) *= lam;
        TDecompChol ch(Gm);
        if (!ch.Decompose()) return false;
        Gi.ResizeTo(nb, nb); Gi = TMatrixD(TMatrixD::kInverted, TMatrixD(Gm));
        coef.ResizeTo(nb); coef = Gi * AWr;
        const TMatrixD H = Gi * TMatrixD(AWA);
        edf = 0; for (int a = 0; a < nb; ++a) edf += H(a, a);
        chi2 = 0;
        for (int i : F.use) {
            double f = 0; for (int a = 0; a < nb; ++a) f += A(i, a) * coef(a);
            chi2 += std::pow((F.raw[i].r - f) / F.raw[i].er, 2);
        }
        return true;
    };
    double bestAIC = 1e99;
    std::ostringstream scan;
    for (double rho : kRhoGrid) {
        double bl = -1, ba = 1e99, bc = 0, be = 0;
        for (double lam = 1e-2; lam <= 1e6; lam *= std::pow(10., 0.25)) {
            TVectorD c; TMatrixD Gi; double chi2, edf;
            if (!solve(lam, rho, c, Gi, chi2, edf)) continue;
            const double aic = chi2 + 2 * edf;
            if (aic < ba) { ba = aic; bl = lam; bc = chi2; be = edf; }
            if (aic < bestAIC) { bestAIC = aic; F.lambda = lam; F.rho = rho; }
        }
        scan << Form("  rho %.0e: lambda %.3g chi2 %.1f EDF %.1f AIC %.1f\n", rho, bl, bc, be, ba);
    }
    if (F.lambda < 0) throw std::runtime_error("ps::FitGroup: no valid lambda for " + q.label);
    F.scan = scan.str();
    TMatrixD Gi;
    solve(F.lambda, F.rho, F.coef, Gi, F.chi2, F.edf);
    F.aic = bestAIC;
    F.cov.ResizeTo(nb, nb);
    F.cov = Gi * TMatrixD(AWA) * Gi;
    return F;
}
}  // namespace ps
#endif
