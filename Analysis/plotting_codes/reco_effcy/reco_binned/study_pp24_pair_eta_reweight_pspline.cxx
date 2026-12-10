// =================================================================================================
// study_pp24_pair_eta_reweight_pspline.cxx
//
// STUDY (docs/tracking/pp_reco_eff_pair_eta_reweighting.md "P-SPLINE STUDY"): a CONTINUOUS non-parametric eta^pair weight
// (version rw_pspline) compared with the two approved versions ("piecewise smooth" = rw_smooth, "interpolation" = rw_interp;
// D7-D10), all built from the same inputs (the *_kde.root refills of fill_pp24_data_pair_eta_reweight_target.C /
// fill_pp24_fullsim_pair_eta_reweight_ref.C).
//   - Per pT group (build_pp24_pair_eta_reweight.cxx groups / gap classification, included):
//     f(eta) = sum_j a_j B_j(eta), cubic B-splines on uniform knots every 0.1 (= the canonical eta^pair edges).
//   - Data: the RAW (unmerged) 0.1-bin ratios r_i = (D_i/S_D)/(M_i/S_M), sigma_i/r_i = sqrt(1/Neff_D + 1/Neff_M).
//     Model: r_i = UNIFORM average of f over bin i (the per-bin assumption of the other versions). NOT the MC-weighted average:
//     inside gap bins the reco MC density vanishes over part of the bin, there f is unconstrained and oscillates (tried
//     2026-12-10: w < 0 in the crack), while w is applied at TRUTH eta^pair, where those sub-regions are populated.
//   - Penalty: sum_j lambda s_j (a_j - 2 a_{j+1} + a_{j+2})^2; s_j = 1 at plateau knots, rho at gap knots (rho < 1: gap structure
//     allowed, D6), (1 + rho)/2 at a knot between a gap and a plateau bin, 1 at the two boundary knots eta^pair = +-2.2.
//   - (lambda, rho) per group: minimum of AIC = chi^2 + 2 EDF (known errors), EDF = tr(H), 2D log grid. rho fixed at ~0
//     (tried 2026-12-10) rang around the crack (overshoot to 1.29 between bin averages 1.11 / 1.18); rho is data-driven now.
//   - Stat band: Cov(a) = G^-1 B'WB G^-1, G = B'WB + lambda P (sandwich).
//   - N_g for every version: sum_T w weight = sum_T weight at truth fine-bin centres (as the builder).
// Output (data area, NEW files): <PlotDir>/pair_eta_reweight_pspline_compare_<wp>WP.png + _report.txt. Nothing is written to the
// applied-weight files.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):  root -l -b -q 'study_pp24_pair_eta_reweight_pspline.cxx+(true)'
// =================================================================================================
#include "build_pp24_pair_eta_reweight.cxx"
#include <TDecompChol.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TTree.h>

namespace ps {
const std::vector<double> kRhoGrid = {1e-4, 1e-3, 1e-2, 3e-2, 0.1, 0.3, 1.};   // relative penalty at gap knots (AIC-scanned)

// uniform cubic B-spline j on knots t_k = lo + (k - 3) d, support [t_j, t_{j+4})
double B(int j, double x, double lo, double d)
{
    const double u = (x - (lo + (j - 3) * d)) / d;
    if (u < 0 || u >= 4) return 0;
    if (u < 1) return u * u * u / 6;
    if (u < 2) return (-3 * u * u * u + 12 * u * u - 12 * u + 4) / 6;
    if (u < 3) return (3 * u * u * u - 24 * u * u + 60 * u - 44) / 6;
    return (4 - u) * (4 - u) * (4 - u) / 6;
}
}  // namespace ps

void study_pp24_pair_eta_reweight_pspline(bool tight_WP = true, bool bin_average = true)
{
    using namespace rw;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const int npt = ept.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nf = fine.size() - 1;
    const double lo = fine.front(), hi = fine.back(), d = fine[1] - fine[0];
    for (int i = 0; i < nf; ++i)
        if (std::fabs(fine[i + 1] - fine[i] - d) > 1e-9) throw std::runtime_error("eta^pair axis not uniform");
    const int nb = nf + 3;   // number of cubic B-splines
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string fD = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4" + WpSuffix(tight_WP) + "_kde.root";
    const std::string fM = Dir() + "pair_eta_reweight_ref_pp24_full_" + wp + "WP_kde.root";
    TFile fd(fD.c_str()), fm(fM.c_str());
    if (fd.IsZombie() || fm.IsZombie()) throw std::runtime_error("cannot open the _kde inputs");

    std::ostringstream rep;
    rep << "# pp24 eta^pair reweighting P-spline study (" << wp << "): cubic B-splines, knots every " << d
        << ", 2nd-difference penalty (gap knots x rho), (lambda, rho) by min AIC\n# data " << fD << "\n# MC   " << fM << "\n";

    std::vector<Group> G;
    std::vector<double> gedges;
    for (int g = 0; g <= kMergeFromPtBin && g < npt; ++g) {
        const int k0 = g, k1 = (g == kMergeFromPtBin) ? npt : g + 1;
        Group gr;
        gr.label = Form("%.1f < p_{T}^{pair} < %.1f GeV", ept[k0], ept[k1]);
        gr.pt_hi = ept[k1];
        gr.D = Get(fd, "h_pair_eta_fine_trig", k0, k1);
        gr.M = Get(fm, "h_reco_sf2024", k0, k1);
        gr.T = Get(fm, "h_truthT", k0, k1);
        Classify(gr, kGapAccFracNominal);
        MergeRegions(gr, fine, kMaxRelErrNominal);
        gr.nsplit = SplitAtJumps(gr, kJumpSigNominal);
        SmoothPlateaus(gr);
        G.push_back(gr);
        if (gedges.empty()) gedges.push_back(ept[k0]);
        gedges.push_back(ept[k1]);
    }
    const int ng = G.size();

    // uniform bin averages of the basis (midpoint rule, 200 sub-points): A(i, j) = (1/d) int_bin B_j
    //   (bin_average = false: point model f(bin centre) = r_i, comparison variant)
    TMatrixD A1(nf, nb);
    for (int i = 0; i < nf; ++i) {
        if (!bin_average) { for (int j = i; j <= i + 3; ++j) A1(i, j) = ps::B(j, fine[i] + 0.5 * d, lo, d); continue; }
        for (int k = 0; k < 200; ++k) {
            const double x = fine[i] + (k + 0.5) * d / 200;
            for (int j = i; j <= i + 3; ++j) A1(i, j) += ps::B(j, x, lo, d) / 200;
        }
    }
    const std::vector<TMatrixD> A(ng, A1);

    const double dx = 0.002;
    const int nx = (int)std::lround((hi - lo) / dx);
    std::vector<std::vector<double>> xs(ng), wS(ng), wI(ng), wP(ng), eP(ng);
    std::vector<std::vector<Point>> raw(ng);
    std::vector<double> NS(ng), NI(ng), NP(ng);
    for (int g = 0; g < ng; ++g) {
        const Group& q = G[g];
        Group qc = q; Classify(qc, kGapAccFracNominal);   // unsplit gap / plateau classes
        // raw unmerged ratios
        std::vector<int> use;
        for (int i = 0; i < nf; ++i) { raw[g].push_back(MakePoint(q, fine, i, i + 1)); if (raw[g][i].r > 0) use.push_back(i); }
        // penalty weights: row j centred on knot x_j = lo + j d (between bins j-1 and j)
        auto isgap = [&](int i) { i = std::max(0, std::min(nf - 1, i)); return qc.A[i] < kGapAccFracNominal; };
        auto Pen = [&](double rho) {
            TMatrixDSym P(nb);
            for (int j = 0; j + 2 < nb; ++j) {
                const bool boundary = (j == 0 || j == nf);   // centre knot at eta^pair = -2.2 / +2.2
                const double s = boundary ? 1. : 0.5 * ((isgap(j - 1) ? rho : 1.) + (isgap(j) ? rho : 1.));
                const double c[3] = {1, -2, 1};
                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) P(j + a, j + b) += s * c[a] * c[b];
            }
            return P;
        };
        TMatrixDSym BWB(nb); TVectorD BWr(nb);
        for (int i : use) {
            const double wi = 1. / (raw[g][i].er * raw[g][i].er);
            for (int a = 0; a < nb; ++a) {
                BWr(a) += A[g](i, a) * wi * raw[g][i].r;
                for (int b = 0; b < nb; ++b) BWB(a, b) += A[g](i, a) * wi * A[g](i, b);
            }
        }
        auto solve = [&](double lam, double rho, TVectorD& coef, TMatrixD& Gi, double& chi2, double& edf) {
            TMatrixDSym Gm(BWB); Gm += Pen(rho) *= lam;
            TDecompChol ch(Gm);
            if (!ch.Decompose()) return false;
            Gi.ResizeTo(nb, nb); Gi = TMatrixD(TMatrixD::kInverted, TMatrixD(Gm));
            coef.ResizeTo(nb); coef = Gi * BWr;
            TMatrixD H = Gi * TMatrixD(BWB);
            edf = 0; for (int a = 0; a < nb; ++a) edf += H(a, a);
            chi2 = 0;
            for (int i : use) {
                double f = 0; for (int a = 0; a < nb; ++a) f += A[g](i, a) * coef(a);
                chi2 += std::pow((raw[g][i].r - f) / raw[g][i].er, 2);
            }
            return true;
        };
        double best = -1, bestRho = -1, bestAIC = 1e99;
        std::ostringstream scan;
        for (double rho : ps::kRhoGrid) {
            double bl = -1, ba = 1e99, bc = 0, be = 0;
            for (double lam = 1e-2; lam <= 1e6; lam *= std::pow(10., 0.25)) {
                TVectorD c; TMatrixD Gi; double chi2, edf;
                if (!solve(lam, rho, c, Gi, chi2, edf)) continue;
                const double aic = chi2 + 2 * edf;
                if (aic < ba) { ba = aic; bl = lam; bc = chi2; be = edf; }
                if (aic < bestAIC) { bestAIC = aic; best = lam; bestRho = rho; }
            }
            scan << Form("  rho %.0e: lambda %.3g chi2 %.1f EDF %.1f AIC %.1f\n", rho, bl, bc, be, ba);
        }
        if (best < 0) throw std::runtime_error("P-spline: no valid lambda for " + q.label);
        TVectorD coef; TMatrixD Gi; double chi2, edf;
        solve(best, bestRho, coef, Gi, chi2, edf);
        const TMatrixD Cov = Gi * TMatrixD(BWB) * Gi;
        auto fP = [&](double eta, double* err) {
            double f = 0; std::vector<std::pair<int, double>> bv;
            for (int j = 0; j < nb; ++j) { const double b = ps::B(j, eta, lo, d); if (b != 0) { f += b * coef(j); bv.push_back({j, b}); } }
            if (err) { double v = 0; for (auto& x : bv) for (auto& y : bv) v += x.second * y.second * Cov(x.first, y.first); *err = std::sqrt(v); }
            return f;
        };
        std::vector<double> p0, p1, x, y;
        SmoothForm(q, p0, p1);
        InterpForm(q, x, y);
        const bool graph = q.pt_hi <= kInterpBelowPt + 1e-6;
        auto fS = [&](double eta) { int i = 0; while (i + 1 < nf && eta >= fine[i + 1]) ++i; return p0[i] + p1[i] * eta; };
        auto fI = [&](double eta) {
            if (!graph) return fS(eta);
            if (eta <= x.front()) return y.front();
            if (eta >= x.back()) return y.back();
            size_t k = 1; while (x[k] < eta) ++k;
            return y[k - 1] + (eta - x[k - 1]) / (x[k] - x[k - 1]) * (y[k] - y[k - 1]);
        };
        double sT = 0, sS = 0, sI = 0, sP = 0;
        for (int i = 0; i < nf; ++i) {
            const double c = 0.5 * (fine[i] + fine[i + 1]);
            sT += q.T[i].s; sS += q.T[i].s * fS(c); sI += q.T[i].s * fI(c); sP += q.T[i].s * fP(c, nullptr);
        }
        NS[g] = sT / sS; NI[g] = sT / sI; NP[g] = sT / sP;
        double maxrel = 0, xmax = 0, minw = 1e9, maxw = 0;
        for (int j = 0; j <= nx; ++j) {
            const double e = std::min(lo + j * dx, hi - 1e-9);
            double er; const double f = fP(e, &er);
            xs[g].push_back(e); wS[g].push_back(fS(e)); wI[g].push_back(fI(e)); wP[g].push_back(f); eP[g].push_back(er);
            if (er / f > maxrel) { maxrel = er / f; xmax = e; }
            minw = std::min(minw, f); maxw = std::max(maxw, f);
        }
        // chi^2 of each version vs the raw unmerged ratios, model = uniform bin average (exact for the spline,
        // sampled at 0.002 for the piecewise / interpolation versions)
        double cS = 0, cI = 0, maxd = 0, xd = 0;
        for (int i : use) {
            double aS = 0, aI = 0, aP = 0; int na = 0;
            for (size_t j = 0; j < xs[g].size(); ++j)
                if (xs[g][j] >= fine[i] && xs[g][j] < fine[i + 1]) { aS += wS[g][j]; aI += wI[g][j]; aP += wP[g][j]; ++na; }
            aS /= na; aI /= na; aP /= na;
            cS += std::pow((raw[g][i].r - aS) / raw[g][i].er, 2); cI += std::pow((raw[g][i].r - aI) / raw[g][i].er, 2);
            if (std::fabs(aP / aS - 1) > maxd) { maxd = std::fabs(aP / aS - 1); xd = 0.5 * (fine[i] + fine[i + 1]); }
        }
        rep << Form("\n[%s] %zu raw bins; lambda %.3g, rho %.0e, EDF %.1f, chi2 %.1f (AIC %.1f); w range [%.3f, %.3f]\n",
                    q.label.c_str(), use.size(), best, bestRho, edf, chi2, bestAIC, minw, maxw);
        rep << "  AIC scan (best lambda per rho):\n" << scan.str();
        rep << Form("  N_g: piecewise smooth %.4f  interpolation %.4f  P-spline %.4f\n", NS[g], NI[g], NP[g]);
        rep << Form("  chi2 vs raw unmerged (bin-averaged): piecewise smooth %.1f  interpolation %.1f  P-spline %.1f\n", cS, cI, chi2);
        rep << Form("  P-spline max sigma_w/w %.3f at eta %+.3f; max |P-spline/piecewise smooth - 1| (bin avg) %.3f at eta %+.2f\n",
                    maxrel, xmax, maxd, xd);
        rep << "  eta : raw | piecewise interpolation P-spline+-err (shape, no N_g)\n";
        for (double e : {-2.15, -1.95, -1.15, -1.05, -0.55, -0.05, 0.05, 0.55, 1.05, 1.15, 1.95, 2.15}) {
            const int i = std::min(nf - 1, (int)((e - lo) / d));
            const int j = (int)std::lround((e - lo) / dx);
            rep << Form("  %+.2f: %.3f+-%.3f | %.3f %.3f %.3f+-%.3f\n", e, raw[g][i].r, raw[g][i].er, wS[g][j], wI[g][j], wP[g][j], eP[g][j]);
        }
    }
    const std::string rep_s = rep.str();
    std::cout << rep_s;

    // ---- plot: per group, top = D, M raw shapes; bottom = raw ratio + piecewise smooth, interpolation, P-spline (shape, unit area)
    const std::string pd = PlotDir(tight_WP);
    gSystem->mkdir(pd.c_str(), kTRUE);
    const std::string base = pd + "pair_eta_reweight_pspline_compare_" + wp + "WP" + (bin_average ? "" : "_pointmodel");
    { std::ofstream(base + "_report.txt") << rep_s; }
    const int ncol = (int)std::ceil(std::sqrt((double)ng)), nrow = (int)std::ceil((double)ng / ncol);
    TCanvas c("c", "", 700 * ncol, 680 * nrow);
    c.Divide(ncol, nrow);
    std::vector<TObject*> keep;
    for (int g = 0; g < ng; ++g) {
        const Group& q = G[g];
        Group qc = q; Classify(qc, kGapAccFracNominal);
        c.cd(g + 1);
        auto* top = new TPad(Form("t%d", g), "", 0, 0.40, 1, 1); top->SetBottomMargin(0.02); top->SetLeftMargin(0.15); top->SetRightMargin(0.03); top->Draw();
        auto* bot = new TPad(Form("b%d", g), "", 0, 0, 1, 0.40); bot->SetTopMargin(0.03); bot->SetBottomMargin(0.28); bot->SetLeftMargin(0.15); bot->SetRightMargin(0.03); bot->Draw();
        keep.push_back(top); keep.push_back(bot);
        const double sD = Sum(q.D), sM = Sum(q.M);
        auto* hD = new TH1D(Form("hD%d", g), "", nf, fine.data());
        auto* hM = new TH1D(Form("hM%d", g), "", nf, fine.data());
        for (int i = 0; i < nf; ++i) {
            hD->SetBinContent(i + 1, q.D[i].s / sD / d); hD->SetBinError(i + 1, std::sqrt(q.D[i].s2) / sD / d);
            hM->SetBinContent(i + 1, q.M[i].s / sM / d); hM->SetBinError(i + 1, std::sqrt(q.M[i].s2) / sM / d);
        }
        keep.push_back(hD); keep.push_back(hM);
        top->cd();
        double ymax = 0; for (int i = 1; i <= nf; ++i) ymax = std::max(ymax, std::max(hD->GetBinContent(i) + hD->GetBinError(i), hM->GetBinContent(i)));
        hM->SetMaximum(1.5 * ymax); hM->SetMinimum(0);
        hM->GetYaxis()->SetTitle("(1/N) dN/d#eta^{pair}"); hM->GetYaxis()->SetTitleSize(0.065); hM->GetYaxis()->SetLabelSize(0.055);
        hM->GetYaxis()->SetTitleOffset(1.1); hM->GetXaxis()->SetLabelSize(0);
        hM->SetLineColor(kAzure + 2); hM->SetLineWidth(2); hM->Draw("hist");
        hD->SetMarkerStyle(20); hD->SetMarkerSize(0.7); hD->SetLineColor(kBlack); hD->Draw("e1 same");
        TLatex lt; lt.SetNDC(); lt.SetTextSize(0.06);
        lt.DrawLatex(0.19, 0.85, q.label.c_str());
        auto* leg = new TLegend(0.55, 0.76, 0.97, 0.92); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.048);
        leg->AddEntry(hD, "data, trigger-corrected", "pe");
        leg->AddEntry(hM, "Pythia fullsim, reco #times SF", "l");
        leg->Draw(); keep.push_back(leg);

        bot->cd();
        auto* fr = new TH1D(Form("fr%d", g), "", nf, fine.data());
        fr->SetMinimum(0.6); fr->SetMaximum(1.5);
        fr->GetXaxis()->SetTitle("#eta^{pair}"); fr->GetXaxis()->SetTitleSize(0.11); fr->GetXaxis()->SetLabelSize(0.09);
        fr->GetXaxis()->SetTitleOffset(1.05);
        fr->GetYaxis()->SetTitle("data / MC"); fr->GetYaxis()->SetTitleSize(0.09); fr->GetYaxis()->SetLabelSize(0.08);
        fr->GetYaxis()->SetTitleOffset(0.75); fr->GetYaxis()->SetNdivisions(505);
        fr->Draw("axis"); keep.push_back(fr);
        TBox* boxref = nullptr;
        for (const auto& R : qc.reg) {
            if (!R.gap) continue;
            auto* b = new TBox(fine[R.i0], 0.6, fine[R.i1], 1.5); b->SetFillColorAlpha(kGray, 0.45); b->SetLineWidth(0);
            b->Draw(); keep.push_back(b); boxref = b;
        }
        fr->Draw("axis same");
        auto* l1 = new TLine(lo, 1, hi, 1); l1->SetLineStyle(3); l1->Draw(); keep.push_back(l1);
        auto* band = new TGraph();
        for (size_t j = 0; j < xs[g].size(); ++j) band->AddPoint(xs[g][j], wP[g][j] + eP[g][j]);
        for (size_t j = xs[g].size(); j-- > 0;) band->AddPoint(xs[g][j], wP[g][j] - eP[g][j]);
        band->SetFillColorAlpha(kAzure + 1, 0.30); band->SetLineWidth(0); band->Draw("f same"); keep.push_back(band);
        auto* gs = new TGraphErrors();
        for (int i = 0; i < nf; ++i) {
            if (raw[g][i].r <= 0) continue;
            const int ip = gs->GetN();
            gs->SetPoint(ip, 0.5 * (fine[i] + fine[i + 1]), raw[g][i].r); gs->SetPointError(ip, 0., raw[g][i].er);
        }
        gs->SetMarkerStyle(20); gs->SetMarkerSize(0.6); gs->Draw("pe same"); keep.push_back(gs);
        auto mk = [&](const std::vector<double>& v, int col, int sty, int wid) {
            auto* gr = new TGraph(); for (size_t j = 0; j < xs[g].size(); ++j) gr->AddPoint(xs[g][j], v[j]);
            gr->SetLineColor(col); gr->SetLineStyle(sty); gr->SetLineWidth(wid); gr->Draw("l same"); keep.push_back(gr); return gr;
        };
        auto* gS = mk(wS[g], kOrange + 7, 1, 2);
        TGraph* gI = (q.pt_hi <= kInterpBelowPt + 1e-6) ? mk(wI[g], kGreen + 2, 2, 2) : nullptr;
        auto* gP = mk(wP[g], kAzure + 2, 1, 2);
        auto* lf = new TLegend(0.17, 0.80, 0.97, 0.97); lf->SetBorderSize(0); lf->SetFillStyle(0); lf->SetTextSize(0.068); lf->SetNColumns(3);
        lf->AddEntry(gs, "data / MC", "pe");
        lf->AddEntry(gS, "piecewise smooth", "l");
        if (gI) lf->AddEntry(gI, "interpolation", "l");
        lf->AddEntry(gP, "P-spline", "l");
        lf->AddEntry(band, "P-spline stat.", "f");
        if (boxref) lf->AddEntry(boxref, "gap bins", "f");
        lf->Draw(); keep.push_back(lf);
    }
    c.SaveAs((base + ".png").c_str());
    for (auto* o : keep) delete o;
    std::cout << "[pspline] -> " << base << ".png\n";
}
