// =================================================================================================
// study_pp24_pair_eta_reweight_kde.cxx
//
// STUDY (docs/tracking/pp_reco_eff_pair_eta_reweighting.md "KDE STUDY"): Gaussian kernel density estimate (KDE) of the data
// target D and the MC reference M reco eta^pair distributions, w_KDE = N_g * (KDE_D / S_D) / (KDE_M / S_M), compared with the
// two approved smoothing schemes applied to the ratio itself (rw_smooth, rw_interp; D7-D10), ALL built from the same inputs
// (the *_kde.root refills of fill_pp24_data_pair_eta_reweight_target.C / fill_pp24_fullsim_pair_eta_reweight_ref.C).
//   - pT groups, classes (gap / plateau), min-stat merging, breakpoints, plateau fits: build_pp24_pair_eta_reweight.cxx (included).
//   - KDE: unbinned per-pair eta^pair (pre-binned at 0.001, << h), weights = the per-pair weights of §3a/§3b.
//     ONE common bandwidth per group h_g = max(h_D, h_M); h per sample = weighted least-squares cross-validation (lscv,
//     leave-one-pair-out) or Silverman 0.9 min(sigma, IQR/1.34) N_eff^-1/5 (Kish N_eff):
//     with a common kernel a constant data/MC ratio is reproduced exactly (w_KDE = Nadaraya-Watson kernel average of r).
//   - stat error of w_KDE: sigma_r/r = sqrt(V_D/f_D^2 + V_M/f_M^2), V = sum w_i^2 K^2.
//   - MIN STATISTICS (adaptive = true; the KDE analogue of §3e merging): at each eta the bandwidth is widened from h_g in
//     x1.12 steps until sigma_w/w <= kMaxRelErrNominal (10 %); the top-panel densities use the same local h(eta).
//   - N_g for every version: sum_T w weight = sum_T weight at truth fine-bin centres (as the builder).
// Output (data area): <PlotDir>/pair_eta_reweight_kde_compare_<wp>WP_<bw>[_minstat].png + _report.txt. Nothing is written to the
// applied-weight files.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'study_pp24_pair_eta_reweight_kde.cxx+(true, "lscv", true)'   (bw lscv/silverman, adaptive min-stat)
// =================================================================================================
#include "build_pp24_pair_eta_reweight.cxx"
#include <TTree.h>

namespace kde {
const double kPre = 0.001;   // pre-binning of the unbinned eta^pair (rms 0.0003 << h)

struct Sample {               // pre-binned unbinned sample of one pT group
    std::vector<double> s, s2;
    double sum = 0, neff = 0, h = 0;
};

// weighted quantile / std of the pre-binned sample
double Quantile(const Sample& S, double lo, double q)
{
    double c = 0;
    for (size_t i = 0; i < S.s.size(); ++i) { c += S.s[i]; if (c >= q * S.sum) return lo + (i + 0.5) * kPre; }
    return lo + S.s.size() * kPre;
}

Sample Fill(TTree& t, double ptlo, double pthi, double lo, double hi)
{
    Sample S;
    const int n = (int)std::lround((hi - lo) / kPre);
    S.s.assign(n, 0); S.s2.assign(n, 0);
    double eta, pt, w;
    t.SetBranchAddress("pair_eta", &eta); t.SetBranchAddress("pair_pt", &pt); t.SetBranchAddress("w", &w);
    double sw2 = 0, sx = 0, sxx = 0;
    for (Long64_t e = 0; e < t.GetEntries(); ++e) {
        t.GetEntry(e);
        if (pt < ptlo || pt >= pthi || eta < lo || eta >= hi) continue;
        const int i = std::min(n - 1, (int)((eta - lo) / kPre));
        S.s[i] += w; S.s2[i] += w * w; S.sum += w; sw2 += w * w; sx += w * eta; sxx += w * eta * eta;
    }
    S.neff = S.sum * S.sum / sw2;
    const double mean = sx / S.sum, sig = std::sqrt(sxx / S.sum - mean * mean);
    const double iqr = Quantile(S, lo, 0.75) - Quantile(S, lo, 0.25);
    S.h = 0.9 * std::min(sig, iqr / 1.34) * std::pow(S.neff, -0.2);
    return S;
}

// Weighted least-squares cross-validation score (normalised density): LSCV(h) = int f^2 - 2 sum_i w_i f_{-i}(x_i) / W,
// f_{-i} = leave-one-pair-out (the pair's own kernel removed; pairs sharing a 0.001 pre-bin count as distinct pairs).
double LSCV(const Sample& S, double h)
{
    const int n = S.s.size();
    const int m = std::min(n, (int)(8 * h / kPre) + 1);
    std::vector<double> k1(m), k2(m);   // phi_h and phi_{sqrt2 h} at lag j*kPre
    for (int j = 0; j < m; ++j) {
        const double d = j * kPre;
        k1[j] = std::exp(-0.5 * d * d / (h * h)) / (std::sqrt(2 * M_PI) * h);
        k2[j] = std::exp(-0.25 * d * d / (h * h)) / (std::sqrt(4 * M_PI) * h);
    }
    double a = 0, b = 0;
    for (int i = 0; i < n; ++i) {
        if (S.s[i] == 0) continue;
        double c1 = 0, c2 = 0;
        for (int j = std::max(0, i - m + 1); j < std::min(n, i + m); ++j) { const int l = std::abs(i - j); c1 += S.s[j] * k1[l]; c2 += S.s[j] * k2[l]; }
        a += S.s[i] * c2;
        b += S.s[i] * c1 - S.s2[i] * k1[0];   // remove each pair's own kernel
    }
    return a / (S.sum * S.sum) - 2 * b / (S.sum * S.sum);
}
double LscvBandwidth(const Sample& S, std::string& scan)
{
    double best = 0, bs = 1e99;
    std::ostringstream o;
    for (double h = 0.010; h <= 0.3001; h *= 1.12) {
        const double v = LSCV(S, h);
        o << Form(" %.3f:%.5f", h, v);
        if (v < bs) { bs = v; best = h; }
    }
    scan = o.str();
    return best;
}

// f(x) = sum w K_h(x - eta), V(x) = sum w^2 K_h^2, over pre-bins with centre in [a, b)
void Eval(const Sample& S, double lo, double h, double x, double a, double b, double& f, double& V)
{
    f = 0; V = 0;
    const double c = 1. / (std::sqrt(2 * M_PI) * h);
    const int i0 = std::max(0, (int)((std::max(a, x - 6 * h) - lo) / kPre));
    const int i1 = std::min((int)S.s.size(), (int)((std::min(b, x + 6 * h) - lo) / kPre) + 1);
    for (int i = i0; i < i1; ++i) {
        const double xc = lo + (i + 0.5) * kPre;
        if (xc < a || xc >= b) continue;
        const double k = c * std::exp(-0.5 * std::pow((x - xc) / h, 2));
        f += S.s[i] * k; V += S.s2[i] * k * k;
    }
}
}  // namespace kde

void study_pp24_pair_eta_reweight_kde(bool tight_WP = true, std::string bw = "lscv", bool adaptive = true)
{
    using namespace rw;
    if (bw != "silverman" && bw != "lscv") throw std::runtime_error("bw must be silverman or lscv");
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const int npt = ept.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nf = fine.size() - 1;
    const double lo = fine.front(), hi = fine.back();
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string fD = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4" + WpSuffix(tight_WP) + "_kde.root";
    const std::string fM = Dir() + "pair_eta_reweight_ref_pp24_full_" + wp + "WP_kde.root";
    TFile fd(fD.c_str()), fm(fM.c_str());
    if (fd.IsZombie() || fm.IsZombie()) throw std::runtime_error("cannot open the _kde inputs");
    auto* tD = dynamic_cast<TTree*>(fd.Get("kde_pairs"));
    auto* tM = dynamic_cast<TTree*>(fm.Get("kde_pairs"));
    if (!tD || !tM) throw std::runtime_error("kde_pairs tree missing (run the fillers with kde_tree = true)");

    std::ostringstream rep;
    rep << "# pp24 eta^pair reweighting KDE study (" << wp << "), bandwidth " << bw << (adaptive ? " + local min-stat widening" : "") << "\n# data " << fD << "\n# MC   " << fM << "\n";
    std::vector<Group> G;
    std::vector<double> gedges;
    std::vector<kde::Sample> SD, SM;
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
        SD.push_back(kde::Fill(*tD, ept[k0], ept[k1], lo, hi));
        SM.push_back(kde::Fill(*tM, ept[k0], ept[k1], lo, hi));
        if (bw == "lscv") {
            std::string scD, scM;
            const double hs_D = SD.back().h, hs_M = SM.back().h;
            SD.back().h = kde::LscvBandwidth(SD.back(), scD);
            SM.back().h = kde::LscvBandwidth(SM.back(), scM);
            rep << Form("# group %d Silverman h_D %.4f h_M %.4f; LSCV h_D %.4f h_M %.4f\n#   LSCV scan D:%s\n#   LSCV scan M:%s\n", g,
                        hs_D, hs_M, SD.back().h, SM.back().h, scD.c_str(), scM.c_str());
        }
        // tree <-> histogram consistency (same refill)
        const double rD = SD.back().sum / Sum(gr.D), rM = SM.back().sum / Sum(gr.M);
        if (std::fabs(rD - 1) > 1e-6 || std::fabs(rM - 1) > 1e-6)
            throw std::runtime_error(Form("tree/hist sum mismatch group %d: %.8f %.8f", g, rD, rM));
    }
    const int ng = G.size();

    // ---- the three versions as functions of eta (unnormalised shape ratio) + N_g
    const double dx = 0.002;
    const int nx = (int)std::lround((hi - lo) / dx);
    std::vector<std::vector<double>> xs(ng), wS(ng), wI(ng), wK(ng), eK(ng), hX(ng);
    std::vector<double> NS(ng), NI(ng), NK(ng), hG(ng);
    for (int g = 0; g < ng; ++g) {
        const Group& q = G[g];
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
        hG[g] = std::max(SD[g].h, SM[g].h);
        auto fK = [&](double eta, double* err, double* hused = nullptr) {
            double fdv, vd, fmv, vm, r = 0, e = 0, h = hG[g];
            for (;; h *= 1.12) {
                kde::Eval(SD[g], lo, h, eta, lo, hi, fdv, vd);
                kde::Eval(SM[g], lo, h, eta, lo, hi, fmv, vm);
                r = (fdv / SD[g].sum) / (fmv / SM[g].sum);
                e = r * std::sqrt(vd / (fdv * fdv) + vm / (fmv * fmv));
                if (!adaptive || e <= kMaxRelErrNominal * r || h > 2.0) break;
            }
            if (err) *err = e;
            if (hused) *hused = h;
            return r;
        };
        double sT = 0, sS = 0, sI = 0, sK = 0;
        for (int i = 0; i < nf; ++i) {
            const double c = 0.5 * (fine[i] + fine[i + 1]);
            sT += q.T[i].s; sS += q.T[i].s * fS(c); sI += q.T[i].s * fI(c); sK += q.T[i].s * fK(c, nullptr);
        }
        NS[g] = sT / sS; NI[g] = sT / sI; NK[g] = sT / sK;
        double maxrel = 0, xmax = 0, hmax = 0, xh = 0; int nwide = 0;
        for (int j = 0; j <= nx; ++j) {
            const double e = std::min(lo + j * dx, hi - 1e-9);
            double er, hu; const double r = fK(e, &er, &hu);
            xs[g].push_back(e); wS[g].push_back(fS(e)); wI[g].push_back(fI(e)); wK[g].push_back(r); eK[g].push_back(er); hX[g].push_back(hu);
            if (er / r > maxrel) { maxrel = er / r; xmax = e; }
            if (hu > hG[g] * 1.001) ++nwide;
            if (hu > hmax) { hmax = hu; xh = e; }
        }
        // per-fine-bin comparison: raw ratio vs each version (bin-averaged)
        double chiS = 0, chiI = 0, chiK = 0; int nb = 0;
        double maxdKS = 0, xdKS = 0;
        for (int i = 0; i < nf; ++i) {
            const Point p = MakePoint(q, fine, i, i + 1);
            if (p.r <= 0) continue;
            double aS = 0, aI = 0, aK = 0; int na = 0;
            for (size_t j = 0; j < xs[g].size(); ++j)
                if (xs[g][j] >= fine[i] && xs[g][j] < fine[i + 1]) { aS += wS[g][j]; aI += wI[g][j]; aK += wK[g][j]; ++na; }
            aS /= na; aI /= na; aK /= na;
            chiS += std::pow((p.r - aS) / p.er, 2); chiI += std::pow((p.r - aI) / p.er, 2); chiK += std::pow((p.r - aK) / p.er, 2); ++nb;
            if (std::fabs(aK / aS - 1) > maxdKS) { maxdKS = std::fabs(aK / aS - 1); xdKS = 0.5 * (fine[i] + fine[i + 1]); }
        }
        rep << Form("\n[%s] h_D %.4f (N_eff %.0f)  h_M %.4f (N_eff %.0f)  -> h %.4f\n", q.label.c_str(), SD[g].h, SD[g].neff,
                    SM[g].h, SM[g].neff, hG[g]);
        rep << Form("  N_g: piecewise smooth %.4f  interpolation %.4f  KDE %.4f\n", NS[g], NI[g], NK[g]);
        rep << Form("  KDE max sigma_w/w %.3f at eta %+.3f; h widened at %.1f %% of eta^pair, max h %.3f at eta %+.3f\n", maxrel, xmax,
                    100. * nwide / xs[g].size(), hmax, xh);
        rep << Form("  sum over %d raw 0.1 bins of ((r - <w>)/sigma_r)^2: piecewise smooth %.1f  interpolation %.1f  KDE %.1f\n", nb, chiS, chiI, chiK);
        rep << Form("  max |KDE/piecewise smooth - 1| (bin-averaged, shape) %.3f at eta %+.2f\n", maxdKS, xdKS);
        rep << "  eta : raw(0.1 bin) | piecewise interpolation KDE+-err (shape, no N_g)\n";
        for (double e : {-2.15, -1.95, -1.15, -1.05, -0.55, -0.05, 0.05, 0.55, 1.05, 1.15, 1.95, 2.15}) {
            const int i = std::min(nf - 1, (int)((e - lo) / 0.1));
            const Point p = MakePoint(q, fine, i, i + 1);
            const int j = (int)std::lround((e - lo) / dx);
            rep << Form("  %+.2f: %.3f+-%.3f | %.3f %.3f %.3f+-%.3f\n", e, p.r, p.er, wS[g][j], wI[g][j], wK[g][j], eK[g][j]);
        }
    }
    const std::string rep_s = rep.str();
    std::cout << rep_s;

    // ---- plot: per group, top = D, M raw + KDE; bottom = raw ratio + the three versions (shape ratio, unit area)
    const std::string pd = PlotDir(tight_WP);
    gSystem->mkdir(pd.c_str(), kTRUE);
    const std::string base = pd + "pair_eta_reweight_kde_compare_" + wp + "WP_" + bw + (adaptive ? "_minstat" : "");
    { std::ofstream(base + "_report.txt") << rep_s; }
    const int ncol = (int)std::ceil(std::sqrt((double)ng)), nrow = (int)std::ceil((double)ng / ncol);
    TCanvas c("c", "", 700 * ncol, 680 * nrow);
    c.Divide(ncol, nrow);
    std::vector<TObject*> keep;
    for (int g = 0; g < ng; ++g) {
        const Group& q = G[g];
        Group qc = q; Classify(qc, kGapAccFracNominal);   // unsplit gap/plateau regions for the shading
        c.cd(g + 1);
        auto* top = new TPad(Form("t%d", g), "", 0, 0.40, 1, 1); top->SetBottomMargin(0.02); top->SetLeftMargin(0.15); top->SetRightMargin(0.03); top->Draw();
        auto* bot = new TPad(Form("b%d", g), "", 0, 0, 1, 0.40); bot->SetTopMargin(0.03); bot->SetBottomMargin(0.28); bot->SetLeftMargin(0.15); bot->SetRightMargin(0.03); bot->Draw();
        keep.push_back(top); keep.push_back(bot);
        const double sD = Sum(q.D), sM = Sum(q.M);
        auto* hD = new TH1D(Form("hD%d", g), "", nf, fine.data());
        auto* hM = new TH1D(Form("hM%d", g), "", nf, fine.data());
        for (int i = 0; i < nf; ++i) {
            const double wd = fine[i + 1] - fine[i];
            hD->SetBinContent(i + 1, q.D[i].s / sD / wd); hD->SetBinError(i + 1, std::sqrt(q.D[i].s2) / sD / wd);
            hM->SetBinContent(i + 1, q.M[i].s / sM / wd); hM->SetBinError(i + 1, std::sqrt(q.M[i].s2) / sM / wd);
        }
        auto* kD = new TGraph(); auto* kM = new TGraph();
        for (size_t j = 0; j < xs[g].size(); ++j) {
            const double e = xs[g][j];
            double fd2, fm2, V;
            kde::Eval(SD[g], lo, hX[g][j], e, lo, hi, fd2, V);
            kde::Eval(SM[g], lo, hX[g][j], e, lo, hi, fm2, V);
            kD->AddPoint(e, fd2 / SD[g].sum); kM->AddPoint(e, fm2 / SM[g].sum);
        }
        keep.push_back(hD); keep.push_back(hM); keep.push_back(kD); keep.push_back(kM);
        top->cd();
        double ymax = 0; for (int i = 1; i <= nf; ++i) ymax = std::max(ymax, std::max(hD->GetBinContent(i) + hD->GetBinError(i), hM->GetBinContent(i)));
        hM->SetMaximum(1.6 * ymax); hM->SetMinimum(0);
        hM->GetYaxis()->SetTitle("(1/N) dN/d#eta^{pair}"); hM->GetYaxis()->SetTitleSize(0.065); hM->GetYaxis()->SetLabelSize(0.055);
        hM->GetYaxis()->SetTitleOffset(1.1); hM->GetXaxis()->SetLabelSize(0);
        hM->SetLineColor(kAzure + 2); hM->SetLineWidth(1); hM->Draw("hist");
        kM->SetLineColor(kAzure + 2); kM->SetLineWidth(3); kM->SetLineStyle(2); kM->Draw("l same");
        kD->SetLineColor(kRed + 1); kD->SetLineWidth(2); kD->Draw("l same");
        hD->SetMarkerStyle(20); hD->SetMarkerSize(0.7); hD->SetLineColor(kBlack); hD->Draw("e1 same");
        TLatex lt; lt.SetNDC(); lt.SetTextSize(0.06);
        lt.DrawLatex(0.19, 0.85, q.label.c_str());
        lt.SetTextSize(0.05); lt.DrawLatex(0.19, 0.77, Form(adaptive ? "KDE bandwidth h #geq %.3f" : "KDE bandwidth h = %.3f", hG[g]));
        auto* leg = new TLegend(0.55, 0.62, 0.97, 0.92); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.048);
        leg->AddEntry(hD, "data, trigger-corrected", "pe");
        leg->AddEntry(kD, "data, KDE", "l");
        leg->AddEntry(hM, "Pythia fullsim, reco #times SF", "l");
        leg->AddEntry(kM, "Pythia fullsim, KDE", "l");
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
        for (size_t j = 0; j < xs[g].size(); ++j) band->AddPoint(xs[g][j], wK[g][j] + eK[g][j]);
        for (size_t j = xs[g].size(); j-- > 0;) band->AddPoint(xs[g][j], wK[g][j] - eK[g][j]);
        band->SetFillColorAlpha(kViolet + 1, 0.30); band->SetLineWidth(0); band->Draw("f same"); keep.push_back(band);
        auto* gs = new TGraphErrors();
        for (const auto& R : q.reg)
            for (const auto& p : R.pts) {
                const int ip = gs->GetN();
                gs->SetPoint(ip, p.x, p.r);
                gs->SetPointError(ip, (p.i1 - p.i0 > 1) ? 0.5 * (fine[p.i1] - fine[p.i0]) : 0., p.er);
            }
        gs->SetMarkerStyle(20); gs->SetMarkerSize(0.6); gs->Draw("pe same"); keep.push_back(gs);
        auto mk = [&](const std::vector<double>& v, int col, int sty, int wid) {
            auto* gr = new TGraph(); for (size_t j = 0; j < xs[g].size(); ++j) gr->AddPoint(xs[g][j], v[j]);
            gr->SetLineColor(col); gr->SetLineStyle(sty); gr->SetLineWidth(wid); gr->Draw("l same"); keep.push_back(gr); return gr;
        };
        auto* gS = mk(wS[g], kOrange + 7, 1, 2);
        const bool interp_differs = q.pt_hi <= kInterpBelowPt + 1e-6;
        TGraph* gI = interp_differs ? mk(wI[g], kGreen + 2, 2, 2) : nullptr;
        auto* gK = mk(wK[g], kViolet + 1, 1, 2);
        auto* lf = new TLegend(0.17, 0.80, 0.97, 0.97); lf->SetBorderSize(0); lf->SetFillStyle(0); lf->SetTextSize(0.068); lf->SetNColumns(3);
        lf->AddEntry(gs, "data / MC", "pe");
        lf->AddEntry(gS, "piecewise smooth", "l");
        if (gI) lf->AddEntry(gI, "interpolation", "l");
        lf->AddEntry(gK, "KDE ratio", "l");
        lf->AddEntry(band, "KDE stat.", "f");
        if (boxref) lf->AddEntry(boxref, "gap bins", "f");
        lf->Draw(); keep.push_back(lf);
    }
    c.SaveAs((base + ".png").c_str());
    for (auto* o : keep) delete o;
    std::cout << "[kde] -> " << base << ".png\n";
}
