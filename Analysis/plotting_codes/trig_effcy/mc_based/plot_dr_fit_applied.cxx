// =============================================================================
// plot_dr_fit_applied.cxx
//
// The APPLIED pp24 2mu4 eps_dR, exactly as the cross section applies it (pp24_dr_fit_plateau_reach_highpt.md § 3f, D11):
// the curve of every (pair-pT, eta^pair) cell is PairTrigEffCrossxEvaluator's D11 cascade -- own sign 9-eta^pair cell ->
// own sign 3-|eta^pair| parent -> other sign 9-eta^pair -> other sign 3-|eta^pair| -> none (eps_dR = 1) -- evaluated by
// the SAME Candidate(sign, source)->Eval(dR, pT, eta) call the crossx makes (cell centre pT, eta). The plot therefore
// follows any change of the application code automatically; nothing is refitted or re-routed here.
//
// LAYOUT = the 9-eta^pair Step-3 fit plots (plot_dr_correction_fits.cxx): one PNG per coarse pair-pT bin
// (ParamsSet::pair_pt_coarse_bins, via the fit-file axes), 3x3 panels = CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap,
// same sign (blue) and opposite sign (red) overlaid: the own 9-eta^pair MC points (filled = fitted, open = D6-gated /
// outside the fitted range) and the applied curve; per panel and sign the source, form, C, R and chi2/ndf of the
// serving fit.
// Vertical dashed line: the one-sided 2.5 sigma upper-tail DeltaR quantile q of the pp24 DATA signal region (opposite
// sign, eta^pair-integrated; P(DeltaR > q) = 6.2e-3), from plot_dr_signal_region_quantiles.cxx. One line: the
// same-sign and per-eta^pair values agree with it within their statistics (doc Stage 2 S1).
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):  root -l -b -q 'plot_dr_fit_applied.cxx+'
// Output: <out_base>/step3_dr_fit/applied/dr_fit_applied_pair_pt_<lo>_<hi>.png
// =============================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Math/ProbFuncMathCore.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_reach.h"
#include "../../../Utilities/PairTrigEffCrossxEvaluator.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"

namespace DrApplied {
const double kXlo = 0.0, kXhi = 1.0;
const char* kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
const char* kQuantileFile = DrReach::SignalRegionDrQuantileFile();   // the one definition (dr_correction_reach.h)
const Color_t kCol[2] = {kRed + 1, kAzure + 2};      // 0 = opposite sign, 1 = same sign (kBlue+1 open markers read as black when downscaled)
const Color_t kColCmp[2] = {kOrange + 7, kGreen + 2};   // study mode: the comparison series (opposite / same sign)
const Color_t kColXhi = kViolet - 9;      // upper end of the fitted range: LIGHT (user 2026-12-10), distinct from the data-window line
const Color_t kColXhiCmp = kSpring - 9;   // the comparison's upper end, drawn only where it differs from the nominal one

TFile* OpenR(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("plot_dr_fit_applied: cannot open " + p);
    return f;
}
std::string SourceText(int k, bool ss)
{
    // the two annotation columns share one 520 px panel: an other-sign source takes two lines ("|" = line break)
    const std::string other = ss ? "opposite sign," : "same sign,";
    switch (k) {
        case 0: return "9 #eta^{pair} bins";
        case 1: return "3 |#eta^{pair}| bins";
        case 2: return other + "|9 #eta^{pair} bins";
        case 3: return other + "|3 |#eta^{pair}| bins";
    }
    return "none: #varepsilon_{#DeltaR} = 1";
}
}  // namespace DrApplied

// cmp_fit_dir (STUDY mode, Stage 3): a second dR-fit directory inside the sample's mc_trig_eff/ (e.g. the data-window fit-range
// variant). Its APPLIED curves (same D11 cascade, same evaluator) are overlaid on the nominal ones, `cmp_label` names it in the
// legend, and the figures go to step3_dr_fit/<out_sub>/. Empty = the nominal applied figures (step3_dr_fit/applied/).
void plot_dr_fit_applied(const std::string& sample = "pp_full", bool use_tight_wp = true,
                         const std::string& cmp_fit_dir = "", const std::string& cmp_label = "",
                         const std::string& out_sub = "applied")
{
    using namespace DrApplied;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const bool cmp = !cmp_fit_dir.empty();
    if (std::getenv("MCTRIGEFF_DRCORR_FIT_DIR"))
        throw std::runtime_error("plot_dr_fit_applied: unset MCTRIGEFF_DRCORR_FIT_DIR (the nominal series must be the nominal fits)");
    if (cmp && (cmp_label.empty() || out_sub == "applied"))
        throw std::runtime_error("plot_dr_fit_applied: a comparison needs a label and its own out_sub");
    const DrCorrSample cfg = GetDrCorrSample(sample, use_tight_wp);
    PairTrigEffCrossxEvaluator hyb, hyb2;
    hyb.Load(cfg, use_tight_wp);
    if (!hyb.cascade || !hyb.have_3 || !hyb.have_ss)
        throw std::runtime_error("plot_dr_fit_applied: the crossx is not on the D11 cascade (both signs, both groupings)");
    // the comparison series: SAME evaluator, fit files read from cmp_fit_dir (DrCorrFitDir honours the env, inside mc_trig_eff/ only)
    TFile* ffc[2][2][2] = {};
    const std::vector<std::string> methods = {DrCorrCrossxMethod(), DrCorrCrossxPolyMethod()};
    if (cmp) {
        setenv("MCTRIGEFF_DRCORR_FIT_DIR", cmp_fit_dir.c_str(), 1);
        hyb2.Load(cfg, use_tight_wp);
        for (int s = 0; s < 2; ++s) for (int g = 0; g < 2; ++g) for (int m = 0; m < 2; ++m)
            ffc[s][g][m] = OpenR(DrCorrFitFile(cfg, use_tight_wp, 3, methods[m], s ? "ss" : "os", g ? DrCorrCrossxAltMode() : DrCorrCrossxMode()));
        unsetenv("MCTRIGEFF_DRCORR_FIT_DIR");
        if (!hyb2.cascade || !hyb2.have_3 || !hyb2.have_ss)
            throw std::runtime_error("plot_dr_fit_applied: comparison fits not on the D11 cascade");
    }

    // signal-region DeltaR quantile per coarse pair-pT bin (opposite sign, eta^pair-integrated)
    std::unique_ptr<TFile> fq(OpenR(kQuantileFile));
    auto* hq = dynamic_cast<TH1D*>(fq->Get("h_q_os_pt"));
    if (!hq) throw std::runtime_error("plot_dr_fit_applied: h_q_os_pt missing in " + std::string(kQuantileFile));

    // per sign, per grouping, per method: the fit files the cascade reads (points + parameters of the serving fit)
    TFile* ff[2][2][2];   // [sign os/ss][grouping 9/3][method expo/poly]
    for (int s = 0; s < 2; ++s) for (int g = 0; g < 2; ++g) for (int m = 0; m < 2; ++m)
        ff[s][g][m] = OpenR(DrCorrFitFile(cfg, use_tight_wp, 3, methods[m], s ? "ss" : "os", g ? DrCorrCrossxAltMode() : DrCorrCrossxMode()));

    const TH2D* g9 = hyb.dr.expo.h_fit_ok.get();
    const int npt = g9->GetNbinsX();
    static const CommonEffcyConfig ecfg{};
    const auto& eta9 = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
    const int neta = (int)eta9.size();
    if (neta != g9->GetNbinsY()) throw std::runtime_error("9-bin grid does not match pair_eta_proj_ranges_coarse_incl_gap");
    for (int iz = 1; iz <= neta; ++iz)
        if (std::fabs(g9->GetYaxis()->GetBinLowEdge(iz) - eta9[iz - 1].first) > 1e-4 ||
            std::fabs(g9->GetYaxis()->GetBinUpEdge(iz) - eta9[iz - 1].second) > 1e-4)
            throw std::runtime_error("9-bin eta edges differ from pair_eta_proj_ranges_coarse_incl_gap");
    if (hq->GetNbinsX() != npt) throw std::runtime_error("quantile pT axis does not match the fit cells");
    for (int i = 1; i <= npt + 1; ++i)
        if (std::fabs(hq->GetXaxis()->GetBinLowEdge(i) - g9->GetXaxis()->GetBinLowEdge(i)) > 1e-3)
            throw std::runtime_error("quantile pT edges differ from the fit cells (pair_pt_coarse_bins)");

    const std::string outdir = cfg.out_base + "step3_dr_fit/" + out_sub + "/";
    if (outdir.rfind(kDataArea, 0) != 0) throw std::runtime_error("output not under the data area: " + outdir);
    gSystem->mkdir(outdir.c_str(), kTRUE);

    const int ncol = (int)std::ceil(std::sqrt((double)neta)), nrow = (int)std::ceil((double)neta / ncol);
    const int nx = 200;   // curve sampling
    for (int iy = 1; iy <= npt; ++iy) {
        const double ptlo = g9->GetXaxis()->GetBinLowEdge(iy), pthi = g9->GetXaxis()->GetBinUpEdge(iy);
        const double ptc = std::sqrt(ptlo * pthi);
        const double qline = hq->GetBinContent(iy);
        // upper end of the fitted dR range of this pair-pT row (the window rule depends on pair pT only; max over the row's
        // 9-eta expo cells of both signs, so it exists even where one panel's cell has no fit). -1 = no map in the files.
        auto row_xhi = [&](TFile* (&fx)[2][2][2]) {
            double v = -1.;
            for (int s = 0; s < 2; ++s)
                if (fx[s][0][0])
                    if (auto* h = dynamic_cast<TH2D*>(fx[s][0][0]->Get("h_step3_fit_hi")))
                        for (int jz = 1; jz <= h->GetNbinsY(); ++jz) v = std::max(v, h->GetBinContent(iy, jz));
            return v;
        };
        const double xhi_nom = row_xhi(ff);
        const double xhi_cmp = cmp ? row_xhi(ffc) : -1.;
        const bool draw_xhi_cmp = cmp && xhi_cmp > 0. && std::fabs(xhi_cmp - xhi_nom) > 1e-6;
        const double head = 0.115;
        TCanvas cv("cv", "", 520 * ncol, (int)(560 * nrow / (1.0 - head)));
        cv.cd();
        std::vector<TObject*> keep;
        {
            TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(0.0125);
            h.DrawLatex(0.01, 0.983, (cfg.sample_text + ",  Tight muons,  applied " + cfg.eps_dr_text + (cmp ? ": nominal vs " + cmp_label : std::string()) + ",  "
                                      + std::string(Form("%.1f < p_{T}^{pair} < %.1f GeV", ptlo, pthi))).c_str());
            h.SetTextSize(0.0112);
            h.DrawLatex(0.01, 0.965, Form("#varepsilon_{trig}^{pair} = min[1, #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}(#DeltaR)],"
                                          "   #varepsilon_{#DeltaR} = f(#DeltaR) for #DeltaR < %g, f(%g) above", DrCorrectionEvaluator::kDrMax,
                                          DrCorrectionEvaluator::kDrMax));
            h.DrawLatex(0.01, 0.948, "exponential  f = C + A e^{-(#DeltaR/#lambda)^{p}}, f' #leq 10^{-3} for #DeltaR #geq R;   polynomial  f = C + u^{2}[A + a_{3}(u - 1) + a_{4}(u^{2} - 1)],"
                                     "  u #equiv max(0, 1 - #DeltaR/R)");
            // legend row
            auto* lg = new TLegend(0.01, 0.888, 0.99, 0.940); keep.push_back(lg);
            // one row per sign (marker | curve [| window-rule curve]), then the open-point / other-sign / data-window keys
            lg->SetNColumns(cmp ? 3 : 2);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.0105);
            for (int s = 0; s < 2; ++s) {
                auto* m = new TGraphErrors(); m->SetMarkerStyle(s ? 21 : 20); m->SetMarkerColor(kCol[s]); m->SetLineColor(kCol[s]); keep.push_back(m);
                auto* l = new TGraph(); l->SetLineColor(kCol[s]); l->SetLineWidth(3); keep.push_back(l);
                lg->AddEntry(m, s ? "MC, same sign" : "MC, opposite sign", "pe");
                lg->AddEntry(l, s ? (cmp ? "nominal fit, same sign" : "applied, same sign") : (cmp ? "nominal fit, opposite sign" : "applied, opposite sign"), "l");
                if (cmp) {
                    auto* l2 = new TGraph(); l2->SetLineColor(kColCmp[s]); l2->SetLineWidth(2); keep.push_back(l2);
                    lg->AddEntry(l2, (cmp_label + (s ? ", same sign" : ", opposite sign")).c_str(), "l");
                }
            }
            auto* om = new TGraphErrors(); om->SetMarkerStyle(24); om->SetMarkerColor(kGray + 2); om->SetLineColor(kGray + 2); keep.push_back(om);
            auto* od = new TGraph(); od->SetLineColor(kGray + 2); od->SetLineWidth(1); keep.push_back(od);
            lg->AddEntry(od, "thin: served by the other sign's fit", "l");
            lg->AddEntry(om, Form("open: not fitted (N_{eff} = (#Sigmaw)^{2}/#Sigmaw^{2} < %.0f, or outside the %sfit range)", DrReach::kMinPointNeff,
                                  cmp ? "nominal " : ""), "p");
            auto* oq = new TLine(); oq->SetLineStyle(2); oq->SetLineWidth(2); oq->SetLineColor(kGray + 2); keep.push_back(oq);
            lg->AddEntry(oq, Form("data signal region: P(#DeltaR > %.2f) = %.1f%%", qline, 100. * ROOT::Math::normal_cdf_c(2.5)), "l");
            if (xhi_nom > 0.) {
                auto* ox = new TLine(); ox->SetLineStyle(3); ox->SetLineWidth(2); ox->SetLineColor(kColXhi); keep.push_back(ox);
                lg->AddEntry(ox, Form("upper end of the fit range%s: #DeltaR = %.2f", cmp ? " (nominal)" : "", xhi_nom), "l");
            }
            if (draw_xhi_cmp) {
                auto* ox2 = new TLine(); ox2->SetLineStyle(3); ox2->SetLineWidth(2); ox2->SetLineColor(kColXhiCmp); keep.push_back(ox2);
                lg->AddEntry(ox2, ("upper end of the " + cmp_label).c_str(), "l");
            }
            lg->Draw();
        }
        auto* grid = new TPad("grid", "", 0., 0., 1., 1. - head); keep.push_back(grid);
        grid->Draw();
        grid->Divide(ncol, nrow, 0.002, 0.002);
        for (int iz = 1; iz <= neta; ++iz) {
            const double eta_c = 0.5 * (eta9[iz - 1].first + eta9[iz - 1].second);
            grid->cd(iz);
            auto* txt = new TPad(Form("x%d", iz), "", 0, 0.62, 1, 1); keep.push_back(txt);
            auto* frm = new TPad(Form("f%d", iz), "", 0, 0, 1, 0.62); keep.push_back(frm);
            frm->SetLeftMargin(0.15); frm->SetRightMargin(0.04); frm->SetTopMargin(0.04); frm->SetBottomMargin(0.17);
            txt->Draw(); frm->Draw();

            double ylo = 1e9, yhi = -1e9;
            TGraph* curve[2] = {nullptr, nullptr};
            TGraph* curve2[2] = {nullptr, nullptr};   // study mode: the comparison's applied curves
            bool other_src[2] = {false, false};
            TGraphErrors *pf[2] = {nullptr, nullptr}, *px[2] = {nullptr, nullptr};
            std::vector<std::string> lines[2];
            for (int s = 0; s < 2; ++s) {
                const bool ss = (s == 1);
                const int src = hyb.SourceOf(ss, ptc, eta_c);
                DrCorrectionCrossxEvaluator* app = src >= 0 ? hyb.Candidate(ss, src) : nullptr;
                // applied curve: the crossx call
                auto* c = new TGraph(); keep.push_back(c);
                for (int k = 0; k <= nx; ++k) {
                    const double x = kXlo + (kXhi - kXlo) * k / nx;
                    const double v = app ? app->Eval(x, ptc, eta_c) : 1.0;
                    c->SetPoint(k, x, v); ylo = std::min(ylo, v); yhi = std::max(yhi, v);
                }
                // served by the OTHER sign's fit: THIN, drawn on top of the (thick) own-sign curve it may coincide with, so both stay
                // visible (a dashed style does not form on a densely sampled polyline)
                other_src[s] = (src == 2 || src == 3);
                c->SetLineColor(kCol[s]); c->SetLineWidth(other_src[s] ? 1 : 3);
                curve[s] = c;
                // own 9-eta points (the D6 gate applies identically in every method file; take the expo file)
                auto* g  = dynamic_cast<TGraphErrors*>(ff[s][0][0]->Get(Form("g_step3_pt%d_eta%d", iy, iz)));
                auto* gx = dynamic_cast<TGraphErrors*>(ff[s][0][0]->Get(Form("gexcl_step3_pt%d_eta%d", iy, iz)));
                // fitted range of the own cell (high-pT tiers fit [0, 0.5]): points beyond it drawn open
                auto* hfh = dynamic_cast<TH2D*>(ff[s][0][0]->Get("h_step3_fit_hi"));
                const double fit_hi = (hfh && hfh->GetBinContent(iy, iz) > 0.) ? hfh->GetBinContent(iy, iz) : kXhi;
                pf[s] = new TGraphErrors(); px[s] = new TGraphErrors(); keep.push_back(pf[s]); keep.push_back(px[s]);
                auto add = [&](TGraphErrors* src_g, bool gated) {
                    if (!src_g) return;
                    for (int i = 0; i < src_g->GetN(); ++i) {
                        const double x = src_g->GetX()[i], y = src_g->GetY()[i], e = src_g->GetEY()[i];
                        if (x < kXlo || x > kXhi) continue;
                        TGraphErrors* o = (gated || x > fit_hi + 1e-9) ? px[s] : pf[s];
                        const int n = o->GetN(); o->SetPoint(n, x, y); o->SetPointError(n, 0., e);
                        ylo = std::min(ylo, y); yhi = std::max(yhi, std::min(y, 1.6));
                    }
                };
                add(g, false); add(gx, true);
                pf[s]->SetMarkerStyle(ss ? 21 : 20); px[s]->SetMarkerStyle(ss ? 25 : 24);
                for (auto* o : {pf[s], px[s]}) { o->SetMarkerColor(kCol[s]); o->SetLineColor(kCol[s]); o->SetMarkerSize(1.0); }

                // annotation: source, form and the serving fit's C, R, chi2/ndf (nominal; "nominal -> comparison" in study mode)
                struct Info { std::string form = "none", C, R, chi2; int src = -1; };
                auto info = [&](PairTrigEffCrossxEvaluator& h, TFile* (&fx)[2][2][2]) {
                    Info o; o.src = h.SourceOf(ss, ptc, eta_c);
                    DrCorrectionCrossxEvaluator* a = o.src >= 0 ? h.Candidate(ss, o.src) : nullptr;
                    if (!a) return o;
                    o.form = a->FormAt(ptc, eta_c);
                    const int sg = (o.src == 0 || o.src == 1) ? s : 1 - s;       // sign of the serving fit
                    const int gr = (o.src == 1 || o.src == 3) ? 1 : 0;           // grouping of the serving fit
                    const int mi = o.form == DrCorrCrossxPolyMethod() ? 1 : 0;
                    TFile* fs = fx[sg][gr][mi];
                    auto* hok = dynamic_cast<TH2D*>(fs->Get("h_step3_fit_ok"));
                    const int jz = hok->GetYaxis()->FindBin(DrCorrectionEvaluator::CellLookupEta(eta_c, gr == 1));
                    if (auto* f = dynamic_cast<TF1*>(fs->Get(Form("f_step3_pt%d_eta%d", iy, jz)))) {
                        const int kc = f->GetParNumber("C");
                        const bool c_fixed = f->GetParError(kc) == 0. && std::fabs(f->GetParameter(kc) - 1.) < 1e-12;   // high-pT tiers H2/H3: C = 1 fixed
                        o.C = c_fixed ? std::string(cmp ? "1 (fixed)" : "#equiv 1 (fixed)")
                                      : std::string(Form(cmp ? "%.3f" : "= %.3f #pm %.3f", f->GetParameter(kc), f->GetParError(kc)));
                        double R = -1.;
                        if (mi) R = f->GetParameter(f->GetParNumber("R_{p}"));
                        else if (auto* hr = dynamic_cast<TH2D*>(fs->Get("h_step3_reach_R"))) R = hr->GetBinContent(iy, jz);
                        if (R > 0.) o.R = Form("%.3f", R);
                    }
                    if (auto* hchi = dynamic_cast<TH2D*>(fs->Get("h_step3_chi2ndf"))) o.chi2 = Form("%.2f", hchi->GetBinContent(iy, jz));
                    return o;
                };
                const Info in = info(hyb, ff);
                lines[s].push_back(ss ? "same sign" : "opposite sign");
                {
                    const std::string st = "source: " + SourceText(src, ss);
                    const size_t br = st.find('|', 8);   // first '|' after "source: " that is a line break (not |eta|)
                    if (src == 2 || src == 3) { lines[s].push_back(st.substr(0, br)); lines[s].push_back("   " + st.substr(br + 1)); }
                    else lines[s].push_back(st);
                }
                const auto form_txt = [](const std::string& f) { return f == DrCorrCrossxPolyMethod() ? std::string("polynomial fit") : std::string("exponential fit"); };
                if (!cmp) {
                    if (app) {
                        lines[s].push_back(form_txt(in.form));
                        if (!in.C.empty()) lines[s].push_back("C " + in.C);
                        if (!in.R.empty()) lines[s].push_back("R = " + in.R);
                        if (!in.chi2.empty()) lines[s].push_back("#chi^{2}/ndf = " + in.chi2);
                    }
                } else {
                    const Info iv = info(hyb2, ffc);
                    if (iv.src != src) lines[s].push_back("  " + cmp_label + ": " + SourceText(iv.src, ss).substr(0, SourceText(iv.src, ss).find('|')));
                    lines[s].push_back(form_txt(in.form) + (iv.form != in.form ? " #rightarrow " + form_txt(iv.form) : std::string()));
                    lines[s].push_back("C = " + in.C + " #rightarrow " + iv.C);
                    lines[s].push_back("R = " + in.R + " #rightarrow " + iv.R);
                    lines[s].push_back("#chi^{2}/ndf = " + in.chi2 + " #rightarrow " + iv.chi2);
                    // the comparison's applied curve (same evaluator call)
                    DrCorrectionCrossxEvaluator* a2 = iv.src >= 0 ? hyb2.Candidate(ss, iv.src) : nullptr;
                    auto* c2 = new TGraph(); keep.push_back(c2);
                    for (int k = 0; k <= nx; ++k) {
                        const double x = kXlo + (kXhi - kXlo) * k / nx;
                        const double v = a2 ? a2->Eval(x, ptc, eta_c) : 1.0;
                        c2->SetPoint(k, x, v); ylo = std::min(ylo, v); yhi = std::max(yhi, v);
                    }
                    c2->SetLineColor(kColCmp[s]); c2->SetLineWidth(2);
                    curve2[s] = c2;
                }
            }
            // text pad
            txt->cd();
            {
                TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.105);
                t.DrawLatex(0.15, 0.86, Form("%.1f < #eta^{pair} < %.1f", eta9[iz - 1].first, eta9[iz - 1].second));
                t.SetTextSize(0.078);
                for (int s = 0; s < 2; ++s) {
                    t.SetTextColor(kCol[s]);
                    const double x0 = s ? 0.57 : 0.15;
                    for (size_t k = 0; k < lines[s].size(); ++k) t.DrawLatex(x0, 0.72 - 0.10 * k, lines[s][k].c_str());
                }
            }
            // frame
            frm->cd();
            ylo = std::max(0.0, ylo); yhi = std::max(yhi, 1.05);
            const double pad = 0.08 * (yhi - ylo + 1e-3);
            TH1* fr = frm->DrawFrame(kXlo, ylo - pad, kXhi, yhi + pad);
            fr->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})");
            fr->GetYaxis()->SetTitle(cfg.eps_dr_text.c_str());
            fr->GetXaxis()->SetTitleSize(0.065); fr->GetXaxis()->SetLabelSize(0.060); fr->GetXaxis()->SetTitleOffset(1.05);
            fr->GetYaxis()->SetTitleSize(0.065); fr->GetYaxis()->SetLabelSize(0.060); fr->GetYaxis()->SetTitleOffset(1.05);
            TLine one; one.SetLineStyle(3); one.SetLineColor(kGray + 1); one.DrawLine(kXlo, 1., kXhi, 1.);
            for (int s = 0; s < 2; ++s) {
                if (px[s]->GetN()) px[s]->Draw("P SAME");
                if (pf[s]->GetN()) pf[s]->Draw("P SAME");
            }
            for (int s = 0; s < 2; ++s) if (!other_src[s]) curve[s]->Draw("L SAME");
            for (int s = 0; s < 2; ++s) if (other_src[s])  curve[s]->Draw("L SAME");
            for (int s = 0; s < 2; ++s) if (curve2[s]) curve2[s]->Draw("L SAME");
            if (xhi_nom > 0.) {
                TLine xl; xl.SetLineStyle(3); xl.SetLineWidth(2); xl.SetLineColor(kColXhi);
                xl.DrawLine(xhi_nom, ylo - pad, xhi_nom, yhi + pad);
            }
            if (draw_xhi_cmp) {
                TLine xl; xl.SetLineStyle(3); xl.SetLineWidth(2); xl.SetLineColor(kColXhiCmp);
                xl.DrawLine(xhi_cmp, ylo - pad, xhi_cmp, yhi + pad);
            }
            TLine ql; ql.SetLineStyle(2); ql.SetLineWidth(2); ql.SetLineColor(kGray + 2);
            ql.DrawLine(qline, ylo - pad, qline, yhi + pad);
        }
        const std::string png = outdir + Form("dr_fit_applied_pair_pt_%.2f_%.2f.png", ptlo, pthi);
        cv.SaveAs(png.c_str());
        for (auto* o : keep) (void)o;
        std::cout << "  wrote " << png << "\n";
    }
    for (int s = 0; s < 2; ++s) for (int g = 0; g < 2; ++g) for (int m = 0; m < 2; ++m) { ff[s][g][m]->Close(); if (ffc[s][g][m]) ffc[s][g][m]->Close(); }
}
