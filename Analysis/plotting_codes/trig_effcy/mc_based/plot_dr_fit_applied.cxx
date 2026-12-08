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
const char* kQuantileFile = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/dr_signal_region_quantiles_pp_2024_2mu4_tight.root";
const Color_t kCol[2] = {kRed + 1, kAzure + 2};   // 0 = opposite sign, 1 = same sign (kBlue+1 open markers read as black when downscaled)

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

void plot_dr_fit_applied(const std::string& sample = "pp_full", bool use_tight_wp = true)
{
    using namespace DrApplied;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const DrCorrSample cfg = GetDrCorrSample(sample, use_tight_wp);
    PairTrigEffCrossxEvaluator hyb;
    hyb.Load(cfg, use_tight_wp);
    if (!hyb.cascade || !hyb.have_3 || !hyb.have_ss)
        throw std::runtime_error("plot_dr_fit_applied: the crossx is not on the D11 cascade (both signs, both groupings)");

    // signal-region DeltaR quantile per coarse pair-pT bin (opposite sign, eta^pair-integrated)
    std::unique_ptr<TFile> fq(OpenR(kQuantileFile));
    auto* hq = dynamic_cast<TH1D*>(fq->Get("h_q_os_pt"));
    if (!hq) throw std::runtime_error("plot_dr_fit_applied: h_q_os_pt missing in " + std::string(kQuantileFile));

    // per sign, per grouping, per method: the fit files the cascade reads (points + parameters of the serving fit)
    const std::vector<std::string> methods = {DrCorrCrossxMethod(), DrCorrCrossxPolyMethod()};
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

    const std::string outdir = cfg.out_base + "step3_dr_fit/applied/";
    if (outdir.rfind(kDataArea, 0) != 0) throw std::runtime_error("output not under the data area: " + outdir);
    gSystem->mkdir(outdir.c_str(), kTRUE);

    const int ncol = (int)std::ceil(std::sqrt((double)neta)), nrow = (int)std::ceil((double)neta / ncol);
    const int nx = 200;   // curve sampling
    for (int iy = 1; iy <= npt; ++iy) {
        const double ptlo = g9->GetXaxis()->GetBinLowEdge(iy), pthi = g9->GetXaxis()->GetBinUpEdge(iy);
        const double ptc = std::sqrt(ptlo * pthi);
        const double qline = hq->GetBinContent(iy);
        const double head = 0.115;
        TCanvas cv("cv", "", 520 * ncol, (int)(560 * nrow / (1.0 - head)));
        cv.cd();
        std::vector<TObject*> keep;
        {
            TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(0.0125);
            h.DrawLatex(0.01, 0.983, (cfg.sample_text + ",  Tight muons,  applied " + cfg.eps_dr_text + ",  "
                                      + std::string(Form("%.1f < p_{T}^{pair} < %.1f GeV", ptlo, pthi))).c_str());
            h.SetTextSize(0.0112);
            h.DrawLatex(0.01, 0.965, Form("#varepsilon_{trig}^{pair} = min[1, #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}(#DeltaR)],"
                                          "   #varepsilon_{#DeltaR} = f(#DeltaR) for #DeltaR < %g, f(%g) above", DrCorrectionEvaluator::kDrMax,
                                          DrCorrectionEvaluator::kDrMax));
            h.DrawLatex(0.01, 0.948, "exponential  f = C + A e^{-(#DeltaR/#lambda)^{p}}, f' #leq 10^{-3} for #DeltaR #geq R;   polynomial  f = C + u^{2}[A + a_{3}(u - 1) + a_{4}(u^{2} - 1)],"
                                     "  u #equiv max(0, 1 - #DeltaR/R)");
            // legend row
            auto* lg = new TLegend(0.01, 0.888, 0.99, 0.940); keep.push_back(lg);
            lg->SetNColumns(2);   // one row per sign (marker | curve), then the open-point / other-sign / data-window keys lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.0105);
            for (int s = 0; s < 2; ++s) {
                auto* m = new TGraphErrors(); m->SetMarkerStyle(s ? 21 : 20); m->SetMarkerColor(kCol[s]); m->SetLineColor(kCol[s]); keep.push_back(m);
                auto* l = new TGraph(); l->SetLineColor(kCol[s]); l->SetLineWidth(3); keep.push_back(l);
                lg->AddEntry(m, s ? "MC, same sign" : "MC, opposite sign", "pe");
                lg->AddEntry(l, s ? "applied, same sign" : "applied, opposite sign", "l");
            }
            auto* om = new TGraphErrors(); om->SetMarkerStyle(24); om->SetMarkerColor(kGray + 2); om->SetLineColor(kGray + 2); keep.push_back(om);
            auto* od = new TGraph(); od->SetLineColor(kGray + 2); od->SetLineWidth(1); keep.push_back(od);
            lg->AddEntry(od, "thin: served by the other sign's fit", "l");
            lg->AddEntry(om, Form("open: not fitted (N_{eff} = (#Sigmaw)^{2}/#Sigmaw^{2} < %.0f, or outside the fit range)", DrReach::kMinPointNeff), "p");
            auto* oq = new TLine(); oq->SetLineStyle(2); oq->SetLineWidth(2); oq->SetLineColor(kGray + 2); keep.push_back(oq);
            lg->AddEntry(oq, Form("data signal region: P(#DeltaR > %.2f) = %.1f%%", qline, 100. * ROOT::Math::normal_cdf_c(2.5)), "l");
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

                // annotation: source, form and the serving fit's C, R, chi2/ndf
                lines[s].push_back(ss ? "same sign" : "opposite sign");
                {
                    const std::string st = "source: " + SourceText(src, ss);
                    const size_t br = st.find('|', 8);   // first '|' after "source: " that is a line break (not |eta|)
                    if (src == 2 || src == 3) { lines[s].push_back(st.substr(0, br)); lines[s].push_back("   " + st.substr(br + 1)); }
                    else lines[s].push_back(st);
                }
                if (app) {
                    const std::string form = app->FormAt(ptc, eta_c);
                    const int sg = (src == 0 || src == 1) ? s : 1 - s;       // sign of the serving fit
                    const int gr = (src == 1 || src == 3) ? 1 : 0;           // grouping of the serving fit
                    const int mi = form == DrCorrCrossxPolyMethod() ? 1 : 0;
                    TFile* fs = ff[sg][gr][mi];
                    auto* hok = dynamic_cast<TH2D*>(fs->Get("h_step3_fit_ok"));
                    const int jz = hok->GetYaxis()->FindBin(DrCorrectionEvaluator::CellLookupEta(eta_c, gr == 1));
                    auto* f = dynamic_cast<TF1*>(fs->Get(Form("f_step3_pt%d_eta%d", iy, jz)));
                    auto* hchi = dynamic_cast<TH2D*>(fs->Get("h_step3_chi2ndf"));
                    lines[s].push_back(mi ? "polynomial fit" : "exponential fit");
                    if (f) {
                        const int kc = f->GetParNumber("C");
                        const bool c_fixed = f->GetParError(kc) == 0. && std::fabs(f->GetParameter(kc) - 1.) < 1e-12;   // high-pT tiers H2/H3: C = 1 fixed
                        lines[s].push_back(c_fixed ? std::string("C #equiv 1 (fixed)")
                                                   : std::string(Form("C = %.3f #pm %.3f", f->GetParameter(kc), f->GetParError(kc))));
                        double R = -1.;
                        if (mi) R = f->GetParameter(f->GetParNumber("R_{p}"));
                        else if (auto* hr = dynamic_cast<TH2D*>(fs->Get("h_step3_reach_R"))) R = hr->GetBinContent(iy, jz);
                        if (R > 0.) lines[s].push_back(Form("R = %.3f", R));
                    }
                    if (hchi) lines[s].push_back(Form("#chi^{2}/ndf = %.2f", hchi->GetBinContent(iy, jz)));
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
            TLine ql; ql.SetLineStyle(2); ql.SetLineWidth(2); ql.SetLineColor(kGray + 2);
            ql.DrawLine(qline, ylo - pad, qline, yhi + pad);
        }
        const std::string png = outdir + Form("dr_fit_applied_pair_pt_%.2f_%.2f.png", ptlo, pthi);
        cv.SaveAs(png.c_str());
        for (auto* o : keep) (void)o;
        std::cout << "  wrote " << png << "\n";
    }
    for (int s = 0; s < 2; ++s) for (int g = 0; g < 2; ++g) for (int m = 0; m < 2; ++m) ff[s][g][m]->Close();
}
