// =============================================================================
// plot_dr_fit_compr_3_vs_9_paireta.cxx
//
// Step-3 dR correction eps_dR(dR) on the two eta^pair cell groupings, overlaid cell by cell
// (docs/tracking/mu4_fine_q_eta_no_dr_scale.md D46, user 2026-11-12):
//   "nocorr"       3 sign-folded |eta^pair| bins (the crossx grouping until 2026-11-15; comparison since D50)       kGreen+2
//   "nocorr_9eta"  9 signed eta^pair bins (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap) kRed
// Both on ParamsSet::pair_pt_coarse_bins, opposite sign, no post-fit plateau correction (eps_dR = f
// below dR = 1, f(1) above), the same applied single-muon eps (0.1 q*eta, default form, fit only).
//
// WHAT IS DRAWN, per REGION-A pair-pT cell (one PNG; pair pT < the hybrid split, where eps_dR is applied) x 9 eta^pair panels:
//   top    the measured eps_dR points of the 9-bin cell (red) and of the |eta^pair| group the
//          panel falls in (green, open; the SAME points in every panel of one group), and the
//          APPLIED curve of each grouping = DrCorrectionCrossxEvaluator::Eval (user 2026-11-12, D47): per cell the
//          exponential or -- in the DrCorrCrossxPolyCells -- the polynomial as primary, the interpolation as fallback;
//          the 9-bin grouping takes the polynomial rule of the |eta^pair| group each cell lies in (and, study only, the
//          raw-bin placeholder where both are rejected). The form used is written in the legend.
//   bottom the ratio of the delivered curves, 3-bin / 9-bin.
// Nothing is refitted; curves are evaluated at the exact dR from the objects read back.
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_dr_fit_compr_3_vs_9_paireta.cxx+'
// Output: <out_base>/step3_dr_fit/compr_3_vs_9_paireta_bin/dr_fit_compr_pair_pt_<lo>_<hi>.png
// =============================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "../../../Utilities/PairTrigEffCrossxEvaluator.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"

namespace DrCompr {
const double kXlo = 0.0, kXhi = 1.0;     // the fit / application domain (flat f(1) above)
const Color_t kCol9 = kRed + 1, kCol3 = kGreen + 2;
const char* kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";

// The measured points of a cell: the same Step-3 ratio is written by every method's fit file, but only where that
// method could use the cell -- so take the first file of the cascade order that has it (null: no MC in the cell).
TGraphErrors* GetGraph(const std::vector<TFile*>& fs, int iy, int iz)
{
    for (TFile* f : fs)
        if (auto* g = dynamic_cast<TGraphErrors*>(f->Get(Form("g_step3_pt%d_eta%d", iy, iz)))) if (g->GetN() > 0) return g;
    return nullptr;
}
TFile* OpenR(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("plot_dr_fit_compr_3_vs_9_paireta: cannot open " + p);
    return f;
}
std::string FormText(const std::string& m) { return m == DrCorrCrossxPolyMethod() ? "polynomial fit" : "exponential fit"; }
// D11 source of the applied curve, in plot words (pp24_dr_fit_plateau_reach_highpt.md § 3f)
std::string SourceText(int k, bool ss)
{
    const std::string other = ss ? "opposite-sign" : "same-sign";
    switch (k) {
        case 0: return "9 #eta^{pair} bins";
        case 1: return "3 |#eta^{pair}| bins";
        case 2: return other + ", 9 #eta^{pair} bins";
        case 3: return other + ", 3 |#eta^{pair}| bins";
    }
    return "no fit: #varepsilon_{#DeltaR} = 1";
}
}  // namespace DrCompr

// 2026-12-03 (USER D11, pp24_dr_fit_plateau_reach_highpt.md § 3f): the APPLIED curve is the cross-section's D11 cascade
// (PairTrigEffCrossxEvaluator "dr_fit_cascade": own 9-eta -> own 3-|eta| -> other sign 9-eta -> other sign 3-|eta| -> 1), for
// EACH sign and ALL 8 pair-pT bins (9-150 GeV); green = the own-sign 3-|eta^pair| parent fit (fits-only). One sub-directory per sign.
void plot_dr_fit_compr_3_vs_9_paireta(const std::string& sample = "pp_full", bool use_tight_wp = true)
{
    using namespace DrCompr;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const DrCorrSample cfg = GetDrCorrSample(sample, use_tight_wp);
    PairTrigEffCrossxEvaluator hyb;
    hyb.Load(cfg, use_tight_wp);
    if (!hyb.cascade || !hyb.have_3) throw std::runtime_error("plot_dr_fit_compr_3_vs_9_paireta: the crossx is not on the D11 cascade");
  for (const std::string sign : {"os", "ss"}) {
    const bool ss = (sign == "ss");
    DrCorrectionCrossxEvaluator& c3 = ss ? hyb.dr3_ss : hyb.dr3;
    DrCorrectionCrossxEvaluator& c9 = ss ? hyb.dr_ss  : hyb.dr;
    std::vector<TFile*> f3, f9;   // measured points: any of the three method files that holds the cell
    for (const auto& m : {DrCorrCrossxMethod(), DrCorrCrossxPolyMethod(), DrCorrCrossxFallbackMethod()}) {
        f3.push_back(OpenR(DrCorrFitFile(cfg, use_tight_wp, 3, m, sign, "nocorr")));
        f9.push_back(OpenR(DrCorrFitFile(cfg, use_tight_wp, 3, m, sign, "nocorr_9eta")));
    }

    // both groupings must share the pair-pT cells, and the 9-bin eta axis must be the canonical one
    const TH2D* g3 = c3.expo.h_fit_ok.get();
    const TH2D* g9 = c9.expo.h_fit_ok.get();
    const int npt = g9->GetNbinsX();
    if (g3->GetNbinsX() != npt) throw std::runtime_error("pair-pT cell count differs between the two groupings");
    for (int i = 1; i <= npt + 1; ++i)
        if (std::fabs(g3->GetXaxis()->GetBinLowEdge(i) - g9->GetXaxis()->GetBinLowEdge(i)) > 1e-6)
            throw std::runtime_error("pair-pT edges differ between the two groupings");
    static const CommonEffcyConfig ecfg{};
    const auto& eta9 = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
    if ((int)eta9.size() != g9->GetNbinsY()) throw std::runtime_error("9-bin grid does not match pair_eta_proj_ranges_coarse_incl_gap");
    for (int iz = 1; iz <= g9->GetNbinsY(); ++iz)
        if (std::fabs(g9->GetYaxis()->GetBinLowEdge(iz) - eta9[iz - 1].first) > 1e-4 ||
            std::fabs(g9->GetYaxis()->GetBinUpEdge(iz) - eta9[iz - 1].second) > 1e-4)
            throw std::runtime_error("9-bin eta edges differ from pair_eta_proj_ranges_coarse_incl_gap");

    const std::string outdir = cfg.out_base + "step3_dr_fit/compr_3_vs_9_paireta_bin/" + (ss ? "same_sign/" : "opposite_sign/");
    if (outdir.rfind(kDataArea, 0) != 0) throw std::runtime_error("output not under the data area: " + outdir);
    gSystem->mkdir(outdir.c_str(), kTRUE);

    const int neta = (int)eta9.size();
    const int ncol = (int)std::ceil(std::sqrt((double)neta)), nrow = (int)std::ceil((double)neta / ncol);
    const int nx = 200;
    for (int iy = 1; iy <= npt; ++iy) {   // D11: eps_dR applied over the whole 9-150 GeV range
        const double ptlo = g9->GetXaxis()->GetBinLowEdge(iy), pthi = g9->GetXaxis()->GetBinUpEdge(iy);
        const double ptc = std::sqrt(ptlo * pthi);
        // header strip (sample, selection, quantity and the two fit forms) above the panel grid
        const double head = 0.075;
        TCanvas cv("cv", "", 520 * ncol, (int)(520 * nrow / (1.0 - head)));
        cv.cd();
        {
            TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(0.0125);
            h.DrawLatex(0.01, 0.982, (cfg.sample_text + ",  Tight muons,  " + std::string(ss ? "same" : "opposite") + "-sign pairs,  "
                                      + std::string(Form("%.4g < p_{T}^{pair} < %.4g GeV", ptlo, pthi))).c_str());
            h.SetTextSize(0.0105);
            h.DrawLatex(0.01, 0.962, Form("#varepsilon_{#DeltaR}^{2mu4}(#DeltaR) #equiv P(pair passes 2mu4 | #DeltaR) / (#varepsilon_{1}#varepsilon_{2}),"
                                          "   applied as f(#DeltaR) for #DeltaR < %g, f(%g) above", DrCorrectionEvaluator::kDrMax, DrCorrectionEvaluator::kDrMax));
            h.DrawLatex(0.01, 0.944, "exponential  f = C + A e^{-(#DeltaR/#lambda)^{p}};   polynomial  f = C + u^{2}[A + a_{3}(u - 1) + a_{4}(u^{2} - 1)],"
                                     "  u #equiv max(0, 1 - #DeltaR/R_{p}),  A #equiv f(0) - C");
        }
        auto* grid = new TPad("grid", "", 0., 0., 1., 1. - head);
        grid->Draw();
        grid->Divide(ncol, nrow, 0.002, 0.002);
        std::vector<TObject*> keep;
        for (int iz = 1; iz <= neta; ++iz) {
            const double eta_c = 0.5 * (eta9[iz - 1].first + eta9[iz - 1].second);
            const int src = hyb.SourceOf(ss, ptc, eta_c);
            DrCorrectionCrossxEvaluator* app = src >= 0 ? hyb.Candidate(ss, src) : nullptr;
            const bool has3 = c3.HasFit(ptc, eta_c);
            const int iz3 = g3->GetYaxis()->FindBin(DrCorrectionEvaluator::CellLookupEta(eta_c, c3.expo.eta_folded));
            grid->cd(iz);
            auto* top = new TPad(Form("t%d", iz), "", 0, 0.30, 1, 1); keep.push_back(top);
            auto* bot = new TPad(Form("b%d", iz), "", 0, 0, 1, 0.30); keep.push_back(bot);
            top->SetBottomMargin(0.02); top->SetLeftMargin(0.15); top->SetRightMargin(0.04); top->SetTopMargin(0.10);
            bot->SetTopMargin(0.03); bot->SetBottomMargin(0.32); bot->SetLeftMargin(0.15); bot->SetRightMargin(0.04);
            top->Draw(); bot->Draw();

            // delivered curves
            auto* l9 = new TGraph(); auto* l3 = new TGraph(); auto* lr = new TGraph();
            keep.push_back(l9); keep.push_back(l3); keep.push_back(lr);
            double ylo = 1e9, yhi = -1e9, rlo = 1e9, rhi = -1e9, ycen = -1e9;   // ycen: highest CENTRAL value (never capped)
            for (int k = 0; k <= nx; ++k) {
                const double x = kXlo + (kXhi - kXlo) * k / nx;
                const double v9 = app ? app->Eval(x, ptc, eta_c) : 1.0;
                l9->SetPoint(k, x, v9); ylo = std::min(ylo, v9); yhi = std::max(yhi, v9);
                if (!has3) continue;
                const double v3 = c3.Eval(x, ptc, eta_c);
                l3->SetPoint(l3->GetN(), x, v3); ylo = std::min(ylo, v3); yhi = std::max(yhi, v3);
                if (v9 > 0) { lr->SetPoint(lr->GetN(), x, v3 / v9); rlo = std::min(rlo, v3 / v9); rhi = std::max(rhi, v3 / v9); }
            }
            // measured points (dR within the drawn window)
            TGraphErrors* p9 = GetGraph(f9, iy, iz);
            TGraphErrors* p3 = GetGraph(f3, iy, iz3);
            auto clip = [&](TGraphErrors* g, Color_t col, int mk) -> TGraphErrors* {
                if (!g) return nullptr;
                auto* o = new TGraphErrors(); keep.push_back(o);
                for (int i = 0; i < g->GetN(); ++i) {
                    const double x = g->GetX()[i];
                    if (x < kXlo || x > kXhi) continue;
                    const int n = o->GetN();
                    o->SetPoint(n, x, g->GetY()[i]); o->SetPointError(n, 0., g->GetEY()[i]);
                    ylo = std::min(ylo, g->GetY()[i] - g->GetEY()[i]); yhi = std::max(yhi, g->GetY()[i] + g->GetEY()[i]);
                    ycen = std::max(ycen, g->GetY()[i]);
                }
                o->SetMarkerColor(col); o->SetLineColor(col); o->SetMarkerStyle(mk); o->SetMarkerSize(0.9);
                return o;
            };
            TGraphErrors* q9 = clip(p9, kCol9, 20);
            TGraphErrors* q3 = clip(p3, kCol3, 24);
            ylo = std::max(0.0, ylo); yhi = std::max(std::min(1.6, yhi), ycen);   // only the error-bar extent is capped
            const double pad = 0.08 * (yhi - ylo + 1e-3);
            const double legroom = 0.80 * (yhi - ylo + 1e-3);   // the 4-row legend sits above the data

            top->cd();
            TH1* fr = top->DrawFrame(kXlo, ylo - pad, kXhi, yhi + legroom);
            fr->GetYaxis()->SetTitle(cfg.eps_dr_text.c_str());
            fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetLabelSize(0.050);
            fr->GetYaxis()->SetTitleOffset(1.30);
            l3->SetLineColor(kCol3); l3->SetLineWidth(2); l3->SetLineStyle(2);
            l9->SetLineColor(kCol9); l9->SetLineWidth(2);
            if (q3) q3->Draw("P SAME");
            if (q9) q9->Draw("P SAME");
            if (has3) l3->Draw("L SAME");
            l9->Draw("L SAME");
            TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.055);
            t.DrawLatex(0.17, 0.92, Form("%.1f < #eta^{pair} < %.1f,  %.3g < p_{T}^{pair} < %.3g GeV",
                                         eta9[iz - 1].first, eta9[iz - 1].second, ptlo, pthi));
            auto* leg = new TLegend(0.17, 0.62, 0.96, 0.89); keep.push_back(leg);
            leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite);   // low-statistics error bars may reach it
            leg->SetTextFont(42); leg->SetTextSize(src >= 2 ? 0.038 : 0.045);   // other-sign labels are longer
            if (q9) leg->AddEntry(q9, "MC, 9 #eta^{pair} bins", "pe");
            leg->AddEntry(l9, ("applied: " + SourceText(src, ss) + (app ? ", " + FormText(app->FormAt(ptc, eta_c)) : std::string())).c_str(), "l");
            if (q3) leg->AddEntry(q3, Form("MC, %.1f < |#eta^{pair}| < %.1f", g3->GetYaxis()->GetBinLowEdge(iz3), g3->GetYaxis()->GetBinUpEdge(iz3)), "pe");
            if (has3) leg->AddEntry(l3, ("3 |#eta^{pair}| bins, " + FormText(c3.FormAt(ptc, eta_c))).c_str(), "l");
            leg->Draw();

            bot->cd();
            rlo = std::min(rlo, 0.98); rhi = std::max(rhi, 1.02);
            const double rp = 0.1 * (rhi - rlo);
            TH1* fb = bot->DrawFrame(kXlo, std::floor((rlo - rp) * 100.) / 100., kXhi, std::ceil((rhi + rp) * 100.) / 100.);
            fb->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})");
            fb->GetYaxis()->SetTitle("3 bins / applied");
            fb->GetXaxis()->SetTitleSize(0.13); fb->GetXaxis()->SetLabelSize(0.11);
            fb->GetYaxis()->SetTitleSize(0.11); fb->GetYaxis()->SetLabelSize(0.10); fb->GetYaxis()->SetTitleOffset(0.62);
            fb->GetYaxis()->SetNdivisions(504);
            auto* one = new TLine(kXlo, 1, kXhi, 1); one->SetLineStyle(3); one->Draw(); keep.push_back(one);
            lr->SetLineColor(kCol3); lr->SetLineWidth(2); if (lr->GetN() > 0) lr->Draw("L SAME");
        }
        const std::string png = outdir + Form("dr_fit_compr_pair_pt_%.2f_%.2f.png", ptlo, pthi);
        cv.SaveAs(png.c_str());   // the canvas owns its sub-pads; drawn objects are left to the process end
    }
    std::cout << "plot_dr_fit_compr_3_vs_9_paireta: " << npt << " PNGs (" << sign << ", 9-150 GeV) -> " << outdir << std::endl;
  }
}
