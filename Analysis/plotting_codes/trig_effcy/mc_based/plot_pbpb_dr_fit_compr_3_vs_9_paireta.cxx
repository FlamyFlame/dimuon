// =============================================================================
// plot_pbpb_dr_fit_compr_3_vs_9_paireta.cxx
//
// Pb+Pb (HIJING overlay FULL) analog of plot_dr_fit_compr_3_vs_9_paireta.cxx (pp, D46/D47): the APPLIED dR correction on the
// two eta^pair cell groupings, overlaid cell by cell, one centrality class per call
// (docs/tracking/pbpb_overlay_full_efficiencies.md D10; user 2026-11-14):
//   "nocorr"       3 sign-folded |eta^pair| bins (nominal Pb+Pb grouping, R5/R6)            kGreen+2
//   "nocorr_9eta"  9 signed eta^pair bins (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap) kRed
// APPLIED (D15, user 2026-11-16) = the FITTED eps_dR of the step for one form (expo_enh | polyu_enh_rp05), raw f (no plateau
// division), flat f(1) above dR = 1, read through DrCorrectionEvaluator (the evaluator the closure uses; a cell without an
// accepted fit gets eps_dR = 1 -- no interpolation, no raw-bin fallback). Every pair-pT cell is drawn (no hybrid split).
//   step 3: eps_dR^cross  = P(both legs mu4 | dR) / (eps1 eps2) -> <out_base>/step3_cross_term_dr_fit/compr_3_vs_9_paireta_bin/<method>/
//   step 4: eps_dR^single = P(leg mu4 | pair, dR) / eps_leg     -> <out_base>/step4_single_mu4_dr_fit/compr_3_vs_9_paireta_bin/<method>/
// Per pair-pT cell one PNG x 9 eta^pair panels: top = measured points of the 9-bin cell (red) and of the |eta^pair| group the
// panel lies in (green open; the same points in every panel of one group) + the two applied curves; bottom = 3-bin / 9-bin.
// Nothing is refitted.
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_pbpb_dr_fit_compr_3_vs_9_paireta.cxx+(0, 3, "expo_enh")'   // ctr_bin 0..5, step 3|4, method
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
#include "dr_correction_apply.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"

namespace PbPbDrCompr {
const double kXlo = 0.0, kXhi = DrCorrectionEvaluator::kDrMax;
const Color_t kCol9 = kRed + 1, kCol3 = kGreen + 2;
const char* kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";

TFile* OpenR(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("plot_pbpb_dr_fit_compr_3_vs_9_paireta: cannot open " + p);
    return f;
}
// what the evaluator delivers in a cell (D15: the fit, or eps_dR = 1 when the cell has no accepted fit)
std::string TierName(const DrCorrectionEvaluator& e, int iy, int iz, bool has_points)
{
    const auto& c = e.cells[iy - 1][iz - 1];
    if (c.fit)   return "fit";
    if (c.knots || c.raw) throw std::logic_error("plot_pbpb_dr_fit_compr_3_vs_9_paireta: interp/raw tier in a D15 fit-only evaluator");
    return has_points ? "fit rejected, 1" : "no MC, 1";
}
}  // namespace PbPbDrCompr

void plot_pbpb_dr_fit_compr_3_vs_9_paireta(int ctr_bin = 0, int step = 3, const std::string& method = "expo_enh",
                                           bool use_tight_wp = true)
{
    using namespace PbPbDrCompr;
    if (step != 3 && step != 4) throw std::invalid_argument("step must be 3 or 4");
    if (method != "expo_enh" && method != "polyu_enh_rp05")
        throw std::invalid_argument("method must be expo_enh | polyu_enh_rp05 (D15)");
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string sign = "os";
    const DrCorrSample cfg = GetDrCorrSample("overlay", use_tight_wp, 24, ctr_bin);

    DrCorrectionEvaluator c3, c9;
    c3.Load(cfg, use_tight_wp, method, sign, "nocorr", step);
    c9.Load(cfg, use_tight_wp, method, sign, "nocorr_9eta", step);
    std::unique_ptr<TFile> f3(OpenR(DrCorrFitFile(cfg, use_tight_wp, step, method, sign, "nocorr")));
    std::unique_ptr<TFile> f9(OpenR(DrCorrFitFile(cfg, use_tight_wp, step, method, sign, "nocorr_9eta")));
    auto points = [step](TFile* f, int iy, int iz) -> TGraphErrors* {
        auto* g = dynamic_cast<TGraphErrors*>(f->Get(Form("g_step%d_pt%d_eta%d", step, iy, iz)));
        return (g && g->GetN() > 0) ? g : nullptr;
    };

    // both groupings must share the pair-pT cells, and the 9-bin eta axis must be the canonical one
    const TH2D* g3 = c3.h_fit_ok.get();
    const TH2D* g9 = c9.h_fit_ok.get();
    const int npt = g9->GetNbinsX();
    if (g3->GetNbinsX() != npt) throw std::runtime_error("pair-pT cell count differs between the two groupings");
    for (int i = 1; i <= npt + 1; ++i)
        if (std::fabs(g3->GetXaxis()->GetBinLowEdge(i) - g9->GetXaxis()->GetBinLowEdge(i)) > 1e-6)
            throw std::runtime_error("pair-pT edges differ between the two groupings");
    if (!c3.eta_folded || c9.eta_folded) throw std::runtime_error("grouping fold flags unexpected");
    static const CommonEffcyConfig ecfg{};
    const auto& eta9 = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
    if ((int)eta9.size() != g9->GetNbinsY()) throw std::runtime_error("9-bin grid does not match pair_eta_proj_ranges_coarse_incl_gap");
    for (int iz = 1; iz <= g9->GetNbinsY(); ++iz)
        if (std::fabs(g9->GetYaxis()->GetBinLowEdge(iz) - eta9[iz - 1].first) > 1e-4 ||
            std::fabs(g9->GetYaxis()->GetBinUpEdge(iz) - eta9[iz - 1].second) > 1e-4)
            throw std::runtime_error("9-bin eta edges differ from pair_eta_proj_ranges_coarse_incl_gap");

    const std::string outdir = cfg.out_base + DrCorrFitDir(cfg.key, step) + "/compr_3_vs_9_paireta_bin/" + method + "/";
    if (outdir.rfind(kDataArea, 0) != 0) throw std::runtime_error("output not under the data area: " + outdir);
    gSystem->mkdir(outdir.c_str(), kTRUE);

    const std::string eps_sym = step == 3 ? "#varepsilon_{#DeltaR}^{cross}" : "#varepsilon_{#DeltaR}^{single}";
    const std::string eps_def = step == 3
        ? "#varepsilon_{#DeltaR}^{cross}(#DeltaR) #equiv P(both legs pass mu4 | #DeltaR) / (#varepsilon_{1}#varepsilon_{2})"
        : "#varepsilon_{#DeltaR}^{single}(#DeltaR) #equiv P(leg passes mu4 | pair, #DeltaR) / #varepsilon_{leg}";
    const int neta = (int)eta9.size();
    const int ncol = (int)std::ceil(std::sqrt((double)neta)), nrow = (int)std::ceil((double)neta / ncol);
    const int nx = 400;
    for (int iy = 1; iy <= npt; ++iy) {
        const double ptlo = g9->GetXaxis()->GetBinLowEdge(iy), pthi = g9->GetXaxis()->GetBinUpEdge(iy);
        const double ptc = std::sqrt(ptlo * pthi);
        const double head = 0.075;
        TCanvas cv("cv", "", 520 * ncol, (int)(520 * nrow / (1.0 - head)));
        cv.cd();
        {
            TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(0.0125);
            h.DrawLatex(0.01, 0.982, (cfg.sample_text + ",  Tight muons,  opposite-sign pairs,  "
                                      + std::string(Form("%.4g < p_{T}^{pair} < %.4g GeV", ptlo, pthi))).c_str());
            h.SetTextSize(0.0105);
            h.DrawLatex(0.01, 0.962, (eps_def + Form(",   applied as f(#DeltaR) for #DeltaR < %g, f(%g) above", kXhi, kXhi)).c_str());
            h.DrawLatex(0.01, 0.944, (std::string("fitted ") + (method == "expo_enh"
                                         ? "f = C + A exp[-ln(100) (#DeltaR/R_{e})^{p}]"
                                         : "f = C + u^{2}[A + a_{3}(u-1) + a_{4}(u^{2}-1)], u = max(0, 1-#DeltaR/0.5)")
                                      + ";  cell without an accepted fit: f = 1").c_str());
        }
        auto* grid = new TPad("grid", "", 0., 0., 1., 1. - head);
        grid->Draw();
        grid->Divide(ncol, nrow, 0.002, 0.002);
        std::vector<TObject*> keep;
        for (int iz = 1; iz <= neta; ++iz) {
            const double eta_c = 0.5 * (eta9[iz - 1].first + eta9[iz - 1].second);
            const int iz3 = g3->GetYaxis()->FindBin(DrCorrectionEvaluator::CellLookupEta(eta_c, true));
            grid->cd(iz);
            auto* top = new TPad(Form("t%d", iz), "", 0, 0.30, 1, 1); keep.push_back(top);
            auto* bot = new TPad(Form("b%d", iz), "", 0, 0, 1, 0.30); keep.push_back(bot);
            top->SetBottomMargin(0.02); top->SetLeftMargin(0.15); top->SetRightMargin(0.04); top->SetTopMargin(0.10);
            bot->SetTopMargin(0.03); bot->SetBottomMargin(0.32); bot->SetLeftMargin(0.15); bot->SetRightMargin(0.04);
            top->Draw(); bot->Draw();

            auto* l9 = new TGraph(); auto* l3 = new TGraph(); auto* lr = new TGraph();
            keep.push_back(l9); keep.push_back(l3); keep.push_back(lr);
            double ylo = 1e9, yhi = -1e9, rlo = 1e9, rhi = -1e9, ycen = -1e9;
            for (int k = 0; k <= nx; ++k) {
                const double x = kXlo + (kXhi - kXlo) * k / nx;
                const double v9 = c9.Eval(x, ptc, eta_c), v3 = c3.Eval(x, ptc, eta_c);
                l9->SetPoint(k, x, v9); l3->SetPoint(k, x, v3);
                ylo = std::min({ylo, v9, v3}); yhi = std::max({yhi, v9, v3});
                if (v9 > 0) { lr->SetPoint(lr->GetN(), x, v3 / v9); rlo = std::min(rlo, v3 / v9); rhi = std::max(rhi, v3 / v9); }
            }
            TGraphErrors* p9 = points(f9.get(), iy, iz);
            TGraphErrors* p3 = points(f3.get(), iy, iz3);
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
            ylo = std::max(0.0, ylo); yhi = std::max(std::min(2.0, yhi), ycen);   // only the error-bar extent is capped
            const double pad = 0.08 * (yhi - ylo + 1e-3);
            const double legroom = 0.80 * (yhi - ylo + 1e-3);

            top->cd();
            TH1* fr = top->DrawFrame(kXlo, ylo - pad, kXhi, yhi + legroom);
            fr->GetYaxis()->SetTitle(eps_sym.c_str());
            fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetLabelSize(0.050);
            fr->GetYaxis()->SetTitleOffset(1.30);
            auto* one_t = new TLine(kXlo, 1, kXhi, 1); one_t->SetLineStyle(3); one_t->SetLineColor(kGray + 1); one_t->Draw(); keep.push_back(one_t);
            l3->SetLineColor(kCol3); l3->SetLineWidth(2); l3->SetLineStyle(2);
            l9->SetLineColor(kCol9); l9->SetLineWidth(2);
            if (q3) q3->Draw("P SAME");
            if (q9) q9->Draw("P SAME");
            l3->Draw("L SAME"); l9->Draw("L SAME");
            TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.055);
            t.DrawLatex(0.17, 0.92, Form("%.1f < #eta^{pair} < %.1f,  %.4g < p_{T}^{pair} < %.4g GeV",
                                         eta9[iz - 1].first, eta9[iz - 1].second, ptlo, pthi));
            auto* leg = new TLegend(0.17, 0.62, 0.96, 0.89); keep.push_back(leg);
            leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite);
            leg->SetTextFont(42); leg->SetTextSize(0.045);
            if (q9) leg->AddEntry(q9, "MC, 9 #eta^{pair} bins", "pe");
            leg->AddEntry(l9, ("applied, 9 #eta^{pair} bins (" + TierName(c9, iy, iz, p9 != nullptr) + ")").c_str(), "l");
            if (q3) leg->AddEntry(q3, Form("MC, %.1f < |#eta^{pair}| < %.1f", g3->GetYaxis()->GetBinLowEdge(iz3), g3->GetYaxis()->GetBinUpEdge(iz3)), "pe");
            leg->AddEntry(l3, ("applied, 3 |#eta^{pair}| bins (" + TierName(c3, iy, iz3, p3 != nullptr) + ")").c_str(), "l");
            leg->Draw();

            bot->cd();
            rlo = std::min(rlo, 0.98); rhi = std::max(rhi, 1.02);
            const double rp = 0.1 * (rhi - rlo);
            // ratio limits on a "nice" grid (step = 1/2/5 x 10^n, ~4 divisions) so the labels read cleanly
            double span = (rhi + rp) - (rlo - rp);
            const double mag = std::pow(10., std::floor(std::log10(span / 4.)));
            double st = mag;
            for (double m : {1., 2., 5., 10.}) if (span / (m * mag) <= 4.) { st = m * mag; break; }
            TH1* fb = bot->DrawFrame(kXlo, std::floor((rlo - rp) / st) * st, kXhi, std::ceil((rhi + rp) / st) * st);
            fb->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})");
            fb->GetYaxis()->SetTitle("3 bins / 9 bins");
            fb->GetXaxis()->SetTitleSize(0.13); fb->GetXaxis()->SetLabelSize(0.11);
            fb->GetYaxis()->SetTitleSize(0.11); fb->GetYaxis()->SetLabelSize(0.10); fb->GetYaxis()->SetTitleOffset(0.62);
            fb->GetYaxis()->SetNdivisions(505);
            auto* one = new TLine(kXlo, 1, kXhi, 1); one->SetLineStyle(3); one->Draw(); keep.push_back(one);
            lr->SetLineColor(kCol3); lr->SetLineWidth(2); lr->Draw("L SAME");
        }
        const std::string png = outdir + Form("dr_fit_compr_pair_pt_%.2f_%.2f.png", ptlo, pthi);
        cv.SaveAs(png.c_str());
    }
    std::cout << "plot_pbpb_dr_fit_compr_3_vs_9_paireta: ctr " << cfg.ctr_lo << "-" << cfg.ctr_hi << " step " << step << ": "
              << npt << " PNGs -> " << outdir << std::endl;
}
