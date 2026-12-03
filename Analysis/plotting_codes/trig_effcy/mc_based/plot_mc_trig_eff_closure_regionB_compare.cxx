// =================================================================================================
// plot_mc_trig_eff_closure_regionB_compare.cxx
//
// REGION B (pair pT above the hybrid split, 74.24-150 GeV): MC closure of the two candidate procedures
// (docs/tracking/pp24_dr_fit_plateau_reach_highpt.md §3e, user 2026-12-03):
//   single value : eps^pair_MC(cell) (SF = 1 in an MC closure; same-sign pairs get the OPPOSITE-sign numbers, D2)
//   dR fit       : eps_MC(1) eps_MC(2) eps_dR(dR; cell, sign) with the high-pT fit tiers H1/H2/H3
// Both from FillMCTrigEffClosure (series crossx_hybrid_regB_single_value / crossx_hybrid_regB_dr_fit; region A identical).
// Closure ratio = (2mu4-passing pairs weighted 1/eps_trig) / (all pairs), conditional (binomial-correct) error
// (dr_correction_ratio.h, the closure plotter's convention). One PNG per (sign, sample version), 3x3 eta^pair panels on
// the cross-section's axes (ParamsSet::pT_bins_150 x CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap, read off the
// closure file and checked); x = pair pT above the split only. A table (per cell ratio +- error, chi2 vs 1, integrated
// closure) goes next to the PNGs.
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_mc_trig_eff_closure_regionB_compare.cxx+("pp_full", true, "nocorr_9eta")'
// =================================================================================================
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_ratio.h"
#include "dr_correction_reach.h"
#include "../../../Utilities/MCTrigEffPairPtBinning.h"
#include "../../../Utilities/PairEtaPanelBins.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"

namespace {
struct RBSeries { std::string key, legend_os, legend_ss; Color_t col; Style_t mk; double dx; };
const std::vector<RBSeries> kRB = {
    {"crossx_hybrid_regB_single_value", "single-value pair efficiency",
     "single-value pair efficiency (opposite-sign values)", kRed + 1, 20, -0.012},
    {"crossx_hybrid_regB_dr_fit", "#varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}, high-p_{T} #DeltaR fit",
     "#varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}, high-p_{T} #DeltaR fit (same-sign)", kBlue + 1, 21, +0.012},
};
template <typename T> T* GetOrThrow(TFile* f, const std::string& n)
{
    T* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("plot_mc_trig_eff_closure_regionB_compare: missing '" + n + "' in " + f->GetName());
    return o;
}
TH1D* Row(TH2D* h, int iz, const std::string& nm) { TH1D* p = h->ProjectionX(nm.c_str(), iz, iz, "e"); p->SetDirectory(nullptr); return p; }
}  // namespace

void plot_mc_trig_eff_closure_regionB_compare(const std::string& sample = "pp_full", bool use_tight_wp = true,
                                              const std::string& plateau_mode = "nocorr_9eta")
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    const std::string mode_dir = DrCorrPlateauModeDir(plateau_mode);   // validates
    const DrCorrSample cfg = GetDrCorrSample(sample, use_tight_wp);
    const std::string wp_text = use_tight_wp ? "Tight muons" : "Medium muons";
    const double split = DrReach::RegionSplit();
    static const CommonEffcyConfig ecfg{};
    const auto& eta_ranges = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
    const int neta = (int)eta_ranges.size();

    const std::string outdir = cfg.out_base + "closure/" + mode_dir + "regionB_dr_fit_vs_single_value/";
    gSystem->mkdir(outdir.c_str(), kTRUE);
    std::ofstream tab(outdir + "closure_regionB_table.txt");
    tab << "# MC closure above the region split " << split << " GeV, plateau mode " << plateau_mode << ", " << wp_text
        << "\n# ratio = corrected 2mu4 / all; conditional error; chi2 vs 1 over the drawn cells\n";

    for (const std::string sign : {"os", "ss"}) {
        const std::string in_path = DrCorrClosureFile(cfg, use_tight_wp, MCTrigEffPairPt::FileSuffix()
                                                      + DrCorrPlateauModeTag(plateau_mode) + (sign == "ss" ? "_ss" : ""));
        TFile* fin = TFile::Open(in_path.c_str(), "READ");
        if (!fin || fin->IsZombie()) throw std::runtime_error("cannot open " + in_path);
        const bool ss = (sign == "ss");
        // which region-B dR-fit cells have NO accepted expo fit (the closure then used the interp knots or the single-value
        // number there; PairTrigEffCrossxEvaluator) -> drawn OPEN so a fallback is never read as a dR-fit result
        TFile* ffit = TFile::Open(DrCorrFitFile(cfg, use_tight_wp, 3, "expo", sign, plateau_mode).c_str(), "READ");
        if (!ffit || ffit->IsZombie()) throw std::runtime_error("cannot open the expo fit file for " + sign);
        TH2D* hok = GetOrThrow<TH2D>(ffit, "h_step3_fit_ok");
        const bool folded = DrCorrModeMergeEta(plateau_mode);
        auto expo_accepted = [&](double pt, double eta) {
            const int iy = hok->GetXaxis()->FindFixBin(pt), iz = hok->GetYaxis()->FindFixBin(folded ? std::fabs(eta) : eta);
            return hok->GetBinContent(iy, iz) > 0.5;
        };
        for (const std::string ver : {"all_os", "signal"}) {
            const std::string pre = "h_closure_" + ver + "_";
            TH2D* hden = GetOrThrow<TH2D>(fin, pre + "den");
            PairEtaPanels::CheckPanelsMatchFiducialCut();
            for (int iz = 1; iz <= neta; ++iz)
                PairEtaPanels::CheckAxisAligned(hden->GetYaxis(), eta_ranges[iz - 1], iz, iz, "plot_mc_trig_eff_closure_regionB_compare");
            const TAxis* ax = hden->GetXaxis();
            int ix_lo = -1;
            for (int ix = 1; ix <= ax->GetNbins(); ++ix)
                if (std::fabs(ax->GetBinLowEdge(ix) - split) < 1e-3) ix_lo = ix;
            if (ix_lo < 0) throw std::runtime_error("the region split is not an edge of the closure pair-pT axis");
            const double xlo = ax->GetBinLowEdge(ix_lo), xhi = ax->GetBinUpEdge(ax->GetNbins());

            const std::string headline = std::string(ss ? "same-sign" : "opposite-sign") + " muon pairs"
                                       + (ver == "signal" ? " in the single-b signal region" : " (all)");
            tab << "\n## " << headline << "\n";
            std::vector<std::vector<TGraphErrors*>> gr(kRB.size(), std::vector<TGraphErrors*>(neta, nullptr));
            std::vector<TGraphErrors*> gfb_all(neta, nullptr);
            std::vector<double> integ(kRB.size(), 0.), chi2(kRB.size(), 0.);
            std::vector<int> npt(kRB.size(), 0);
            double den_tot = 0.;
            for (int iz = 1; iz <= neta; ++iz) {
                TH1D* den = Row(hden, iz, Form("den_%s_%s_%d", sign.c_str(), ver.c_str(), iz));
                for (int ix = ix_lo; ix <= ax->GetNbins(); ++ix) den_tot += den->GetBinContent(ix);
                for (size_t is = 0; is < kRB.size(); ++is) {
                    const std::string k = kRB[is].key;
                    TH1D* num = Row(GetOrThrow<TH2D>(fin, pre + "num_epsmc_" + k), iz, Form("n%zu_%d", is, iz));
                    TH1D* A   = Row(GetOrThrow<TH2D>(fin, pre + "numA_epsmc_" + k), iz, Form("a%zu_%d", is, iz));
                    TH1D* B   = Row(GetOrThrow<TH2D>(fin, pre + "numB_epsmc_" + k), iz, Form("b%zu_%d", is, iz));
                    TH1D* r = (TH1D*)num->Clone(Form("r%zu_%d", is, iz));
                    r->SetDirectory(nullptr);
                    r->Divide(den);
                    SetConditionalRatioErrors(r, den, A, B);
                    auto* g = new TGraphErrors();
                    auto* gfb = new TGraphErrors();   // dr_fit series, cells without an accepted expo fit
                    const double eta_c = 0.5 * (eta_ranges[iz - 1].first + eta_ranges[iz - 1].second);
                    for (int ix = ix_lo; ix <= ax->GetNbins(); ++ix) {
                        integ[is] += num->GetBinContent(ix);
                        if (den->GetBinContent(ix) <= 0. || r->GetBinError(ix) <= 0.) continue;
                        const double x = ax->GetBinCenter(ix) * (1. + kRB[is].dx), y = r->GetBinContent(ix), e = r->GetBinError(ix);
                        TGraphErrors* gd = (is == 1 && !expo_accepted(ax->GetBinCenter(ix), eta_c)) ? gfb : g;
                        gd->SetPoint(gd->GetN(), x, y); gd->SetPointError(gd->GetN() - 1, 0., e);
                        chi2[is] += (y - 1.) * (y - 1.) / (e * e); ++npt[is];
                        tab << Form("  %-34s pT [%.1f,%.1f) eta^pair [%.1f,%.1f): %.4f +- %.4f\n", k.c_str(), ax->GetBinLowEdge(ix),
                                    ax->GetBinUpEdge(ix), eta_ranges[iz - 1].first, eta_ranges[iz - 1].second, y, e);
                    }
                    gr[is][iz - 1] = g;
                    if (is == 1) gfb_all[iz - 1] = gfb; else delete gfb;
                    delete num; delete A; delete B; delete r;
                }
                delete den;
            }
            for (size_t is = 0; is < kRB.size(); ++is)
                tab << Form("  %-34s integrated closure %.4f, chi2 vs 1 = %.1f / %d cells\n", kRB[is].key.c_str(),
                            den_tot > 0. ? integ[is] / den_tot : -1., chi2[is], npt[is]);

            // ---- canvas: header strip + 3x3 panels
            const int W = 1500, H = 1400;
            TCanvas c(Form("c_%s_%s", sign.c_str(), ver.c_str()), "", W, H);
            TPad head("head", "", 0., 0.88, 1., 1.); head.Draw();
            TPad body("body", "", 0., 0., 1., 0.88); body.Draw();
            head.cd();
            TLatex t; t.SetNDC(); t.SetTextFont(42);
            t.SetTextSize(0.15);
            t.DrawLatex(0.02, 0.82, Form("%s, %s", cfg.sample_text.c_str(), wp_text.c_str()));
            t.DrawLatex(0.02, 0.64, Form("%s, p_{T}^{pair} > %.1f GeV;   closure = #Sigma_{2mu4-passing} w / #varepsilon_{trig}  /  #Sigma_{all} w",
                                         headline.c_str(), split));
            auto* leg = new TLegend(0.02, 0.02, 0.98, 0.58);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.115); leg->SetNColumns(1);
            for (size_t is = 0; is < kRB.size(); ++is) {
                auto* gd = new TGraphErrors(); gd->SetMarkerStyle(kRB[is].mk); gd->SetMarkerColor(kRB[is].col); gd->SetLineColor(kRB[is].col);
                const std::string grp = (is == 1) ? (folded ? " in 3 |#eta^{pair}| cells" : " in 9 #eta^{pair} cells") : "";
                leg->AddEntry(gd, Form("%s%s  (integrated %.3f, #chi^{2}/n = %.1f/%d)", (ss ? kRB[is].legend_ss : kRB[is].legend_os).c_str(), grp.c_str(),
                                       den_tot > 0. ? integ[is] / den_tot : -1., chi2[is], npt[is]), "lp");
            }
            {
                auto* gd = new TGraphErrors(); gd->SetMarkerStyle(25); gd->SetMarkerColor(kRB[1].col); gd->SetLineColor(kRB[1].col);
                leg->AddEntry(gd, "same, cells without an accepted #DeltaR fit (interpolation or single-value fallback)", "lp");
            }
            leg->Draw();
            body.cd();
            const int ncol = (int)std::ceil(std::sqrt((double)neta)), nrow = (neta + ncol - 1) / ncol;
            body.Divide(ncol, nrow, 0.002, 0.002);
            // one y range for the canvas, from the central values (capped), arrows for points beyond it
            double ymin = 1., ymax = 1.;
            for (auto& v : gr) for (auto* g : v) for (int i = 0; i < g->GetN(); ++i) { ymin = std::min(ymin, g->GetY()[i]); ymax = std::max(ymax, g->GetY()[i]); }
            for (auto* g : gfb_all) if (g) for (int i = 0; i < g->GetN(); ++i) { ymin = std::min(ymin, g->GetY()[i]); ymax = std::max(ymax, g->GetY()[i]); }
            ymin = std::max(0.0, std::min(0.8, ymin - 0.1)); ymax = std::min(3.0, std::max(1.2, ymax + 0.1));
            for (int iz = 1; iz <= neta; ++iz) {
                body.cd(iz);
                gPad->SetLogx(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.11); gPad->SetRightMargin(0.03);
                TH1* fr = gPad->DrawFrame(xlo, ymin, xhi, ymax);
                fr->GetXaxis()->SetTitle("p_{T}^{pair} [GeV]"); fr->GetYaxis()->SetTitle("closure");
                fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
                fr->GetXaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetLabelSize(0.05);
                fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent();
                auto* one = new TLine(xlo, 1., xhi, 1.); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->Draw();
                // log axis: MoreLogLabels stops at 100 -> label 120 and 150 by hand (user coordinates of a log pad = log10)
                for (double xl : {120., 150.}) {
                    if (xl > xhi + 1e-6) continue;
                    const double lm = gPad->GetLeftMargin(), rm = gPad->GetRightMargin(), bm = gPad->GetBottomMargin();
                    const double u = lm + (1. - lm - rm) * std::log(xl / xlo) / std::log(xhi / xlo);
                    TLatex lx; lx.SetNDC(); lx.SetTextFont(42); lx.SetTextSize(0.05); lx.SetTextAlign(23);
                    lx.DrawLatex(u, bm - 0.012, Form("%.0f", xl));
                }
                for (size_t is = 0; is < kRB.size(); ++is) {
                    TGraphErrors* g = gr[is][iz - 1];
                    g->SetMarkerStyle(kRB[is].mk); g->SetMarkerColor(kRB[is].col); g->SetLineColor(kRB[is].col); g->SetMarkerSize(1.1);
                    g->Draw("PZ same");
                    if (is == 1 && gfb_all[iz - 1] && gfb_all[iz - 1]->GetN()) {
                        TGraphErrors* gf = gfb_all[iz - 1];
                        gf->SetMarkerStyle(25); gf->SetMarkerColor(kRB[1].col); gf->SetLineColor(kRB[1].col); gf->SetMarkerSize(1.1);
                        gf->Draw("PZ same");
                    }
                    for (int i = 0; i < g->GetN(); ++i) {
                        const double y = g->GetY()[i];
                        if (y <= ymax && y >= ymin) continue;
                        TLatex a; a.SetTextColor(kRB[is].col); a.SetTextSize(0.045); a.SetTextAlign(21);
                        a.DrawLatex(g->GetX()[i], y > ymax ? ymax - 0.07 * (ymax - ymin) : ymin + 0.03 * (ymax - ymin),
                                    Form("%s%.2f", y > ymax ? "#uparrow" : "#downarrow", y));
                    }
                }
                TLatex pl; pl.SetNDC(); pl.SetTextFont(42); pl.SetTextSize(0.06);
                pl.DrawLatex(0.18, 0.925, Form("%.1f < #eta^{pair} < %.1f", eta_ranges[iz - 1].first, eta_ranges[iz - 1].second));
            }
            const std::string png = outdir + "closure_regionB_" + std::string(ss ? "same_sign" : "opposite_sign") + "_"
                                  + (ver == "signal" ? "single_b_signal_cuts" : "all") + ".png";
            c.SaveAs(png.c_str());
        }
        fin->Close();
        ffit->Close();
    }
    std::cout << "wrote " << outdir << "closure_regionB_table.txt" << std::endl;
}
