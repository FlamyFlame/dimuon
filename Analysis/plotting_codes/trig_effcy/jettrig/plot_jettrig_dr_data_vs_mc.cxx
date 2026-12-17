// =================================================================================================
// plot_jettrig_dr_data_vs_mc.cxx -- pp24 2mu4 eps_dR: RAW DATA from the jet-triggered sample vs the pp24 MC
// (docs/tracking/pp24_jettrig_mu4_dr_data_check.md Physics Procedure §3d-e). No fit of the data (§3d).
//
// Per pair sign (os/, ss/) and coarse pair-pT bin (ParamsSet::pair_pt_coarse_bins, read off the histogram axes):
//   9eta/ : 3 x 3 panels = CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap
//           data raw | MC raw (own sign, Step 3) | MC APPLIED curve = PairTrigEffCrossxEvaluator's D11 cascade, the exact
//           crossx call (Candidate(sign, SourceOf(...))->Eval at the cell centre, as plot_dr_fit_applied.cxx)
//   3eta/ : 3 panels = the sign-independent |eta^pair| fold (MakeDrEtaGroups "nocorr": |eta| < 1, 1-2, 2-2.2)
//           data raw | MC raw | MC 3-|eta^pair| "applied" fit = the cascade's own-sign 3-|eta^pair| source
//           (Candidate(sign, 1)): the expo / polynomial form that serves this (pair pT, |eta^pair|) cell
// Data and MC raw points are formed by the SAME code (dr_correction_cell_groups.h DrGroupCellRatio: num/denom/errA/errB
// summed over the cell's source bins, then the conditional-binomial error), from the data Step-3 hists
// (FillPPJetTrigEffHists.cxx) and the MC Step-3 hists (FillMCTrigEffHists.cxx). The axes of the two are REQUIRED equal.
// Usage (from this directory): root -l -b -q 'plot_jettrig_dr_data_vs_mc.cxx+'   [('...cxx+(false)') = Medium]
// Output: JetTrigCfg::PlotDir(use_tight_wp) + "dr/{9eta,3eta}/{os,ss}/"   (PNG only)
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../mc_based/dr_correction_sample_cfg.h"
#include "../mc_based/dr_correction_cell_groups.h"
#include "../mc_based/dr_correction_ratio.h"
#include "../../../Utilities/PairTrigEffCrossxEvaluator.h"
#include "../../../Utilities/PPJetTrigConfig.h"

namespace JetDr {

const double kXlo = 0.0, kXhi = 1.0;
const Color_t kData = kBlack, kMC = kRed + 1, kApp = kAzure + 2;

TFile* Open(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("plot_jettrig_dr_data_vs_mc: cannot open " + p);
    return f;
}
TH3D* Need3(TFile* f, const std::string& n)
{
    auto* h = dynamic_cast<TH3D*>(f->Get(n.c_str()));
    if (!h) throw std::runtime_error("plot_jettrig_dr_data_vs_mc: missing " + n + " in " + f->GetName());
    return h;
}
void SameAxis(const TAxis* a, const TAxis* b, const std::string& what)
{
    if (a->GetNbins() != b->GetNbins()) throw std::runtime_error("data/MC " + what + " axes differ (bin count)");
    for (int i = 1; i <= a->GetNbins() + 1; ++i)
        if (std::fabs(a->GetBinLowEdge(i) - b->GetBinLowEdge(i)) > 1e-4)
            throw std::runtime_error("data/MC " + what + " axes differ at edge " + std::to_string(i));
}

// the four Step-3 hists of one sample and sign
// + errC/errD (denominator node) = the expected-variance error terms (doc D12), for data AND MC
struct S3 { TH3D *n, *d, *a, *b, *c, *q; };
S3 Load(TFile* f, const std::string& prefix)
{
    return {Need3(f, prefix + "zoom_vs_pt_eta_num"), Need3(f, prefix + "zoom_vs_pt_eta_denom"),
            Need3(f, prefix + "zoom_vs_pt_eta_errA"), Need3(f, prefix + "zoom_vs_pt_eta_errB"),
            Need3(f, prefix + "zoom_vs_pt_eta_errC"), Need3(f, prefix + "zoom_vs_pt_eta_errD")};
}

// raw points of one grouped cell; also returns the number of denominator entries in [kXlo, kXhi]
TGraphErrors* CellPoints(const S3& s, const DrAxisGroups& Gpt, const DrAxisGroups& Geta, int iy, int iz,
                         const std::string& nm, double& n_den, double& ylo, double& yhi)
{
    std::unique_ptr<TH1D> r(DrGroupCellRatio(s.n, s.d, s.a, s.b, nullptr, nullptr, Gpt, Geta, iy, iz, nm.c_str(), s.c, s.q));   // expected-variance errors (D12)
    // denominator entries in the cell (= pairs for data, weight 1; the MC value is a sum of weights and is not printed)
    n_den = 0;
    for (const auto& yr : Gpt.ranges[iy - 1]) for (const auto& zr : Geta.ranges[iz - 1])
        n_den += s.d->Integral(1, s.d->GetNbinsX(), yr.first, yr.second, zr.first, zr.second);
    auto* g = new TGraphErrors();
    for (int i = 1; i <= r->GetNbinsX(); ++i) {
        const double x = r->GetBinCenter(i);
        if (x < kXlo || x > kXhi || r->GetBinError(i) <= 0.) continue;
        const int k = g->GetN();
        g->SetPoint(k, x, r->GetBinContent(i));
        g->SetPointError(k, 0., r->GetBinError(i));
        ylo = std::min(ylo, r->GetBinContent(i)); yhi = std::max(yhi, std::min(r->GetBinContent(i) + r->GetBinError(i), 3.0));   // frame shows every point (cap 3)
    }
    return g;
}

}  // namespace JetDr

// use_tight_wp: Tight = NOMINAL (default); Medium = the WP-systematic variant (docs/muon_wp_registry.md): the data hists,
// the MC Step-3 hists and the MC applied fits are all taken at that WP.
void plot_jettrig_dr_data_vs_mc(bool use_tight_wp = true)
{
    using namespace JetDr;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const bool tight = use_tight_wp;
    const DrCorrSample cfg = GetDrCorrSample("pp_full", tight);
    PairTrigEffCrossxEvaluator hyb;
    hyb.Load(cfg, tight);
    if (!hyb.cascade || !hyb.have_3 || !hyb.have_ss)
        throw std::runtime_error("plot_jettrig_dr_data_vs_mc: the crossx is not on the D11 cascade (both signs, both groupings)");

    std::unique_ptr<TFile> fd(Open(JetTrigCfg::EffHistFile(tight)));
    std::unique_ptr<TFile> fm(Open(DrCorrHistFile(cfg, tight, MCTrigEffPairPt::FileSuffix() + "_step3")));
    // data and MC Step 3 must carry the SAME forward low-pT exclusion (doc D5)
    if (Mu4FineQEta::ReadExclusion(fd.get()) != Mu4FineQEta::ReadExclusion(fm.get()))
        throw std::runtime_error("plot_jettrig_dr_data_vs_mc: forward exclusion differs, data '" + Mu4FineQEta::ReadExclusion(fd.get())
                                 + "' vs MC '" + Mu4FineQEta::ReadExclusion(fm.get()) + "'");

    for (const std::string sign : {"os", "ss"}) {
        const bool ss = (sign == "ss");
        const S3 D = Load(fd.get(), "h_data_dr_" + sign + "_"), M = Load(fm.get(), "h_mc_dr_" + sign + "_");
        SameAxis(D.d->GetXaxis(), M.d->GetXaxis(), "dR");
        SameAxis(D.d->GetYaxis(), M.d->GetYaxis(), "pair pT");
        SameAxis(D.d->GetZaxis(), M.d->GetZaxis(), "pair eta");
        const DrAxisGroups Gpt = MakeDrIdentityGroups(D.d->GetYaxis());
        static const CommonEffcyConfig ecfg{};
        const auto& eta9 = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
        SameAxis(D.d->GetZaxis(), hyb.dr.expo.h_fit_ok.get()->GetYaxis(), "pair eta (vs applied fit grid)");

        for (const bool fold : {false, true}) {
            const DrAxisGroups Geta = MakeDrEtaGroups(D.d->GetZaxis(), fold, "nocorr");
            if (!fold && Geta.n != (int)eta9.size()) throw std::runtime_error("9-cell eta grid != pair_eta_proj_ranges_coarse_incl_gap");
            const std::string outdir = JetTrigCfg::PlotDir(tight) + "dr/" + (fold ? "3eta/" : "9eta/") + sign + "/";
            if (outdir.rfind(JetTrigCfg::DataArea(), 0) != 0) throw std::runtime_error("output not under the data area: " + outdir);
            gSystem->mkdir(outdir.c_str(), kTRUE);
            // subplot rule: N <= 3 -> one row; else ncols = ceil(sqrt N) >= nrows
            const int ncol = Geta.n <= 3 ? Geta.n : (int)std::ceil(std::sqrt((double)Geta.n)), nrow = (int)std::ceil((double)Geta.n / ncol);

            for (int iy = 1; iy <= Gpt.n; ++iy) {
                const double ptlo = Gpt.edges[iy - 1], pthi = Gpt.edges[iy], ptc = std::sqrt(ptlo * pthi);
                const double head = nrow == 1 ? 0.20 : 0.07;
                TCanvas cv("cv", "", 600 * ncol, (int)(760 * nrow / (1.0 - head)));
                std::vector<TObject*> keep;
                cv.cd();
                TLegend* lg = new TLegend(0.01, 1.0 - 0.97 * head, 0.99, 1.0 - 0.45 * head); keep.push_back(lg);
                {
                    TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(0.30 * head / (nrow == 1 ? 1.6 : 1.0));
                    h.DrawLatex(0.01, 1.0 - 0.30 * head, Form("pp 2024, %s muons, %s,  %.1f < #it{p}_{T}^{pair} < %.1f GeV,  %s",
                                                               tight ? "Tight" : "Medium", ss ? "same sign" : "opposite sign", ptlo, pthi,
                                                               cfg.eps_dr_text.c_str()));
                    lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42);
                    lg->SetTextSize(0.30 * head / (nrow == 1 ? 1.6 : 1.0));
                }
                auto* grid = new TPad("grid", "", 0., 0., 1., 1. - head); keep.push_back(grid);
                grid->Draw();
                grid->Divide(ncol, nrow, 0.002, 0.002);
                for (int iz = 1; iz <= Geta.n; ++iz) {
                    grid->cd(iz);
                    // main pad + ratio pad (data / MC applied fit, doc D13)
                    auto* pu = new TPad(Form("pu%d", iz), "", 0., 0.30, 1., 1.);   // owned by the grid cell (deleted with it)
                    auto* pr = new TPad(Form("pr%d", iz), "", 0., 0.00, 1., 0.30);   // owned by the grid cell
                    pu->Draw(); pr->Draw();
                    pr->cd(); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.02); gPad->SetBottomMargin(0.32);
                    pu->cd(); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.20); gPad->SetBottomMargin(0.02);
                    const double elo = Geta.edges[iz - 1], ehi = Geta.edges[iz], ec = 0.5 * (elo + ehi);
                    double ylo = 1e9, yhi = -1e9, nd = 0, nm = 0;
                    auto* gd = CellPoints(D, Gpt, Geta, iy, iz, Form("d_%s_%d_%d_%d", sign.c_str(), fold, iy, iz), nd, ylo, yhi);
                    auto* gm = CellPoints(M, Gpt, Geta, iy, iz, Form("m_%s_%d_%d_%d", sign.c_str(), fold, iy, iz), nm, ylo, yhi);
                    keep.push_back(gd); keep.push_back(gm);
                    // MC applied curve
                    const int src = fold ? 1 : hyb.SourceOf(ss, ptc, ec);
                    DrCorrectionCrossxEvaluator* app = src >= 0 ? hyb.Candidate(ss, src) : nullptr;
                    if (app && !app->HasFit(ptc, ec)) app = nullptr;   // fits-only routing: this cell has no accepted fit
                    auto* cur = new TGraph(); keep.push_back(cur);
                    std::string form = fold ? "none accepted" : "none (#varepsilon_{#DeltaR} = 1)";
                    if (app) {
                        for (int k = 0; k <= 200; ++k) {
                            const double x = kXlo + (kXhi - kXlo) * k / 200, v = app->Eval(x, ptc, ec);
                            cur->SetPoint(k, x, v); ylo = std::min(ylo, v); yhi = std::max(yhi, v);
                        }
                        form = app->FormAt(ptc, ec) == DrCorrCrossxPolyMethod() ? "polynomial" : "exponential";
                    }
                    ylo = std::max(0.0, std::min(ylo, 0.9)); yhi = std::max(yhi, 1.05);
                    const double pad = 0.08 * (yhi - ylo);
                    TH1* fr = gPad->DrawFrame(kXlo, ylo - pad, kXhi, yhi + pad);
                    fr->GetXaxis()->SetLabelSize(0.);
                    fr->GetYaxis()->SetTitle(cfg.eps_dr_text.c_str());
                    fr->GetYaxis()->SetTitleSize(0.070); fr->GetYaxis()->SetLabelSize(0.062); fr->GetYaxis()->SetTitleOffset(1.0);
                    TLine one; one.SetLineStyle(3); one.SetLineColor(kGray + 1); one.DrawLine(kXlo, 1., kXhi, 1.);
                    if (app) { cur->SetLineColor(kApp); cur->SetLineWidth(3); cur->Draw("L SAME"); }
                    gm->SetMarkerStyle(24); gm->SetMarkerColor(kMC); gm->SetLineColor(kMC); gm->SetMarkerSize(1.0);
                    gm->SetLineWidth(2); gd->SetLineWidth(2);   // 1-px bars anti-alias to grey in the PNG
                    gd->SetMarkerStyle(20); gd->SetMarkerColor(kData); gd->SetLineColor(kData); gd->SetMarkerSize(1.1);
                    if (gm->GetN()) gm->Draw("P SAME");
                    if (gd->GetN()) gd->Draw("P SAME");
                    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.064);
                    t.DrawLatex(0.15, 0.925, fold ? Form("%.1f #leq |#eta^{pair}| < %.1f", elo, ehi)
                                                  : Form("%.1f #leq #eta^{pair} < %.1f", elo, ehi));
                    t.SetTextSize(0.046);
                    t.DrawLatex(0.15, 0.85, Form("data: %.0f pair%s (#DeltaR < %.0f);  MC fit: %s", nd, nd == 1 ? "" : "s", kXhi, form.c_str()));
                    // ratio pad: data and MC raw points / the MC applied fit (only where a fit serves the cell)
                    pr->cd();
                    TH1* frr = gPad->DrawFrame(kXlo, 0.5, kXhi, 1.5);
                    frr->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})"); frr->GetYaxis()->SetTitle("ratio to MC fit");
                    frr->GetYaxis()->SetNdivisions(504);
                    frr->GetXaxis()->SetTitleSize(0.15); frr->GetXaxis()->SetLabelSize(0.14); frr->GetXaxis()->SetTitleOffset(0.95);
                    frr->GetYaxis()->SetTitleSize(0.12); frr->GetYaxis()->SetLabelSize(0.13); frr->GetYaxis()->SetTitleOffset(0.55);
                    TLine l1; l1.SetLineStyle(2); l1.SetLineColor(kApp); l1.DrawLine(kXlo, 1., kXhi, 1.);
                    if (app) {
                        for (auto* g : {gm, gd}) {
                            if (!g->GetN()) continue;
                            auto* gr = static_cast<TGraphErrors*>(g->Clone()); keep.push_back(gr);
                            for (int j = 0; j < gr->GetN(); ++j) {
                                const double f = app->Eval(gr->GetX()[j], ptc, ec);
                                gr->SetPoint(j, gr->GetX()[j], gr->GetY()[j] / f);
                                gr->SetPointError(j, 0., gr->GetEY()[j] / f);
                            }
                            gr->Draw("P SAME");
                        }
                        // data vs MC applied fit, per dR range (stdout summary for the tracking doc, D14)
                        double c2[2] = {0, 0}, sp[2] = {0, 0}; int np[2] = {0, 0};
                        for (int j = 0; j < gd->GetN(); ++j) {
                            const double x = gd->GetX()[j], e = gd->GetEY()[j]; if (e <= 0.) continue;
                            const double pl = (gd->GetY()[j] - app->Eval(x, ptc, ec)) / e; const int r = x < 0.5 ? 0 : 1;
                            c2[r] += pl * pl; sp[r] += pl; ++np[r];
                        }
                        std::cout << Form("PULLS %s %s pt[%.2f,%.2f] eta[%.1f,%.1f] npairs %.0f | dR<0.5 chi2 %.1f/%d mean %+.2f | dR 0.5-1 chi2 %.1f/%d mean %+.2f",
                                          fold ? "3eta" : "9eta", sign.c_str(), ptlo, pthi, elo, ehi, nd, c2[0], np[0], np[0] ? sp[0] / np[0] : 0.,
                                          c2[1], np[1], np[1] ? sp[1] / np[1] : 0.) << std::endl;
                    } else {
                        TLatex nf; nf.SetNDC(); nf.SetTextFont(42); nf.SetTextSize(0.12); nf.DrawLatex(0.35, 0.6, "no applied fit");
                    }
                    if (iz == 1) {
                        lg->AddEntry(gd, "data, jet-triggered (raw)", "pe");
                        lg->AddEntry(gm, "Pythia8 MC (raw)", "pe");
                        lg->AddEntry(cur, fold ? "MC, 3-|#eta^{pair}| fit as applied" : "MC, applied in the cross section", "l");
                    }
                }
                cv.cd(); lg->Draw();
                const std::string png = outdir + Form("dr_jettrig_vs_mc_%s_%s_pair_pt_%.2f_%.2f.png", fold ? "3eta" : "9eta", sign.c_str(), ptlo, pthi);
                cv.SaveAs(png.c_str());
                for (auto* o : keep) delete o;
            }
        }
    }
}
