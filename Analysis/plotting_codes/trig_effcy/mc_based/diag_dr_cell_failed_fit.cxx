// =============================================================================
// diag_dr_cell_failed_fit.cxx -- DIAGNOSIS (exempt from /review-plot): one Step-3 eps_dR cell whose applied
// fit is rejected by the evaluator, drawn with everything that decided it (user 2026-11-13):
//   measured eps_dR points (fit domain dR < 1), the large-dR plateau the evaluator screens against
//   (dR in [MCTrigEffPlateau::kLo, kHi]), the REJECTED exponential fit as stored, the interpolation, and a
//   REFIT of the same exponential without the points with y = 0 -- same formula, limits and seed rule as
//   fit_dr_corrections.cxx (C0 = mean of points at dR >= Rp, A0 = y(first) - C0, restricted shape A < 0, p >= 1).
// Prints the screens: converged / physical (fit stage) and DrCorrPlateauUsable + DrCorrBaselineConsistent
// (evaluator) for the stored fit, the refit and the interpolation.
// Usage: root -l -b -q 'diag_dr_cell_failed_fit.cxx+(6, 9, "nocorr_9eta")'   (pair-pT bin, eta bin, grouping)
// Output: <out_base>/step3_dr_fit/compr_3_vs_9_paireta_bin/diagnosis/failed_fit_<mode>_pt<i>_eta<j>.png
// =============================================================================
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

#include <TCanvas.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_apply.h"
#include "../../../Utilities/MCTrigEffPlateauWindow.h"

namespace {
const double kRp = 0.5;   // flat onset of the fit stage (fit report: "flat onset Rp = 0.5")
template <class T> T* Need(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("diag_dr_cell_failed_fit: missing " + n + " in " + f->GetName());
    return o;
}
std::string Screens(double C, double eC, double plat, double eplat)
{
    return Form("C = %.3f, C / plateau = %.2f (allowed %.2f-%.2f%s): %s", C, C / plat, 1. / kDrCorrBaselineMaxRatio,
                kDrCorrBaselineMaxRatio, DrCorrBaselineScreenApplies(plat, eplat, true) ? "" : "; SKIPPED, plateau rel. err > limit",
                (DrCorrPlateauUsable(C, eC) && DrCorrBaselineConsistent(C, plat, eplat, true)) ? "ACCEPTED" : "REJECTED");
}
}  // namespace

void diag_dr_cell_failed_fit(int iy = 6, int iz = 9, const std::string& mode = "nocorr_9eta")
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    const DrCorrSample cfg = GetDrCorrSample("pp_full", true);   // pp: D49 imprecise-plateau skip applies
    std::unique_ptr<TFile> fe(TFile::Open(DrCorrFitFile(cfg, true, 3, "expo", "os", mode).c_str(), "READ"));
    std::unique_ptr<TFile> fi(TFile::Open(DrCorrFitFile(cfg, true, 3, "interp", "os", mode).c_str(), "READ"));
    if (!fe || fe->IsZombie() || !fi || fi->IsZombie()) throw std::runtime_error("diag_dr_cell_failed_fit: cannot open the fit files");
    const std::string cell = Form("pt%d_eta%d", iy, iz);
    auto* g  = Need<TGraphErrors>(fe.get(), "g_step3_" + cell);
    auto* f0 = Need<TF1>(fe.get(), "f_step3_" + cell);
    auto* hp = Need<TH2D>(fe.get(), "h_step3_plateau");
    auto* gk = Need<TGraph>(fi.get(), "gknots_step3_" + cell);
    const double plat = hp->GetBinContent(iy, iz), eplat = hp->GetBinError(iy, iz);
    const double ptlo = hp->GetXaxis()->GetBinLowEdge(iy), pthi = hp->GetXaxis()->GetBinUpEdge(iy);
    const double etlo = hp->GetYaxis()->GetBinLowEdge(iz), ethi = hp->GetYaxis()->GetBinUpEdge(iz);

    // refit without the y = 0 points, same recipe as fit_dr_corrections.cxx (expo, nocorr, Step 3)
    auto* g2 = new TGraphErrors();
    for (int i = 0; i < g->GetN(); ++i)
        if (g->GetY()[i] > 0.) { const int n = g2->GetN(); g2->SetPoint(n, g->GetX()[i], g->GetY()[i]); g2->SetPointError(n, 0., g->GetEY()[i]); }
    double sum = 0.; int nc = 0;
    for (int i = 0; i < g2->GetN(); ++i) if (g2->GetX()[i] >= kRp) { sum += g2->GetY()[i]; ++nc; }
    const double C0 = (nc > 0 && sum > 0.) ? sum / nc : 1.;
    double A_seed = g2->GetY()[0] - C0;
    if (!(A_seed < -0.01)) A_seed = -0.2;
    if (A_seed <= -4.9) A_seed = -1.0;
    auto* f1 = new TF1("f_refit", f0->GetTitle(), 0., 1.);
    f1->SetParameters(A_seed, 0.25, 1.5, C0);
    for (int ip = 0; ip < 4; ++ip) { double a, b; f0->GetParLimits(ip, a, b); f1->SetParLimits(ip, a, b); }
    const auto fr = g2->Fit(f1, "QRNS");
    const bool ok = fr.Get() && fr->IsValid() && fr->Ndf() > 0;

    const double Cs = f0->GetParameter(3), eCs = f0->GetParError(3);
    const double Cr = f1->GetParameter(3), eCr = f1->GetParError(3);
    const double Ci = gk->Eval(DrCorrectionEvaluator::kDrMax);
    std::cout << Form("cell %g-%g GeV x %g-%g (%s): measured plateau dR in [%g,%g] = %.3f +- %.3f\n", ptlo, pthi, etlo, ethi,
                      mode.c_str(), MCTrigEffPlateau::kLo, MCTrigEffPlateau::kHi, plat, eplat)
              << "  stored expo (all points): chi2/ndf " << f0->GetChisquare() << "/" << f0->GetNDF() << ", " << Screens(Cs, eCs, plat, eplat) << "\n"
              << "  refit expo (y = 0 removed): " << (ok ? "converged" : "NOT converged") << ", chi2/ndf " << f1->GetChisquare() << "/"
              << f1->GetNDF() << Form(", A %.3f lambda %.3f p %.2f, ", f1->GetParameter(0), f1->GetParameter(1), f1->GetParameter(2))
              << Screens(Cr, eCr, plat, eplat) << "\n"
              << "  interpolation: flat level = " << Ci << ", " << Screens(Ci, 0., plat, eplat) << std::endl;

    // ---- plot ----
    TCanvas c("c", "", 1300, 950);
    c.SetLeftMargin(0.12); c.SetRightMargin(0.04); c.SetTopMargin(0.33);
    double ymax = 1.6;
    for (int i = 0; i < g->GetN(); ++i) ymax = std::max(ymax, std::min(2.6, g->GetY()[i] + g->GetEY()[i]));
    TH1* fr0 = c.DrawFrame(0., 0., 1., ymax);
    fr0->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})");
    fr0->GetYaxis()->SetTitle("#varepsilon_{#DeltaR}^{2mu4}");
    TBox band(0., plat - eplat, 1., plat + eplat); band.SetFillColorAlpha(kGray, 0.5); band.Draw();
    TLine lp(0., plat, 1., plat); lp.SetLineColor(kGray + 2); lp.SetLineStyle(2); lp.Draw();
    gk->SetLineColor(kOrange + 7); gk->SetLineWidth(2); gk->Draw("L SAME");
    f0->SetRange(0., 1.); f0->SetLineColor(kRed + 1); f0->SetLineWidth(2); f0->Draw("SAME");
    f1->SetLineColor(kBlue + 1); f1->SetLineStyle(2); f1->SetLineWidth(2); f1->Draw("SAME");
    g->SetMarkerStyle(20); g->SetMarkerColor(kBlack); g->SetLineColor(kBlack); g->Draw("P SAME");
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.030);
    t.SetTextSize(0.026);
    t.DrawLatex(0.12, 0.960, Form("Pythia8 pp (2024 conditions), Tight muons, opposite sign,  %.4g < p_{T}^{pair} < %.4g GeV,  %.1f < #eta^{pair} < %.1f  (%s)",
                                  ptlo, pthi, etlo, ethi, mode == "nocorr_9eta" ? "9 #eta^{pair} bins" : "3 |#eta^{pair}| bins"));
    t.SetTextSize(0.024);
    t.DrawLatex(0.12, 0.925, "f = C + A e^{-(#DeltaR/#lambda)^{p}},  A #leq 0,  p #geq 1;  accepted only if 2/3 < C / plateau < 1.5 (screen skipped if #sigma_{plateau} / plateau > 0.15)");
    auto* leg = new TLegend(0.12, 0.685, 0.96, 0.905);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.022);
    leg->AddEntry(g, "MC, measured #varepsilon_{#DeltaR}", "pe");
    leg->AddEntry(&band, Form("plateau at %.1f < #DeltaR < %.1f: %.3f #pm %.3f", MCTrigEffPlateau::kLo, MCTrigEffPlateau::kHi, plat, eplat), "f");
    leg->AddEntry(f0, Form("exponential fit (rejected): C = %.3f, C/plateau = %.2f", Cs, Cs / plat), "l");
    leg->AddEntry(f1, Form("refit without the zero point: C = %.3f, C/plateau = %.2f", Cr, Cr / plat), "l");
    leg->AddEntry(gk, Form("interpolation (rejected): flat level %.3f", Ci), "l");
    leg->Draw();
    const std::string outdir = cfg.out_base + "step3_dr_fit/compr_3_vs_9_paireta_bin/diagnosis/";
    if (outdir.rfind("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/", 0) != 0) throw std::runtime_error("output outside the data area");
    gSystem->mkdir(outdir.c_str(), kTRUE);
    c.SaveAs((outdir + "failed_fit_" + mode + "_" + cell + ".png").c_str());
}
