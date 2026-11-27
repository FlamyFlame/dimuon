// EVENT-level primary-vertex z: Pb+Pb 2024 data vs the HIJING-overlay FULL MC with the current production weight
// (incl. the Gaussian vertex-z weight w_z; data unweighted). Draw stage of fill_event_geometry.cxx (selection there).
// DIAGNOSIS plot (exempt from /review-plot). Doc: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (2026-11-24).
//
// The MC vertex is pinned at 5 z points, so a bin-by-bin ratio is undefined. Left: density in 2 mm bins (log y: the
// MC spikes are >1 decade above the data, linear would hide the data). Right: event fraction in the 5 cells bounded by
// the midpoints between neighbouring z points (|z| < 250 mm = skim cut as the outer edges), ratio data / MC.
// f_z of OverlayPbPb24VtxZFrac() = the MC fractions once all z points are produced.
// Usage: root -l -b -q 'plot_vtxz_data_vs_overlay.cxx+("<hist_dir>")' -> event_geometry/<hist_dir>/vtxz_data_vs_overlay_{liny,logy}.png
// (left panel in linear AND log y: the MC peaks are exact points, 100 % of the weight within 0.2 mm -- no tails)
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"

void plot_vtxz_data_vs_overlay(std::string hist_dir = "frozen20261125")
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string base = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/";
    TFile fd((base + "hists/" + hist_dir + "/data_pbpb24.root").c_str()), fm((base + "hists/" + hist_dir + "/mc_overlay_full.root").c_str());
    auto* d0 = dynamic_cast<TH1D*>(fd.Get("h_vtxz")); auto* m0 = dynamic_cast<TH1D*>(fm.Get("h_vtxz"));
    if (!d0 || !m0) throw std::runtime_error("missing h_vtxz");
    if (d0->GetBinContent(0) + d0->GetBinContent(d0->GetNbinsX() + 1) + m0->GetBinContent(0) + m0->GetBinContent(m0->GetNbinsX() + 1) > 0)
        throw std::runtime_error("events outside |z| < 250 mm");
    const std::vector<double>& z = OverlayPbPb24VtxZmm(); const std::vector<double>& fz = OverlayPbPb24VtxZFrac();

    // Gaussian fit to the data (beam-spot model check), +-100 mm
    auto* dfit = (TH1D*)d0->Clone("dfit"); dfit->Rebin(20); dfit->Scale(1. / d0->Integral(), "width");
    TF1 g("g", "gaus", -100., 100.); dfit->Fit(&g, "RQN");
    printf("data: mean %.2f rms %.2f mm; Gaussian fit (|z|<100 mm) mu %.2f sigma %.2f mm\n", d0->GetMean(), d0->GetRMS(), g.GetParameter(1), g.GetParameter(2));
    printf("MC:   mean %.2f rms %.2f mm\n", m0->GetMean(), m0->GetRMS());
    double mz = 0., mz2 = 0.; for (size_t i = 0; i < z.size(); ++i) { mz += fz[i] * z[i]; mz2 += fz[i] * z[i] * z[i]; }
    printf("f_z (all points present): mean %.2f rms %.2f mm\n", mz, std::sqrt(mz2 - mz * mz));

    std::vector<double> ed = {-250.};
    for (size_t i = 0; i + 1 < z.size(); ++i) ed.push_back(0.5 * (z[i] + z[i + 1]));
    ed.push_back(250.);
    TH1D cd("cd", "", z.size(), 0., z.size()), cm("cm", "", z.size(), 0., z.size()), cf("cf", "", z.size(), 0., z.size()), cr("cr", "", z.size(), 0., z.size());
    for (size_t i = 0; i < z.size(); ++i) {
        // 0.1 mm bins; assign by bin centre (cell edges fall at most half a bin off)
        const int b1 = d0->FindBin(ed[i] + 1e-6), b2 = d0->FindBin(ed[i + 1] - 1e-6);
        double ed_, em_; const int lo = (i == 0) ? b1 : b1 + (d0->GetBinCenter(b1) < ed[i]), hi = b2 - (d0->GetBinCenter(b2) >= ed[i + 1]);
        const double nd = d0->IntegralAndError(lo, hi, ed_), nm = m0->IntegralAndError(lo, hi, em_);
        const int k = (int)i + 1;
        cd.SetBinContent(k, nd / d0->Integral()); cd.SetBinError(k, ed_ / d0->Integral());
        cm.SetBinContent(k, nm / m0->Integral()); cm.SetBinError(k, em_ / m0->Integral());
        cf.SetBinContent(k, fz[i]); cf.SetBinError(k, 0.);
        printf("z cell [%.2f, %.2f] point %.1f: data %.4f MC %.4f f_z %.2f | data/MC %.3f data/f_z %.3f\n", ed[i], ed[i + 1], z[i],
               cd.GetBinContent(k), cm.GetBinContent(k), fz[i], cd.GetBinContent(k) / cm.GetBinContent(k), cd.GetBinContent(k) / fz[i]);
    }

    const std::string od = base + hist_dir + "/";
    gSystem->mkdir(od.c_str(), true);
  for (int logy = 0; logy < 2; ++logy) {
    TCanvas c(Form("c%d", logy), "", 1800, 820);
    auto fmt = [](TH1* h) { for (TAxis* a : {h->GetXaxis(), h->GetYaxis()}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(20); a->SetTitleSize(23); } };
    // ---- left
    auto* pl = new TPad("pl", "", 0., 0., 0.5, 1.); pl->SetMargin(0.15, 0.03, 0.11, 0.06); pl->SetTicks(1, 1); pl->SetLogy(logy); pl->Draw(); pl->cd();
    auto* d = (TH1D*)d0->Clone(Form("d%d", logy)); auto* m = (TH1D*)m0->Clone(Form("m%d", logy));
    d->Rebin(20); m->Rebin(20); d->Scale(1. / d0->Integral(), "width"); m->Scale(1. / m0->Integral(), "width");
    d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetLineColor(kBlack); m->SetLineColor(kRed + 1); m->SetLineWidth(2);
    TH1F* f1 = pl->DrawFrame(-200., logy ? 2e-6 : 0., 200., logy ? 30. : 1.15 * m->GetBinContent(m->GetMaximumBin())); fmt(f1);
    f1->GetXaxis()->SetTitle("z_{vtx} [mm]"); f1->GetYaxis()->SetTitle("(1/N) dN/dz_{vtx} [mm^{-1}]"); f1->GetYaxis()->SetTitleOffset(1.6);
    m->Draw("hist same"); d->Draw("PE same");
    TF1 gt("gt", "gausn", -200., 200.); gt.SetParameters(1., -4.8, 47.4); gt.SetLineColor(kBlue + 1); gt.SetLineStyle(2); gt.SetNpx(500); gt.Draw("same");
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(19); t.DrawLatex(0.19, 0.89, "HLT_mu4, #geq 2 reconstructed muons");
    auto* l1 = new TLegend(0.18, 0.70, 0.95, 0.87); l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextFont(43); l1->SetTextSize(19);
    l1->AddEntry(d, "Pb+Pb 2024 data, event selection", "PE");
    l1->AddEntry(m, "Pythia8 + HIJING overlay MC, w_{z} applied", "L");
    l1->AddEntry(&gt, "Gaussian, #mu = -4.8 mm, #sigma = 47.4 mm", "L"); l1->Draw();
    // ---- right
    c.cd();
    auto* pt = new TPad("pt", "", 0.5, 0.36, 1., 1.); pt->SetMargin(0.15, 0.03, 0.02, 0.094); pt->SetTicks(1, 1); pt->Draw();
    auto* pb = new TPad("pb", "", 0.5, 0., 1., 0.36); pb->SetMargin(0.15, 0.03, 0.31, 0.03); pb->SetTicks(1, 1); pb->Draw();
    pt->cd();
    cf.SetLineColor(kBlue + 1); cf.SetLineStyle(2); cf.SetLineWidth(2); cm.SetLineColor(kRed + 1); cm.SetMarkerColor(kRed + 1); cm.SetLineWidth(2);
    cd.SetMarkerStyle(20); cd.SetMarkerSize(1.1); cd.SetLineColor(kBlack); fmt(&cm);
    cm.SetMinimum(0.); cm.SetMaximum(0.85); cm.GetYaxis()->SetTitle("fraction of events"); cm.GetYaxis()->SetTitleOffset(1.6); cm.GetXaxis()->SetLabelSize(0);
    cm.Draw("hist E"); cf.Draw("hist same"); cd.Draw("PE same");
    auto* l2 = new TLegend(0.18, 0.62, 0.95, 0.88); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextFont(43); l2->SetTextSize(19);
    l2->AddEntry(&cd, "Pb+Pb 2024 data, event selection", "PE");
    l2->AddEntry(&cm, "Pythia8 + HIJING overlay MC, w_{z} applied", "L");
    l2->AddEntry(&cf, "target fractions f_{z} of w_{z}", "L"); l2->Draw();
    pb->cd();
    cr.Divide(&cd, &cm);
    auto* cr2 = (TH1D*)cd.Clone("cr2"); cr2->Divide(&cf);   // cf has no error
    cr.SetMarkerStyle(20); cr.SetMarkerColor(kRed + 1); cr.SetLineColor(kRed + 1); cr2->SetMarkerStyle(24); cr2->SetMarkerColor(kBlue + 1); cr2->SetLineColor(kBlue + 1);
    const double rmax = 1.2 * std::max(cr.GetBinContent(cr.GetMaximumBin()), cr2->GetBinContent(cr2->GetMaximumBin()));
    cr.SetMinimum(0.08); cr.SetMaximum(rmax * 4.); pb->SetLogy();   // log: the ratio spans 2 decades while the +z points are almost unproduced
    fmt(&cr); for (size_t i = 0; i < z.size(); ++i) cr.GetXaxis()->SetBinLabel(i + 1, i == 0 ? Form("z < %.1f", ed[1]) : i + 1 == z.size() ? Form("z > %.1f", ed[i]) : Form("[%.1f, %.1f]", ed[i], ed[i + 1]));
    cr.GetXaxis()->SetTitle("z_{vtx} [mm]"); cr.GetXaxis()->SetTitleOffset(1.3); cr.GetYaxis()->SetTitle("data / MC"); cr.GetYaxis()->SetTitleOffset(1.6);
    cr.Draw("PE"); cr2->Draw("PE same");
    auto* one = new TLine(0., 1., z.size(), 1.); one->SetLineStyle(2); one->Draw();
    // legend above the points: ratio maximum raised (rmax * 4) so the row of entries clears the outer-cell points
    auto* l3 = new TLegend(0.40, 0.78, 0.97, 0.95); l3->SetBorderSize(0); l3->SetFillStyle(0); l3->SetTextFont(43); l3->SetTextSize(18); l3->SetNColumns(2);
    l3->AddEntry(&cr, "data / MC", "PE"); l3->AddEntry(cr2, "data / f_{z}", "PE"); l3->Draw();
    c.SaveAs((od + (logy ? "vtxz_data_vs_overlay_logy.png" : "vtxz_data_vs_overlay_liny.png")).c_str());
  }
}
