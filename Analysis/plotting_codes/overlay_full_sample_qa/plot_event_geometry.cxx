// EVENT-level FCal Sum E_T and N_trk^{HI Tight}: Pb+Pb 2024 data vs the HIJING-overlay FULL MC (current production
// weight). Draw stage of fill_event_geometry.cxx (selection documented there). DIAGNOSIS plots (exempt from /review-plot).
// Tracking doc: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (2026-11-16).
//
// 2 PNGs (linear y, log y); left FCal Sum E_T, right N_trk^{HI Tight}; ratio pad data / MC.
// Normalization: both samples divided by their (weighted) number of events with FCal Sum E_T above the 50 % centrality
// edge, i.e. in 0-50 % (kept since 2026-11-16; with b > 12 fm in the MC since 2026-12-16 the MC now also covers 50-100 %).
// The edge is taken at the FCal bin edge nearest FCal_ET_Bins_PbPb2024[49] (0.520 vs 0.5217 TeV), identically for both.
// Dashed lines: the crossx centrality-class edges (ParamsSet::ctrbins) of the FCal calibration used by data 2024 and MC.
// Usage: root -l -b -q 'plot_event_geometry.cxx+("<hist_dir>")'  -> event_geometry/<hist_dir>/fcal_ntrk_data_vs_overlay_{liny,logy}.png
//        (hist_dir = sub-directory of event_geometry/hists/; "" = the 2026-11-16 files directly in hists/)
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/MuonPairPbPb.h"

// the canonical table is a protected static of PairPbPbExtras; read it through a derived accessor (no retyped values)
struct FCalEdges2024 : PairPbPbExtras<MuonPairPbPb> { static const std::vector<float>& Get() { return FCal_ET_Bins_PbPb2024; } };

void plot_event_geometry(std::string hist_dir = "frozen20261125")
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string base = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/";
    const std::string hd = base + "hists/" + (hist_dir.empty() ? "" : hist_dir + "/");
    const std::string od = base + (hist_dir.empty() ? "" : hist_dir + "/");
    gSystem->mkdir(od.c_str(), true);
    TFile fd((hd + "data_pbpb24.root").c_str()), fm((hd + "mc_overlay_full.root").c_str());
    const std::vector<float>& edges = FCalEdges2024::Get();   // [i] = lower FCal edge of i %
    const std::vector<int>& ctr = ParamsSet::ctrbins;
    const float e50 = edges.at(49);

    struct Var { const char* h; const char* xt; int rebin; double xmin, xmax; };
    const std::vector<Var> vars = {{"h_fcal", "FCal #Sigma E_{T} [TeV]", 2, -0.1, 5.6}, {"h_ntrk", "N_{trk}^{HI Tight}", 2, 0., 3800.}};
    TH1D* hfd = (TH1D*)fd.Get("h_fcal");
    TH1D* hfm = (TH1D*)fm.Get("h_fcal");
    if (!hfd || !hfm) throw std::runtime_error("missing h_fcal");
    const int b50 = hfd->FindBin(e50);
    const int bthr = (e50 - hfd->GetBinLowEdge(b50) < hfd->GetXaxis()->GetBinUpEdge(b50) - e50) ? b50 : b50 + 1;
    const double Nd = hfd->Integral(bthr, hfd->GetNbinsX() + 1), Nm = hfm->Integral(bthr, hfm->GetNbinsX() + 1);
    printf("normalization: FCal > %.3f TeV (50%% edge %.4f): data %.0f events, MC sum w %.6g\n", hfd->GetBinLowEdge(bthr), e50, Nd, Nm);

    for (int logy = 0; logy < 2; ++logy) {
        TCanvas c(Form("c%d", logy), "", 1800, 820);
        for (size_t iv = 0; iv < vars.size(); ++iv) {
            const Var& v = vars[iv];
            auto* d = (TH1D*)fd.Get(v.h)->Clone(Form("d%zu_%d", iv, logy));
            auto* m = (TH1D*)fm.Get(v.h)->Clone(Form("m%zu_%d", iv, logy));
            d->Rebin(v.rebin); m->Rebin(v.rebin);
            d->Scale(1. / Nd, "width"); m->Scale(1. / Nm, "width");
            d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetLineColor(kBlack); d->SetMarkerColor(kBlack);
            m->SetLineColor(kRed + 1); m->SetLineWidth(2);
            c.cd();
            const double x0 = iv * 0.5, x1 = x0 + 0.5;
            auto* top = new TPad(Form("t%zu", iv), "", x0, 0.30, x1, 1.0);
            auto* bot = new TPad(Form("b%zu", iv), "", x0, 0.0, x1, 0.30);
            top->SetMargin(0.17, 0.04, 0.02, 0.06); bot->SetMargin(0.17, 0.04, 0.34, 0.03);
            for (TPad* p : {top, bot}) { p->SetTicks(1, 1); p->Draw(); }
            top->cd(); top->SetLogy(logy);
            double ymax = std::max(d->GetBinContent(d->GetMaximumBin()), m->GetBinContent(m->GetMaximumBin()));
            double ymin = 1e30;
            for (TH1D* h : {d, m}) for (int i = 1; i <= h->GetNbinsX(); ++i) if (h->GetBinContent(i) > 0) ymin = std::min(ymin, h->GetBinContent(i));
            TH1F* fr = top->DrawFrame(v.xmin, logy ? ymin * 0.5 : 0., v.xmax, logy ? ymax * 3e3 : ymax * 1.35);
            fr->GetYaxis()->SetTitle(Form("(1/N_{0-50%%}) dN/d%s", iv == 0 ? "#Sigma E_{T} [TeV^{-1}]" : "N_{trk}"));
            for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(20); a->SetTitleSize(23); }
            fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitleOffset(2.3);
            if (iv == 0) {   // centrality-class edges
                TLatex t; t.SetTextFont(43); t.SetTextSize(15); t.SetTextAlign(21);
                const double ytop = logy ? ymax * 3. : ymax * 1.15;
                for (size_t k = 1; k < ctr.size(); ++k) {
                    const double x = edges.at(ctr[k] - 1);
                    auto* l = new TLine(x, logy ? ymin * 0.5 : 0., x, ytop); l->SetLineStyle(2); l->SetLineColor(kGray + 1); l->Draw();
                    const double xn = edges.at(ctr[k - 1] == 0 ? 0 : ctr[k - 1] - 1);
                    const double xc = ctr[k - 1] == 0 ? std::min(x + 0.35, v.xmax - 0.2) : 0.5 * (x + xn);
                    t.DrawLatex(xc, ytop, Form("%d-%d%%", ctr[k - 1], ctr[k]));
                }
            }
            m->Draw("hist same"); d->Draw("PE same");
            TLatex h; h.SetNDC(); h.SetTextFont(43); h.SetTextSize(19);
            h.DrawLatex(0.17, 0.89, "HLT_mu4, #geq 2 reconstructed muons");
            if (iv == 1) {
                auto* lg = new TLegend(0.47, 0.62, 0.95, 0.86);
                lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(19);
                lg->AddEntry(d, "Pb+Pb 2024 data, event selection", "PE");
                lg->AddEntry(m, "Pythia8 + HIJING overlay MC", "L");
                lg->AddEntry((TObject*)nullptr, "(b 0-5, 5-9, 9-12, > 12 fm, weight 1/4 each)", "");
                lg->Draw();
            }
            bot->cd();
            auto* r = (TH1D*)d->Clone(Form("r%zu_%d", iv, logy));
            r->Divide(m);
            TH1F* f2 = bot->DrawFrame(v.xmin, 0., v.xmax, 2.5);
            f2->GetYaxis()->SetTitle("data / MC"); f2->GetXaxis()->SetTitle(v.xt);
            for (TAxis* a : {f2->GetXaxis(), f2->GetYaxis()}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(20); a->SetTitleSize(23); }
            f2->GetYaxis()->SetNdivisions(505); f2->GetYaxis()->SetTitleOffset(2.3); f2->GetXaxis()->SetTitleOffset(1.2);
            auto* one = new TLine(v.xmin, 1., v.xmax, 1.); one->SetLineStyle(2); one->Draw();
            r->Draw("PE same");
        }
        const std::string out = od + (logy ? "fcal_ntrk_data_vs_overlay_logy.png" : "fcal_ntrk_data_vs_overlay_liny.png");
        c.SaveAs(out.c_str());
    }
}
