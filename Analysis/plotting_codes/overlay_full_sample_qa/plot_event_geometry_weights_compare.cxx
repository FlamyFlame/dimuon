// Before/after comparison of two N_trk^{HI Tight} weight derivations (derive_event_geometry_weights.cxx outputs), e.g. the D8
// per-b KDE sum (tag frozen20261125) vs the D14 KDE of the summed MC (tag frozen20261125_sumkde). Tracking doc:
// docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (2026-12-02 entry).
//   ntrk_weight_compare.png        : top = w(N_trk) of both, bootstrap band of the new one; bottom = new / old, band = new bootstrap rms / w
//   ntrk_fcal_closure_compare.png  : N_trk (occupancy 0-50 %) and FCal Sum E_T, data vs MC w(z_vtx) x w(N_trk) of both; data / MC
// Normalizations identical to plot_event_geometry_weights.cxx (N_trk: per occupancy 0-50 % events; FCal: per FCal 0-50 % events).
// D18 (2026-12-07): old = domain c050, new = domain full (TNamed ntrk_weight_domain) -> CROSS-DOMAIN mode: the c050 weight is shown as
// APPLIED (w = 1 below its occupancy 0-50 % threshold), the ratio over the full-domain validity range; closure on the full domain for
// both (MC all events from the 20-track mc_ntrk_vs_fcal_wz_wntrk projection, data FCal 0-80 % = data_ntrk_full rebinned to 20 tracks
// x 2; FCal panel normalized to FCal >= FCal_ET_Bins_PbPb2024[79]).
// Usage: root -l -b -q 'plot_event_geometry_weights_compare.cxx+("frozen20261125", "frozen20261125_sumkde")'
//        root -l -b -q 'plot_event_geometry_weights_compare.cxx+("frozen20261125_sumkde", "frozen20261125_sumkde_full", "centrality 0-50 % (w = 1 outside)", "full range", "full range / 0-50 %")'
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TNamed.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

namespace evwc {
const std::string kWDir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/";
const std::string kPlotBase = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/";
void Fmt(TH1* h) { for (TAxis* a : {h->GetXaxis(), h->GetYaxis()}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(20); a->SetTitleSize(23); } }
template <class T> T* Get(TFile& f, const std::string& n) { auto* o = dynamic_cast<T*>(f.Get(n.c_str())); if (!o) throw std::runtime_error("missing " + n + " in " + f.GetName()); return o; }
TLegend* Leg(double x0, double y0, double x1, double y1) { auto* l = new TLegend(x0, y0, x1, y1); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(43); l->SetTextSize(18); return l; }
}  // namespace evwc

// lab_old / lab_new: legend text of the two derivations
void plot_event_geometry_weights_compare(std::string tag_old = "frozen20261125", std::string tag_new = "frozen20261125_sumkde",
                                         std::string lab_old = "b components smoothed, then summed",
                                         std::string lab_new = "b components summed, then smoothed",
                                         std::string rat_title = "summed first / smoothed first")
{
    using namespace evwc;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string outdir = kPlotBase + "weights_compare_" + tag_old + "_vs_" + tag_new + "/";
    gSystem->mkdir(outdir.c_str(), true);
    TFile fo((kWDir + "event_geometry_weights_" + tag_old + ".root").c_str(), "READ");
    TFile fn((kWDir + "event_geometry_weights_" + tag_new + ".root").c_str(), "READ");
    if (fo.IsZombie() || fn.IsZombie()) throw std::runtime_error("weights file missing");
    auto Dom = [](TFile& f) { auto* t = dynamic_cast<TNamed*>(f.Get("ntrk_weight_domain")); return std::string(t ? t->GetTitle() : "c050"); };
    const std::string Do = Dom(fo), Dn = Dom(fn);
    const bool cross = Do != Dn;
    if (cross && !(Do == "c050" && Dn == "full")) throw std::runtime_error("cross-domain comparison only for old = c050, new = full");
    if (Get<TParameter<int>>(fo, "occ_ntrk_c050_threshold")->GetVal() != Get<TParameter<int>>(fn, "occ_ntrk_c050_threshold")->GetVal())
        throw std::runtime_error("differs: occ_ntrk_c050_threshold (different data occupancy map)");
    // same domain: same validity range required (only the smoothing may differ)
    if (!cross) for (const char* p : {"w_ntrk_valid_min", "w_ntrk_valid_max"})
        if (Get<TParameter<int>>(fo, p)->GetVal() != Get<TParameter<int>>(fn, p)->GetVal()) throw std::runtime_error(std::string("differs: ") + p);
    const int vmin = Get<TParameter<int>>(fn, "w_ntrk_valid_min")->GetVal(), vmax = Get<TParameter<int>>(fn, "w_ntrk_valid_max")->GetVal();
    const int vmin_o = Get<TParameter<int>>(fo, "w_ntrk_valid_min")->GetVal(), vmax_o = Get<TParameter<int>>(fo, "w_ntrk_valid_max")->GetVal();
    const double e50 = Get<TParameter<double>>(fn, Dn == "full" ? "fcal_c080_edge_TeV" : "fcal_c050_edge_TeV")->GetVal();   // FCal-panel normalization
    const char* dlab = Dn == "full" ? "MC all events, data centrality 0-80 %" : "occupancy centrality 0-50 %";
    const char* ntitle = Dn == "full" ? "(1/N) dN/dN_{trk}^{HITight}" : "(1/N_{occ. 0-50%}) dN/dN_{trk}^{HITight}";
    const char* ftitle = Dn == "full" ? "(1/N_{FCal 0-80%}) dN/d#Sigma E_{T} [TeV^{-1}]" : "(1/N_{FCal 0-50%}) dN/d#Sigma E_{T} [TeV^{-1}]";
    TLatex tx; tx.SetNDC(); tx.SetTextFont(43); tx.SetTextSize(19);
    const char* sel = "HLT_mu4, #geq 2 reconstructed muons";
    const int co = kRed + 1, cn = kBlack;

    // ================= 1. weight =================
    {
        TCanvas c("c1", "", 1000, 1000);
        auto* top = new TPad("t", "", 0., 0.40, 1., 1.); top->SetMargin(0.20, 0.03, 0.02, 0.05);
        auto* bot = new TPad("b", "", 0., 0., 1., 0.40); bot->SetMargin(0.20, 0.03, 0.24, 0.02);
        for (TPad* p : {top, bot}) { p->SetTicks(1, 1); c.cd(); p->Draw(); }
        auto* go = Get<TGraph>(fo, "w_ntrk_hitight_" + Do); auto* gn = Get<TGraph>(fn, "w_ntrk_hitight_" + Dn);
        auto* gr = Get<TGraph>(fn, "w_ntrk_hitight_" + Dn + "_boot_rms");
        auto* wo = new TGraph(); auto* wn = new TGraph(); auto* band = new TGraphAsymmErrors();
        auto* rat = new TGraph(); auto* rband = new TGraphAsymmErrors();
        for (int i = 0; i < gn->GetN(); ++i) {
            const double x = gn->GetX()[i];
            if (x < vmin || x > vmax) continue;
            if (cross && x > vmax_o) continue;
            const double a = (cross && x < vmin_o) ? 1. : go->Eval(x), b = gn->GetY()[i], e = gr->GetY()[i];   // c050 as applied: w = 1 below
            wo->SetPoint(wo->GetN(), x, a); wn->SetPoint(wn->GetN(), x, b);
            const int k = band->GetN(); band->SetPoint(k, x, b); band->SetPointError(k, 0., 0., e, e);
            if (a > 0. && b > 0.) { rat->SetPoint(rat->GetN(), x, b / a); const int j = rband->GetN(); rband->SetPoint(j, x, 1.); rband->SetPointError(j, 0., 0., e / b, e / b); }
        }
        top->cd();
        double wmax = 0.; for (int i = 0; i < band->GetN(); ++i) wmax = std::max(wmax, band->GetY()[i] + band->GetErrorYhigh(i));
        TH1F* fr = top->DrawFrame(0., 0., 3800., 1.35 * wmax); Fmt(fr); fr->GetXaxis()->SetLabelSize(0);
        fr->GetYaxis()->SetTitle("weight w(N_{trk}^{HITight})"); fr->GetYaxis()->SetTitleOffset(2.6);
        band->SetFillColorAlpha(kGray + 1, 0.5); band->SetLineColor(kGray + 1); band->Draw("3 same");
        wo->SetLineColor(co); wo->SetLineWidth(2); wo->SetLineStyle(2); wo->Draw("L same");
        wn->SetLineColor(cn); wn->SetLineWidth(2); wn->Draw("L same");
        tx.DrawLatex(0.23, 0.89, sel); tx.DrawLatex(0.23, 0.83, dlab);
        auto* l = Leg(0.23, 0.58, 0.70, 0.79);
        l->AddEntry(wo, lab_old.c_str(), "L"); l->AddEntry(wn, lab_new.c_str(), "L"); l->AddEntry(band, "bootstrap over HIJING events", "F"); l->Draw();
        bot->cd();
        double rlo = 0.90, rhi = 1.10;
        if (cross) for (int i = 0; i < rat->GetN(); ++i) { rlo = std::min(rlo, rat->GetY()[i]); rhi = std::max(rhi, rat->GetY()[i]); }
        if (cross) { rlo = std::max(0., rlo - 0.1 * (rhi - rlo)); rhi += 0.1 * (rhi - rlo); }
        TH1F* f2 = bot->DrawFrame(0., rlo, 3800., rhi); Fmt(f2);
        f2->GetXaxis()->SetTitle("N_{trk}^{HITight}"); f2->GetXaxis()->SetTitleOffset(1.0);
        f2->GetYaxis()->SetTitle(rat_title.c_str()); f2->GetYaxis()->SetTitleOffset(2.6); f2->GetYaxis()->SetNdivisions(505);
        rband->SetFillColorAlpha(kGray + 1, 0.5); rband->SetLineColor(kGray + 1); rband->Draw("3 same");
        rat->SetLineColor(cn); rat->SetLineWidth(2); rat->Draw("L same");
        auto* one = new TLine(0., 1., 3800., 1.); one->SetLineStyle(3); one->Draw();
        c.SaveAs((outdir + "ntrk_weight_compare.png").c_str());
    }

    // ================= 2. closure =================
    {
        TCanvas c("c2", "", 1800, 820);
        for (int iv = 0; iv < 2; ++iv) {
            auto* d = (TH1D*)Get<TH1D>(fn, iv == 0 ? "validation/data_ntrk_" + Dn : std::string("validation/data_fcal"))->Clone(Form("d%d", iv));
            const int b50 = iv == 1 ? d->FindBin(e50 + 1e-9) : 1;
            if (iv == 1 && std::fabs(d->GetBinLowEdge(b50) - e50) > 0.5 * d->GetBinWidth(b50)) throw std::runtime_error("FCal bin edge not at the normalization edge");
            const double Nd = d->Integral(b50, d->GetNbinsX() + 1);
            d->Rebin(iv == 0 ? 40 : 2); d->Scale(1. / Nd, "width");
            std::vector<TH1D*> m;
            for (TFile* f : {&fo, &fn}) {
                TH1D* h;
                if (iv == 0 && cross) {   // full-range MC N_trk with each weight as applied: 20-track 2D projection, x 2 -> 40 tracks
                    h = Get<TH2D>(*f, "validation/mc_ntrk_vs_fcal_wz_wntrk")->ProjectionY(Form("m%d%zu", iv, m.size()), 0, -1, "e");
                    if (std::fabs(h->GetBinWidth(1) * 2. - 40.) > 1e-9 || h->GetXaxis()->GetXmin() != 0.) throw std::runtime_error("unexpected 2D N_trk axis");
                } else h = (TH1D*)Get<TH1D>(*f, iv == 0 ? "validation/mc_ntrk_" + Dn + "_wz_wntrk" : std::string("validation/mc_fcal_wz_wntrk"))->Clone(Form("m%d%zu", iv, m.size()));
                const double Nm = h->Integral(b50, h->GetNbinsX() + 1);
                h->Rebin(iv == 0 ? (cross ? 2 : 40) : 2); h->Scale(1. / Nm, "width"); h->SetLineWidth(2);
                const int col = m.empty() ? co : kGreen + 2; h->SetLineColor(col); h->SetMarkerColor(col); if (m.empty()) h->SetLineStyle(2);
                m.push_back(h);
            }
            c.cd();
            auto* top = new TPad(Form("t%d", iv), "", 0.5 * iv, 0.30, 0.5 * iv + 0.5, 1.); top->SetMargin(0.20, 0.04, 0.02, 0.06);
            auto* bot = new TPad(Form("b%d", iv), "", 0.5 * iv, 0., 0.5 * iv + 0.5, 0.30); bot->SetMargin(0.20, 0.04, 0.34, 0.03);
            for (TPad* p : {top, bot}) { p->SetTicks(1, 1); c.cd(); p->Draw(); }
            top->cd();
            const double xmax = iv == 0 ? 3800. : 5.6, xmin = iv == 0 ? 0. : -0.1;
            double ymax = d->GetBinContent(d->GetMaximumBin()); for (auto* h : m) ymax = std::max(ymax, h->GetBinContent(h->GetMaximumBin()));
            TH1F* fr = top->DrawFrame(xmin, 0., xmax, 1.4 * ymax); Fmt(fr); fr->GetXaxis()->SetLabelSize(0);
            fr->GetYaxis()->SetTitle(iv == 0 ? ntitle : ftitle); fr->GetYaxis()->SetTitleOffset(2.6);
            for (auto* h : m) h->Draw("hist same");
            d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetLineColor(kBlack); d->Draw("PE same");
            tx.DrawLatex(0.23, 0.89, sel); tx.DrawLatex(0.23, 0.83, iv == 0 ? dlab : "all centralities");
            if (iv == 1) {
                auto* l = Leg(0.40, 0.59, 0.95, 0.87); l->AddEntry(d, "Pb+Pb 2024 data, event selection", "PE");
                l->AddEntry((TObject*)nullptr, "MC, w(z_{vtx}) #times w(N_{trk}^{HITight}):", "");
                l->AddEntry(m[0], lab_old.c_str(), "L");
                l->AddEntry(m[1], lab_new.c_str(), "L");
                l->Draw();
                auto* le = new TLine(e50, 0., e50, 1.2 * ymax); le->SetLineStyle(2); le->SetLineColor(kGray + 1); le->Draw();
            }
            bot->cd();
            TH1F* f2 = bot->DrawFrame(xmin, 0., xmax, 2.5); Fmt(f2);
            f2->GetXaxis()->SetTitle(iv == 0 ? "N_{trk}^{HITight}" : "FCal #Sigma E_{T} [TeV]"); f2->GetXaxis()->SetTitleOffset(1.0);
            f2->GetYaxis()->SetTitle("data / MC"); f2->GetYaxis()->SetTitleOffset(2.6); f2->GetYaxis()->SetNdivisions(505);
            for (size_t s = 0; s < m.size(); ++s) {
                auto* r = (TH1D*)d->Clone(Form("r%d%zu", iv, s)); r->Divide(m[s]);
                r->SetMarkerColor(m[s]->GetLineColor()); r->SetLineColor(m[s]->GetLineColor()); r->SetMarkerStyle(s == 0 ? 24 : 20); r->SetMarkerSize(0.6); r->Draw("PE same");
            }
            auto* one = new TLine(xmin, 1., xmax, 1.); one->SetLineStyle(2); one->Draw();
        }
        c.SaveAs((outdir + "ntrk_fcal_closure_compare.png").c_str());
    }
}
