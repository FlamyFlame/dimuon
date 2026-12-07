// Plots of the event-geometry MC weights of derive_event_geometry_weights.cxx (vertex z hat fractions, N_trk^{HI Tight}
// weight in occupancy-matched centrality 0-50 %) and their closure on Pb+Pb 2024 data. Tracking doc:
// docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md D7-D13.
//   ntrk_weight.png        : top = densities in 0-50 % (data smoothed, MC summed over b smoothed, MC unsmoothed);
//                            bottom = w(N_trk) with the bootstrap band and the bandwidth x0.5 / x2 variations
//   ntrk_fcal_closure{,_logy}.png : N_trk (weight domain) and FCal Sum E_T (linear / log y), data vs MC with the NTP weight / + w(z_{vtx}) / + w_z w_Ntrk
//   vtxz_fractions.png     : MC event fraction per vertex-z point (NTP w_z, w(z_{vtx})) vs the target hat fractions F
//   ntrk_closure_per_class.png : N_trk shape per crossx centrality class inside 0-50 % (ParamsSet::ctrbins): data in FCal classes
//                            (canonical FCal_ET_Bins_PbPb2024, by the 0.02 TeV FCal bin centre of the stored 2D histogram), MC in FCal
//                            classes (w(z_{vtx})) and MC in OCCUPANCY-matched classes (w(z_{vtx}) x w(N_trk); occ_ntrk_edges, D13)
//   ntrk_vs_fcal_profile.png : <N_trk> vs FCal, error bar = standard deviation (TProfile "s"), data vs MC (w(z_{vtx})); ratio of means
//   ntrk_vs_fcal_2d.png    : 2D N_trk vs FCal (0.1 TeV bins, each unit-normalised, same z range), data | MC (w(z_{vtx})), same profile overlaid
//   vtxz_weight_illustration.png : how the 5 discrete MC vertex points represent the continuous data z distribution (D7):
//                            top = data dN/dz split into the 5 linear-interpolation ("hat") components p(z) phi_i(z) (their areas = F_i);
//                            middle = the hat functions phi_i(z); bottom = event fraction per point: target F_i, MC initial w(z_{vtx}), MC w(z_{vtx})
// Normalization: N_trk panels -- each sample divided by its weighted number of events in OCCUPANCY 0-50 % (N_trk >= threshold, D13);
// FCal panel -- by the weighted number of events with FCal >= FCal_ET_Bins_PbPb2024[49] (dashed line).
// D18 (2026-12-07): a weights file of domain "full" (TNamed ntrk_weight_domain; MC all events vs data FCal 0-80 %) is drawn the same
// way with the full-domain objects: N_trk panels normalized to all events of each sample (data = FCal 0-80 %), FCal panel to FCal >=
// FCal_ET_Bins_PbPb2024[79], no w = 1 region, per-class closure over all crossx classes to 80 %.
// Usage: root -l -b -q 'plot_event_geometry_weights.cxx+("frozen20261125")'
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TVectorD.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TGraphErrors.h"

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/MuonPairPbPb.h"

namespace evwp {
struct FCalEdges2024 : PairPbPbExtras<MuonPairPbPb> { static const std::vector<float>& Get() { return FCal_ET_Bins_PbPb2024; } };
const std::string kWDir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/";
const std::string kPlotBase = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/weights_";
void Fmt(TH1* h) { for (TAxis* a : {h->GetXaxis(), h->GetYaxis()}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(20); a->SetTitleSize(23); } }
template <class T> T* Get(TFile& f, const std::string& n) { auto* o = dynamic_cast<T*>(f.Get(n.c_str())); if (!o) throw std::runtime_error("missing " + n); return o; }
TLegend* Leg(double x0, double y0, double x1, double y1) { auto* l = new TLegend(x0, y0, x1, y1); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(43); l->SetTextSize(18); return l; }
}  // namespace evwp

// wfile / outdir_override: tests only (outdir_override must be a session scratch dir under /tmp/claude-)
void plot_event_geometry_weights(std::string tag = "frozen20261125", std::string wfile = "", std::string outdir_override = "")
{
    using namespace evwp;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    if (wfile.empty()) wfile = kWDir + "event_geometry_weights_" + tag + ".root";
    const std::string outdir = outdir_override.empty() ? kPlotBase + tag + "/" : outdir_override + "/";
    if (outdir.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0 && outdir.rfind("/tmp/claude-", 0) != 0)
        throw std::runtime_error("plots must go to the data area");
    gSystem->mkdir(outdir.c_str(), true);
    TFile f(wfile.c_str(), "READ");
    const TNamed* dn = dynamic_cast<TNamed*>(f.Get("ntrk_weight_domain"));
    const std::string D = dn ? dn->GetTitle() : "c050";   // files before D18 have no domain stamp = c050
    if (D != "c050" && D != "full") throw std::runtime_error("unknown ntrk_weight_domain " + D);
    const bool full = D == "full";
    const double e50 = Get<TParameter<double>>(f, full ? "fcal_c080_edge_TeV" : "fcal_c050_edge_TeV")->GetVal();   // FCal-panel normalization edge
    const char* dlab = full ? "MC all events, data centrality 0-80 %" : "occupancy centrality 0-50 %";
    const char* ntitle = full ? "(1/N) dN/dN_{trk}^{HITight}" : "(1/N_{occ. 0-50%}) dN/dN_{trk}^{HITight}";
    TLatex tx; tx.SetNDC(); tx.SetTextFont(43); tx.SetTextSize(19);
    const char* sel = "HLT_mu4, #geq 2 reconstructed muons";

    // ================= 1. N_trk weight =================
    {
        TCanvas c("c1", "", 1000, 1000);
        auto* top = new TPad("t", "", 0., 0.42, 1., 1.); top->SetMargin(0.20, 0.03, 0.02, 0.05);
        auto* bot = new TPad("b", "", 0., 0., 1., 0.42); bot->SetMargin(0.20, 0.03, 0.22, 0.02);
        for (TPad* p : {top, bot}) { p->SetTicks(1, 1); c.cd(); p->Draw(); }
        top->cd();
        auto* gd = Get<TGraph>(f, "kde_data_" + D); auto* gm = Get<TGraph>(f, "kde_mc_" + D);
        // unsmoothed MC (NTP weight x w(z_{vtx})), 20-track bins, same normalization as the KDE (unit integral per track)
        auto* hm = (TH1D*)Get<TH1D>(f, "validation/mc_ntrk_" + D + "_wz")->Clone("hm"); hm->Rebin(20); hm->Scale(1. / hm->Integral(), "width");
        double ymax = 0.; for (int i = 0; i < gd->GetN(); ++i) ymax = std::max({ymax, gd->GetY()[i], gm->GetY()[i]});
        ymax = std::max(ymax, hm->GetBinContent(hm->GetMaximumBin()));
        TH1F* fr = top->DrawFrame(0., 0., 3800., 1.3 * ymax); Fmt(fr); fr->GetXaxis()->SetLabelSize(0);
        fr->GetYaxis()->SetTitle(ntitle); fr->GetYaxis()->SetTitleOffset(2.6);
        hm->SetMarkerStyle(24); hm->SetMarkerSize(0.6); hm->SetMarkerColor(kRed + 1); hm->SetLineColor(kRed + 1); hm->Draw("PE same");
        gm->SetLineColor(kRed + 1); gm->SetLineWidth(3); gm->Draw("L same");
        gd->SetLineColor(kBlack); gd->SetLineWidth(3); gd->Draw("L same");
        tx.DrawLatex(0.23, 0.89, sel); tx.DrawLatex(0.23, 0.83, dlab);
        auto* l = Leg(0.52, 0.72, 0.96, 0.92);
        l->AddEntry(gd, "Pb+Pb 2024 data, smoothed", "L");
        l->AddEntry(gm, "Pythia8 + HIJING overlay MC, smoothed", "L");
        l->AddEntry(hm, "MC, not smoothed", "PE");
        l->Draw();
        bot->cd();
        auto* gw = Get<TGraph>(f, "w_ntrk_hitight_" + D); auto* gr = Get<TGraph>(f, "w_ntrk_hitight_" + D + "_boot_rms");
        auto* gl = Get<TGraph>(f, "w_ntrk_hitight_" + D + "_bw0p5"); auto* gh = Get<TGraph>(f, "w_ntrk_hitight_" + D + "_bw2");
        // draw only where the weight is APPLIED: [w_ntrk_valid_min, w_ntrk_valid_max] (lower end = occupancy 0-50 % threshold;
        // below it w = 1 by D9, dashed line at w = 1); the dotted vertical line marks the domain edge
        const int vmin = Get<TParameter<int>>(f, "w_ntrk_valid_min")->GetVal(), vmax = Get<TParameter<int>>(f, "w_ntrk_valid_max")->GetVal();
        auto In = [&](double x) { return x >= vmin && x <= vmax; };
        auto Cut = [&](TGraph* g) { auto* o = new TGraph(); for (int i = 0; i < g->GetN(); ++i) if (In(g->GetX()[i])) o->SetPoint(o->GetN(), g->GetX()[i], g->GetY()[i]); return o; };
        auto* band = new TGraphAsymmErrors();
        for (int i = 0; i < gw->GetN(); ++i) if (In(gw->GetX()[i])) { const int k = band->GetN(); band->SetPoint(k, gw->GetX()[i], gw->GetY()[i]); band->SetPointError(k, 0., 0., gr->GetY()[i], gr->GetY()[i]); }
        double wmax = 0.; for (int i = 0; i < band->GetN(); ++i) wmax = std::max(wmax, band->GetY()[i] + band->GetErrorYhigh(i));
        TH1F* f2 = bot->DrawFrame(0., 0., 3800., 1.25 * wmax); Fmt(f2);
        f2->GetXaxis()->SetTitle("N_{trk}^{HITight}"); f2->GetXaxis()->SetTitleOffset(1.0);
        f2->GetYaxis()->SetTitle("weight w(N_{trk}^{HITight})"); f2->GetYaxis()->SetTitleOffset(2.6); f2->GetYaxis()->SetNdivisions(505);
        band->SetFillColorAlpha(kGray + 1, 0.5); band->SetLineColor(kGray + 1); band->Draw("3 same");
        auto* cl = Cut(gl); auto* ch = Cut(gh); auto* cw = Cut(gw);
        cl->SetLineColor(kAzure + 2); cl->SetLineStyle(2); cl->SetLineWidth(2); ch->SetLineColor(kOrange + 7); ch->SetLineStyle(2); ch->SetLineWidth(2);
        cw->SetLineColor(kBlack); cw->SetLineWidth(2);
        cl->Draw("L same"); ch->Draw("L same"); cw->Draw("L same");
        auto* one = new TLine(0., 1., 3800., 1.); one->SetLineStyle(3); one->Draw();
        if (!full) {   // c050: w = 1 below the domain edge (D9)
            const int nthr = Get<TParameter<int>>(f, "occ_ntrk_c050_threshold")->GetVal();
            auto* w1 = new TLine(0., 1., nthr, 1.); w1->SetLineColor(kBlack); w1->SetLineWidth(2); w1->SetLineStyle(2); w1->Draw();
            auto* edge = new TLine(nthr, 0., nthr, 1.25 * wmax); edge->SetLineColor(kGray + 2); edge->SetLineStyle(3); edge->Draw();
        }
        auto* l2 = Leg(0.21, 0.70, 0.80, 0.96); l2->SetNColumns(2);
        l2->AddEntry(cw, "data / MC (smoothed)", "L"); l2->AddEntry(band, "bootstrap over HIJING events", "F");
        l2->AddEntry(cl, "bandwidth #times 0.5", "L"); l2->AddEntry(ch, "bandwidth #times 2", "L"); l2->Draw();
        c.SaveAs((outdir + "ntrk_weight.png").c_str());
    }

    // ================= 2. closure: N_trk (weight domain) and FCal; linear y and log y (log: peripheral / low-N_trk tails) =================
    for (const bool logy : {false, true}) {
        TCanvas c(logy ? "c2l" : "c2", "", 1800, 820);
        const char* st[3] = {"ntp", "wz", "wz_wntrk"};
        const char* sl[3] = {"MC, initial w(z_{vtx})", "MC, w(z_{vtx})", "MC, w(z_{vtx}) #times w(N_{trk}^{HITight})"};
        const int sc[3] = {kRed + 1, kAzure + 1, kGreen + 2};
        for (int iv = 0; iv < 2; ++iv) {
            auto* d = (TH1D*)Get<TH1D>(f, iv == 0 ? "validation/data_ntrk_" + D : std::string("validation/data_fcal"))->Clone(Form("d%d%d", iv, (int)logy));
            const int b50 = iv == 1 ? d->FindBin(e50 + 1e-9) : 1;
            if (iv == 1 && std::fabs(d->GetBinLowEdge(b50) - e50) > 0.5 * d->GetBinWidth(b50)) throw std::runtime_error("FCal bin edge not at the normalization edge");
            const double Nd = d->Integral(b50, d->GetNbinsX() + 1);
            d->Rebin(iv == 0 ? 40 : 2); d->Scale(1. / Nd, "width");
            std::vector<TH1D*> m;
            for (int s = 0; s < 3; ++s) {
                auto* h = (TH1D*)Get<TH1D>(f, iv == 0 ? "validation/mc_ntrk_" + D + "_" + st[s] : std::string("validation/mc_fcal_") + st[s])->Clone(Form("m%d%d%d", iv, s, (int)logy));
                const double Nm = h->Integral(b50, h->GetNbinsX() + 1);
                h->Rebin(iv == 0 ? 40 : 2); h->Scale(1. / Nm, "width"); h->SetLineColor(sc[s]); h->SetMarkerColor(sc[s]); h->SetLineWidth(2);
                m.push_back(h);
            }
            c.cd();
            auto* top = new TPad(Form("t%d%d", iv, (int)logy), "", 0.5 * iv, 0.30, 0.5 * iv + 0.5, 1.); top->SetMargin(0.20, 0.04, 0.02, 0.06);
            auto* bot = new TPad(Form("b%d%d", iv, (int)logy), "", 0.5 * iv, 0., 0.5 * iv + 0.5, 0.30); bot->SetMargin(0.20, 0.04, 0.34, 0.03);
            for (TPad* p : {top, bot}) { p->SetTicks(1, 1); c.cd(); p->Draw(); }
            top->cd();
            const double xmax = iv == 0 ? 3800. : 5.6, xmin = iv == 0 ? 0. : -0.1;
            double ymax = d->GetBinContent(d->GetMaximumBin()); for (auto* h : m) ymax = std::max(ymax, h->GetBinContent(h->GetMaximumBin()));
            // log y: the FCal panel (iv 1) carries the legend -> 2000x headroom keeps it above the curves; N_trk panel 30x
            TH1F* fr = top->DrawFrame(xmin, logy ? 1e-4 * ymax : 0., xmax, logy ? (iv == 1 ? 2000. : 30.) * ymax : 1.4 * ymax);
            Fmt(fr); fr->GetXaxis()->SetLabelSize(0); top->SetLogy(logy);
            fr->GetYaxis()->SetTitle(iv == 0 ? ntitle : full ? "(1/N_{FCal 0-80%}) dN/d#Sigma E_{T} [TeV^{-1}]" : "(1/N_{FCal 0-50%}) dN/d#Sigma E_{T} [TeV^{-1}]"); fr->GetYaxis()->SetTitleOffset(2.6);
            for (auto* h : m) h->Draw("hist same");
            d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetLineColor(kBlack); d->Draw("PE same");
            tx.DrawLatex(0.23, 0.89, sel); tx.DrawLatex(0.23, 0.83, iv == 0 ? dlab : "all centralities");
            if (iv == 1) {
                auto* l = Leg(0.45, 0.62, 0.95, 0.88); l->AddEntry(d, "Pb+Pb 2024 data, event selection", "PE");
                for (int s = 0; s < 3; ++s) l->AddEntry(m[s], sl[s], "L");
                l->Draw();
                auto* le = new TLine(e50, logy ? 1e-4 * ymax : 0., e50, logy ? 10. * ymax : 1.2 * ymax); le->SetLineStyle(2); le->SetLineColor(kGray + 1); le->Draw();
            }
            bot->cd();
            TH1F* f2 = bot->DrawFrame(xmin, 0., xmax, 2.5); Fmt(f2);
            f2->GetXaxis()->SetTitle(iv == 0 ? "N_{trk}^{HITight}" : "FCal #Sigma E_{T} [TeV]"); f2->GetXaxis()->SetTitleOffset(1.0);
            f2->GetYaxis()->SetTitle("data / MC"); f2->GetYaxis()->SetTitleOffset(2.6); f2->GetYaxis()->SetNdivisions(505);
            for (int s = 0; s < 3; ++s) { auto* r = (TH1D*)d->Clone(Form("r%d%d%d", iv, s, (int)logy)); r->Divide(m[s]); r->SetMarkerColor(sc[s]); r->SetLineColor(sc[s]); r->SetMarkerStyle(20); r->SetMarkerSize(0.5); r->Draw("PE same"); }
            auto* one = new TLine(xmin, 1., xmax, 1.); one->SetLineStyle(2); one->Draw();
        }
        c.SaveAs((outdir + (logy ? "ntrk_fcal_closure_logy.png" : "ntrk_fcal_closure.png")).c_str());
    }

    // ================= 3. vertex-z fractions =================
    {
        auto* F = Get<TVectorD>(f, "vtxz_hat_fractions"); auto* Z = Get<TVectorD>(f, "vtxz_points_mm");
        const int nz = F->GetNrows();
        TH1D hf("hf", "", nz, 0., nz), h0("h0", "", nz, 0., nz), h1("h1", "", nz, 0., nz);
        auto* m0 = Get<TH1D>(f, "validation/mc_vtxz_ntp"); auto* m1 = Get<TH1D>(f, "validation/mc_vtxz_wz");
        for (int i = 0; i < nz; ++i) {
            const int lo = m0->FindBin((*Z)[i] - 0.5), hi = m0->FindBin((*Z)[i] + 0.5);   // MC points are exact (< 0.2 mm)
            hf.SetBinContent(i + 1, (*F)[i]);
            double e0, e1;
            h0.SetBinContent(i + 1, m0->IntegralAndError(lo, hi, e0) / m0->Integral()); h0.SetBinError(i + 1, e0 / m0->Integral());
            h1.SetBinContent(i + 1, m1->IntegralAndError(lo, hi, e1) / m1->Integral()); h1.SetBinError(i + 1, e1 / m1->Integral());
            printf("z %.1f: F %.4f MC(NTP w_z) %.4f MC(w(z_{vtx})) %.4f\n", (*Z)[i], (*F)[i], h0.GetBinContent(i + 1), h1.GetBinContent(i + 1));
        }
        TCanvas c("c3", "", 1000, 800); c.SetMargin(0.13, 0.03, 0.12, 0.05); c.SetTicks(1, 1);
        Fmt(&hf); hf.SetMinimum(0.); hf.SetMaximum(0.75);   // headroom: legend above the points
        hf.GetYaxis()->SetTitle("fraction of events"); hf.GetYaxis()->SetTitleOffset(1.5);
        for (int i = 0; i < nz; ++i) hf.GetXaxis()->SetBinLabel(i + 1, Form("%.1f", (*Z)[i]));
        hf.GetXaxis()->SetTitle("vertex-z point [mm]"); hf.GetXaxis()->SetTitleOffset(1.2); hf.GetXaxis()->SetLabelSize(24);
        hf.SetLineColor(kBlack); hf.SetLineWidth(3); hf.Draw("hist");
        h0.SetLineColor(kRed + 1); h0.SetMarkerColor(kRed + 1); h0.SetMarkerStyle(20); h0.Draw("PE same");
        h1.SetLineColor(kAzure + 1); h1.SetMarkerColor(kAzure + 1); h1.SetMarkerStyle(21); h1.Draw("PE same");
        tx.DrawLatex(0.16, 0.89, sel);
        auto* l = Leg(0.16, 0.70, 0.90, 0.86);
        l->AddEntry(&hf, "target: Pb+Pb 2024 data, linear-interpolation weights", "L");
        l->AddEntry(&h0, "Pythia8 + HIJING overlay MC, initial w(z_{vtx})", "PE");
        l->AddEntry(&h1, "Pythia8 + HIJING overlay MC, w(z_{vtx})", "PE"); l->Draw();
        c.SaveAs((outdir + "vtxz_fractions.png").c_str());
    }

    // ================= 4. N_trk closure per centrality class (0-50 %; 0-80 % for the full domain) =================
    {
        auto* d2 = Get<TH2D>(f, "validation/data_ntrk_vs_fcal");
        auto* m1 = Get<TH2D>(f, "validation/mc_ntrk_vs_fcal_wz");
        auto* mo = Get<TH1D>(f, "validation/mc_ntrk_" + D + "_wz_wntrk");   // weight domain, 1-track bins
        auto* occ = Get<TVectorD>(f, "occ_ntrk_edges");
        const std::vector<float>& edges = FCalEdges2024::Get();   // [i] = lower FCal edge of the (i+1)-th percentile
        std::vector<std::pair<int, int>> cls;
        for (size_t k = 0; k + 1 < ParamsSet::ctrbins.size(); ++k) if (ParamsSet::ctrbins[k + 1] <= (full ? 80 : 50)) cls.push_back({ParamsSet::ctrbins[k], ParamsSet::ctrbins[k + 1]});
        const int nc = (int)cls.size(), ncol = (int)std::ceil(std::sqrt((double)nc)), nrow = (nc + ncol - 1) / ncol;
        TCanvas c("c4", "", 600 * ncol, 560 * nrow);
        c.Divide(ncol, nrow);
        for (int ic = 0; ic < nc; ++ic) {
            const double flo = edges.at(cls[ic].second - 1), fhi = cls[ic].first == 0 ? 1e9 : edges.at(cls[ic].first - 1);
            auto Proj = [&](TH2D* h, const char* nm) {
                auto* p = new TH1D(Form("%s_%d", nm, ic), "", h->GetNbinsY(), h->GetYaxis()->GetXmin(), h->GetYaxis()->GetXmax()); p->Sumw2();
                for (int ix = 1; ix <= h->GetNbinsX(); ++ix) {
                    const double xc = h->GetXaxis()->GetBinCenter(ix); if (xc < flo || xc >= fhi) continue;
                    for (int iy = 0; iy <= h->GetNbinsY() + 1; ++iy) {
                        p->SetBinContent(iy, p->GetBinContent(iy) + h->GetBinContent(ix, iy));
                        p->SetBinError(iy, std::hypot(p->GetBinError(iy), h->GetBinError(ix, iy)));
                    }
                }
                p->Rebin(4); p->Scale(1. / p->Integral(0, p->GetNbinsX() + 1), "width"); return p;
            };
            // MC occupancy class: N_trk in [occ[hi-1], occ[lo-1]) on the 1-track axis, rebinned to the 20-track x 4 of the projections
            auto* p2 = new TH1D(Form("p2_%d", ic), "", d2->GetNbinsY(), d2->GetYaxis()->GetXmin(), d2->GetYaxis()->GetXmax()); p2->Sumw2();
            const double nlo = (*occ)[cls[ic].second - 1], nhi = cls[ic].first == 0 ? 1e9 : (*occ)[cls[ic].first - 1];
            for (int i = 1; i <= mo->GetNbinsX(); ++i) { const double n = mo->GetBinLowEdge(i); if (n < nlo || n >= nhi) continue;
                const int k = p2->FindBin(n); p2->SetBinContent(k, p2->GetBinContent(k) + mo->GetBinContent(i)); p2->SetBinError(k, std::hypot(p2->GetBinError(k), mo->GetBinError(i))); }
            p2->Rebin(4); p2->Scale(1. / p2->Integral(0, p2->GetNbinsX() + 1), "width");
            TH1D *pd = Proj(d2, "pd"), *p1 = Proj(m1, "p1");
            c.cd(ic + 1); gPad->SetMargin(0.23, 0.03, 0.12, 0.06); gPad->SetTicks(1, 1);
            double lo = 4000., hi = 0.;
            for (int i = 1; i <= pd->GetNbinsX(); ++i) if (pd->GetBinContent(i) > 1e-3 * pd->GetMaximum()) { lo = std::min(lo, pd->GetBinLowEdge(i)); hi = std::max(hi, pd->GetXaxis()->GetBinUpEdge(i)); }
            // full grid (e.g. 6 classes to 80 %): the legend sits on pad 1 -> extra headroom there
            const double ymax = (ic == 0 && nc == ncol * nrow ? 2.4 : 1.45) * std::max({pd->GetBinContent(pd->GetMaximumBin()), p1->GetBinContent(p1->GetMaximumBin()), p2->GetBinContent(p2->GetMaximumBin())});
            TH1F* fr = gPad->DrawFrame(std::max(0., lo - 200.), 0., hi + 200., ymax); Fmt(fr);
            fr->GetXaxis()->SetTitle("N_{trk}^{HITight}"); fr->GetYaxis()->SetTitle("(1/N) dN/dN_{trk}^{HITight}"); fr->GetYaxis()->SetTitleOffset(2.3); fr->GetYaxis()->CenterTitle();   // centred + wider margin: the superscript was cropped fr->GetXaxis()->SetTitleOffset(1.1);
            p1->SetLineColor(kAzure + 1); p1->SetLineWidth(2); p2->SetLineColor(kGreen + 2); p2->SetLineWidth(2);
            pd->SetMarkerStyle(20); pd->SetMarkerSize(0.6); pd->SetLineColor(kBlack);
            p1->Draw("hist same"); p2->Draw("hist same"); pd->Draw("PE same");
            tx.DrawLatex(0.27, 0.87, Form("centrality %d-%d %%", cls[ic].first, cls[ic].second));
            if (ic == 0) {   // legend in the first free pad of the grid (or on the first pad if the grid is full)
                const bool fr_pad = nc < ncol * nrow;
                c.cd(fr_pad ? nc + 1 : 1);
                auto* l = Leg(fr_pad ? 0.02 : 0.20, fr_pad ? 0.55 : 0.62, 0.98, fr_pad ? 0.85 : 0.84);
                l->SetTextSize(fr_pad ? 19 : 18);
                l->AddEntry(pd, "Pb+Pb 2024 data, FCal centrality", "PE");
                l->AddEntry(p1, "MC, FCal centrality, w(z_{vtx})", "L"); l->AddEntry(p2, "MC, occupancy centrality, w(z_{vtx}) #times w(N_{trk}^{HITight})", "L"); l->Draw();
                if (fr_pad) { TLatex t2; t2.SetNDC(); t2.SetTextFont(43); t2.SetTextSize(22); t2.DrawLatex(0.08, 0.90, sel); }
            }
        }
        c.SaveAs((outdir + "ntrk_closure_per_class.png").c_str());
    }

    // ================= 5. <N_trk> vs FCal (TProfile, error = standard deviation) =================
    for (const std::string stg : {"wz", "ntp"}) {
    const bool nw = stg == "ntp";   // ntp = current initial weight (NTP w_z), wz = w(z_{vtx})
    const std::string sfx = nw ? "_ntp" : "", mclab = nw ? "initial w(z_{vtx})" : "w(z_{vtx})";
        auto* d2 = Get<TH2D>(f, "validation/data_ntrk_vs_fcal"); auto* m1 = Get<TH2D>(f, "validation/mc_ntrk_vs_fcal_" + stg);
        auto* dr = (TH2D*)d2->Clone(("dr5" + stg).c_str()); auto* mr = (TH2D*)m1->Clone(("mr5" + stg).c_str()); dr->RebinX(5); mr->RebinX(5);   // 0.1 TeV FCal bins
        TProfile* pd = dr->ProfileX(("pd5" + stg).c_str(), 1, -1, "s"); TProfile* pm = mr->ProfileX(("pm5" + stg).c_str(), 1, -1, "s");
        TCanvas c(("c5" + stg).c_str(), "", 1000, 1000);
        auto* top = new TPad(("t5" + stg).c_str(), "", 0., 0.32, 1., 1.); top->SetMargin(0.13, 0.03, 0.02, 0.05);
        auto* bot = new TPad(("b5" + stg).c_str(), "", 0., 0., 1., 0.32); bot->SetMargin(0.13, 0.03, 0.30, 0.02);
        for (TPad* q : {top, bot}) { q->SetTicks(1, 1); c.cd(); q->Draw(); }
        top->cd();
        TH1F* fr = top->DrawFrame(0., 0., 5.6, 4000.); Fmt(fr); fr->GetXaxis()->SetLabelSize(0);
        fr->GetYaxis()->SetTitle("#LT N_{trk}^{HITight} #GT  (error bar: std. dev.)"); fr->GetYaxis()->SetTitleOffset(1.7);
        // draw as graphs (mean +- std. dev. of each 0.1 TeV FCal bin); MC shifted by +0.02 TeV for visibility
        auto ToG = [](TProfile* p, double dx) { auto* g = new TGraphErrors(); for (int i = 1; i <= p->GetNbinsX(); ++i) if (p->GetBinEntries(i) > 0.) {
            const int k = g->GetN(); g->SetPoint(k, p->GetBinCenter(i) + dx, p->GetBinContent(i)); g->SetPointError(k, 0., p->GetBinError(i)); } return g; };
        auto* gm = ToG(pm, 0.02); auto* gd = ToG(pd, 0.);
        gm->SetLineColor(kRed + 1); gm->SetMarkerColor(kRed + 1); gm->SetMarkerStyle(21); gm->SetMarkerSize(0.8);
        gd->SetLineColor(kBlack); gd->SetMarkerColor(kBlack); gd->SetMarkerStyle(20); gd->SetMarkerSize(0.8);
        const auto& edges = FCalEdges2024::Get();
        TLatex tl; tl.SetTextFont(43); tl.SetTextSize(15); tl.SetTextAlign(21);
        for (size_t k = 1; k < ParamsSet::ctrbins.size(); ++k) {
            const double x = edges.at(ParamsSet::ctrbins[k] - 1);
            auto* l = new TLine(x, 0., x, 3700.); l->SetLineStyle(2); l->SetLineColor(kGray + 1); l->Draw();
            const double xn = ParamsSet::ctrbins[k - 1] == 0 ? std::min(x + 0.35, 5.3) : 0.5 * (x + edges.at(ParamsSet::ctrbins[k - 1] - 1));
            tl.DrawLatex(xn, 3750., Form("%d-%d%%", ParamsSet::ctrbins[k - 1], ParamsSet::ctrbins[k]));
        }
        gm->Draw("P same"); gd->Draw("P same");
        tx.DrawLatex(0.16, 0.86, sel);
        auto* l = Leg(0.16, 0.66, 0.70, 0.82); l->AddEntry(gd, "Pb+Pb 2024 data, event selection", "PE");
        l->AddEntry(gm, (std::string("Pythia8 + HIJING overlay MC, ") + mclab).c_str(), "PE"); l->Draw();
        bot->cd();
        TH1F* f2 = bot->DrawFrame(0., 0.8, 5.6, 1.4); Fmt(f2); f2->GetYaxis()->SetNdivisions(505);
        f2->GetXaxis()->SetTitle("FCal #Sigma E_{T} [TeV]"); f2->GetXaxis()->SetTitleOffset(1.0);
        f2->GetYaxis()->SetTitle("data / MC (mean)"); f2->GetYaxis()->SetTitleOffset(1.7);
        auto* r = new TH1D(("r5" + stg).c_str(), "", pd->GetNbinsX(), pd->GetXaxis()->GetXmin(), pd->GetXaxis()->GetXmax());
        for (int i = 1; i <= pd->GetNbinsX(); ++i) {
            if (pd->GetBinEntries(i) <= 0. || pm->GetBinEntries(i) <= 0. || pm->GetBinContent(i) <= 0.) continue;
            // error of the ratio from the errors on the means (std. dev. / sqrt(N_eff)), not the spread
            const double ed = pd->GetBinError(i) / std::sqrt(std::max(1., pd->GetBinEffectiveEntries(i)));
            const double em = pm->GetBinError(i) / std::sqrt(std::max(1., pm->GetBinEffectiveEntries(i)));
            const double q = pd->GetBinContent(i) / pm->GetBinContent(i);
            r->SetBinContent(i, q); r->SetBinError(i, q * std::hypot(ed / pd->GetBinContent(i), em / pm->GetBinContent(i)));
        }
        r->SetMarkerStyle(20); r->SetMarkerSize(0.7); r->Draw("PE same");
        auto* one = new TLine(0., 1., 5.6, 1.); one->SetLineStyle(2); one->Draw();
        c.SaveAs((outdir + "ntrk_vs_fcal_profile" + sfx + ".png").c_str());
    }

    // ================= 5b. 2D N_trk vs FCal, data | MC, with the <N_trk> profile (error = std. dev.) =================
    for (const std::string stg : {"wz", "ntp"}) {
    const bool nw = stg == "ntp";   // ntp = current initial weight (NTP w_z), wz = w(z_{vtx})
    const std::string sfx = nw ? "_ntp" : "", mclab = nw ? "initial w(z_{vtx})" : "w(z_{vtx})";
        auto* d2 = Get<TH2D>(f, "validation/data_ntrk_vs_fcal"); auto* m1 = Get<TH2D>(f, "validation/mc_ntrk_vs_fcal_" + stg);
        TCanvas c(("c5b" + stg).c_str(), "", 2000, 1000);
        TH2D* hs[2] = {nullptr, nullptr}; TGraphErrors* gs[2];
        const char* ttl[2] = {"Pb+Pb 2024 data", "x"}; const std::string mctt = std::string("Pythia8 + HIJING overlay MC, ") + mclab; ttl[1] = mctt.c_str();
        for (int s = 0; s < 2; ++s) {
            auto* h = (TH2D*)(s == 0 ? d2 : m1)->Clone(Form("h5b%d%s", s, stg.c_str())); h->RebinX(5);   // 0.1 TeV FCal bins (as the profile above)
            TProfile* p = h->ProfileX(Form("p5b%d%s", s, stg.c_str()), 1, -1, "s");
            h->Scale(1. / h->Integral());   // fraction of (weighted) events per cell; same z scale for both samples
            auto* g = new TGraphErrors();
            for (int i = 1; i <= p->GetNbinsX(); ++i) if (p->GetBinEntries(i) > 0.) {
                const int k = g->GetN(); g->SetPoint(k, p->GetBinCenter(i), p->GetBinContent(i)); g->SetPointError(k, 0., p->GetBinError(i)); }
            g->SetLineColor(kRed + 1); g->SetMarkerColor(kRed + 1); g->SetMarkerStyle(20); g->SetMarkerSize(0.6);
            hs[s] = h; gs[s] = g;
        }
        const double zmax = std::max(hs[0]->GetMaximum(), hs[1]->GetMaximum());
        for (int s = 0; s < 2; ++s) {
            c.cd(); auto* pd = new TPad(Form("pad5b%d%s", s, stg.c_str()), "", 0.5 * s, 0., 0.5 * (s + 1), 1.); pd->Draw(); pd->cd();
            pd->SetLogz(); pd->SetTicks(1, 1); pd->SetMargin(0.13, 0.15, 0.11, 0.04);   // identical layout in both panels
            auto* h = hs[s]; h->GetXaxis()->SetRangeUser(0., 5.6); h->GetYaxis()->SetRangeUser(0., 4000.);
            h->SetMinimum(1e-9); h->SetMaximum(zmax * 1.5);   // same z range in both panels
            Fmt(h); h->GetZaxis()->SetLabelFont(43); h->GetZaxis()->SetLabelSize(20);
            h->GetXaxis()->SetTitle("FCal #Sigma E_{T} [TeV]"); h->GetXaxis()->SetTitleOffset(1.1);
            h->GetYaxis()->SetTitle("N_{trk}^{HITight}"); h->GetYaxis()->SetTitleOffset(1.5);
            h->Draw("COLZ");
            gs[s]->Draw("P same");
            tx.DrawLatex(0.16, 0.90, ttl[s]); tx.DrawLatex(0.16, 0.85, sel);
            { auto* l = Leg(0.16, 0.74, 0.60, 0.82); l->AddEntry(gs[s], "#LT N_{trk}^{HITight} #GT, error bar: std. dev.", "PE"); l->Draw(); }
        }
        c.SaveAs((outdir + "ntrk_vs_fcal_2d" + sfx + ".png").c_str());
    }

    // ================= 6. vertex-z weight illustration (discrete MC points <-> continuous data) =================
    {
        auto* F = Get<TVectorD>(f, "vtxz_hat_fractions"); auto* Z = Get<TVectorD>(f, "vtxz_points_mm");
        const int nz = F->GetNrows();
        auto* d0 = Get<TH1D>(f, "validation/data_vtxz");
        auto* d = (TH1D*)d0->Clone("d6"); d->Rebin(20); d->Scale(1. / d0->Integral(1, d0->GetNbinsX()), "width");   // 2 mm bins, density
        auto Phi = [&](int i, double z) {   // piecewise-linear hat on the 5 points, flat beyond the outer points
            if (z <= (*Z)[0]) return i == 0 ? 1. : 0.;
            if (z >= (*Z)[nz - 1]) return i == nz - 1 ? 1. : 0.;
            int j = 0; while (z > (*Z)[j + 1]) ++j;
            const double t = (z - (*Z)[j]) / ((*Z)[j + 1] - (*Z)[j]);
            return i == j ? 1. - t : (i == j + 1 ? t : 0.);
        };
        const int col[5] = {kAzure + 1, kGreen + 2, kOrange + 7, kMagenta + 1, kRed + 1};
        std::vector<TH1D*> comp;
        for (int i = 0; i < nz; ++i) {
            auto* h = (TH1D*)d->Clone(Form("comp6_%d", i));
            for (int b = 1; b <= h->GetNbinsX(); ++b) { h->SetBinContent(b, d->GetBinContent(b) * Phi(i, h->GetBinCenter(b))); h->SetBinError(b, 0.); }
            h->SetLineColor(col[i % 5]); h->SetFillColorAlpha(col[i % 5], 0.30); h->SetLineWidth(2);
            comp.push_back(h);
        }
        TCanvas c("c6", "", 1000, 1200);
        auto* pa = new TPad("pa6", "", 0., 0.52, 1., 1.0);  pa->SetMargin(0.13, 0.03, 0.02, 0.05);
        auto* pb = new TPad("pb6", "", 0., 0.33, 1., 0.52); pb->SetMargin(0.13, 0.03, 0.02, 0.02);
        auto* pc = new TPad("pc6", "", 0., 0.0, 1., 0.33);  pc->SetMargin(0.13, 0.03, 0.22, 0.02);
        for (TPad* q : {pa, pb, pc}) { q->SetTicks(1, 1); c.cd(); q->Draw(); }
        const double x0 = -200., x1 = 200.;
        // --- top: data and its hat components
        pa->cd();
        const double ymax = 1.75 * d->GetBinContent(d->GetMaximumBin());
        TH1F* fa = pa->DrawFrame(x0, 0., x1, ymax); Fmt(fa); fa->GetXaxis()->SetLabelSize(0);
        fa->GetYaxis()->SetTitle("(1/N) dN/dz_{vtx} [mm^{-1}]"); fa->GetYaxis()->SetTitleOffset(1.7);
        for (auto* h : comp) h->Draw("hist same");
        d->SetMarkerStyle(20); d->SetMarkerSize(0.5); d->SetLineColor(kBlack); d->Draw("P same");
        for (int i = 0; i < nz; ++i) { auto* l = new TLine((*Z)[i], 0., (*Z)[i], ymax * 0.62); l->SetLineStyle(2); l->SetLineColor(col[i % 5]); l->Draw(); }
        tx.DrawLatex(0.16, 0.89, sel);
        auto* lzl = new TLine(); lzl->SetLineStyle(2); lzl->SetLineColor(kGray + 2);   // swatch only; the point lines carry their component colour
        auto* la = Leg(0.16, 0.70, 0.62, 0.86); la->AddEntry(d, "Pb+Pb 2024 data, event selection", "P");
        la->AddEntry(comp[0], "data #times #phi_{i}(z)", "F"); la->AddEntry(lzl, "MC vertex points z_{i}", "L"); la->Draw();
        // --- middle: hat functions
        pb->cd();
        TH1F* fb = pb->DrawFrame(x0, 0., x1, 1.25); Fmt(fb); fb->GetXaxis()->SetLabelSize(0); fb->GetYaxis()->SetNdivisions(503);
        fb->GetYaxis()->SetTitle("#phi_{i}(z)"); fb->GetYaxis()->SetTitleOffset(1.7);
        for (int i = 0; i < nz; ++i) {
            auto* g = new TGraph();
            for (double z = x0; z <= x1 + 1e-9; z += 0.5) g->SetPoint(g->GetN(), z, Phi(i, z));
            g->SetLineColor(col[i % 5]); g->SetLineWidth(2); g->Draw("L same");
        }
        // --- bottom: fractions per point
        pc->cd();
        auto* m0 = Get<TH1D>(f, "validation/mc_vtxz_ntp"); auto* m1 = Get<TH1D>(f, "validation/mc_vtxz_wz");
        TH1F* fc = pc->DrawFrame(x0, 0., x1, 0.62); Fmt(fc); fc->GetYaxis()->SetNdivisions(505);
        fc->GetXaxis()->SetTitle("z_{vtx} [mm]"); fc->GetXaxis()->SetTitleOffset(1.0);
        fc->GetYaxis()->SetTitle("fraction of events"); fc->GetYaxis()->SetTitleOffset(1.7);
        auto* gF = new TGraph(); auto* g0 = new TGraphErrors(); auto* g1 = new TGraphErrors();
        for (int i = 0; i < nz; ++i) {
            const int lo = m0->FindBin((*Z)[i] - 0.5), hi = m0->FindBin((*Z)[i] + 0.5);
            double e0, e1;
            const double f0 = m0->IntegralAndError(lo, hi, e0) / m0->Integral(), f1 = m1->IntegralAndError(lo, hi, e1) / m1->Integral();
            gF->SetPoint(i, (*Z)[i], (*F)[i]);
            g0->SetPoint(i, (*Z)[i] - 2.5, f0); g0->SetPointError(i, 0., e0 / m0->Integral());
            g1->SetPoint(i, (*Z)[i] + 2.5, f1); g1->SetPointError(i, 0., e1 / m1->Integral());
        }
        for (int i = 0; i < nz; ++i) { auto* l = new TLine((*Z)[i] - 6., (*F)[i], (*Z)[i] + 6., (*F)[i]); l->SetLineWidth(3); l->SetLineColor(kBlack); l->Draw(); }
        g0->SetMarkerStyle(24); g0->SetMarkerColor(kGray + 2); g0->SetLineColor(kGray + 2); g0->SetMarkerSize(1.2); g0->Draw("P same");
        g1->SetMarkerStyle(20); g1->SetMarkerColor(kBlack); g1->SetLineColor(kBlack); g1->SetMarkerSize(1.0); g1->Draw("P same");
        gF->SetLineWidth(3); gF->SetLineColor(kBlack);
        auto* lc = Leg(0.16, 0.78, 0.96, 0.97); lc->SetNColumns(3);
        lc->AddEntry(gF, "target F_{i} (area of data #times #phi_{i})", "L"); lc->AddEntry(g0, "overlay MC, initial w(z_{vtx})", "P");
        lc->AddEntry(g1, "overlay MC, w(z_{vtx})", "P"); lc->Draw();
        c.SaveAs((outdir + "vtxz_weight_illustration.png").c_str());
    }
}
