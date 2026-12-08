// =================================================================================================
// plot_reco_eff_ntrk_vs_ctr_compare.cxx -- docs/tracking/pbpb_reco_eff_ntrk_binning.md step 4(d): the Pb+Pb pair reco efficiency
// in the NEW N_trk^{HI Tight} classes (overlay_ntrk products, weights frozen20261125_sumkde_full) vs the OLD occupancy-centrality
// classes (backup_ctr_occupancy_20261207/, weights frozen20261125_sumkde = N_trk weight in occupancy 0-50 %, 1 outside), both vs the
// weighted mean N_trk^{HI Tight} of the class's truth (T) population.
//   x position: <N_trk> of the T pairs in the class, from the study file (fill_overlay_reco_eff_ntrk_study.C, full-range weight); an
//   occupancy class = N_trk in [occ edge(hi %), occ edge(lo %)) of the occupancy map stored there.
//   error bars: binomial-like with weights, sigma^2 = [sum w^2_P (1-e)^2 + (sum w^2_D - sum w^2_P) e^2] / D^2 (exact for P subset of D,
//   approximate for the reco-binned N[R]/N[T]).
// Output: <sample>/plots/reco_eff_pair/ntrk_vs_centrality_comparison/{inclusive.png, {truth,reco}_binned_in_pair_{pt,eta}_bins.png}
// =================================================================================================
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVectorD.h>

#include "../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"

namespace CMP {
const std::string kS = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/";
const std::string kNew = kS + "reco_eff/";
const std::string kOld = kS + "reco_eff/backup_ctr_occupancy_20261207/";
const std::string kStudy = kS + "reco_eff/ntrk_binning_study/reco_eff_ntrk_study_hists.root";
const std::string kOut = kS + "plots/reco_eff_pair/ntrk_vs_centrality_comparison/";
const std::vector<std::pair<int, int>> kCtr = {{0, 5}, {5, 10}, {10, 20}, {20, 30}, {30, 50}, {50, 80}};   // the frozen crossx classes

struct Cls { std::string file_tag, label; double xlo, xhi, xmean; };

TFile* Open(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
    return f;
}
template <class T> T* Get(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("missing " + n + " in " + f->GetName());
    return o;
}
double MeanNtrk(TH2D* h2T, double lo, double hi)
{
    double s = 0, sx = 0;
    for (int bx = 1; bx <= h2T->GetNbinsX(); ++bx) {
        const double c = h2T->GetXaxis()->GetBinCenter(bx);
        if (c < lo || c >= hi) continue;
        double w = 0; for (int by = 1; by <= h2T->GetNbinsY(); ++by) w += h2T->GetBinContent(bx, by);
        s += w; sx += w * c;
    }
    return s > 0 ? sx / s : 0.5 * (lo + std::min(hi, 4000.0));
}
// eps and error from numerator / denominator histograms restricted by a bin predicate (global bin of a TH2/TH3)
void Ratio(TH1* P, TH1* D, const std::function<bool(int, int, int)>& sel, double& e, double& de)
{
    double p = 0, p2 = 0, d = 0, d2 = 0;
    for (int ix = 1; ix <= D->GetNbinsX(); ++ix)
        for (int iy = 1; iy <= std::max(1, D->GetNbinsY()); ++iy)
            for (int iz = 1; iz <= std::max(1, D->GetNbinsZ()); ++iz) {
                if (!sel(ix, iy, iz)) continue;
                const int b = D->GetBin(ix, iy, iz);
                p += P->GetBinContent(b); p2 += std::pow(P->GetBinError(b), 2);
                d += D->GetBinContent(b); d2 += std::pow(D->GetBinError(b), 2);
            }
    e = d > 0 ? p / d : 0;
    de = d > 0 ? std::sqrt(std::max(0.0, p2 * (1 - e) * (1 - e) + std::max(d2 - p2, 0.0) * e * e)) / d : 0;
}
}  // namespace CMP

void plot_reco_eff_ntrk_vs_ctr_compare()
{
    using namespace CMP;
    gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    gSystem->mkdir(kOut.c_str(), true);
    TFile* fs = Open(kStudy);
    TH2D* h2T = Get<TH2D>(fs, "h2_T_minv");
    auto* occ = Get<TVectorD>(fs, "occ_ntrk_edges");
    auto occEdge = [&](int c) { return c >= 100 ? 0.0 : c == 0 ? 1e9 : (*occ)[c - 1]; };   // lower N_trk edge of percentile c
    std::vector<Cls> news, olds;
    for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) {
        const double lo = PbPbRecoEffNtrk::Lo(k), hi = PbPbRecoEffNtrk::Hi(k) == PbPbRecoEffNtrk::kOpen ? 1e9 : PbPbRecoEffNtrk::Hi(k);
        news.push_back({PbPbRecoEffNtrk::Tag(k), PbPbRecoEffNtrk::Text(k), lo, hi, MeanNtrk(h2T, lo, hi)});
    }
    for (auto [a, b] : kCtr) {
        const double lo = occEdge(b), hi = occEdge(a);
        olds.push_back({Form("_ctr%d_%d", a, b), Form("%d-%d%%", a, b), lo, hi, MeanNtrk(h2T, lo, hi)});
    }
    const std::string L = "hijing_overlay_pbpb24_full";
    // ---- per (mode, axis) ----
    struct Mode { std::string name, file, P, D; bool truth; };
    const std::vector<Mode> modes = {{"truth_binned", "pair_reco_eff_", "h_pair_reco_eff_num_tight", "h_pair_reco_eff_denom", true},
                                     {"reco_binned", "pair_reco_eff_reco_binned_", "h_NR_tight", "h_NT", false}};
    auto graphs = [&](const Mode& m, const std::vector<Cls>& cls, const std::string& dir, const std::function<bool(int, int, int)>& sel) {
        auto* g = new TGraphErrors();
        for (const auto& c : cls) {
            TFile* f = Open(dir + m.file + L + c.file_tag + ".root");
            auto* P = Get<TH1>(f, m.P); auto* D = Get<TH1>(f, m.D);
            double e, de; Ratio(P, D, sel, e, de);
            if (D->Integral() > 0) { const int n = g->GetN(); g->SetPoint(n, c.xmean, e); g->SetPointError(n, 0, de); }
            f->Close();
        }
        return g;
    };
    auto style = [](TGraphErrors* g, bool isnew) {
        g->SetMarkerStyle(isnew ? 20 : 25); g->SetMarkerColor(isnew ? kBlack : kRed + 1); g->SetLineColor(isnew ? kBlack : kRed + 1);
        g->SetMarkerSize(isnew ? 0.9 : 1.1);
    };
    auto frame = [](double ylo, double yhi) {
        TH1F* fr = gPad->DrawFrame(0, ylo, 3600, yhi);
        fr->SetXTitle("#LT N_{trk}^{HI Tight} #GT of the class"); fr->SetYTitle("#varepsilon_{reco}^{pair}");
        for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); }
        fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetTitleOffset(1.4);
        return fr;
    };
    auto yrange = [](std::vector<TGraphErrors*> gs, double& lo, double& hi) {
        lo = 1; hi = 0;
        for (auto* g : gs) for (int i = 0; i < g->GetN(); ++i) { lo = std::min(lo, g->GetY()[i] - g->GetEY()[i]); hi = std::max(hi, g->GetY()[i] + g->GetEY()[i]); }
        const double pad = 0.15 * std::max(hi - lo, 0.05); lo = std::max(0.0, lo - pad); hi = hi + 2.5 * pad;
    };
    const std::string hdr = "Pythia8+HIJING, Pb+Pb 2024 conditions, Tight, all opposite-sign pairs, truth signal region";
    // inclusive
    {
        TCanvas c("ci", "", 1300, 620);
        TPad top("ti", "", 0, 0.92, 1, 1), body("bi", "", 0, 0, 1, 0.92); top.Draw(); body.Draw();
        top.cd(); { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.32); t.DrawLatex(0.01, 0.3, (hdr + ";  track-multiplicity weight: data FCal 0-80% (HI-Tight track classes) / occupancy 0-50% (centrality classes)").c_str()); }
        body.cd(); body.Divide(2, 1, 0.002, 0.002);
        int ip = 1;
        for (const auto& m : modes) {
            body.cd(ip++); gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03);
            auto all = [](int, int, int) { return true; };
            auto* gn = graphs(m, news, kNew, all); auto* go = graphs(m, olds, kOld, all);
            style(gn, true); style(go, false);
            double lo, hi; yrange({gn, go}, lo, hi); frame(lo, hi);
            gn->Draw("P same"); go->Draw("P same");
            TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.04);
            t.DrawLatex(0.17, 0.94, m.truth ? "truth-binned:  #varepsilon = N[T#wedgeR]/N[T], inclusive" : "reco-binned:  #varepsilon = N[R]/N[T], inclusive");
            TLegend* lg = new TLegend(0.40, 0.74, 0.97, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033);
            lg->AddEntry(gn, "HI-Tight track-multiplicity classes", "pe");
            lg->AddEntry(go, "occupancy-centrality classes", "pe");
            lg->Draw();
        }
        c.SaveAs((kOut + "inclusive.png").c_str());
    }
    // panels: pair pT (each product's own pT axis) and eta^pair
    for (const auto& m : modes)
        for (const std::string ax : {"pt", "eta"}) {
            TFile* f0 = Open(kNew + m.file + L + news[0].file_tag + ".root");
            TH1* D0 = (TH1*)Get<TH1>(f0, m.D)->Clone("d0"); D0->SetDirectory(nullptr); f0->Close();
            TAxis* A = ax == "pt" ? D0->GetXaxis() : D0->GetYaxis();
            const int np = A->GetNbins(), ncol = (int)std::ceil(std::sqrt((double)np)), nrow = (int)std::ceil((double)np / ncol);
            TCanvas c("cp", "", 420 * ncol, 360 * nrow + 70);
            TPad top("top", "", 0, 1 - 70.0 / (360 * nrow + 70), 1, 1), body("body", "", 0, 0, 1, 1 - 70.0 / (360 * nrow + 70));
            top.Draw(); body.Draw(); top.cd();
            TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.26);
            t.DrawLatex(0.01, 0.58, (hdr + (m.truth ? ",  truth-binned:  #varepsilon = N[T#wedgeR]/N[T]" : ",  reco-binned:  #varepsilon = N[R]/N[T]")).c_str());
            t.DrawLatex(0.01, 0.15, "filled: HI-Tight track-multiplicity classes (track-multiplicity weight: data FCal 0-80%);  open red: occupancy-centrality classes 50-80 ... 0-5% (weight: occupancy 0-50%)");
            body.cd(); body.Divide(ncol, nrow, 0.002, 0.002);
            for (int i = 1; i <= np; ++i) {
                body.cd(i); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.1); gPad->SetRightMargin(0.03);
                auto sel = [&](int ix, int iy, int) { return (ax == "pt" ? ix : iy) == i; };
                auto* gn = graphs(m, news, kNew, sel); auto* go = graphs(m, olds, kOld, sel);
                style(gn, true); style(go, false);
                double lo, hi; yrange({gn, go}, lo, hi); frame(lo, std::min(hi, 1.3));
                gn->Draw("P same"); go->Draw("P same");
                TLatex tp; tp.SetNDC(); tp.SetTextFont(42); tp.SetTextSize(0.055);
                tp.DrawLatex(0.18, 0.915, ax == "pt" ? Form("%.4g < p_{T}^{pair} < %.4g GeV", A->GetBinLowEdge(i), A->GetBinUpEdge(i))
                                                    : Form("%.4g < #eta^{pair} < %.4g", A->GetBinLowEdge(i), A->GetBinUpEdge(i)));
            }
            c.SaveAs((kOut + m.name + "_in_pair_" + ax + "_bins.png").c_str());
        }
    std::cout << "[done] " << kOut << "\n";
}
