// =================================================================================================
// plot_reco_eff_ntrk_in_pt_eta_bins.cxx -- Pb+Pb pair reco efficiency vs the N_trk^{HI Tight} class (PbPbRecoEffNtrkBins.h),
// differential in pair pT (columns) and eta^pair (lines): top row = barrel cells (|eta^pair| < 1), bottom row = endcap cells
// (1 < |eta^pair| < 2.2) of pair_eta_proj_ranges_coarse_incl_gap (signed cells kept; grouping USER 2026-12-16, DD10), 4 pT bins per PNG.
// Quantity: the applied reco-binned, m-integrated eps = sum_m N[R] / sum_m N[T] of the overlay_ntrk products (SF_2024 by default).
//   x: weighted <N_trk> of the class's T pairs (inclusive, as plot_reco_eff_ntrk_vs_ctr_compare.cxx); lines offset by a few tracks.
//   error: sigma^2 = [sum w^2_R (1-e)^2 + max(sum w^2_T - sum w^2_R, 0) e^2] / D^2 (approximate for reco-binned N[R]/N[T]).
// Binnings are read from the products and checked against ParamsSet::pair_pt_reco_effcy_bins (pT) and across classes.
// Output: <sample>/plots/reco_eff_pair/<wp>/ntrk_dependence_pt_eta/eps_vs_ntrk_pt<first>_<last>.png
// Usage: root -l -b -q 'plot_reco_eff_ntrk_in_pt_eta_bins.cxx+()'        // Tight, SF
// =================================================================================================
#include <cmath>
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

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"

void plot_reco_eff_ntrk_in_pt_eta_bins(bool tight_WP = true, bool with_sf = true)
{
    gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string S = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/";
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string out = S + "plots/reco_eff_pair/" + wp + "/ntrk_dependence_pt_eta" + (with_sf ? "" : "_noSF") + "/";
    gSystem->mkdir(out.c_str(), true);
    static const ParamsSet pms{};
    const std::vector<double>& pt = pms.pair_pt_reco_effcy_bins;

    auto open = [](const std::string& p) {
        TFile* f = TFile::Open(p.c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
        return f;
    };
    auto get = [](TFile* f, const std::string& n) {
        TH1* h = dynamic_cast<TH1*>(f->Get(n.c_str()));
        if (!h) throw std::runtime_error("missing " + n + " in " + f->GetName());
        h->SetDirectory(nullptr);
        return h;
    };

    // per class: numerator, denominator, <N_trk>
    TFile* fs = open(S + "reco_eff/ntrk_binning_study/reco_eff_ntrk_study_hists.root");
    TH2D* h2T = dynamic_cast<TH2D*>(get(fs, "h2_T_minv"));
    const int nc = PbPbRecoEffNtrk::NBins();
    std::vector<TH3D*> num, den;
    std::vector<double> x;
    for (int k = 0; k < nc; ++k) {
        TFile* f = open(S + "reco_eff/pair_reco_eff_reco_binned_" + (with_sf ? "sf_" : "") + "hijing_overlay_pbpb24_full"
                        + PbPbRecoEffNtrk::Tag(k) + ".root");
        num.push_back(dynamic_cast<TH3D*>(get(f, "h_NR_" + wp)));
        den.push_back(dynamic_cast<TH3D*>(get(f, "h_NT")));
        f->Close();
        double s = 0, sx = 0;
        for (int bx = 1; bx <= h2T->GetNbinsX(); ++bx) {
            const double c = h2T->GetXaxis()->GetBinCenter(bx);
            if (c < PbPbRecoEffNtrk::Lo(k) || c >= PbPbRecoEffNtrk::Hi(k)) continue;
            for (int by = 1; by <= h2T->GetNbinsY(); ++by) { s += h2T->GetBinContent(bx, by); sx += c * h2T->GetBinContent(bx, by); }
        }
        if (s <= 0) throw std::runtime_error("empty N_trk class in study file");
        x.push_back(sx / s);
        const TAxis* ax = den[k]->GetXaxis();
        if (ax->GetNbins() != (int)pt.size() - 1) throw std::runtime_error("pT axis != pair_pt_reco_effcy_bins");
        for (int i = 0; i < (int)pt.size(); ++i)
            if (std::fabs(ax->GetBinLowEdge(i + 1) - pt[i]) > 1e-4) throw std::runtime_error("pT axis != pair_pt_reco_effcy_bins");
        for (int j = 1; j <= den[0]->GetNbinsY() + 1; ++j)
            if (den[k]->GetYaxis()->GetBinLowEdge(j) != den[0]->GetYaxis()->GetBinLowEdge(j)) throw std::runtime_error("eta axes differ");
    }
    TAxis* A = den[0]->GetYaxis();
    const int npt = pt.size() - 1, neta = A->GetNbins();
    // barrel / endcap grouping at |eta^pair| = 1 (USER 2026-12-16): must be a cell edge of the canonical axis
    const double kBarrelEdge = 1.0;
    bool edge_ok = false;
    for (int j = 1; j <= neta + 1; ++j) edge_ok |= std::fabs(std::fabs(A->GetBinLowEdge(j)) - kBarrelEdge) < 1e-4;
    if (!edge_ok) throw std::runtime_error("|eta^pair| = 1 is not an edge of the eta^pair axis");
    std::vector<int> grp(neta), slot(neta);   // row (0 barrel, 1 endcap), position within the row
    int nrow[2] = {0, 0};
    for (int j = 0; j < neta; ++j) { grp[j] = std::fabs(A->GetBinCenter(j + 1)) < kBarrelEdge ? 0 : 1; slot[j] = nrow[grp[j]]++; }
    const int col[6] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kOrange + 7, kMagenta + 1};
    const int mrk[6] = {20, 21, 22, 23, 33, 34};
    if (nrow[0] > 6 || nrow[1] > 6) throw std::runtime_error("more than 6 eta^pair cells in a row");

    auto graph = [&](int ipt, int ieta, double dx) {
        auto* g = new TGraphErrors();
        for (int k = 0; k < nc; ++k) {
            double p = 0, p2 = 0, d = 0, d2 = 0;
            for (int m = 1; m <= den[k]->GetNbinsZ(); ++m) {
                p += num[k]->GetBinContent(ipt, ieta, m); p2 += std::pow(num[k]->GetBinError(ipt, ieta, m), 2);
                d += den[k]->GetBinContent(ipt, ieta, m); d2 += std::pow(den[k]->GetBinError(ipt, ieta, m), 2);
            }
            if (d <= 0) continue;
            const double e = p / d, de = std::sqrt(std::max(0.0, p2 * (1 - e) * (1 - e) + std::max(d2 - p2, 0.0) * e * e)) / d;
            const int n = g->GetN();
            g->SetPoint(n, x[k] + dx, e); g->SetPointError(n, 0, de);
        }
        return g;
    };

    for (int first = 1; first <= npt; first += 4) {
        const int last = std::min(first + 3, npt);
        TCanvas c("c", "", 1960, 1080);
        TPad top("top", "", 0, 0.93, 1, 1), body("body", "", 0, 0, 1, 0.93);
        top.Draw(); body.Draw(); top.cd();
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.4);
        t.DrawLatex(0.01, 0.3, Form("Pythia8+HIJING, Pb+Pb 2024 conditions, %s, opposite-sign pairs,  reco-binned #varepsilon = N[R]/N[T], mass-integrated%s",
                                    tight_WP ? "Tight" : "Medium", with_sf ? ", muon reco scale factors applied" : ""));
        body.cd(); body.Divide(4, 2, 0.001, 0.001);
        for (int ipt = first; ipt <= last; ++ipt) {
            std::vector<TGraphErrors*> gs;
            double lo = 10, hi = -10;
            for (int j = 0; j < neta; ++j) {
                const int s = slot[j];
                gs.push_back(graph(ipt, j + 1, 14.0 * (s - 0.5 * (nrow[grp[j]] - 1))));
                auto* g = gs.back();
                for (int i = 0; i < g->GetN(); ++i) {
                    lo = std::min(lo, g->GetY()[i] - g->GetEY()[i]); hi = std::max(hi, g->GetY()[i] + g->GetEY()[i]);
                }
            }
            hi = std::min(hi, 1.15);   // a few low-statistics points (highest pT) exceed this and are clipped
            const double span = std::max(hi - lo, 0.05);
            lo = std::max(0.0, lo - 0.05 * span); hi += 0.42 * span;   // head room for the legend; same range in both rows
            for (int row = 0; row < 2; ++row) {
                body.cd(row * 4 + (ipt - first) + 1);
                gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.02); gPad->SetTopMargin(0.11); gPad->SetBottomMargin(0.12);
                TH1F* fr = gPad->DrawFrame(0, lo, 3600, hi);
                fr->SetXTitle("#LT N_{trk}^{HI Tight} #GT of the class"); fr->SetYTitle("#varepsilon_{reco}^{pair}");
                for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); }
                fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetTitleOffset(1.35);
                auto* lg = new TLegend(0.16, 0.70, 0.97, 0.88);
                lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.043); lg->SetNColumns(2);
                for (int j = 0; j < neta; ++j) {
                    if (grp[j] != row) continue;
                    const int s = slot[j];
                    auto* g = gs[j];
                    g->SetMarkerStyle(mrk[s]); g->SetMarkerColor(col[s]); g->SetLineColor(col[s]); g->SetMarkerSize(1.0);
                    g->SetBit(TGraph::kClipFrame); g->Draw("LP same");
                    lg->AddEntry(g, Form("%.4g < #eta^{pair} < %.4g", A->GetBinLowEdge(j + 1), A->GetBinUpEdge(j + 1)), "lpe");
                }
                lg->Draw();
                TLatex tp; tp.SetNDC(); tp.SetTextFont(42); tp.SetTextSize(0.042);
                tp.DrawLatex(0.14, 0.92, Form("%.3g < p_{T}^{pair} < %.3g GeV, %s", pt[ipt - 1], pt[ipt],
                                              row == 0 ? "|#eta^{pair}| < 1"
                                                       : Form("1 < |#eta^{pair}| < %.3g", A->GetBinUpEdge(neta))));
            }
        }
        const std::string png = out + Form("eps_vs_ntrk_pt%02d_%02d.png", first, last);
        c.SaveAs(png.c_str());
    }
}
