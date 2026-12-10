// DIAGNOSIS (pp24_dr_fit_plateau_reach_highpt.md Stage 4, D16, 2026-12-10): the pp Step-3 eps_dR point errors under the
// two ratio-error models, point by point, for exactly the points the nominal fits use (9 eta^pair cells, both signs,
// D6 gate N_eff >= kMinPointNeff, dR <= the cell's fitted upper end h_step3_fit_hi):
//   fired    = round-7 plug-in  Var(N) = errA - R*errB         (sum over the pairs that FIRED)
//   expected = D16              Var(N) = Rp*errC - Rp^2*errD, Rp = min(R,1)  (expectation over ALL pairs of the bin)
// Both from the SAME Step-3 histogram file through DrGroupCellRatio (identical points, only the errors differ).
// Plot: sigma_fired / sigma_expected vs dR per pair-pT bin. Report: per-bin summary + the most discrepant points.
// Output: <data area>/plots/pp_trigger_efficiency/mc_based/step3_dr_fit/error_model_compr/
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_cell_groups.h"
#include "dr_correction_reach.h"
#include "../../../AtlasStyle.C"

namespace {
const std::string kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
const std::string kOutDir = kDataArea + "pp_trigger_efficiency/mc_based/step3_dr_fit/error_model_compr/";
const Color_t kCol[2] = {kRed + 1, kAzure + 2};   // 0 = opposite sign, 1 = same sign

template <class T> T* Need(TFile* f, const std::string& k)
{
    auto* o = dynamic_cast<T*>(f->Get(k.c_str()));
    if (!o) throw std::runtime_error("missing " + k + " in " + f->GetName());
    return o;
}
struct Pt { int s, iy, iz; double x, y, ef, ee, neff; bool fb_f, fb_e; };   // fb_* = the 1/n fallback was used
}

void diag_dr_ratio_error_model()
{
    if (kOutDir.rfind(kDataArea, 0) != 0) throw std::runtime_error("output outside the data area");
    gSystem->mkdir(kOutDir.c_str(), kTRUE);
    SetAtlasStyle();
    gStyle->SetOptStat(0);

    const DrCorrSample cfg = GetDrCorrSample("pp_full", true);
    const std::string mode = "nocorr_9eta";
    const std::string hp = DrCorrHistFile(cfg, true, MCTrigEffPairPt::FileSuffix() + "_step3");
    std::unique_ptr<TFile> fh(TFile::Open(hp.c_str(), "READ"));
    if (!fh || fh->IsZombie()) throw std::runtime_error("cannot open " + hp);

    std::vector<Pt> pts;
    std::vector<double> pt_edges;
    int npt = 0;
    for (int s = 0; s < 2; ++s) {
        const std::string sign = s == 0 ? "os" : "ss";
        // the fit file of the NOMINAL fits (fitted range + D6 gate are the same in both error models)
        const std::string fp = DrCorrFitFile(cfg, true, 3, "expo", sign, mode);
        std::unique_ptr<TFile> ff(TFile::Open(fp.c_str(), "READ"));
        if (!ff || ff->IsZombie()) throw std::runtime_error("cannot open " + fp);
        auto* hhi = Need<TH2D>(ff.get(), "h_step3_fit_hi");
        const std::string p = "h_mc_dr_" + sign + "_zoom_vs_pt_eta_";
        TH3D *n = Need<TH3D>(fh.get(), p + "num"), *d = Need<TH3D>(fh.get(), p + "denom");
        TH3D *a = Need<TH3D>(fh.get(), p + "errA"), *b = Need<TH3D>(fh.get(), p + "errB");
        TH3D *c = Need<TH3D>(fh.get(), p + "errC"), *dq = Need<TH3D>(fh.get(), p + "errD");
        const DrAxisGroups G = MakeDrPtGroups(n->GetYaxis(), mode);
        const DrAxisGroups Ge = MakeDrEtaGroups(n->GetZaxis(), DrCorrModeMergeEta(mode), mode);
        npt = G.n;
        if (pt_edges.empty()) for (int i = 1; i <= n->GetYaxis()->GetNbins() + 1; ++i) pt_edges.push_back(n->GetYaxis()->GetBinLowEdge(i));
        for (int iy = 1; iy <= G.n; ++iy)
            for (int iz = 1; iz <= Ge.n; ++iz) {
                std::unique_ptr<TH1D> rf(DrGroupCellRatio(n, d, a, b, nullptr, nullptr, G, Ge, iy, iz, Form("rf_%d_%d_%d", s, iy, iz)));
                std::unique_ptr<TH1D> re(DrGroupCellRatio(n, d, a, b, nullptr, nullptr, G, Ge, iy, iz, Form("re_%d_%d_%d", s, iy, iz), c, dq));
                std::unique_ptr<TH1D> ne(DrReach::CellDenNeff(d, G, Ge, iy, iz, Form("ne_%d_%d_%d", s, iy, iz)));
                const double xhi = hhi->GetBinContent(iy, iz);
                for (int i = 1; i <= rf->GetNbinsX(); ++i) {
                    const double x = rf->GetBinCenter(i), ef = rf->GetBinError(i), ee = re->GetBinError(i);
                    if (rf->GetBinContent(i) != re->GetBinContent(i)) throw std::logic_error("ratio values differ between error models");
                    if (x > xhi + 1e-9 || ef <= 0. || ee <= 0. || ne->GetBinContent(i) < DrReach::kMinPointNeff) continue;
                    // fallback detection: both setters fall back to exactly max(R,1)/N_eff of the cell's denominator
                    // (N_eff = (D/sigma_D)^2 = CellDenNeff)
                    const double R = rf->GetBinContent(i), fbv = std::max(R, 1.0) / ne->GetBinContent(i);
                    pts.push_back({s, iy, iz, x, R, ef, ee, ne->GetBinContent(i),
                                   std::fabs(ef - fbv) < 1e-9 * fbv, std::fabs(ee - fbv) < 1e-9 * fbv});
                }
            }
    }

    // ---- plot: sigma_fired / sigma_expected vs dR, one pad per pair-pT bin
    const int ncol = (int)std::ceil(std::sqrt((double)npt)), nrow = (npt + ncol - 1) / ncol;
    TCanvas cv("cv", "", 1500, 1300);
    TPad head("head", "", 0., 0.93, 1., 1.); head.Draw();
    TPad grid("grid", "", 0., 0., 1., 0.93); grid.Draw();
    grid.Divide(ncol, nrow, 0.001, 0.001);
    std::vector<std::unique_ptr<TObject>> keep;
    double ymin = 1e9, ymax = -1e9;
    for (const auto& q : pts) { ymin = std::min(ymin, q.ef / q.ee); ymax = std::max(ymax, q.ef / q.ee); }
    for (int iy = 1; iy <= npt; ++iy) {
        grid.cd(iy);
        gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.08);
        gPad->SetLogy();   // log y: the ratio spans > 1 decade and is symmetric under inversion on a log axis
        auto* fr = gPad->DrawFrame(0., 0.5 * ymin, 1.0, 2. * ymax);
        fr->SetTitle(";#DeltaR;#sigma_{fired} / #sigma_{expected}");
        fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
        fr->GetXaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetLabelSize(0.05);
        TLine l1; l1.SetLineStyle(2); l1.DrawLine(0., 1., 1., 1.);
        for (int s = 0; s < 2; ++s) {
            auto* g = new TGraph(); keep.emplace_back(g);
            for (const auto& q : pts) if (q.s == s && q.iy == iy) g->AddPoint(q.x + (s ? 0.006 : -0.006), q.ef / q.ee);
            g->SetMarkerStyle(s ? 24 : 20); g->SetMarkerSize(0.8); g->SetMarkerColor(kCol[s]);
            if (g->GetN()) g->Draw("P SAME");
        }
        TLatex t; t.SetNDC(); t.SetTextSize(0.055);
        t.DrawLatex(0.20, 0.85, Form("%.1f < p_{T}^{pair} < %.1f GeV", pt_edges[iy - 1], pt_edges[iy]));
    }
    head.cd();
    TLatex h; h.SetNDC(); h.SetTextSize(0.30);
    h.DrawLatex(0.01, 0.62, Form("#it{ATLAS} Internal   Pythia8 #it{pp} 5.36 TeV, 2mu4, #varepsilon_{#DeltaR} points in the fits (9 #eta^{pair} bins, N_{eff} #geq %.0f)", DrReach::kMinPointNeff));
    h.DrawLatex(0.01, 0.18, "#sigma_{fired}: Var = #Sigma_{fired} a^{2}(1 #minus p), p = #varepsilon_{1}#varepsilon_{2}R     #sigma_{expected}: Var = #Sigma_{all} a^{2} p(1 #minus p), p = #varepsilon_{1}#varepsilon_{2} min(R, 1)     a = w/(#varepsilon_{1}#varepsilon_{2})");
    auto* lg = new TLegend(0.80, 0.05, 0.995, 0.95); keep.emplace_back(lg);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.26);
    for (int s = 0; s < 2; ++s) {
        auto* m = new TGraph(); keep.emplace_back(m);
        m->SetMarkerStyle(s ? 24 : 20); m->SetMarkerColor(kCol[s]);
        lg->AddEntry(m, s ? "same-sign pairs" : "opposite-sign pairs", "p");
    }
    lg->Draw();
    const std::string png = kOutDir + "sigma_fired_over_expected_vs_dR.png";
    cv.SaveAs(png.c_str());

    // ---- report
    std::ofstream rep(kOutDir + "error_model_summary.txt");
    rep << "sigma_fired / sigma_expected per fitted eps_dR point (9 eta^pair cells, N_eff >= " << DrReach::kMinPointNeff
        << ", dR <= fit upper end); hist " << hp << "\n";
    for (int s = 0; s < 2; ++s)
        for (int iy = 1; iy <= npt; ++iy) {
            std::vector<double> r;
            for (const auto& q : pts) if (q.s == s && q.iy == iy) r.push_back(q.ef / q.ee);
            if (r.empty()) continue;
            std::sort(r.begin(), r.end());
            const int nlow = std::count_if(r.begin(), r.end(), [](double v) { return v < 0.5; });
            int nfb_f = 0, nfb_e = 0;
            for (const auto& q : pts) if (q.s == s && q.iy == iy) { nfb_f += q.fb_f; nfb_e += q.fb_e; }
            rep << Form("%s  pT [%6.1f,%6.1f)  n=%3zu  median %.3f  min %.3f  max %.3f  n(<0.5) %d  1/n fallback: fired %d expected %d\n", s ? "same sign    " : "opposite sign",
                        pt_edges[iy - 1], pt_edges[iy], r.size(), r[r.size() / 2], r.front(), r.back(), nlow, nfb_f, nfb_e);
        }
    std::vector<Pt> srt = pts;
    std::sort(srt.begin(), srt.end(), [](const Pt& u, const Pt& v) { return u.ef / u.ee < v.ef / v.ee; });
    rep << "\n25 points with the smallest sigma_fired / sigma_expected:\n";
    for (size_t i = 0; i < std::min<size_t>(25, srt.size()); ++i) {
        const auto& q = srt[i];
        rep << Form("%s pT[%6.1f,%6.1f) eta-cell %d dR %.3f  eps %.4f  sigma_fired %.4f  sigma_expected %.4f  ratio %.3f  N_eff %.1f%s%s\n",
                    q.s ? "SS" : "OS", pt_edges[q.iy - 1], pt_edges[q.iy], q.iz, q.x, q.y, q.ef, q.ee, q.ef / q.ee, q.neff,
                    q.fb_f ? "  [fired: 1/n fallback]" : "", q.fb_e ? "  [expected: 1/n fallback]" : "");
    }
    std::cout << "wrote " << png << "\nwrote " << kOutDir << "error_model_summary.txt (" << pts.size() << " points)\n";
}
