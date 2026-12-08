// =============================================================================
// diag_dr_neff_pulled_baseline.cxx -- DIAGNOSIS (exempt from /review-plot), 2026-12-07.
// Is the D6 point gate (denominator Kish N_eff >= 5, DrReach::kMinPointNeff) too loose?  Cells of the pp24 FULL Step-3 expo
// fits (Tight, nocorr_9eta, both signs, fit_ok only) whose baseline C is far from 1, the point(s) that pull it, and what
// a stricter N_eff threshold would do (points surviving, pulling points removed, DIAGNOSTIC refit of C).
// Inputs (existing analysis products only): the stored fit files and the Step-3 histogram file the fitter reads
// (h_mc_dr_<sign>_zoom_vs_pt_eta_denom, via DrCorrHistFile); N_eff per point = DrReach::CellDenNeff on the SAME h3d with the
// SAME grouping the fitter builds for nocorr_9eta (MakeDrPtGroups / MakeDrEtaGroups = identity).
// Usage: root -l -b -q 'diag_dr_neff_pulled_baseline.cxx+(1)'      (arg: 1 = draw PNGs)
// Output: .../plots/pp_trigger_efficiency/mc_based/step3_dr_fit/diagnosis_neff_gate/
// The refit is a DIAGNOSTIC (DrReach::FitExpoReach on the g points with N_eff >= threshold), not production.
// =============================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMarker.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_cell_groups.h"
#include "dr_correction_reach.h"
#include "../../../AtlasStyle.C"

namespace {
const std::string kOutDir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based/step3_dr_fit/diagnosis_neff_gate/";
// FROZEN copy of the 2026-12-03 production (reach limit T = 0.4), byte-identical to the nominal files before the T = 0.5 refit
const std::string kFitDir = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/backup/pre_T05_20261207/dr_correction/";
const double kThr[4] = {5., 10., 20., 50.};

struct Pt { double x, y, ey, neff, pull; bool used; };
struct Refit { bool valid = false; int n = 0; double C = 0, eC = 0, chi2ndf = 0; };
struct Cell {
    std::string sign; int iy, iz; double ptlo, pthi, etlo, ethi;
    double C, eC, chi2, ndf, fit_hi, R, T; int tier;
    std::vector<Pt> pts, excl;          // fitted / gated
    std::vector<double> bx, bneff;       // N_eff at every bin centre in [0, 1]
    int worst = -1;                      // index into pts of the largest |pull|
    std::vector<int> pulling;            // pts with pull^2 > 9
    int lev = -1; double lev_frac = 0.;  // highest-leverage plateau point (weight 1/sigma^2 among x >= R)
    double sumw_plateau = 0.;
    bool primary = false, secondary = false;
    Refit rf[4];
    int nsurv[4], nlow_removed[4]; bool pull_removed[4][8]; bool lev_removed[4];
    TF1* f = nullptr; TGraphErrors* gfull = nullptr;
};

template <class T> T* Need(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("diag_dr_neff_pulled_baseline: missing " + n + " in " + f->GetName());
    return o;
}
}  // namespace

void diag_dr_neff_pulled_baseline(int draw = 1)
{
    gROOT->SetBatch(kTRUE);
    if (kOutDir.rfind("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/", 0) != 0) throw std::runtime_error("output outside the data area");
    gSystem->mkdir(kOutDir.c_str(), kTRUE);
    SetAtlasStyle();

    const DrCorrSample cfg = GetDrCorrSample("pp_full", true);
    const std::string mode = "nocorr_9eta";
    std::vector<Cell> cells;
    std::vector<std::unique_ptr<TFile>> keep;

    for (const std::string sign : {"os", "ss"}) {
        keep.emplace_back(TFile::Open((kFitDir + gSystem->BaseName(DrCorrFitFile(cfg, true, 3, "expo", sign, mode).c_str())).c_str(), "READ"));
        TFile* ff = keep.back().get();
        if (!ff || ff->IsZombie()) throw std::runtime_error("cannot open fit file for " + sign);
        const std::string hp = DrCorrHistFile(cfg, true, MCTrigEffPairPt::FileSuffix() + "_step3");
        keep.emplace_back(TFile::Open(hp.c_str(), "READ"));
        TFile* fh = keep.back().get();
        if (!fh || fh->IsZombie()) throw std::runtime_error("cannot open " + hp);
        std::cout << "fit file: " << ff->GetName() << "\nhist file: " << hp << "\n";
        TH3D* h3n = Need<TH3D>(fh, "h_mc_dr_" + sign + "_zoom_vs_pt_eta_num");
        TH3D* h3d = Need<TH3D>(fh, "h_mc_dr_" + sign + "_zoom_vs_pt_eta_denom");
        const DrAxisGroups G    = MakeDrPtGroups(h3n->GetYaxis(), mode);
        const DrAxisGroups Geta = MakeDrEtaGroups(h3n->GetZaxis(), DrCorrModeMergeEta(mode), mode);
        auto* hok = Need<TH2D>(ff, "h_step3_fit_ok");
        auto* hhi = Need<TH2D>(ff, "h_step3_fit_hi");
        auto* hR  = Need<TH2D>(ff, "h_step3_reach_R");
        auto* hT  = Need<TH2D>(ff, "h_step3_reach_T");
        auto* hti = Need<TH2D>(ff, "h_step3_hipt_tier");
        for (int iy = 1; iy <= hok->GetNbinsX(); ++iy) for (int iz = 1; iz <= hok->GetNbinsY(); ++iz) {
            if (hok->GetBinContent(iy, iz) < 0.5) continue;
            const std::string cn = Form("pt%d_eta%d", iy, iz);
            auto* f = dynamic_cast<TF1*>(ff->Get(("f_step3_" + cn).c_str()));
            auto* g = dynamic_cast<TGraphErrors*>(ff->Get(("g_step3_" + cn).c_str()));
            if (!f || !g) continue;
            Cell c; c.sign = sign; c.iy = iy; c.iz = iz;
            c.ptlo = hok->GetXaxis()->GetBinLowEdge(iy); c.pthi = hok->GetXaxis()->GetBinUpEdge(iy);
            c.etlo = hok->GetYaxis()->GetBinLowEdge(iz); c.ethi = hok->GetYaxis()->GetBinUpEdge(iz);
            c.f = (TF1*)f->Clone(("fc_" + sign + cn).c_str());
            c.C = f->GetParameter(3); c.eC = f->GetParError(3); c.chi2 = f->GetChisquare(); c.ndf = f->GetNDF();
            c.fit_hi = hhi->GetBinContent(iy, iz) > 0. ? hhi->GetBinContent(iy, iz) : 1.0;
            c.R = hR->GetBinContent(iy, iz); c.T = hT->GetBinContent(iy, iz); c.tier = (int)hti->GetBinContent(iy, iz);
            c.gfull = (TGraphErrors*)g->Clone(("gc_" + sign + cn).c_str());
            TH1D* rn = DrReach::CellDenNeff(h3d, G, Geta, iy, iz, ("neff_" + sign + cn).c_str());
            for (int i = 1; i <= rn->GetNbinsX(); ++i) {
                const double x = rn->GetBinCenter(i);
                if (x < 0. || x > 1.) continue;
                c.bx.push_back(x); c.bneff.push_back(rn->GetBinContent(i));
            }
            for (int i = 0; i < g->GetN(); ++i) {
                Pt p; p.x = g->GetX()[i]; p.y = g->GetY()[i]; p.ey = g->GetEY()[i];
                p.neff = rn->GetBinContent(rn->FindBin(p.x));
                p.used = p.x < c.fit_hi; p.pull = (p.ey > 0.) ? (p.y - f->Eval(p.x)) / p.ey : 0.;
                c.pts.push_back(p);
            }
            if (auto* gx = dynamic_cast<TGraphErrors*>(ff->Get(("gexcl_step3_" + cn).c_str())))
                for (int i = 0; i < gx->GetN(); ++i) {
                    Pt p; p.x = gx->GetX()[i]; p.y = gx->GetY()[i]; p.ey = gx->GetEY()[i];
                    p.neff = rn->GetBinContent(rn->FindBin(p.x)); p.used = false; p.pull = 0.;
                    c.excl.push_back(p);
                }
            delete rn;
            double wsum = 0., wbest = 0.;
            for (int i = 0; i < (int)c.pts.size(); ++i) {
                const Pt& p = c.pts[i];
                if (!p.used) continue;
                if (c.worst < 0 || std::fabs(p.pull) > std::fabs(c.pts[c.worst].pull)) c.worst = i;
                if (p.pull * p.pull > 9.) c.pulling.push_back(i);
                if (p.x >= c.R && p.ey > 0.) { const double w = 1. / (p.ey * p.ey); wsum += w; if (w > wbest) { wbest = w; c.lev = i; } }
            }
            c.sumw_plateau = wsum; c.lev_frac = wsum > 0. ? wbest / wsum : 0.;
            const double dev = std::fabs(c.C - 1.);
            c.primary = dev > 0.10; c.secondary = dev > 0.05 && dev <= 0.10;
            cells.push_back(std::move(c));
        }
    }

    // ---- threshold study + diagnostic refit
    for (Cell& c : cells) {
        const bool hipt = DrReach::IsHighPtCell(c.ptlo);
        for (int t = 0; t < 4; ++t) {
            TGraphErrors g; int k = 0; int nlow = 0;
            for (const Pt& p : c.pts) {
                if (p.neff >= kThr[t]) { g.SetPoint(k, p.x, p.y); g.SetPointError(k, 0., p.ey); ++k; }
                else if (p.x < 0.3) ++nlow;
            }
            c.nsurv[t] = 0;
            for (const Pt& p : c.pts) if (p.used && p.neff >= kThr[t]) ++c.nsurv[t];
            c.nlow_removed[t] = nlow;
            for (int j = 0; j < 8; ++j) c.pull_removed[t][j] = false;
            for (size_t j = 0; j < c.pulling.size() && j < 8; ++j) c.pull_removed[t][j] = c.pts[c.pulling[j]].neff < kThr[t];
            c.lev_removed[t] = c.lev >= 0 && c.pts[c.lev].neff < kThr[t];
            // C0 and A seed as in the fitter: mean of points at dR >= Rp = 0.5, A0 = y(first) - C0
            double sum = 0.; int nc = 0;
            for (int i = 0; i < g.GetN(); ++i) if (g.GetX()[i] >= 0.5) { sum += g.GetY()[i]; ++nc; }
            if (nc == 0) for (int i = 0; i < g.GetN(); ++i) { sum += g.GetY()[i]; ++nc; }
            const double C0 = (nc > 0 && sum > 0.) ? sum / nc : 1.;
            const double Aseed = g.GetN() > 0 ? g.GetY()[0] - C0 : -0.2;
            const double Chi = std::max(5.0 * C0, 2.0);
            const double xhi = hipt ? DrReach::kHiPtFitHi : 1.0 + 1e-9;
            DrReach::Fit r;
            if (hipt && c.tier == 2) r = DrReach::FitExpoReach(&g, xhi, DrReach::kRMin, c.T, true, 1., 1., 0., Chi, Aseed);
            else if (hipt && c.tier == 3) r = DrReach::FitExpoReach(&g, xhi, DrReach::kH3RLo, DrReach::kH3RHi, false, 1., C0, 0., Chi, Aseed);
            else r = DrReach::FitExpoReach(&g, xhi, DrReach::kRMin, c.T, false, 1., C0, 0., Chi, Aseed);
            c.rf[t].valid = r.valid; c.rf[t].n = (int)g.GetN();
            if (r.valid) { c.rf[t].C = r.C; c.rf[t].eC = r.eC; c.rf[t].chi2ndf = r.ndf > 0 ? r.chi2 / r.ndf : -1.; }
        }
    }

    std::ofstream rep(kOutDir + "neff_gate_diagnosis.txt");
    auto out = [&](const std::string& s) { std::cout << s << "\n"; rep << s << "\n"; };
    auto etalab = [](const Cell& c) { return std::string(Form("%.1f,%.1f", c.etlo, c.ethi)); };
    int nprim = 0, nsec = 0, nsig = 0;
    for (const Cell& c : cells) { nprim += c.primary; nsec += c.secondary; nsig += !c.pulling.empty(); }
    out(Form("# accepted cells (both signs): %d ; primary |C-1|>0.10: %d ; secondary 0.05<|C-1|<=0.10: %d ; cells with a pull^2>9 point: %d",
             (int)cells.size(), nprim, nsec, nsig));
    out("# list sign pT[GeV] eta  C+-sigC  chi2/ndf  worstDR  y+-ey  pull  Neff(worst)  | leverage point: dR Neff w-frac | tier");
    for (int pass = 0; pass < 3; ++pass) {
        out(pass == 0 ? "## PRIMARY |C-1|>0.10" : pass == 1 ? "## SECONDARY 0.05<|C-1|<=0.10" : "## OTHER cells with a point pull^2>9 (|C-1|<=0.05)");
        for (const Cell& c : cells) {
            const bool sel = pass == 0 ? c.primary : pass == 1 ? c.secondary : (!c.primary && !c.secondary && !c.pulling.empty());
            if (!sel) continue;
            const Pt& w = c.pts[c.worst];
            std::string lev = c.lev >= 0 ? Form("%.3f %.1f %.2f", c.pts[c.lev].x, c.pts[c.lev].neff, c.lev_frac) : std::string("-");
            out(Form("%s  %s  %.2f-%.2f  %s  C=%.3f+-%.3f  chi2/ndf=%.1f/%d  worst dR=%.3f y=%.3f+-%.4f pull=%+.1f Neff=%.1f | lev %s | tier %d%s",
                     pass == 2 ? "O" : pass == 0 ? "P" : "S", c.sign.c_str(), c.ptlo, c.pthi, etalab(c).c_str(), c.C, c.eC, c.chi2, (int)c.ndf,
                     w.x, w.y, w.ey, w.pull, w.neff, lev.c_str(), c.tier, c.pulling.empty() ? "" : "  [pull^2>9]"));
        }
    }
    out("## THRESHOLD STUDY (primary + secondary cells): per threshold: npts surviving (fit domain) / low-dR (<0.3) points removed / pulling points removed / leverage point removed / diag. refit C+-eC chi2/ndf");
    for (int pass = 0; pass < 2; ++pass) for (const Cell& c : cells) {
        if (!(pass == 0 ? c.primary : c.secondary)) continue;
        out(Form("%s %s %.2f-%.2f eta %s  C_stored=%.3f+-%.3f  pulling pts: %d  npts_total_fit=%d", pass == 0 ? "P" : "S", c.sign.c_str(), c.ptlo, c.pthi,
                 etalab(c).c_str(), c.C, c.eC, (int)c.pulling.size(), (int)c.pts.size()));
        for (int t = 0; t < 4; ++t) {
            std::string pr;
            for (size_t j = 0; j < c.pulling.size() && j < 8; ++j)
                pr += Form(" [dR %.3f Neff %.1f pull %+.1f %s]", c.pts[c.pulling[j]].x, c.pts[c.pulling[j]].neff, c.pts[c.pulling[j]].pull, c.pull_removed[t][j] ? "REMOVED" : "kept");
            out(Form("    Neff>=%2.0f: surv %2d  lowdR_removed %d  lev_removed %d  refit %s%s", kThr[t], c.nsurv[t], c.nlow_removed[t], (int)c.lev_removed[t],
                     c.rf[t].valid ? Form("C=%.3f+-%.3f chi2/ndf=%.2f (n=%d)", c.rf[t].C, c.rf[t].eC, c.rf[t].chi2ndf, c.rf[t].n) : Form("FAILED/too few points (n=%d)", c.rf[t].n), pr.c_str()));
        }
    }

    // ---- error-model sanity: q = (ey/y) * sqrt(N_eff). For a weighted ratio of ~N_eff effective events q ~ O(1);
    // q << 1 = an error far below the Poisson floor of the effective statistics (degenerate conditional-variance error).
    {
        std::vector<double> qa, qp; int nlow = 0, nall = 0;
        for (const Cell& c : cells) for (size_t i = 0; i < c.pts.size(); ++i) {
            const Pt& p = c.pts[i]; if (!p.used || p.y <= 0. || p.neff <= 0.) continue;
            const double q = p.ey / p.y * std::sqrt(p.neff);
            qa.push_back(q); ++nall; if (q < 0.5) ++nlow;
            if (p.pull * p.pull > 9.) qp.push_back(q);
        }
        std::sort(qa.begin(), qa.end()); std::sort(qp.begin(), qp.end());
        out(Form("## ERROR-MODEL q=(ey/y)*sqrt(Neff): all fitted points n=%d median %.2f, 10th pct %.2f, 90th pct %.2f; fraction q<0.5: %.3f", nall,
                 qa[nall / 2], qa[nall / 10], qa[nall * 9 / 10], (double)nlow / nall));
        if (!qp.empty()) out(Form("## pull^2>9 points: n=%d median q %.2f ; min %.2f ; max %.2f", (int)qp.size(), qp[qp.size() / 2], qp.front(), qp.back()));
        for (const Cell& c : cells) for (int j : c.pulling) {
            const Pt& p = c.pts[j];
            if (!(c.primary || c.secondary)) continue;
            out(Form("   q of pulling pt: %s %.2f-%.2f eta %s dR %.3f Neff %.1f ey/y %.4f q %.2f", c.sign.c_str(), c.ptlo, c.pthi, etalab(c).c_str(), p.x, p.neff, p.ey / p.y, p.ey / p.y * std::sqrt(p.neff)));
        }
    }

    if (draw) {
        int nplot = 0;
        for (int pass = 0; pass < 2; ++pass) {
            int nthis = 0;
            for (Cell& c : cells) {
                if (!(pass == 0 ? c.primary : c.secondary)) continue;
                if (pass == 1 && ++nthis > 14) break;   // secondary: at most 14 (list in the txt is complete)
                const std::string tag = Form("%s_pt%d_eta%d", c.sign.c_str(), c.iy, c.iz);
                TCanvas cv("cv", "", 900, 900);
                TPad p1("p1", "", 0, 0.35, 1, 1), p2("p2", "", 0, 0, 1, 0.35);
                p1.SetBottomMargin(0.02); p1.SetLeftMargin(0.14); p1.SetTopMargin(0.11); p1.SetRightMargin(0.04);
                p2.SetTopMargin(0.02); p2.SetBottomMargin(0.30); p2.SetLeftMargin(0.14); p2.SetRightMargin(0.04); p2.SetLogy();
                p1.Draw(); p2.Draw();
                p1.cd();
                double ymax = 1.3, ymin = 0.;
                for (const Pt& p : c.pts) ymax = std::max(ymax, std::min(2.2, p.y + p.ey));
                TH1* fr = p1.DrawFrame(0., ymin, 1., ymax);
                fr->GetYaxis()->SetTitle("#varepsilon_{#DeltaR}"); fr->GetYaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetLabelSize(0.045); fr->GetXaxis()->SetLabelSize(0);
                TLine l1(0., 1., 1., 1.); l1.SetLineStyle(3); l1.SetLineColor(kGray + 1); l1.Draw();
                c.f->SetRange(0., 1.); c.f->SetLineColor(kRed + 1); c.f->SetLineWidth(2); c.f->Draw("SAME");
                TGraphErrors gu, gx; int ku = 0, kx = 0;
                for (const Pt& p : c.pts) { if (p.used) { gu.SetPoint(ku, p.x, p.y); gu.SetPointError(ku++, 0., p.ey); } }
                for (const Pt& p : c.excl) { gx.SetPoint(kx, p.x, p.y); gx.SetPointError(kx++, 0., p.ey); }
                gu.SetMarkerStyle(20); gu.SetMarkerSize(1.0); gu.Draw("P SAME");
                gx.SetMarkerStyle(24); gx.SetMarkerSize(1.0); gx.SetLineColor(kGray + 2); gx.SetMarkerColor(kGray + 2); if (kx) gx.Draw("P SAME");
                std::vector<TMarker*> ms;
                for (int j : c.pulling) { auto* m = new TMarker(c.pts[j].x, c.pts[j].y, 24); m->SetMarkerSize(2.2); m->SetMarkerColor(kBlue + 1); m->Draw(); ms.push_back(m); }
                TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.040);
                tx.SetTextSize(0.030); tx.DrawLatex(0.16, 0.975, "Fits: 2026-12-03 production (T = 0.4)"); tx.SetTextSize(0.040);
                tx.DrawLatex(0.16, 0.925, Form("Pythia8 pp, %s, %.4g < p_{T}^{pair} < %.4g GeV, %.1f < #eta^{pair} < %.1f", c.sign == "ss" ? "same sign" : "opposite sign", c.ptlo, c.pthi, c.etlo, c.ethi));
                tx.SetTextSize(0.038);
                tx.DrawLatex(0.50, 0.50, Form("C = %.3f #pm %.3f,  #chi^{2}/ndf = %.1f/%d", c.C, c.eC, c.chi2, (int)c.ndf));
                auto* lg = new TLegend(0.50, 0.28, 0.94, 0.47); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034);
                lg->AddEntry(&gu, "fitted points", "pe"); if (kx) lg->AddEntry(&gx, "gated points (N_{eff} < 5)", "pe");
                lg->AddEntry(c.f, "stored fit", "l");
                if (!ms.empty()) lg->AddEntry(ms[0], "|pull| > 3", "p");
                lg->Draw();
                p2.cd();
                double nmax = 10.;
                for (double v : c.bneff) nmax = std::max(nmax, v);
                TH1* fr2 = p2.DrawFrame(0., 0.5, 1., nmax * 3.);
                fr2->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})"); fr2->GetYaxis()->SetTitle("N_{eff} (denominator)");
                fr2->GetXaxis()->SetTitleSize(0.085); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetTitleSize(0.075); fr2->GetYaxis()->SetLabelSize(0.07);
                fr2->GetYaxis()->SetTitleOffset(0.8); fr2->GetXaxis()->SetTitleOffset(1.0);
                const int cols[4] = {kRed + 1, kOrange + 7, kGreen + 2, kBlue + 1};
                std::vector<TLine*> ls; std::vector<TLatex*> lt;
                for (int t = 0; t < 4; ++t) {
                    auto* l = new TLine(0., kThr[t], 1., kThr[t]); l->SetLineStyle(2); l->SetLineColor(cols[t]); l->Draw(); ls.push_back(l);
                    auto* tl = new TLatex(1.005, kThr[t], Form("%.0f", kThr[t])); tl->SetTextSize(0.06); tl->SetTextColor(cols[t]); tl->SetTextFont(42); tl->Draw(); lt.push_back(tl);
                }
                TGraph gn; int kn = 0;
                for (size_t i = 0; i < c.bx.size(); ++i) if (c.bneff[i] > 0.) gn.SetPoint(kn++, c.bx[i], c.bneff[i]);
                gn.SetMarkerStyle(20); gn.SetMarkerSize(0.8); gn.Draw("P SAME");
                for (int j : c.pulling) { auto* m = new TMarker(c.pts[j].x, std::max(c.pts[j].neff, 0.6), 24); m->SetMarkerSize(2.0); m->SetMarkerColor(kBlue + 1); m->Draw(); }
                const std::string fn = kOutDir + (pass == 0 ? "primary_" : "secondary_") + tag + ".png";
                cv.SaveAs(fn.c_str()); ++nplot;
                out("PNG " + fn);
            }
        }
        // summary: stored C vs N_eff of the highest-leverage plateau point, and of the worst-pull point (all accepted cells)
        TGraph gl_p, gw_p, gl_o, gw_o; int a = 0, b = 0, d = 0, e = 0;
        for (const Cell& c : cells) {
            if (c.lev >= 0 && c.worst >= 0) {
                const bool pr = c.primary || c.secondary;
                if (pr) { gl_p.SetPoint(a++, c.pts[c.lev].neff, c.C - 1.); gw_p.SetPoint(b++, c.pts[c.worst].neff, c.C - 1.); }
                else { gl_o.SetPoint(d++, c.pts[c.lev].neff, c.C - 1.); gw_o.SetPoint(e++, c.pts[c.worst].neff, c.C - 1.); }
            }
        }
        TCanvas cs("cs", "", 900, 700); cs.SetLogx(); cs.SetLeftMargin(0.14); cs.SetBottomMargin(0.13);
        TH1* fr = cs.DrawFrame(1., -0.5, 3000., 0.5);
        fr->GetXaxis()->SetTitle("N_{eff} of the highest-leverage plateau point (#DeltaR #geq R_{reach})"); fr->GetYaxis()->SetTitle("C - 1");
        gl_o.SetMarkerStyle(20); gl_o.SetMarkerColor(kGray + 1); gl_o.Draw("P SAME");
        gl_p.SetMarkerStyle(21); gl_p.SetMarkerColor(kRed + 1); gl_p.Draw("P SAME");
        for (int t = 0; t < 4; ++t) { auto* l = new TLine(kThr[t], -0.5, kThr[t], 0.5); l->SetLineStyle(2); l->SetLineColor(kBlue + 1); l->Draw(); }
        TLine l0(1., 0., 3000., 0.); l0.SetLineStyle(3); l0.Draw();
        TLegend lg(0.55, 0.78, 0.92, 0.92); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.035);
        lg.AddEntry(&gl_o, "|C - 1| #leq 0.05", "p"); lg.AddEntry(&gl_p, "|C - 1| > 0.05", "p"); lg.Draw();
        TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.035);
        tx.DrawLatex(0.16, 0.93, "Pythia8 pp, both signs, accepted fits");
        cs.SaveAs((kOutDir + "summary_C_minus_1_vs_leverage_point_Neff.png").c_str());
        out(Form("PNG count (cells): %d", nplot));
    }
    rep.close();
}
