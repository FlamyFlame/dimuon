// =================================================================================================
// plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx
//
// Views of the RECO-BINNED pair reco efficiency eps^reco = N[R](reco; truth anywhere, D11) / N[T](truth) on the canonical
// (pair pT, eta^pair, m_mumu) cells, all truth OS pairs, with the TRUTH-binned eps = N[T and R](truth)
// / N[T](truth) on the same axes overlaid for comparison
// (docs/tracking/pair_reco_eff_bin_by_bin_reco_binned.md §3b).
//
// Every point is a ratio of SUMMED counts over its set of cells (reco_binned_cells.h) -- never a
// projection of a ratio. The single-cell values are cross-checked against the applied product
// (pair_reco_eff_reco_binned_pp24_full.root); the macro THROWS on a mismatch.
//
// Error intervals (68 %, asymmetric, also in the values txt):
//   truth-binned  N[T_S and R]/N[T_S] is a weighted-binomial subset -> Wilson score interval with
//                 N_eff = N_eff[T_S] (same WilsonErr as plot_pp24_fullsim_pair_bin_migration.cxx), finite at 0 and 1.
//   reco-binned   (A+B)/(A+D) is not a binomial fraction (can exceed 1); its linear propagation
//                 (reco_binned_cells.h) equals the binomial normal approximation for B = 0, exceeds it for
//                 B > 0, but vanishes for B = D = 0 (e.g. 1/1 cells). Each side = max(propagated error,
//                 Wilson error at N_eff[T_S] with eps capped at 1), so it is never zero at the boundary.
//   ratio pad     reco-binned / truth-binned = N[R_S] / N[T_S and R] (the N[T_S] cancels) = (1 - c)/(1 - b) with
//                 b = B/N[R_S] (migration in), c = C/N[T_S and R] (migration out), C = N[T_S and R] - A. Each side =
//                 max(linear propagation over the disjoint A, B, C; Wilson intervals of b at N_eff[R_S] and of c at
//                 N_eff[T_S and R] in quadrature), so an empty B or C (no migration seen in few events) is not
//                 error-free. Points beyond the frame are marked by arrows at the frame edge.
//
// Figures (dir .../plots/pp24_reco_effcy_plots/<wp>/signal_region/all_os/reco_binned/):
//   vs_pair_eta/pair_eta_in_pair_pt_bins_<wp>WP.png   (m-integrated)
//   vs_pair_pt/pair_pt_in_pair_eta_bins_<wp>WP.png    (m-integrated)
//   vs_minv/minv_in_pair_pt_bins_<wp>WP.png           (eta^pair-integrated)
//   reco_binned_values_<wp>WP.txt
//   migration_ratio/{pair_eta_in_pair_pt_bins,pair_pt_in_pair_eta_bins,minv_in_pair_pt_bins}_reco_over_truth_<wp>WP.png
//     ratio-only views: eps reco-binned / eps truth-binned (= with / without bin migration) = N[R_S] / N[T_S and R],
//     same cells and errors as the ratio pad; frame 0.9-1.1, widened per panel only where a point leaves it (cap 0.5-1.5,
//     arrows beyond).
//   migration_ratio/pair_pt_in_pair_eta_bins_reco_over_truth_y0p8_1p2_<wp>WP.png
//     same figure with the y frame FIXED to 0.8-1.2 in every panel (points beyond: arrows at the frame edge).
//
// Sample: PlotPairRecoEffRecoBinned(const PairRecoEffSample&, bool tight_WP) is the shared core
// (../pair_reco_eff_sample_cfg.h); the pp24 entry point runs it on "pp_full" with the unchanged paths
// and texts. HIJING overlay per FCal centrality bin: plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx
// (figures under <overlay sample>/plots/reco_eff_pair/<wp>/ctr<lo>_<hi>/reco_binned/).
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx+(true)'    // Tight (nominal)
//   root -l -b -q 'plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx+(false)'   // Medium (WP systematic)
// =================================================================================================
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
#include <TArrow.h>
#include <TAxis.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVirtualPad.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../Utilities/PairRecoEffRecoBinnedEvaluator.h"
#include "reco_binned_cells.h"
#include "../pair_reco_eff_sample_cfg.h"

namespace {

struct Panel {
    std::string label;
    std::vector<CellRatio> pts;   // one per x bin
    std::vector<double> s2TR;     // Sum w^2 of N[T_S and R] per x bin (ratio-pad error)
};
struct Fig {
    std::string path, xtitle, extra;
    std::vector<double> xedges;
    bool logx = false;
    std::vector<Panel> panels;
};

std::string PtLabel(const std::vector<double>& e, int i)
{ return Form("%.4g < p_{T}^{pair} < %.4g GeV", e[i], e[i + 1]); }
std::string EtaLabel(const std::vector<double>& e, int j)
{ return Form("%.1f < #eta^{pair} < %.1f", e[j], e[j + 1]); }
std::string Ascii(std::string s)
{
    const std::vector<std::pair<std::string, std::string>> rep = {
        {"#eta^{pair}", "eta_pair"}, {"p_{T}^{pair}", "pT_pair"}, {"m_{#mu#mu}", "m_mumu"}};
    for (const auto& r : rep)
        for (size_t p; (p = s.find(r.first)) != std::string::npos;) s.replace(p, r.first.size(), r.second);
    return s;
}

// 68 % Wilson score interval for a fraction r with N_eff = n: {lower error, upper error}. Identical to
// WilsonErr in ../bin_migration/plot_pp24_fullsim_pair_bin_migration.cxx (keep the two in sync).
std::pair<double, double> WilsonErr(double r, double n)
{
    if (n <= 0) return {0.0, 0.0};
    const double z2 = 1.0, den = 1.0 + z2 / n;
    const double c = (r + z2 / (2 * n)) / den;
    const double h = std::sqrt(z2) / den * std::sqrt(std::max(0.0, r * (1 - r) / n + z2 / (4 * n * n)));
    return {std::max(0.0, r - (c - h)), std::max(0.0, (c + h) - r)};
}
// {lower, upper} error of series s (0 reco-binned, 1 truth-binned); see the header comment.
std::pair<double, double> AsymErr(const CellRatio& r, int s)
{
    if (s == 1) return WilsonErr(r.eps_truth, r.NeffT());
    const auto w = WilsonErr(std::min(r.eps, 1.0), r.NeffT());
    return {std::max(r.err, w.first), std::max(r.err, w.second)};
}
double S2TR(const MigrationCells& C, const std::vector<int>& cells)
{
    double s = 0;
    for (int k : cells) s += std::pow(C.TR->GetBinError(k + 1), 2);
    return s;
}
// reco-binned / truth-binned = N[R_S] / N[T_S and R]; {value, lower, upper error, defined}; see the header comment.
struct RatioPt { double v = 0, elo = 0, ehi = 0; bool ok = false; };
RatioPt RecoOverTruth(const CellRatio& r, double s2TR)
{
    RatioPt q;
    if (r.nTR <= 0 || r.nR <= 0) return q;
    const double A = r.nA, B = r.nR - r.nA, Cc = r.nTR - r.nA, den = A + Cc;
    const double s2B = std::max(0.0, r.s2R - r.s2A), s2C = std::max(0.0, s2TR - r.s2A);
    const double dA = (Cc - B) / (den * den), dB = 1.0 / den, dC = -(A + B) / (den * den);
    q.v = r.nR / r.nTR;
    const double elin = std::sqrt(dA * dA * r.s2A + dB * dB * s2B + dC * dC * s2C);
    // r = (1 - c)/(1 - b): r rises with b and falls with c
    const double b = B / r.nR, c = Cc / r.nTR;
    const auto wb = WilsonErr(b, s2B + r.s2A > 0 ? r.nR * r.nR / r.s2R : 0.);
    const auto wc = WilsonErr(c, s2TR > 0 ? r.nTR * r.nTR / s2TR : 0.);
    const double ew_hi = (b < 1 && c < 1) ? q.v * std::hypot(wb.second / (1 - b), wc.first / (1 - c)) : 0.;
    const double ew_lo = (b < 1 && c < 1) ? q.v * std::hypot(wb.first / (1 - b), wc.second / (1 - c)) : 0.;
    q.elo = std::max(elin, ew_lo);
    q.ehi = std::max(elin, ew_hi);
    q.ok = true;
    return q;
}

// x position of series s (0 reco-binned, 1 truth-binned) inside bin b: offset +-12 % of the bin
// width (multiplicative on log x) so the two error bars do not hide each other.
double XPos(const Fig& F, int b, int s)
{
    const double lo = F.xedges[b], hi = F.xedges[b + 1], f = (s == 0) ? 0.38 : 0.62;
    return F.logx ? std::exp(std::log(lo) + f * (std::log(hi) - std::log(lo))) : lo + f * (hi - lo);
}

void Draw(const Fig& F, const std::string& header, const std::string& wp_text)
{
    const int np = F.panels.size();
    const int ncol = (np <= 3) ? np : (int)std::ceil(std::sqrt((double)np));   // ncols >= nrows
    const int nrow = (int)std::ceil((double)np / ncol);
    const int hstrip = 150, hpanel = 450;
    const double fsplit = 0.30;   // ratio-pad fraction of each panel
    const double rlo = 0.5, rhi = 1.5;
    TCanvas c("c_fig", "", 430 * ncol, hpanel * nrow + hstrip);
    const double fh = (double)hstrip / ((double)hpanel * nrow + hstrip);
    TPad* head = new TPad("head", "", 0.0, 1.0 - fh, 1.0, 1.0);
    TPad* body = new TPad("body", "", 0.0, 0.0, 1.0, 1.0 - fh);
    head->SetFillStyle(0); body->SetFillStyle(0);
    head->Draw(); body->Draw();

    // graphs first (legend needs them)
    std::vector<std::vector<TGraphAsymmErrors*>> g(np, std::vector<TGraphAsymmErrors*>(2, nullptr));
    double ymax = 1.1;
    for (int p = 0; p < np; ++p)
        for (int s = 0; s < 2; ++s) {
            auto* gr = new TGraphAsymmErrors();
            for (size_t b = 0; b < F.panels[p].pts.size(); ++b) {
                const CellRatio& r = F.panels[p].pts[b];
                const bool ok = (s == 0) ? r.measured : r.truth_measured;
                if (!ok) continue;
                const double v = (s == 0) ? r.eps : r.eps_truth;
                const auto [elo, ehi] = AsymErr(r, s);
                const int n = gr->GetN();
                gr->SetPoint(n, XPos(F, b, s), v);
                gr->SetPointError(n, 0.0, 0.0, elo, ehi);
                ymax = std::max(ymax, 1.08 * (v + ehi));
            }
            gr->SetMarkerStyle(s == 0 ? 20 : 24);
            gr->SetMarkerColor(s == 0 ? kBlack : kRed + 1);
            gr->SetLineColor(s == 0 ? kBlack : kRed + 1);
            gr->SetLineWidth(2);
            gr->SetMarkerSize(1.1);
            g[p][s] = gr;
        }

    head->cd();
    {
        const double sz = (ncol <= 2 ? 0.20 : 0.24) * 110.0 / hstrip;
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(sz);
        double y = 0.80;
        t.DrawLatex(0.02, y, header.c_str());
        t.SetTextAlign(31); t.DrawLatex(0.98, y, wp_text.c_str()); t.SetTextAlign(11);
        y -= 1.35 * sz;
        t.DrawLatex(0.02, y, "All opposite-sign pairs, truth signal region; N_{reco} incl. detector-gap cuts");
        y -= 1.35 * sz;
        t.DrawLatex(0.02, y, F.extra.c_str());
        TLegend* leg = new TLegend(0.02, 0.04, 0.98, y - 0.5 * sz);
        leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(sz);
        leg->AddEntry(g[0][0], "reco-binned: N_{reco}(reco bin) / N_{gen}(truth bin)", "lp");
        leg->AddEntry(g[0][1], "truth-binned: N_{reco}(truth bin) / N_{gen}(truth bin)", "lp");
        leg->Draw();
    }
    body->cd();
    body->Divide(ncol, nrow);
    for (int p = 0; p < np; ++p) {
        body->cd(p + 1);
        TVirtualPad* cell = gPad;
        TPad* top = new TPad(Form("top%d", p), "", 0.0, fsplit, 1.0, 1.0);
        TPad* bot = new TPad(Form("bot%d", p), "", 0.0, 0.0, 1.0, fsplit);
        top->SetLeftMargin(0.14); top->SetRightMargin(0.04); top->SetTopMargin(0.12); top->SetBottomMargin(0.02);
        bot->SetLeftMargin(0.14); bot->SetRightMargin(0.04); bot->SetTopMargin(0.04); bot->SetBottomMargin(0.36);
        for (TPad* q : {top, bot}) { q->SetTicks(1, 1); q->SetLogx(F.logx); q->SetFillStyle(0); }
        top->Draw(); bot->Draw();

        top->cd();
        const double ts = 0.052 / (1.0 - fsplit) * 0.75;   // text size of the former single pad, rescaled
        auto* fr = new TH1D(Form("fr%d", p), "", (int)F.xedges.size() - 1, F.xedges.data());
        fr->SetDirectory(nullptr); fr->SetStats(0);
        fr->GetXaxis()->SetLabelSize(0); fr->GetXaxis()->SetTitleSize(0);
        fr->GetYaxis()->SetTitle("#varepsilon_{reco}^{pair}");
        fr->GetYaxis()->SetRangeUser(0.0, ymax);
        fr->GetYaxis()->SetTitleSize(ts); fr->GetYaxis()->SetLabelSize(0.85 * ts); fr->GetYaxis()->SetTitleOffset(1.2);
        fr->Draw("AXIS");
        TLine* one = new TLine(F.xedges.front(), 1.0, F.xedges.back(), 1.0);
        one->SetLineStyle(2); one->SetLineColor(kGray + 1); one->Draw();
        g[p][1]->Draw("P SAME");
        g[p][0]->Draw("P SAME");
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(ts);
        t.DrawLatex(0.17, 0.905, F.panels[p].label.c_str());

        bot->cd();
        const double bs = ts * (1.0 - fsplit) / fsplit;   // same absolute size as the top pad
        auto* fb = new TH1D(Form("fb%d", p), "", (int)F.xedges.size() - 1, F.xedges.data());
        fb->SetDirectory(nullptr); fb->SetStats(0);
        fb->GetYaxis()->SetRangeUser(rlo, rhi);
        fb->GetYaxis()->SetNdivisions(504);
        fb->GetYaxis()->SetTitle("reco / truth");
        fb->GetYaxis()->SetTitleSize(bs); fb->GetYaxis()->SetLabelSize(0.85 * bs);
        fb->GetYaxis()->SetTitleOffset(1.2 * fsplit / (1.0 - fsplit));
        fb->GetXaxis()->SetTitle(F.xtitle.c_str());
        fb->GetXaxis()->SetTitleSize(bs); fb->GetXaxis()->SetLabelSize(0.85 * bs); fb->GetXaxis()->SetTitleOffset(1.0);
        fb->GetXaxis()->SetNoExponent(); fb->GetXaxis()->SetMoreLogLabels(F.logx);
        fb->GetXaxis()->SetTickLength(0.03 * (1.0 - fsplit) / fsplit);
        fb->Draw("AXIS");
        TLine* l1 = new TLine(F.xedges.front(), 1.0, F.xedges.back(), 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray + 1); l1->Draw();
        auto* gratio = new TGraphAsymmErrors();
        for (size_t b = 0; b < F.panels[p].pts.size(); ++b) {
            const CellRatio& r = F.panels[p].pts[b];
            if (!r.truth_measured || (r.nR <= 0 && r.nTR <= 0)) continue;   // no pair reconstructed: nothing to compare
            const RatioPt q = RecoOverTruth(r, F.panels[p].s2TR[b]);
            const double x = F.logx ? std::sqrt(F.xedges[b] * F.xedges[b + 1]) : 0.5 * (F.xedges[b] + F.xedges[b + 1]);
            if (q.ok && q.v >= rlo && q.v <= rhi) {
                const int n = gratio->GetN();
                gratio->SetPoint(n, x, q.v);
                gratio->SetPointError(n, 0.0, 0.0, q.elo, q.ehi);
            } else {   // off-scale (or N[T_S and R] = 0): arrow at the frame edge, pointing out
                const bool up = !q.ok || q.v > rhi;
                const double y0 = up ? rhi - 0.40 * (rhi - rlo) : rlo + 0.40 * (rhi - rlo);
                const double y1 = up ? rhi - 0.03 * (rhi - rlo) : rlo + 0.03 * (rhi - rlo);
                auto* ar = new TArrow(x, y0, x, y1, 0.03, "|>");
                ar->SetLineColor(kBlack); ar->SetFillColor(kBlack); ar->SetLineWidth(2);
                ar->Draw();
            }
        }
        gratio->SetMarkerStyle(20); gratio->SetMarkerSize(0.9);
        gratio->SetMarkerColor(kBlack); gratio->SetLineColor(kBlack); gratio->SetLineWidth(2);
        if (gratio->GetN() > 0) gratio->Draw("P SAME");
        cell->cd();
    }
    gSystem->mkdir(gSystem->DirName(F.path.c_str()), kTRUE);
    c.SaveAs(F.path.c_str());
}

// Ratio-only figure of F (same panels/cells as the ratio pad of Draw), saved to path. fixed_lo < fixed_hi: y frame
// fixed to [fixed_lo, fixed_hi] in every panel instead of the per-panel widening.
void DrawRatio(const Fig& F, const std::string& path, const std::string& header, const std::string& wp_text,
               double fixed_lo = 0, double fixed_hi = 0)
{
    const int np = F.panels.size();
    const int ncol = (np <= 3) ? np : (int)std::ceil(std::sqrt((double)np));
    const int nrow = (int)std::ceil((double)np / ncol);
    const int hstrip = 150, hpanel = 380;
    const double cap_lo = 0.5, cap_hi = 1.5;
    TCanvas c("c_ratio", "", 430 * ncol, hpanel * nrow + hstrip);
    const double fh = (double)hstrip / ((double)hpanel * nrow + hstrip);
    TPad* head = new TPad("head", "", 0.0, 1.0 - fh, 1.0, 1.0);
    TPad* body = new TPad("body", "", 0.0, 0.0, 1.0, 1.0 - fh);
    head->SetFillStyle(0); body->SetFillStyle(0);
    head->Draw(); body->Draw();

    head->cd();
    const double sz = (ncol <= 2 ? 0.20 : 0.24) * 110.0 / hstrip;
    {
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(sz);
        double y = 0.80;
        t.DrawLatex(0.02, y, header.c_str());
        t.SetTextAlign(31); t.DrawLatex(0.98, y, wp_text.c_str()); t.SetTextAlign(11);
        y -= 1.35 * sz;
        t.DrawLatex(0.02, y, "All opposite-sign pairs, truth signal region; N_{reco} incl. detector-gap cuts");
        y -= 1.35 * sz;
        t.DrawLatex(0.02, y, F.extra.c_str());
        y -= 1.35 * sz;
        t.DrawLatex(0.02, y, "#varepsilon_{reco-binned} / #varepsilon_{truth-binned} = N_{reco}(reco bin) / N_{reco}(truth bin)");
    }
    body->cd();
    body->Divide(ncol, nrow);
    for (int p = 0; p < np; ++p) {
        body->cd(p + 1);
        gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.15);
        gPad->SetTicks(1, 1); gPad->SetLogx(F.logx);
        struct Pt { double x, v, elo, ehi; bool ok; };
        std::vector<Pt> pts;
        double lo = 0.9, hi = 1.1;
        for (size_t b = 0; b < F.panels[p].pts.size(); ++b) {
            const CellRatio& r = F.panels[p].pts[b];
            if (!r.truth_measured || (r.nR <= 0 && r.nTR <= 0)) continue;   // no pair reconstructed: nothing to compare
            const RatioPt q = RecoOverTruth(r, F.panels[p].s2TR[b]);
            const double x = F.logx ? std::sqrt(F.xedges[b] * F.xedges[b + 1]) : 0.5 * (F.xedges[b] + F.xedges[b + 1]);
            pts.push_back({x, q.v, q.elo, q.ehi, q.ok});
            if (q.ok) { lo = std::min(lo, q.v - q.elo); hi = std::max(hi, q.v + q.ehi); }
        }
        // widen only where needed, with 10 % headroom of the span, capped
        const double pad = 0.1 * (hi - lo);
        const bool fixed = fixed_lo < fixed_hi;
        const double rlo = fixed ? fixed_lo : (lo < 0.9) ? std::max(cap_lo, lo - pad) : 0.9;
        const double rhi = fixed ? fixed_hi : (hi > 1.1) ? std::min(cap_hi, hi + pad) : 1.1;
        auto* fr = new TH1D(Form("frr%d", p), "", (int)F.xedges.size() - 1, F.xedges.data());
        fr->SetDirectory(nullptr); fr->SetStats(0);
        fr->GetYaxis()->SetRangeUser(rlo, rhi);
        fr->GetYaxis()->SetTitle("#varepsilon_{reco-binned} / #varepsilon_{truth-binned}");
        fr->GetXaxis()->SetTitle(F.xtitle.c_str());
        for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetTitleSize(0.050); a->SetLabelSize(0.045); }
        fr->GetYaxis()->SetTitleOffset(1.55); fr->GetXaxis()->SetTitleOffset(1.2);
        fr->GetYaxis()->SetNdivisions(505);
        fr->GetXaxis()->SetNoExponent(); fr->GetXaxis()->SetMoreLogLabels(F.logx);
        fr->Draw("AXIS");
        TLine* l1 = new TLine(F.xedges.front(), 1.0, F.xedges.back(), 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray + 1); l1->Draw();
        auto* g = new TGraphAsymmErrors();
        for (const Pt& q : pts) {
            if (q.ok && q.v >= rlo && q.v <= rhi) {
                const int n = g->GetN();
                g->SetPoint(n, q.x, q.v);
                g->SetPointError(n, 0.0, 0.0, q.elo, q.ehi);
            } else {   // off-scale (or N[T_S and R] = 0): arrow at the frame edge, pointing out
                const bool up = !q.ok || q.v > rhi;
                const double y0 = up ? rhi - 0.30 * (rhi - rlo) : rlo + 0.30 * (rhi - rlo);
                const double y1 = up ? rhi - 0.02 * (rhi - rlo) : rlo + 0.02 * (rhi - rlo);
                auto* ar = new TArrow(q.x, y0, q.x, y1, 0.02, "|>");
                ar->SetLineColor(kBlack); ar->SetFillColor(kBlack); ar->SetLineWidth(2);
                ar->Draw();
            }
        }
        g->SetMarkerStyle(20); g->SetMarkerSize(1.0);
        g->SetMarkerColor(kBlack); g->SetLineColor(kBlack); g->SetLineWidth(2);
        if (g->GetN() > 0) g->Draw("P SAME");
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.050);
        t.DrawLatex(0.19, 0.925, F.panels[p].label.c_str());
    }
    gSystem->mkdir(gSystem->DirName(path.c_str()), kTRUE);
    c.SaveAs(path.c_str());
}

void Table(std::ofstream& tab, const Fig& F)
{
    tab << "\n### " << gSystem->BaseName(F.path.c_str()) << "  (x = " << Ascii(F.xtitle) << "; " << Ascii(F.extra) << ")\n";
    for (const auto& P : F.panels) {
        tab << "  [" << Ascii(P.label) << "]\n";
        for (size_t b = 0; b < P.pts.size(); ++b) {
            const CellRatio& r = P.pts[b];
            const auto er = AsymErr(r, 0), et = AsymErr(r, 1);
            const RatioPt q = RecoOverTruth(r, P.s2TR[b]);
            const std::string sr = r.measured ? std::string(Form("%.4f -%.4f +%.4f", r.eps, er.first, er.second)) : std::string("-");
            const std::string st = r.truth_measured ? std::string(Form("%.4f -%.4f +%.4f", r.eps_truth, et.first, et.second)) : std::string("-");
            const std::string sq = q.ok ? std::string(Form("%.4f -%.4f +%.4f", q.v, q.elo, q.ehi)) : std::string("-");
            tab << Form("    [%g,%g]  reco-binned ", F.xedges[b], F.xedges[b + 1]) << sr << "   truth-binned " << st
                << "   reco/truth " << sq
                << Form("   N[R]=%.4g N[TR]=%.4g N[T]=%.4g A=%.4g Neff[T]=%.0f\n", r.nR, r.nTR, r.nT, r.nA, r.NeffT());
        }
    }
}

}  // namespace

void PlotPairRecoEffRecoBinned(const PairRecoEffSample& S, bool tight_WP)
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    using EV = PairRecoEffRecoBinnedEvaluator;
    const std::vector<double> ept = S.pt_edges, eeta = EV::EtaEdges(), em = EV::MinvEdges();   // sample's pT axis
    const int npt = ept.size() - 1, neta = eeta.size() - 1, nm = em.size() - 1;
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string wp_text = tight_WP ? "Tight muons" : "Medium muons";
    const std::string header = S.text_reco_binned;

    const std::string mig_path = S.MigrationFile();
    const std::string prod_path = S.RecoBinnedFile();
    const std::string outdir = S.PlotDir(wp, "reco_binned");

    std::unique_ptr<TFile> fm(TFile::Open(mig_path.c_str(), "READ"));
    if (!fm || fm->IsZombie()) throw std::runtime_error("cannot open " + mig_path);
    const MigrationCells C = LoadMigrationCells(fm.get(), wp, npt, neta, nm);

    // Cross-check against the applied product (marker, axes, every cell).
    PairRecoEffRecoBinnedEvaluator ev;
    ev.Load(prod_path, tight_WP);
    if (ev.pt_binning != S.pt_binning_name)
        throw std::runtime_error("product pT binning '" + ev.pt_binning + "' != sample's '" + S.pt_binning_name + "'");
    if (S.is_overlay) {   // migration file and product must both be the SAME centrality bin
        const std::string want = Form("%s %d-%d %%", S.ctr_kind.c_str(), S.ctr_lo, S.ctr_hi);
        std::unique_ptr<TFile> fp(TFile::Open(prod_path.c_str(), "READ"));
        if (!fp || fp->IsZombie()) throw std::runtime_error("cannot open product " + prod_path);
        for (TFile* f : {fm.get(), fp.get()}) {
            auto* tc = dynamic_cast<TNamed*>(f->Get("centrality"));
            if (!tc || std::string(tc->GetTitle()).rfind(want, 0) != 0)
                throw std::runtime_error(std::string(f->GetName()) + ": centrality TNamed missing/different, expected '"
                                         + want + "'");
        }
    }
    double maxdiff = 0;
    for (int i = 0; i < npt; ++i) for (int j = 0; j < neta; ++j) {
        for (int k = 0; k < nm; ++k) {
            const CellRatio r = RatioOverCells(C, {C.Cell(i, j, k)});
            maxdiff = std::max(maxdiff, std::fabs((r.measured ? r.eps : 0.) - ev.h_eff->GetBinContent(i + 1, j + 1, k + 1)));
        }
        const CellRatio r2 = RatioOverCells(C, CellsIn(C, i, i, j, j, 0, nm - 1));
        maxdiff = std::max(maxdiff, std::fabs((r2.measured ? r2.eps : 0.) - ev.h_eff2d->GetBinContent(i + 1, j + 1)));
    }
    if (maxdiff > 1e-9) throw std::runtime_error("plotter cells differ from the product by " + std::to_string(maxdiff));
    std::cout << "[check] plotted cells == product (max |diff| " << maxdiff << ")\n";

    std::vector<Fig> figs;
    {
        Fig F; F.path = outdir + "vs_pair_eta/pair_eta_in_pair_pt_bins_" + wp + "WP.png";
        F.xtitle = "#eta^{pair}"; F.xedges = eeta;
        F.extra = Form("%g < m_{#mu#mu} < %g GeV (integrated)", em.front(), em.back());
        for (int i = 0; i < npt; ++i) {
            Panel P; P.label = PtLabel(ept, i);
            for (int j = 0; j < neta; ++j) {
                const std::vector<int> cs = CellsIn(C, i, i, j, j, 0, nm - 1);
                P.pts.push_back(RatioOverCells(C, cs)); P.s2TR.push_back(S2TR(C, cs));
            }
            F.panels.push_back(P);
        }
        figs.push_back(F);
    }
    {
        Fig F; F.path = outdir + "vs_pair_pt/pair_pt_in_pair_eta_bins_" + wp + "WP.png";
        F.xtitle = "p_{T}^{pair} [GeV]"; F.xedges = ept; F.logx = true;
        F.extra = Form("%g < m_{#mu#mu} < %g GeV (integrated)", em.front(), em.back());
        for (int j = 0; j < neta; ++j) {
            Panel P; P.label = EtaLabel(eeta, j);
            for (int i = 0; i < npt; ++i) {
                const std::vector<int> cs = CellsIn(C, i, i, j, j, 0, nm - 1);
                P.pts.push_back(RatioOverCells(C, cs)); P.s2TR.push_back(S2TR(C, cs));
            }
            F.panels.push_back(P);
        }
        figs.push_back(F);
    }
    {
        Fig F; F.path = outdir + "vs_minv/minv_in_pair_pt_bins_" + wp + "WP.png";
        F.xtitle = "m_{#mu#mu} [GeV]"; F.xedges = em;
        F.extra = Form("%.1f < #eta^{pair} < %.1f (integrated)", eeta.front(), eeta.back());
        for (int i = 0; i < npt; ++i) {
            Panel P; P.label = PtLabel(ept, i);
            for (int k = 0; k < nm; ++k) {
                const std::vector<int> cs = CellsIn(C, i, i, 0, neta - 1, k, k);
                P.pts.push_back(RatioOverCells(C, cs)); P.s2TR.push_back(S2TR(C, cs));
            }
            F.panels.push_back(P);
        }
        figs.push_back(F);
    }

    gSystem->mkdir(outdir.c_str(), kTRUE);
    std::ofstream tab(outdir + "reco_binned_values_" + wp + "WP.txt");
    std::vector<int> all;
    for (int c = 0; c < npt * neta * nm; ++c) all.push_back(c);
    const CellRatio ri = RatioOverCells(C, all);
    int n_gt1 = 0;
    for (int c : all) { const CellRatio r = RatioOverCells(C, {c}); if (r.measured && r.eps > 1) ++n_gt1; }
    tab << "Reco-binned pair reco efficiency eps^reco_S = N[R_S](reco; truth anywhere, D11) / N[T_S](truth) (" << S.text_table << ", " << wp_text
        << ", all truth OS pairs), ratio of summed counts over each cell set S; truth-binned eps = N[T_S and R](truth)/N[T_S].\n"
        << "Errors: value -lower +upper (68 %); truth-binned = Wilson score with N_eff[T]; reco-binned = per side max(linear "
           "propagation, Wilson at N_eff[T] with eps capped at 1); reco/truth = N[R]/N[TR], per side max(linear propagation, Wilson of the migration-in/out fractions).\n"
        << "Input " << mig_path << "\nProduct " << prod_path << "\n"
        << Form("Inclusive: reco-binned %.5f -%.5f +%.5f, truth-binned %.5f -%.5f +%.5f (N[R]=%.5g, N[T]=%.5g, A=%.5g)\n",
                ri.eps, AsymErr(ri, 0).first, AsymErr(ri, 0).second, ri.eps_truth, AsymErr(ri, 1).first,
                AsymErr(ri, 1).second, ri.nR, ri.nT, ri.nA)
        << "3D cells with eps^reco > 1 (not capped): " << n_gt1 << "\n";
    for (const auto& F : figs) {
        Draw(F, header, wp_text);
        Table(tab, F);
        std::string base = gSystem->BaseName(F.path.c_str());
        base.replace(base.rfind("_" + wp + "WP.png"), std::string::npos, "_reco_over_truth_" + wp + "WP.png");
        DrawRatio(F, outdir + "migration_ratio/" + base, header, wp_text);
        if (base.rfind("pair_pt_in_pair_eta_bins", 0) == 0) {   // fixed-range variant (user 2026-10-27)
            base.replace(base.rfind("_" + wp + "WP.png"), std::string::npos, "_y0p8_1p2_" + wp + "WP.png");
            DrawRatio(F, outdir + "migration_ratio/" + base, header, wp_text, 0.8, 1.2);
        }
    }
    tab.close();
    std::cout << "[done] " << figs.size() << " figures -> " << outdir << std::endl;
}

void plot_pp24_fullsim_pair_reco_eff_reco_binned(bool tight_WP = true)
{
    PlotPairRecoEffRecoBinned(GetPairRecoEffSample("pp_full"), tight_WP);
}
