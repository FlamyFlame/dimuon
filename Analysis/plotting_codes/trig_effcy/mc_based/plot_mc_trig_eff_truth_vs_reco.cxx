// =================================================================================================
// plot_mc_trig_eff_truth_vs_reco.cxx -- pp24 MC 2mu4 trigger efficiency: TRUTH-binned vs
// RECO-binned, overlaid in every subplot (docs/tracking/mc_trigeff_truth_binned.md).
//
// Reads the products of BOTH binning spaces (MCTrigEffBinningSpace.h): every path is resolved
// inside a ScopedSpace and every file's stamp is checked against the space it was opened for, so a
// series can never be drawn from the other space's file. Nothing is recomputed: the points, fits and
// closure ratios are the producers' own objects.
//
// Figures (all Tight, pp_full) under plots/pp_trigger_efficiency/mc_based_truth_binned/:
//   step1_singles/step1_eff_pt_in_q_eta_bins_<muplus|muminus>.png  eps_MC vs pT per q*eta bin (coarse q*eta only;
//                     0.1 q*eta: split PNGs by plot_mu4_singles_qeta_split.cxx PlotA, doc D38)
//   step3_dr_fit/<expo|polyu_fixedRp>/step3_dr_fit_pairpt_<lo>_<hi>.png
//                     2 x 3: opposite sign (top) / same sign (bottom) x the 3 |eta^pair| groups
//   single_value_pair_eff/single_value_pair_eff_os_sig.png  eps^pair, top 3 pair-pT bins
//   closure/closure_pair_pt_{all_opposite_sign,single_b_signal_cuts}.png   C vs pair pT, 9 eta panels
//   closure/closure_pair_eta_{all_opposite_sign,single_b_signal_cuts}.png  C vs eta^pair, pT panels
//   closure/closure_minv_single_b_signal_cuts.png                          C vs m, pT panels
// Usage: root -l -b -q 'plot_mc_trig_eff_truth_vs_reco.cxx+()'
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_ratio.h"   // SetConditionalRatioErrors: THE conditional-error implementation
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../../Utilities/MCTrigEffBinningSpace.h"
#include "../../../Utilities/MCTrigEffPairPtBinning.h"
#include "../../../Utilities/PairTrigEffEvaluator.h"
#include "../../../Utilities/proj_range_to_suffix.cxx"
#include "../../../Utilities/Mu4FineQEta.h"

namespace TvR {

const bool kTight = true;
const char* kSample = "pp_full";
const char* kMode = "nocorr";   // 8 pair pT x 3 |eta^pair|, no plateau correction (the truth-binned chain has this grouping only; the crossx applies nocorr_9eta since D50)

struct Space {
    bool truth;
    std::string name;            // legend text
    Color_t col;
    Style_t mk;
    Style_t ls;                  // fit line style
};
const Space kReco  = {false, "reco-binned",  kBlack,   20, 1};
const Space kTruth = {true,  "truth-binned", kRed + 1, 24, 2};

// Open a product of `sp`: the path is resolved and the stamp checked INSIDE that space.
template <class PathFn>
TFile* OpenIn(const Space& sp, PathFn path_fn, std::string* path_out = nullptr)
{
    MCTrigEffBinning::ScopedSpace scope(sp.truth);
    const std::string p = path_fn();
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: cannot open " + p);
    MCTrigEffBinning::CheckStamp(f, "plot_mc_trig_eff_truth_vs_reco (" + sp.name + ")");
    if (path_out) *path_out = p;
    std::cout << "  " << sp.name << ": " << p << std::endl;
    return f;
}

template <class T>
T* Get(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: missing '" + n + "' in " + f->GetName());
    return o;
}

void Style(TAttMarker* m, TAttLine* l, const Space& sp)
{
    m->SetMarkerColor(sp.col); m->SetMarkerStyle(sp.mk); m->SetMarkerSize(1.0);
    l->SetLineColor(sp.col);
}

// `scale` = text size relative to a ~1000 px tall canvas; `hd` = header height (NDC).
void Headline(const std::string& l1, const std::string& l2, const std::string& l3 = "",
              double scale = 1.0, double hd = 0.0)
{
    TLatex t; t.SetNDC(); t.SetTextFont(42);
    const double dy = hd > 0 ? hd / 4.2 : 0.035;
    t.SetTextSize(0.026 * scale); t.DrawLatex(0.02, 1.0 - 0.9 * dy, l1.c_str());
    t.SetTextSize(0.021 * scale); t.DrawLatex(0.02, 1.0 - 1.95 * dy, l2.c_str());
    if (!l3.empty()) t.DrawLatex(0.02, 1.0 - 2.9 * dy, l3.c_str());
}

// Pads of an nrow x ncol grid below a header strip of height `head` (NDC of the canvas).
TPad* GridPad(TCanvas& c, int ip, int nrow, int ncol, double head, const std::string& tag)
{
    c.cd();
    const int col = ip % ncol, row = ip / ncol;
    const double x1 = col / (double)ncol, x2 = (col + 1) / (double)ncol;
    const double y2 = 1.0 - head - row * (1.0 - head) / nrow;
    const double y1 = std::max(0.0, 1.0 - head - (row + 1) * (1.0 - head) / nrow);
    auto* p = new TPad(Form("p_%s_%d", tag.c_str(), ip), "", x1, y1, x2, y2);
    p->SetLeftMargin(0.16); p->SetRightMargin(0.03); p->SetTopMargin(0.14); p->SetBottomMargin(0.15);
    p->SetTicks(1, 1);
    p->Draw(); p->cd();
    return p;
}

TH1F* Frame(TPad* p, double xlo, double xhi, double ylo, double yhi, const char* xt, const char* yt)
{
    TH1F* fr = p->DrawFrame(xlo, ylo, xhi, yhi);
    fr->GetXaxis()->SetTitle(xt); fr->GetYaxis()->SetTitle(yt);
    fr->GetXaxis()->SetTitleSize(0.060); fr->GetYaxis()->SetTitleSize(0.060);
    fr->GetXaxis()->SetLabelSize(0.050); fr->GetYaxis()->SetLabelSize(0.050);
    fr->GetXaxis()->SetTitleOffset(1.05); fr->GetYaxis()->SetTitleOffset(1.25);
    return fr;
}

void UnitLine(double xlo, double xhi)
{
    auto* l = new TLine(xlo, 1.0, xhi, 1.0);
    l->SetLineStyle(3); l->SetLineColor(kGray + 2); l->Draw();
}

void PanelLabel(const std::string& s, double x = 0.17, double y = 0.985)
{
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.058); t.SetTextAlign(13);
    t.DrawLatex(x, y, s.c_str());
}

std::string RangeText(double lo, double hi, const char* var, const char* unit = "")
{
    return Form("%.3g < %s < %.3g%s", lo, var, hi, unit);
}

// Excluded MC points (Mu4FineQEta MC mis-simulation exclusion): blue open markers, never fitted. The fit files
// carry them beside the fitted graph as <name>_excluded (only when non-empty); absent = nothing drawn.
const Color_t kExclColor = kBlue + 1;
const char* kLegExcl = "excluded: MC mis-simulation (not fitted)";
TGraphAsymmErrors* ExclOf(TFile* f, const std::string& gname)
{
    auto* g = dynamic_cast<TGraphAsymmErrors*>(f->Get((gname + Mu4FineQEta::ExcludedSuffix()).c_str()));
    if (!g || g->GetN() == 0) return nullptr;
    auto* c = (TGraphAsymmErrors*)g->Clone(); c->GetListOfFunctions()->Clear();
    return c;
}

// =============================================================================== Step 1
void PlotStep1(const std::string& outdir, const std::string& head)
{
    std::cout << "\n=== Step 1: single-muon mu4 efficiency ===" << std::endl;
    TFile* fr = OpenIn(kReco,  [] { return DrCorrSinglesFitFile(GetDrCorrSample(kSample, kTight), kTight); });
    TFile* ft = OpenIn(kTruth, [] { return DrCorrSinglesFitFile(GetDrCorrSample(kSample, kTight), kTight); });
    // the q*eta bins of the fits; both spaces must share them
    if (Mu4FineQEta::IsStamped(fr) != Mu4FineQEta::IsStamped(ft))
        throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: reco and truth singles have different q*eta bins");
    // 0.1 q*eta: no 44-panel figure (user 2026-11-11, doc D38). The truth-vs-reco points are the split PNGs of
    // plot_mu4_singles_qeta_split.cxx PlotA (this tree's step1_singles/), each space's fit its PlotC split PNGs.
    if (Mu4FineQEta::IsStamped(fr)) {
        std::cout << "  0.1 q*eta singles: split PNGs only (plot_mu4_singles_qeta_split.cxx PlotA/PlotC), no 44-panel figure" << std::endl;
        return;
    }
    const auto& qr = Mu4FineQEta::RangesOf(fr);
    const int np = (int)qr.size();
    const int ncol = (int)std::ceil(std::sqrt((double)np));
    const int nrow = (int)std::ceil((double)np / ncol);
    for (const std::string chg : {"muplus", "muminus"}) {
        const std::string tag = "s1_" + chg;
        // header strip grows by two legend rows when this PNG shows excluded points (the pads keep their size)
        bool pre_excl = false;
        for (int ip = 0; ip < np; ++ip)
            for (TFile* f : {fr, ft}) pre_excl |= (ExclOf(f, "g_mc_pt_vs_q_eta_" + chg + "_" + pairToSuffix(qr[ip])) != nullptr);
        const int extra_px = pre_excl ? 125 : 0;
        TCanvas c(("c_" + tag).c_str(), "", 520 * ncol, 430 * nrow + 160 + extra_px);
        const double hd = (160.0 + extra_px) / (430 * nrow + 160 + extra_px);
        const double hd_leg = 160.0 / (430 * nrow + 160 + extra_px);   // the main legend's own strip
        TGraphAsymmErrors* gleg[2] = {nullptr, nullptr};
        TF1* fleg[2] = {nullptr, nullptr};
        bool any_excl = false;   // some panel of this PNG shows excluded points -> legend entries
        for (int ip = 0; ip < np; ++ip) {
            TPad* p = GridPad(c, ip, nrow, ncol, hd, tag);
            p->SetLogx();
            Frame(p, 4.0, 60.0, 0.0, 1.1, "p_{T} [GeV]", "#varepsilon_{MC}(mu4)");
            UnitLine(4.0, 60.0);
            const std::string sfx = chg + "_" + pairToSuffix(qr[ip]);
            int is = 0;
            for (const Space* sp : {&kReco, &kTruth}) {
                TFile* f = sp->truth ? ft : fr;
                auto* g = (TGraphAsymmErrors*)Get<TGraphAsymmErrors>(f, "g_mc_pt_vs_q_eta_" + sfx)->Clone();
                auto* fn = Get<TF1>(f, "f_mc_pt_vs_q_eta_" + sfx);
                Style(g, g, *sp);
                fn->SetLineColor(sp->col); fn->SetLineStyle(sp->ls); fn->SetLineWidth(2);
                g->Draw("PZ same");
                fn->Draw("same");
                if (auto* ge = ExclOf(f, "g_mc_pt_vs_q_eta_" + sfx)) {   // blue open: reco circle, truth square
                    ge->SetMarkerColor(kExclColor); ge->SetLineColor(kExclColor);
                    ge->SetMarkerStyle(sp->truth ? 54 : 53); ge->SetMarkerSize(1.2); ge->SetLineWidth(2);
                    ge->Draw("PZ same");
                    any_excl = true;
                }
                gleg[is] = g; fleg[is] = fn; ++is;
            }
            PanelLabel(RangeText(qr[ip].first, qr[ip].second, "q#eta"), 0.20, 0.30);
        }
        c.cd();
        Headline(head + ",  " + (chg == "muplus" ? "#mu^{+}" : "#mu^{-}"),
                 "fit: #varepsilon = #varepsilon_{0} #upoint #frac{1}{2}[1 + erf((p_{T} - #mu)/(#sqrt{2}#sigma))]"
                 " #upoint [1 + c #upoint ln(1 + (p_{T} - 4.5)/4.5)]");
        auto* leg = new TLegend(0.60, 1.0 - 0.95 * hd_leg, 0.99, 0.995);
        leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42);
        leg->SetTextSize(0.016);
        leg->AddEntry(gleg[0], "MC, binned in reco p_{T}, q#eta", "PE");
        leg->AddEntry(fleg[0], "fit (reco-binned)", "L");
        leg->AddEntry(gleg[1], "MC, binned in truth p_{T}, q#eta, charge", "PE");
        leg->AddEntry(fleg[1], "fit (truth-binned)", "L");
        if (any_excl) {
            auto* l1 = new TGraphAsymmErrors(); l1->SetMarkerColor(kExclColor); l1->SetLineColor(kExclColor);
            l1->SetMarkerStyle(53); l1->SetMarkerSize(1.2); l1->SetLineWidth(2);
            auto* l2 = (TGraphAsymmErrors*)l1->Clone(); l2->SetMarkerStyle(54);
            auto* legx = new TLegend(0.60, 1.0 - 0.97 * hd, 0.99, 1.0 - 0.95 * hd_leg);
            legx->SetBorderSize(0); legx->SetFillStyle(0); legx->SetTextFont(42); legx->SetTextSize(0.016);
            legx->AddEntry(l1, (std::string(kLegExcl) + ", reco").c_str(), "P");
            legx->AddEntry(l2, (std::string(kLegExcl) + ", truth").c_str(), "P");
            legx->Draw();
        }
        leg->Draw();
        const std::string out = outdir + "step1_singles/step1_eff_pt_in_q_eta_bins_" + chg + ".png";
        gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
        c.SaveAs(out.c_str());
    }
}

// =============================================================================== Step 3
void PlotStep3(const std::string& outdir, const std::string& head)
{
    std::cout << "\n=== Step 3: dR correction fits ===" << std::endl;
    const std::vector<std::pair<std::string, std::string>> methods = {
        {"expo", "f(#DeltaR) = C + A #upoint exp[-(#DeltaR/#lambda)^{p}]"},
        {"polyu_fixedRp", "f(#DeltaR) = C + u^{2}[A + a_{3}(u - 1) + a_{4}(u^{2} - 1)],  "
                          "u = max(0, 1 - #DeltaR/R_{p}),  R_{p} = 0.5"}};
    const std::vector<std::pair<std::string, std::string>> signs = {{"os", "opposite sign"},
                                                                    {"ss", "same sign"}};
    for (const auto& [m, eq] : methods) {
        // [space][sign]
        TFile* F[2][2];
        for (int is = 0; is < 2; ++is)
            for (int k = 0; k < 2; ++k) {
                const Space& sp = is ? kTruth : kReco;
                const std::string sg = signs[k].first, mm = m;
                F[is][k] = OpenIn(sp, [&] {
                    return DrCorrFitFile(GetDrCorrSample(kSample, kTight), kTight, 3, mm, sg, kMode); });
            }
        TH2D* ok0 = Get<TH2D>(F[0][0], "h_step3_fit_ok");
        // the cells must be the same in both spaces (same ParamsSet / |eta| fold)
        for (int is = 0; is < 2; ++is)
            for (int k = 0; k < 2; ++k) {
                TH2D* o = Get<TH2D>(F[is][k], "h_step3_fit_ok");
                if (o->GetNbinsX() != ok0->GetNbinsX() || o->GetNbinsY() != ok0->GetNbinsY())
                    throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: Step-3 cell grids differ");
                for (int i = 1; i <= o->GetNbinsX() + 1; ++i)
                    if (std::fabs(o->GetXaxis()->GetBinLowEdge(i) - ok0->GetXaxis()->GetBinLowEdge(i)) > 1e-6)
                        throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: Step-3 pair-pT edges differ");
            }
        const int npt = ok0->GetNbinsX(), neta = ok0->GetNbinsY();
        for (int ipt = 1; ipt <= npt; ++ipt) {
            const double plo = ok0->GetXaxis()->GetBinLowEdge(ipt), phi = ok0->GetXaxis()->GetBinUpEdge(ipt);
            const std::string tag = Form("s3_%s_%d", m.c_str(), ipt);
            TCanvas c(("c_" + tag).c_str(), "", 520 * neta, 2 * 430 + 170);
            const double hd = 170.0 / (2 * 430 + 170);
            TGraphErrors* gl[2] = {nullptr, nullptr};
            TF1* fl[2] = {nullptr, nullptr};
            int nrej = 0;
            for (int k = 0; k < 2; ++k)
                for (int ie = 1; ie <= neta; ++ie) {
                    TPad* p = GridPad(c, k * neta + ie - 1, 2, neta, hd, tag);
                    const std::string cell = Form("_pt%d_eta%d", ipt, ie);
                    double ylo = 1e9, yhi = -1e9;
                    TGraphErrors* g[2];
                    TF1* fn[2];
                    bool ok[2];
                    std::string empty;
                    for (int is = 0; is < 2; ++is) {
                        // A cell with no pairs has no stored graph / fit (the producer writes none).
                        auto* g0 = dynamic_cast<TGraphErrors*>(F[is][k]->Get(("g_step3" + cell).c_str()));
                        g[is]  = g0 ? (TGraphErrors*)g0->Clone() : nullptr;
                        fn[is] = dynamic_cast<TF1*>(F[is][k]->Get(("f_step3" + cell).c_str()));
                        ok[is] = Get<TH2D>(F[is][k], "h_step3_fit_ok")->GetBinContent(ipt, ie) > 0.5;
                        if (!g[is]) { empty += std::string(empty.empty() ? "" : ", ") + (is ? "truth" : "reco"); continue; }
                        for (int i = 0; i < g[is]->GetN(); ++i) {
                            if (g[is]->GetEY()[i] <= 0.) continue;
                            ylo = std::min(ylo, g[is]->GetY()[i] - g[is]->GetEY()[i]);
                            yhi = std::max(yhi, g[is]->GetY()[i] + g[is]->GetEY()[i]);
                        }
                    }
                    if (!(yhi > ylo)) { ylo = 0.5; yhi = 1.2; }
                    const double pad = 0.12 * (yhi - ylo);
                    Frame(p, 0.0, 1.0, ylo - pad, yhi + 2.5 * pad, "#DeltaR", "#varepsilon_{#DeltaR} (raw)");
                    UnitLine(0.0, 1.0);
                    for (int is = 0; is < 2; ++is) {
                        const Space& sp = is ? kTruth : kReco;
                        if (!g[is]) continue;
                        Style(g[is], g[is], sp);
                        g[is]->Draw("PZ same");
                        if (!gl[is]) gl[is] = g[is];
                        if (!fn[is]) continue;
                        fn[is]->SetRange(0.0, 1.0);
                        fn[is]->SetNpx(400);
                        fn[is]->SetLineColor(sp.col); fn[is]->SetLineWidth(2);
                        fn[is]->SetLineStyle(ok[is] ? sp.ls : 3);
                        if (!ok[is]) ++nrej;
                        fn[is]->Draw("same");
                        if (!fl[is]) fl[is] = fn[is];
                    }
                    const double elo = ok0->GetYaxis()->GetBinLowEdge(ie), ehi = ok0->GetYaxis()->GetBinUpEdge(ie);
                    PanelLabel(signs[k].second + ",  " + Form("%.3g #leq |#eta^{pair}| < %.3g", elo, ehi));
                    std::string rej;
                    for (int is = 0; is < 2; ++is)
                        if (!ok[is] && g[is]) rej += std::string(rej.empty() ? "" : ", ") + (is ? "truth" : "reco");
                    if (!rej.empty())   PanelLabel("fit rejected: " + rej, 0.20, 0.25);
                    if (!empty.empty()) PanelLabel("no pairs: " + empty, 0.20, 0.18);
                }
            c.cd();
            Headline(head + ",  " + RangeText(plo, phi, "p_{T}^{pair}", " GeV"),
                     "fit (#DeltaR < 1, free baseline C): " + eq,
                     "#varepsilon_{#DeltaR} = #Sigma_{2mu4} w/(#varepsilon_{1}#varepsilon_{2}) / #Sigma w;"
                     "  dotted fit = rejected by the fit-quality flag");
            auto* leg = new TLegend(0.60, 1.0 - 0.95 * hd, 0.99, 0.995);
            leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42);
            leg->SetTextSize(0.020);
            leg->AddEntry(gl[0], "MC, reco-binned", "PE");
            leg->AddEntry(fl[0], "fit (reco-binned)", "L");
            leg->AddEntry(gl[1], "MC, truth-binned", "PE");
            leg->AddEntry(fl[1], "fit (truth-binned)", "L");
            leg->Draw();
            const std::string out = outdir + "step3_dr_fit/" + m + "/"
                                  + Form("step3_dr_fit_pairpt_%.1f_%.1f.png", plo, phi);
            gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
            c.SaveAs(out.c_str());
            if (nrej) std::cout << "    " << m << Form(" pair pT [%.1f,%.1f): %d rejected fits drawn dotted", plo, phi, nrej) << std::endl;
        }
    }
}

// =============================================================================== single value
void PlotSingleValue(const std::string& outdir, const std::string& head)
{
    std::cout << "\n=== single-value pair efficiency ===" << std::endl;
    auto path = [] { const DrCorrSample s = GetDrCorrSample(kSample, kTight);
                     return PairTrigEff::FileName(s.sample_dir, s.mc_label, DrCorrWpSuffix(kTight)); };
    TFile* F[2] = {OpenIn(kReco, path), OpenIn(kTruth, path)};
    const std::string hn = PairTrigEff::HistName("eps", "os", "sig", "nomerge");
    const std::string nn = PairTrigEff::HistName("nraw", "os", "sig", "nomerge");
    TH2D* h0 = Get<TH2D>(F[0], hn);
    const int npt = h0->GetNbinsX(), neta = h0->GetNbinsY();
    const int first = npt - 2;   // the top 3 pair-pT bins
    TCanvas c("c_sv", "", 520 * neta, 560);
    const double hd = 130.0 / 560;
    TGraphErrors* gl[2] = {nullptr, nullptr};
    const double xlo = h0->GetXaxis()->GetBinLowEdge(first), xhi = h0->GetXaxis()->GetBinUpEdge(npt);
    for (int ie = 1; ie <= neta; ++ie) {
        TPad* p = GridPad(c, ie - 1, 1, neta, hd, "sv");
        p->SetLogx();
        double ylo = 1e9, yhi = -1e9;
        std::vector<TGraphErrors*> g(2);
        for (int is = 0; is < 2; ++is) {
            TH2D* h = Get<TH2D>(F[is], hn);
            TH2D* n = Get<TH2D>(F[is], nn);
            if (h->GetNbinsX() != npt || h->GetNbinsY() != neta)
                throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: single-value cell grids differ");
            g[is] = new TGraphErrors();
            for (int ipt = first; ipt <= npt; ++ipt) {
                if (n->GetBinContent(ipt, ie) <= 0) continue;
                const double lo = h->GetXaxis()->GetBinLowEdge(ipt), up = h->GetXaxis()->GetBinUpEdge(ipt);
                const double xc = std::sqrt(lo * up) * (is ? 1.03 : 0.97);   // offset for visibility
                const int k = g[is]->GetN();
                g[is]->SetPoint(k, xc, h->GetBinContent(ipt, ie));
                g[is]->SetPointError(k, 0., h->GetBinError(ipt, ie));
                ylo = std::min(ylo, h->GetBinContent(ipt, ie) - h->GetBinError(ipt, ie));
                yhi = std::max(yhi, h->GetBinContent(ipt, ie) + h->GetBinError(ipt, ie));
                std::cout << Form("    %s  pT [%.1f,%.1f) |eta| bin %d: eps = %.4f +- %.4f  (raw pairs %.0f)",
                                  is ? "truth" : "reco ", lo, up, ie, h->GetBinContent(ipt, ie),
                                  h->GetBinError(ipt, ie), n->GetBinContent(ipt, ie)) << std::endl;
            }
        }
        if (!(yhi > ylo)) { ylo = 0.; yhi = 1.; }
        const double pad = 0.15 * (yhi - ylo);
        Frame(p, xlo, xhi, std::max(0., ylo - pad), std::min(1.15, yhi + 2.5 * pad), "p_{T}^{pair} [GeV]",
              "#varepsilon^{pair}(2mu4)");
        for (int ipt = first + 1; ipt <= npt; ++ipt) {   // cell boundaries
            auto* l = new TLine(h0->GetXaxis()->GetBinLowEdge(ipt), std::max(0., ylo - pad),
                                h0->GetXaxis()->GetBinLowEdge(ipt), std::min(1.15, yhi + 2.5 * pad));
            l->SetLineStyle(3); l->SetLineColor(kGray + 1); l->Draw();
        }
        for (int is = 0; is < 2; ++is) {
            Style(g[is], g[is], is ? kTruth : kReco);
            g[is]->Draw("PZ same");
            gl[is] = g[is];
        }
        PanelLabel(Form("%.3g #leq |#eta^{pair}| < %.3g", h0->GetYaxis()->GetBinLowEdge(ie),
                        h0->GetYaxis()->GetBinUpEdge(ie)));
    }
    c.cd();
    Headline(head + ",  opposite-sign pairs",
             Form("#varepsilon^{pair} = #Sigma_{2mu4} w / #Sigma w,  %.3g < m_{#mu#mu} < %.3g GeV (reco),"
                  "  one value per (p_{T}^{pair}, |#eta^{pair}|) cell",
                  ParamsSet::signal_minv_min, ParamsSet::signal_minv_max), "", 1.9, hd);
    auto* leg = new TLegend(0.65, 1.0 - 0.9 * hd, 0.99, 0.995);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.035);
    leg->AddEntry(gl[0], "MC, reco-binned cells", "PE");
    leg->AddEntry(gl[1], "MC, truth-binned cells", "PE");
    leg->Draw();
    const std::string out = outdir + "single_value_pair_eff/single_value_pair_eff_os_sig.png";
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    c.SaveAs(out.c_str());
}

// =============================================================================== closure
struct Series { std::string key, text; };

// C = num/den along one axis of the closure TH2s, integrated over [b1,b2] of the other axis.
TH1D* ClosureRatio(TFile* f, const std::string& pre, const std::string& key, bool along_x,
                   int b1, int b2, const std::string& nm)
{
    auto proj = [&](const std::string& h, const std::string& s) {
        TH2D* h2 = Get<TH2D>(f, pre + h);
        TH1D* p = along_x ? h2->ProjectionX((nm + s).c_str(), b1, b2, "e")
                          : h2->ProjectionY((nm + s).c_str(), b1, b2, "e");
        p->SetDirectory(nullptr);
        return p;
    };
    TH1D* den = proj("den", "_d");
    TH1D* num = proj("num_epsmc_" + key, "_n");
    TH1D* A   = proj("numA_epsmc_" + key, "_a");
    TH1D* B   = proj("numB_epsmc_" + key, "_b");
    TH1D* r = (TH1D*)num->Clone((nm + "_r").c_str());
    r->SetDirectory(nullptr);
    r->Divide(den);
    SetConditionalRatioErrors(r, den, A, B);
    delete den; delete num; delete A; delete B;
    return r;
}

struct PanelDef { int b1, b2; std::string label; };

void DrawClosure(TFile* F[2], const std::string& pre, const std::vector<Series>& series,
                 bool along_x, const std::vector<PanelDef>& panels, bool logx, const char* xt,
                 const std::string& head, const std::string& sub, const std::string& out)
{
    const int np = (int)panels.size();
    const int ncol = (int)std::ceil(std::sqrt((double)np));
    const int nrow = (int)std::ceil((double)np / ncol);
    const std::string tag = gSystem->BaseName(out.c_str());
    TCanvas c(("c_" + tag).c_str(), "", 560 * ncol, 430 * nrow + 230);
    const double hd = 230.0 / (430 * nrow + 230);
    std::vector<TH1D*> legh;
    std::vector<std::string> legt;
    const Style_t open[2] = {20, 24}, filled2[2] = {21, 25};
    for (int ip = 0; ip < np; ++ip) {
        TPad* p = GridPad(c, ip, nrow, ncol, hd, tag);
        if (logx) p->SetLogx();
        std::vector<TH1D*> rs;
        double ylo = 1.0, yhi = 1.0;
        for (size_t s = 0; s < series.size(); ++s)
            for (int is = 0; is < 2; ++is) {
                TH1D* r = ClosureRatio(F[is], pre, series[s].key, along_x, panels[ip].b1, panels[ip].b2,
                                       Form("%s_%d_%zu_%d", tag.c_str(), ip, s, is));
                const Space& sp = is ? kTruth : kReco;
                r->SetLineColor(s ? (is ? kOrange + 1 : kAzure + 2) : sp.col);
                r->SetMarkerColor(r->GetLineColor());
                r->SetMarkerStyle(s ? filled2[is] : open[is]);
                r->SetMarkerSize(0.9);
                for (int b = 1; b <= r->GetNbinsX(); ++b)
                    if (r->GetBinContent(b) > 0.) {
                        ylo = std::min(ylo, r->GetBinContent(b) - r->GetBinError(b));
                        yhi = std::max(yhi, r->GetBinContent(b) + r->GetBinError(b));
                    }
                rs.push_back(r);
                if (ip == 0) { legh.push_back(r); legt.push_back(series[s].text + ", " + sp.name); }
            }
        const double pad = 0.08 * std::max(0.1, yhi - ylo);
        TH1D* r0 = rs[0];
        Frame(p, r0->GetXaxis()->GetXmin(), r0->GetXaxis()->GetXmax(), ylo - pad, yhi + 3.0 * pad, xt,
              "corrected 2mu4 / no trigger");
        UnitLine(r0->GetXaxis()->GetXmin(), r0->GetXaxis()->GetXmax());
        for (TH1D* r : rs) r->Draw("PE same");
        PanelLabel(panels[ip].label);
    }
    c.cd();
    Headline(head, sub,
             "w = 1/#varepsilon_{trig}^{pair}; each series binned AND weighted in its own space; "
             "selections reco in both", 0.8);
    // own row below the three header lines
    auto* leg = new TLegend(0.02, 1.0 - hd + 0.005, 0.99, 0.885);
    leg->SetNColumns(2 * (int)series.size());
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.019);
    for (size_t i = 0; i < legh.size(); ++i) leg->AddEntry(legh[i], legt[i].c_str(), "PE");
    leg->Draw();
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    c.SaveAs(out.c_str());
    // the inclusive numbers
    for (size_t s = 0; s < series.size(); ++s)
        for (int is = 0; is < 2; ++is) {
            TH2D* d = Get<TH2D>(F[is], pre + "den");
            TH2D* n = Get<TH2D>(F[is], pre + "num_epsmc_" + series[s].key);
            std::cout << Form("    %-40s %-14s %-12s inclusive C = %.4f", tag.c_str(), series[s].key.c_str(),
                              is ? "truth" : "reco", n->Integral() / d->Integral()) << std::endl;
        }
}

int EdgeBin(const TAxis* ax, double edge, bool upper)
{
    for (int b = 1; b <= ax->GetNbins() + 1; ++b)
        if (std::fabs(ax->GetBinLowEdge(b) - edge) < 1e-6 * std::max(1.0, std::fabs(edge)))
            return upper ? b - 1 : b;
    throw std::runtime_error(Form("plot_mc_trig_eff_truth_vs_reco: %g is not an edge of the closure axis", edge));
}

void PlotClosure(const std::string& outdir, const std::string& head)
{
    std::cout << "\n=== closure ===" << std::endl;
    auto path = [] { return DrCorrClosureFile(GetDrCorrSample(kSample, kTight), kTight,
                                              MCTrigEffPairPt::FileSuffix() + DrCorrPlateauModeTag(kMode)); };
    TFile* F[2] = {OpenIn(kReco, path), OpenIn(kTruth, path)};
    const Series cascade = {"cascade", "#varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}"};
    const Series hybrid  = {"crossx_hybrid", "cross-section weight"};
    ParamsSet pms0;
    const double psplit = pms0.pair_pt_coarse_bins.at(pms0.pair_pt_coarse_bins.size() - 3);
    const std::string dsub = Form("#varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}: MC single-muon mu4 efficiencies"
                                  " #times #DeltaR correction (expo, else poly, else interp.) at every p_{T}^{pair};"
                                  "  cross-section weight: same below %.4g GeV, #varepsilon^{pair} above", psplit);

    // (a) C vs pair pT, one panel per eta^pair bin
    TH2D* d0 = Get<TH2D>(F[0], "h_closure_all_os_den");
    std::vector<PanelDef> eta_panels;
    for (int iz = 1; iz <= d0->GetNbinsY(); ++iz)
        eta_panels.push_back({iz, iz, Form("%.3g #leq #eta^{pair} < %.3g", d0->GetYaxis()->GetBinLowEdge(iz),
                                           d0->GetYaxis()->GetBinUpEdge(iz))});
    // (b) pT panels: integrated + every coarse pair-pT bin (unions of the fine closure bins)
    ParamsSet pms;
    const auto& cb = pms.pair_pt_coarse_bins;
    std::vector<PanelDef> pt_panels;
    pt_panels.push_back({EdgeBin(d0->GetXaxis(), cb.front(), false), EdgeBin(d0->GetXaxis(), cb.back(), true),
                         RangeText(cb.front(), cb.back(), "p_{T}^{pair}", " GeV")});
    for (size_t k = 0; k + 1 < cb.size(); ++k)
        pt_panels.push_back({EdgeBin(d0->GetXaxis(), cb[k], false), EdgeBin(d0->GetXaxis(), cb[k + 1], true),
                             RangeText(cb[k], cb[k + 1], "p_{T}^{pair}", " GeV")});

    const std::string cdir = outdir + "closure/";
    const std::string hall = head + ",  all opposite-sign muon pairs";
    const std::string hsig = head + ",  opposite-sign pairs, single-b signal region";
    DrawClosure(F, "h_closure_all_os_", {cascade}, true, eta_panels, true, "p_{T}^{pair} [GeV]",
                hall, dsub, cdir + "closure_pair_pt_all_opposite_sign.png");
    DrawClosure(F, "h_closure_signal_", {cascade, hybrid}, true, eta_panels, true, "p_{T}^{pair} [GeV]",
                hsig, dsub, cdir + "closure_pair_pt_single_b_signal_cuts.png");
    DrawClosure(F, "h_closure_all_os_", {cascade}, false, pt_panels, false, "#eta^{pair}",
                hall, dsub, cdir + "closure_pair_eta_all_opposite_sign.png");
    DrawClosure(F, "h_closure_signal_", {cascade, hybrid}, false, pt_panels, false, "#eta^{pair}",
                hsig, dsub, cdir + "closure_pair_eta_single_b_signal_cuts.png");
    DrawClosure(F, "h_closure_signal_minv_", {cascade, hybrid}, false, pt_panels, false, "m_{#mu#mu} [GeV]",
                hsig, dsub, cdir + "closure_minv_single_b_signal_cuts.png");
}

}  // namespace TvR

void plot_mc_trig_eff_truth_vs_reco()
{
    using namespace TvR;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gErrorIgnoreLevel = kWarning;
    if (MCTrigEffPairPt::UseFourBin() || MCTrigEffPairPt::UseFineLowPt())
        throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: the comparison is for the canonical 8-bin axis");
    const DrCorrSample cfg = GetDrCorrSample(kSample, kTight);
    // Its own tree beside mc_based (data area, absolute): the comparison belongs to neither space.
    const std::string outdir = DrCorrSiblingTree(cfg, "mc_based_truth_binned");
    if (outdir.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0)
        throw std::runtime_error("plot_mc_trig_eff_truth_vs_reco: output must be in the data area, got " + outdir);
    const std::string head = cfg.sample_text + ", Tight muons";
    PlotStep1(outdir, head);
    PlotStep3(outdir, head);
    PlotSingleValue(outdir, head);
    PlotClosure(outdir, head);
    std::cout << "\ndone: " << outdir << std::endl;
}
