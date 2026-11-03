// =============================================================================
// plot_pp24_mu4_applied_eff.cxx
//
// The pp24 single-muon mu4 efficiency AS APPLIED (docs/tracking/mu4_low_pt_interp_dr_fine_pt.md
// Physics Procedure §2): the measured points and ONE line = interpolation of those points below
// 6 GeV, blended (linear in ln pT) into the fitted turn-on over 6-8 GeV, the fit above 8 GeV,
// with the evaluator's cap at 1. One figure per (source, charge), one panel per q*eta cell;
// data (tag-and-probe eps^nc) and MC (Pythia fullsim direct eps_MC) never share a panel.
// The line is drawn by SingleMuEffEvaluator itself -- the object every consumer evaluates --
// so the figure shows what is applied, not a re-implementation of it.
//
// Two views: the full fit range (log pT) and a linear zoom on the stitch region.
// Output (data area): plots/pp_trigger_efficiency/mu4/applied_eff_low_pt_interp/<source>/
//   eff_pt_in_q_eta_bins_<muplus|muminus>.png, ..._zoom.png
//
// Usage (from Analysis/plotting_codes/trig_effcy/):
//   root -l -b -q 'plot_pp24_mu4_applied_eff.cxx+()'          // Tight (nominal)
//   root -l -b -q 'plot_pp24_mu4_applied_eff.cxx+(false)'     // Medium -> <source>/medium/
// =============================================================================
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TGraphAsymmErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TList.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../Utilities/SingleMuEffEvaluator.h"
#include "../../Utilities/proj_range_to_suffix.cxx"

namespace {

const std::string kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";

struct Source {
    std::string key;          // output subdirectory
    std::string label;        // legend text of the points
    SingleMuEffEvaluator::Src src;
    std::string fit_file;
    bool show_fit_only;       // also draw the pure fit (blue dashed) for direct comparison (user 2026-11-02: data)
};

void DrawOne(SingleMuEffEvaluator& ev, SingleMuEffEvaluator* ev_fit, const Source& S, int charge, bool zoom,
             const std::string& outdir)
{
    static const CommonEffcyConfig cfg{};
    const auto& ranges = cfg.q_eta_proj_ranges_coarse_incl_gap;
    const int n = (int)ranges.size();
    const int ncols = (int)std::ceil(std::sqrt((double)n));          // ncols >= nrows
    const int nrows = (int)std::ceil((double)n / ncols);
    const double x_lo = 4.0, x_hi = zoom ? 12.0 : 60.0;

    TCanvas c("c", "c", 400 * ncols, 360 * nrows);
    c.Divide(ncols, nrows, 0.002, 0.002);
    std::vector<TObject*> keep;
    for (int i = 0; i < n; ++i) {
        c.cd(i + 1);
        gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.03);
        gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.17);
        if (!zoom) gPad->SetLogx();
        const std::string suf = pairToSuffix(ranges[i]);
        const std::string key = ev.Key(charge, suf);
        auto it = ev.graph_map.find(key);
        if (it == ev.graph_map.end())
            throw std::runtime_error("plot_pp24_mu4_applied_eff: no graph for " + key);
        TGraph* g = it->second;

        auto* fr = new TH1F(Form("fr_%d", i), "", 100, x_lo, x_hi);
        fr->SetMinimum(0.0); fr->SetMaximum(1.15);
        fr->GetXaxis()->SetTitle("p_{T} [GeV]");
        fr->GetYaxis()->SetTitle("#varepsilon_{mu4}");
        fr->GetXaxis()->SetTitleSize(0.065); fr->GetXaxis()->SetLabelSize(0.058);
        fr->GetYaxis()->SetTitleSize(0.065); fr->GetYaxis()->SetLabelSize(0.058);
        fr->GetXaxis()->SetTitleOffset(1.0); fr->GetYaxis()->SetTitleOffset(1.1);
        if (!zoom) { fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); }
        fr->Draw("AXIS");
        keep.push_back(fr);

        for (double xs : {Mu4Stitch::kInterpMaxPt, Mu4Stitch::kFitMinPt}) {
            auto* l = new TLine(xs, 0.0, xs, 1.15);
            l->SetLineStyle(3); l->SetLineColor(kGray + 1);
            l->Draw();
            keep.push_back(l);
        }

        auto* gp = static_cast<TGraph*>(g->Clone(Form("gp_%d", i)));
        // the stored graph still carries its fit TF1, which "P" would draw as a second line
        gp->GetListOfFunctions()->Clear();
        gp->SetMarkerStyle(20); gp->SetMarkerSize(0.7);
        gp->SetMarkerColor(kBlack); gp->SetLineColor(kBlack);
        gp->Draw("P SAME");
        keep.push_back(gp);

        // the applied eps, sampled densely from the evaluator, from the analysis threshold up
        const double eta = 0.5 * (ranges[i].first + ranges[i].second) * charge;   // q*eta = centre
        const double p_lo = 4.5, p_hi = x_hi;
        const int np = 600;
        auto* line = new TGraph(np);
        for (int k = 0; k < np; ++k) {
            const double pt = zoom ? p_lo + (p_hi - p_lo) * k / (np - 1)
                                   : p_lo * std::pow(p_hi / p_lo, double(k) / (np - 1));
            line->SetPoint(k, pt, ev.Eval((float)pt, (float)eta, charge));
        }
        line->SetLineColor(kRed + 1); line->SetLineWidth(ev_fit ? 3 : 2);   // a bit wider than the fit line drawn over it
        line->Draw("L SAME");
        keep.push_back(line);
        // the pure fit (same evaluator, same clamp/cap/floor, stitch off), ON TOP of the slightly wider red so it stays
        // visible above 8 GeV where it coincides with the applied curve
        TGraph* fit_line = nullptr;
        if (ev_fit) {
            fit_line = new TGraph(np);
            for (int k = 0; k < np; ++k) {
                const double pt = line->GetX()[k];
                fit_line->SetPoint(k, pt, ev_fit->Eval((float)pt, (float)eta, charge));
            }
            fit_line->SetLineColor(kBlue + 1); fit_line->SetLineWidth(2);   // solid: a dash pattern breaks on the dense sampling
            fit_line->Draw("L SAME");
            keep.push_back(fit_line);
        }

        TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.062);
        tx.DrawLatex(0.17, 0.89, (std::string(charge > 0 ? "#mu^{+}" : "#mu^{-}") + ",  "
                                  + pairToLegendLabel(ranges[i])).c_str());
        if (i == n - 1) {   // the legend spans the EMPTY pads of the last row (canvas NDC)
            c.cd(0);
            const double x0 = double(n % ncols) / ncols;
            auto* leg = new TLegend(x0 + 0.02, 0.06, 0.98, 1.0 / nrows - 0.04);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.024);
            leg->AddEntry(gp, S.label.c_str(), "pe");
            leg->AddEntry(line, "applied #varepsilon_{mu4}:", "l");
            leg->AddEntry((TObject*)nullptr, Form("interpolation for p_{T} < %g GeV,", Mu4Stitch::kInterpMaxPt), "");
            leg->AddEntry((TObject*)nullptr, Form("fit for p_{T} > %g GeV,", Mu4Stitch::kFitMinPt), "");
            leg->AddEntry((TObject*)nullptr, Form("linear blend in ln p_{T} for %g-%g GeV", Mu4Stitch::kInterpMaxPt, Mu4Stitch::kFitMinPt), "");
            if (fit_line) leg->AddEntry(fit_line, "fit", "l");
            leg->Draw();
            keep.push_back(leg);
        }
    }
    if (n == ncols * nrows)
        throw std::runtime_error("plot_pp24_mu4_applied_eff: no empty pad for the legend");
    const std::string out = outdir + "eff_pt_in_q_eta_bins_" + (charge > 0 ? "muplus" : "muminus")
                          + (zoom ? "_zoom" : "") + ".png";
    c.SaveAs(out.c_str());
    for (auto* o : keep) delete o;
}

}  // namespace

void plot_pp24_mu4_applied_eff(bool use_tight_wp = true)
{
    const std::string wp = use_tight_wp ? "" : "_medium_wp";   // registry: docs/muon_wp_registry.md
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    const std::vector<Source> sources = {
        {"data_pp24", "pp 2024 data (tag-and-probe)", SingleMuEffEvaluator::Src::kDataTagAndProbe,
         kDataArea + "pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit" + wp + ".root", true},
        {"mc_pp24_full", "Pythia 8 full simulation", SingleMuEffEvaluator::Src::kMCDirect,
         "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/singles_fits/"
         "single_mu_effcy_pT_fit_mc_pp24_full" + wp + ".root", false},
    };
    for (const auto& S : sources) {
        SingleMuEffEvaluator ev;
        ev.Load(S.src, S.fit_file, true);
        std::unique_ptr<SingleMuEffEvaluator> ev_fit;
        if (S.show_fit_only) {
            ev_fit = std::make_unique<SingleMuEffEvaluator>();
            ev_fit->Load(S.src, S.fit_file, false);
        }
        if (!ev.low_pt_interp)
            throw std::runtime_error("plot_pp24_mu4_applied_eff: the stitch is off (MCTRIGEFF_MU4_FIT_ONLY set?)");
        const std::string outdir = kDataArea + "plots/pp_trigger_efficiency/mu4/applied_eff_low_pt_interp/"
                                 + S.key + "/" + (use_tight_wp ? "" : "medium/");
        if (outdir.rfind(kDataArea + "plots/", 0) != 0)
            throw std::runtime_error("plot_pp24_mu4_applied_eff: output outside the data area");
        gSystem->mkdir(outdir.c_str(), kTRUE);
        for (int q : {+1, -1})
            for (bool zoom : {false, true}) DrawOne(ev, ev_fit.get(), S, q, zoom, outdir);
    }
}
