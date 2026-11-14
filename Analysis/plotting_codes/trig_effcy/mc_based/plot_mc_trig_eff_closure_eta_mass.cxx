// =============================================================================
// plot_mc_trig_eff_closure_eta_mass.cxx
//
// pair-eta and dimuon-mass views of the pp24 2mu4 MC trigger-correction closure
// (machinery + physics: docs/tracking/mc_trig_eff_closure.md; motivation:
//  docs/tracking/pair_eta_w_shape_reco_eff_closure.md, user 2026-10-15 -- does the trigger
//  correction close vs eta^pair and m_mumu, or does it carry the eta^pair W-shape?).
// Inputs from FillMCTrigEffClosure.cxx -- the SAME closure file plot_mc_trig_eff_closure.cxx reads.
//
// ONE PNG per (view, sample version). 9 panels: [0] integrated over the whole pair-pT axis
// (ParamsSet::pT_bins_150, 9-150 GeV), [1..8] the coarse pair-pT bins ParamsSet::pair_pt_coarse_bins
// (= 2:1 groups of pT_bins_150, asserted on the histogram axis). Each panel:
//   upper pad  the no-trigger-requirement spectrum and the 2mu4 spectrum corrected with the
//              DELIVERED eps_dR cascade (dsigma/d eta^pair or dsigma/dm)
//   lower pad  corrected / no trigger, with the conditional (binomial-correct) error of
//              dr_correction_ratio.h (A, B are sums of squared weights: additive under projection).
// Views:
//   eta  : x = the 9 coarse eta^pair panels (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap,
//          the y-axis bins of the closure TH2D), both versions (all OS / single-b signal cuts)
//   minv : x = ParamsSet::SignalMinvRecoEffcyBins(), signal version only (the all-OS version has
//          no mass window; user 2026-10-15)
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_mc_trig_eff_closure_eta_mass.cxx+("pp_full", true, "nocorr")'
// =============================================================================

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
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
#include "dr_correction_apply.h"
#include "dr_correction_ratio.h"   // THE conditional-error implementation
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../Utilities/MCTrigEffPairPtBinning.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../../Utilities/PairEtaPanelBins.h"

namespace {

// fill-stage series keys
const char* kCascadeKey      = "cascade";        // eps_MC1 eps_MC2 x the closure's eps_dR cascade, every pT
const char* kCrossxHybridKey = "crossx_hybrid";  // the pp24 CROSS-SECTION's hybrid weight (eps_MC inputs)

TH2D* Get2(TFile* f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f->Get(n.c_str()));
    if (!h) throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: missing '" + n + "' in "
                                     + f->GetName());
    return h;
}

// Fine pT bin index whose LOW edge is `edge` (or the overflow-side upper edge for the last); throws
// unless `edge` is an exact bin edge -- the coarse pair-pT bins must be unions of fine bins.
int EdgeBin(const TAxis* ax, double edge, bool upper)
{
    for (int b = 1; b <= ax->GetNbins() + 1; ++b)
        if (std::fabs(ax->GetBinLowEdge(b) - edge) < 1e-6 * edge) return upper ? b - 1 : b;
    throw std::runtime_error(Form("plot_mc_trig_eff_closure_eta_mass: coarse pair-pT edge %g is not an "
                                  "edge of the closure histogram's pair-pT axis", edge));
}

struct Panel { int b1, b2; std::string label; };

std::vector<Panel> PtPanels(const TAxis* ax)
{
    ParamsSet pms;
    const auto& c = pms.pair_pt_coarse_bins;
    if ((int)c.size() - 1 != ParamsSet::N_COARSE_PAIR_PT_BINS)
        throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: pair_pt_coarse_bins size mismatch");
    std::vector<Panel> p;
    p.push_back({EdgeBin(ax, c.front(), false), EdgeBin(ax, c.back(), true),
                 Form("%.3g < p_{T}^{pair} < %.3g GeV", c.front(), c.back())});
    for (size_t k = 0; k + 1 < c.size(); ++k)
        p.push_back({EdgeBin(ax, c[k], false), EdgeBin(ax, c[k + 1], true),
                     Form("%.3g < p_{T}^{pair} < %.3g GeV", c[k], c[k + 1])});
    if (p.front().b1 != 1 || p.front().b2 != ax->GetNbins())
        throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: the coarse pair-pT range does not "
                                 "span the whole closure pair-pT axis");
    return p;
}

TH1D* ProjY(TH2D* h, int b1, int b2, const std::string& nm)
{
    TH1D* p = h->ProjectionY(nm.c_str(), b1, b2, "e");
    p->SetDirectory(nullptr);
    return p;
}

// One figure: its per-panel histograms and ratio ranges. Prepared first, so figures that must be
// compared (the two eta^pair views) can share their ratio ranges before anything is drawn.
struct View {
    bool is_eta = true;
    std::string headline, png, series;
    std::vector<Panel> panels;
    std::vector<TH1D*> sden, snum, rat;
    std::vector<double> rlo, rhi;   // ratio range per panel: raw central-value span, then the drawn range
};

View PrepareView(TFile* fin, const std::string& prefix, bool is_eta, const std::string& headline,
                 const std::string& png, const std::string& series)
{
    TH2D* h_den = Get2(fin, prefix + "den");
    TH2D* h_num = Get2(fin, prefix + "num_epsmc_" + series);
    TH2D* h_A   = Get2(fin, prefix + "numA_epsmc_" + series);
    TH2D* h_B   = Get2(fin, prefix + "numB_epsmc_" + series);

    // the x axis (TH2 y axis) must be the canonical binning, read live
    if (is_eta) {
        static const CommonEffcyConfig ecfg{};
        const auto& er = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
        if (h_den->GetNbinsY() != (int)er.size())
            throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: eta axis has "
                                     + std::to_string(h_den->GetNbinsY()) + " bins, expected "
                                     + std::to_string(er.size()));
        PairEtaPanels::CheckPanelsMatchFiducialCut();
        for (int iz = 1; iz <= (int)er.size(); ++iz)
            PairEtaPanels::CheckAxisAligned(h_den->GetYaxis(), er[iz - 1], iz, iz,
                                            "plot_mc_trig_eff_closure_eta_mass");
    } else {
        const auto me = ParamsSet::SignalMinvRecoEffcyBins();
        if (h_den->GetNbinsY() != (int)me.size() - 1)
            throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: mass axis bin count differs "
                                     "from ParamsSet::SignalMinvRecoEffcyBins()");
        for (int i = 0; i < (int)me.size(); ++i)
            if (std::fabs(h_den->GetYaxis()->GetBinLowEdge(i + 1) - me[i]) > 1e-6)
                throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: mass axis edges differ "
                                         "from ParamsSet::SignalMinvRecoEffcyBins()");
    }

    const std::vector<Panel> panels = PtPanels(h_den->GetXaxis());
    const int np = (int)panels.size();
    const std::string tag = gSystem->BaseName(png.c_str());   // object names: no path separators

    std::vector<TH1D*> sden(np), snum(np), rat(np);
    // raw span of the ratio's central values per panel (incl. 1); turned into the drawn range by
    // SetSharedRatioRanges
    std::vector<double> rlo(np, 1.0), rhi(np, 1.0);
    for (int ip = 0; ip < np; ++ip) {
        const auto& P = panels[ip];
        const std::string t = Form("%s_p%d", tag.c_str(), ip);
        TH1D* den = ProjY(h_den, P.b1, P.b2, t + "_den");
        TH1D* num = ProjY(h_num, P.b1, P.b2, t + "_num");
        TH1D* A   = ProjY(h_A,   P.b1, P.b2, t + "_A");
        TH1D* B   = ProjY(h_B,   P.b1, P.b2, t + "_B");
        TH1D* r = (TH1D*)num->Clone((t + "_r").c_str());
        r->SetDirectory(nullptr);
        r->Divide(den);
        SetConditionalRatioErrors(r, den, A, B);   // on UNSCALED histograms (A, B scale differently)
        delete A; delete B;
        for (int b = 1; b <= r->GetNbinsX(); ++b)
            if (r->GetBinContent(b) > 0.) { rlo[ip] = std::min(rlo[ip], r->GetBinContent(b));
                                            rhi[ip] = std::max(rhi[ip], r->GetBinContent(b)); }
        den->Scale(1.0, "width"); num->Scale(1.0, "width");
        sden[ip] = den; snum[ip] = num; rat[ip] = r;
    }
    View V;
    V.is_eta = is_eta; V.headline = headline; V.png = png; V.series = series;
    V.panels = panels; V.sden = sden; V.snum = snum; V.rat = rat; V.rlo = rlo; V.rhi = rhi;
    return V;
}

// RATIO RANGES SHARED ACROSS THE GIVEN FIGURES, PANEL BY PANEL (user, 2026-11-03): each panel keeps
// its OWN range (the top pair-pT panels are statistics-limited and would compress the precise ones
// under a range shared across panels), but that range is the union of the central values (plus 1)
// of the SAME panel over all figures passed in -- so the all-opposite-sign and signal-region figures
// compare directly. A single-figure group reduces to the plain per-panel range.
void SetSharedRatioRanges(const std::vector<View*>& group)
{
    const int np = (int)group.front()->panels.size();
    for (const View* V : group)
        if ((int)V->panels.size() != np)
            throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: figures of one range group have different panels");
    for (int ip = 0; ip < np; ++ip) {
        double lo = 1.0, hi = 1.0;
        for (const View* V : group) { lo = std::min(lo, V->rlo[ip]); hi = std::max(hi, V->rhi[ip]); }
        if (hi - lo < 0.10) { const double m = 0.5 * (lo + hi); lo = m - 0.05; hi = m + 0.05; }
        const double pad = 0.08 * (hi - lo);
        lo -= pad; hi += pad;
        for (View* V : group) { V->rlo[ip] = lo; V->rhi[ip] = hi; }
    }
}

void DrawView(View& V, const DrCorrSample& cfg, const std::string& wp_text)
{
    const bool hybrid = (V.series == kCrossxHybridKey);
    const bool is_eta = V.is_eta;
    const std::string& headline = V.headline;
    const std::string& png = V.png;
    const std::vector<Panel>& panels = V.panels;
    std::vector<TH1D*>& sden = V.sden;
    std::vector<TH1D*>& snum = V.snum;
    std::vector<TH1D*>& rat = V.rat;
    const std::vector<double>& rlo = V.rlo;
    const std::vector<double>& rhi = V.rhi;
    const int np = (int)panels.size();
    const std::string tag = gSystem->BaseName(png.c_str());
    const int ncol = (int)std::ceil(std::sqrt((double)np));
    const int nrow = (int)std::ceil((double)np / ncol);

    const double head = hybrid ? 0.125 : 0.10;   // hybrid: one more header line (the polynomial cells)
    TCanvas c(("c_" + tag).c_str(), "", 1650, 1650);
    for (int ip = 0; ip < np; ++ip) {
        c.cd();
        const int col = ip % ncol, row = ip / ncol;
        const double x1 = col / (double)ncol, x2 = (col + 1) / (double)ncol;
        const double ytop = 1.0 - head - row * (1.0 - head) / nrow;
        const double ybot = 1.0 - head - (row + 1) * (1.0 - head) / nrow;
        const double ysplit = ybot + 0.36 * (ytop - ybot);
        auto* pu = new TPad(Form("pu_%s_%d", tag.c_str(), ip), "", x1, ysplit, x2, ytop);
        auto* pl = new TPad(Form("pl_%s_%d", tag.c_str(), ip), "", x1, ybot, x2, ysplit);
        for (TPad* p : {pu, pl}) { p->SetLeftMargin(0.21); p->SetRightMargin(0.03); p->SetTicks(1, 1); }
        pu->SetTopMargin(0.05); pu->SetBottomMargin(0.02);
        pl->SetTopMargin(0.02); pl->SetBottomMargin(0.32);
        pu->Draw(); pl->Draw();

        pu->cd();   // linear y: the shape across eta^pair / m within one pT bin is the content
        TH1D* du = sden[ip];
        TH1D* nu = snum[ip];
        const double ymax = 1.45 * std::max(du->GetBinContent(du->GetMaximumBin()) + du->GetBinError(du->GetMaximumBin()),
                                            nu->GetBinContent(nu->GetMaximumBin()) + nu->GetBinError(nu->GetMaximumBin()));
        du->SetTitle("");
        du->GetYaxis()->SetRangeUser(0., ymax);
        du->GetYaxis()->SetTitle(is_eta ? "d#sigma/d#eta^{pair} [nb]" : "d#sigma/dm_{#mu#mu} [nb/GeV]");
        du->GetYaxis()->SetTitleSize(0.068); du->GetYaxis()->SetLabelSize(0.058);
        du->GetYaxis()->SetTitleOffset(1.45); du->GetYaxis()->SetMaxDigits(3);
        du->GetXaxis()->SetLabelSize(0.0);
        du->SetMarkerColor(kBlack); du->SetLineColor(kBlack); du->SetMarkerStyle(21); du->SetMarkerSize(1.0);
        du->Draw("PE");
        nu->SetMarkerColor(kRed + 1); nu->SetLineColor(kRed + 1); nu->SetMarkerStyle(20); nu->SetMarkerSize(1.0);
        nu->Draw("PE SAME");
        TLatex tl; tl.SetNDC(); tl.SetTextFont(42); tl.SetTextSize(0.068);
        tl.DrawLatex(0.25, 0.86, panels[ip].label.c_str());

        pl->cd();
        TH1D* r = rat[ip];
        r->SetTitle("");
        r->SetMarkerColor(kRed + 1); r->SetLineColor(kRed + 1); r->SetMarkerStyle(20); r->SetMarkerSize(1.0);
        r->GetYaxis()->SetRangeUser(rlo[ip], rhi[ip]);
        r->GetYaxis()->SetTitle("corrected / no trigger");
        r->GetYaxis()->SetNdivisions(505);
        r->GetYaxis()->SetTitleSize(0.095); r->GetYaxis()->SetLabelSize(0.090);
        r->GetYaxis()->SetTitleOffset(1.02);
        r->GetXaxis()->SetTitle(is_eta ? "#eta^{pair}" : "m_{#mu#mu} [GeV]");
        r->GetXaxis()->SetTitleSize(0.12); r->GetXaxis()->SetLabelSize(0.10);
        r->GetXaxis()->SetTitleOffset(1.0);
        r->Draw("PE");
        auto* ln = new TLine(r->GetXaxis()->GetXmin(), 1.0, r->GetXaxis()->GetXmax(), 1.0);
        ln->SetLineStyle(2); ln->SetLineColor(kGray + 2); ln->Draw();
    }

    c.cd();
    TLatex hd; hd.SetNDC(); hd.SetTextFont(42);
    hd.SetTextSize(0.0175);
    hd.DrawLatex(0.03, 0.975, (cfg.sample_text + ",  " + wp_text + ",  " + headline).c_str());
    hd.SetTextSize(hybrid ? 0.0130 : 0.0145);   // the hybrid's routing lines are longer (composed poly-cell text)
    if (!hybrid) {
    hd.DrawLatex(0.03, 0.918, "w = 1 / [#varepsilon(p_{T,1},q#eta_{1}) #varepsilon(p_{T,2},q#eta_{2}) "
                              "#varepsilon_{#DeltaR}(#DeltaR)],   #varepsilon = single-muon mu4 efficiency "
                              "from the MC turn-on");
    hd.DrawLatex(0.03, 0.897, Form("#varepsilon_{#DeltaR} = f(#DeltaR) for #DeltaR < %g, f(%g) above; f = exponential "
                                   "fit, else polynomial fit, else interpolation, else measured values",
                                   DrCorrectionEvaluator::kDrMax, DrCorrectionEvaluator::kDrMax));
    } else {
    ParamsSet pms;
    const double psplit = pms.pair_pt_coarse_bins.at(pms.pair_pt_coarse_bins.size() - 3);
    hd.DrawLatex(0.03, 0.918, Form("p_{T}^{pair} < %.4g GeV:  w = 1 / [#varepsilon(p_{T,1},q#eta_{1}) #varepsilon(p_{T,2},q#eta_{2}) "
                                   "#varepsilon_{#DeltaR}(#DeltaR)],  #varepsilon = MC single-muon mu4 efficiency, "
                                   "#varepsilon_{#DeltaR} = f(#DeltaR) for #DeltaR < %g, f(%g) above", psplit, DrCorrectionEvaluator::kDrMax, DrCorrectionEvaluator::kDrMax));
    hd.DrawLatex(0.03, 0.900, (std::string("f = exponential fit, else interpolation; ") + DrCorrCrossxPolyCellsText()).c_str());
    hd.DrawLatex(0.03, 0.882, Form("p_{T}^{pair} > %.4g GeV:  w = 1 / #varepsilon^{pair}(p_{T}^{pair}, |#eta^{pair}|), "
                                   "MC pair efficiency (signal mass window)", psplit));
    }
    auto* leg = new TLegend(0.03, 0.935, 0.80, 0.965);
    leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0);
    leg->SetTextFont(42); leg->SetTextSize(0.0150);
    leg->AddEntry(sden[0], "no trigger requirement", "PE");
    leg->AddEntry(snum[0], hybrid ? "2mu4, corrected (cross-section weight)" : "2mu4, corrected (#varepsilon_{#DeltaR})", "PE");
    leg->Draw();

    const std::string out = png;
    c.SaveAs(out.c_str());
    std::cout << "  wrote " << out << std::endl;
    // the numbers the figure is about (integrated panel)
    std::cout << "    integrated-pT closure per x bin:";
    for (int b = 1; b <= rat[0]->GetNbinsX(); ++b)
        std::cout << Form(" %.3f+-%.3f", rat[0]->GetBinContent(b), rat[0]->GetBinError(b));
    std::cout << std::endl;
}

}  // namespace

// series = "crossx_hybrid" (the cross-section's own hybrid weight, crossx plateau mode only) -> closure/<mode>/eta_mass_views/
//          "cascade" (dR fit only) -> closure/<mode>/dR_fit_only/eta_mass_views/ where the hybrid exists, else eta_mass_views/
void plot_mc_trig_eff_closure_eta_mass(const std::string& sample = "pp_full", bool use_tight_wp = true,
                                       const std::string& plateau_mode = "nocorr",
                                       const std::string& series = "cascade")
{
    if (series != kCascadeKey && series != kCrossxHybridKey)
        throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: unknown series '" + series + "'");
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    const std::string mode_dir = DrCorrPlateauModeDir(plateau_mode);
    if (!DrCorrModeNoPlateau(plateau_mode))
        throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: no-plateau-correction approaches only");
    const DrCorrSample cfg = GetDrCorrSample(sample, use_tight_wp);
    const std::string wp_text = use_tight_wp ? "Tight muons" : "Medium muons";
    const std::string in_path = DrCorrClosureFile(cfg, use_tight_wp,
                                   MCTrigEffPairPt::FileSuffix() + DrCorrPlateauModeTag(plateau_mode));
    TFile* fin = TFile::Open(in_path.c_str(), "READ");
    if (!fin || fin->IsZombie())
        throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: cannot open " + in_path);

    const bool hybrid = (series == kCrossxHybridKey);
    // DEFAULT (user 2026-11-03): the cross-section's hybrid weight is the top-level eta_mass_views/;
    // the dR-fit-only cascade goes to dR_fit_only/eta_mass_views/ in the mode that carries the hybrid.
    // crossx grouping only (the nocorr_9eta study file also carries the hybrid since 2026-11-13; its figures keep the
    // cascade at the top level, the 3-vs-9 comparison has its own macro)
    const bool have_crossx = plateau_mode == DrCorrCrossxMode() &&
                             fin->Get("h_closure_signal_num_epsmc_crossx_hybrid") != nullptr;
    if (hybrid && !have_crossx)
        throw std::runtime_error("plot_mc_trig_eff_closure_eta_mass: no crossx_hybrid series in " + in_path);
    const std::string outdir = cfg.out_base + "closure/" + mode_dir
                             + ((!hybrid && have_crossx) ? "dR_fit_only/" : "") + "eta_mass_views/";
    gSystem->mkdir(outdir.c_str(), kTRUE);
    std::vector<View> eta_views;
    // all-OS figure: always for the cascade; for the hybrid when the file books it (since 2026-11-03;
    // region B then applies the signal-window eps^pair to every pair, as the crossx does -- D3)
    if (!hybrid || fin->Get("h_closure_all_os_num_epsmc_crossx_hybrid"))
        eta_views.push_back(PrepareView(fin, "h_closure_all_os_", true, "all opposite-sign muon pairs",
                                        outdir + "closure_pair_eta_all_opposite_sign.png", series));
    eta_views.push_back(PrepareView(fin, "h_closure_signal_", true, "opposite-sign pairs in the single-b signal region",
                                    outdir + "closure_pair_eta_single_b_signal_cuts.png", series));
    View mass_view = PrepareView(fin, "h_closure_signal_minv_", false, "opposite-sign pairs in the single-b signal region",
                                 outdir + "closure_minv_single_b_signal_cuts.png", series);
    // the eta^pair figures (all opposite-sign, signal region) share their ratio ranges panel by panel
    std::vector<View*> eta_group;
    for (View& V : eta_views) eta_group.push_back(&V);
    SetSharedRatioRanges(eta_group);
    SetSharedRatioRanges({&mass_view});
    for (View& V : eta_views) DrawView(V, cfg, wp_text);
    DrawView(mass_view, cfg, wp_text);
    fin->Close();
}
