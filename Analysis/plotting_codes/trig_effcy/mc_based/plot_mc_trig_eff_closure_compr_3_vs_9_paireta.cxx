// =============================================================================
// plot_mc_trig_eff_closure_compr_3_vs_9_paireta.cxx
//
// MC closure of the pp24 cross-section's 2mu4 trigger weight (the crossx HYBRID, eps_MC inputs) with the Step-3
// eps_dR cells grouped TWO WAYS, overlaid in the spectra and the ratio pads (user 2026-11-12,
// docs/tracking/mu4_fine_q_eta_no_dr_scale.md D46/D47):
//   "nocorr"       3 sign-folded |eta^pair| bins (crossx grouping until 2026-11-15; comparison since D50)
//   "nocorr_9eta"  9 signed eta^pair bins (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap; APPLIED since D50)
// Both with the APPLIED routing (DrCorrectionCrossxEvaluator: exponential, polynomial in DrCorrCrossxPolyCells, else
// interpolation; the 3-bin comparison takes the measured bins where both are rejected), the same 0.1-q*eta single-muon eps,
// opposite sign, eps_dR = f below dR = 1, f(1) above. Above the hybrid split both apply the SAME single-value pair
// efficiency, so only pair pT < the split is shown (pT views to the split; eta / mass views in the region-A cells).
// Same selection -> ONE no-trigger reference (checked bin by bin), two corrected series.
// Inputs: closure/mc_trig_eff_closure_pp24_full_{nocorr,nocorr_9eta}.root, series "crossx_hybrid".
// Output: plots/pp_trigger_efficiency/mc_based/closure/compr_3_vs_9_paireta_bin/
//   closure_pair_pt_{all_opposite_sign,single_b_signal_cuts}_below_pair_eff_split.png (9 eta^pair panels)
//   eta_mass_views/closure_pair_eta_{all_opposite_sign,single_b_signal_cuts}.png, closure_minv_single_b_signal_cuts.png
// Usage: root -l -b -q 'plot_mc_trig_eff_closure_compr_3_vs_9_paireta.cxx+'          (Tight; (false) = Medium, needs the Medium
//        9-eta closure with the hybrid series, which FillMCTrigEffClosure books for Tight only today)
// =============================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_ratio.h"   // THE conditional-error implementation
#include "dr_correction_apply.h"   // DrCorrCrossxPolyCellsText (the crossx polynomial cells)
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../../Utilities/CommonLogYRange.h"
#include "../../../Utilities/PairEtaPanelBins.h"
#include "../../../Utilities/Mu4FineQEta.h"

namespace {

const std::string kSampleDir = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/";
// WP (docs/muon_wp_registry.md): Tight = unsuffixed products (default), Medium = "_medium_wp" + output subdir medium/
std::string ClosureFile(bool tight, const std::string& mode_tag)
{
    return kSampleDir + "mc_trig_eff/closure/mc_trig_eff_closure_pp24_full" + (tight ? "" : "_medium_wp") + mode_tag + ".root";
}
std::string gWpText = "Tight muons";
const std::string kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
const std::string kOutBase = kDataArea + "pp_trigger_efficiency/mc_based/closure/compr_3_vs_9_paireta_bin/";
const std::string kSeries = "crossx_hybrid";

struct Proc {
    std::string name;          // legend text: the procedure in physics words (corrected spectrum)
    std::string sel;           // unused (one shared no-trigger reference)
    Color_t den_col, cor_col;
    Style_t den_mk, cor_mk;
    double off;                // horizontal offset, fraction of the bin width (keeps the error bars apart)
};
const Proc kProcs[2] = {
    {"#varepsilon_{#DeltaR} in 3 |#eta^{pair}| bins (sign folded)", "", kBlack, kGreen + 2, 21, 23, -0.12},
    {"#varepsilon_{#DeltaR} in 9 #eta^{pair} bins",                   "", kBlack, kRed + 1,   21, 20, +0.12},
};

TH2D* Get2(TFile* f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f->Get(n.c_str()));
    if (!h) throw std::runtime_error("closure compr: missing '" + n + "' in " + f->GetName());
    return h;
}

void CheckSameAxis(const TAxis* a, const TAxis* b, const std::string& what)
{
    if (a->GetNbins() != b->GetNbins())
        throw std::runtime_error("closure compr: " + what + " bin counts differ between the two procedures");
    for (int i = 1; i <= a->GetNbins() + 1; ++i)
        if (std::fabs(a->GetBinLowEdge(i) - b->GetBinLowEdge(i)) > 1e-6 * std::max(1.0, std::fabs(a->GetBinLowEdge(i))))
            throw std::runtime_error("closure compr: " + what + " edges differ between the two procedures");
}

// panel = a range of bins on the OTHER axis of the 2D closure histogram
struct Panel { int b1, b2; std::string label; };

// one panel of one procedure: no-trigger + corrected spectra (width-scaled) and the closure ratio
struct Cell { TH1D *den = nullptr, *cor = nullptr, *rat = nullptr; };

Cell MakeCell(TFile* f, const std::string& pre, bool along_x, const Panel& P, const std::string& tag)
{
    auto proj = [&](const std::string& n, const char* t) {
        TH2D* h = Get2(f, pre + n);
        TH1D* p = along_x ? h->ProjectionX((tag + t).c_str(), P.b1, P.b2, "e")
                          : h->ProjectionY((tag + t).c_str(), P.b1, P.b2, "e");
        p->SetDirectory(nullptr);
        return p;
    };
    Cell c;
    c.den = proj("den", "_den");
    c.cor = proj("num_epsmc_" + kSeries, "_cor");
    TH1D* A = proj("numA_epsmc_" + kSeries, "_A");
    TH1D* B = proj("numB_epsmc_" + kSeries, "_B");
    c.rat = (TH1D*)c.cor->Clone((tag + "_rat").c_str());
    c.rat->SetDirectory(nullptr);
    c.rat->Divide(c.den);
    SetConditionalRatioErrors(c.rat, c.den, A, B);   // on UNSCALED histograms (A, B scale differently)
    delete A; delete B;
    c.den->Scale(1.0, "width");
    c.cor->Scale(1.0, "width");
    return c;
}

// points at a horizontal offset inside their bin (log-x: in ln pT), empty bins skipped
TGraphErrors* Offset(const TH1D* h, double off, bool logx, Color_t col, Style_t mk, double xmax = 0.)
{
    auto* g = new TGraphErrors();
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
        if (!(h->GetBinContent(b) > 0.)) continue;
        const double lo = h->GetXaxis()->GetBinLowEdge(b), hi = h->GetXaxis()->GetBinUpEdge(b);
        if (xmax > 0. && hi > xmax * (1 + 1e-9)) continue;
        const double x = logx ? std::exp(0.5 * std::log(lo * hi) + off * std::log(hi / lo))
                              : 0.5 * (lo + hi) + off * (hi - lo);
        const int i = g->GetN();
        g->SetPoint(i, x, h->GetBinContent(b));
        g->SetPointError(i, 0., h->GetBinError(b));
    }
    g->SetMarkerColor(col); g->SetLineColor(col); g->SetMarkerStyle(mk); g->SetMarkerSize(1.0);
    return g;
}

struct Figure {
    std::string png, headline, xtitle, ytitle;
    bool logx = false, logy = false;
    double xmax = 0.;                 // > 0: x axis drawn (and ratio range taken) only up to here
    std::vector<Panel> panels;
    std::vector<Cell> cells[2];       // [procedure][panel]
    std::vector<double> rlo, rhi;     // ratio range per panel
};

Figure Prepare(TFile* const f[2], const std::string& pre, bool along_x, const std::vector<Panel>& panels,
               const std::string& png, const std::string& headline, const std::string& xtitle,
               const std::string& ytitle, bool logx, bool logy, double xmax = 0.)
{
    Figure F;
    F.xmax = xmax;
    F.png = png; F.headline = headline; F.xtitle = xtitle; F.ytitle = ytitle;
    F.logx = logx; F.logy = logy; F.panels = panels;
    CheckSameAxis(Get2(f[0], pre + "den")->GetXaxis(), Get2(f[1], pre + "den")->GetXaxis(), pre + " x");
    CheckSameAxis(Get2(f[0], pre + "den")->GetYaxis(), Get2(f[1], pre + "den")->GetYaxis(), pre + " y");
    F.rlo.assign(panels.size(), 1.0); F.rhi.assign(panels.size(), 1.0);
    for (int k = 0; k < 2; ++k)
        for (size_t ip = 0; ip < panels.size(); ++ip) {
            Cell c = MakeCell(f[k], pre, along_x, panels[ip], Form("%s_k%d_p%zu", gSystem->BaseName(png.c_str()), k, ip));
            for (int b = 1; b <= c.rat->GetNbinsX(); ++b)
                if (c.rat->GetBinContent(b) > 0. && (xmax <= 0. || c.rat->GetXaxis()->GetBinUpEdge(b) <= xmax * (1 + 1e-9))) {
                    // eta / mass views (few points per panel): the whole error bar inside the frame; pT views: central
                    // values (the statistics-limited top bins would otherwise set the range)
                    const double e = along_x ? 0. : c.rat->GetBinError(b);
                    F.rlo[ip] = std::min(F.rlo[ip], c.rat->GetBinContent(b) - e);
                    F.rhi[ip] = std::max(F.rhi[ip], c.rat->GetBinContent(b) + e);
                }
            F.cells[k].push_back(c);
        }
    return F;
}

// RATIO RANGE: the union of the central values (and 1) over every figure of the group, either per
// panel (eta / mass views: the top pair-pT panels are statistics-limited) or over all panels (pT view,
// as in plot_mc_trig_eff_closure.cxx). Every drawn central value is inside the frame.
void ShareRatioRanges(std::vector<Figure*> group, bool per_panel)
{
    const size_t np = group.front()->panels.size();
    double glo = 1.0, ghi = 1.0;
    for (const Figure* F : group)
        for (size_t ip = 0; ip < np; ++ip) { glo = std::min(glo, F->rlo[ip]); ghi = std::max(ghi, F->rhi[ip]); }
    for (size_t ip = 0; ip < np; ++ip) {
        double lo = glo, hi = ghi;
        if (per_panel) {
            lo = 1.0; hi = 1.0;
            for (const Figure* F : group) { lo = std::min(lo, F->rlo[ip]); hi = std::max(hi, F->rhi[ip]); }
        }
        if (hi - lo < 0.04) { const double m = 0.5 * (lo + hi); lo = m - 0.02; hi = m + 0.02; }
        const double pad = 0.08 * (hi - lo);
        for (Figure* F : group) { F->rlo[ip] = lo - pad; F->rhi[ip] = hi + pad; }
    }
}

void Draw(Figure& F, double psplit)
{
    const int np = (int)F.panels.size();
    const int ncol = (int)std::ceil(std::sqrt((double)np));
    const int nrow = (int)std::ceil((double)np / ncol);
    const double head = 0.18;   // header: identity, legend, 4 definition lines
    const std::string tag = gSystem->BaseName(F.png.c_str());
    TCanvas c(("c_" + tag).c_str(), "", 1800, 1800);
    std::vector<TObject*> keep;

    if (F.logy) {   // pT spectra: one log range common to the panels (CommonLogYRange property 2),
                    // taken over the DRAWN bins only (copies emptied beyond xmax), then carried to the frames
        std::vector<TH1*> all;
        for (int k = 0; k < 2; ++k)
            for (auto& cl : F.cells[k])
                for (TH1D* h : {cl.den, cl.cor}) {
                    TH1D* t = (TH1D*)h->Clone(); t->SetDirectory(nullptr);
                    if (F.xmax > 0.)
                        for (int b = 1; b <= t->GetNbinsX() + 1; ++b)
                            if (t->GetXaxis()->GetBinUpEdge(b) > F.xmax * (1 + 1e-9)) { t->SetBinContent(b, 0.); t->SetBinError(b, 0.); }
                    all.push_back(t);
                }
        ApplyCommonLogYRange(all);
        for (int k = 0; k < 2; ++k)
            for (auto& cl : F.cells[k]) { cl.den->SetMinimum(all[0]->GetMinimum()); cl.den->SetMaximum(all[0]->GetMaximum()); }
        for (TH1* t : all) delete t;
    }
    for (int ip = 0; ip < np; ++ip) {
        c.cd();
        const int col = ip % ncol, row = ip / ncol;
        const double x1 = col / (double)ncol, x2 = (col + 1) / (double)ncol;
        const double ytop = 1.0 - head - row * (1.0 - head) / nrow;
        const double ybot = 1.0 - head - (row + 1) * (1.0 - head) / nrow;
        const double ysplit = ybot + 0.38 * (ytop - ybot);
        auto* pu = new TPad(Form("pu_%s_%d", tag.c_str(), ip), "", x1, ysplit, x2, ytop);
        auto* pl = new TPad(Form("pl_%s_%d", tag.c_str(), ip), "", x1, ybot, x2, ysplit);
        for (TPad* p : {pu, pl}) {
            p->SetLeftMargin(0.22); p->SetRightMargin(0.03); p->SetTicks(1, 1);
            if (F.logx) p->SetLogx(1);
        }
        pu->SetTopMargin(F.logy ? 0.05 : 0.10); pu->SetBottomMargin(0.02);   // linear y: room for the x10^{n} exponent
        pl->SetTopMargin(0.02); pl->SetBottomMargin(0.32);
        pu->Draw(); pl->Draw();

        // ---- spectra ----
        pu->cd();
        if (F.logy) pu->SetLogy(1);   // pT spectrum: steeply falling power law on a log-binned axis
        TH1D* fr = (TH1D*)F.cells[0][ip].den->Clone(Form("fr_%s_%d", tag.c_str(), ip));
        fr->SetDirectory(nullptr); fr->Reset("ICES"); fr->SetTitle("");
        if (!F.logy) {   // linear: frame from 0 to above the highest point of the four series
            double ymax = 0.;
            for (int k = 0; k < 2; ++k)
                for (TH1D* h : {F.cells[k][ip].den, F.cells[k][ip].cor})
                    for (int b = 1; b <= h->GetNbinsX(); ++b) ymax = std::max(ymax, h->GetBinContent(b) + h->GetBinError(b));
            fr->SetMinimum(0.); fr->SetMaximum(1.40 * ymax);
        } else {
            fr->SetMinimum(F.cells[0][ip].den->GetMinimum()); fr->SetMaximum(F.cells[0][ip].den->GetMaximum());
        }
        fr->GetYaxis()->SetTitle(F.ytitle.c_str());
        fr->GetYaxis()->SetTitleSize(0.068); fr->GetYaxis()->SetLabelSize(0.058);
        fr->GetYaxis()->SetTitleOffset(1.50); fr->GetYaxis()->SetMaxDigits(3);
        fr->GetXaxis()->SetLabelSize(0.0);
        if (F.xmax > 0.) fr->GetXaxis()->SetRangeUser(fr->GetXaxis()->GetXmin(), F.xmax * (1 - 1e-9));
        fr->Draw("AXIS");
        keep.push_back(fr);
        {   // ONE no-trigger reference (identical in both files, checked)
            auto* g = Offset(F.cells[0][ip].den, 0., F.logx, kProcs[0].den_col, kProcs[0].den_mk, F.xmax);
            g->Draw("P SAME"); keep.push_back(g);
        }
        for (int k = 0; k < 2; ++k) {
            const Proc& P = kProcs[k];
            auto* g = Offset(F.cells[k][ip].cor, P.off, F.logx, P.cor_col, P.cor_mk, F.xmax);
            g->Draw("P SAME"); keep.push_back(g);
        }
        TLatex tl; tl.SetNDC(); tl.SetTextFont(42); tl.SetTextSize(0.068);
        tl.DrawLatex(F.logy ? 0.27 : 0.26, F.logy ? 0.08 : 0.81, F.panels[ip].label.c_str());   // linear: below the 0.10 top margin

        // ---- closure ratio: each procedure to ITS OWN no-trigger spectrum ----
        pl->cd();
        TH1D* fl = (TH1D*)F.cells[0][ip].rat->Clone(Form("fl_%s_%d", tag.c_str(), ip));
        fl->SetDirectory(nullptr); fl->Reset("ICES"); fl->SetTitle("");
        fl->SetMinimum(F.rlo[ip]); fl->SetMaximum(F.rhi[ip]);
        fl->GetYaxis()->SetTitle("corrected / no trigger");
        fl->GetYaxis()->SetNdivisions(505);
        fl->GetYaxis()->SetTitleSize(0.092); fl->GetYaxis()->SetLabelSize(0.088);
        fl->GetYaxis()->SetTitleOffset(1.10);
        fl->GetXaxis()->SetTitle(F.xtitle.c_str());
        fl->GetXaxis()->SetTitleSize(0.115); fl->GetXaxis()->SetLabelSize(0.098);
        fl->GetXaxis()->SetTitleOffset(1.0);
        if (F.xmax > 0.) fl->GetXaxis()->SetRangeUser(fl->GetXaxis()->GetXmin(), F.xmax * (1 - 1e-9));
        if (F.logx && F.xmax > 0.) { fl->GetXaxis()->SetMoreLogLabels(); fl->GetXaxis()->SetNoExponent(); }   // zoom: < 1 decade
        fl->Draw("AXIS");
        keep.push_back(fl);
        auto* ln = new TLine(fl->GetXaxis()->GetXmin(), 1.0, F.xmax > 0. ? F.xmax : fl->GetXaxis()->GetXmax(), 1.0);
        ln->SetLineStyle(2); ln->SetLineColor(kGray + 2); ln->Draw(); keep.push_back(ln);
        for (int k = 0; k < 2; ++k) {
            auto* g = Offset(F.cells[k][ip].rat, kProcs[k].off, F.logx, kProcs[k].cor_col, kProcs[k].cor_mk, F.xmax);
            g->Draw("P SAME"); keep.push_back(g);
        }
    }

    // ---- header: identity, legend, the two procedures' definitions ----
    c.cd();
    TLatex hd; hd.SetNDC(); hd.SetTextFont(42);
    hd.SetTextSize(0.0165);
    hd.DrawLatex(0.03, 0.980, ("Pythia8 pp, 5.36 TeV (2024 conditions), " + gWpText + ", " + F.headline).c_str());
    auto* leg = new TLegend(0.03, 0.925, 0.99, 0.970);
    leg->SetNColumns(3); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.0135);
    {
        auto* gd = Offset(F.cells[0][0].den, 0., false, kProcs[0].den_col, kProcs[0].den_mk);
        keep.push_back(gd);
        leg->AddEntry(gd, "no trigger requirement", "pe");
    }
    for (int k = 0; k < 2; ++k) {
        auto* gc = Offset(F.cells[k][0].cor, 0., false, kProcs[k].cor_col, kProcs[k].cor_mk);
        keep.push_back(gc);
        leg->AddEntry(gc, ("2mu4, corrected, " + kProcs[k].name).c_str(), "pe");
    }
    leg->Draw(); keep.push_back(leg);
    hd.SetTextSize(0.0128);
    hd.DrawLatex(0.03, 0.912, Form("p_{T}^{pair} < %.4g GeV:  w = 1 / [#varepsilon(p_{T,1}, q#eta_{1})  #varepsilon(p_{T,2}, q#eta_{2})  #varepsilon_{#DeltaR}(#DeltaR)],  "
                                   "#varepsilon = MC single-muon mu4 efficiency (0.1 q#eta bins, fit),  #varepsilon_{#DeltaR} = f(#DeltaR) for #DeltaR < 1, f(1) above", psplit));
    hd.DrawLatex(0.03, 0.891, "exponential  f = C + A e^{-(#DeltaR/#lambda)^{p}};   polynomial  f = C + u^{2}[A + a_{3}(u - 1) + a_{4}(u^{2} - 1)],  "
                              "u #equiv max(0, 1 - #DeltaR/R_{p}),  A #equiv f(0) - C");
    hd.DrawLatex(0.03, 0.869, ("f = exponential fit, else interpolation; " + DrCorrCrossxPolyCellsText() + ";").c_str());
    hd.DrawLatex(0.03, 0.848, "3 |#eta^{pair}| bins: the measured #varepsilon_{#DeltaR} where neither the fit nor the interpolation is accepted");
    c.SaveAs(F.png.c_str());
    std::cout << "  wrote " << F.png << std::endl;
    for (auto* o : keep) delete o;
}

}  // namespace

void plot_mc_trig_eff_closure_compr_3_vs_9_paireta(bool use_tight_wp = true)
{
    gWpText = use_tight_wp ? "Tight muons" : "Medium muons";
    const std::string kOutDir = kOutBase + (use_tight_wp ? "" : "medium/");
    const std::string kFile3 = ClosureFile(use_tight_wp, "_nocorr"), kFile9 = ClosureFile(use_tight_wp, "_nocorr_9eta");
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    if (kOutDir.rfind(kDataArea, 0) != 0) throw std::runtime_error("closure compr: output outside the data area");

    std::unique_ptr<TFile> f3(TFile::Open(kFile3.c_str(), "READ")), f9(TFile::Open(kFile9.c_str(), "READ"));
    if (!f3 || f3->IsZombie()) throw std::runtime_error("cannot open " + kFile3);
    if (!f9 || f9->IsZombie()) throw std::runtime_error("cannot open " + kFile9);
    // both files: the same applied single-muon eps (form token) and the crossx hybrid series
    auto form = [](TFile* f) { auto* t = dynamic_cast<TNamed*>(f->Get("mu4_eff_form")); return std::string(t ? t->GetTitle() : "ABSENT"); };
    const std::string want = std::string(Mu4FineQEta::DefaultFormName()) + "_fit_only";
    for (TFile* f : {f3.get(), f9.get()})
        if (form(f) != want) throw std::runtime_error(std::string("closure compr: ") + f->GetName() + " has mu4 eps form " + form(f) + ", expected " + want);
    TFile* const f[2] = {f3.get(), f9.get()};
    // ONE no-trigger reference: identical selection -> identical denominators, bin by bin
    for (const char* n : {"h_closure_all_os_den", "h_closure_signal_den", "h_closure_signal_minv_den"}) {
        TH2D* a = Get2(f[0], n); TH2D* b = Get2(f[1], n);
        CheckSameAxis(a->GetXaxis(), b->GetXaxis(), std::string(n) + " x");
        CheckSameAxis(a->GetYaxis(), b->GetYaxis(), std::string(n) + " y");
        for (int i = 0; i <= a->GetNbinsX() + 1; ++i)
            for (int j = 0; j <= a->GetNbinsY() + 1; ++j)
                if (std::fabs(a->GetBinContent(i, j) - b->GetBinContent(i, j)) > 1e-9 * std::fabs(a->GetBinContent(i, j)))
                    throw std::runtime_error(std::string("closure compr: ") + n + " differs between the two files -- not the same selection");
    }

    static const CommonEffcyConfig ecfg{};
    const auto& er = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
    TH2D* h0 = Get2(f[0], "h_closure_signal_den");
    if (h0->GetNbinsY() != (int)er.size()) throw std::runtime_error("closure compr: eta axis != pair_eta_proj_ranges_coarse_incl_gap");
    PairEtaPanels::CheckPanelsMatchFiducialCut();
    std::vector<Panel> eta_panels;
    for (int iz = 1; iz <= (int)er.size(); ++iz) {
        PairEtaPanels::CheckAxisAligned(h0->GetYaxis(), er[iz - 1], iz, iz, "plot_mc_trig_eff_closure_compr_3_vs_9_paireta");
        eta_panels.push_back({iz, iz, Form("%.1f < #eta^{pair} < %.1f", er[iz - 1].first, er[iz - 1].second)});
    }
    // pair-pT panels for the eta / mass views: region A (below the hybrid split) as a whole + its coarse cells
    static const ParamsSet pms{};
    const auto& cpt = pms.pair_pt_coarse_bins;
    if ((int)cpt.size() - 1 != ParamsSet::N_COARSE_PAIR_PT_BINS) throw std::runtime_error("closure compr: pair_pt_coarse_bins size");
    const double psplit = cpt.at(cpt.size() - 3);   // the hybrid's split (plot_mc_trig_eff_closure.cxx)
    const size_t n_a = cpt.size() - 3;               // region-A coarse cells
    const TAxis* ax = h0->GetXaxis();
    auto edge_bin = [&](double e, bool upper) {
        for (int b = 1; b <= ax->GetNbins() + 1; ++b)
            if (std::fabs(ax->GetBinLowEdge(b) - e) < 1e-6 * e) return upper ? b - 1 : b;
        throw std::runtime_error(Form("closure compr: coarse pair-pT edge %g is not a closure-axis edge", e));
    };
    std::vector<Panel> pt_panels = {{edge_bin(cpt.front(), false), edge_bin(psplit, true),
                                     Form("%.4g < p_{T}^{pair} < %.4g GeV", cpt.front(), psplit)}};
    for (size_t k = 0; k < n_a; ++k)
        pt_panels.push_back({edge_bin(cpt[k], false), edge_bin(cpt[k + 1], true),
                             Form("%.4g < p_{T}^{pair} < %.4g GeV", cpt[k], cpt[k + 1])});
    const auto me = ParamsSet::SignalMinvRecoEffcyBins();
    TH2D* hm = Get2(f[0], "h_closure_signal_minv_den");
    if (hm->GetNbinsY() != (int)me.size() - 1) throw std::runtime_error("closure compr: mass axis != SignalMinvRecoEffcyBins");
    for (int i = 0; i < (int)me.size(); ++i)
        if (std::fabs(hm->GetYaxis()->GetBinLowEdge(i + 1) - me[i]) > 1e-6) throw std::runtime_error("closure compr: mass edges");

    gSystem->mkdir((kOutDir + "eta_mass_views/").c_str(), kTRUE);
    const std::string all_os = "all opposite-sign muon pairs", sig = "opposite-sign pairs in the single-b signal region";
    Figure ptz_os  = Prepare(f, "h_closure_all_os_", true, eta_panels, kOutDir + "closure_pair_pt_all_opposite_sign_below_pair_eff_split.png",
                             all_os, "p_{T}^{pair} [GeV]", "d#sigma/dp_{T}^{pair} [nb/GeV]", true, true, psplit);
    Figure ptz_sig = Prepare(f, "h_closure_signal_", true, eta_panels, kOutDir + "closure_pair_pt_single_b_signal_cuts_below_pair_eff_split.png",
                             sig, "p_{T}^{pair} [GeV]", "d#sigma/dp_{T}^{pair} [nb/GeV]", true, true, psplit);
    Figure eta_os  = Prepare(f, "h_closure_all_os_", false, pt_panels, kOutDir + "eta_mass_views/closure_pair_eta_all_opposite_sign.png",
                             all_os, "#eta^{pair}", "d#sigma/d#eta^{pair} [nb]", false, false);
    Figure eta_sig = Prepare(f, "h_closure_signal_", false, pt_panels, kOutDir + "eta_mass_views/closure_pair_eta_single_b_signal_cuts.png",
                             sig, "#eta^{pair}", "d#sigma/d#eta^{pair} [nb]", false, false);
    Figure m_sig = Prepare(f, "h_closure_signal_minv_", false, pt_panels, kOutDir + "eta_mass_views/closure_minv_single_b_signal_cuts.png",
                           sig, "m_{#mu#mu} [GeV]", "d#sigma/dm_{#mu#mu} [nb/GeV]", false, false);
    // ONE ratio range per panel of each PNG (user 2026-11-13: the all-OS ratios are much tighter than the signal ones)
    for (Figure* F : {&ptz_os, &ptz_sig, &eta_os, &eta_sig, &m_sig}) ShareRatioRanges({F}, true);
    for (Figure* F : {&ptz_os, &ptz_sig, &eta_os, &eta_sig, &m_sig}) Draw(*F, psplit);

    // the numbers the figures are about: closure over region A, inclusive and per eta^pair bin
    const int b2 = edge_bin(psplit, true);
    for (const char* s : {"all_os", "signal"}) {
        printf("  closure %s, %.4g-%.4g GeV  [3 |eta^pair| bins | 9 eta^pair bins]\n", s, cpt.front(), psplit);
        TH2D* d = Get2(f[0], Form("h_closure_%s_den", s));
        TH2D* n3 = Get2(f[0], Form("h_closure_%s_num_epsmc_%s", s, kSeries.c_str()));
        TH2D* n9 = Get2(f[1], Form("h_closure_%s_num_epsmc_%s", s, kSeries.c_str()));
        const int ny = d->GetNbinsY();
        printf("    inclusive        %.4f | %.4f\n", n3->Integral(1, b2, 1, ny) / d->Integral(1, b2, 1, ny), n9->Integral(1, b2, 1, ny) / d->Integral(1, b2, 1, ny));
        for (int iz = 1; iz <= ny; ++iz)
            printf("    [%5.1f,%5.1f)   %.4f | %.4f\n", d->GetYaxis()->GetBinLowEdge(iz), d->GetYaxis()->GetBinUpEdge(iz),
                   n3->Integral(1, b2, iz, iz) / d->Integral(1, b2, iz, iz), n9->Integral(1, b2, iz, iz) / d->Integral(1, b2, iz, iz));
    }
}
