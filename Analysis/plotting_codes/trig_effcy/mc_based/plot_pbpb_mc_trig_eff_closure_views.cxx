// =============================================================================
// plot_pbpb_mc_trig_eff_closure_views.cxx
//
// Pb+Pb (HIJING overlay FULL) union-trigger MC closure of the D20 opposite-sign dR procedure (user 2026-11-24,
// docs/tracking/pbpb_overlay_full_efficiencies.md D20), in the pp layout of pp_trigger_efficiency/mc_based/closure/, one centrality
// class per call. Input: FillPbPbMCTrigEffClosure.cxx output `_union_d20_nocorr_2eta`. Drawn series (keys of the file):
//     w = 1/p,  p = eps_dR^single(dR) (eps1 + eps2) - eps1 eps2 eps_dR^cross(dR),  NOMINAL form / NOMINAL form on the D20 cells
//     (D22 roles, dr_correction_sample_cfg.h DrCorrPbPbNominalForm: polyu_enh_rp05; form systematic DrCorrPbPbFormSystForm: expo_enh),
//   "optA_nom"   dR-corrected with the nominal-form fits wherever a fit is available (incl. > 52.23 GeV)
//   "nodr"       p = eps1 + eps2 - eps1 eps2 (no dR correction at all)
//   "optA_syst"  the same with the form-systematic fits (USER 2026-11-25: both forms drawn)
// D21 (user 2026-11-24): no "option A / B" wording (the temporary nominal = fits below 52.23 GeV, no correction above, is read off the
// fit and no-dR series). "optB_nom" is in closure_values.txt only.
// The eta^pair / mass views are shown in coarse pair-pT bins ONLY (the analysis is pair-pT binned; no pT-integrated panel).
// Plot set <plots>/pbpb_trigger_efficiency/mc_based/opposite_sign/closure/ctr<lo>_<hi>/:
//   closure_pair_pt_{all_opposite_sign,single_b_signal_cuts}.png  pT dependence, 9 eta^pair panels
//   closure_pair_eta_{all_opposite_sign,single_b_signal_cuts}.png eta^pair dependence in pair-pT panels
//   closure_minv_single_b_signal_cuts.png                           mass dependence in pair-pT panels (signal only)
//   closure_values.txt  (per coarse pair-pT bin, inclusive and per eta^pair bin, every series)
// Pair-pT panels of the eta / mass views: every ParamsSet::pair_pt_coarse_bins cell.
// Upper pad: no-trigger and corrected spectra (width-scaled); lower pad: corrected / no trigger with the conditional
// (binomial-correct) error of dr_correction_ratio.h.
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_pbpb_mc_trig_eff_closure_views.cxx+(0)'      // ctr_bin 0..5 (PbPbBaseClass classes)
// =============================================================================
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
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

#include "dr_correction_ratio.h"
#include "dr_correction_sample_cfg.h"
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../../Utilities/CommonLogYRange.h"
#include "../../../Utilities/PairEtaPanelBins.h"

namespace PbPbClosureViews {

const std::string kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
struct Proc {
    std::string name;
    Color_t cor_col;
    Style_t cor_mk;
    std::string series;   // FillPbPbMCTrigEffClosure series key
};
// the drawn series (D20) and their legend texts; the file's combo_<key> must name these forms / options (checked)
struct DrawnSeries { std::string key, s3, s4, opt, legend; Color_t col; Style_t mk; };
inline const std::vector<DrawnSeries>& Drawn()
{
    const std::string nom = DrCorrPbPbNominalForm(), sys = DrCorrPbPbFormSystForm();
    // USER 2026-11-25: BOTH forms are drawn (nominal and form systematic; nothing is applied to data yet)
    static const std::vector<DrawnSeries> v = {
        {"optA_nom", nom, nom, "A", "#DeltaR-corrected (" + DrCorrFormShortText(nom) + " fits)", kBlue + 1, 20},
        {"optA_syst", sys, sys, "A", "#DeltaR-corrected (" + DrCorrFormShortText(sys) + " fits, " + DrCorrPbPbFormRoleText(sys) + ")", kMagenta + 1, 21},
        {"nodr", "", "", "", "no #DeltaR correction", kOrange + 7, 22}};
    return v;
}
const Color_t kDenCol = kBlack;
const Style_t kDenMk = 21;

TH2D* Get2(TFile* f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f->Get(n.c_str()));
    if (!h) throw std::runtime_error("pbpb closure views: missing '" + n + "' in " + f->GetName());
    return h;
}
void CheckSameAxis(const TAxis* a, const TAxis* b, const std::string& what)
{
    if (a->GetNbins() != b->GetNbins()) throw std::runtime_error("pbpb closure views: " + what + " bin counts differ");
    for (int i = 1; i <= a->GetNbins() + 1; ++i)
        if (std::fabs(a->GetBinLowEdge(i) - b->GetBinLowEdge(i)) > 1e-6 * std::max(1.0, std::fabs(a->GetBinLowEdge(i))))
            throw std::runtime_error("pbpb closure views: " + what + " edges differ");
}

struct Panel { int b1, b2; std::string label; };
struct Cell { TH1D *den = nullptr, *cor = nullptr, *rat = nullptr; };

Cell MakeCell(TFile* f, const std::string& series, const std::string& pre, bool along_x, const Panel& P, const std::string& tag)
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
    c.cor = proj("num_" + series, "_cor");
    TH1D* A = proj("A_" + series, "_A");
    TH1D* B = proj("B_" + series, "_B");
    c.rat = (TH1D*)c.cor->Clone((tag + "_rat").c_str());
    c.rat->SetDirectory(nullptr);
    c.rat->Divide(c.den);
    SetConditionalRatioErrors(c.rat, c.den, A, B);   // on UNSCALED histograms
    delete A; delete B;
    c.den->Scale(1.0, "width");
    c.cor->Scale(1.0, "width");
    return c;
}

TGraphErrors* Offset(const TH1D* h, double off, bool logx, Color_t col, Style_t mk, double xmax = 0.)
{
    auto* g = new TGraphErrors();
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
        if (!(h->GetBinContent(b) > 0.)) continue;
        const double lo = h->GetXaxis()->GetBinLowEdge(b), hi = h->GetXaxis()->GetBinUpEdge(b);
        if (xmax > 0. && hi > xmax * (1 + 1e-9)) continue;
        const double x = logx ? std::exp(0.5 * std::log(lo * hi) + off * std::log(hi / lo)) : 0.5 * (lo + hi) + off * (hi - lo);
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
    double xmax = 0.;
    std::vector<Panel> panels;
    std::vector<Proc> procs;
    std::vector<std::vector<Cell>> cells;   // [procedure][panel]
    std::vector<double> rlo, rhi;
};

Figure Prepare(const std::vector<TFile*>& f, const std::vector<Proc>& procs, const std::string& pre, bool along_x,
               const std::vector<Panel>& panels, const std::string& png, const std::string& headline,
               const std::string& xtitle, const std::string& ytitle, bool logx, bool logy, double xmax = 0.)
{
    Figure F;
    F.xmax = xmax; F.png = png; F.headline = headline; F.xtitle = xtitle; F.ytitle = ytitle;
    F.logx = logx; F.logy = logy; F.panels = panels; F.procs = procs;
    F.rlo.assign(panels.size(), 1.0); F.rhi.assign(panels.size(), 1.0);
    F.cells.resize(f.size());
    for (size_t k = 0; k < f.size(); ++k)
        for (size_t ip = 0; ip < panels.size(); ++ip) {
            Cell c = MakeCell(f[k], procs[k].series, pre, along_x, panels[ip], Form("%s_k%zu_p%zu", gSystem->BaseName(png.c_str()), k, ip));
            for (int b = 1; b <= c.rat->GetNbinsX(); ++b)
                if (c.rat->GetBinContent(b) > 0. && (xmax <= 0. || c.rat->GetXaxis()->GetBinUpEdge(b) <= xmax * (1 + 1e-9))) {
                    const double e = along_x ? 0. : c.rat->GetBinError(b);   // pT views: central values; eta/mass: whole bars
                    F.rlo[ip] = std::min(F.rlo[ip], c.rat->GetBinContent(b) - e);
                    F.rhi[ip] = std::max(F.rhi[ip], c.rat->GetBinContent(b) + e);
                }
            F.cells[k].push_back(c);
        }
    // one ratio range per panel (pp rule 2026-11-13)
    for (size_t ip = 0; ip < panels.size(); ++ip) {
        double lo = F.rlo[ip], hi = F.rhi[ip];
        if (hi - lo < 0.04) { const double m = 0.5 * (lo + hi); lo = m - 0.02; hi = m + 0.02; }
        const double pad = 0.08 * (hi - lo);
        F.rlo[ip] = lo - pad; F.rhi[ip] = hi + pad;
    }
    return F;
}

void Draw(Figure& F, const std::string& sample_text, const std::vector<std::string>& defs)
{
    const int np = (int)F.panels.size(), nk = (int)F.procs.size();
    const int ncol = (int)std::ceil(std::sqrt((double)np));
    const int nrow = (int)std::ceil((double)np / ncol);
    const double head = 0.1915;   // title + legend + 6 definition lines (0.0165 per line)
    const std::string tag = gSystem->BaseName(F.png.c_str());
    TCanvas c(("c_" + tag).c_str(), "", 1800, 1800);
    std::vector<TObject*> keep;
    // horizontal offsets (fraction of the bin width): the no-trigger reference first, then the nk corrected series
    if (nk < 1 || nk > 3) throw std::runtime_error("pbpb closure views: 1-3 series per figure");
    const double den_off = -0.24;
    const double off_of[3] = {-0.08, +0.08, +0.24};
    int n_nonpos = 0;

    if (F.logy) {
        std::vector<TH1*> all;
        for (int k = 0; k < nk; ++k)
            for (auto& cl : F.cells[k])
                for (TH1D* h : {cl.den, cl.cor}) {
                    TH1D* t = (TH1D*)h->Clone(); t->SetDirectory(nullptr);
                    if (F.xmax > 0.)
                        for (int b = 1; b <= t->GetNbinsX() + 1; ++b)
                            if (t->GetXaxis()->GetBinUpEdge(b) > F.xmax * (1 + 1e-9)) { t->SetBinContent(b, 0.); t->SetBinError(b, 0.); }
                    all.push_back(t);
                }
        ApplyCommonLogYRange(all);
        for (int k = 0; k < nk; ++k)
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
        pu->SetTopMargin(F.logy ? 0.05 : 0.10); pu->SetBottomMargin(0.02);
        pl->SetTopMargin(0.02); pl->SetBottomMargin(0.32);
        pu->Draw(); pl->Draw();

        pu->cd();
        if (F.logy) pu->SetLogy(1);
        TH1D* fr = (TH1D*)F.cells[0][ip].den->Clone(Form("fr_%s_%d", tag.c_str(), ip));
        fr->SetDirectory(nullptr); fr->Reset("ICES"); fr->SetTitle("");
        if (!F.logy) {
            double ymax = 0.;
            for (int k = 0; k < nk; ++k)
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
        {
            auto* g = Offset(F.cells[0][ip].den, den_off, F.logx, kDenCol, kDenMk, F.xmax);
            g->Draw("P SAME"); keep.push_back(g);
        }
        for (int k = 0; k < nk; ++k) {
            auto* g = Offset(F.cells[k][ip].cor, off_of[k], F.logx, F.procs[k].cor_col, F.procs[k].cor_mk, F.xmax);
            g->Draw("P SAME"); keep.push_back(g);
        }
        TLatex tl; tl.SetNDC(); tl.SetTextFont(42); tl.SetTextSize(0.068);
        tl.DrawLatex(F.logy ? 0.27 : 0.26, F.logy ? 0.08 : 0.81, F.panels[ip].label.c_str());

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
        if (F.logx) { fl->GetXaxis()->SetMoreLogLabels(); fl->GetXaxis()->SetNoExponent(); }
        fl->Draw("AXIS");
        keep.push_back(fl);
        auto* ln = new TLine(fl->GetXaxis()->GetXmin(), 1.0, F.xmax > 0. ? F.xmax : fl->GetXaxis()->GetXmax(), 1.0);
        ln->SetLineStyle(2); ln->SetLineColor(kGray + 2); ln->Draw(); keep.push_back(ln);
        for (int k = 0; k < nk; ++k) {
            auto* g = Offset(F.cells[k][ip].rat, off_of[k], F.logx, F.procs[k].cor_col, F.procs[k].cor_mk, F.xmax);
            g->Draw("P SAME"); keep.push_back(g);
            // bins with MC pairs but corrected <= 0 (no pair fired, or p <= 0 in the weight): never dropped silently --
            // an open down-triangle at the pad bottom, counted in the header
            const TH1D* r = F.cells[k][ip].rat;
            const TH1D* dn = F.cells[k][ip].den;
            for (int b = 1; b <= r->GetNbinsX(); ++b) {
                const double lo = r->GetXaxis()->GetBinLowEdge(b), hi = r->GetXaxis()->GetBinUpEdge(b);
                if (F.xmax > 0. && hi > F.xmax * (1 + 1e-9)) continue;
                if (!(dn->GetBinContent(b) > 0.) || r->GetBinContent(b) > 0.) continue;
                ++n_nonpos;
                const double x = F.logx ? std::exp(0.5 * std::log(lo * hi) + off_of[k] * std::log(hi / lo)) : 0.5 * (lo + hi) + off_of[k] * (hi - lo);
                auto* m = new TGraph(1); m->SetPoint(0, x, F.rlo[ip] + 0.06 * (F.rhi[ip] - F.rlo[ip]));
                m->SetMarkerStyle(32); m->SetMarkerSize(1.6); m->SetMarkerColor(F.procs[k].cor_col);
                m->Draw("P SAME"); keep.push_back(m);
            }
        }
    }

    c.cd();
    TLatex hd; hd.SetNDC(); hd.SetTextFont(42);
    hd.SetTextSize(0.0160);
    hd.DrawLatex(0.03, 0.980, (sample_text + ", Tight muons, " + F.headline).c_str());
    auto* leg = new TLegend(0.03, 0.918, 0.99, 0.974);   // 2 columns: the long "corrected: ..." entries need the width
    leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.0130);
    {
        auto* gd = Offset(F.cells[0][0].den, 0., false, kDenCol, kDenMk); keep.push_back(gd);
        leg->AddEntry(gd, "no trigger requirement", "pe");
    }
    for (int k = 0; k < nk; ++k) {
        auto* gc = Offset(F.cells[k][0].cor, 0., false, F.procs[k].cor_col, F.procs[k].cor_mk); keep.push_back(gc);
        leg->AddEntry(gc, ("mu4 (either leg), " + F.procs[k].name).c_str(), "pe");
    }
    leg->Draw(); keep.push_back(leg);
    hd.SetTextSize(0.0122);
    double y = 0.903;
    for (const auto& d : defs) { hd.DrawLatex(0.03, y, d.c_str()); y -= 0.0165; }
    if (n_nonpos > 0)
        hd.DrawLatex(0.03, y, Form("%d bin(s) with MC pairs but corrected #leq 0 (no pair fired, or p #leq 0): open #nabla at the ratio-pad bottom", n_nonpos));
    c.SaveAs(F.png.c_str());
    std::cout << "  wrote " << F.png << std::endl;
    for (auto* o : keep) delete o;
}

}  // namespace PbPbClosureViews

void plot_pbpb_mc_trig_eff_closure_views(int ctr_bin = 0, bool use_tight_wp = true)
{
    using namespace PbPbClosureViews;
    if (!use_tight_wp) throw std::invalid_argument("plot_pbpb_mc_trig_eff_closure_views: the Pb+Pb closure exists for Tight only");
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    const DrCorrSample cfg = GetDrCorrSample("overlay", use_tight_wp, 24, ctr_bin);
    const std::string od = DrCorrD18PlotBase(cfg, use_tight_wp) + Form("opposite_sign/closure/ctr%d_%d/", cfg.ctr_lo, cfg.ctr_hi);
    if (od.rfind(kDataArea, 0) != 0) throw std::runtime_error("pbpb closure views: output outside the data area: " + od);

    const std::string pf = DrCorrClosureFile(cfg, use_tight_wp, "_union_d20_" + std::string(DrCorrD18Mode()));
    std::unique_ptr<TFile> f3(TFile::Open(pf.c_str(), "READ"));
    if (!f3 || f3->IsZombie()) throw std::runtime_error("cannot open " + pf);
    auto barrel_edge_of = [](TFile& fe, const std::string& nm) {   // D31: the edge the closure evaluated (stamped by the filler)
        auto* t = dynamic_cast<TNamed*>(fe.Get(DrCorrClosureBarrelEdgeKey()));
        if (!t) throw std::runtime_error(std::string("no ") + DrCorrClosureBarrelEdgeKey() + " in " + nm + " -- rerun FillPbPbMCTrigEffClosure");
        return TString(t->GetTitle()).Atof();
    };
    std::vector<Proc> procs;
    std::vector<std::string> all_series = {"nodr"};   // for closure_values.txt: nodr + every series of the file
    {
        auto* fk = dynamic_cast<TNamed*>(f3->Get("form_combos"));
        if (!fk) throw std::runtime_error("pbpb closure views: no form_combos in " + pf + " -- refill (D20)");
        std::string keys = fk->GetTitle(), k;
        for (size_t a2 = 0; a2 <= keys.size(); ++a2)
            if (a2 == keys.size() || keys[a2] == ',') { if (!k.empty()) all_series.push_back(k); k.clear(); } else k += keys[a2];
        for (const auto& d : Drawn()) {
            if (d.key != "nodr") {
                auto* fc = dynamic_cast<TNamed*>(f3->Get(("combo_" + d.key).c_str()));
                if (!fc) throw std::runtime_error("pbpb closure views: no combo_" + d.key + " in " + pf);
                if (std::string(fc->GetTitle()) != d.s3 + "|" + d.s4 + "|" + d.opt)
                    throw std::runtime_error("pbpb closure views: combo_" + d.key + " = '" + fc->GetTitle() + "', expected " + d.s3 + "|" + d.s4 + "|" + d.opt);
            }
            procs.push_back({d.legend, d.col, d.mk, d.key});
        }
    }

    // panels: 9 eta^pair (pT views), whole axis + coarse pair-pT cells (eta / mass views)
    static const CommonEffcyConfig ecfg{};
    const auto& er = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
    TH2D* h0 = Get2(f3.get(), "h_closure_signal_den");
    if (h0->GetNbinsY() != (int)er.size()) throw std::runtime_error("eta axis != pair_eta_proj_ranges_coarse_incl_gap");
    PairEtaPanels::CheckPanelsMatchFiducialCut();
    std::vector<Panel> eta_panels;
    for (int iz = 1; iz <= (int)er.size(); ++iz) {
        PairEtaPanels::CheckAxisAligned(h0->GetYaxis(), er[iz - 1], iz, iz, "plot_pbpb_mc_trig_eff_closure_views");
        eta_panels.push_back({iz, iz, Form("%.1f < #eta^{pair} < %.1f", er[iz - 1].first, er[iz - 1].second)});
    }
    static const ParamsSet pms{};
    const auto& cpt = pms.pair_pt_coarse_bins;
    if ((int)cpt.size() - 1 != ParamsSet::N_COARSE_PAIR_PT_BINS) throw std::runtime_error("pair_pt_coarse_bins size");
    const TAxis* ax = h0->GetXaxis();
    auto edge_bin = [&](double e, bool upper) {
        for (int b = 1; b <= ax->GetNbins() + 1; ++b)
            if (std::fabs(ax->GetBinLowEdge(b) - e) < 1e-6 * e) return upper ? b - 1 : b;
        throw std::runtime_error(Form("coarse pair-pT edge %g is not a closure-axis edge", e));
    };
    std::vector<Panel> pt_panels;   // coarse pair-pT bins only (D21: no pT-integrated panel)
    for (size_t k = 0; k + 1 < cpt.size(); ++k)
        pt_panels.push_back({edge_bin(cpt[k], false), edge_bin(cpt[k + 1], true), Form("%.4g < p_{T}^{pair} < %.4g GeV", cpt[k], cpt[k + 1])});
    const auto me = ParamsSet::SignalMinvRecoEffcyBins();
    TH2D* hm = Get2(f3.get(), "h_closure_signal_minv_den");
    if (hm->GetNbinsY() != (int)me.size() - 1) throw std::runtime_error("mass axis != SignalMinvRecoEffcyBins");
    for (int i = 0; i < (int)me.size(); ++i)
        if (std::fabs(hm->GetYaxis()->GetBinLowEdge(i + 1) - me[i]) > 1e-6) throw std::runtime_error("mass edges");
    CheckSameAxis(hm->GetXaxis(), h0->GetXaxis(), "minv vs eta pT axis");

    const std::vector<std::string> cA = DrCorrD20CellText(barrel_edge_of(*f3, pf));
    std::vector<std::string> defs = {
        "w = 1/p,   p = #varepsilon_{#DeltaR}^{single}(#DeltaR) (#varepsilon_{1} + #varepsilon_{2}) #minus #varepsilon_{1}#varepsilon_{2} #varepsilon_{#DeltaR}^{cross}(#DeltaR),   "
        "#varepsilon = overlay MC single-muon mu4 efficiency of this centrality class (0.1 q#eta bins, fit)",
        "#varepsilon_{#DeltaR}^{cross} = P(both legs mu4 | #DeltaR) / (#varepsilon_{1}#varepsilon_{2}),   #varepsilon_{#DeltaR}^{single} = P(leg mu4 | pair, #DeltaR) / #varepsilon_{leg},   "
        "f(#DeltaR) for #DeltaR < 1, f(1) above, A #geq 0;   #DeltaR < #DeltaR_{1} (first point): min[f(#DeltaR), f(#DeltaR_{1})]",   // D27
        cA.at(0),
        cA.at(1), cA.at(2),
        // both fit forms on a line of their own (user 2026-11-25: both drawn; review it.1: one line overflowed the canvas)
        std::string(DrCorrFormShortText(DrCorrPbPbNominalForm())) + " (" + DrCorrPbPbFormRoleText(DrCorrPbPbNominalForm()) + "): "
        + DrCorrEnhFormEqText(DrCorrPbPbNominalForm()) + ";   " + DrCorrFormShortText(DrCorrPbPbFormSystForm()) + " ("
        + DrCorrPbPbFormRoleText(DrCorrPbPbFormSystForm()) + "): " + DrCorrEnhFormEqText(DrCorrPbPbFormSystForm())};
    const bool top_ctr = DrCorrCtrHasTopClass(cfg);   // the b < 12 fm class -> "*" + footnote
    const std::string ctr_text = Form("Pythia8 + HIJING overlay, Pb+Pb 2024 conditions, %d-%d%%%s", cfg.ctr_lo, cfg.ctr_hi, top_ctr ? "*" : "");
    if (top_ctr) defs.at(4) += std::string("        ") + DrCorrMCCtrFootnote();
    const std::string all_os = "all opposite-sign muon pairs", sig = "opposite-sign pairs in the single-b signal region";
    const std::string ylab_pt = "d#sigma/dp_{T}^{pair} [nb/GeV]", ylab_eta = "d#sigma/d#eta^{pair} [nb]", ylab_m = "d#sigma/dm_{#mu#mu} [nb/GeV]";

    gSystem->mkdir(od.c_str(), kTRUE);
    const std::vector<TFile*> F3(procs.size(), f3.get());
    std::vector<Figure> figs;
    figs.push_back(Prepare(F3, procs, "h_closure_all_os_", true, eta_panels, od + "closure_pair_pt_all_opposite_sign.png",
                           all_os, "p_{T}^{pair} [GeV]", ylab_pt, true, true));
    figs.push_back(Prepare(F3, procs, "h_closure_signal_", true, eta_panels, od + "closure_pair_pt_single_b_signal_cuts.png",
                           sig, "p_{T}^{pair} [GeV]", ylab_pt, true, true));
    figs.push_back(Prepare(F3, procs, "h_closure_all_os_", false, pt_panels, od + "closure_pair_eta_all_opposite_sign.png",
                           all_os, "#eta^{pair}", ylab_eta, false, false));
    figs.push_back(Prepare(F3, procs, "h_closure_signal_", false, pt_panels, od + "closure_pair_eta_single_b_signal_cuts.png",
                           sig, "#eta^{pair}", ylab_eta, false, false));
    figs.push_back(Prepare(F3, procs, "h_closure_signal_minv_", false, pt_panels, od + "closure_minv_single_b_signal_cuts.png",
                           sig, "m_{#mu#mu} [GeV]", ylab_m, false, false));
    for (Figure& F : figs) Draw(F, ctr_text, defs);

    // the numbers per coarse pair-pT bin, inclusive in eta^pair and per eta^pair bin, every series of the file,
    // conditional error sqrt(A - R B)/D
    const std::string txt = od + "closure_values.txt";
    std::ofstream out(txt);
    out << "# series: nodr = no dR correction; optA_nom = dR-corrected with the " << DrCorrPbPbNominalForm() << " fits (D22 nominal form) wherever\n"
           "# available; optB_nom = D21 temporary nominal (" << DrCorrPbPbNominalForm() << " fits, NO dR correction for pair pT > " << DrCorrD20OptionPtMin()
        << " GeV); optA_syst = " << DrCorrPbPbFormSystForm() << " fits (D22 form systematic)\n";
    auto cval = [&](const char* s, const std::string& k, int b1, int b2, int z1, int z2) -> std::string {
        const double D = Get2(f3.get(), Form("h_closure_%s_den", s))->Integral(b1, b2, z1, z2);
        if (!(D > 0.)) return "      n/a      ";
        const double N = Get2(f3.get(), Form("h_closure_%s_num_%s", s, k.c_str()))->Integral(b1, b2, z1, z2);
        const double A = Get2(f3.get(), Form("h_closure_%s_A_%s", s, k.c_str()))->Integral(b1, b2, z1, z2);
        const double B = Get2(f3.get(), Form("h_closure_%s_B_%s", s, k.c_str()))->Integral(b1, b2, z1, z2);
        const double R = N / D;
        return Form(" %.4f +- %.4f", R, std::sqrt(std::max(0.0, A - R * B)) / D);
    };
    std::vector<std::pair<double, double>> ranges;   // every coarse pair-pT bin (the analysis is pair-pT binned)
    for (size_t k = 0; k + 1 < cpt.size(); ++k) ranges.push_back({cpt[k], cpt[k + 1]});
    for (const auto& rg : ranges) {
        const int b1 = edge_bin(rg.first, false), b2 = edge_bin(rg.second, true);
        for (const char* s : {"all_os", "signal"}) {
            TH2D* d = Get2(f3.get(), Form("h_closure_%s_den", s));
            const int ny = d->GetNbinsY();
            out << Form("closure %s, %d-%d %%, %.4g-%.4g GeV, series:", s, cfg.ctr_lo, cfg.ctr_hi, rg.first, rg.second);
            for (const auto& k : all_series) out << " " << k;
            out << "\n  inclusive      ";
            for (const auto& k : all_series) out << cval(s, k, b1, b2, 1, ny);
            out << "\n";
            for (int iz = 1; iz <= ny; ++iz) {
                out << Form("  [%5.1f,%5.1f) ", d->GetYaxis()->GetBinLowEdge(iz), d->GetYaxis()->GetBinUpEdge(iz));
                for (const auto& k : all_series) out << cval(s, k, b1, b2, iz, iz);
                out << "\n";
            }
        }
    }
    for (const auto& k : all_series)
        if (auto* cn = dynamic_cast<TNamed*>(f3->Get(("census_" + k).c_str()))) out << "census " << k << " (S3 S4 per pair-pT bin): " << cn->GetTitle() << "\n";
    out.close();
    std::cout << "plot_pbpb_mc_trig_eff_closure_views: " << cfg.ctr_lo << "-" << cfg.ctr_hi << " % -> " << od << " (+ " << txt << ")" << std::endl;
}
