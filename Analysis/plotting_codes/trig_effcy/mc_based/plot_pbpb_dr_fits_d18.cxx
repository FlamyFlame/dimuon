// =================================================================================================
// plot_pbpb_dr_fits_d18.cxx -- Pb+Pb HIJING-overlay FULL Delta R fits of Step 3 (cross term) and Step 4 (single mu4) on the D18
// cells (user 2026-11-23, docs/tracking/pbpb_overlay_full_efficiencies.md D18): barrel / endcap |eta^pair| ("nocorr_2eta"), each
// pair-pT bin fitted in its centrality UNIT (DrCorrD18PtRules: own class in coarse pair-pT bins 1-4, 0-10 / 10-20 / 20-80 % in bin 5,
// 0-80 % in bins 6-8). Nothing is fitted here: the points are re-projected from the fit stage's own input histograms with the SAME
// function the fit used (DrCoarseCellGraph: coarse far-dR bins + N_eff >= 10 merging), the curves are the stored TF1s, and a fit is
// drawn only if the analysis ACCEPTS it (DrCorrFitOnlyCellAccepted, shared with the closure's evaluator); otherwise the cell shows
// its points only ("no fit" / "fit rejected").
//
// which = "os"  opposite sign, the production fits:
//         <plots>/pbpb_trigger_efficiency/mc_based/opposite_sign/<step fit dir>/<form>/pair_pt_<lo>_<hi>/ctr<a>_<b>.png
//         one PNG per (pair-pT bin, centrality unit of that bin), one subplot per |eta^pair| cell; ONE y range per pair-pT bin
//         (both cells, every unit) so the eta^pair and centrality dependence can be read across PNGs. + fit_acceptance.txt
//         (status per pair-pT bin x |eta^pair| cell x unit: A = applied, f = fit_ok 0, G = GoF p < 1e-3, C = baseline unusable).
// which = "ss"  the same-sign STUDY (same sign and opposite sign overlaid, centrality-integrated 0-80 %):
//         <...>/mc_based/same_sign/<step fit dir>/<form>/pair_pT_integrated/ctr0_80.png        (mode nocorr_2eta_ptint)
//         <...>/mc_based/same_sign/<step fit dir>/<form>/pair_pT_binned/pair_pt_<lo>_<hi>/ctr0_80.png  (mode nocorr_2eta)
//         one y range for both cells (and, in pair_pT_binned, for all pair-pT bins); points beyond it are arrowed and listed.
// Usage (from plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_pbpb_dr_fits_d18.cxx+(3, "expo_enh", "os")'     // step 3|4, form expo_enh|polyu_enh_rp05, which os|ss
// =================================================================================================
#include "plot_dr_correction_fits.cxx"   // MethodFormulaTex, ParIsFixed, ParAtLimit (one source for the canvas equation)
#include "dr_correction_apply.h"
#include "dr_correction_coarse_dr.h"

#include <TArrow.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <algorithm>
#include <fstream>
#include <memory>

namespace D18Plot {
const double kDrLo = 0.0, kDrHi = 1.0;          // the fit domain (fit_dr_corrections.cxx kFitLo / kFitHi)
const double kWellMeasured = 0.3;               // points with an error below this define the common y range (others may be arrowed)
const Color_t kColOS = kRed + 1, kColSS = kBlue + 1;
const Style_t kMkOS = 20, kMkSS = 22;

// One (unit, sign, mode) fit product + its input histograms.
struct Src {
    int unit = -1;
    std::string sign, mode;
    DrCorrSample cfg;
    std::unique_ptr<TFile> ffit, fh;
    TH3D *n = nullptr, *d = nullptr, *a = nullptr, *b = nullptr, *p = nullptr, *q = nullptr;
    DrAxisGroups Gpt, Geta;
    TH2D *hok = nullptr, *hchi = nullptr;
    double rp = -1.;
};
std::unique_ptr<Src> Load(int unit, int step, const std::string& form, const std::string& sign, const std::string& mode, bool use_tight_wp)
{
    auto s = std::make_unique<Src>();
    s->unit = unit; s->sign = sign; s->mode = mode;
    s->cfg = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, unit);
    const std::string fp = DrCorrFitFile(s->cfg, use_tight_wp, step, form, sign, mode);
    s->ffit.reset(TFile::Open(fp.c_str(), "READ"));
    if (!s->ffit || s->ffit->IsZombie()) throw std::runtime_error("plot_pbpb_dr_fits_d18: cannot open " + fp);
    const std::string hp = DrCorrHistFile(s->cfg, use_tight_wp, MCTrigEffPairPt::FileSuffix() + "_step" + std::to_string(step));
    s->fh.reset(TFile::Open(hp.c_str(), "READ"));
    if (!s->fh || s->fh->IsZombie()) throw std::runtime_error("plot_pbpb_dr_fits_d18: cannot open " + hp);
    const std::string pre = std::string(step == 3 ? "h_mc_dr_" : "h_mc_single_dr_") + sign + "_zoom_vs_pt_eta_";
    auto g3 = [&](const char* k, bool req) {
        auto* h = dynamic_cast<TH3D*>(s->fh->Get((pre + k).c_str()));
        if (!h && req) throw std::runtime_error("plot_pbpb_dr_fits_d18: missing " + pre + k + " in " + hp);
        return h;
    };
    s->n = g3("num", true); s->d = g3("denom", true); s->a = g3("errA", true); s->b = g3("errB", true);
    if (step == 4) { s->p = g3("covP", true); s->q = g3("covQ", true); }
    s->Gpt  = MakeDrPtGroups(s->n->GetYaxis(), mode);
    s->Geta = MakeDrEtaGroups(s->n->GetZaxis(), true, mode);
    s->hok  = dynamic_cast<TH2D*>(s->ffit->Get(Form("h_step%d_fit_ok", step)));
    s->hchi = dynamic_cast<TH2D*>(s->ffit->Get(Form("h_step%d_chi2ndf", step)));
    if (!s->hok || !s->hchi) throw std::runtime_error("plot_pbpb_dr_fits_d18: no fit_ok / chi2ndf map in " + fp);
    if (s->hok->GetNbinsX() != s->Gpt.n || s->hok->GetNbinsY() != s->Geta.n)
        throw std::runtime_error("plot_pbpb_dr_fits_d18: fit-file cells != the mode's grouping of " + hp);
    if (auto* pr = dynamic_cast<TNamed*>(s->ffit->Get("provenance"))) {
        const TString t = pr->GetTitle(); const Ssiz_t i = t.Index("Rp=");
        if (i >= 0) s->rp = TString(t(i + 3, 8)).Atof();
    }
    return s;
}
// The drawn content of one cell of one source.
struct Cell {
    TGraphErrors* g = nullptr;   // measured points (the fit's own input)
    TF1* f = nullptr;            // stored fit (may be null)
    bool accepted = false;
    std::string why;             // rejection reason
    double chi2ndf = -1.;
    char code = '?';             // A / f / G / C
};
Cell GetCell(Src& s, int step, int iy, int iz)
{
    Cell c;
    c.g = DrCoarseCellGraph(s.n, s.d, s.a, s.b, s.p, s.q, s.Gpt, s.Geta, iy, iz, step, kDrLo, kDrHi,
                            Form("d18_g_u%d_%s_%s_s%d_%d_%d", s.unit, s.sign.c_str(), s.mode.c_str(), step, iy, iz));
    c.f = dynamic_cast<TF1*>(s.ffit->Get(Form("f_step%d_pt%d_eta%d", step, iy, iz)));
    auto* gs = dynamic_cast<TGraphErrors*>(s.ffit->Get(Form("g_step%d_pt%d_eta%d", step, iy, iz)));
    // the re-projected points must be the fitted ones
    if (gs && gs->GetN() != c.g->GetN())
        throw std::runtime_error(Form("plot_pbpb_dr_fits_d18: unit %d %s cell (%d,%d): %d re-projected points vs %d fitted", s.unit,
                                      s.sign.c_str(), iy, iz, c.g->GetN(), gs->GetN()));
    for (int i = 0; gs && i < gs->GetN(); ++i)
        if (std::fabs(gs->GetY()[i] - c.g->GetY()[i]) > 1e-9 * std::max(1.0, std::fabs(gs->GetY()[i])))
            throw std::runtime_error("plot_pbpb_dr_fits_d18: re-projected point differs from the fitted one");
    const double ok = s.hok->GetBinContent(iy, iz);
    c.accepted = DrCorrFitOnlyCellAccepted(ok, c.f, gs, &c.why);
    c.chi2ndf = s.hchi->GetBinContent(iy, iz);
    c.code = c.accepted ? 'A' : (c.why == "fit_ok = 0" || c.why == "no TF1 stored") ? 'f' : (c.why == "GoF p < 1e-3") ? 'G' : 'C';
    return c;
}
std::string PtDirName(double lo, double hi) { return Form("pair_pt_%.1f_%.1f", lo, hi); }
std::string CtrName(const DrCorrSample& c) { return Form("ctr%d_%d", c.ctr_lo, c.ctr_hi); }
std::string EtaText(const DrAxisGroups& G, int iz) { return Form("%.3g < |#eta^{pair}| < %.3g", G.edges[iz - 1], G.edges[iz]); }
std::string EtaPlain(const DrAxisGroups& G, int iz) { return Form("%.3g < |eta^pair| < %.3g", G.edges[iz - 1], G.edges[iz]); }

// y range from accepted curves and well-measured points
// The accepted curve counts only between the first and last measured dR (a curve rising steeply where there are no points
// must not flatten every panel of a shared range; points beyond the range are arrowed and listed).
void Extend(double& lo, double& hi, const Cell& c)
{
    if (c.g->GetN() == 0) return;
    double xlo = c.g->GetX()[0], xhi = c.g->GetX()[0];
    for (int i = 0; i < c.g->GetN(); ++i) {
        xlo = std::min(xlo, c.g->GetX()[i]); xhi = std::max(xhi, c.g->GetX()[i]);
        if (c.g->GetEY()[i] < kWellMeasured) { lo = std::min(lo, c.g->GetY()[i] - c.g->GetEY()[i]); hi = std::max(hi, c.g->GetY()[i] + c.g->GetEY()[i]); }
    }
    if (c.accepted)
        for (int k = 0; k <= 100; ++k) { const double v = c.f->Eval(xlo + (xhi - xlo) * k / 100.); lo = std::min(lo, v); hi = std::max(hi, v); }
}
void FinalRange(double& lo, double& hi)
{
    if (!(hi > lo)) { lo = 0.5; hi = 1.5; }
    lo = std::min(lo, 1.0); hi = std::max(hi, 1.0);
    const double m = 0.08 * (hi - lo);
    lo -= m; hi += m;
}

struct PanelSeries { std::string legend; Color_t col; Style_t mk; Cell cell; };

// One canvas: header (3-4 lines), legend, one subplot per |eta^pair| cell with a parameter block per series.
void DrawCanvas(const std::string& png, const std::string& head1, const std::string& def_line, const std::string& eq1,
                const std::string& eq2, const std::vector<std::vector<PanelSeries>>& panels, const std::vector<std::string>& panel_titles,
                double ylo, double yhi, const std::string& ytitle)
{
    const int np = (int)panels.size();
    const double W = 760. * np, H = 760.;
    TCanvas c("c_d18", "", (int)W, (int)H);
    auto ny = [&](double px) { return 1.0 - px / H; };
    TLatex t; t.SetNDC(); t.SetTextFont(42);
    t.SetTextSize(22. / H); t.DrawLatex(0.015, ny(28), head1.c_str());
    t.SetTextSize(18. / H); t.DrawLatex(0.015, ny(56), def_line.c_str());
    t.DrawLatex(0.015, ny(80), eq1.c_str());
    if (!eq2.empty()) t.DrawLatex(0.015, ny(104), eq2.c_str());
    std::vector<std::string> offscale;
    auto* leg = new TLegend(0.015, ny(168), 0.985, ny(138));
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(18. / H);
    leg->SetNColumns(2 * (int)panels.front().size());
    for (const auto& s : panels.front()) {
        auto* gm = new TGraphErrors(); gm->SetMarkerStyle(s.mk); gm->SetMarkerColor(s.col); gm->SetLineColor(s.col);
        leg->AddEntry(gm, s.legend.c_str(), "lp");
        auto* lf = new TLine(); lf->SetLineColor(s.col); lf->SetLineWidth(2);
        leg->AddEntry(lf, ("fit, " + s.legend).c_str(), "l");
    }
    leg->Draw();
    const double top = ny(176);
    for (int ip = 0; ip < np; ++ip) {
        c.cd();
        const double x0 = (double)ip / np, x1 = (double)(ip + 1) / np;
        // annotation strip
        TLatex q; q.SetNDC(); q.SetTextFont(42);
        q.SetTextSize(21. / H); q.DrawLatex(x0 + 0.04 / np, top - 0.035, panel_titles[ip].c_str());
        q.SetTextSize(16. / H);
        const auto& ser = panels[ip];
        for (size_t is = 0; is < ser.size(); ++is) {
            const double xc = x0 + (0.10 + 0.45 * is) / np;
            double ty = top - 0.075;
            const double step = 0.027;
            q.SetTextColor(ser[is].col);
            q.DrawLatex(xc, ty, ser[is].legend.c_str()); ty -= step;
            const Cell& cl = ser[is].cell;
            if (!cl.accepted) { q.DrawLatex(xc, ty, cl.f && cl.why != "fit_ok = 0" ? "fit rejected" : "no fit"); q.SetTextColor(kBlack); continue; }
            TF1* f = cl.f;
            if (ParIsFixed(f, 0) && f->GetParameter(0) == 0.) { q.DrawLatex(xc, ty, "A = 0 (C only)"); ty -= step; }
            for (int k = 0; k < f->GetNpar(); ++k) {
                if (ParIsFixed(f, k)) continue;
                const char* pn = f->GetParName(k);
                const bool isC = std::string(pn) == "C";   // the baseline near 1: 3 decimals (%.3g prints 1.0049 as "1")
                q.DrawLatex(xc, ty, ParAtLimit(f, k) ? Form(isC ? "%s = %.3f (at limit)" : "%s = %.3g (at limit)", pn, f->GetParameter(k))
                                                     : Form(isC ? "%s = %.3f #pm %.3f" : "%s = %.3g #pm %.2g", pn, f->GetParameter(k), f->GetParError(k)));
                ty -= step;
            }
            if (cl.chi2ndf >= 0.) q.DrawLatex(xc, ty, Form("#chi^{2}/ndf = %.2f", cl.chi2ndf));
            q.SetTextColor(kBlack);
        }
        // frame pad
        c.cd();
        auto* pad = new TPad(Form("p%d", ip), "", x0, 0.0, x1, top - 0.24);
        pad->SetLeftMargin(0.16); pad->SetRightMargin(0.04); pad->SetTopMargin(0.03); pad->SetBottomMargin(0.19);
        pad->Draw(); pad->cd();
        auto* fr = pad->DrawFrame(kDrLo, ylo, kDrHi, yhi);
        fr->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})"); fr->GetYaxis()->SetTitle(ytitle.c_str());
        for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetLabelFont(43); ax->SetTitleFont(43); ax->SetLabelSize(22); ax->SetTitleSize(26); }
        fr->GetXaxis()->SetTitleOffset(1.05); fr->GetYaxis()->SetTitleOffset(1.7);
        auto* l1 = new TLine(kDrLo, 1., kDrHi, 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
        for (const auto& s : ser) {
            const Cell& cl = s.cell;
            auto* g = cl.g;
            g->SetMarkerStyle(s.mk); g->SetMarkerColor(s.col); g->SetLineColor(s.col); g->SetMarkerSize(1.1);
            // points inside the frame drawn as a graph; outside: arrow at the frame edge + listed
            auto* gin = new TGraphErrors();
            gin->SetMarkerStyle(s.mk); gin->SetMarkerColor(s.col); gin->SetLineColor(s.col); gin->SetMarkerSize(1.1);
            for (int i = 0; i < g->GetN(); ++i) {
                const double x = g->GetX()[i], y = g->GetY()[i], e = g->GetEY()[i];
                if (y >= ylo && y <= yhi) { const int k = gin->GetN(); gin->SetPoint(k, x, y); gin->SetPointError(k, 0., e); continue; }
                const bool up = y > yhi;
                auto* ar = new TArrow(x, up ? yhi - 0.10 * (yhi - ylo) : ylo + 0.10 * (yhi - ylo), x, up ? yhi : ylo, 0.012, "|>");
                ar->SetLineColor(s.col); ar->SetFillColor(s.col); ar->SetLineWidth(2); ar->Draw();
                offscale.push_back(Form("%s, %s, #DeltaR = %.2f: %.2f #pm %.2f", panel_titles[ip].c_str(), s.legend.c_str(), x, y, e));
            }
            if (gin->GetN()) gin->Draw("P same");
            if (cl.accepted) {
                // the stored TF1 evaluated (a Clone re-streams its TFormula, which fails on read-back fits)
                auto* fc = new TGraph();
                for (int k = 0; k <= 400; ++k) { const double x = kDrLo + (kDrHi - kDrLo) * k / 400.; fc->SetPoint(k, x, cl.f->Eval(x)); }
                fc->SetLineColor(s.col); fc->SetLineWidth(2); fc->Draw("L same");
            }
        }
        pad->RedrawAxis();
    }
    if (!offscale.empty()) {
        c.cd();
        std::string sub = "off scale: ";
        for (size_t i = 0; i < offscale.size() && i < 4; ++i) sub += offscale[i] + (i + 1 < offscale.size() && i < 3 ? ";  " : "");
        if (offscale.size() > 4) sub += Form(";  ... (%zu total)", offscale.size());
        TLatex o; o.SetNDC(); o.SetTextFont(42); o.SetTextSize(15. / H); o.SetTextColor(kGray + 3);
        o.DrawLatex(0.015, ny(126), sub.c_str());
    }
    gSystem->mkdir(gSystem->DirName(png.c_str()), kTRUE);
    c.SaveAs(png.c_str());
}
}  // namespace D18Plot

// use_tight_wp: Tight (DEFAULT, nominal) | Medium (the WP systematic; docs/muon_wp_registry.md) -- needs the Medium fits
void plot_pbpb_dr_fits_d18(int step = 3, std::string form = "expo_enh", std::string which = "os", bool use_tight_wp = true)
{
    using namespace D18Plot;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
    if (step != 3 && step != 4) throw std::invalid_argument("step must be 3 or 4");
    if (form != "expo_enh" && form != "polyu_enh_rp05") throw std::invalid_argument("form must be expo_enh | polyu_enh_rp05 (D15)");
    if (which != "os" && which != "ss") throw std::invalid_argument("which must be os | ss");

    const DrCorrSample c0 = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, 0);
    const std::string wp_text = use_tight_wp ? "Tight muons" : "Medium muons";
    const std::string base = DrCorrD18PlotBase(c0, use_tight_wp) + (which == "os" ? "opposite_sign/" : "same_sign/")
                           + DrCorrFitDir(c0.key, step) + "/" + form + "/";
    const std::string qtex = step == 3 ? c0.eps_dr_text : std::string("#varepsilon_{#DeltaR}^{single}");
    const std::string def_line = step == 3
        ? qtex + "(#DeltaR) #equiv P(both muons mu4-matched | #DeltaR) / (#varepsilon_{1}#varepsilon_{2}),   #varepsilon_{i} = #varepsilon^{mu4}(p_{T}^{i}, q^{i}#eta^{i})"
        : qtex + "(#DeltaR) #equiv P(leg fires the full mu4 chain | leg of a reco pair at #DeltaR) / #varepsilon^{mu4}(p_{T}, q#eta)";
    auto eqlines = [&](double rp) {
        auto e = MethodFormulaTex(form, true, form == "expo_enh" ? rp : -1.);
        if (form == "polyu_enh_rp05" && rp > 0.) e.second += Form(",   R_{p} = %.2g", rp);
        return e;
    };
    static const ParamsSet pms{};
    const auto& pte = pms.pair_pt_coarse_bins;
    if ((int)pte.size() - 1 != kDrCorrD18NPtBins) throw std::runtime_error("plot_pbpb_dr_fits_d18: pair-pT axis != the D18 rule's");
    auto sample_head = [&](const DrCorrSample& c) {   // cfg.sample_text with the unit's own centrality range
        const bool top = DrCorrCtrHasTopClass(c);   // includes the b < 12 fm class -> "*" + footnote
        return std::string(Form("Pythia8 + HIJING overlay, Pb+Pb #sqrt{s_{NN}} = 5.36 TeV, %d-%d%%%s (2024 conditions)%s", c.ctr_lo, c.ctr_hi,
                                top ? "*" : "", top ? (std::string("   ") + DrCorrMCCtrFootnote()).c_str() : ""));
    };

    if (which == "os") {
        gSystem->mkdir(base.c_str(), kTRUE);
        std::ofstream tab(base + "fit_acceptance.txt");
        tab << "# D18 opposite-sign dR fits, step " << step << ", form " << form << " (A = applied, f = fit_ok 0 / no fit, G = GoF p < 1e-3,"
            << " C = baseline C unusable)\n# pair pT [GeV] | |eta^pair| | unit (centrality) : status\n";
        for (int iy = 1; iy <= kDrCorrD18NPtBins; ++iy) {
            const std::vector<int>& units = DrCorrD18UnitsForPtBin(iy);
            std::vector<std::unique_ptr<Src>> srcs;
            std::vector<std::vector<Cell>> cells;   // [unit][iz-1]
            double lo = 1e9, hi = -1e9;
            for (int u : units) {
                srcs.push_back(Load(u, step, form, "os", DrCorrD18Mode(), use_tight_wp));
                Src& s = *srcs.back();
                if (std::fabs(s.Gpt.edges[iy - 1] - pte[iy - 1]) > 1e-6 * pte[iy - 1]) throw std::runtime_error("pair-pT edge mismatch");
                cells.emplace_back();
                for (int iz = 1; iz <= s.Geta.n; ++iz) { cells.back().push_back(GetCell(s, step, iy, iz)); Extend(lo, hi, cells.back().back()); }
            }
            FinalRange(lo, hi);
            for (size_t k = 0; k < units.size(); ++k) {
                Src& s = *srcs[k];
                std::vector<std::vector<PanelSeries>> panels; std::vector<std::string> titles;
                for (int iz = 1; iz <= s.Geta.n; ++iz) {
                    panels.push_back({{"opposite sign", kColOS, kMkOS, cells[k][iz - 1]}});
                    titles.push_back(EtaText(s.Geta, iz));
                    tab << Form("%6.1f-%6.1f | %s | %d (%d-%d%%) : %c %s\n", pte[iy - 1], pte[iy], EtaPlain(s.Geta, iz).c_str(), units[k],
                                s.cfg.ctr_lo, s.cfg.ctr_hi, cells[k][iz - 1].code, cells[k][iz - 1].why.c_str());
                }
                const auto eq = eqlines(s.rp);
                DrawCanvas(base + PtDirName(pte[iy - 1], pte[iy]) + "/" + CtrName(s.cfg) + ".png",
                           sample_head(s.cfg) + ", " + wp_text + ",   " + qtex + Form(",   %.4g < p_{T}^{pair} < %.4g GeV", pte[iy - 1], pte[iy]),
                           def_line, eq.first, eq.second, panels, titles, lo, hi, qtex);
            }
        }
        std::cout << "wrote " << base << "fit_acceptance.txt" << std::endl;
        return;
    }

    // ---- same-sign study: unit 0-80 %, both signs
    const int U = DrCorrD18IntegratedUnit();
    {
        const DrCorrSample cu = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, U);
        if ((int)cu.ctr_members.size() != DrCorrNCtrClasses(24)) throw std::runtime_error("DrCorrD18IntegratedUnit is not centrality-integrated");
    }
    std::ofstream tab;
    gSystem->mkdir(base.c_str(), kTRUE);
    tab.open(base + "fit_summary.txt");
    tab << "# D18 same-sign study, step " << step << ", form " << form << ", centrality-integrated; per cell and sign: status, fitted parameters\n";
    auto summarize = [&](const std::string& ptlab, const std::string& etalab, const std::string& sg, const Cell& c) {
        tab << ptlab << " | " << etalab << " | " << sg << " : " << c.code << " " << c.why;
        if (c.accepted) {
            for (int k = 0; k < c.f->GetNpar(); ++k)
                if (!ParIsFixed(c.f, k)) tab << Form("  %s=%.4g+-%.2g", c.f->GetParName(k), c.f->GetParameter(k), c.f->GetParError(k));
            tab << Form("  chi2/ndf=%.2f", c.chi2ndf);
        }
        tab << "\n";
    };
    // (a) pair-pT integrated
    {
        auto ss = Load(U, step, form, "ss", DrCorrD18PtIntMode(), use_tight_wp);
        auto os = Load(U, step, form, "os", DrCorrD18PtIntMode(), use_tight_wp);
        double lo = 1e9, hi = -1e9;
        std::vector<std::vector<PanelSeries>> panels; std::vector<std::string> titles;
        for (int iz = 1; iz <= ss->Geta.n; ++iz) {
            Cell cs = GetCell(*ss, step, 1, iz), co = GetCell(*os, step, 1, iz);
            Extend(lo, hi, cs); Extend(lo, hi, co);
            panels.push_back({{"same sign", kColSS, kMkSS, cs}, {"opposite sign", kColOS, kMkOS, co}});
            titles.push_back(EtaText(ss->Geta, iz));
            summarize(Form("%.1f-%.1f (integrated)", pte.front(), pte.back()), EtaPlain(ss->Geta, iz), "same sign", cs);
            summarize(Form("%.1f-%.1f (integrated)", pte.front(), pte.back()), EtaPlain(ss->Geta, iz), "opposite sign", co);
        }
        FinalRange(lo, hi);
        const auto eq = eqlines(os->rp);
        DrawCanvas(base + "pair_pT_integrated/" + CtrName(ss->cfg) + ".png",
                   sample_head(ss->cfg) + ", " + wp_text + ",   " + qtex + Form(",   %.4g < p_{T}^{pair} < %.4g GeV", pte.front(), pte.back()),
                   def_line, eq.first, eq.second, panels, titles, lo, hi, qtex);
    }
    // (b) pair-pT binned, one y range for all bins
    {
        auto ss = Load(U, step, form, "ss", DrCorrD18Mode(), use_tight_wp);
        auto os = Load(U, step, form, "os", DrCorrD18Mode(), use_tight_wp);
        std::vector<std::vector<std::vector<PanelSeries>>> all;
        double lo = 1e9, hi = -1e9;
        if (ss->Gpt.n != kDrCorrD18NPtBins) throw std::runtime_error("plot_pbpb_dr_fits_d18: same-sign pT cells != the coarse axis");
        for (int iy = 1; iy <= ss->Gpt.n; ++iy) {
            if (std::fabs(ss->Gpt.edges[iy - 1] - pte[iy - 1]) > 1e-6 * pte[iy - 1] || std::fabs(os->Gpt.edges[iy - 1] - pte[iy - 1]) > 1e-6 * pte[iy - 1])
                throw std::runtime_error("plot_pbpb_dr_fits_d18: pair-pT edge mismatch (same-sign study)");
            all.emplace_back();
            for (int iz = 1; iz <= ss->Geta.n; ++iz) {
                Cell cs = GetCell(*ss, step, iy, iz), co = GetCell(*os, step, iy, iz);
                Extend(lo, hi, cs); Extend(lo, hi, co);
                all.back().push_back({{"same sign", kColSS, kMkSS, cs}, {"opposite sign", kColOS, kMkOS, co}});
                summarize(Form("%.1f-%.1f", pte[iy - 1], pte[iy]), EtaPlain(ss->Geta, iz), "same sign", cs);
                summarize(Form("%.1f-%.1f", pte[iy - 1], pte[iy]), EtaPlain(ss->Geta, iz), "opposite sign", co);
            }
        }
        FinalRange(lo, hi);
        const auto eq = eqlines(os->rp);
        for (int iy = 1; iy <= ss->Gpt.n; ++iy) {
            std::vector<std::string> titles;
            for (int iz = 1; iz <= ss->Geta.n; ++iz) titles.push_back(EtaText(ss->Geta, iz));
            DrawCanvas(base + "pair_pT_binned/" + PtDirName(pte[iy - 1], pte[iy]) + "/" + CtrName(ss->cfg) + ".png",
                       sample_head(ss->cfg) + ", " + wp_text + ",   " + qtex + Form(",   %.4g < p_{T}^{pair} < %.4g GeV", pte[iy - 1], pte[iy]),
                       def_line, eq.first, eq.second, all[iy - 1], titles, lo, hi, qtex);
        }
    }
    std::cout << "wrote " << base << "fit_summary.txt" << std::endl;
}
