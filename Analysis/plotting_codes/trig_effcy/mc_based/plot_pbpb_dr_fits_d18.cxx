// =================================================================================================
// plot_pbpb_dr_fits_d18.cxx -- Pb+Pb HIJING-overlay FULL Delta R fits of Step 3 (cross term) and Step 4 (single mu4) on the D18
// cells (user 2026-11-23, docs/tracking/pbpb_overlay_full_efficiencies.md D18) with the D20 cell rule (user 2026-11-24,
// DrCorrD20CellRules): barrel / endcap |eta^pair| ("nocorr_2eta"), each (pair-pT bin, |eta| cell) fitted in its centrality UNIT (own
// class < 36.7 GeV; 36.7-52.2 GeV barrel 0-10 / 10-20 / 20-80 %, endcap 0-80 %; 0-80 % above, options A / B; endcap >= 74.2 GeV none).
// Every subplot states what the analysis APPLIES there (PbPbDrCorrD20Evaluator::Source -- the closure's own decision); the D20 (iii)
// neighbour-mean backup of an isolated rejected class is drawn as a dashed magenta line. Nothing is fitted here: the points are re-projected from the fit stage's own input histograms with the SAME
// function the fit used (DrCoarseCellGraph: coarse far-dR bins + N_eff >= 10 merging), the curves are the stored TF1s, and a fit is
// drawn only if the analysis ACCEPTS it (DrCorrFitOnlyCellAccepted, shared with the closure's evaluator); otherwise the cell shows
// its points only ("no fit" / "fit rejected").
//
// which = "os"  opposite sign, the production fits:
//         <plots>/pbpb_trigger_efficiency/mc_based/opposite_sign/<step fit dir>/<form>/pair_pt_<lo>_<hi>/ctr<a>_<b>.png
//         one PNG per (pair-pT bin, centrality unit of that bin), one subplot per |eta^pair| cell; ONE y range per pair-pT bin
//         (both cells, every unit) so the eta^pair and centrality dependence can be read across PNGs. + fit_acceptance.txt
//         (status per pair-pT bin x |eta^pair| cell x unit: A = applied, f = fit_ok 0, G = GoF p < 1e-3, C = baseline unusable).
// which = "ss_applied"  the same-sign correction AS APPLIED (D20 (iv), preliminary): 0-80 % SS per-pT fits with JOINT S3/S4 rejection
//         (PbPbDrCorrSSD20Evaluator); a jointly rejected cell shows the flat eps_dR = 1 in both steps' plots:
//         <...>/mc_based/same_sign/<step fit dir>/<form>/pair_pT_binned_applied_joint_rejection/pair_pt_<lo>_<hi>/ctr0_80.png
// which = "ss"  the same-sign STUDY (same sign and opposite sign overlaid, centrality-integrated 0-80 %):
//         <...>/mc_based/same_sign/<step fit dir>/<form>/pair_pT_integrated/ctr0_80.png        (mode nocorr_2eta_ptint)
//         <...>/mc_based/same_sign/<step fit dir>/<form>/pair_pT_binned/pair_pt_<lo>_<hi>/ctr0_80.png  (mode nocorr_2eta)
//         one y range for both cells (and, in pair_pT_binned, for all pair-pT bins); points beyond it are arrowed and listed.
// form: expo_enh | polyu_enh_rp05, or by D22 ROLE "nominal" | "form_syst" (DrCorrPbPbResolveForm, dr_correction_sample_cfg.h:
// nominal polyu_enh_rp05, form systematic expo_enh). The role of the drawn form is stated in every figure's definition line and table.
// Usage (from plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_pbpb_dr_fits_d18.cxx+(3, "nominal", "os")'     // step 3|4, form (or role), which os|ss|ss_applied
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
const Color_t kColOS = kRed + 1, kColSS = kBlue + 1, kColBackup = kMagenta + 1;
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
    TH2D *hcap = nullptr;   // D27: x1 of the cells capped below their first fitted point (0 = not capped)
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
    s->hcap = dynamic_cast<TH2D*>(s->ffit->Get(Form("h_step%d_lowdr_cap_x1", step)));
    if (!s->hcap) throw std::runtime_error("plot_pbpb_dr_fits_d18: no h_step" + std::to_string(step) + "_lowdr_cap_x1 (D27) in " + fp
                                           + " -- refit with the current fit_dr_corrections.cxx");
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
    double cap_x1 = 0.;          // D27: > 0 -> the stored fit is capped below this first-point dR
    // D20: what the analysis applies in this cell (drawn below the parameter block)
    std::string status;
    bool draw_fit = true;        // draw the accepted fit (false: the cell's fit is not what is applied)
    bool flat_one = false;       // draw the applied eps_dR = 1 as a line in the series colour
    TF1 *bk_lo = nullptr, *bk_hi = nullptr;   // neighbour-mean backup: (bk_lo + bk_hi)/2, dashed magenta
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
    c.cap_x1 = s.hcap->GetBinContent(iy, iz);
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
    const double W = 760. * std::max(np, 2), H = 760.;   // >= 2 panel widths: the header line needs ~1450 px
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
    bool any_backup = false, any_flat = false;
    for (const auto& ps : panels) for (const auto& s : ps) { any_backup = any_backup || s.cell.bk_lo; any_flat = any_flat || s.cell.flat_one; }
    leg->SetNColumns(2 * (int)panels.front().size() + (any_backup ? 1 : 0) + (any_flat ? 1 : 0));
    for (const auto& s : panels.front()) {
        auto* gm = new TGraphErrors(); gm->SetMarkerStyle(s.mk); gm->SetMarkerColor(s.col); gm->SetLineColor(s.col);
        leg->AddEntry(gm, s.legend.c_str(), "lp");
        auto* lf = new TLine(); lf->SetLineColor(s.col); lf->SetLineWidth(2);
        leg->AddEntry(lf, ("fit, " + s.legend).c_str(), "l");
    }
    if (any_backup) {
        auto* lb = new TLine(); lb->SetLineColor(kColBackup); lb->SetLineWidth(3); lb->SetLineStyle(9);
        leg->AddEntry(lb, "backup: (f_{lower} + f_{higher centrality neighbour})/2", "l");
    }
    if (any_flat) {
        auto* l1 = new TLine(); l1->SetLineColor(panels.front().front().col); l1->SetLineWidth(3); l1->SetLineStyle(7);
        leg->AddEntry(l1, "applied: #varepsilon_{#DeltaR} = 1 (joint rejection)", "l");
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
            double ty = top - 0.070;
            const double step = 0.024;   // 8 rows incl. the status line must end above the frame pad (top - 0.255)
            q.SetTextColor(ser[is].col);
            q.DrawLatex(xc, ty, ser[is].legend.c_str()); ty -= step;
            const Cell& cl = ser[is].cell;
            if (!cl.accepted) {
                q.DrawLatex(xc, ty, cl.f && cl.why != "fit_ok = 0" ? "fit rejected" : "no fit"); ty -= step;
                if (!cl.status.empty()) { q.SetTextSize(19. / H); q.SetTextColor(cl.bk_lo ? kColBackup : kBlack); q.DrawLatex(xc, ty, cl.status.c_str()); q.SetTextSize(16. / H); }
                q.SetTextColor(kBlack); continue;
            }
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
            if (cl.chi2ndf >= 0.) { q.DrawLatex(xc, ty, Form("#chi^{2}/ndf = %.2f", cl.chi2ndf)); ty -= step; }
            if (cl.cap_x1 > 0.) { q.DrawLatex(xc, ty, Form("capped below #DeltaR_{1} = %.3f", cl.cap_x1)); ty -= step; }   // D27
            if (!cl.status.empty()) { q.SetTextSize(19. / H); q.SetTextColor(kBlack); q.DrawLatex(xc, ty, cl.status.c_str()); q.SetTextSize(16. / H); }
            q.SetTextColor(kBlack);
        }
        // frame pad
        c.cd();
        auto* pad = new TPad(Form("p%d", ip), "", x0, 0.0, x1, top - 0.255);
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
            {   // an APPLIED curve leaving the frame is listed like an off-scale point (its size must stay visible)
                auto note = [&](const char* what, auto fn) {
                    double vmax = -1e300, vmin = 1e300, xmax = 0.;
                    for (int k = 0; k <= 200; ++k) { const double x = kDrLo + (kDrHi - kDrLo) * k / 200.; const double v = fn(x); if (v > vmax) { vmax = v; xmax = x; } vmin = std::min(vmin, v); }
                    if (vmax > yhi) offscale.push_back(Form("%s, %s %s leaves the frame: max %.2f at #DeltaR = %.2f", panel_titles[ip].c_str(), s.legend.c_str(), what, vmax, xmax));
                    if (vmin < ylo) offscale.push_back(Form("%s, %s %s leaves the frame: min %.2f", panel_titles[ip].c_str(), s.legend.c_str(), what, vmin));
                };
                if (cl.accepted && cl.draw_fit) note("fit", [&](double x) { return cl.f->Eval(x); });
                if (cl.bk_lo && cl.bk_hi) note("backup", [&](double x) { return 0.5 * (cl.bk_lo->Eval(x) + cl.bk_hi->Eval(x)); });
            }
            if (cl.accepted && cl.draw_fit) {
                // the stored TF1 evaluated (a Clone re-streams its TFormula, which fails on read-back fits)
                auto* fc = new TGraph();
                for (int k = 0; k <= 400; ++k) { const double x = kDrLo + (kDrHi - kDrLo) * k / 400.; fc->SetPoint(k, x, cl.f->Eval(x)); }
                fc->SetLineColor(s.col); fc->SetLineWidth(2); fc->Draw("L same");
            }
            if (cl.bk_lo && cl.bk_hi) {   // D20 (iii) backup, evaluated exactly as PbPbDrCorrD20Evaluator::Eval
                auto* fb = new TGraph();
                // Dash patterns restart on every TGraph segment, so a finely sampled line renders solid: the varying part is
                // sampled with 12 segments, the constant tail (both neighbour fits flat, = value at kDrHi) is ONE segment.
                auto bk = [&](double x) { return 0.5 * (cl.bk_lo->Eval(x) + cl.bk_hi->Eval(x)); };
                const double vend = bk(kDrHi);
                double xflat = kDrHi;
                for (int k = 400; k >= 0; --k) { const double x = kDrLo + (kDrHi - kDrLo) * k / 400.; if (std::fabs(bk(x) - vend) > 1e-4 * std::fabs(vend)) break; xflat = x; }
                for (int k = 0; k <= 12; ++k) { const double x = kDrLo + (xflat - kDrLo) * k / 12.; fb->SetPoint(fb->GetN(), x, bk(x)); }
                if (xflat < kDrHi) fb->SetPoint(fb->GetN(), kDrHi, vend);
                fb->SetLineColor(kColBackup); fb->SetLineWidth(3); fb->SetLineStyle(9); fb->Draw("L same");
            }
            if (cl.flat_one) {
                auto* l1 = new TLine(kDrLo, 1., kDrHi, 1.); l1->SetLineColor(s.col); l1->SetLineWidth(3); l1->SetLineStyle(7); l1->Draw();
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
void plot_pbpb_dr_fits_d18(int step = 3, std::string form = "nominal", std::string which = "os", bool use_tight_wp = true)
{
    using namespace D18Plot;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
    if (step != 3 && step != 4) throw std::invalid_argument("step must be 3 or 4");
    form = DrCorrPbPbResolveForm(form);   // D22 role token -> form
    if (form != "expo_enh" && form != "polyu_enh_rp05") throw std::invalid_argument("form must be expo_enh | polyu_enh_rp05 | nominal | form_syst (D15, D22)");
    const std::string role = DrCorrPbPbFormRoleText(form);   // D22: "nominal" | "form systematic"
    if (which != "os" && which != "ss" && which != "ss_applied") throw std::invalid_argument("which must be os | ss | ss_applied");

    const DrCorrSample c0 = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, 0);
    const std::string wp_text = use_tight_wp ? "Tight muons" : "Medium muons";
    const std::string base = DrCorrD18PlotBase(c0, use_tight_wp) + (which == "os" ? "opposite_sign/" : "same_sign/")
                           + DrCorrFitDir(c0.key, step) + "/" + form + "/";
    const std::string qtex = step == 3 ? c0.eps_dr_text : std::string("#varepsilon_{#DeltaR}^{single}");
    const std::string def_line = (step == 3
        ? qtex + "(#DeltaR) #equiv P(both muons mu4-matched | #DeltaR) / (#varepsilon_{1}#varepsilon_{2}),   #varepsilon_{i} = #varepsilon^{mu4}(p_{T}^{i}, q^{i}#eta^{i})"
        : qtex + "(#DeltaR) #equiv P(leg fires the full mu4 chain | leg of a reco pair at #DeltaR) / #varepsilon^{mu4}(p_{T}, q#eta)")
        + "   [" + role + "]";
    auto eqlines = [&](double rp) {
        auto e = MethodFormulaTex(form, true, form == "expo_enh" ? rp : -1.);
        if (form == "polyu_enh_rp05" && rp > 0.) e.second += Form(",   R_{p} = %.2g", rp);
        // D27: no rise below the first fitted point #DeltaR_{1} (the cells where it binds say "capped" in their block)
        e.second += ";   #DeltaR < #DeltaR_{1} (first point): min[f(#DeltaR), f(#DeltaR_{1})]";
        return e;
    };
    static const ParamsSet pms{};
    const auto& pte = pms.pair_pt_coarse_bins;
    if ((int)pte.size() - 1 != kDrCorrD20NPtBins) throw std::runtime_error("plot_pbpb_dr_fits_d18: pair-pT axis != the D20 rule's");
    auto sample_head = [&](const DrCorrSample& c) {   // cfg.sample_text with the unit's own centrality range
        const bool top = DrCorrCtrHasTopClass(c);   // includes the b < 12 fm class -> "*" + footnote
        return std::string(Form("Pythia8 + HIJING overlay, Pb+Pb #sqrt{s_{NN}} = 5.36 TeV, %d-%d%%%s (2024 conditions)%s", c.ctr_lo, c.ctr_hi,
                                top ? "*" : "", top ? (std::string("   ") + DrCorrMCCtrFootnote()).c_str() : ""));
    };

    if (which == "os") {
        gSystem->mkdir(base.c_str(), kTRUE);
        // the closure's own per-cell decision, per default class (option A; option B differs only in the option-dependent cells)
        const int nc = DrCorrNCtrClasses(24);
        std::vector<std::unique_ptr<PbPbDrCorrD20Evaluator>> evc;
        for (int k = 0; k < nc; ++k) { evc.push_back(std::make_unique<PbPbDrCorrD20Evaluator>()); evc.back()->Load(k, use_tight_wp, form, step, 'A', 24); }
        std::ofstream tab(base + "fit_acceptance.txt");
        tab << "# D18 cells + D20 rule, opposite-sign dR fits, step " << step << ", form " << form << " (D22 " << role << ") (fit status: A = accepted, f = fit_ok 0 / no fit,"
            << " G = GoF p < 1e-3, C = baseline C unusable; applied (D20 + D21): FIT / BACKUP mean of the two centrality neighbours / NOMINAL none (fit available)"
            << " / NONE)\n# pair pT [GeV] | |eta^pair| | unit (centrality) : fit status | applied\n";
        const int U8 = DrCorrD18IntegratedUnit();
        for (int iy = 1; iy <= kDrCorrD20NPtBins; ++iy) {
            // units drawn in this pT bin: the rule's units; a cell without a unit (no correction) is shown in the integrated unit
            std::vector<int> units = DrCorrD20UnitsForPtBin(iy);
            for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz)
                if (DrCorrD20Rule(iy, iz).units.empty() && std::find(units.begin(), units.end(), U8) == units.end()) units.push_back(U8);
            std::map<int, std::unique_ptr<Src>> srcs;
            auto src = [&](int u) -> Src& {
                if (!srcs.count(u)) {
                    srcs[u] = Load(u, step, form, "os", DrCorrD18Mode(), use_tight_wp);
                    if (std::fabs(srcs[u]->Gpt.edges[iy - 1] - pte[iy - 1]) > 1e-6 * pte[iy - 1]) throw std::runtime_error("pair-pT edge mismatch");
                }
                return *srcs[u];
            };
            std::map<int, std::vector<std::pair<int, Cell>>> drawn;   // unit -> (iz, cell)
            double lo = 1e9, hi = -1e9;
            for (int u : units) {
                Src& s = src(u);
                for (int iz = 1; iz <= s.Geta.n; ++iz) {
                    const auto& ru = DrCorrD20Rule(iy, iz).units;
                    const bool served = std::find(ru.begin(), ru.end(), u) != ru.end();
                    if (!served && !(ru.empty() && u == U8)) continue;
                    Cell c = GetCell(s, step, iy, iz);
                    std::string applied;
                    if (ru.empty()) {
                        c.draw_fit = false; c.status = "applied: #varepsilon_{#DeltaR} = 1 (D20: no correction)"; applied = "NONE";
                    } else {
                        const int m = GetDrCorrCtrBin(u, 24, true).members.at(0);   // any member class: the decision is the unit's
                        const PbPbDrCorrD20Evaluator::Src& d = evc.at(m)->Source(iy, iz);
                        const bool optdep = DrCorrD20Rule(iy, iz).option_dependent;
                        if (d.kind == PbPbDrCorrD20Evaluator::kOwn) {
                            if (!c.accepted) throw std::runtime_error("plot_pbpb_dr_fits_d18: evaluator applies a fit the plot rejects");
                            // D21 (user 2026-11-24, temporary): the nominal has NO dR correction in the option-dependent cells
                            c.status = optdep ? (kDrCorrD20NominalOption == 'B' ? "nominal (temporary): #varepsilon_{#DeltaR} = 1; fit shown for comparison"
                                                                                 : "applied: this fit (nominal, temporary)")
                                              : "applied: this fit";
                            applied = optdep ? (kDrCorrD20NominalOption == 'B' ? "NOMINAL none (D21, temporary); fit available" : "FIT (D21 nominal)") : "FIT";
                        } else if (d.kind == PbPbDrCorrD20Evaluator::kNeighbourMean) {
                            if (c.accepted) throw std::runtime_error("plot_pbpb_dr_fits_d18: backup for an accepted cell");
                            Cell clo = GetCell(src(d.lo), step, iy, iz), chi = GetCell(src(d.hi), step, iy, iz);
                            if (!clo.accepted || !chi.accepted) throw std::runtime_error("plot_pbpb_dr_fits_d18: backup neighbour not accepted");
                            c.bk_lo = clo.f; c.bk_hi = chi.f;
                            const DrCorrSample a1 = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, d.lo), a2 = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, d.hi);
                            c.status = Form("applied: backup (f_{%d-%d%%} + f_{%d-%d%%})/2", a1.ctr_lo, a1.ctr_hi, a2.ctr_lo, a2.ctr_hi);
                            applied = Form("BACKUP (%d-%d%% + %d-%d%%)/2", a1.ctr_lo, a1.ctr_hi, a2.ctr_lo, a2.ctr_hi);
                            for (int k = 0; k <= 100; ++k) {
                                const double x = c.g->GetN() ? c.g->GetX()[0] + (c.g->GetX()[c.g->GetN() - 1] - c.g->GetX()[0]) * k / 100. : 0.5;
                                const double v = 0.5 * (clo.f->Eval(x) + chi.f->Eval(x)); lo = std::min(lo, v); hi = std::max(hi, v);
                            }
                        } else {
                            if (c.accepted) throw std::runtime_error("plot_pbpb_dr_fits_d18: evaluator gives 1 for an accepted served cell (option A)");
                            c.status = "applied: #varepsilon_{#DeltaR} = 1 (no D20 backup)"; applied = "NONE (rejected, no backup)";
                        }
                    }
                    Extend(lo, hi, c);
                    tab << Form("%6.1f-%6.1f | %s | %d (%d-%d%%) : %c %s | %s\n", pte[iy - 1], pte[iy], EtaPlain(s.Geta, iz).c_str(), u,
                                s.cfg.ctr_lo, s.cfg.ctr_hi, c.code, c.why.c_str(), applied.c_str());
                    drawn[u].push_back({iz, c});
                }
            }
            FinalRange(lo, hi);
            for (auto& kv : drawn) {
                Src& s = src(kv.first);
                std::vector<std::vector<PanelSeries>> panels; std::vector<std::string> titles;
                for (auto& ic : kv.second) { panels.push_back({{"opposite sign", kColOS, kMkOS, ic.second}}); titles.push_back(EtaText(s.Geta, ic.first)); }
                const auto eq = eqlines(s.rp);
                DrawCanvas(base + PtDirName(pte[iy - 1], pte[iy]) + "/" + CtrName(s.cfg) + ".png",
                           sample_head(s.cfg) + ", " + wp_text + ",   " + qtex + Form(",   %.4g < p_{T}^{pair} < %.4g GeV", pte[iy - 1], pte[iy]),
                           def_line, eq.first, eq.second, panels, titles, lo, hi, qtex);
            }
        }
        std::cout << "wrote " << base << "fit_acceptance.txt" << std::endl;
        return;
    }

    // ---- same-sign correction AS APPLIED (D20 (iv)): 0-80 %, per pT, joint S3/S4 rejection
    if (which == "ss_applied") {
        PbPbDrCorrSSD20Evaluator sse;
        sse.Load(use_tight_wp, form, 24);
        auto ss = Load(DrCorrD18IntegratedUnit(), step, form, "ss", DrCorrD18Mode(), use_tight_wp);
        if (ss->Gpt.n != kDrCorrD20NPtBins) throw std::runtime_error("plot_pbpb_dr_fits_d18: same-sign pT cells != the coarse axis");
        const std::string ab = base + "pair_pT_binned_applied_joint_rejection/";
        gSystem->mkdir(ab.c_str(), kTRUE);
        std::ofstream tab(ab + "applied_summary.txt");
        tab << "# D20 (iv) same-sign eps_dR as applied (PRELIMINARY), 0-80 %, form " << form << " (D22 " << role << "), step " << step
            << ": joint rejection (S3 AND S4 accepted -> fits, else 1 for both)\n";
        std::vector<std::vector<Cell>> all;
        double lo = 1e9, hi = -1e9;
        auto acc = [](bool a) { return a ? "accepted" : "rejected"; };
        for (int iy = 1; iy <= ss->Gpt.n; ++iy) {
            if (std::fabs(ss->Gpt.edges[iy - 1] - pte[iy - 1]) > 1e-6 * pte[iy - 1]) throw std::runtime_error("pair-pT edge mismatch (ss_applied)");
            all.emplace_back();
            for (int iz = 1; iz <= ss->Geta.n; ++iz) {
                Cell c = GetCell(*ss, step, iy, iz);
                const auto a34 = sse.accepted34.at(iy - 1).at(iz - 1);
                if ((step == 3 ? a34.first : a34.second) != c.accepted) throw std::runtime_error("plot_pbpb_dr_fits_d18: SS evaluator / plot acceptance differ");
                if (sse.Applied(iy, iz)) c.status = "applied: this fit (S3 and S4 accepted)";
                else { c.draw_fit = false; c.flat_one = true; c.status = Form("applied: #varepsilon_{#DeltaR} = 1 (S3 %s, S4 %s)", acc(a34.first), acc(a34.second)); }
                Extend(lo, hi, c);
                tab << Form("%6.1f-%6.1f | %s : S3 %s, S4 %s -> %s\n", pte[iy - 1], pte[iy], EtaPlain(ss->Geta, iz).c_str(), acc(a34.first),
                            acc(a34.second), sse.Applied(iy, iz) ? "fits applied" : "eps_dR = 1 (both steps)");
                all.back().push_back(c);
            }
        }
        FinalRange(lo, hi);
        const auto eq = eqlines(ss->rp);
        for (int iy = 1; iy <= ss->Gpt.n; ++iy) {
            std::vector<std::vector<PanelSeries>> panels; std::vector<std::string> titles;
            for (int iz = 1; iz <= ss->Geta.n; ++iz) { panels.push_back({{"same sign", kColSS, kMkSS, all[iy - 1][iz - 1]}}); titles.push_back(EtaText(ss->Geta, iz)); }
            DrawCanvas(ab + PtDirName(pte[iy - 1], pte[iy]) + "/" + CtrName(ss->cfg) + ".png",
                       sample_head(ss->cfg) + ", " + wp_text + ",   " + qtex + Form(",   %.4g < p_{T}^{pair} < %.4g GeV", pte[iy - 1], pte[iy]),
                       def_line + "   [same sign, PRELIMINARY: joint S3/S4 rejection]", eq.first, eq.second, panels, titles, lo, hi, qtex);
        }
        std::cout << "wrote " << ab << "applied_summary.txt" << std::endl;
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
    tab << "# D18 same-sign study, step " << step << ", form " << form << " (D22 " << role << "), centrality-integrated; per cell and sign: status, fitted parameters\n";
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
        if (ss->Gpt.n != kDrCorrD20NPtBins) throw std::runtime_error("plot_pbpb_dr_fits_d18: same-sign pT cells != the coarse axis");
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
