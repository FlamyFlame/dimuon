// =================================================================================================
// plot_mu4_singles_qeta_split.cxx -- pp24 Step-1 single-muon mu4 efficiency vs pT in the 0.1 q*eta
// bins, SPLIT into q*eta groups of 8 bins per charge (Mu4FineQEta::SplitGroups; 4 columns x 2 rows) with a per-panel zoomed y axis (readability of the
// 44-panel originals; docs/tracking/mu4_fine_q_eta_no_dr_scale.md). Split PNGs carry NO side column and NO parameter table (D23): every panel
// label names the charge, and a minimal legend (markers, curve, fitted form, the min(eps, 1) cap) sits in the LAST panel, whose y range is
// extended to make room, so any crop to the panels stays self-explanatory.
//   A. truth- vs reco-binned MC points (no fits) + truth/reco ratio pad
//        -> plots/pp_trigger_efficiency/mc_based_truth_binned/step1_singles/split/            (E)
//   B. data tag-and-probe vs MC (points + MC fit as applied) + MC/data ratio pad + parameter pad
//        -> .../mc_based/step1_singles/mc_vs_data/split/   (reco space only: a truth-binned MC eps
//           has no data analogue, plot_mc_trig_eff.cxx truth_bin)
//   C. PRIMARY Step 1: MC points + MC fit as applied + fit/MC ratio + parameter pad(s), all 44 bins
//      in one PNG and split, reco space (.../mc_based/step1_singles/) and truth space
//      (.../mc_based_truth_binned/truth_binned_only/step1_singles/)
//   F. data pT turn-on split: data points + data fit as applied + fit/data -> mu4/pT_fitting/pp24/split/
// Nothing is recomputed: the graphs/fits are the fitters' own objects (same files as
// plot_mc_trig_eff.cxx and plot_mc_trig_eff_truth_vs_reco.cxx). PNG only.
// Usage: root -l -b -q 'plot_mu4_singles_qeta_split.cxx+'
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <TCanvas.h>
#include <TF1.h>
#include <functional>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../../Utilities/MCTrigEffBinningSpace.h"
#include "../../../Utilities/proj_range_to_suffix.cxx"
#include "../../../Utilities/Mu4FineQEta.h"

namespace Split {

const char* kDataRoot = "/usatlas/u/yuhanguo/usatlasdata/";
const std::string kPlotRoot = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/";
// D27 (user 2026-11-10): the reference plot directories (mu4/pT_fitting/pp24/, mc_based/step1_singles/) show the
// Fermi x [1 + c L] study fit (alt_fit_study/fit_plot_mu4_alt_forms.cxx); the erf x [1 + c L] fit the analysis
// still APPLIES is drawn here, in the alternative directory. Truth-binned Step 1 stays erf (no Fermi fit there).
const std::string kErfAltDir = kPlotRoot + "mu4/alt_fit_erf_linlog/";
const char* kSample = "pp_full";
const std::vector<std::string> kCharges  = {"muplus", "muminus"};
const std::vector<std::string> kDataSign = {"sign1", "sign2"};        // sign1 = mu+, sign2 = mu-
const std::vector<std::string> kChargeTex = {"#mu^{+}", "#mu^{-}"};
const Color_t kMCColor = kRed + 1, kDataColor = kBlack;
const double kXlo = 3.7;   // axis start: the fit function is drawn from kCurveLo (user 2026-11-10)
const double kCurveLo = 3.8;
double kXhi = 60.0;   // settable: the D19 alternative (pt80_study/) draws to 80 GeV
const int kPanelW = 700, kPanelH = 600;


void RequireDataArea(const std::string& d)
{
    if (d.rfind(kDataRoot, 0) != 0) throw std::runtime_error("plot_mu4_singles_qeta_split: output not under " + std::string(kDataRoot) + ": " + d);
}

TFile* Open(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("plot_mu4_singles_qeta_split: cannot open " + p);
    std::cout << "  " << p << std::endl;
    return f;
}
template <class T> T* Get(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("plot_mu4_singles_qeta_split: missing '" + n + "' in " + f->GetName());
    return o;
}
TGraphAsymmErrors* CloneG(TGraphAsymmErrors* g)
{
    auto* c = (TGraphAsymmErrors*)g->Clone();
    c->GetListOfFunctions()->Clear();   // a stored TF1 would be auto-drawn by "PZ"
    return c;
}
void StyleG(TGraph* g, Color_t col, Style_t mk, double sz = 1.0)
{
    g->SetMarkerColor(col); g->SetLineColor(col); g->SetMarkerStyle(mk); g->SetMarkerSize(sz);
    g->SetLineWidth(1);
}

// y extent of the points including their error bars
void Extent(const TGraphAsymmErrors* g, double& lo, double& hi)
{
    for (int i = 0; i < g->GetN(); ++i) {
        lo = std::min(lo, g->GetY()[i] - g->GetErrorYlow(i));
        hi = std::max(hi, g->GetY()[i] + g->GetErrorYhigh(i));
    }
}
void Pad10(double& lo, double& hi, double minspan = 0.05)
{
    if (hi - lo < minspan) { const double m = 0.5 * (hi + lo); lo = m - 0.5 * minspan; hi = m + 0.5 * minspan; }
    const double s = hi - lo;
    lo -= 0.10 * s; hi += 0.10 * s;
}

// ---------------------------------------------------------------- grid + panel structure
struct Grid { int ncol, nrow, W, H; };   // W,H canvas pixels
Grid GridFor(int n) { Grid g; g.ncol = (int)std::ceil(std::sqrt((double)n)); g.nrow = (int)std::ceil((double)n / g.ncol); g.W = kPanelW * g.ncol; g.H = kPanelH * g.nrow; return g; }
// split PNG: kSplitCols columns of panels, nothing else (the legend lives in the last panel)
Grid SplitGridFor(int n)
{
    Grid g; g.ncol = Mu4FineQEta::kSplitCols; g.nrow = (int)std::ceil((double)n / g.ncol);
    g.W = kPanelW * g.ncol; g.H = kPanelH * g.nrow;
    return g;
}

TPad* CellPad(TCanvas& c, int ip, const Grid& g, const std::string& tag)
{
    c.cd();
    const int col = ip % g.ncol, row = ip / g.ncol;
    const double pw = (double)kPanelW / g.W, ph = (double)kPanelH / g.H;
    auto* p = new TPad(Form("cell_%s_%d", tag.c_str(), ip), "", col * pw, 1.0 - (row + 1) * ph, (col + 1) * pw, 1.0 - row * ph);
    p->SetMargin(0, 0, 0, 0); p->Draw();
    return p;
}
const double kRatioFrac = 0.32;

// ---------------------------------------------------------------- in-panel legend of the split PNGs (D23)
// Drawn in the top (efficiency) pad of the last panel, below the q*eta label; the panel's y maximum is raised
// so that the points stay below the legend box. Font 43 = pixels.
struct LegEnt { TObject* obj; std::string text; const char* opt; };
const double kLegFont = 19, kLegPitch = 1.3 * kLegFont, kLegTop = 0.885;
const double kTopPx = kPanelH * (1.0 - kRatioFrac);   // top-pad height [px]
int LegRows(const std::vector<LegEnt>& e)
{
    int r = 0;
    for (const auto& t : e) r += 1 + (t.text.find("#splitline") != std::string::npos);
    return r;
}
double LegBottom(const std::vector<LegEnt>& e) { return kLegTop - LegRows(e) * kLegPitch / kTopPx; }
// top-pad frame spans NDC [0.03, 0.90] (MakeSub margins); keep the points below the legend
void MakeRoom(const std::vector<LegEnt>& e, double lo, double& hi)
{
    const double f = (LegBottom(e) - 0.02 - 0.03) / 0.87;   // fraction of the frame left to the points
    if (f < 0.25) throw std::runtime_error("plot_mu4_singles_qeta_split: legend too tall for the last panel");
    hi = lo + (hi - lo) / f;
}
void DrawLeg(const std::vector<LegEnt>& e)
{
    auto* leg = new TLegend(0.20, LegBottom(e), 0.95, kLegTop);
    leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite);
    leg->SetTextFont(43); leg->SetTextSize(kLegFont); leg->SetMargin(0.12);
    // TLegend gives every entry the same height: a #splitline{a}{b} entry becomes two rows (a with the marker, b text only)
    for (const auto& t : e) {
        const std::string& x = t.text;
        if (x.rfind("#splitline{", 0) == 0) {
            const size_t mid = x.find("}{");
            leg->AddEntry(t.obj, x.substr(11, mid - 11).c_str(), t.opt);
            leg->AddEntry((TObject*)nullptr, x.substr(mid + 2, x.size() - mid - 3).c_str(), "");
        } else leg->AddEntry(t.obj, x.c_str(), t.opt);
    }
    leg->Draw();
}
struct Sub { TPad* top; TPad* bot; };
Sub MakeSub(TPad* cell, const std::string& tag)
{
    cell->cd();
    Sub s;
    s.top = new TPad((tag + "_t").c_str(), "", 0, kRatioFrac, 1, 1);
    s.bot = new TPad((tag + "_b").c_str(), "", 0, 0, 1, kRatioFrac);
    s.top->SetMargin(0.19, 0.04, 0.03, 0.10);
    s.bot->SetMargin(0.19, 0.04, 0.46, 0.06);
    for (TPad* p : {s.top, s.bot}) { p->SetLogx(); p->SetTicks(1, 1); p->SetFillStyle(0); p->Draw(); }
    return s;
}

void StyleAxes(TH1* fr, bool bottom, const char* ytitle, const char* xtitle = "")
{
    TAxis *ax = fr->GetXaxis(), *ay = fr->GetYaxis();
    for (TAxis* a : {ax, ay}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(21); a->SetTitleSize(25); }
    ay->SetTitle(ytitle); ay->SetTitleOffset(bottom ? 2.0 : 2.5); ay->SetNdivisions(bottom ? 502 : 506); ay->CenterTitle(false);
    if (bottom) {
        ax->SetTitle(xtitle); ax->SetTitleOffset(1.45); ax->SetLabelOffset(0.0); ax->SetMoreLogLabels();
    } else {
        ax->SetLabelSize(0); ax->SetTitleSize(0);
    }
}

void Label(TPad* p, const std::string& s)
{
    p->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(27); t.SetTextAlign(12);
    t.DrawLatex(0.21, 0.955, s.c_str());
}
std::string QLabel(const std::pair<float, float>& r) { return Form("%.1f < q#upoint#eta < %.1f", r.first, r.second); }

void UnitLine(double ylo, double yhi)
{
    if (1.0 > ylo && 1.0 < yhi) { auto* l = new TLine(kXlo, 1.0, kXhi, 1.0); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); }
}

// legend/headline pad
TPad* TextPad(TCanvas& c, int ip, const Grid& g, const std::string& tag)
{
    TPad* p = CellPad(c, ip, g, tag); p->cd(); return p;
}
void Head(const std::vector<std::string>& lines, double y0 = 0.93)
{
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(27);
    double y = y0;
    for (const auto& l : lines) { t.DrawLatex(0.04, y, l.c_str()); y -= 0.075; }
}

// ratio-pad range on round numbers (labels such as 1.0331 are unreadable)
double NiceStep(double span)
{
    const double t = span / 4.0;
    for (double st : {0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0}) if (st >= t) return st;
    return 1.0;
}
void NiceRange(double& lo, double& hi)
{
    const double st = NiceStep(hi - lo);
    lo = std::floor(lo / st + 1e-9) * st; hi = std::ceil(hi / st - 1e-9) * st;
}
// ---------------------------------------------------------------- ratios
// truth / reco at common points: same pT binning => pair points by nearest x (<5%); returns n unmatched
TGraphAsymmErrors* TruthOverReco(const TGraphAsymmErrors* gt, const TGraphAsymmErrors* gr, int& nunm)
{
    auto* r = new TGraphAsymmErrors();
    nunm = 0;
    for (int i = 0; i < gr->GetN(); ++i) {
        int jb = -1; double best = 1e9;
        for (int j = 0; j < gt->GetN(); ++j) {
            const double d = std::fabs(gt->GetX()[j] - gr->GetX()[i]);
            if (d < best) { best = d; jb = j; }
        }
        if (jb < 0 || best > 0.05 * gr->GetX()[i] || gr->GetY()[i] <= 0 || gt->GetY()[jb] <= 0) { ++nunm; continue; }
        const double yr = gr->GetY()[i], yt = gt->GetY()[jb], q = yt / yr;
        const double er = 0.5 * (gr->GetErrorYlow(i) + gr->GetErrorYhigh(i));
        const double et = 0.5 * (gt->GetErrorYlow(jb) + gt->GetErrorYhigh(jb));
        const double eq = q * std::sqrt(er * er / (yr * yr) + et * et / (yt * yt));   // uncorrelated: conservative
        const int k = r->GetN();
        r->SetPoint(k, gr->GetX()[i], q); r->SetPointError(k, gr->GetErrorXlow(i), gr->GetErrorXhigh(i), eq, eq);
    }
    return r;
}

// MC / data on the data points' bins (identical to plot_mc_trig_eff.cxx RatioInDataBins)
TGraphAsymmErrors* RatioInDataBins(const TGraphAsymmErrors* gm, const TGraphAsymmErrors* gd)
{
    auto* r = new TGraphAsymmErrors();
    for (int i = 0; i < gd->GetN(); ++i) {
        const double lo = gd->GetX()[i] - gd->GetErrorXlow(i), hi = gd->GetX()[i] + gd->GetErrorXhigh(i);
        const double yd = gd->GetY()[i], ed = 0.5 * (gd->GetErrorYlow(i) + gd->GetErrorYhigh(i));
        double sw = 0., swy = 0.;
        for (int j = 0; j < gm->GetN(); ++j) {
            const double x = gm->GetX()[j], e = 0.5 * (gm->GetErrorYlow(j) + gm->GetErrorYhigh(j));
            if (x < lo || x >= hi || e <= 0.) continue;
            sw += 1. / (e * e); swy += gm->GetY()[j] / (e * e);
        }
        if (sw <= 0. || yd <= 0.) continue;
        const double ym = swy / sw, q = ym / yd;
        const double eq = q * std::sqrt(1. / (sw * ym * ym) + ed * ed / (yd * yd));
        const int k = r->GetN();
        r->SetPoint(k, gd->GetX()[i], q); r->SetPointError(k, 0., 0., eq, eq);
    }
    return r;
}

const Color_t kProblemColor = kRed + 1, kExclColor = kBlue + 1;
const char* kLegProblemA = "|fit/y #minus 1| > 1% and > 3#sigma";
const char* kLegProblemB = "|fit/y #minus 1| > 1% and 2.5#minus3#sigma (open)";
const char* kLegExcl     = "excluded: MC mis-simulation (not fitted)";
// open counterpart of a filled marker, line width 2 (ROOT styles 53-56 = 24-27 drawn with width 2)
Style_t OpenOf(Style_t mk) { return mk == 21 ? 54 : mk == 20 ? 53 : mk == 22 ? 55 : 56; }
// the excluded-points graph of an MC fit file, if any (FitMCSinglesEffcy / the study fitters write <g>_excluded)
TGraphAsymmErrors* ExclOf(TFile* f, const std::string& gname)
{
    auto* g = dynamic_cast<TGraphAsymmErrors*>(f->Get((gname + Mu4FineQEta::ExcludedSuffix()).c_str()));
    if (!g) return nullptr;
    auto* c = (TGraphAsymmErrors*)g->Clone(); c->GetListOfFunctions()->Clear();
    return c;
}

std::string OutPath(const std::string& dir, const std::string& fname)
{
    RequireDataArea(dir);
    gSystem->mkdir(dir.c_str(), kTRUE);
    return dir + fname;
}
std::string SplitName(const std::string& chg, const char* gtag) { return "step1_eff_pt_" + chg + "_q_eta_" + gtag + ".png"; }

// ================================================================ A
void PlotA()
{
    std::cout << "\n=== A: truth- vs reco-binned MC, split, no fit ===" << std::endl;
    const DrCorrSample id = GetDrCorrSample(kSample, true);
    TFile *fr, *ft;
    { MCTrigEffBinning::ScopedSpace s(false); fr = Open(DrCorrSinglesFitFile(id, true)); MCTrigEffBinning::CheckStamp(fr, "split A (reco)"); }
    { MCTrigEffBinning::ScopedSpace s(true);  ft = Open(DrCorrSinglesFitFile(GetDrCorrSample(kSample, true), true)); MCTrigEffBinning::CheckStamp(ft, "split A (truth)"); }
    if (Mu4FineQEta::IsStamped(fr) != Mu4FineQEta::IsStamped(ft)) throw std::runtime_error("reco/truth singles differ in q*eta binning");
    const auto& qr = Mu4FineQEta::RangesOf(fr);
    const auto grp = Mu4FineQEta::SplitGroups(qr);
    const std::string dir = kPlotRoot + "mc_based_truth_binned/step1_singles/split/";
    for (size_t ic = 0; ic < 2; ++ic) {
        for (size_t k = 0; k < grp.size(); ++k) {
            const int n = (int)grp[k].idx.size();
            const Grid g = SplitGridFor(n);
            const std::string tag = "A_" + kCharges[ic] + "_" + grp[k].tag;
            TCanvas c(("c_" + tag).c_str(), "", g.W, g.H);
            // excluded MC points (doc D28) of this PNG: blue open (reco circle, truth square); legend only if present
            bool anyEx = false;
            for (int i : grp[k].idx) {
                const std::string nm = "g_mc_pt_vs_q_eta_" + kCharges[ic] + "_" + pairToSuffix(qr[i]);
                for (TFile* ff : {fr, ft}) { auto* e = ExclOf(ff, nm); anyEx |= (e && e->GetN() > 0); }
            }
            for (int ip = 0; ip < n; ++ip) {
                const auto& r = qr[grp[k].idx[ip]];
                const std::string sfx = kCharges[ic] + "_" + pairToSuffix(r);
                auto* gr = CloneG(Get<TGraphAsymmErrors>(fr, "g_mc_pt_vs_q_eta_" + sfx));
                auto* gt = CloneG(Get<TGraphAsymmErrors>(ft, "g_mc_pt_vs_q_eta_" + sfx));
                StyleG(gr, kBlack, 20); StyleG(gt, kRed + 1, 24);
                auto* er = ExclOf(fr, "g_mc_pt_vs_q_eta_" + sfx);
                auto* et = ExclOf(ft, "g_mc_pt_vs_q_eta_" + sfx);
                if (er && er->GetN() == 0) er = nullptr;
                if (et && et->GetN() == 0) et = nullptr;
                if (er) StyleG(er, kExclColor, 53, 1.2);
                if (et) StyleG(et, kExclColor, 54, 1.2);
                TGraphAsymmErrors* rex = nullptr;
                if (er && et) { int nu = 0; rex = TruthOverReco(et, er, nu); StyleG(rex, kExclColor, 53, 1.1); }
                int nunm = 0;
                auto* rat = TruthOverReco(gt, gr, nunm);
                if (nunm) std::cout << "  [" << tag << "] " << QLabel(r) << ": " << nunm << " reco point(s) without truth partner" << std::endl;
                StyleG(rat, kBlack, 20, 0.9);
                double lo = 1e9, hi = -1e9; Extent(gr, lo, hi); Extent(gt, lo, hi); if (er) Extent(er, lo, hi); if (et) Extent(et, lo, hi); Pad10(lo, hi);
                std::vector<LegEnt> le = {{gr, "MC, binned in reco p_{T}, q#upoint#eta", "PE"},
                                          {gt, "MC, binned in truth p_{T}, q#upoint#eta, charge", "PE"}};
                if (anyEx) {
                    auto* l1 = new TGraphAsymmErrors(); StyleG(l1, kExclColor, 53, 1.2);
                    auto* l2 = new TGraphAsymmErrors(); StyleG(l2, kExclColor, 54, 1.2);
                    le.push_back({l1, std::string(kLegExcl) + ", reco", "P"});
                    le.push_back({l2, std::string(kLegExcl) + ", truth", "P"});
                }
                const bool last = ip == n - 1;
                if (last) MakeRoom(le, lo, hi);
                double hr = 0.025;
                for (int i = 0; i < rat->GetN(); ++i)
                    hr = std::max(hr, std::max(std::fabs(rat->GetY()[i] + rat->GetErrorYhigh(i) - 1.0), std::fabs(rat->GetY()[i] - rat->GetErrorYlow(i) - 1.0)));
                hr *= 1.10;
                double rlo = 1.0 - hr, rhi = 1.0 + hr; NiceRange(rlo, rhi);
                TPad* cell = CellPad(c, ip, g, tag);
                Sub s = MakeSub(cell, Form("%s_%d", tag.c_str(), ip));
                s.top->cd();
                TH1F* f1 = s.top->DrawFrame(kXlo, lo, kXhi, hi); StyleAxes(f1, false, "#varepsilon_{MC}(mu4)");
                UnitLine(lo, hi);
                gr->Draw("PZ same"); gt->Draw("PZ same");
                if (er) er->Draw("PZ same");
                if (et) et->Draw("PZ same");
                Label(s.top, kChargeTex[ic] + ",  " + QLabel(r));
                if (last) DrawLeg(le);
                s.bot->cd();
                TH1F* f2 = s.bot->DrawFrame(kXlo, rlo, kXhi, rhi); StyleAxes(f2, true, "truth / reco", "p_{T} [GeV]");
                UnitLine(rlo, rhi);
                rat->Draw("PZ same");
                if (rex) rex->Draw("PZ same");
            }
            c.SaveAs(OutPath(dir, SplitName(kCharges[ic], grp[k].tag.c_str())).c_str());
        }
    }
}

// ================================================================ shared panel set (B, C, F)
void CheckErfForm(const TF1* f)
{
    const std::string piv = Form("%g", f->GetXmin());
    const std::string erf_log = "[2]*0.5*(1.0+TMath::Erf((x-[0])/(sqrt(2.0)*[1])))*(1.0+[3]*TMath::Log(1.0+(x-" + piv + ")/" + piv + "))";
    if (std::string(f->GetTitle()) != erf_log)
        throw std::runtime_error(std::string("plot_mu4_singles_qeta_split: TF1 ") + f->GetName() + " is not the erf+log form: " + f->GetTitle());
}
const char* AtLimit(const TF1* f, int ipar)
{
    double lo = 0., hi = 0.;
    f->GetParLimits(ipar, lo, hi);
    if (hi <= lo) return "";
    const double v = f->GetParameter(ipar), tol = 1e-4 * (hi - lo);
    return (std::fabs(v - lo) < tol || std::fabs(v - hi) < tol) ? "*" : "";
}

// The drawn fit form: equation lines (each may contain the log pivot twice as %g), the TF1-title check
// and the parameter columns of the table. Default = the nominal erf+log form.
struct ParCol { std::string head; int ipar; const char* fmt; };
struct FitForm {
    std::vector<std::string> eq;
    std::function<void(const TF1*)> check;
    std::vector<ParCol> cols;
};
const FitForm& ErfLogForm()
{
    static const FitForm f{{"#varepsilon(p_{T}) = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))]", "    #times [1 + c ln(1 + (p_{T}-%g)/%g)]"},
                           [](const TF1* t) { CheckErfForm(t); },
                           {{"P", 2, "%.3f"}, {"m [GeV]", 0, "%.2f"}, {"s [GeV]", 1, "%.2f"}, {"c", 3, "%.3f"}}};
    return f;
}

enum class RatioKind { FitOverPts, PtsOverOther };
// excl: MC points excluded from every efficiency evaluation (Mu4FineQEta MC mis-simulation exclusion, doc D28),
//       drawn as blue open markers for illustration only; nullptr / empty = none
struct Item { std::pair<float, float> r; TGraphAsymmErrors* pts; TGraphAsymmErrors* other; TF1* fit; TGraphAsymmErrors* excl = nullptr; };
struct SetStyle {
    RatioKind kind; Color_t ptsCol, curveCol; int ptsMk;
    std::string ytitle, rtitle, fitName, legPts, legOther, legFit;
    std::vector<std::string> head;
    const FitForm* form = nullptr;   // nullptr = ErfLogForm()
    std::string charge;              // "#mu^{+}" / "#mu^{-}": panel labels of the split PNGs (required there)
};
struct Stat { std::pair<float, float> r; double chi2ndf, maxdev; int nout; };   // nout: points with |fit/pts - 1| > 0.05

// the fit as the analysis applies it: evaluated from the first measured point, x clamped to the TF1
// range, capped at 1
double AppliedFit(const TF1* f, const TGraph* g, double x)
{
    const double x0 = Mu4FineQEta::FitEvalMin(f, g);
    return std::min(f->Eval(std::min(std::max(x, x0), f->GetXmax())), 1.0);
}
// PROBLEMATIC POINTS, sigma = the point's error on the side of the fit (as list_mu4_high_pt_interp_bins.C,
// floor 1e-4). User 2026-11-10 (D29, replaces the A/B/C set of D25/D26):
//   type 1: |F/y - 1| > 1 % AND |F - y| > 3 sigma               (red filled)
//   type 2: |F/y - 1| > 1 % AND 2.5 sigma < |F - y| <= 3 sigma  (red open: what a 2.5 sigma threshold would add)
// returns 1, 2, or 0 = fine. Points excluded from the fits (Item::excl) are not in the graph and never typed.
const double kProblemRel = 0.01, kProblemSig = 3.0, kProblemSigLoose = 2.5;
int ProblemType(const TF1* f, const TGraphAsymmErrors* g, int i)
{
    const double y = g->GetY()[i];
    if (y <= 0.) return 0;
    const double F = AppliedFit(f, g, g->GetX()[i]);
    const double e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
    const double rel = std::fabs(F / y - 1.), ns = std::fabs(F - y) / e;
    if (rel <= kProblemRel) return 0;
    if (ns > kProblemSig) return 1;
    if (ns > kProblemSigLoose) return 2;
    return 0;
}
bool HasExcl(const std::vector<Item>& v) { for (const auto& it : v) if (it.excl && it.excl->GetN() > 0) return true; return false; }

TGraphAsymmErrors* FitOverPoints(const TF1* f, const TGraphAsymmErrors* g)
{
    auto* r = new TGraphAsymmErrors();
    for (int i = 0; i < g->GetN(); ++i) {
        const double y = g->GetY()[i];
        if (y <= 0.) continue;
        const double q = AppliedFit(f, g, g->GetX()[i]) / y, e = q * 0.5 * (g->GetErrorYlow(i) + g->GetErrorYhigh(i)) / y;
        const int k = r->GetN();
        r->SetPoint(k, g->GetX()[i], q); r->SetPointError(k, 0., 0., e, e);
    }
    return r;
}

std::vector<Stat> DrawSet(const std::string& path, const std::string& tag, const std::vector<Item>& items, const SetStyle& st, bool split = false)
{
    const int n = (int)items.size();
    const int maxRows = 13;                                  // parameter rows per pad
    const int npp = (int)std::ceil(n / (double)maxRows), per = (int)std::ceil(n / (double)npp);
    const Grid g = split ? SplitGridFor(n) : GridFor(n + 1 + npp);
    TCanvas c(("c_" + tag).c_str(), "", g.W, g.H);
    std::vector<Stat> stats;
    const double piv = items.at(0).fit->GetXmin();
    if (split && st.charge.empty()) throw std::runtime_error("DrawSet: split PNGs need SetStyle::charge (panel labels)");
    TGraphAsymmErrors *lp = nullptr, *lo_ = nullptr; TGraph *lf = nullptr, *lext = nullptr;
    // legend entry for the excluded points only in a PNG that shows some (user 2026-11-10)
    TGraphAsymmErrors* exclLeg = nullptr;
    if (HasExcl(items)) { exclLeg = new TGraphAsymmErrors(); StyleG(exclLeg, kExclColor, OpenOf(st.ptsMk), 1.2); }
    for (int ip = 0; ip < n; ++ip) {
        const Item& it = items[ip];
        (st.form ? *st.form : ErfLogForm()).check(it.fit);
        if (it.fit->GetXmin() != piv) throw std::runtime_error("fit pivot differs between panels");
        // split fit plots mark the problematic points in red (D25): ordinary points black, curve blue
        const bool mark = split && st.kind == RatioKind::FitOverPts;
        StyleG(it.pts, mark ? kBlack : st.ptsCol, st.ptsMk);
        if (it.other) StyleG(it.other, kBlack, 20);
        TGraphAsymmErrors *pA = nullptr, *pB = nullptr, *rA = nullptr, *rB = nullptr;
        std::vector<double> flaggedX;   // x of the red points: removed from the black graphs, or the black marker shows inside an open one
        if (mark) {
            pA = new TGraphAsymmErrors(); pB = new TGraphAsymmErrors(); rA = new TGraphAsymmErrors(); rB = new TGraphAsymmErrors();
            for (int i = 0; i < it.pts->GetN(); ++i) {
                const int t = ProblemType(it.fit, it.pts, i);
                if (!t) continue;
                flaggedX.push_back(it.pts->GetX()[i]);
                TGraphAsymmErrors* p = t == 1 ? pA : pB; TGraphAsymmErrors* r = t == 1 ? rA : rB;
                const double x = it.pts->GetX()[i], y = it.pts->GetY()[i];
                const int k = p->GetN();
                p->SetPoint(k, x, y);
                p->SetPointError(k, it.pts->GetErrorXlow(i), it.pts->GetErrorXhigh(i), it.pts->GetErrorYlow(i), it.pts->GetErrorYhigh(i));
                const double q = AppliedFit(it.fit, it.pts, x) / y, e = q * 0.5 * (it.pts->GetErrorYlow(i) + it.pts->GetErrorYhigh(i)) / y;
                r->SetPoint(k, x, q); r->SetPointError(k, 0., 0., e, e);
            }
            StyleG(pA, kProblemColor, st.ptsMk); StyleG(rA, kProblemColor, st.ptsMk, 0.9);
            StyleG(pB, kProblemColor, OpenOf(st.ptsMk), 1.2); StyleG(rB, kProblemColor, OpenOf(st.ptsMk), 1.1);
        }
        // excluded MC points (doc D28): blue open, in the main pad and the ratio pad
        const bool hasEx = it.excl && it.excl->GetN() > 0;
        TGraphAsymmErrors* rEx = nullptr;
        if (hasEx) {
            StyleG(it.excl, kExclColor, OpenOf(st.ptsMk), 1.2);
            rEx = st.kind == RatioKind::FitOverPts ? FitOverPoints(it.fit, it.excl) : RatioInDataBins(it.excl, it.other);
            StyleG(rEx, kExclColor, OpenOf(st.ptsMk), 1.1);
        }
        const double x0 = Mu4FineQEta::FitEvalMin(it.fit, it.pts);
        auto* gline = new TGraph(300);
        double lo = 1e9, hi = -1e9; Extent(it.pts, lo, hi); if (it.other) Extent(it.other, lo, hi); if (hasEx) Extent(it.excl, lo, hi);
        for (int i = 0; i < 300; ++i) {
            const double x = x0 * std::pow(kXhi / x0, i / 299.0), y = AppliedFit(it.fit, it.pts, x);
            gline->SetPoint(i, x, y); lo = std::min(lo, y); hi = std::max(hi, y);
        }
        gline->SetLineColor(mark ? kBlue + 1 : st.curveCol); gline->SetLineWidth(2);
        // below the first measured point the analysis holds the value (AppliedFit); the bare fit function
        // min(F, 1) is drawn there DASHED down to kCurveLo, to compare its shape with the lowest point (D26)
        auto* gext = new TGraph(60);
        for (int i = 0; i < 60; ++i) {
            const double x = kCurveLo * std::pow(x0 / kCurveLo, i / 59.0), y = std::min(it.fit->Eval(x), 1.0);
            gext->SetPoint(i, x, y); lo = std::min(lo, y); hi = std::max(hi, y);
        }
        gext->SetLineColor(gline->GetLineColor()); gext->SetLineWidth(2); gext->SetLineStyle(2);
        lext = gext;
        Pad10(lo, hi);
        lp = it.pts; lo_ = it.other; lf = gline;
        // split: minimal legend in the last panel = markers, curve + fitted form, the cap (D23)
        std::vector<LegEnt> le;
        const bool legHere = split && ip == n - 1;
        if (legHere) {
            const FitForm& F = st.form ? *st.form : ErfLogForm();
            le.push_back({it.pts, st.legPts, "PE"});
            if (it.other) le.push_back({it.other, st.legOther, "PE"});
            le.push_back({gline, st.legFit + ":  " + Form(F.eq[0].c_str(), piv, piv), "L"});
            if (exclLeg) le.insert(le.begin() + 1 + (it.other ? 1 : 0), {exclLeg, kLegExcl, "P"});
            if (mark) le.insert(le.begin() + 1 + (it.other ? 1 : 0), {pB, kLegProblemB, "P"});
            if (mark) le.insert(le.begin() + 1 + (it.other ? 1 : 0), {pA, kLegProblemA, "P"});
            for (size_t k = 1; k < F.eq.size(); ++k) le.push_back({nullptr, Form(F.eq[k].c_str(), piv, piv), ""});
            le.push_back({nullptr, "efficiency = min(#varepsilon(p_{T}), 1)", ""});
            le.push_back({gext, "fit below the lowest point (not applied)", "L"});
            MakeRoom(le, lo, hi);
        }
        TGraphAsymmErrors* rat = st.kind == RatioKind::FitOverPts ? FitOverPoints(it.fit, it.pts) : RatioInDataBins(it.pts, it.other);
        StyleG(rat, mark ? kBlack : st.ptsCol, st.ptsMk, 0.9);
        if (st.kind == RatioKind::FitOverPts) {
            Stat s{it.r, it.fit->GetNDF() > 0 ? it.fit->GetChisquare() / it.fit->GetNDF() : 0., 0., 0};
            for (int i = 0; i < rat->GetN(); ++i) {
                const double d = std::fabs(rat->GetY()[i] - 1.0);
                s.maxdev = std::max(s.maxdev, d); if (d > 0.05) ++s.nout;
            }
            stats.push_back(s);
        }
        double rlo = 1e9, rhi = -1e9; Extent(rat, rlo, rhi); if (rEx) Extent(rEx, rlo, rhi); Pad10(rlo, rhi); NiceRange(rlo, rhi);
        TPad* cell = CellPad(c, ip, g, tag);
        Sub s = MakeSub(cell, Form("%s_%d", tag.c_str(), ip));
        s.top->cd();
        TH1F* f1 = s.top->DrawFrame(kXlo, lo, kXhi, hi); StyleAxes(f1, false, st.ytitle.c_str());
        UnitLine(lo, hi);
        // black graphs without the flagged points (same x, so they are found exactly)
        auto withoutFlagged = [&](const TGraphAsymmErrors* g) {
            auto* c = new TGraphAsymmErrors();
            c->SetMarkerStyle(g->GetMarkerStyle()); c->SetMarkerColor(g->GetMarkerColor()); c->SetMarkerSize(g->GetMarkerSize());
            c->SetLineColor(g->GetLineColor()); c->SetLineWidth(g->GetLineWidth());
            for (int i = 0; i < g->GetN(); ++i) {
                const double x = g->GetX()[i];
                if (std::any_of(flaggedX.begin(), flaggedX.end(), [x](double v) { return std::fabs(v - x) < 1e-9; })) continue;
                const int k = c->GetN();
                c->SetPoint(k, x, g->GetY()[i]);
                c->SetPointError(k, g->GetErrorXlow(i), g->GetErrorXhigh(i), g->GetErrorYlow(i), g->GetErrorYhigh(i));
            }
            return c;
        };
        gext->Draw("L same"); gline->Draw("L same"); if (it.other) it.other->Draw("PZ same");
        if (mark) { auto* ok = withoutFlagged(it.pts); if (ok->GetN()) ok->Draw("PZ same"); } else it.pts->Draw("PZ same");
        if (mark) { if (pA->GetN()) pA->Draw("PZ same"); if (pB->GetN()) pB->Draw("PZ same"); }
        if (hasEx) it.excl->Draw("PZ same");
        Label(s.top, split ? st.charge + ",  " + QLabel(it.r) : QLabel(it.r));
        if (legHere) DrawLeg(le);
        s.bot->cd();
        TH1F* f2 = s.bot->DrawFrame(kXlo, rlo, kXhi, rhi); StyleAxes(f2, true, st.rtitle.c_str(), "p_{T} [GeV]");
        UnitLine(rlo, rhi);
        if (mark) { auto* rok = withoutFlagged(rat); if (rok->GetN()) rok->Draw("PZ same"); } else rat->Draw("PZ same");
        if (mark) { if (rA->GetN()) rA->Draw("PZ same"); if (rB->GetN()) rB->Draw("PZ same"); }
        if (rEx) rEx->Draw("PZ same");
    }
    if (!split) {
    // legend pad
    TextPad(c, n, g, tag);
    Head(st.head);
    const double ytop = 0.93 - 0.075 * st.head.size() - 0.03;
    auto* leg = new TLegend(0.04, std::max(0.03, ytop - 0.17 * (3 + (lo_ ? 1 : 0))), 0.96, ytop);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(27);
    leg->AddEntry(lp, st.legPts.c_str(), "PE");
    leg->AddEntry(lf, st.legFit.c_str(), "L");
    leg->AddEntry(lext, "fit below the lowest point (not applied)", "L");
    if (lo_) leg->AddEntry(lo_, st.legOther.c_str(), "PE");
    if (exclLeg) leg->AddEntry(exclLeg, kLegExcl, "P");
    leg->Draw();
    // parameter pad(s)
    for (int pp = 0; pp < npp; ++pp) {
        TextPad(c, n + 1 + pp, g, tag);
        TLatex ft; ft.SetNDC(); ft.SetTextFont(43); ft.SetTextSize(24);
        const FitForm& F = st.form ? *st.form : ErfLogForm();
        double ye = 0.95;
        for (size_t k = 0; k < F.eq.size(); ++k, ye -= 0.05)
            ft.DrawLatex(0.03, ye, (Form(F.eq[k].c_str(), piv, piv) + std::string(k + 1 == F.eq.size() ? ",  " + st.fitName : "")).c_str());
        ft.DrawLatex(0.03, ye, "drawn as applied: min(#varepsilon(p_{T}), 1)");
        const int nc = (int)F.cols.size() + 2;
        std::vector<double> col(nc);
        col[0] = 0.03; for (int k = 1; k < nc; ++k) col[k] = 0.27 + (0.97 - 0.27 - 0.10) * (k - 1) / (nc - 2);
        const double y0 = ye - 0.06, dy = 0.054;
        ft.SetTextSize(22);
        ft.DrawLatex(col[0], y0, "q#upoint#eta");
        for (size_t k = 0; k < F.cols.size(); ++k) ft.DrawLatex(col[k + 1], y0, F.cols[k].head.c_str());
        ft.DrawLatex(col[nc - 1], y0, "#chi^{2}/ndf");
        bool anylim = false;
        const int i0 = pp * per, i1 = std::min(n, i0 + per);
        for (int ip = i0; ip < i1; ++ip) {
            const TF1* f = items[ip].fit; const auto& r = items[ip].r;
            const double y = y0 - (ip - i0 + 1) * dy;
            ft.DrawLatex(col[0], y, Form("[%.1f, %.1f]", r.first, r.second));
            for (size_t k = 0; k < F.cols.size(); ++k) {
                anylim |= (*AtLimit(f, F.cols[k].ipar) != '\0');
                ft.DrawLatex(col[k + 1], y, (Form(F.cols[k].fmt, f->GetParameter(F.cols[k].ipar)) + std::string(AtLimit(f, F.cols[k].ipar))).c_str());
            }
            ft.DrawLatex(col[nc - 1], y, Form("%.2f", f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0.));
        }
        if (anylim) ft.DrawLatex(col[0], y0 - (i1 - i0 + 1) * dy, "* at a fit limit");
    }
    }
    RequireDataArea(path);
    gSystem->mkdir(gSystem->DirName(path.c_str()), kTRUE);
    c.SaveAs(path.c_str());
    return stats;
}

// ---------------------------------------------------------------- drivers
TFile* LoadMC(bool truth, DrCorrSample& id, const char* what)
{
    MCTrigEffBinning::ScopedSpace s(truth);
    id = GetDrCorrSample(kSample, true);
    TFile* f = Open(DrCorrSinglesFitFile(id, true));
    MCTrigEffBinning::CheckStamp(f, what);
    if (!Mu4FineQEta::IsStamped(f)) throw std::runtime_error(std::string("not Mu4FineQEta-stamped: ") + f->GetName());
    return f;
}
TFile* LoadData()
{
    const DrCorrSample id = GetDrCorrSample(kSample, true);
    TFile* f = Open(DrCorrDataRefDir(id) + "trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit.root");
    if (!Mu4FineQEta::IsStamped(f)) throw std::runtime_error("data singles fit file is not Mu4FineQEta-stamped");
    return f;
}
std::vector<std::string> MCHead(const DrCorrSample& id, bool truth, size_t ic)
{
    std::vector<std::string> h = {id.singles_text, "Tight muons, " + kChargeTex[ic]};   // two lines: one runs into the parameter pad
    if (truth) h.push_back("binned in truth p_{T}, q#upoint#eta, charge");
    return h;
}
const char* kDataLeg = "#splitline{pp 2024 data,}{tag-and-probe P(2mu4 | mu4 tag, #DeltaR > 0.8)}";

// C: primary Step 1 = MC points + MC fit as applied + fit/MC
void PlotC(bool truth)
{
    std::cout << "\n=== C: MC points + MC fit, " << (truth ? "truth" : "reco") << " space ===" << std::endl;
    DrCorrSample id;
    TFile* f = LoadMC(truth, id, "split C");
    const auto& qr = Mu4FineQEta::RangesOf(f);
    const auto grp = Mu4FineQEta::SplitGroups(qr);
    const std::string base = truth ? kPlotRoot + "mc_based_truth_binned/truth_binned_only/step1_singles/" : kErfAltDir + "mc_pp24_full/";
    const std::string fullName = truth ? "step1_eff_pt_in_q_eta_bins_" : "eff_pt_in_q_eta_bins_";
    for (size_t ic = 0; ic < 2; ++ic) {
        std::vector<Item> all;
        for (const auto& r : qr) {
            const std::string sfx = kCharges[ic] + "_" + pairToSuffix(r);
            all.push_back({r, CloneG(Get<TGraphAsymmErrors>(f, "g_mc_pt_vs_q_eta_" + sfx)), nullptr, Get<TF1>(f, "f_mc_pt_vs_q_eta_" + sfx),
                           ExclOf(f, "g_mc_pt_vs_q_eta_" + sfx)});
        }
        SetStyle st{RatioKind::FitOverPts, kMCColor, kMCColor, 21, "#varepsilon_{MC}(mu4)", "fit / MC", "MC fit",
                    truth ? "#splitline{MC, P(mu4 | reconstructed #mu),}{binned in truth p_{T}, q#upoint#eta, charge}" : "MC, P(mu4 | reconstructed #mu)",
                    "", "fit", MCHead(id, truth, ic)};
        st.charge = kChargeTex[ic];
        // truth space: the headline states the binning; the population is still reconstructed muons
        const auto stats = DrawSet(OutPath(base, fullName + kCharges[ic] + ".png"), "C" + std::string(truth ? "t_" : "r_") + kCharges[ic], all, st);
        std::cout << "STATS " << (truth ? "truth" : "reco") << " " << kCharges[ic] << "\n  q_eta_lo q_eta_hi chi2/ndf max|fit/MC-1| n(|fit/MC-1|>0.05)\n";
        for (const auto& s : stats) std::cout << Form("  %5.1f %5.1f %7.2f %7.4f %d", s.r.first, s.r.second, s.chi2ndf, s.maxdev, s.nout) << std::endl;
        for (size_t k = 0; k < grp.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k].idx) sub.push_back(all[i]);
            DrawSet(OutPath(base + "split/", truth ? SplitName(kCharges[ic], grp[k].tag.c_str()) : fullName + kCharges[ic] + "_q_eta_" + grp[k].tag + ".png"), "Cs" + std::string(truth ? "t_" : "r_") + kCharges[ic] + "_" + grp[k].tag, sub, st, true);
        }
    }
}

// B/D: data vs MC (MC fit as applied), MC/data ratio
void PlotB(bool truth)
{
    if (truth) throw std::runtime_error("PlotB: MC vs data is reco-space only (truth-binned MC has no data analogue)");
    std::cout << "\n=== B/D: data vs MC, " << (truth ? "truth" : "reco") << " space, split ===" << std::endl;
    DrCorrSample id;
    TFile* ffit = LoadMC(truth, id, "split B");
    TFile* fdat = LoadData();
    const auto& qr = Mu4FineQEta::RangesOf(ffit);
    const auto grp = Mu4FineQEta::SplitGroups(qr);
    const std::string dir = kPlotRoot + (truth ? "mc_based_truth_binned/truth_binned_only/step1_singles/mc_vs_data/split/" : "mc_based/step1_singles/mc_vs_data/split/");
    for (size_t ic = 0; ic < 2; ++ic) {
        for (size_t k = 0; k < grp.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k].idx) {
                const auto& r = qr[i];
                const std::string sfx = pairToSuffix(r);
                sub.push_back({r, CloneG(Get<TGraphAsymmErrors>(ffit, "g_mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx)),
                               CloneG(Get<TGraphAsymmErrors>(fdat, "g_pt2nd_vs_q_eta2nd_" + kDataSign[ic] + "_2mu4_sepr_py_" + sfx + "_divided")),
                               Get<TF1>(ffit, "f_mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx),
                               ExclOf(ffit, "g_mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx)});
            }
            SetStyle st{RatioKind::PtsOverOther, kMCColor, kMCColor, 21, "efficiency", "MC / data", "MC fit",
                        "MC, P(mu4 | reconstructed #mu)", kDataLeg, "fit", MCHead(id, truth, ic)};
            st.charge = kChargeTex[ic];
            // truth space: the headline states the binning; the population is still reconstructed muons
            DrawSet(OutPath(dir, SplitName(kCharges[ic], grp[k].tag.c_str())), "B" + std::string(truth ? "t_" : "r_") + kCharges[ic] + "_" + grp[k].tag, sub, st, true);
        }
    }
}

// F: data pT turn-on split
void PlotF()
{
    std::cout << "\n=== F: data turn-on, split ===" << std::endl;
    TFile* fdat = LoadData();
    const auto& qr = Mu4FineQEta::RangesOf(fdat);
    const auto grp = Mu4FineQEta::SplitGroups(qr);
    const std::string dir = kErfAltDir + "data_pp24/";
    const char* chtag[2] = {"mu+", "mu-"};
    for (size_t ic = 0; ic < 2; ++ic) {
        std::vector<Item> all;
        for (const auto& r : qr) {
            const std::string nm = kDataSign[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
            all.push_back({r, CloneG(Get<TGraphAsymmErrors>(fdat, "g_pt2nd_vs_q_eta2nd_" + nm)), nullptr, Get<TF1>(fdat, "f_pt2nd_vs_q_eta2nd_" + nm)});
        }
        {
            SetStyle st{RatioKind::FitOverPts, kDataColor, kBlue + 1, 20, "efficiency", "fit / data", "data fit",
                        kDataLeg, "", "fit", {"pp 2024 data, " + kChargeTex[ic]}};
            st.charge = kChargeTex[ic];
            DrawSet(OutPath(dir, std::string("eff_pt_in_q_eta_bins_") + kCharges[ic] + ".png"), "Ff_" + kCharges[ic], all, st);
        }
        for (size_t k = 0; k < grp.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k].idx) {
                const auto& r = qr[i];
                const std::string nm = kDataSign[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                sub.push_back({r, CloneG(Get<TGraphAsymmErrors>(fdat, "g_pt2nd_vs_q_eta2nd_" + nm)), nullptr, Get<TF1>(fdat, "f_pt2nd_vs_q_eta2nd_" + nm)});
            }
            SetStyle st{RatioKind::FitOverPts, kDataColor, kBlue + 1, 20, "efficiency", "fit / data", "data fit",
                        kDataLeg, "", "fit", {"pp 2024 data, " + kChargeTex[ic]}};
            st.charge = kChargeTex[ic];
            DrawSet(OutPath(dir + "split/", std::string("eff_pt_in_q_eta_bins_") + kCharges[ic] + "_q_eta_" + grp[k].tag + ".png"), "F_" + kCharges[ic] + "_" + grp[k].tag, sub, st, true);
        }
    }
}

}  // namespace Split

void plot_mu4_singles_qeta_split()
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::PlotC(false);
    Split::PlotC(true);
    Split::PlotB(false);   // reco space only: a truth-binned MC eps has no data analogue (plot_mc_trig_eff.cxx truth_bin)
    Split::PlotA();
    Split::PlotF();
}
