// =================================================================================================
// plot_mu4_singles_qeta_split.cxx -- pp24 Step-1 single-muon mu4 efficiency vs pT in the 0.1 q*eta
// bins, SPLIT into q*eta groups of 8 bins per charge (Mu4FineQEta::SplitGroups; 4 columns x 2 rows + a right-hand text column) with a per-panel zoomed y axis (readability of the
// 44-panel originals; docs/tracking/mu4_fine_q_eta_no_dr_scale.md).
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
const char* kSample = "pp_full";
const std::vector<std::string> kCharges  = {"muplus", "muminus"};
const std::vector<std::string> kDataSign = {"sign1", "sign2"};        // sign1 = mu+, sign2 = mu-
const std::vector<std::string> kChargeTex = {"#mu^{+}", "#mu^{-}"};
const Color_t kMCColor = kRed + 1, kDataColor = kBlack;
const double kXlo = 4.0;
double kXhi = 60.0;   // settable: the D19 alternative (pt80_study/) draws to 80 GeV
const int kPanelW = 700, kPanelH = 600;

const double kSideW = 1.6 * kPanelW;   // right-hand text column of the split PNGs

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
struct Grid { int ncol, nrow, W, H; double sidew; };   // W,H canvas pixels; sidew = right-hand text column (0 = none)
Grid GridFor(int n) { Grid g; g.ncol = (int)std::ceil(std::sqrt((double)n)); g.nrow = (int)std::ceil((double)n / g.ncol); g.W = kPanelW * g.ncol; g.H = kPanelH * g.nrow; g.sidew = 0; return g; }
// split PNG: kSplitCols columns of panels + the side column on the right
Grid SplitGridFor(int n)
{
    Grid g; g.ncol = Mu4FineQEta::kSplitCols; g.nrow = (int)std::ceil((double)n / g.ncol); g.sidew = kSideW;
    g.W = (int)(kPanelW * g.ncol + kSideW); g.H = kPanelH * g.nrow;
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
TPad* SidePad(TCanvas& c, const Grid& g, const std::string& tag)
{
    c.cd();
    auto* p = new TPad(("side_" + tag).c_str(), "", 1.0 - g.sidew / g.W, 0, 1, 1);
    p->SetMargin(0, 0, 0, 0); p->Draw(); p->cd();
    return p;
}
// text cursor of the side column: y in pixels from the top; font sizes are pixels (font 43)
struct Side {
    double H, s, y;
    Side(const Grid& g, double size) : H(g.H), s(size), y(0.6 * size) {}
    void Line(const std::string& t, double x = 0.03, double size = 0, double gap = 1.3)
    {
        const double sz = size > 0 ? size : s;
        TLatex l; l.SetNDC(); l.SetTextFont(43); l.SetTextSize(sz); l.SetTextAlign(13);
        l.DrawLatex(x, 1.0 - y / H, t.c_str());
        y += gap * sz;
    }
    void Legend(const std::vector<std::tuple<TObject*, std::string, const char*>>& e)
    {
        int rows = 0;
        for (const auto& t : e) rows += 1 + (std::get<1>(t).find("#splitline") != std::string::npos);
        const double h = 1.55 * s * rows;
        auto* leg = new TLegend(0.03, 1.0 - (y + h) / H, 0.97, 1.0 - y / H);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(s);
        for (const auto& t : e) leg->AddEntry(std::get<0>(t), std::get<1>(t).c_str(), std::get<2>(t));
        leg->Draw();
        y += h + 0.6 * s;
    }
};

const double kRatioFrac = 0.32;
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
    const std::string head = id.singles_text + ", Tight muons";
    const std::string dir = kPlotRoot + "mc_based_truth_binned/step1_singles/split/";
    for (size_t ic = 0; ic < 2; ++ic) {
        for (size_t k = 0; k < grp.size(); ++k) {
            const int n = (int)grp[k].idx.size();
            const Grid g = SplitGridFor(n);
            const std::string tag = "A_" + kCharges[ic] + "_" + grp[k].tag;
            TCanvas c(("c_" + tag).c_str(), "", g.W, g.H);
            TGraphAsymmErrors *lr = nullptr, *lt = nullptr;
            for (int ip = 0; ip < n; ++ip) {
                const auto& r = qr[grp[k].idx[ip]];
                const std::string sfx = kCharges[ic] + "_" + pairToSuffix(r);
                auto* gr = CloneG(Get<TGraphAsymmErrors>(fr, "g_mc_pt_vs_q_eta_" + sfx));
                auto* gt = CloneG(Get<TGraphAsymmErrors>(ft, "g_mc_pt_vs_q_eta_" + sfx));
                StyleG(gr, kBlack, 20); StyleG(gt, kRed + 1, 24);
                lr = gr; lt = gt;
                int nunm = 0;
                auto* rat = TruthOverReco(gt, gr, nunm);
                if (nunm) std::cout << "  [" << tag << "] " << QLabel(r) << ": " << nunm << " reco point(s) without truth partner" << std::endl;
                StyleG(rat, kBlack, 20, 0.9);
                double lo = 1e9, hi = -1e9; Extent(gr, lo, hi); Extent(gt, lo, hi); Pad10(lo, hi);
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
                Label(s.top, QLabel(r));
                s.bot->cd();
                TH1F* f2 = s.bot->DrawFrame(kXlo, rlo, kXhi, rhi); StyleAxes(f2, true, "truth / reco", "p_{T} [GeV]");
                UnitLine(rlo, rhi);
                rat->Draw("PZ same");
            }
            SidePad(c, g, tag);
            Side sd(g, g.nrow == 1 ? 21 : 27);
            sd.Line(head + ", " + kChargeTex[ic]);
            sd.y += 0.4 * sd.s;
            sd.Legend({{lr, "MC, binned in reco p_{T}, q#upoint#eta", "PE"},
                       {lt, "MC, binned in truth p_{T}, q#upoint#eta, charge", "PE"}});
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
struct Item { std::pair<float, float> r; TGraphAsymmErrors* pts; TGraphAsymmErrors* other; TF1* fit; };
struct SetStyle {
    RatioKind kind; Color_t ptsCol, curveCol; int ptsMk;
    std::string ytitle, rtitle, fitName, legPts, legOther, legFit;
    std::vector<std::string> head;
    const FitForm* form = nullptr;   // nullptr = ErfLogForm()
};
struct Stat { std::pair<float, float> r; double chi2ndf, maxdev; int nout; };   // nout: points with |fit/pts - 1| > 0.05

// the fit as the analysis applies it: evaluated from the first measured point, x clamped to the TF1
// range, capped at 1
double AppliedFit(const TF1* f, const TGraph* g, double x)
{
    const double x0 = Mu4FineQEta::FitEvalMin(f, g);
    return std::min(f->Eval(std::min(std::max(x, x0), f->GetXmax())), 1.0);
}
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
    TGraphAsymmErrors *lp = nullptr, *lo_ = nullptr; TGraph* lf = nullptr;
    for (int ip = 0; ip < n; ++ip) {
        const Item& it = items[ip];
        (st.form ? *st.form : ErfLogForm()).check(it.fit);
        if (it.fit->GetXmin() != piv) throw std::runtime_error("fit pivot differs between panels");
        StyleG(it.pts, st.ptsCol, st.ptsMk);
        if (it.other) StyleG(it.other, kBlack, 20);
        const double x0 = Mu4FineQEta::FitEvalMin(it.fit, it.pts);
        auto* gline = new TGraph(300);
        double lo = 1e9, hi = -1e9; Extent(it.pts, lo, hi); if (it.other) Extent(it.other, lo, hi);
        for (int i = 0; i < 300; ++i) {
            const double x = x0 * std::pow(kXhi / x0, i / 299.0), y = AppliedFit(it.fit, it.pts, x);
            gline->SetPoint(i, x, y); lo = std::min(lo, y); hi = std::max(hi, y);
        }
        gline->SetLineColor(st.curveCol); gline->SetLineWidth(2);
        Pad10(lo, hi);
        lp = it.pts; lo_ = it.other; lf = gline;
        TGraphAsymmErrors* rat = st.kind == RatioKind::FitOverPts ? FitOverPoints(it.fit, it.pts) : RatioInDataBins(it.pts, it.other);
        StyleG(rat, st.ptsCol, st.ptsMk, 0.9);
        if (st.kind == RatioKind::FitOverPts) {
            Stat s{it.r, it.fit->GetNDF() > 0 ? it.fit->GetChisquare() / it.fit->GetNDF() : 0., 0., 0};
            for (int i = 0; i < rat->GetN(); ++i) {
                const double d = std::fabs(rat->GetY()[i] - 1.0);
                s.maxdev = std::max(s.maxdev, d); if (d > 0.05) ++s.nout;
            }
            stats.push_back(s);
        }
        double rlo = 1e9, rhi = -1e9; Extent(rat, rlo, rhi); Pad10(rlo, rhi); NiceRange(rlo, rhi);
        TPad* cell = CellPad(c, ip, g, tag);
        Sub s = MakeSub(cell, Form("%s_%d", tag.c_str(), ip));
        s.top->cd();
        TH1F* f1 = s.top->DrawFrame(kXlo, lo, kXhi, hi); StyleAxes(f1, false, st.ytitle.c_str());
        UnitLine(lo, hi);
        gline->Draw("L same"); if (it.other) it.other->Draw("PZ same"); it.pts->Draw("PZ same");
        Label(s.top, QLabel(it.r));
        s.bot->cd();
        TH1F* f2 = s.bot->DrawFrame(kXlo, rlo, kXhi, rhi); StyleAxes(f2, true, st.rtitle.c_str(), "p_{T} [GeV]");
        UnitLine(rlo, rhi);
        rat->Draw("PZ same");
    }
    if (!split) {
    // legend pad
    TextPad(c, n, g, tag);
    Head(st.head);
    const double ytop = 0.93 - 0.075 * st.head.size() - 0.03;
    auto* leg = new TLegend(0.04, std::max(0.03, ytop - 0.17 * (2 + (lo_ ? 1 : 0))), 0.96, ytop);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(27);
    leg->AddEntry(lp, st.legPts.c_str(), "PE");
    leg->AddEntry(lf, st.legFit.c_str(), "L");
    if (lo_) leg->AddEntry(lo_, st.legOther.c_str(), "PE");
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
    } else {
        SidePad(c, g, tag);
        Side sd(g, g.nrow == 1 ? 21 : 27);
        for (const auto& l : st.head) sd.Line(l);
        sd.y += 0.4 * sd.s;
        std::vector<std::tuple<TObject*, std::string, const char*>> le = {{lp, st.legPts, "PE"}, {lf, st.legFit, "L"}};
        if (lo_) le.push_back({lo_, st.legOther, "PE"});
        sd.Legend(le);
        sd.y += 0.4 * sd.s;
        const FitForm& F = st.form ? *st.form : ErfLogForm();
        for (size_t k = 0; k < F.eq.size(); ++k)
            sd.Line(Form(F.eq[k].c_str(), piv, piv) + std::string(k + 1 == F.eq.size() ? ",  " + st.fitName : ""));
        sd.Line("drawn as applied: min(#varepsilon(p_{T}), 1)", 0.03, 0, 1.6);
        const int nc = (int)F.cols.size() + 2;
        std::vector<double> col(nc);
        col[0] = 0.03; for (int k = 1; k < nc; ++k) col[k] = 0.24 + (0.97 - 0.24 - 0.11) * (k - 1) / (nc - 2);
        std::vector<std::string> hdr = {"q#upoint#eta"};
        for (const auto& c : F.cols) hdr.push_back(c.head);
        hdr.push_back("#chi^{2}/ndf");
        for (int j = 0; j < nc; ++j) { const double y0 = sd.y; sd.Line(hdr[j], col[j], 0, 0); sd.y = y0; }
        sd.y += 1.3 * sd.s;
        bool anylim = false;
        for (int ip = 0; ip < n; ++ip) {
            const TF1* f = items[ip].fit; const auto& r = items[ip].r;
            std::vector<std::string> cells = {Form("[%.1f, %.1f]", r.first, r.second)};
            for (const auto& c : F.cols) {
                anylim |= (*AtLimit(f, c.ipar) != '\0');
                cells.push_back(Form(c.fmt, f->GetParameter(c.ipar)) + std::string(AtLimit(f, c.ipar)));
            }
            cells.push_back(Form("%.2f", f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0.));
            const double y0 = sd.y;
            for (int j = 0; j < nc; ++j) { sd.y = y0; sd.Line(cells[j], col[j], 0, 0); }
            sd.y = y0 + 1.25 * sd.s;
        }
        if (anylim) sd.Line("* at a fit limit");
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
    const std::string base = kPlotRoot + (truth ? "mc_based_truth_binned/truth_binned_only/step1_singles/" : "mc_based/step1_singles/");
    for (size_t ic = 0; ic < 2; ++ic) {
        std::vector<Item> all;
        for (const auto& r : qr) {
            const std::string sfx = kCharges[ic] + "_" + pairToSuffix(r);
            all.push_back({r, CloneG(Get<TGraphAsymmErrors>(f, "g_mc_pt_vs_q_eta_" + sfx)), nullptr, Get<TF1>(f, "f_mc_pt_vs_q_eta_" + sfx)});
        }
        SetStyle st{RatioKind::FitOverPts, kMCColor, kMCColor, 21, "#varepsilon_{MC}(mu4)", "fit / MC", "MC fit",
                    "MC, P(mu4 | reconstructed #mu)", "", "fit", MCHead(id, truth, ic)};
        // truth space: the headline states the binning; the population is still reconstructed muons
        const auto stats = DrawSet(OutPath(base, "step1_eff_pt_in_q_eta_bins_" + kCharges[ic] + ".png"), "C" + std::string(truth ? "t_" : "r_") + kCharges[ic], all, st);
        std::cout << "STATS " << (truth ? "truth" : "reco") << " " << kCharges[ic] << "\n  q_eta_lo q_eta_hi chi2/ndf max|fit/MC-1| n(|fit/MC-1|>0.05)\n";
        for (const auto& s : stats) std::cout << Form("  %5.1f %5.1f %7.2f %7.4f %d", s.r.first, s.r.second, s.chi2ndf, s.maxdev, s.nout) << std::endl;
        for (size_t k = 0; k < grp.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k].idx) sub.push_back(all[i]);
            DrawSet(OutPath(base + "split/", SplitName(kCharges[ic], grp[k].tag.c_str())), "Cs" + std::string(truth ? "t_" : "r_") + kCharges[ic] + "_" + grp[k].tag, sub, st, true);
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
                               Get<TF1>(ffit, "f_mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx)});
            }
            SetStyle st{RatioKind::PtsOverOther, kMCColor, kMCColor, 21, "efficiency", "MC / data", "MC fit",
                        "MC, P(mu4 | reconstructed #mu)", kDataLeg, "fit", MCHead(id, truth, ic)};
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
    const std::string dir = kPlotRoot + "mu4/pT_fitting/pp24/split/";
    const char* chtag[2] = {"mu+", "mu-"};
    for (size_t ic = 0; ic < 2; ++ic) {
        for (size_t k = 0; k < grp.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k].idx) {
                const auto& r = qr[i];
                const std::string nm = kDataSign[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                sub.push_back({r, CloneG(Get<TGraphAsymmErrors>(fdat, "g_pt2nd_vs_q_eta2nd_" + nm)), nullptr, Get<TF1>(fdat, "f_pt2nd_vs_q_eta2nd_" + nm)});
            }
            SetStyle st{RatioKind::FitOverPts, kDataColor, kBlue + 1, 20, "efficiency", "fit / data", "data fit",
                        kDataLeg, "", "fit", {"pp 2024 data, " + kChargeTex[ic]}};
            DrawSet(OutPath(dir, std::string("trg_effcy_pT_fitting_2mu4_") + chtag[ic] + "_q_eta_" + grp[k].tag + ".png"), "F_" + kCharges[ic] + "_" + grp[k].tag, sub, st, true);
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
