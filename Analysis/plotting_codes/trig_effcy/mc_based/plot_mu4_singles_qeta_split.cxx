// =================================================================================================
// plot_mu4_singles_qeta_split.cxx -- pp24 Step-1 single-muon mu4 efficiency vs pT in the 0.1 q*eta
// bins, SPLIT into 4 q*eta groups per charge with a per-panel zoomed y axis (readability of the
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
#include <vector>

#include <TCanvas.h>
#include <TF1.h>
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

// display GROUPS (the only new constants): boundaries on the bin centre
struct Group { double lo, hi; const char* tag; int nexpect; };
const std::vector<Group> kGroups = {{-2.4, -1.0, "m2.4_m1.0", 13}, {-1.0, 0.0, "m1.0_0.0", 9},
                                    {0.0, 1.0, "0.0_1.0", 10},   {1.0, 2.2, "1.0_2.2", 12}};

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
struct Grid { int ncol, nrow; };
Grid GridFor(int n) { Grid g; g.ncol = (int)std::ceil(std::sqrt((double)n)); g.nrow = (int)std::ceil((double)n / g.ncol); return g; }

TPad* CellPad(TCanvas& c, int ip, const Grid& g, const std::string& tag)
{
    c.cd();
    const int col = ip % g.ncol, row = ip / g.ncol;
    auto* p = new TPad(Form("cell_%s_%d", tag.c_str(), ip), "", col / (double)g.ncol, 1.0 - (row + 1) / (double)g.nrow,
                       (col + 1) / (double)g.ncol, 1.0 - row / (double)g.nrow);
    p->SetMargin(0, 0, 0, 0); p->Draw();
    return p;
}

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

std::vector<std::vector<int>> Groups(const QEtaBinning& rg)
{
    std::vector<std::vector<int>> out(kGroups.size());
    int tot = 0;
    for (size_t i = 0; i < rg.size(); ++i) {
        const double c = 0.5 * (rg[i].first + rg[i].second);
        for (size_t k = 0; k < kGroups.size(); ++k)
            if (c >= kGroups[k].lo && (c < kGroups[k].hi || (k + 1 == kGroups.size() && c <= kGroups[k].hi))) { out[k].push_back((int)i); ++tot; break; }
    }
    if (tot != (int)rg.size()) throw std::runtime_error("plot_mu4_singles_qeta_split: group assignment lost bins");
    for (size_t k = 0; k < kGroups.size(); ++k)
        if ((int)out[k].size() != kGroups[k].nexpect)
            throw std::runtime_error(Form("plot_mu4_singles_qeta_split: group %s has %d bins, expected %d", kGroups[k].tag, (int)out[k].size(), kGroups[k].nexpect));
    return out;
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
    const auto grp = Groups(qr);
    const std::string head = id.singles_text + ", Tight muons";
    const std::string dir = kPlotRoot + "mc_based_truth_binned/step1_singles/split/";
    for (size_t ic = 0; ic < 2; ++ic) {
        for (size_t k = 0; k < kGroups.size(); ++k) {
            const int n = (int)grp[k].size();
            const Grid g = GridFor(n + 1);
            const std::string tag = "A_" + kCharges[ic] + "_" + kGroups[k].tag;
            TCanvas c(("c_" + tag).c_str(), "", kPanelW * g.ncol, kPanelH * g.nrow);
            TGraphAsymmErrors *lr = nullptr, *lt = nullptr;
            for (int ip = 0; ip < n; ++ip) {
                const auto& r = qr[grp[k][ip]];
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
            TextPad(c, n, g, tag);
            Head({head + ", " + kChargeTex[ic]});
            auto* leg = new TLegend(0.04, 0.55, 0.96, 0.78);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(27);
            leg->AddEntry(lr, "MC, binned in reco p_{T}, q#upoint#eta", "PE");
            leg->AddEntry(lt, "MC, binned in truth p_{T}, q#upoint#eta, charge", "PE");
            leg->Draw();
            c.SaveAs(OutPath(dir, SplitName(kCharges[ic], kGroups[k].tag)).c_str());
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

enum class RatioKind { FitOverPts, PtsOverOther };
struct Item { std::pair<float, float> r; TGraphAsymmErrors* pts; TGraphAsymmErrors* other; TF1* fit; };
struct SetStyle {
    RatioKind kind; Color_t ptsCol, curveCol; int ptsMk;
    std::string ytitle, rtitle, fitName, legPts, legOther, legFit;
    std::vector<std::string> head;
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

std::vector<Stat> DrawSet(const std::string& path, const std::string& tag, const std::vector<Item>& items, const SetStyle& st)
{
    const int n = (int)items.size();
    const int maxRows = 13;                                  // parameter rows per pad
    const int npp = (int)std::ceil(n / (double)maxRows), per = (int)std::ceil(n / (double)npp);
    const Grid g = GridFor(n + 1 + npp);
    TCanvas c(("c_" + tag).c_str(), "", kPanelW * g.ncol, kPanelH * g.nrow);
    std::vector<Stat> stats;
    const double piv = items.at(0).fit->GetXmin();
    TGraphAsymmErrors *lp = nullptr, *lo_ = nullptr; TGraph* lf = nullptr;
    for (int ip = 0; ip < n; ++ip) {
        const Item& it = items[ip];
        CheckErfForm(it.fit);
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
        ft.DrawLatex(0.03, 0.95, "#varepsilon(p_{T}) = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))]");
        ft.DrawLatex(0.10, 0.90, Form("#times [1 + c ln(1 + (p_{T}-%g)/%g)],  %s", piv, piv, st.fitName.c_str()));
        ft.DrawLatex(0.03, 0.85, "drawn as applied: min(#varepsilon(p_{T}), 1)");
        const double col[6] = {0.03, 0.30, 0.44, 0.59, 0.73, 0.86};
        const double y0 = 0.79, dy = 0.054;
        ft.SetTextSize(22);
        const char* hdr[6] = {"q#upoint#eta", "P", "m [GeV]", "s [GeV]", "c", "#chi^{2}/ndf"};
        for (int j = 0; j < 6; ++j) ft.DrawLatex(col[j], y0, hdr[j]);
        bool anylim = false;
        const int i0 = pp * per, i1 = std::min(n, i0 + per);
        for (int ip = i0; ip < i1; ++ip) {
            const TF1* f = items[ip].fit; const auto& r = items[ip].r;
            const double y = y0 - (ip - i0 + 1) * dy;
            for (int j : {2, 0, 1, 3}) anylim |= (*AtLimit(f, j) != '\0');
            ft.DrawLatex(col[0], y, Form("[%.1f, %.1f]", r.first, r.second));
            ft.DrawLatex(col[1], y, Form("%.3f%s", f->GetParameter(2), AtLimit(f, 2)));
            ft.DrawLatex(col[2], y, Form("%.2f%s", f->GetParameter(0), AtLimit(f, 0)));
            ft.DrawLatex(col[3], y, Form("%.2f%s", f->GetParameter(1), AtLimit(f, 1)));
            ft.DrawLatex(col[4], y, Form("%.3f%s", f->GetParameter(3), AtLimit(f, 3)));
            ft.DrawLatex(col[5], y, Form("%.2f", f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0.));
        }
        if (anylim) ft.DrawLatex(col[0], y0 - (i1 - i0 + 1) * dy, "* at a fit limit");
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
    const auto grp = Groups(qr);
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
        for (size_t k = 0; k < kGroups.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k]) sub.push_back(all[i]);
            DrawSet(OutPath(base + "split/", SplitName(kCharges[ic], kGroups[k].tag)), "Cs" + std::string(truth ? "t_" : "r_") + kCharges[ic] + "_" + kGroups[k].tag, sub, st);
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
    const auto grp = Groups(qr);
    const std::string dir = kPlotRoot + (truth ? "mc_based_truth_binned/truth_binned_only/step1_singles/mc_vs_data/split/" : "mc_based/step1_singles/mc_vs_data/split/");
    for (size_t ic = 0; ic < 2; ++ic) {
        for (size_t k = 0; k < kGroups.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k]) {
                const auto& r = qr[i];
                const std::string sfx = pairToSuffix(r);
                sub.push_back({r, CloneG(Get<TGraphAsymmErrors>(ffit, "g_mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx)),
                               CloneG(Get<TGraphAsymmErrors>(fdat, "g_pt2nd_vs_q_eta2nd_" + kDataSign[ic] + "_2mu4_sepr_py_" + sfx + "_divided")),
                               Get<TF1>(ffit, "f_mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx)});
            }
            SetStyle st{RatioKind::PtsOverOther, kMCColor, kMCColor, 21, "efficiency", "MC / data", "MC fit",
                        "MC, P(mu4 | reconstructed #mu)", kDataLeg, "fit", MCHead(id, truth, ic)};
            // truth space: the headline states the binning; the population is still reconstructed muons
            DrawSet(OutPath(dir, SplitName(kCharges[ic], kGroups[k].tag)), "B" + std::string(truth ? "t_" : "r_") + kCharges[ic] + "_" + kGroups[k].tag, sub, st);
        }
    }
}

// F: data pT turn-on split
void PlotF()
{
    std::cout << "\n=== F: data turn-on, split ===" << std::endl;
    TFile* fdat = LoadData();
    const auto& qr = Mu4FineQEta::RangesOf(fdat);
    const auto grp = Groups(qr);
    const std::string dir = kPlotRoot + "mu4/pT_fitting/pp24/split/";
    const char* chtag[2] = {"mu+", "mu-"};
    for (size_t ic = 0; ic < 2; ++ic) {
        for (size_t k = 0; k < kGroups.size(); ++k) {
            std::vector<Item> sub;
            for (int i : grp[k]) {
                const auto& r = qr[i];
                const std::string nm = kDataSign[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                sub.push_back({r, CloneG(Get<TGraphAsymmErrors>(fdat, "g_pt2nd_vs_q_eta2nd_" + nm)), nullptr, Get<TF1>(fdat, "f_pt2nd_vs_q_eta2nd_" + nm)});
            }
            SetStyle st{RatioKind::FitOverPts, kDataColor, kBlue + 1, 20, "efficiency", "fit / data", "data fit",
                        kDataLeg, "", "fit", {"pp 2024 data, " + kChargeTex[ic]}};
            DrawSet(OutPath(dir, std::string("trg_effcy_pT_fitting_2mu4_") + chtag[ic] + "_q_eta_" + kGroups[k].tag + ".png"), "F_" + kCharges[ic] + "_" + kGroups[k].tag, sub, st);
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
