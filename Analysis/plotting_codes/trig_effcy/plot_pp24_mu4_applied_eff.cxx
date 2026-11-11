// =============================================================================
// plot_pp24_mu4_applied_eff.cxx
//
// The pp24 single-muon mu4 efficiency against the points it was measured from
// (docs/tracking/mu4_fine_q_eta_no_dr_scale.md, item 1; mu4_low_pt_interp_dr_fine_pt.md §2).
// One panel per q*eta cell, one figure per (source, charge); data (tag-and-probe eps^nc) and MC
// (Pythia fullsim direct eps_MC) never share a panel. The q*eta bins are those of the fit file.
//
// Two figure families, each in two views (log pT: full range; `_zoom` = 4-10 GeV):
//   applied_eff_low_pt_interp/<source>/eff_pt_in_q_eta_bins_<charge>{,_zoom}.png
//       points + low-pT-interpolated eps (red) + fit-only eps (blue), with a ratio pad holding
//       the two as DISCRETE markers at the measured points. The interpolated ratio is 1 below
//       6 GeV by construction; it shows the blend and the region above.
//   fit_over_data/<source>/fit_over_data_<charge>{,_zoom}.png
//       fit / measured point alone, discrete markers: the size and the (pT, q*eta) pattern of
//       the fit's mismodelling.
// A vertical dashed line marks the 4.5 GeV analysis threshold. Lines are drawn by
// SingleMuEffEvaluator, the object every consumer evaluates, so the figures show what is applied.
// All panels of a figure share one ratio range, read from the points themselves.
//
// Usage (from Analysis/plotting_codes/trig_effcy/):
//   root -l -b -q 'plot_pp24_mu4_applied_eff.cxx+()'         // Tight, current products
//   root -l -b -q 'plot_pp24_mu4_applied_eff.cxx+(false)'    // Medium -> <source>/medium/
//   root -l -b -q 'plot_pp24_mu4_applied_eff.cxx+(true, "<data fit>", "<MC fit>", "<plot dir>")'
// =============================================================================
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TGraphAsymmErrors.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TList.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../Utilities/SingleMuEffEvaluator.h"
#include "../../Utilities/proj_range_to_suffix.cxx"

namespace {

const std::string kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
constexpr double kXLo = 4.0, kXHiFull = 60.0, kXHiZoom = 10.0, kThreshold = 4.5;

struct Source {
    std::string key;          // output subdirectory
    std::string label;        // legend text of the points
    std::string ratio_title;  // y title of the fit-only ratio
    SingleMuEffEvaluator::Src src;
    std::string fit_file;
    std::string wp_text;      // headline
};

// mc = the MC fit file (nullptr for data): it carries the points excluded as MC mis-simulation (blue open here)
struct Evs { SingleMuEffEvaluator* applied; SingleMuEffEvaluator* fit; TFile* mc = nullptr; };

const Color_t kExclColor = kBlue + 1;
const char* kLegExcl = "excluded: MC mis-simulation (not fitted)";
// the excluded-points graph <g_mc_pt_vs_q_eta_<charge>_<q*eta>>_excluded of a cell, or nullptr (data, coarse
// bins, no excluded point). Owned by the cache (one clone per cell; drawn in many figures).
TGraph* ExclPts(const Evs& e, int charge, const std::pair<float,float>& range)
{
    if (!e.mc) return nullptr;
    const std::string nm = std::string("g_mc_pt_vs_q_eta_") + (charge > 0 ? "muplus" : "muminus") + "_"
                         + pairToSuffix(range) + Mu4FineQEta::ExcludedSuffix();
    static std::map<std::string, TGraph*> cache;
    auto it = cache.find(nm);
    if (it != cache.end()) return it->second;
    TGraph* c = nullptr;
    if (auto* g = dynamic_cast<TGraphAsymmErrors*>(e.mc->Get(nm.c_str())))
        if (g->GetN() > 0) { c = (TGraph*)g->Clone(); c->GetListOfFunctions()->Clear(); }
    return cache[nm] = c;
}
bool AnyExcl(const Evs& e, int charge, const std::vector<int>& idx)
{
    for (int i : idx) if (ExclPts(e, charge, (*e.applied->q_eta_ranges)[i])) return true;
    return false;
}
void StyleExcl(TGraph* g, Style_t mk, double sz)
{
    g->SetMarkerColor(kExclColor); g->SetLineColor(kExclColor); g->SetMarkerStyle(mk); g->SetMarkerSize(sz); g->SetLineWidth(2);
}

TGraph* PointsOf(const Evs& e, int charge, const std::pair<float,float>& range)
{
    const std::string key = e.applied->Key(charge, pairToSuffix(range));
    auto it = e.applied->graph_map.find(key);
    if (it == e.applied->graph_map.end())
        throw std::runtime_error("plot_pp24_mu4_applied_eff: no graph for " + key);
    return it->second;
}

// Discrete model / point at the measured points. The applied eps exists from the analysis threshold up.
TGraphErrors* RatioAtPoints(TGraph* g, SingleMuEffEvaluator* ev, double eta, int charge, double x_hi, double x_min)
{
    auto* r = new TGraphErrors();
    for (int i = 0; i < g->GetN(); ++i) {
        const double x = g->GetX()[i], y = g->GetY()[i];
        if (x < x_min || x > x_hi || y <= 0.) continue;
        const double m = ev->Eval((float)x, (float)eta, charge);
        const double ey = 0.5 * (g->GetErrorYlow(i) + g->GetErrorYhigh(i));
        const int k = r->GetN();
        r->SetPoint(k, x, m / y);
        r->SetPointError(k, 0., m / y * ey / y);
    }
    return r;
}

double CellEta(const std::pair<float,float>& r, int charge) { return 0.5 * (r.first + r.second) * charge; }

// One ratio half-range for the whole figure: the largest deviation of a point, rounded up to 0.05.
double RatioHalfRange(const Evs& e, int charge, double x_hi, bool with_applied)
{
    double dmax = 0.05;
    for (const auto& r : *e.applied->q_eta_ranges) {
        TGraph* g = PointsOf(e, charge, r);
        const double eta = CellEta(r, charge);
        for (TGraph* gg : {g, ExclPts(e, charge, r)}) {   // measured + excluded points
            if (!gg) continue;
            std::unique_ptr<TGraphErrors> a(RatioAtPoints(gg, e.fit, eta, charge, x_hi, kXLo));
            for (int i = 0; i < a->GetN(); ++i) dmax = std::max(dmax, std::fabs(a->GetY()[i] - 1.));
            if (with_applied) {
                std::unique_ptr<TGraphErrors> b(RatioAtPoints(gg, e.applied, eta, charge, x_hi, kThreshold));
                for (int i = 0; i < b->GetN(); ++i) dmax = std::max(dmax, std::fabs(b->GetY()[i] - 1.));
            }
        }
    }
    return std::ceil(dmax / 0.05 + 1e-9) * 0.05 * 1.05;
}

TH1F* Frame(const std::string& name, double x_hi, double y_lo, double y_hi, const char* ytitle, bool logx,
            double text_scale, double yoff_mult = 1.)
{
    auto* fr = new TH1F(name.c_str(), "", 100, kXLo, x_hi);
    fr->SetMinimum(y_lo); fr->SetMaximum(y_hi);
    fr->GetXaxis()->SetTitle("p_{T} [GeV]");
    fr->GetYaxis()->SetTitle(ytitle);
    fr->GetXaxis()->SetTitleSize(0.065 * text_scale); fr->GetXaxis()->SetLabelSize(0.058 * text_scale);
    fr->GetYaxis()->SetTitleSize(0.065 * text_scale); fr->GetYaxis()->SetLabelSize(0.058 * text_scale);
    fr->GetXaxis()->SetTitleOffset(1.0); fr->GetYaxis()->SetTitleOffset(1.1 / text_scale * yoff_mult);
    fr->GetYaxis()->SetNdivisions(505);
    if (logx) { fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); }
    fr->Draw("AXIS");
    return fr;
}

void Grid(int n, int& ncols, int& nrows)
{
    ncols = (int)std::ceil(std::sqrt((double)n));          // ncols >= nrows
    nrows = (int)std::ceil((double)n / ncols);
    if (n == ncols * nrows) ++nrows;                       // the legend needs an empty pad
}

// Split views (D20): chunks of Mu4FineQEta::kSplitPanels cells (Mu4FineQEta::SplitGroups), drawn
// Mu4FineQEta::kSplitCols per row. No side column and no parameter table (D23): every panel label names the
// charge and a minimal legend (markers, curves, fitted form, min(eps, 1) cap) sits in the LAST panel, whose y
// range is raised to make room, so a crop to the panels stays self-explanatory.
constexpr double kPanelW = 420., kSplitPanelW = 560.;   // px: panel width of the full / split figures

std::vector<int> AllBins(int n) { std::vector<int> v(n); for (int i = 0; i < n; ++i) v[i] = i; return v; }

// Axis range from [lo, hi]: 10 % padding each side, span at least 0.05.
void PaddedRange(double lo, double hi, double& y_lo, double& y_hi)
{
    if (hi - lo < 0.05) { const double m = 0.5 * (lo + hi); lo = m - 0.025; hi = m + 0.025; }
    const double pad = 0.1 * (hi - lo);
    y_lo = lo - pad; y_hi = hi + pad;
}

std::string QEtaLabel(const std::pair<float, float>& r) { return Form("%.1f < q#upoint#eta < %.1f", r.first, r.second); }

// Headline + the exact fit form in the spare pads of the last row, the parameters of every panel beside it.
// Returns the area left for the legend (canvas NDC).
struct Area { double x0, y0, x1, y1, scale; };
Area DrawInfo(const Evs& e, const Source& S, int charge, const std::vector<int>& idx, int ncols, int nrows, bool with_table)
{
    const auto& ranges = *e.applied->q_eta_ranges;
    const int n = (int)idx.size();
    const int empty = ncols * nrows - n;
    const double h = 1.0 / nrows, x0 = double(n % ncols) / ncols, pw = 1.0 / ncols;
    int left_pads = (!with_table || empty >= 4) ? std::min(2, empty) : 1;
    const double ts = 0.11 * h;
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(ts * 0.9);
    const double piv = e.fit->tf1_map.begin()->second->GetXmin();
    t.DrawLatex(x0 + 0.01, h * 0.90, (S.label + ", " + S.wp_text + ", " + (charge > 0 ? "#mu^{+}" : "#mu^{-}")).c_str());
    t.SetTextSize(ts * 0.75);
    t.DrawLatex(x0 + 0.01, h * 0.78, "fit:  #varepsilon(p_{T}) = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))]");
    t.DrawLatex(x0 + 0.03, h * 0.68, Form("#times [1 + c ln(1 + (p_{T}-%g)/%g)]", piv, piv));
    t.DrawLatex(x0 + 0.01, h * 0.58, "fit drawn as applied: min(#varepsilon(p_{T}), 1)");
    if (with_table) t.DrawLatex(x0 + 0.03, h * 0.48, "m, s in GeV;  * = at a fit limit");
    if (with_table) {
        const int tpads = empty - left_pads;
        if (tpads < 1) throw std::runtime_error("plot_pp24_mu4_applied_eff: no pad for the parameter table");
        const int rows = (n + tpads - 1) / tpads;
        const double dy = 0.94 * h / (rows + 2.0);
        const double col[6] = {0.0, 0.25, 0.38, 0.50, 0.65, 0.83};
        t.SetTextSize(std::min(0.8 * dy, 0.11 * h * 0.52));
        for (int p = 0; p < tpads; ++p) {
            const double xb = x0 + (left_pads + p) * pw + 0.004, w = pw * 0.96;
            const char* head[6] = {"q#upoint#eta", "P", "m", "s", "c", "#chi^{2}/ndf"};
            for (int k = 0; k < 6; ++k) t.DrawLatex(xb + col[k] * w, h * 0.96 - dy, head[k]);
            for (int i = p * rows; i < std::min(n, (p + 1) * rows); ++i) {
                const TF1* f = e.fit->tf1_map.at(e.fit->Key(charge, pairToSuffix(ranges[idx[i]])));
                const double y = h * 0.96 - (i - p * rows + 2) * dy;
                t.DrawLatex(xb + col[0] * w, y, Form("[%.1f, %.1f]", ranges[idx[i]].first, ranges[idx[i]].second));
                // a parameter on one of its own limits is a constraint, not a measurement
                auto lim = [&](int ip) {
                    double lo = 0., hi = 0.;
                    f->GetParLimits(ip, lo, hi);
                    if (hi <= lo) return "";
                    const double v = f->GetParameter(ip), tol = 1e-4 * (hi - lo);
                    return (std::fabs(v - lo) < tol || std::fabs(v - hi) < tol) ? "*" : "";
                };
                t.DrawLatex(xb + col[1] * w, y, Form("%.3f%s", f->GetParameter(2), lim(2)));
                t.DrawLatex(xb + col[2] * w, y, Form("%.2f%s", f->GetParameter(0), lim(0)));
                t.DrawLatex(xb + col[3] * w, y, Form("%.2f%s", f->GetParameter(1), lim(1)));
                t.DrawLatex(xb + col[4] * w, y, Form("%.3f%s", f->GetParameter(3), lim(3)));
                t.DrawLatex(xb + col[5] * w, y, Form("%.2f", f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0.));
            }
        }
    }
    return Area{x0 + 0.005, 0.01, x0 + left_pads * pw - 0.005, h * 0.44, 1.};
}

// In-panel legend of a split figure (D23), drawn in the CURRENT pad. Font 43 = pixels; pad_px = pad height.
struct LegEntry { TObject* obj; std::string label; const char* opt; };
constexpr double kLegFont = 17., kLegPitch = 1.3 * kLegFont;
double LegBottom(int nrows_leg, double top, double pad_px) { return top - nrows_leg * kLegPitch / pad_px; }
// raise y_hi so that the content of [y_lo, y_hi] stays below the legend; frame = NDC [fb, ft] of the pad
void MakeRoom(double leg_bottom, double fb, double ft, double y_lo, double& y_hi)
{
    const double f = (leg_bottom - 0.02 - fb) / (ft - fb);
    if (f < 0.25) throw std::runtime_error("plot_pp24_mu4_applied_eff: legend too tall for the last panel");
    y_hi = y_lo + (y_hi - y_lo) / f;
}
void DrawPanelLegend(const std::vector<LegEntry>& e, double top, double pad_px, double x0)
{
    auto* leg = new TLegend(x0, LegBottom((int)e.size(), top, pad_px), 0.97, top);
    leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite);
    leg->SetTextFont(43); leg->SetTextSize(kLegFont); leg->SetMargin(0.12);
    for (const auto& le : e) leg->AddEntry(le.obj, le.label.c_str(), le.opt);
    leg->Draw();
}
// the nominal fitted form (the only one SingleMuEffEvaluator applies) and the cap, as legend text rows
std::vector<std::string> FormRows(const Evs& e)
{
    const double piv = e.fit->tf1_map.begin()->second->GetXmin();
    return {"#varepsilon(p_{T}) = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))]",
            Form("    #times [1 + c ln(1 + (p_{T}-%g)/%g)]", piv, piv),
            "efficiency = min(#varepsilon(p_{T}), 1)"};
}

// Canvas for a split figure: kSplitCols panel columns of kSplitPanelW x panel_h px, nothing else.
struct SplitCanvas { std::vector<TPad*> panels; };
SplitCanvas MakeSplitPads(TCanvas& c, int n, int nrows)
{
    const int ncols = Mu4FineQEta::kSplitCols;
    SplitCanvas sc;
    for (int k = 0; k < n; ++k) {
        const int col = k % ncols, row = k / ncols;
        c.cd();
        auto* p = new TPad(Form("pp%d", k), "", (double)col / ncols, 1. - (row + 1.) / nrows,
                           (col + 1.) / ncols, 1. - (double)row / nrows);
        p->Draw();
        sc.panels.push_back(p);
    }
    return sc;
}

void DrawRatioPadContent(const Evs& e, const std::pair<float,float>& range, int charge, double x_hi, double half,
                         const char* ytitle, bool logx, bool with_applied, double text_scale,
                         const std::string& tag, std::vector<TObject*>& keep,
                         TGraphErrors** fit_out, TGraphErrors** app_out, bool zoom_y = false,
                         double leg_bottom = -1., double fb = 0., double ft = 1.)
{
    TGraph* g = PointsOf(e, charge, range);
    TGraph* gx = ExclPts(e, charge, range);   // excluded MC points, nullptr if none
    const double eta = CellEta(range, charge);
    double y_lo = 1. - half, y_hi = 1. + half;
    if (zoom_y) {   // to the drawn points of this panel (1 kept in view for the unity line)
        double lo = 1., hi = 1.;
        for (TGraph* gg : {g, gx}) {
            if (!gg) continue;
            std::unique_ptr<TGraphErrors> f(RatioAtPoints(gg, e.fit, eta, charge, x_hi, kXLo));
            for (int i = 0; i < f->GetN(); ++i) { lo = std::min(lo, f->GetY()[i]); hi = std::max(hi, f->GetY()[i]); }
            if (with_applied) {
                std::unique_ptr<TGraphErrors> a(RatioAtPoints(gg, e.applied, eta, charge, x_hi, kThreshold));
                for (int i = 0; i < a->GetN(); ++i) { lo = std::min(lo, a->GetY()[i]); hi = std::max(hi, a->GetY()[i]); }
            }
        }
        PaddedRange(lo, hi, y_lo, y_hi);
    }
    if (leg_bottom > 0.) MakeRoom(leg_bottom, fb, ft, y_lo, y_hi);   // last split panel: room for the legend
    keep.push_back(Frame("frr_" + tag, x_hi, y_lo, y_hi, ytitle, logx, text_scale, zoom_y ? 1.3 : 1.));
    auto* u = new TLine(kXLo, 1., x_hi, 1.); u->SetLineColor(kGray + 2); u->Draw(); keep.push_back(u);
    auto* t = new TLine(kThreshold, y_lo, kThreshold, y_hi);
    t->SetLineStyle(2); t->SetLineColor(kBlack); t->Draw(); keep.push_back(t);
    if (with_applied) {
        auto* a = RatioAtPoints(g, e.applied, eta, charge, x_hi, kThreshold);
        a->SetMarkerStyle(24); a->SetMarkerSize(0.8); a->SetMarkerColor(kRed + 1); a->SetLineColor(kRed + 1);
        a->Draw("P SAME"); keep.push_back(a);
        if (app_out) *app_out = a;
    }
    auto* f = RatioAtPoints(g, e.fit, eta, charge, x_hi, kXLo);
    f->SetMarkerStyle(20); f->SetMarkerSize(0.7); f->SetMarkerColor(kBlue + 1); f->SetLineColor(kBlue + 1);
    f->Draw("P SAME"); keep.push_back(f);
    if (fit_out) *fit_out = f;
    if (gx) {   // excluded points against the same models: blue open (circle vs fit, square vs applied)
        if (with_applied) {
            auto* xa = RatioAtPoints(gx, e.applied, eta, charge, x_hi, kThreshold);
            StyleExcl(xa, 54, 1.2); xa->Draw("P SAME"); keep.push_back(xa);
        }
        auto* xf = RatioAtPoints(gx, e.fit, eta, charge, x_hi, kXLo);
        StyleExcl(xf, 53, 1.2); xf->Draw("P SAME"); keep.push_back(xf);
    }
}

// idx = the cells drawn (all for the full figure); split = a q*eta group with per-panel zoomed y ranges.
void DrawOverlay(const Evs& e, const Source& S, int charge, bool zoom, const std::string& outpath,
                 const std::vector<int>& idx, bool split)
{
    const auto& ranges = *e.applied->q_eta_ranges;
    const int n = (int)idx.size();
    int ncols, nrows;
    if (split) { ncols = Mu4FineQEta::kSplitCols; nrows = (n + ncols - 1) / ncols; } else Grid(n, ncols, nrows);
    const double x_hi = zoom ? kXHiZoom : kXHiFull;
    const double half = split ? 0. : RatioHalfRange(e, charge, x_hi, true);

    const double H = 470. * nrows;
    TCanvas c("c", "c", (int)((split ? kSplitPanelW : kPanelW) * ncols), (int)H);
    SplitCanvas sp;
    if (split) sp = MakeSplitPads(c, n, nrows); else c.Divide(ncols, nrows, 0.002, 0.002);
    std::vector<TObject*> keep;
    TGraph* key_pts = nullptr; TGraph* key_app = nullptr; TGraph* key_fit = nullptr;
    TGraphErrors* key_rf = nullptr; TGraphErrors* key_ra = nullptr;
    const bool any_ex = AnyExcl(e, charge, idx);   // legend entry only in a figure that shows excluded points
    auto* exclLeg = new TGraph(); StyleExcl(exclLeg, 53, 1.2); keep.push_back(exclLeg);
    for (int k_ = 0; k_ < n; ++k_) {
        const int i = idx[k_];
        if (split) sp.panels[k_]->cd(); else c.cd(k_ + 1);
        const std::string tag = std::to_string(k_);
        auto* top = new TPad(("t" + tag).c_str(), "", 0, 0.36, 1, 1);
        auto* bot = new TPad(("b" + tag).c_str(), "", 0, 0, 1, 0.36);
        top->SetLeftMargin(split ? 0.21 : 0.17); top->SetRightMargin(0.03); top->SetBottomMargin(0.02); top->SetTopMargin(0.12);
        bot->SetLeftMargin(split ? 0.21 : 0.17); bot->SetRightMargin(0.03); bot->SetTopMargin(0.02); bot->SetBottomMargin(0.30);
        top->SetLogx(); bot->SetLogx();
        top->Draw(); bot->Draw();

        top->cd();
        const double eta = CellEta(ranges[i], charge);
        const int np = 600;
        auto* gp = static_cast<TGraph*>(PointsOf(e, charge, ranges[i])->Clone(("gp_" + tag).c_str()));
        gp->GetListOfFunctions()->Clear();   // the stored graph carries its TF1, which "P" would draw
        auto* line = new TGraph(np);
        auto* fit_line = new TGraph(np);
        for (int k = 0; k < np; ++k) {
            const double pt = kThreshold * std::pow(x_hi / kThreshold, double(k) / (np - 1));
            line->SetPoint(k, pt, e.applied->Eval((float)pt, (float)eta, charge));
            fit_line->SetPoint(k, pt, e.fit->Eval((float)pt, (float)eta, charge));
        }
        TGraph* gxo = ExclPts(e, charge, ranges[i]);
        double y_lo = 0.0, y_hi = 1.15;
        if (split) {   // to the drawn points (with errors) and curves
            double lo = 1e9, hi = -1e9;
            if (gxo)
                for (int k = 0; k < gxo->GetN(); ++k) {
                    if (gxo->GetX()[k] < kXLo || gxo->GetX()[k] > x_hi) continue;
                    lo = std::min(lo, gxo->GetY()[k]); hi = std::max(hi, gxo->GetY()[k]);
                }
            for (int k = 0; k < gp->GetN(); ++k) {
                const double x = gp->GetX()[k], y = gp->GetY()[k];
                if (x < kXLo || x > x_hi) continue;
                lo = std::min(lo, y - gp->GetErrorYlow(k)); hi = std::max(hi, y + gp->GetErrorYhigh(k));
            }
            for (TGraph* l : {line, fit_line})
                for (int k = 0; k < np; ++k) { lo = std::min(lo, l->GetY()[k]); hi = std::max(hi, l->GetY()[k]); }
            PaddedRange(lo, hi, y_lo, y_hi);
        }
        // last split panel: minimal legend (points, the two curves, fitted form, cap), D23
        std::vector<LegEntry> le;
        const bool leg_here = split && k_ == n - 1;
        const double top_px = 470. * 0.64, leg_top = 0.86;
        if (leg_here) {
            const auto fr_rows = FormRows(e);
            le = {{gp, S.label, "pe"},
                  {line, Form("applied: interpolation < %g GeV, fit > %g GeV", Mu4Stitch::kInterpMaxPt, Mu4Stitch::kFitMinPt), "l"},
                  {fit_line, "fit:  " + fr_rows[0], "l"},
                  {nullptr, fr_rows[1], ""},
                  {nullptr, fr_rows[2], ""}};
            if (any_ex) le.insert(le.begin() + 1, {exclLeg, kLegExcl, "p"});
            MakeRoom(LegBottom((int)le.size(), leg_top, top_px), 0.02, 0.88, y_lo, y_hi);
        }
        auto* fr = Frame("fr_" + tag, x_hi, y_lo, y_hi, "#varepsilon_{mu4}", true, 1.0, split ? 1.3 : 1.);
        fr->GetXaxis()->SetLabelSize(0); fr->GetXaxis()->SetTitleSize(0);
        keep.push_back(fr);
        // stitch markers only where the stitch applies (an interpolate-at-all-pT bin has none)
        if (!Mu4FineQEta::IsInterpAllPt(pairToSuffix(ranges[i]), S.src == SingleMuEffEvaluator::Src::kDataTagAndProbe ? Mu4FineQEta::Sample::kData : Mu4FineQEta::Sample::kMC)) {
            for (double xs : {Mu4Stitch::kInterpMaxPt, Mu4Stitch::kFitMinPt}) {
                auto* l = new TLine(xs, y_lo, xs, y_hi);
                l->SetLineStyle(3); l->SetLineColor(kGray + 1); l->Draw(); keep.push_back(l);
            }
        }
        auto* th = new TLine(kThreshold, y_lo, kThreshold, y_hi);
        th->SetLineStyle(2); th->SetLineColor(kBlack); th->Draw(); keep.push_back(th);

        gp->SetMarkerStyle(20); gp->SetMarkerSize(0.7); gp->SetMarkerColor(kBlack); gp->SetLineColor(kBlack);
        gp->Draw("P SAME"); keep.push_back(gp);
        if (gxo) { StyleExcl(gxo, 53, 1.2); gxo->Draw("P SAME"); }

        line->SetLineColor(kRed + 1); line->SetLineWidth(3); line->Draw("L SAME"); keep.push_back(line);
        fit_line->SetLineColor(kBlue + 1); fit_line->SetLineWidth(2); fit_line->Draw("L SAME"); keep.push_back(fit_line);

        TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.062);
        tx.DrawLatex(0.17, 0.90, (std::string(charge > 0 ? "#mu^{+}" : "#mu^{-}") + ",  "
                                  + QEtaLabel(ranges[i])
                                  + (Mu4FineQEta::IsInterpAllPt(pairToSuffix(ranges[i]), S.src == SingleMuEffEvaluator::Src::kDataTagAndProbe ? Mu4FineQEta::Sample::kData : Mu4FineQEta::Sample::kMC) ? ", interp. all p_{T}" : "")).c_str());
        key_pts = gp; key_app = line; key_fit = fit_line;
        if (leg_here) DrawPanelLegend(le, leg_top, top_px, 0.23);

        bot->cd();
        DrawRatioPadContent(e, ranges[i], charge, x_hi, half, "model / points", true, true, 1.75, tag, keep,
                            &key_rf, &key_ra, split);
    }
    if (split) {
        c.SaveAs(outpath.c_str());
        for (auto* o : keep) delete o;
        return;
    }
    c.cd(0);
    const Area ar = DrawInfo(e, S, charge, idx, ncols, nrows, true);
    auto* leg = new TLegend(ar.x0, ar.y0, ar.x1, ar.y1);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.06 / nrows * ar.scale);
    leg->AddEntry(key_pts, S.label.c_str(), "pe");
    if (any_ex) leg->AddEntry(exclLeg, kLegExcl, "p");
    // two rows everywhere: one line runs into the parameter table (plot review 2026-11-08)
    leg->AddEntry(key_app, Form("interpolated #varepsilon_{mu4} (< %g GeV; fit > %g GeV,", Mu4Stitch::kInterpMaxPt, Mu4Stitch::kFitMinPt), "l");
    leg->AddEntry((TObject*)nullptr, "or interpolated at all p_{T} where marked)", "");   // its own row
    leg->AddEntry(key_fit, "fit", "l");
    leg->AddEntry(key_ra, "interpolated #varepsilon_{mu4} / points", "pe");
    leg->AddEntry(key_rf, "fit / points", "pe");
    leg->Draw(); keep.push_back(leg);
    c.SaveAs(outpath.c_str());
    for (auto* o : keep) delete o;
}

void DrawFitOverData(const Evs& e, const Source& S, int charge, bool zoom, const std::string& outpath,
                     const std::vector<int>& idx, bool split)
{
    const auto& ranges = *e.applied->q_eta_ranges;
    const int n = (int)idx.size();
    int ncols, nrows;
    if (split) { ncols = Mu4FineQEta::kSplitCols; nrows = (n + ncols - 1) / ncols; } else Grid(n, ncols, nrows);
    const double x_hi = zoom ? kXHiZoom : kXHiFull;
    const double half = split ? 0. : RatioHalfRange(e, charge, x_hi, false);

    const double H = 300. * nrows;
    TCanvas c("c", "c", (int)((split ? kSplitPanelW : kPanelW) * ncols), (int)H);
    SplitCanvas sp;
    if (split) sp = MakeSplitPads(c, n, nrows); else c.Divide(ncols, nrows, 0.002, 0.002);
    std::vector<TObject*> keep;
    for (int k_ = 0; k_ < n; ++k_) {
        const int i = idx[k_];
        if (split) sp.panels[k_]->cd(); else c.cd(k_ + 1);
        gPad->SetLeftMargin(split ? 0.21 : 0.17); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.20); gPad->SetTopMargin(0.14);
        gPad->SetLogx();
        // last split panel: minimal legend (marker, fitted form, cap), D23
        const bool leg_here = split && k_ == n - 1;
        const auto fr_rows = FormRows(e);
        const double leg_top = 0.84;
        const bool any_ex = leg_here && AnyExcl(e, charge, idx);
        TGraphErrors* rf = nullptr;
        DrawRatioPadContent(e, ranges[i], charge, x_hi, half, S.ratio_title.c_str(), true, false, 1.15,
                            "r" + std::to_string(k_), keep, &rf, nullptr, split,
                            leg_here ? LegBottom(any_ex ? 5 : 4, leg_top, 300.) : -1., 0.20, 0.86);
        if (leg_here) {
            std::vector<LegEntry> le = {{rf, S.ratio_title + ",  fit:", "pe"}, {nullptr, fr_rows[0], ""}, {nullptr, fr_rows[1], ""}, {nullptr, fr_rows[2], ""}};
            if (any_ex) { auto* xl = new TGraph(); StyleExcl(xl, 53, 1.2); keep.push_back(xl); le.insert(le.begin() + 1, {xl, kLegExcl, "p"}); }
            DrawPanelLegend(le, leg_top, 300., 0.23);
        }
        TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.075);
        tx.DrawLatex(0.17, 0.89, (std::string(charge > 0 ? "#mu^{+}" : "#mu^{-}") + ",  "
                                  + QEtaLabel(ranges[i])).c_str());
    }
    if (!split) { c.cd(0); DrawInfo(e, S, charge, idx, ncols, nrows, false); }
    c.SaveAs(outpath.c_str());
    for (auto* o : keep) delete o;
}

}  // namespace

void plot_pp24_mu4_applied_eff(bool use_tight_wp = true, std::string data_fit = "", std::string mc_fit = "",
                               std::string plot_dir = "")
{
    const std::string wp = use_tight_wp ? "" : "_medium_wp";   // registry: docs/muon_wp_registry.md
    const std::string wp_text = use_tight_wp ? "Tight muons" : "Medium muons";
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    if (data_fit.empty())
        data_fit = kDataArea + "pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit" + wp + ".root";
    if (mc_fit.empty())
        mc_fit = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/singles_fits/"
                 "single_mu_effcy_pT_fit_mc_pp24_full" + wp + ".root";
    if (plot_dir.empty()) plot_dir = kDataArea + "plots/pp_trigger_efficiency/mu4/";
    if (plot_dir.rfind(kDataArea + "plots/", 0) != 0)
        throw std::runtime_error("plot_pp24_mu4_applied_eff: output outside the data area");
    const std::vector<Source> sources = {
        {"data_pp24", "pp 2024 data (tag-and-probe)", "fit / data", SingleMuEffEvaluator::Src::kDataTagAndProbe, data_fit, wp_text},
        {"mc_pp24_full", "Pythia 8 full simulation", "fit / MC", SingleMuEffEvaluator::Src::kMCDirect, mc_fit, wp_text},
    };
    for (const auto& S : sources) {
        SingleMuEffEvaluator ev, ev_fit;
        ev.Load(S.src, S.fit_file, true);
        ev_fit.Load(S.src, S.fit_file, false);
        if (!ev.low_pt_interp)
            throw std::runtime_error("plot_pp24_mu4_applied_eff: the stitch is off (MCTRIGEFF_MU4_FIT_ONLY set?)");
        TFile* fmc = S.src == SingleMuEffEvaluator::Src::kMCDirect ? TFile::Open(S.fit_file.c_str(), "READ") : nullptr;
        const Evs e{&ev, &ev_fit, fmc};
        const std::string leaf = S.key + "/" + (use_tight_wp ? "" : "medium/");
        const std::string d1 = plot_dir + "applied_eff_low_pt_interp/" + leaf, d2 = plot_dir + "fit_over_data/" + leaf;
        gSystem->mkdir(d1.c_str(), kTRUE);
        gSystem->mkdir(d2.c_str(), kTRUE);
        const int nb = (int)ev.q_eta_ranges->size();
        const auto groups = Mu4FineQEta::SplitGroups(*ev.q_eta_ranges);
        gSystem->mkdir((d1 + "split/").c_str(), kTRUE);
        gSystem->mkdir((d2 + "split/").c_str(), kTRUE);
        for (int q : {+1, -1}) {
            const std::string chg = q > 0 ? "muplus" : "muminus";
            for (bool zoom : {false, true}) {
                const std::string z = zoom ? "_zoom" : "";
                const std::string s1 = "eff_pt_in_q_eta_bins_" + chg + z, s2 = "fit_over_data_" + chg + z;
                DrawOverlay(e, S, q, zoom, d1 + s1 + ".png", AllBins(nb), false);
                DrawFitOverData(e, S, q, zoom, d2 + s2 + ".png", AllBins(nb), false);
                for (const auto& g : groups) {
                    const auto& idx = g.idx;
                    DrawOverlay(e, S, q, zoom, d1 + "split/" + s1 + "_q_eta_" + g.tag + ".png", idx, true);
                    DrawFitOverData(e, S, q, zoom, d2 + "split/" + s2 + "_q_eta_" + g.tag + ".png", idx, true);
                }
            }
        }
    }
}
