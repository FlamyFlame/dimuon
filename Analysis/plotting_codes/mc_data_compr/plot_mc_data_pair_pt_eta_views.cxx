// =================================================================================================
// plot_mc_data_pair_pt_eta_views.cxx  --  SIGNAL family (docs/tracking/pp_crossx_propagation_202611.md §3c)
//
//  (1) signal/pair_eta_in_pair_pt_subplots_mc_data_compr.png
//      dsigma/d eta^pair in the coarse pair-pT bins: pp24 data (unsuffixed crossx file), Pythia, POWHEG + MC/data.
//  (2) signal/reco_eff_versions/{pair_pt_in_eta_subplots,pair_eta_in_pair_pt_subplots,pair_pt,pair_eta}_reco_eff_versions.png
//      the pp24 data corrected with the pair reco efficiency in four versions -- no reweighting (reference), truth eta^pair
//      reweighting "piecewise smooth" (rw_smooth) / "interpolation" (rw_interp) / "P-spline" (rw_pspline, 2026-12-10,
//      pp_reco_eff_pair_eta_reweighting.md R10) -- vs Pythia: spectra, Pythia/data per version, and version / no reweighting.
//      The data series are the same pairs: the version / no-reweighting pad carries no error bars (fully correlated).
//
// Inputs, normalizations, MC partner (`_nogap`) and the fiducial check: as plot_mc_data_pair_pt_in_eta.cxx (its header states
// the standing caveats: data not background-subtracted / unfolded, POWHEG fullsim = pp17 conditions).
// Binnings: all views project the SAME 2D histogram (pT_bins_150 x pair_eta_crossx). eta^pair: only the coarse crossx cells
// CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap (eps^{reco} is valid per coarse cell only); pair-pT panels:
// ParamsSet::pair_pt_coarse_bins (2 fine bins each, alignment checked).
//
// Usage:  root -l -b -q 'plot_mc_data_pair_pt_eta_views.cxx+()'           (Tight, nominal)
//         root -l -b -q 'plot_mc_data_pair_pt_eta_views.cxx+("medium")'   (Medium WP systematic: needs the Medium crossx files)
// =================================================================================================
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
#include <TStyle.h>
#include <TSystem.h>

#include "McDataComprColors.h"
#include "McDataComprConfig.h"
#include "McDataComprRatio.h"
#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../Utilities/PairEtaPanelBins.h"

namespace mcdpv {

const char* kDataHist = "h2d_crossx_pair_pt_pair_eta_binned_w_signal_cuts";
const char* kMcHist   = "h_truth_pair_eta_crossx_vs_truth_pair_pt_log_150_single_b_pass_signal_truth_nogap";
const double kNbToPb  = 1.0e3;   // Pythia AMI cross-section in nb; POWHEG weight already pb
const std::string kOutDir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/mc_data_compr/signal/";

struct Series {
    std::string legend, legend2;   // legend2: optional second line
    Color_t color = kBlack;
    Style_t marker = 20;
    double marker_size = 0.9;
    bool is_data = false;
    std::unique_ptr<TH2D> h;   // pb per cell, all samples
};

std::unique_ptr<TH2D> Fetch(const std::string& file, const char* hist, double scale, const std::string& want_version = "")
{
    McDataComprConfig::AssertInputExists(file, hist);
    std::unique_ptr<TFile> f(TFile::Open(file.c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + file);
    if (!want_version.empty()) {
        auto* t = dynamic_cast<TNamed*>(f->Get("pair_reco_eff_version"));
        if (!t || want_version != t->GetTitle())
            throw std::runtime_error(file + " is not the '" + want_version + "' reco-efficiency version -- refill it "
                                     "(run_crossx_hist_filling_pp24.sh)");
        // every data version must carry the SAME trigger eps_dR fit set (2026-12-10: a version filled on newer fits than the
        // others mixed a trigger change into the version comparison)
        // (directory AND content fingerprint: a directory refitted in place keeps its path)
        auto* dr = dynamic_cast<TNamed*>(f->Get("pp_dr_fit_dir"));
        auto* fp = dynamic_cast<TNamed*>(f->Get("pp_dr_fit_fingerprint"));
        if (!dr || !fp)
            throw std::runtime_error(file + " carries no pp_dr_fit_dir / pp_dr_fit_fingerprint stamp -- refill it (run_crossx_hist_filling_pp24.sh)");
        const std::string stamp = std::string(dr->GetTitle()) + " | " + fp->GetTitle();
        static std::string dr_first;
        if (dr_first.empty()) dr_first = stamp;
        else if (dr_first != stamp)
            throw std::runtime_error(file + " was filled on eps_dR fits '" + stamp + "', another data version on '" + dr_first
                                     + "' -- refill all versions together");
        std::cout << "[input] " << want_version << ": eps_dR fits " << stamp << "\n";
    }
    auto* h = dynamic_cast<TH2D*>(f->Get(hist));
    if (!h) throw std::runtime_error(std::string("no ") + hist + " in " + file);
    static int n = 0;
    std::unique_ptr<TH2D> c(static_cast<TH2D*>(h->Clone(Form("h2_in_%d", n++))));
    c->SetDirectory(nullptr);
    c->Scale(scale);
    // every input must already carry |eta^pair| < 2.2 (panels tile only that region)
    static const CommonEffcyConfig cfg{};
    const auto& ep = cfg.pair_eta_proj_ranges_coarse_incl_gap;
    const int lo = PairEtaPanels::Bins(c->GetYaxis(), ep.front(), file).first, hi = PairEtaPanels::Bins(c->GetYaxis(), ep.back(), file).second;
    const double all = c->Integral(), in = c->Integral(1, c->GetNbinsX(), lo, hi);
    if (std::fabs(all - in) > 1e-6 * std::fabs(all)) throw std::runtime_error(file + ": yield outside the pair-level fiducial range");
    return c;
}

void AssertSameAxes(const TH2D* a, const TH2D* b)
{
    for (int k = 0; k < 2; ++k) {
        const TAxis *x = k ? a->GetYaxis() : a->GetXaxis(), *y = k ? b->GetYaxis() : b->GetXaxis();
        if (x->GetNbins() != y->GetNbins()) throw std::runtime_error("axis bin count differs");
        for (int i = 1; i <= x->GetNbins() + 1; ++i)
            if (std::fabs(x->GetBinLowEdge(i) - y->GetBinLowEdge(i)) > 1e-9 * std::max(1.0, std::fabs(x->GetBinLowEdge(i))))
                throw std::runtime_error("axis edge differs");
    }
}

// A pair-pT panel / a coarse eta^pair cell as a fine bin range.
std::pair<int, int> PtBins(const TAxis* ax, double lo, double hi)
{
    const int b1 = ax->FindFixBin(lo * (1 + 1e-6)), b2 = ax->FindFixBin(hi * (1 - 1e-6));
    if (std::fabs(ax->GetBinLowEdge(b1) - lo) > 1e-4 * lo || std::fabs(ax->GetBinUpEdge(b2) - hi) > 1e-4 * hi)
        throw std::runtime_error("pair-pT panel edges are not bin edges of the crossx axis");
    return {b1, b2};
}

// One panel: vs_eta -> dsigma/deta^pair on the coarse cells in a pT range; else dsigma/dpT in an eta^pair range.
TH1D* Project(const Series& s, bool vs_eta, int b1, int b2, const std::string& name)
{
    TH1D* p = nullptr;
    if (vs_eta) {
        static const CommonEffcyConfig cfg{};
        const auto& ep = cfg.pair_eta_proj_ranges_coarse_incl_gap;
        std::vector<double> e{ep.front().first};
        for (const auto& r : ep) e.push_back(r.second);
        p = new TH1D(name.c_str(), "", (int)e.size() - 1, e.data());
        for (size_t k = 0; k < ep.size(); ++k) {
            const auto yb = PairEtaPanels::Bins(s.h->GetYaxis(), ep[k], "plot_mc_data_pair_pt_eta_views");
            double err = 0;
            p->SetBinContent(k + 1, s.h->IntegralAndError(b1, b2, yb.first, yb.second, err));
            p->SetBinError(k + 1, err);
        }
        p->GetXaxis()->SetTitle("#eta^{pair}");
        p->GetYaxis()->SetTitle("d#sigma/d#eta^{pair} [pb]");
    } else {
        p = s.h->ProjectionX(name.c_str(), b1, b2, "e");
        p->GetXaxis()->SetTitle("p_{T}^{pair} [GeV]");
        p->GetYaxis()->SetTitle("d#sigma/dp_{T}^{pair} [pb GeV^{-1}]");
    }
    p->SetDirectory(nullptr);
    p->SetTitle("");
    p->Scale(1.0, "width");
    p->SetLineWidth(2);
    p->SetLineColor(s.color); p->SetMarkerColor(s.color);
    p->SetMarkerStyle(s.marker); p->SetMarkerSize(s.marker_size);
    p->SetStats(0);
    return p;
}

void FontStyle(TH1* h, double ytitle_off)
{
    for (TAxis* a : {h->GetXaxis(), h->GetYaxis()}) {
        a->SetLabelFont(43); a->SetTitleFont(43);
        a->SetLabelSize(17); a->SetTitleSize(19);
    }
    h->GetYaxis()->SetTitleOffset(ytitle_off);
    h->GetXaxis()->SetTitleOffset(1.1);
    h->GetYaxis()->CenterTitle(false);
}

// The series shifted by `frac` of a bin width in x (no x error bars): the same-pair versions would otherwise hide each other.
void DrawShifted(const TH1D* h, double frac, bool logx, bool errors = true)
{
    auto* g = new TGraphErrors;
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
        if (h->GetBinContent(b) == 0 && (h->GetBinError(b) == 0 || !errors)) continue;
        const double lo = h->GetXaxis()->GetBinLowEdge(b), hi = h->GetXaxis()->GetBinUpEdge(b), t = 0.5 + frac;
        const int n = g->GetN();
        g->SetPoint(n, logx ? lo * std::pow(hi / lo, t) : lo + t * (hi - lo), h->GetBinContent(b));
        g->SetPointError(n, 0., errors ? h->GetBinError(b) : 0.);
    }
    g->SetMarkerColor(h->GetMarkerColor()); g->SetLineColor(h->GetLineColor()); g->SetLineWidth(2);
    g->SetMarkerStyle(h->GetMarkerStyle()); g->SetMarkerSize(h->GetMarkerSize());
    g->Draw("PZ SAME");
}
const int kNDataVersions = 4;   // norw, rw_smooth, rw_interp, rw_pspline
double VersionShift(size_t k) { return 0.2 * ((double)k - 0.5 * (kNDataVersions - 1)); }   // data versions k = 0 .. 3: -0.3 .. +0.3

// compare_versions: ratio pad = Pythia / each data version, second ratio pad = data version / first data series.
// otherwise       : ratio pad = each MC / data.
void Draw(const std::vector<Series>& S, bool vs_eta, bool integrated, bool compare_versions, const std::string& out)
{
    static const ParamsSet pms{};
    static const CommonEffcyConfig cfg{};
    const auto& ep = cfg.pair_eta_proj_ranges_coarse_incl_gap;
    const auto& pt = pms.pair_pt_coarse_bins;
    struct Panel { int b1, b2; std::string label; };
    std::vector<Panel> panels;
    const TAxis *ax = S[0].h->GetXaxis(), *ay = S[0].h->GetYaxis();
    if (vs_eta) {
        if (integrated) panels.push_back({1, ax->GetNbins(), Form("%g < p_{T}^{pair} < %g GeV", ax->GetXmin(), ax->GetXmax())});
        else for (size_t i = 0; i + 1 < pt.size(); ++i) {
            const auto b = PtBins(ax, pt[i], pt[i + 1]);
            panels.push_back({b.first, b.second, Form("%.4g < p_{T}^{pair} < %.4g GeV", pt[i], pt[i + 1])});
        }
    } else {
        if (integrated) panels.push_back({1, ay->GetNbins(), Form("|#eta^{pair}| < %.1f", ParamsSet::pair_eta_fiducial_max)});
        else for (const auto& r : ep) {
            const auto b = PairEtaPanels::Bins(ay, r, "plot_mc_data_pair_pt_eta_views");
            panels.push_back({b.first, b.second, Form("#eta^{pair} #in [%.1f, %.1f]", r.first, r.second)});
        }
    }
    const int np = panels.size();
    // grid for np panels + 1 legend cell (a full square grid would push the legend into a data panel)
    const int ncol = np == 1 ? 1 : (int)std::ceil(std::sqrt((double)(np + 1)));
    const int nrow = np == 1 ? 1 : (np + 1 + ncol - 1) / ncol;
    const bool legend_pad = np < ncol * nrow;   // an empty cell carries the legend
    int i_data = -1, i_mc = -1;
    for (size_t k = 0; k < S.size(); ++k) { if (S[k].is_data && i_data < 0) i_data = k; if (!S[k].is_data && i_mc < 0) i_mc = k; }

    // projections and ratios of every panel first (common ranges)
    std::vector<std::vector<TH1D*>> H(np), R(np), V(np);   // spectra, MC/data, version/first
    std::vector<TH1*> allR;
    double gmax = 0; std::vector<double> pos;
    static int uid = 0; ++uid;
    for (int i = 0; i < np; ++i) {
        for (size_t k = 0; k < S.size(); ++k) {
            H[i].push_back(Project(S[k], vs_eta, panels[i].b1, panels[i].b2, Form("hp%d_%d_%zu", uid, i, k)));
            for (int b = 1; b <= H[i][k]->GetNbinsX(); ++b) { const double v = H[i][k]->GetBinContent(b); if (v > 0) { pos.push_back(v); gmax = std::max(gmax, v); } }
        }
        for (size_t k = 0; k < S.size(); ++k) {
            if (compare_versions ? !S[k].is_data : S[k].is_data) continue;
            TH1D* r = compare_versions ? McDataComprRatio::MakeRatio(H[i][i_mc], H[i][k], Form("rp%d_%d_%zu", uid, i, k))
                                       : McDataComprRatio::MakeRatio(H[i][k], H[i][i_data], Form("rp%d_%d_%zu", uid, i, k));
            r->SetLineColor(S[k].color); r->SetMarkerColor(S[k].color); r->SetMarkerStyle(S[k].marker); r->SetMarkerSize(S[k].marker_size);
            R[i].push_back(r); allR.push_back(r);
            if (compare_versions && (int)k != i_data) {
                TH1D* v = static_cast<TH1D*>(H[i][k]->Clone(Form("vp%d_%d_%zu", uid, i, k)));
                v->SetDirectory(nullptr);
                v->Divide(H[i][i_data]);
                for (int b = 1; b <= v->GetNbinsX(); ++b) v->SetBinError(b, 0.);   // same pairs: fully correlated
                V[i].push_back(v);
            }
        }
    }
    double rlo = 0, rhi = 2; bool rlog = false;
    McDataComprRatio::AutoRatioRange(allR, rlo, rhi, rlog);
    // per-panel ratio ranges: compare_versions needs the precise points (relative error < 15 %); a panel with no such point
    // (statistics-limited high pT) falls back to ALL its points, so no panel is left with edge triangles only.
    std::vector<double> plo(np, rlo), phi(np, rhi);
    if (compare_versions) {
        rlog = false;
        for (int ip = 0; ip < np; ++ip) {
            for (double cut : {0.15, 1e9}) {
                double a = 1, b = 1; bool any = false;   // 1 always inside; off-scale points keep their edge triangles
                for (const TH1* h : R[ip]) for (int i = 1; i <= h->GetNbinsX(); ++i) {
                    const double v = h->GetBinContent(i);
                    if (v > 0 && h->GetBinError(i) < cut * v) { a = std::min(a, v); b = std::max(b, v); any = true; }
                }
                if (!any) continue;
                plo[ip] = a - 0.12 * (b - a); phi[ip] = b + 0.12 * (b - a);
                break;
            }
        }
        rlo = *std::min_element(plo.begin(), plo.end()); rhi = *std::max_element(phi.begin(), phi.end());   // envelope, for the [range] printout only
    }
    double vdev = 0.02;
    for (auto& vv : V) for (TH1D* v : vv) for (int b = 1; b <= v->GetNbinsX(); ++b)
        if (v->GetBinContent(b) > 0) vdev = std::max(vdev, std::fabs(v->GetBinContent(b) - 1));
    const double vdev_max = vdev;
    for (double c : {0.029, 0.055, 0.11, 0.13, 0.21, 0.32}) { vdev = c; if (c >= 1.2 * vdev_max) break; }   // 20 % margin: markers off the frame   // half-ranges with round ticks (503 div.)
    std::sort(pos.begin(), pos.end());
    const double log_lo = pos[(size_t)(0.03 * (pos.size() - 1))] * 0.4, log_hi = gmax * 25;
    std::cout << "[range] " << out << ": ratio " << rlo << " .. " << rhi << (rlog ? " (log)" : "")
              << (compare_versions ? Form(", version/norw max dev %.3f", vdev_max) : "") << "\n";

    const double f2 = compare_versions ? 0.28 : 0.0;   // bottom pad (version / norw)
    const double f1 = compare_versions ? 0.20 : 0.30;  // MC / data pad
    const int cw = np == 1 ? 700 : 480, ch = np == 1 ? (compare_versions ? 850 : 750) : (compare_versions ? 560 : 480);
    TCanvas c(Form("c%d", uid), "", cw * ncol, ch * nrow);
    if (np > 1) c.Divide(ncol, nrow, 0.001, 0.001);
    auto make_legend = [&](double x1, double y1, double x2, double y2, int px) {
        TLegend* l = new TLegend(x1, y1, x2, y2);
        l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(43); l->SetTextSize(px);
        for (int d = 1; d >= 0; --d)
            for (size_t k = 0; k < S.size(); ++k) if ((int)S[k].is_data == d) {
                l->AddEntry(H[0][k], S[k].legend.c_str(), "lp");
                if (!S[k].legend2.empty()) l->AddEntry((TObject*)nullptr, S[k].legend2.c_str(), "");
            }
        return l;
    };
    for (int i = 0; i < np; ++i) {
        TVirtualPad* cell = np == 1 ? (TVirtualPad*)&c : c.cd(i + 1);
        cell->cd();
        TPad* pm = new TPad(Form("pm%d_%d", uid, i), "", 0, f1 + f2, 1, 1);
        TPad* pr = new TPad(Form("pr%d_%d", uid, i), "", 0, f2, 1, f1 + f2);
        TPad* pv = compare_versions ? new TPad(Form("pv%d_%d", uid, i), "", 0, 0, 1, f2) : nullptr;
        for (TPad* p : {pm, pr, pv}) if (p) { p->SetLeftMargin(0.17); p->SetRightMargin(0.04); p->SetTopMargin(0.02); p->SetBottomMargin(0.02); p->SetLogx(!vs_eta); }
        pm->SetTopMargin(0.06);
        (pv ? pv : pr)->SetBottomMargin(pv ? 0.36 : 0.34);
        for (TPad* p : {pm, pr, pv}) if (p) p->Draw();

        // ---- spectra
        pm->cd();
        TH1D* fr = H[i][i_data];
        double pmax = 0;
        for (TH1D* h : H[i]) for (int b = 1; b <= h->GetNbinsX(); ++b) pmax = std::max(pmax, h->GetBinContent(b) + h->GetBinError(b));
        FontStyle(fr, np == 1 ? 1.9 : 2.2 + 0.0);
        if (vs_eta) fr->GetYaxis()->SetRangeUser(0, pmax * (np == 1 ? 1.75 : 1.35));
        else { pm->SetLogy(); fr->GetYaxis()->SetRangeUser(log_lo, log_hi); }
        // ratios were built above, so hiding the x axis here cannot leak into them
        fr->GetXaxis()->SetLabelSize(0); fr->GetXaxis()->SetTitleSize(0);
        fr->Draw("AXIS");
        for (int d = 0; d <= 1; ++d)   // MC first, data on top (filled no-reweighting marker below the open ones)
            for (size_t k = 0; k < S.size(); ++k) if ((int)S[k].is_data == d) {
                if (compare_versions && d) DrawShifted(H[i][k], VersionShift(k), !vs_eta); else H[i][k]->Draw("E1 SAME"); }
        TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(np == 1 ? 22 : 19);
        t.DrawLatex(0.21, 0.86, panels[i].label.c_str());
        if (np == 1) make_legend(vs_eta ? 0.36 : 0.20, vs_eta ? 0.60 : 0.06, vs_eta ? 0.94 : 0.66, vs_eta ? 0.83 : 0.31, 17)->Draw();
        else if (!legend_pad && i == 0) make_legend(0.38, 0.60, 0.95, 0.84, 14)->Draw();

        // ---- MC / data
        pr->cd(); pr->SetLogy(rlog);
        for (size_t k = 0; k < R[i].size(); ++k) {
            TH1D* r = R[i][k];
            if (k == 0) {
                FontStyle(r, np == 1 ? 1.9 : 2.2);
                r->GetYaxis()->SetTitle(compare_versions ? "Pythia / data" : "MC / data");
                r->GetYaxis()->SetRangeUser(plo[i], phi[i]); r->GetYaxis()->SetNdivisions(504);
                r->GetYaxis()->SetTitleSize(16);
                r->GetXaxis()->SetTitle(vs_eta ? "#eta^{pair}" : "p_{T}^{pair} [GeV]");
                if (pv) { r->GetXaxis()->SetLabelSize(0); r->GetXaxis()->SetTitleSize(0); }
                r->Draw("AXIS");
                McDataComprRatio::DrawUnityLine(r);
            }
            if (compare_versions) DrawShifted(r, VersionShift(k), !vs_eta); else r->Draw("E1 SAME");
            if (compare_versions) McDataComprRatio::DrawOutOfRangeMarkers(r, plo[i], phi[i], VersionShift(k), !vs_eta);   // at the point's shifted x
            else McDataComprRatio::DrawOutOfRangeMarkers(r, plo[i], phi[i]);
        }
        // ---- version / no reweighting
        if (pv) {
            pv->cd();
            for (size_t k = 0; k < V[i].size(); ++k) {
                TH1D* v = V[i][k];
                if (k == 0) {
                    FontStyle(v, np == 1 ? 1.9 : 2.2);
                    v->GetYaxis()->SetTitle("rew. / no rew.");
                    v->GetYaxis()->SetTitleSize(16);
                    v->GetYaxis()->SetRangeUser(1 - vdev, 1 + vdev); v->GetYaxis()->SetNdivisions(503);
                    v->GetXaxis()->SetTitle(vs_eta ? "#eta^{pair}" : "p_{T}^{pair} [GeV]");
                    v->GetXaxis()->SetTitleSize(19); v->GetXaxis()->SetLabelSize(17);
                    v->Draw("AXIS");
                    McDataComprRatio::DrawUnityLine(v);
                }
                DrawShifted(v, VersionShift(k + 1), !vs_eta, false);
            }
        }
    }
    if (legend_pad) {
        c.cd(np + 1);
        make_legend(0.02, 0.40, 0.99, 0.88, 17)->Draw();   // 4 data versions: the long labels need the full pad width
    }
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    c.SaveAs(out.c_str());
}

}  // namespace mcdpv

void plot_mc_data_pair_pt_eta_views(const char* wp = "tight")
{
    using namespace mcdpv;
    gStyle->SetOptStat(0);
    const auto muon_wp = McDataComprConfig::ParseWP(wp);
    const std::string wpd = muon_wp == McDataComprConfig::MuonWP::Tight ? "" : "medium/";
    namespace C = McDataComprColors;

    auto add = [](std::vector<Series>& v, const std::string& leg, Color_t col, Style_t m, double ms, bool data, std::unique_ptr<TH2D> h) {
        Series s; s.legend = leg; s.color = col; s.marker = m; s.marker_size = ms; s.is_data = data; s.h = std::move(h);
        if (!v.empty()) AssertSameAxes(v[0].h.get(), s.h.get());
        v.push_back(std::move(s));
    };
    const std::string pythia = McDataComprConfig::PythiaFile(false);
    {
        std::vector<Series> S;
        add(S, "pp data 2024 (5.36 TeV)", C::kSignalData, 20, 0.9, true, Fetch(McDataComprConfig::DataFile(muon_wp), kDataHist, 1.0, "norw"));
        add(S, "Pythia, single-b (pp24 cond.)", C::kSignalMc, 21, 0.9, false, Fetch(pythia, kMcHist, kNbToPb));
        add(S, "POWHEG, single-b", C::kSignalPowheg, 22, 0.9, false,
            Fetch(McDataComprConfig::PowhegFullsimFile(), kMcHist, 1.0));
        S.back().legend2 = "(pp17 cond., 5.02 TeV)";
        Draw(S, true, false, false, kOutDir + wpd + "pair_eta_in_pair_pt_subplots_mc_data_compr.png");
    }
    {
        std::vector<Series> S;
        add(S, "pp data 2024, no reweighting", kRed, 20, 1.2, true, Fetch(McDataComprConfig::DataFileVersion(muon_wp, "norw"), kDataHist, 1.0, "norw"));
        add(S, "pp data 2024, #eta^{pair} rew. (piecewise smooth)", kBlue + 1, 24, 1.2, true, Fetch(McDataComprConfig::DataFileVersion(muon_wp, "rw_smooth"), kDataHist, 1.0, "rw_smooth"));
        add(S, "pp data 2024, #eta^{pair} rew. (interpolation)", kMagenta + 1, 27, 1.6, true, Fetch(McDataComprConfig::DataFileVersion(muon_wp, "rw_interp"), kDataHist, 1.0, "rw_interp"));
        add(S, "pp data 2024, #eta^{pair} rew. (P-spline)", kGreen + 3, 26, 1.3, true, Fetch(McDataComprConfig::DataFileVersion(muon_wp, "rw_pspline"), kDataHist, 1.0, "rw_pspline"));
        if (std::count_if(S.begin(), S.end(), [](const Series& x) { return x.is_data; }) != kNDataVersions)
            throw std::runtime_error("reco_eff_versions: data series count != kNDataVersions (x shifts)");
        add(S, "Pythia, single-b (pp24 cond.)", C::kSignalMc, 21, 0.9, false, Fetch(pythia, kMcHist, kNbToPb));
        const std::string d = kOutDir + wpd + "reco_eff_versions/";
        Draw(S, false, false, true, d + "pair_pt_in_eta_subplots_reco_eff_versions.png");
        Draw(S, true,  false, true, d + "pair_eta_in_pair_pt_subplots_reco_eff_versions.png");
        Draw(S, false, true,  true, d + "pair_pt_reco_eff_versions.png");
        Draw(S, true,  true,  true, d + "pair_eta_reco_eff_versions.png");
    }
}
