// =================================================================================================
// build_pp24_pair_eta_reweight.cxx
//
// pp24 reco-efficiency eta^pair REWEIGHTING: weight construction + plots (docs/tracking/pp_reco_eff_pair_eta_reweighting.md
// §3c-f). PROPOSAL v2 (user 2026-11-23 round 2; awaiting approval; nothing downstream reads the output yet):
//   (c) pT groups g = canonical pair_pt_coarse_bins, bins >= kMergeFromPtBin merged.
//   (d) D_g = data target (trigger-corrected, fill_pp24_data_pair_eta_reweight_target.C), M_g = MC reco reference
//       (reco-seeded, crossx sel, x SF_2024, fill_pp24_fullsim_pair_eta_reweight_ref.C); unit area per group; SIGNED eta^pair
//       (NO +-eta fold: the data is not mirror-symmetric at low pT, mirror chi2/ndf 57/22 at 9-12.8 GeV, MC 19/22).
//       r = D/M, sigma_r/r = sqrt(1/Neff_D + 1/Neff_M), Neff = (sum w)^2 / sum w^2.
//   CLASSES: MC acceptance shape A(eta) = M_g / T_g (reco ref over truth T, same fine bin), normalised to its 75th percentile.
//       GAP bin: A < gap_frac (detector-gap structure: crack, barrel/endcap transition, forward edge); PLATEAU bin: otherwise.
//       Contiguous bins of one class form a REGION.
//   (e) MIN STATISTICS: inside a region only (never across a gap/plateau boundary): while a (merged) bin has
//       sigma_r/r > max_rel, merge it with its lower-statistics neighbour in the same region; a region that fails as a whole
//       stays one point (reported). Never dropped, never w = 1.
//   (f) SMOOTHING: GAP regions -> NOT smoothed (w = merged ratio, piecewise constant: the narrow structure is physical and
//       must be kept, user 2026-11-23). PLATEAU regions -> polynomial in eta^pair, the LOWEST order 0..kMaxPlateauOrder with fit
//       p-value > kMinFitP (else the highest), chi2 fit EX0 to the merged points; w = that polynomial over the region's extent.
//       BREAKPOINTS (user 2026-11-23): a plateau is split where adjacent merged points differ by > jump_sig sigma (real
//       structure); each piece is smoothed separately (a 1-point piece = its ratio).
//       w_g(eta) = N_g x (above), N_g from sum_T w weight = sum_T weight (truth T; pT spectrum unchanged).
// Plots (PNG): <plotdir>/pair_eta_reweight_{before,after}_smoothing_<wp>WP.png, 1 panel per pT group, top = D and M shapes
//   (after: + M x w), ratio panel = the weight to apply to MC (gap regions shaded).
// Output: TH1D h_weight_g<k> on the 0.1 eta^pair axis (bin value = w at the bin centre; plateau = fit, gap = merged ratio) +
//   TF1 per plateau region. Application rule (after approval): w at the pair's TRUTH pT group and TRUTH eta^pair.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):  root -l -b -q 'build_pp24_pair_eta_reweight.cxx+(true)'
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Math/ProbFuncMathCore.h>
#include <TBox.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "pair_eta_smoothness_common.h"

namespace rw {
const int kMergeFromPtBin = 4;        // user: one group for pair pT > 36.7 GeV (== split closure kMergeFromPtBin)
const double kMaxRelErrNominal = 0.10;
const double kGapAccFracNominal = 0.80;   // A / A_75% below this = detector-gap bin
const int kMaxPlateauOrder = 1;     // slow + smooth inside a plateau (pol2/pol3 chased single points at > 25.8 GeV)
const double kMinFitP = 0.05;
const double kJumpSigNominal = 2.5;   // user 2026-11-23: adjacent plateau points > 2.5 sigma apart = real structure -> breakpoint

std::string DataFile(bool t) { return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4" + WpSuffix(t) + ".root"; }
std::string Dir() { return FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::pp, false)) + "pair_eta_reweight/"; }
std::string RefFile(bool t) { return Dir() + "pair_eta_reweight_ref_pp24_full_" + std::string(t ? "tight" : "medium") + "WP.root"; }
std::string PlotDir(bool t)
{
    return FullSimSampleInputDir(FullSimSampleType::pp, false) + "plots/pp24_reco_effcy_plots/" + (t ? "tight" : "medium")
         + "/signal_region/all_os/reco_binned/pair_eta_reweight/";
}

struct Bin { double s = 0, s2 = 0; };   // sum w, sum w^2
std::vector<Bin> Get(TFile& f, const std::string& base, int k0, int k1)
{
    std::vector<Bin> v;
    for (int k = k0; k < k1; ++k) {
        auto* h = dynamic_cast<TH1D*>(f.Get(Form("%s_pt%d", base.c_str(), k)));
        if (!h) throw std::runtime_error("missing " + base + Form("_pt%d", k) + " in " + f.GetName());
        if (v.empty()) v.resize(h->GetNbinsX());
        if ((int)v.size() != h->GetNbinsX()) throw std::runtime_error("binning mismatch " + base);
        for (int i = 1; i <= h->GetNbinsX(); ++i) { v[i - 1].s += h->GetBinContent(i); v[i - 1].s2 += std::pow(h->GetBinError(i), 2); }
    }
    return v;
}
double Neff(const Bin& b) { return b.s2 > 0 ? b.s * b.s / b.s2 : 0; }
double Sum(const std::vector<Bin>& v) { double s = 0; for (auto& b : v) s += b.s; return s; }

struct Point { int i0, i1; double x, r, er; };          // merged fine bins [i0, i1), M-weighted mean eta, ratio
struct Region { int i0, i1; bool gap; std::vector<Point> pts; int order = -1; double chi2 = 0; int ndf = 0;
                std::vector<double> par; bool stat_fail = false; };
struct Group {
    std::string label;
    std::vector<Bin> D, M, T;
    std::vector<double> A;      // acceptance shape / 75th percentile
    std::vector<Region> reg;
    std::vector<double> w;      // final weight per fine bin (incl. N_g)
    double norm = 1;
    int nsplit = 0;
};

Point MakePoint(const Group& g, const std::vector<double>& fine, int i0, int i1)
{
    Bin d, m; double sx = 0;
    for (int s = i0; s < i1; ++s) {
        d.s += g.D[s].s; d.s2 += g.D[s].s2; m.s += g.M[s].s; m.s2 += g.M[s].s2;
        sx += g.M[s].s * 0.5 * (fine[s] + fine[s + 1]);
    }
    Point p{i0, i1, 0.5 * (fine[i0] + fine[i1]), 0, 1e9};
    if (d.s > 0 && m.s > 0) {
        p.r = (d.s / Sum(g.D)) / (m.s / Sum(g.M));
        p.er = p.r * std::sqrt(1. / Neff(d) + 1. / Neff(m));
        p.x = sx / m.s;
    }
    return p;
}
double Rel(const Point& p) { return p.r > 0 ? p.er / p.r : 1e9; }

void Classify(Group& g, double gap_frac)
{
    const int n = g.D.size();
    std::vector<double> a(n);
    for (int i = 0; i < n; ++i) a[i] = g.T[i].s > 0 ? g.M[i].s / g.T[i].s : 0;
    std::vector<double> s = a; std::sort(s.begin(), s.end());
    const double ref = s[(3 * n) / 4];
    g.A.resize(n);
    for (int i = 0; i < n; ++i) g.A[i] = a[i] / ref;
    g.reg.clear();
    for (int i = 0; i < n; ++i) {
        const bool gap = g.A[i] < gap_frac;
        if (g.reg.empty() || g.reg.back().gap != gap) g.reg.push_back({i, i + 1, gap});
        else g.reg.back().i1 = i + 1;
    }
}

void MergeRegions(Group& g, const std::vector<double>& fine, double max_rel)
{
    for (auto& R : g.reg) {
        R.pts.clear(); R.stat_fail = false;
        for (int i = R.i0; i < R.i1; ++i) R.pts.push_back(MakePoint(g, fine, i, i + 1));
        while (true) {
            int worst = -1; double wr = max_rel;
            for (size_t k = 0; k < R.pts.size(); ++k) if (Rel(R.pts[k]) > wr) { wr = Rel(R.pts[k]); worst = k; }
            if (worst < 0) break;
            if (R.pts.size() == 1) { R.stat_fail = true; break; }
            int nb;   // neighbour with the larger relative error (= lower statistics)
            if (worst == 0) nb = 1;
            else if (worst == (int)R.pts.size() - 1) nb = worst - 1;
            else nb = Rel(R.pts[worst - 1]) > Rel(R.pts[worst + 1]) ? worst - 1 : worst + 1;
            const int a = std::min(worst, nb), b = std::max(worst, nb);
            R.pts[a] = MakePoint(g, fine, R.pts[a].i0, R.pts[b].i1);
            R.pts.erase(R.pts.begin() + b);
        }
    }
}

// Split every PLATEAU region at adjacent merged points that differ by more than jump_sig standard deviations (real structure,
// user 2026-11-23); each piece is smoothed on its own (pol0/pol1), so the step is kept. Gap regions are untouched.
int SplitAtJumps(Group& g, double jump_sig)
{
    int nsplit = 0;
    std::vector<Region> out;
    for (const auto& R : g.reg) {
        if (R.gap || jump_sig <= 0) { out.push_back(R); continue; }
        Region cur{R.pts.front().i0, R.pts.front().i1, false};
        cur.pts.push_back(R.pts.front());
        for (size_t k = 1; k < R.pts.size(); ++k) {
            const Point& a = R.pts[k - 1]; const Point& b = R.pts[k];
            const double sig = std::fabs(a.r - b.r) / std::hypot(a.er, b.er);
            if (sig > jump_sig) { out.push_back(cur); cur = Region{b.i0, b.i1, false}; ++nsplit; }
            cur.pts.push_back(b); cur.i1 = b.i1;
        }
        out.push_back(cur);
    }
    g.reg = out;
    return nsplit;
}

double Poly(const std::vector<double>& p, double x) { double v = 0, t = 1; for (double c : p) { v += c * t; t *= x; } return v; }

void SmoothPlateaus(Group& g)
{
    for (auto& R : g.reg) {
        if (R.gap) continue;
        const int np = R.pts.size();
        TGraphErrors gr(np);
        for (int k = 0; k < np; ++k) { gr.SetPoint(k, R.pts[k].x, R.pts[k].r); gr.SetPointError(k, 0., R.pts[k].er); }
        for (int n = 0; n <= std::min(kMaxPlateauOrder, np - 1); ++n) {
            TF1 f("f_plateau", Form("pol%d", n), -10, 10);
            double chi = 0; const int ndf = np - n - 1;
            auto res = gr.Fit(&f, "QNS0EX0");
            if (!res.Get() || !res->IsValid()) continue;
            if (ndf > 0) chi = res->Chi2();
            R.order = n; R.chi2 = chi; R.ndf = ndf;
            R.par.assign(f.GetParameters(), f.GetParameters() + n + 1);
            if (ndf <= 0 || ROOT::Math::chisquared_cdf_c(chi, ndf) > kMinFitP) break;
        }
        if (R.order < 0) throw std::runtime_error("plateau fit failed for " + g.label);
    }
}

void BuildWeight(Group& g, const std::vector<double>& fine)
{
    const int n = g.D.size();
    std::vector<double> w(n, 0);
    for (const auto& R : g.reg)
        for (const auto& p : R.pts)
            for (int i = p.i0; i < p.i1; ++i)
                w[i] = R.gap ? p.r : Poly(R.par, 0.5 * (fine[i] + fine[i + 1]));
    double sT = 0, sTw = 0;
    for (int i = 0; i < n; ++i) { sT += g.T[i].s; sTw += g.T[i].s * w[i]; }
    g.norm = sT / sTw;
    g.w.resize(n);
    for (int i = 0; i < n; ++i) g.w[i] = g.norm * w[i];
}
}  // namespace rw

void build_pp24_pair_eta_reweight(bool tight_WP = true, double max_rel = rw::kMaxRelErrNominal,
                                  double gap_frac = rw::kGapAccFracNominal, double jump_sig = rw::kJumpSigNominal,
                                  const std::string& tag = "")
{
    using namespace rw;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const int npt = ept.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nf = fine.size() - 1;

    TFile fd(DataFile(tight_WP).c_str()), fm(RefFile(tight_WP).c_str());
    if (fd.IsZombie() || fm.IsZombie()) throw std::runtime_error("cannot open inputs");
    std::vector<Group> G;
    for (int g = 0; g <= kMergeFromPtBin && g < npt; ++g) {
        const int k0 = g, k1 = (g == kMergeFromPtBin) ? npt : g + 1;
        Group gr;
        gr.label = Form("%.1f < p_{T}^{pair} < %.1f GeV", ept[k0], ept[k1]);
        gr.D = Get(fd, "h_pair_eta_fine_trig", k0, k1);
        gr.M = Get(fm, "h_reco_sf2024", k0, k1);
        gr.T = Get(fm, "h_truthT", k0, k1);
        if ((int)gr.D.size() != nf || (int)gr.M.size() != nf || (int)gr.T.size() != nf) throw std::runtime_error("axis mismatch");
        Classify(gr, gap_frac);
        MergeRegions(gr, fine, max_rel);
        gr.nsplit = SplitAtJumps(gr, jump_sig);
        SmoothPlateaus(gr);
        BuildWeight(gr, fine);
        G.push_back(gr);
    }
    const int ng = G.size();

    std::ostringstream rep;
    rep << "# pp24 eta^pair reweighting v2 (" << (tight_WP ? "Tight" : "Medium") << "), sigma_r/r <= " << max_rel
        << ", gap = A/A_75% < " << gap_frac << ", plateau breakpoint at adjacent |dr| > " << jump_sig << " sigma" << "\n# data " << DataFile(tight_WP) << "\n# MC ref " << RefFile(tight_WP) << " (sf2024)\n";
    for (const auto& q : G) {
        int nm = 0; for (auto& R : q.reg) nm += R.pts.size();
        rep << "\n[" << q.label << "] points " << nm << "/" << nf << ", plateau breakpoints " << q.nsplit << ", N_g = " << q.norm << "\n";
        for (const auto& R : q.reg) {
            rep << Form("  %s [%+.1f,%+.1f): ", R.gap ? "GAP    " : "PLATEAU", fine[R.i0], fine[R.i1]);
            if (!R.gap) rep << Form("pol%d chi2/ndf %.1f/%d (p %.3f)  ", R.order, R.chi2, R.ndf,
                                    R.ndf > 0 ? ROOT::Math::chisquared_cdf_c(R.chi2, R.ndf) : 1.);
            if (R.stat_fail) rep << "[REGION FAILS MIN-STAT AS A WHOLE] ";
            for (const auto& p : R.pts) rep << Form("[%+.1f,%+.1f) %.3f+-%.3f  ", fine[p.i0], fine[p.i1], p.r, p.er);
            rep << "\n";
        }
        rep << "  w per fine bin:";
        for (int i = 0; i < nf; ++i) rep << Form(" %.3f", q.w[i]);
        rep << "\n";
    }
    std::cout << rep.str();

    gSystem->mkdir(Dir().c_str(), kTRUE);
    const std::string wp = tight_WP ? "tight" : "medium";
    {
        TFile fo((Dir() + "pair_eta_reweight_weights_pp24_full_" + wp + "WP" + tag + ".root").c_str(), "RECREATE");
        for (int g = 0; g < ng; ++g) {
            TH1D h(Form("h_weight_g%d", g), (G[g].label + ";truth #eta^{pair};w").c_str(), nf, fine.data());
            for (int i = 0; i < nf; ++i) h.SetBinContent(i + 1, G[g].w[i]);
            h.Write();
            int ir = 0;
            for (const auto& R : G[g].reg) {
                if (!R.gap) {
                    std::vector<double> p = R.par; for (double& c : p) c *= G[g].norm;
                    TF1 f(Form("f_plateau_g%d_r%d", g, ir), Form("pol%d", R.order), fine[R.i0], fine[R.i1]);
                    f.SetParameters(p.data()); f.Write();
                }
                ++ir;
            }
        }
        TNamed("pt_groups", Form("pair_pt_coarse_bins, bins >= %d merged", kMergeFromPtBin)).Write();
        TNamed("report", rep.str().c_str()).Write();
        TNamed("status", "PROPOSAL v2 -- not approved, not used by any eps^reco").Write();
    }

    const std::string pd = PlotDir(tight_WP);
    gSystem->mkdir(pd.c_str(), kTRUE);
    { std::ofstream(pd + "pair_eta_reweight_report_" + wp + "WP" + tag + ".txt") << rep.str(); }
    const int ncol = (int)std::ceil(std::sqrt((double)ng)), nrow = (int)std::ceil((double)ng / ncol);
    for (int after = 0; after < 2; ++after) {
        TCanvas c("c", "", 650 * ncol, 620 * nrow);
        c.Divide(ncol, nrow);
        std::vector<TObject*> keep;
        for (int g = 0; g < ng; ++g) {
            const Group& q = G[g];
            c.cd(g + 1);
            auto* top = new TPad(Form("t%d", g), "", 0, 0.36, 1, 1); top->SetBottomMargin(0.02); top->SetLeftMargin(0.15); top->Draw();
            auto* bot = new TPad(Form("b%d", g), "", 0, 0, 1, 0.36); bot->SetTopMargin(0.03); bot->SetBottomMargin(0.30); bot->SetLeftMargin(0.15); bot->Draw();
            keep.push_back(top); keep.push_back(bot);
            const double sD = Sum(q.D), sM = Sum(q.M);
            auto* hD = new TH1D(Form("hD%d_%d", g, after), "", nf, fine.data());
            auto* hM = new TH1D(Form("hM%d_%d", g, after), "", nf, fine.data());
            auto* hMw = new TH1D(Form("hMw%d_%d", g, after), "", nf, fine.data());
            for (int i = 0; i < nf; ++i) {
                const double wd = fine[i + 1] - fine[i];
                hD->SetBinContent(i + 1, q.D[i].s / sD / wd); hD->SetBinError(i + 1, std::sqrt(q.D[i].s2) / sD / wd);
                hM->SetBinContent(i + 1, q.M[i].s / sM / wd); hM->SetBinError(i + 1, std::sqrt(q.M[i].s2) / sM / wd);
                hMw->SetBinContent(i + 1, q.M[i].s * q.w[i]);
            }
            hMw->Scale(1. / hMw->Integral() / (fine[1] - fine[0]));
            keep.push_back(hD); keep.push_back(hM); keep.push_back(hMw);
            top->cd();
            double ymax = 0; for (int i = 1; i <= nf; ++i) ymax = std::max(ymax, hD->GetBinContent(i) + hD->GetBinError(i));
            hM->SetMaximum(1.75 * ymax); hM->SetMinimum(0);
            hM->GetYaxis()->SetTitle("(1/N) dN/d#eta^{pair}"); hM->GetYaxis()->SetTitleSize(0.065); hM->GetYaxis()->SetLabelSize(0.055);
            hM->GetYaxis()->SetTitleOffset(1.05); hM->GetXaxis()->SetLabelSize(0);
            hM->SetLineColor(kAzure + 2); hM->SetLineWidth(2); hM->Draw("hist");
            if (after) { hMw->SetLineColor(kOrange + 7); hMw->SetLineWidth(2); hMw->SetLineStyle(2); hMw->Draw("hist same"); }
            hD->SetMarkerStyle(20); hD->SetMarkerSize(0.8); hD->SetLineColor(kBlack); hD->Draw("e1 same");
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.06);
            lt.DrawLatex(0.19, 0.84, q.label.c_str());
            auto* leg = new TLegend(0.56, 0.66, 0.95, 0.90); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.05);
            leg->AddEntry(hD, "data, trigger-corrected", "pe");
            leg->AddEntry(hM, "Pythia fullsim, reco #times SF", "l");
            if (after) leg->AddEntry(hMw, "Pythia fullsim #times w", "l");
            leg->Draw(); keep.push_back(leg);

            bot->cd();
            auto* fr = new TH1D(Form("fr%d_%d", g, after), "", nf, fine.data());
            fr->SetMinimum(0.6); fr->SetMaximum(1.5);
            fr->GetXaxis()->SetTitle("#eta^{pair}"); fr->GetXaxis()->SetTitleSize(0.12); fr->GetXaxis()->SetLabelSize(0.10);
            fr->GetXaxis()->SetTitleOffset(1.0);
            fr->GetYaxis()->SetTitle("w = data / MC"); fr->GetYaxis()->SetTitleSize(0.10); fr->GetYaxis()->SetLabelSize(0.09);
            fr->GetYaxis()->SetTitleOffset(0.65); fr->GetYaxis()->SetNdivisions(505);
            fr->Draw("axis"); keep.push_back(fr);
            TBox* boxref = nullptr;
            for (const auto& R : q.reg) {
                if (!R.gap) continue;
                auto* b = new TBox(fine[R.i0], 0.6, fine[R.i1], 1.5); b->SetFillColorAlpha(kGray, 0.45); b->SetLineWidth(0);
                b->Draw(); keep.push_back(b); boxref = b;
            }
            fr->Draw("axis same");
            auto* l1 = new TLine(fine.front(), 1, fine.back(), 1); l1->SetLineStyle(3); l1->Draw(); keep.push_back(l1);
            auto* gs = new TGraphErrors();
            for (const auto& R : q.reg)
                for (const auto& p : R.pts) {
                    const int ip = gs->GetN();
                    gs->SetPoint(ip, p.x, p.r * q.norm);
                    gs->SetPointError(ip, (p.i1 - p.i0 > 1) ? 0.5 * (fine[p.i1] - fine[p.i0]) : 0., p.er * q.norm);
                }
            gs->SetMarkerStyle(20); gs->SetMarkerSize(0.7); gs->Draw("pe same"); keep.push_back(gs);
            auto* lf = new TLegend(0.55, 0.74, 0.97, 0.96); lf->SetBorderSize(0); lf->SetFillStyle(0); lf->SetTextSize(0.075); lf->SetNColumns(3);
            lf->AddEntry(gs, "data / MC", "pe");
            if (boxref) lf->AddEntry(boxref, "gap bins", "f");
            if (after) {
                auto* gw = new TGraph();   // w as applied: plateau polynomial (sampled), gap merged ratio (steps)
                for (const auto& R : q.reg)
                    for (const auto& p : R.pts) {
                        if (R.gap) { gw->AddPoint(fine[p.i0], p.r * q.norm); gw->AddPoint(fine[p.i1], p.r * q.norm); }
                        else for (int k = 0; k <= 10; ++k) {
                            const double x = fine[p.i0] + (fine[p.i1] - fine[p.i0]) * k / 10.;
                            gw->AddPoint(x, q.norm * Poly(R.par, x)); }
                    }
                gw->SetLineColor(kOrange + 7); gw->SetLineWidth(2); gw->Draw("l same"); keep.push_back(gw);
                lf->AddEntry(gw, "w", "l");
            }
            lf->Draw(); keep.push_back(lf);
        }
        const std::string out = pd + "pair_eta_reweight_" + (after ? "after" : "before") + "_smoothing_" + wp + "WP" + tag + ".png";
        c.SaveAs(out.c_str());
        for (auto* o : keep) delete o;
    }
    std::cout << "[rw] plots -> " << pd << "\n";
}
