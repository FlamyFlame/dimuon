// =================================================================================================
// build_pp24_pair_eta_reweight.cxx
//
// pp24 reco-efficiency eta^pair REWEIGHTING: weight construction + plots (docs/tracking/pp_reco_eff_pair_eta_reweighting.md
// §3c-f, D6-D10; procedure approved by the user 2026-11-23 for the eps^reco re-derivation):
//   (c) pT groups g = canonical pair_pt_coarse_bins, bins >= kMergeFromPtBin merged.
//   (d) D_g = data target (trigger-corrected, fill_pp24_data_pair_eta_reweight_target.C), M_g = MC reco reference
//       (reco-seeded, crossx sel, x SF_2024, fill_pp24_fullsim_pair_eta_reweight_ref.C); unit area per group; SIGNED eta^pair
//       (NO +-eta fold: data not mirror-symmetric at low pT). r = D/M, sigma_r/r = sqrt(1/Neff_D + 1/Neff_M).
//   CLASSES: MC acceptance shape A(eta) = M_g / T_g (reco ref over truth T per fine bin) / its 75th percentile.
//       GAP bin: A < gap_frac (crack, barrel/endcap transition, forward edge); PLATEAU bin otherwise. Contiguous bins of
//       one class = a REGION.
//   (e) MIN STATISTICS inside a region only: while a (merged) point has sigma_r/r > max_rel, merge it with its
//       lower-statistics neighbour in the same region; a region failing as a whole stays one point (reported).
//   (f) GAP regions: NOT smoothed (w = merged ratio). PLATEAU regions: split at adjacent merged points that differ by
//       > jump_sig sigma (real structure, D8/D9: 2.0 sigma); each piece = pol0 or pol1 in eta^pair (lowest order with fit
//       p > kMinFitP; a 1-point piece = its ratio).
// VERSIONS written (D10): rw_smooth = the above in every group; rw_interp = for groups below kInterpBelowPt (9-25.8 GeV)
//   linear interpolation in eta^pair between the raw merged points (constant beyond the end points), above = rw_smooth.
//   rw_pspline (2026-12-10, reweighting doc R10, STUDY VERSION) = penalised cubic spline of the RAW unmerged ratios in every group
//   (pair_eta_reweight_pspline.h: gap knots ~unpenalised, (lambda, rho) by min AIC), continuous; stored as a "graph" sampled every
//   0.002 in eta^pair (linear interpolation error << its statistical error).
//   Each version normalised per group: sum_T w weight = sum_T weight (truth T; pT spectrum unchanged).
// Output: <reco_eff>/pair_eta_reweight/pair_eta_reweight_weights_pp24_full_<wp>WP_<version>.root (format of
//   Utilities/PairEtaReweightEvaluator.h) + report txt; plots <plotdir>/pair_eta_reweight_<wp>WP_<version>.png, 1 panel per
//   pT group: top = D and M shapes and M x w; ratio panel = raw data/MC points + the applied w (read back through the
//   evaluator, at 0.002 eta^pair steps); gap regions shaded.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):  root -l -b -q 'build_pp24_pair_eta_reweight.cxx+(true)'
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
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
#include <TVectorD.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../Utilities/PairEtaReweightEvaluator.h"
#include "pair_eta_smoothness_common.h"

namespace rw {
const int kMergeFromPtBin = 4;            // user: one group for pair pT > 36.7 GeV
const double kMaxRelErrNominal = 0.10;
const double kGapAccFracNominal = 0.80;   // A / A_75% below this = detector-gap bin
const int kMaxPlateauOrder = 1;           // slow + smooth inside a plateau (pol2/pol3 chased single points at > 25.8 GeV)
const double kMinFitP = 0.05;
const double kJumpSigNominal = 2.0;       // D9 (user 2026-11-23): adjacent plateau points > 2 sigma apart -> breakpoint
const double kInterpBelowPt = 25.85;      // rw_interp: raw-point interpolation for groups whose upper edge <= this (D10)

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
    double pt_hi = 0;
    std::vector<Bin> D, M, T;
    std::vector<double> A;
    std::vector<Region> reg;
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

// Split every PLATEAU region where adjacent merged points differ by more than jump_sig sigma (D8/D9).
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
            if (std::fabs(a.r - b.r) / std::hypot(a.er, b.er) > jump_sig) { out.push_back(cur); cur = Region{b.i0, b.i1, false}; ++nsplit; }
            cur.pts.push_back(b); cur.i1 = b.i1;
        }
        out.push_back(cur);
    }
    g.reg = out;
    return nsplit;
}

void SmoothPlateaus(Group& g)
{
    for (auto& R : g.reg) {
        if (R.gap) continue;
        const int np = R.pts.size();
        TGraphErrors gr(np);
        for (int k = 0; k < np; ++k) { gr.SetPoint(k, R.pts[k].x, R.pts[k].r); gr.SetPointError(k, 0., R.pts[k].er); }
        for (int n = 0; n <= std::min(kMaxPlateauOrder, np - 1); ++n) {
            TF1 f("f_plateau", Form("pol%d", n), -10, 10);
            const int ndf = np - n - 1;
            auto res = gr.Fit(&f, "QNS0EX0");
            if (!res.Get() || !res->IsValid()) continue;
            R.order = n; R.chi2 = ndf > 0 ? res->Chi2() : 0; R.ndf = ndf;
            R.par.assign(f.GetParameters(), f.GetParameters() + n + 1);
            if (ndf <= 0 || ROOT::Math::chisquared_cdf_c(R.chi2, ndf) > kMinFitP) break;
        }
        if (R.order < 0) throw std::runtime_error("plateau fit failed for " + g.label);
        if (R.par.size() < 2) R.par.resize(2, 0.0);   // pol0 -> p1 = 0
    }
}

// rw_smooth representation per fine bin: w = p0 + p1 eta (unnormalised)
void SmoothForm(const Group& g, std::vector<double>& p0, std::vector<double>& p1)
{
    const int n = g.D.size();
    p0.assign(n, 0); p1.assign(n, 0);
    for (const auto& R : g.reg)
        for (const auto& p : R.pts)
            for (int i = p.i0; i < p.i1; ++i) {
                if (R.gap) { p0[i] = p.r; p1[i] = 0; }
                else { p0[i] = R.par[0]; p1[i] = R.par[1]; }
            }
}
// rw_interp representation: all merged points (gap + plateau) sorted in x
void InterpForm(const Group& g, std::vector<double>& x, std::vector<double>& y)
{
    std::vector<std::pair<double, double>> v;
    for (const auto& R : g.reg) for (const auto& p : R.pts) v.push_back({p.x, p.r});
    std::sort(v.begin(), v.end());
    x.clear(); y.clear();
    for (auto& q : v) { x.push_back(q.first); y.push_back(q.second); }
}
}  // namespace rw
#include "pair_eta_reweight_pspline.h"

void build_pp24_pair_eta_reweight(bool tight_WP = true, double max_rel = rw::kMaxRelErrNominal,
                                  double gap_frac = rw::kGapAccFracNominal, double jump_sig = rw::kJumpSigNominal)
{
    using namespace rw;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const int npt = ept.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nf = fine.size() - 1;
    const std::string wp = tight_WP ? "tight" : "medium";

    TFile fd(DataFile(tight_WP).c_str()), fm(RefFile(tight_WP).c_str());
    if (fd.IsZombie() || fm.IsZombie()) throw std::runtime_error("cannot open inputs");
    std::vector<Group> G;
    std::vector<double> gedges;
    for (int g = 0; g <= kMergeFromPtBin && g < npt; ++g) {
        const int k0 = g, k1 = (g == kMergeFromPtBin) ? npt : g + 1;
        Group gr;
        gr.label = Form("%.1f < p_{T}^{pair} < %.1f GeV", ept[k0], ept[k1]);
        gr.pt_hi = ept[k1];
        gr.D = Get(fd, "h_pair_eta_fine_trig", k0, k1);
        gr.M = Get(fm, "h_reco_sf2024", k0, k1);
        gr.T = Get(fm, "h_truthT", k0, k1);
        if ((int)gr.D.size() != nf || (int)gr.M.size() != nf || (int)gr.T.size() != nf) throw std::runtime_error("axis mismatch");
        Classify(gr, gap_frac);
        MergeRegions(gr, fine, max_rel);
        gr.nsplit = SplitAtJumps(gr, jump_sig);
        SmoothPlateaus(gr);
        G.push_back(gr);
        if (gedges.empty()) gedges.push_back(ept[k0]);
        gedges.push_back(ept[k1]);
    }
    const int ng = G.size();
    std::vector<ps::Fit> PF;   // rw_pspline fits
    for (const auto& q : G) PF.push_back(ps::FitGroup(q, fine, true, gap_frac));
    const std::vector<std::string> kVersions = {"rw_smooth", "rw_interp", "rw_pspline"};
    std::map<std::string, std::vector<double>> Nver;   // N_g per version

    std::ostringstream rep;
    rep << "# pp24 eta^pair reweighting (" << (tight_WP ? "Tight" : "Medium") << "), sigma_r/r <= " << max_rel
        << ", gap = A/A_75% < " << gap_frac << ", plateau breakpoint at adjacent |dr| > " << jump_sig << " sigma"
        << "\n# data " << DataFile(tight_WP) << "\n# MC ref " << RefFile(tight_WP) << " (sf2024)\n";
    for (const auto& q : G) {
        int nm = 0; for (auto& R : q.reg) nm += R.pts.size();
        rep << "\n[" << q.label << "] points " << nm << "/" << nf << ", plateau breakpoints " << q.nsplit << "\n";
        for (const auto& R : q.reg) {
            rep << Form("  %s [%+.1f,%+.1f): ", R.gap ? "GAP    " : "PLATEAU", fine[R.i0], fine[R.i1]);
            if (!R.gap) rep << Form("pol%d chi2/ndf %.1f/%d (p %.3f)  ", R.order, R.chi2, R.ndf,
                                    R.ndf > 0 ? ROOT::Math::chisquared_cdf_c(R.chi2, R.ndf) : 1.);
            if (R.stat_fail) rep << "[REGION FAILS MIN-STAT AS A WHOLE] ";
            for (const auto& p : R.pts) rep << Form("[%+.1f,%+.1f) %.3f+-%.3f  ", fine[p.i0], fine[p.i1], p.r, p.er);
            rep << "\n";
        }
    }

    // ---- write both versions (normalised per group with the truth T distribution at fine-bin centres)
    gSystem->mkdir(Dir().c_str(), kTRUE);
    for (const std::string& version : kVersions) {
        const std::string out = PairEtaReweightFile(version, tight_WP);
        TFile fo(out.c_str(), "RECREATE");
        TNamed(PairEtaReweightDefinition::Key(), PairEtaReweightDefinition::Value()).Write();
        TNamed("version", version.c_str()).Write();
        TVectorD vp(gedges.size(), gedges.data()), ve(fine.size(), fine.data());
        vp.Write("pt_group_edges"); ve.Write("eta_edges");
        rep << "\n# version " << version << ": N_g =";
        for (int g = 0; g < ng; ++g) {
            const bool pspl = (version == "rw_pspline");
            const bool graph = pspl || (version == "rw_interp" && G[g].pt_hi <= kInterpBelowPt + 1e-6);
            std::vector<double> p0, p1, x, y;
            auto unnorm = [&](double eta) {   // the version's unnormalised weight at eta (== evaluator logic)
                if (pspl) return PF[g].Eval(eta);
                if (graph) {
                    if (eta <= x.front()) return y.front();
                    if (eta >= x.back()) return y.back();
                    size_t k = 1; while (x[k] < eta) ++k;
                    return y[k - 1] + (eta - x[k - 1]) / (x[k] - x[k - 1]) * (y[k] - y[k - 1]);
                }
                int i = 0; while (i + 1 < nf && eta >= fine[i + 1]) ++i;
                return p0[i] + p1[i] * eta;
            };
            if (pspl) {   // sample the spline every 0.002 in eta^pair (2201 points)
                const int ns = (int)std::lround((fine.back() - fine.front()) / 0.002);
                for (int k = 0; k <= ns; ++k) { const double e = fine.front() + k * (fine.back() - fine.front()) / ns; x.push_back(e); y.push_back(PF[g].Eval(e)); }
            } else if (graph) InterpForm(G[g], x, y); else SmoothForm(G[g], p0, p1);
            double sT = 0, sTw = 0;
            for (int i = 0; i < nf; ++i) { sT += G[g].T[i].s; sTw += G[g].T[i].s * unnorm(0.5 * (fine[i] + fine[i + 1])); }
            const double N = sT / sTw;
            Nver[version].push_back(N);
            rep << " " << N;
            if (pspl) {
                TNamed(Form("pspline_g%d", g), Form("lambda %.6g rho %.3g EDF %.3f chi2 %.3f AIC %.3f (%zu raw bins)", PF[g].lambda,
                                                     PF[g].rho, PF[g].edf, PF[g].chi2, PF[g].aic, PF[g].use.size())).Write();
                rep << Form(" [P-spline g%d: lambda %.3g rho %.0e EDF %.1f chi2 %.1f]", g, PF[g].lambda, PF[g].rho, PF[g].edf, PF[g].chi2);
            }
            TNamed(Form("form_g%d", g), graph ? "graph" : "bin_linear").Write();
            if (graph) {
                for (double& v : y) v *= N;
                TGraph gw(x.size(), x.data(), y.data());
                gw.Write(Form("g_w_g%d", g));
            } else {
                TH1D h0(Form("h_p0_g%d", g), (G[g].label + ";truth #eta^{pair};p0").c_str(), nf, fine.data());
                TH1D h1(Form("h_p1_g%d", g), (G[g].label + ";truth #eta^{pair};p1").c_str(), nf, fine.data());
                for (int i = 0; i < nf; ++i) { h0.SetBinContent(i + 1, N * p0[i]); h1.SetBinContent(i + 1, N * p1[i]); }
                h0.Write(); h1.Write();
            }
        }
        rep << "\n";
        TNamed("parameters", Form("max_rel %g, gap_frac %g, jump_sig %g, interp below %g GeV", max_rel, gap_frac, jump_sig, kInterpBelowPt)).Write();
        TNamed("data_input", DataFile(tight_WP).c_str()).Write();
        TNamed("mc_input", RefFile(tight_WP).c_str()).Write();
    }
    const std::string rep_s = rep.str();
    std::cout << rep_s;

    // ---- plots: one PNG per version, w read back through the evaluator
    const std::string pd = PlotDir(tight_WP);
    gSystem->mkdir(pd.c_str(), kTRUE);
    { std::ofstream(pd + "pair_eta_reweight_report_" + wp + "WP.txt") << rep_s; }
    const int ncol = (int)std::ceil(std::sqrt((double)ng)), nrow = (int)std::ceil((double)ng / ncol);
    for (const std::string& version : kVersions) {
        PairEtaReweightEvaluator ev;
        ev.Load(PairEtaReweightFile(version, tight_WP), version);
        TCanvas c("c", "", 650 * ncol, 620 * nrow);
        c.Divide(ncol, nrow);
        std::vector<TObject*> keep;
        for (int g = 0; g < ng; ++g) {
            const Group& q = G[g];
            const double ptc = std::sqrt(gedges[g] * gedges[g + 1]);   // inside group g
            auto W = [&](double eta) { return ev.Eval(ptc, eta); };
            c.cd(g + 1);
            auto* top = new TPad(Form("t%d", g), "", 0, 0.36, 1, 1); top->SetBottomMargin(0.02); top->SetLeftMargin(0.15); top->Draw();
            auto* bot = new TPad(Form("b%d", g), "", 0, 0, 1, 0.36); bot->SetTopMargin(0.03); bot->SetBottomMargin(0.30); bot->SetLeftMargin(0.15); bot->Draw();
            keep.push_back(top); keep.push_back(bot);
            const double sD = Sum(q.D), sM = Sum(q.M);
            auto* hD = new TH1D(Form("hD%d_%s", g, version.c_str()), "", nf, fine.data());
            auto* hM = new TH1D(Form("hM%d_%s", g, version.c_str()), "", nf, fine.data());
            auto* hMw = new TH1D(Form("hMw%d_%s", g, version.c_str()), "", nf, fine.data());
            for (int i = 0; i < nf; ++i) {
                const double wd = fine[i + 1] - fine[i];
                hD->SetBinContent(i + 1, q.D[i].s / sD / wd); hD->SetBinError(i + 1, std::sqrt(q.D[i].s2) / sD / wd);
                hM->SetBinContent(i + 1, q.M[i].s / sM / wd); hM->SetBinError(i + 1, std::sqrt(q.M[i].s2) / sM / wd);
                double wm = 0; for (int k = 0; k < 10; ++k) wm += W(fine[i] + (k + 0.5) * wd / 10.) / 10.;   // bin-averaged w
                hMw->SetBinContent(i + 1, q.M[i].s * wm);
            }
            hMw->Scale(1. / hMw->Integral() / (fine[1] - fine[0]));
            keep.push_back(hD); keep.push_back(hM); keep.push_back(hMw);
            top->cd();
            double ymax = 0; for (int i = 1; i <= nf; ++i) ymax = std::max(ymax, hD->GetBinContent(i) + hD->GetBinError(i));
            hM->SetMaximum(1.75 * ymax); hM->SetMinimum(0);
            hM->GetYaxis()->SetTitle("(1/N) dN/d#eta^{pair}"); hM->GetYaxis()->SetTitleSize(0.065); hM->GetYaxis()->SetLabelSize(0.055);
            hM->GetYaxis()->SetTitleOffset(1.05); hM->GetXaxis()->SetLabelSize(0);
            hM->SetLineColor(kAzure + 2); hM->SetLineWidth(2); hM->Draw("hist");
            hMw->SetLineColor(kOrange + 7); hMw->SetLineWidth(2); hMw->SetLineStyle(2); hMw->Draw("hist same");
            hD->SetMarkerStyle(20); hD->SetMarkerSize(0.8); hD->SetLineColor(kBlack); hD->Draw("e1 same");
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.06);
            lt.DrawLatex(0.19, 0.84, q.label.c_str());
            auto* leg = new TLegend(0.56, 0.66, 0.95, 0.90); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.05);
            leg->AddEntry(hD, "data, trigger-corrected", "pe");
            leg->AddEntry(hM, "Pythia fullsim, reco #times SF", "l");
            leg->AddEntry(hMw, "Pythia fullsim #times w", "l");
            leg->Draw(); keep.push_back(leg);

            bot->cd();
            auto* fr = new TH1D(Form("fr%d_%s", g, version.c_str()), "", nf, fine.data());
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
            // raw points on the SAME normalisation as w: the version's N_g = w / unnormalised value at a point
            const double N = Nver.at(version)[g];   // this version's N_g (written above)
            auto* gs = new TGraphErrors();
            for (const auto& R : q.reg)
                for (const auto& p : R.pts) {
                    const int ip = gs->GetN();
                    gs->SetPoint(ip, p.x, p.r * N);
                    gs->SetPointError(ip, (p.i1 - p.i0 > 1) ? 0.5 * (fine[p.i1] - fine[p.i0]) : 0., p.er * N);
                }
            gs->SetMarkerStyle(20); gs->SetMarkerSize(0.7); gs->Draw("pe same"); keep.push_back(gs);
            auto* gw = new TGraph();
            for (double x = fine.front(); x <= fine.back() + 1e-9; x += 0.002) gw->AddPoint(x, W(std::min(x, fine.back() - 1e-9)));
            gw->SetLineColor(kOrange + 7); gw->SetLineWidth(2); gw->Draw("l same"); keep.push_back(gw);
            auto* lf = new TLegend(0.55, 0.74, 0.97, 0.96); lf->SetBorderSize(0); lf->SetFillStyle(0); lf->SetTextSize(0.075); lf->SetNColumns(3);
            lf->AddEntry(gs, "data / MC", "pe");
            if (boxref) lf->AddEntry(boxref, "gap bins", "f");
            lf->AddEntry(gw, "w", "l");
            lf->Draw(); keep.push_back(lf);
        }
        const std::string out = pd + "pair_eta_reweight_" + wp + "WP_" + version + ".png";
        c.SaveAs(out.c_str());
        for (auto* o : keep) delete o;
    }
    std::cout << "[rw] plots -> " << pd << "\n";
}
