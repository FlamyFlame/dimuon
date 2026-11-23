// =================================================================================================
// build_pp24_pair_eta_reweight.cxx
//
// pp24 reco-efficiency eta^pair REWEIGHTING: weight construction + plots (docs/tracking/pp_reco_eff_pair_eta_reweighting.md
// §3c-f). PROPOSED procedure (awaiting user approval; nothing downstream reads the output yet):
//   (c) pT groups g = canonical pair_pt_coarse_bins, bins >= kMergeFromPtBin merged.
//   (d) D_g = data target (trigger-corrected, fill_pp24_data_pair_eta_reweight_target.C), M_g = MC reco reference
//       (reco-seeded, crossx sel, x SF_2024, fill_pp24_fullsim_pair_eta_reweight_ref.C); both unit-area per group;
//       r = D/M, sigma_r/r = sqrt(1/Neff_D + 1/Neff_M) per bin, Neff = (sum w)^2 / sum w^2.
//   (e) MIN STATISTICS: pp is eta -> -eta symmetric, so +-eta^pair bins are summed (fold) before the test; adjacent folded
//       0.1 bins are MERGED, from |eta^pair| = 0 outward, until sigma_r/r <= kMaxRelErr (a remainder at the edge is merged
//       into the last group). Bins are never dropped and never set to w = 1.
//   (f) SMOOTHING: ln S_g(|eta|) = sum_{i=0..n} a_i eta^{2i} (even in eta^pair, = the pp symmetry), fitted (chi2, EX0) to
//       the merged folded points at their M-weighted mean |eta^pair|; order n = 1..kMaxOrder chosen by the F-test
//       (add a term only if p < kFTestP). w_g(eta) = N_g S_g(|eta|), N_g from sum_T w weight = sum_T weight (truth T).
//   Diagnostics: odd part (signed merged ratio r(+eta)/r(-eta)) chi2; kMaxRelErr scan {0.03,0.05,0.10,0.20} -> max |dS|.
// Plots (PNG): <plotdir>/pair_eta_reweight_{before,after}_smoothing_<wp>WP.png, 1 panel per pT group, top = D and M shapes
//   (after: + reweighted M x S), ratio panel = the weight to apply to MC.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):  root -l -b -q 'build_pp24_pair_eta_reweight.cxx+(true)'
// =================================================================================================
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Math/ProbFuncMathCore.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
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
const int kMergeFromPtBin = 4;      // user: one group for pair pT > 36.7 GeV (== split closure kMergeFromPtBin)
const double kMaxRelErrNominal = 0.05;
const int kMaxOrder = 4;            // up to eta^8
const double kFTestP = 0.05;
const int kProposedOrder = 2;     // PROPOSAL: common eta^4 form in every pT group (0 = per-group F-test, comparison only)

std::string DataFile(bool t) { return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4" + WpSuffix(t) + ".root"; }
std::string Dir() { return FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::pp, false)) + "pair_eta_reweight/"; }
std::string RefFile(bool t) { return Dir() + "pair_eta_reweight_ref_pp24_full_" + std::string(t ? "tight" : "medium") + "WP.root"; }
std::string OutFile(bool t) { return Dir() + "pair_eta_reweight_weights_pp24_full_" + std::string(t ? "tight" : "medium") + "WP.root"; }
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

struct Group {
    std::string label;
    std::vector<Bin> D, M, T;           // signed fine bins
    std::vector<std::pair<int, int>> merged;   // folded |eta| bin ranges [i0, i1)
    std::vector<double> x, r, er;       // merged folded points
    int order = 0; double chi2 = 0; int ndf = 0;
    std::vector<double> par, epar;
    double norm = 1;
    double odd_chi2 = 0; int odd_ndf = 0;
};

// fold: folded bin j (|eta| in [e_j, e_j+1)) <- signed bins nh+j and nh-1-j
void MergeFolded(Group& g, const std::vector<double>& fine, double max_rel)
{
    const int n = g.D.size(), nh = n / 2;
    const double sD = Sum(g.D), sM = Sum(g.M);
    g.merged.clear(); g.x.clear(); g.r.clear(); g.er.clear();
    auto eval = [&](int i0, int i1, double& r, double& rel, double& xm) {
        Bin d, m; double sx = 0;
        for (int j = i0; j < i1; ++j)
            for (int s : {nh + j, nh - 1 - j}) {
                d.s += g.D[s].s; d.s2 += g.D[s].s2; m.s += g.M[s].s; m.s2 += g.M[s].s2;
                sx += g.M[s].s * 0.5 * (std::fabs(fine[s]) + std::fabs(fine[s + 1]));
            }
        if (d.s <= 0 || m.s <= 0) { rel = 1e9; r = 0; xm = 0; return; }
        r = (d.s / sD) / (m.s / sM);
        rel = std::sqrt(1. / Neff(d) + 1. / Neff(m));
        xm = sx / m.s;
    };
    int i0 = 0;
    while (i0 < nh) {
        int i1 = i0 + 1; double r, rel, xm;
        eval(i0, i1, r, rel, xm);
        while (rel > max_rel && i1 < nh) { ++i1; eval(i0, i1, r, rel, xm); }
        if (rel > max_rel && !g.merged.empty()) {   // edge remainder -> merge into the previous group
            i0 = g.merged.back().first; g.merged.pop_back(); g.x.pop_back(); g.r.pop_back(); g.er.pop_back();
            eval(i0, i1, r, rel, xm);
        }
        g.merged.push_back({i0, i1}); g.x.push_back(xm); g.r.push_back(r); g.er.push_back(r * rel);
        i0 = i1;
    }
}

TF1* MakeF(const std::string& name, int order)
{
    std::string e = "exp([0]";
    for (int i = 1; i <= order; ++i) e += Form("+[%d]*pow(x,%d)", i, 2 * i);
    e += ")";
    return new TF1(name.c_str(), e.c_str(), 0., ParamsSet::pair_eta_fiducial_max);
}

void Smooth(Group& g, const std::string& tag, int fixed_order = 0)
{
    TGraphErrors gr((int)g.x.size());
    for (size_t i = 0; i < g.x.size(); ++i) { gr.SetPoint(i, g.x[i], g.r[i]); gr.SetPointError(i, 0., g.er[i]); }
    double chi_prev = 0; int ndf_prev = 0; std::vector<double> par_prev, ep_prev; int best = 0;
    for (int n = 1; n <= kMaxOrder; ++n) {
        if ((int)g.x.size() <= n + 1) break;
        std::unique_ptr<TF1> f(MakeF("f_tmp_" + tag, n));
        for (int i = 0; i <= n; ++i) f->SetParameter(i, i < (int)par_prev.size() ? par_prev[i] : 0.);
        auto res = gr.Fit(f.get(), "QNS0EX0");
        if (!res.Get() || !res->IsValid()) break;
        const double chi = res->Chi2(); const int ndf = res->Ndf();
        bool accept = (n == 1) || (fixed_order > 0 && n <= fixed_order);
        if (n > 1 && fixed_order == 0) {
            const double F = (chi_prev - chi) / (chi / ndf);
            const double p = ROOT::Math::fdistribution_cdf_c(F, 1, ndf);
            accept = p < kFTestP;
        }
        if (!accept) break;
        if (fixed_order > 0 && n > fixed_order) break;
        best = n; chi_prev = chi; ndf_prev = ndf;
        par_prev.assign(f->GetParameters(), f->GetParameters() + n + 1);
        ep_prev.assign(f->GetParErrors(), f->GetParErrors() + n + 1);
    }
    if (best == 0) throw std::runtime_error("smoothing fit failed for " + g.label);
    g.order = best; g.chi2 = chi_prev; g.ndf = ndf_prev; g.par = par_prev; g.epar = ep_prev;
}

double S(const Group& g, double eta)
{
    const double a = std::fabs(eta);
    double l = 0; for (size_t i = 0; i < g.par.size(); ++i) l += g.par[i] * std::pow(a, 2 * i);
    return std::exp(l);
}

void OddTest(Group& g)
{   // signed merged ratio r(+) vs r(-) on the same merged ranges
    const int nh = g.D.size() / 2; const double sD = Sum(g.D), sM = Sum(g.M);
    g.odd_chi2 = 0; g.odd_ndf = 0;
    for (auto [i0, i1] : g.merged) {
        double rr[2], ee[2];
        for (int side = 0; side < 2; ++side) {
            Bin d, m;
            for (int j = i0; j < i1; ++j) { const int s = side ? nh + j : nh - 1 - j;
                d.s += g.D[s].s; d.s2 += g.D[s].s2; m.s += g.M[s].s; m.s2 += g.M[s].s2; }
            rr[side] = (d.s / sD) / (m.s / sM); ee[side] = rr[side] * std::sqrt(1. / Neff(d) + 1. / Neff(m));
        }
        g.odd_chi2 += std::pow(rr[1] - rr[0], 2) / (ee[0] * ee[0] + ee[1] * ee[1]); ++g.odd_ndf;
    }
}
}  // namespace rw

void build_pp24_pair_eta_reweight(bool tight_WP = true, int fixed_order = rw::kProposedOrder, const std::string& tag = "")
{
    using namespace rw;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const int npt = ept.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nf = fine.size() - 1;
    if (nf % 2) throw std::runtime_error("fine eta^pair axis is not symmetric");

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
        if ((int)gr.D.size() != nf || (int)gr.M.size() != nf) throw std::runtime_error("axis mismatch");
        G.push_back(gr);
    }
    const int ng = G.size();
    std::ostringstream rep;
    rep << "# pp24 eta^pair reweighting (" << (tight_WP ? "Tight" : "Medium") << "), data " << DataFile(tight_WP)
        << "\n# MC ref " << RefFile(tight_WP) << " (sf2024)\n";

    // ---- min-stat threshold scan (stability of the smoothed weight)
    const std::vector<double> scan = {0.03, 0.05, 0.10, 0.20};
    std::vector<std::vector<std::vector<double>>> Sscan(scan.size(), std::vector<std::vector<double>>(ng));
    for (size_t is = 0; is < scan.size(); ++is)
        for (int g = 0; g < ng; ++g) {
            Group t = G[g];
            MergeFolded(t, fine, scan[is]);
            Smooth(t, Form("scan%zu_%d", is, g), fixed_order);
            for (int i = 0; i < 23; ++i) Sscan[is][g].push_back(S(t, 0.1 * i));
        }
    // ---- nominal
    for (int g = 0; g < ng; ++g) {
        MergeFolded(G[g], fine, kMaxRelErrNominal);
        Smooth(G[g], Form("nom_%d", g), fixed_order);
        OddTest(G[g]);
        double sT = 0, sTw = 0;
        for (int i = 0; i < nf; ++i) { const double c = 0.5 * (fine[i] + fine[i + 1]); sT += G[g].T[i].s; sTw += G[g].T[i].s * S(G[g], c); }
        G[g].norm = sT / sTw;
    }
    for (int g = 0; g < ng; ++g) {
        const Group& q = G[g];
        double nD = 0; for (auto& b : q.D) nD += Neff(b);
        rep << "\n[" << q.label << "] data Neff " << nD << ", merged points " << q.x.size() << "/" << nf / 2
            << ", order n = " << q.order << " (eta^" << 2 * q.order << "), chi2/ndf = " << q.chi2 << "/" << q.ndf
            << ", p = " << ROOT::Math::chisquared_cdf_c(q.chi2, q.ndf) << "\n  params:";
        for (size_t i = 0; i < q.par.size(); ++i) rep << " a" << i << "=" << q.par[i] << "+-" << q.epar[i];
        rep << "\n  N_g = " << q.norm << ";  odd-part chi2/ndf = " << q.odd_chi2 << "/" << q.odd_ndf
            << " (p = " << ROOT::Math::chisquared_cdf_c(q.odd_chi2, q.odd_ndf) << ")\n  w at |eta| = 0,0.5,1,1.5,2,2.2:";
        for (double e : {0., 0.5, 1., 1.5, 2., 2.2}) rep << " " << q.norm * S(q, e);
        rep << "\n  merged points (|eta| range: r +- er):";
        for (size_t i = 0; i < q.x.size(); ++i)
            rep << " [" << fine[nf / 2 + q.merged[i].first] << "," << fine[nf / 2 + q.merged[i].second] << "): " << q.r[i] << "+-" << q.er[i];
        rep << "\n  min-stat scan, max_|eta| |S(delta)/S(0.05) - 1|:";
        for (size_t is = 0; is < scan.size(); ++is) {
            double mx = 0; for (int i = 0; i < 23; ++i) mx = std::max(mx, std::fabs(Sscan[is][g][i] / Sscan[1][g][i] - 1));
            rep << " delta=" << scan[is] << ": " << mx;
        }
        rep << "\n";
    }
    std::cout << rep.str();

    // ---- output weights
    gSystem->mkdir(Dir().c_str(), kTRUE);
    {
        TFile fo((OutFile(tight_WP).substr(0, OutFile(tight_WP).size() - 5) + tag + ".root").c_str(), "RECREATE");
        for (int g = 0; g < ng; ++g) {
            std::unique_ptr<TF1> f(MakeF(Form("f_weight_g%d", g), G[g].order));
            for (size_t i = 0; i < G[g].par.size(); ++i) f->SetParameter(i, G[g].par[i]);
            f->SetParameter(0, G[g].par[0] + std::log(G[g].norm));   // w = N_g S_g
            f->SetTitle(G[g].label.c_str());
            f->Write();
            // raw (min-stat merged, unsmoothed) ratio x N_g on the SIGNED fine axis -- diagnostic / comparison only
            TH1D hr(Form("h_raw_weight_g%d", g), (G[g].label + ";#eta^{pair};w_{raw}").c_str(), nf, fine.data());
            const int nh = nf / 2; const double sD = Sum(G[g].D), sM = Sum(G[g].M);
            for (auto [i0, i1] : G[g].merged)
                for (int side = 0; side < 2; ++side) {
                    Bin d, m;
                    for (int j = i0; j < i1; ++j) { const int s2 = side ? nh + j : nh - 1 - j;
                        d.s += G[g].D[s2].s; m.s += G[g].M[s2].s; }
                    for (int j = i0; j < i1; ++j) hr.SetBinContent((side ? nh + j : nh - 1 - j) + 1, (d.s / sD) / (m.s / sM) * G[g].norm);
                }
            hr.Write();
        }
        TNamed("pt_groups", Form("pair_pt_coarse_bins, bins >= %d merged; f_weight_g<k>(|truth eta^pair|)", kMergeFromPtBin)).Write();
        TNamed("report", rep.str().c_str()).Write();
        TNamed("status", "PROPOSAL -- not approved, not used by any eps^reco").Write();
    }

    // ---- plots
    const std::string pd = PlotDir(tight_WP);
    gSystem->mkdir(pd.c_str(), kTRUE);
    { std::ofstream(pd + "pair_eta_reweight_report_" + (tight_WP ? "tight" : "medium") + "WP" + tag + ".txt") << rep.str(); }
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
                const double wd = fine[i + 1] - fine[i], c0 = 0.5 * (fine[i] + fine[i + 1]);
                hD->SetBinContent(i + 1, q.D[i].s / sD / wd); hD->SetBinError(i + 1, std::sqrt(q.D[i].s2) / sD / wd);
                hM->SetBinContent(i + 1, q.M[i].s / sM / wd); hM->SetBinError(i + 1, std::sqrt(q.M[i].s2) / sM / wd);
                hMw->SetBinContent(i + 1, q.M[i].s * S(q, c0));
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
            lt.DrawLatex(0.19, 0.84, q.label.c_str()); lt.SetTextSize(0.05);
            auto* leg = new TLegend(0.56, 0.66, 0.95, 0.90); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.05);
            leg->AddEntry(hD, "data, trigger-corrected", "pe");
            leg->AddEntry(hM, "Pythia fullsim, reco #times SF", "l");
            if (after) leg->AddEntry(hMw, "Pythia fullsim #times w", "l");
            leg->Draw(); keep.push_back(leg);
            bot->cd();
            // merged signed points (before) ; same + smoothed curve (after)
            auto* gs = new TGraphErrors();
            const int nh = nf / 2;
            for (auto [i0, i1] : q.merged)
                for (int side = 0; side < 2; ++side) {
                    Bin d, m; double sx = 0;
                    for (int j = i0; j < i1; ++j) { const int s = side ? nh + j : nh - 1 - j;
                        d.s += q.D[s].s; d.s2 += q.D[s].s2; m.s += q.M[s].s; m.s2 += q.M[s].s2;
                        sx += q.M[s].s * 0.5 * (fine[s] + fine[s + 1]); }
                    const double r = (d.s / sD) / (m.s / sM) * q.norm;
                    const int ip = gs->GetN();
                    gs->SetPoint(ip, sx / m.s, r); gs->SetPointError(ip, 0, r * std::sqrt(1. / Neff(d) + 1. / Neff(m)));
                }
            gs->Sort();
            auto* fr = new TH1D(Form("fr%d_%d", g, after), "", nf, fine.data());
            fr->SetMinimum(0.70); fr->SetMaximum(1.40);
            fr->GetXaxis()->SetTitle("#eta^{pair}"); fr->GetXaxis()->SetTitleSize(0.12); fr->GetXaxis()->SetLabelSize(0.10);
            fr->GetXaxis()->SetTitleOffset(1.0);
            fr->GetYaxis()->SetTitle("w = data / MC"); fr->GetYaxis()->SetTitleSize(0.10); fr->GetYaxis()->SetLabelSize(0.09);
            fr->GetYaxis()->SetTitleOffset(0.65); fr->GetYaxis()->SetNdivisions(505);
            fr->Draw("axis"); keep.push_back(fr);
            auto* l1 = new TLine(fine.front(), 1, fine.back(), 1); l1->SetLineStyle(3); l1->Draw(); keep.push_back(l1);
            gs->SetMarkerStyle(20); gs->SetMarkerSize(0.7); gs->Draw("pe same"); keep.push_back(gs);
            if (after) {
                auto* lf = new TLegend(0.74, 0.58, 0.97, 0.80); lf->SetBorderSize(0); lf->SetFillStyle(0); lf->SetTextSize(0.08);
                auto* fw = new TF1(Form("fw%d", g), [&q](double* x, double*) { return q.norm * S(q, x[0]); }, fine.front(), fine.back(), 0);
                fw->SetNpx(400); fw->SetLineColor(kOrange + 7); fw->SetLineWidth(2); fw->Draw("same"); keep.push_back(fw);
                lf->AddEntry(gs, "data / MC", "pe"); lf->AddEntry(fw, "fit", "l"); lf->Draw(); keep.push_back(lf);
                TLatex le; le.SetNDC(); le.SetTextSize(0.085);
                le.SetTextSize(0.075); le.DrawLatex(0.18, 0.86, Form("w = N exp(#Sigma_{i=0}^{%d} a_{i} (#eta^{pair})^{2i}),  #chi^{2}/ndf = %.1f/%d", q.order, q.chi2, q.ndf));
            }
        }
        const std::string out = pd + "pair_eta_reweight_" + (after ? "after" : "before") + "_smoothing_" + (tight_WP ? "tight" : "medium") + "WP" + tag + ".png";
        c.SaveAs(out.c_str());
        for (auto* o : keep) delete o;
    }
    std::cout << "[rw] weights -> " << OutFile(tight_WP) << "\n[rw] plots -> " << pd << "\n";
}
