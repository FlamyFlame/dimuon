// plot_dr_signal_region_quantiles.cxx -- DIAGNOSIS (pp24_dr_fit_plateau_reach_highpt.md Stage 2, S1).
//
// Which DeltaR range does the single-b signal region actually populate, per coarse pair-pT bin? The 2mu4
// eps_dR fit only matters where pairs exist, so this sets which part of each fit (turn-on vs plateau) is relevant.
//
// Sample: pp24 DATA, 2mu4, the ntuple-processing output read by the crossx (muon_pairs_pp_2024_2mu4_mindR_0_02.root,
// sign2 = OS, sign1 = SS), Tight WP (pair_pass_tight) and EXACTLY the crossx signal_cuts of
// RDFBasedHistFillingPP::FillHistogramsCrossx (ParamsSet SignalMinv && SignalPairPt && FiducialGap(m1) && FiducialGap(m2)
// && PairFiducialEta). Raw (unweighted) pair counts. OS cross-check: the crossx-weighted (trigger + reco corrected)
// h3d_crossx_dr_vs_pair_eta_vs_pair_pt_w_signal_cuts of the nominal pp24 crossx output.
//
// Line: the one-sided 2.5 sigma UPPER-tail quantile q = Q(1 - p), p = 1 - Phi(2.5) = 6.21e-3: distribution-free
// (exact sample quantile of the unbinned DeltaR values; no Gaussian assumption). Uncertainty: order-statistic 68 % band,
// ranks N(1-p) -+ sqrt(N p (1-p)). The lower-tail quantile Q(p) is reported in the table (not drawn).
//
// Binnings (never retyped): pair pT = ParamsSet::pair_pt_coarse_bins; eta^pair = CommonEffcyConfig::
// pair_eta_proj_ranges_coarse_incl_gap (9 signed cells) and its |eta^pair| fold (5 bins: positive-side edges, the
// central cell folded to [0, 0.5)).
//
// Outputs: PNGs in <plots>/pp_trigger_efficiency/mc_based/step3_dr_fit/signal_region_dr_window/, the quantile product
// /usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/dr_signal_region_quantiles_pp_2024_2mu4_tight.root (read by
// plot_dr_fit_applied.cxx) and a txt table.
//
// Usage: root -l -b -q 'plot_dr_signal_region_quantiles.cxx+'

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Math/ProbFuncMathCore.h>
#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"

namespace {

const std::string kDataDir  = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/";
const std::string kInput    = kDataDir + "muon_pairs_pp_2024_2mu4_mindR_0_02.root";
const std::string kCrossx   = kDataDir + "histograms_real_pairs_pp_2024_2mu4_nominal.root";
const std::string kProduct  = kDataDir + "dr_signal_region_quantiles_pp_2024_2mu4_tight.root";
const std::string kPlotDir  = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based/"
                              "step3_dr_fit/signal_region_dr_window/";
const double kSigma = 2.5;

struct Pair { float pt, eta, dr; };
struct Q { double q = -1., lo = -1., hi = -1., qlow = -1.; long n = 0; };

// Exact sample quantile (type-7 linear interpolation) of a SORTED vector.
double SampleQuantile(const std::vector<float>& v, double prob)
{
    if (v.empty()) return -1.;
    const double h = (v.size() - 1) * prob;
    const size_t i = (size_t)std::floor(h);
    if (i + 1 >= v.size()) return v.back();
    return v[i] + (h - i) * (v[i + 1] - v[i]);
}

Q TailQuantile(std::vector<float> v, double p)
{
    Q r; r.n = (long)v.size();
    if (v.empty()) return r;
    std::sort(v.begin(), v.end());
    r.q = SampleQuantile(v, 1. - p);
    r.qlow = SampleQuantile(v, p);
    const double N = v.size(), s = std::sqrt(N * p * (1. - p));
    auto at = [&](double rank) { rank = std::clamp(rank, 0., N - 1.); return (double)v[(size_t)std::lround(rank)]; };
    r.lo = at(N * (1. - p) - 1. - s);
    r.hi = at(N * (1. - p) - 1. + s);
    return r;
}

// Upper-tail quantile of a binned distribution (linear within the crossing bin) -- the weighted OS cross-check.
double HistTailQuantile(const TH1D* h, double p)
{
    const double tot = h->Integral(1, h->GetNbinsX());
    if (tot <= 0.) return -1.;
    double cum = 0.;
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
        const double c = h->GetBinContent(i);
        if (cum + c >= (1. - p) * tot) {
            const double f = c > 0. ? ((1. - p) * tot - cum) / c : 0.;
            return h->GetXaxis()->GetBinLowEdge(i) + f * h->GetXaxis()->GetBinWidth(i);
        }
        cum += c;
    }
    return h->GetXaxis()->GetXmax();
}

std::string PtLab(double lo, double hi) { return Form("%.1f < p_{T}^{pair} < %.1f GeV", lo, hi); }

}  // namespace

void plot_dr_signal_region_quantiles()
{
    gStyle->SetOptStat(0);
    gSystem->mkdir(kPlotDir.c_str(), true);
    const double p = ROOT::Math::normal_cdf_c(kSigma);

    ParamsSet pms;
    CommonEffcyConfig cfg;
    const std::vector<double>& ptb = pms.pair_pt_coarse_bins;
    const int npt = (int)ptb.size() - 1;
    if (npt != ParamsSet::N_COARSE_PAIR_PT_BINS) throw std::runtime_error("pair_pt_coarse_bins size mismatch");
    const auto& eta9 = cfg.pair_eta_proj_ranges_coarse_incl_gap;
    const int neta = (int)eta9.size();
    // |eta^pair| fold: positive-side cells; the central cell (-a, a) folds to [0, a).
    std::vector<std::pair<float,float>> eta5;
    for (const auto& c : eta9) if (c.second > 0.f) eta5.push_back({std::max(0.f, c.first), c.second});
    const int nabs = (int)eta5.size();

    // ---- data: exact crossx signal selection, Tight -----------------------------------------------------------------
    const std::string signal_cuts =
        ParamsSet::SignalMinvCutExpr("minv") + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
        + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
        + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
        + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
    std::cout << "signal_cuts: " << signal_cuts << "\n";
    ROOT::EnableImplicitMT();
    std::vector<Pair> pairs[2];   // 0 = OS, 1 = SS
    const char* trees[2] = {"muon_pair_tree_sign2", "muon_pair_tree_sign1"};
    for (int s = 0; s < 2; ++s) {
        ROOT::RDataFrame df(trees[s], kInput);
        auto sel = df.Filter("pair_pass_tight", "tight WP").Filter(signal_cuts, "signal_cuts");
        auto vpt = sel.Take<float>("pair_pt"), veta = sel.Take<float>("pair_eta"), vdr = sel.Take<float>("dr");
        const size_t n = vpt->size();
        for (size_t i = 0; i < n; ++i) pairs[s].push_back({(*vpt)[i], (*veta)[i], (*vdr)[i]});
        std::cout << trees[s] << ": " << n << " signal-region Tight pairs\n";
    }

    auto ptbin = [&](float pt) { for (int i = 0; i < npt; ++i) if (pt >= ptb[i] && pt < ptb[i + 1]) return i; return -1; };
    auto etabin = [&](float e) { for (int i = 0; i < neta; ++i) if (e >= eta9[i].first && e < eta9[i].second) return i; return -1; };
    auto absbin = [&](float e) { const float a = std::fabs(e); for (int i = 0; i < nabs; ++i) if (a >= eta5[i].first && a < eta5[i].second) return i; return -1; };

    // dr values per (sign, pT) / (sign, pT, eta9) / (sign, pT, |eta|)
    std::vector<std::vector<float>> vin[2], v9[2], v5[2];
    for (int s = 0; s < 2; ++s) {
        vin[s].assign(npt, {}); v9[s].assign(npt * neta, {}); v5[s].assign(npt * nabs, {});
        for (const auto& q : pairs[s]) {
            const int ip = ptbin(q.pt); if (ip < 0) continue;   // > 150 GeV: outside the eps_dR application range
            vin[s][ip].push_back(q.dr);
            if (int ie = etabin(q.eta); ie >= 0) v9[s][ip * neta + ie].push_back(q.dr);
            if (int ia = absbin(q.eta); ia >= 0) v5[s][ip * nabs + ia].push_back(q.dr);
        }
    }

    // ---- quantiles + product --------------------------------------------------------------------------------------
    const char* sg[2] = {"os", "ss"};
    const char* sglab[2] = {"opposite sign", "same sign"};
    TFile fout(kProduct.c_str(), "RECREATE");
    std::vector<double> e9edges, e5edges;
    for (const auto& c : eta9) e9edges.push_back(c.first);
    e9edges.push_back(eta9.back().second);
    for (const auto& c : eta5) e5edges.push_back(c.first);
    e5edges.push_back(eta5.back().second);
    std::vector<Q> qin[2], q9[2], q5[2];   // sized from the binnings, never fixed
    for (int s = 0; s < 2; ++s) { qin[s].assign(npt, Q{}); q9[s].assign(npt * neta, Q{}); q5[s].assign(npt * nabs, Q{}); }
    for (int s = 0; s < 2; ++s) {
        TH1D hin(Form("h_q_%s_pt", sg[s]), ";p_{T}^{pair} [GeV];q_{2.5#sigma}(#DeltaR)", npt, ptb.data());
        TH2D h9(Form("h_q_%s_pt_eta9", sg[s]), ";p_{T}^{pair} [GeV];#eta^{pair}", npt, ptb.data(), neta, e9edges.data());
        TH2D h5(Form("h_q_%s_pt_abseta5", sg[s]), ";p_{T}^{pair} [GeV];|#eta^{pair}|", npt, ptb.data(), nabs, e5edges.data());
        TH1D hnin(Form("h_n_%s_pt", sg[s]), ";p_{T}^{pair} [GeV];pairs", npt, ptb.data());
        TH2D hn9(Form("h_n_%s_pt_eta9", sg[s]), ";p_{T}^{pair} [GeV];#eta^{pair}", npt, ptb.data(), neta, e9edges.data());
        for (int ip = 0; ip < npt; ++ip) {
            qin[s][ip] = TailQuantile(vin[s][ip], p);
            hin.SetBinContent(ip + 1, qin[s][ip].q); hin.SetBinError(ip + 1, 0.5 * (qin[s][ip].hi - qin[s][ip].lo));
            hnin.SetBinContent(ip + 1, qin[s][ip].n);
            for (int ie = 0; ie < neta; ++ie) {
                q9[s][ip * neta + ie] = TailQuantile(v9[s][ip * neta + ie], p);
                const Q& r = q9[s][ip * neta + ie];
                h9.SetBinContent(ip + 1, ie + 1, r.q); h9.SetBinError(ip + 1, ie + 1, 0.5 * (r.hi - r.lo));
                hn9.SetBinContent(ip + 1, ie + 1, r.n);
            }
            for (int ia = 0; ia < nabs; ++ia) {
                q5[s][ip * nabs + ia] = TailQuantile(v5[s][ip * nabs + ia], p);
                const Q& r = q5[s][ip * nabs + ia];
                h5.SetBinContent(ip + 1, ia + 1, r.q); h5.SetBinError(ip + 1, ia + 1, 0.5 * (r.hi - r.lo));
            }
        }
        hin.Write(); h9.Write(); h5.Write(); hnin.Write(); hn9.Write();
    }
    TNamed(" definition", Form("one-sided %.1f sigma upper-tail quantile of DeltaR, p = %.4g; pp24 data 2mu4 Tight, crossx "
           "signal_cuts = %s; raw counts; input %s", kSigma, p, signal_cuts.c_str(), kInput.c_str())).Write("definition");
    fout.Close();

    // ---- OS crossx-weighted cross-check (pT x eta x dR, fine axes nested in the coarse cells) -------------------------
    std::vector<double> qw(npt, -1.);
    std::vector<TH1D*> hw(npt, nullptr);
    {
        TFile fx(kCrossx.c_str());
        auto* h3 = fx.IsZombie() ? nullptr : dynamic_cast<TH3D*>(fx.Get("h3d_crossx_dr_vs_pair_eta_vs_pair_pt_w_signal_cuts"));
        if (h3) {
            for (int ip = 0; ip < npt; ++ip) {
                const int b1 = h3->GetXaxis()->FindFixBin(ptb[ip] + 1e-4), b2 = h3->GetXaxis()->FindFixBin(ptb[ip + 1] - 1e-4);
                if (std::fabs(h3->GetXaxis()->GetBinLowEdge(b1) - ptb[ip]) > 1e-3
                    || std::fabs(h3->GetXaxis()->GetBinUpEdge(b2) - ptb[ip + 1]) > 1e-3)
                    throw std::runtime_error("crossx fine pT axis does not nest in pair_pt_coarse_bins");
                hw[ip] = h3->ProjectionZ(Form("hw_%d", ip), b1, b2, 1, h3->GetNbinsY());
                hw[ip]->SetDirectory(nullptr);
                qw[ip] = HistTailQuantile(hw[ip], p);
            }
        } else std::cout << "WARNING: no crossx h3d in " << kCrossx << " -- weighted cross-check skipped\n";
    }

    // ---- table ------------------------------------------------------------------------------------------------------
    std::ofstream tab(kPlotDir + "dr_signal_region_quantiles.txt");
    tab << "# pp24 data, 2mu4, Tight, crossx signal_cuts, raw pair counts. q = one-sided " << kSigma
        << " sigma upper-tail DeltaR quantile Q(1-p), p = " << p << " (68% order-statistic band [lo,hi]); q_low = Q(p).\n"
        << "# q_w(OS) = same quantile of the crossx-WEIGHTED OS distribution (0.02 DeltaR bins, linear within bin).\n";
    for (int ip = 0; ip < npt; ++ip) {
        tab << "\n== " << Form("%.2f-%.2f GeV", ptb[ip], ptb[ip + 1]) << "\n";
        for (int s = 0; s < 2; ++s) {
            const Q& r = qin[s][ip];
            tab << Form("  %s eta-integrated: N=%7ld  q=%.3f [%.3f,%.3f]  q_low=%.3f", sg[s], r.n, r.q, r.lo, r.hi, r.qlow);
            if (s == 0) tab << Form("   q_w=%.3f", qw[ip]);
            tab << "\n";
        }
        for (int s = 0; s < 2; ++s) {
            tab << "  " << sg[s] << " 9 eta^pair:";
            for (int ie = 0; ie < neta; ++ie) { const Q& r = q9[s][ip * neta + ie]; tab << Form(" [%.1f,%.1f) %.3f(N=%ld)", eta9[ie].first, eta9[ie].second, r.q, r.n); }
            tab << "\n  " << sg[s] << " 5 |eta^pair|:";
            for (int ia = 0; ia < nabs; ++ia) { const Q& r = q5[s][ip * nabs + ia]; tab << Form(" [%.1f,%.1f) %.3f(N=%ld)", eta5[ia].first, eta5[ia].second, r.q, r.n); }
            tab << "\n";
        }
    }
    tab.close();

    // ---- plots ------------------------------------------------------------------------------------------------------
    const int ncol = (int)std::ceil(std::sqrt((double)npt)), nrow = (npt + ncol - 1) / ncol;
    const double drmax = 1.0; const int ndr = 100;
    auto mkh = [&](const std::vector<float>& v, const char* nm) {
        auto* h = new TH1D(nm, ";#DeltaR(#mu_{1},#mu_{2});normalized pairs", ndr, 0., drmax);
        h->SetDirectory(nullptr);
        for (float x : v) h->Fill(x);
        if (h->Integral() > 0) h->Scale(1. / h->Integral());
        return h;
    };
    // header strip on top (its own pad), the panel grid below it
    auto split = [&](TCanvas& c, const std::string& extra) -> TPad* {
        c.cd();
        auto* ph = new TPad(Form("%s_h", c.GetName()), "", 0., 0.955, 1., 1.); ph->Draw(); ph->cd();
        TLatex t; t.SetNDC(); t.SetTextSize(0.36);
        t.DrawLatex(0.005, 0.55, ("pp 2024 data, 2mu4, Tight muons, signal region" + extra).c_str());
        t.DrawLatex(0.005, 0.10, Form("dashed: one-sided %.1f#sigma upper-tail quantile q, P(#DeltaR > q) = %.2g;"
                                      "  for N < 1/P (= %.0f pairs) q is the largest #DeltaR", kSigma, p, 1. / p));
        c.cd();
        auto* pb = new TPad(Form("%s_b", c.GetName()), "", 0., 0., 1., 0.955); pb->Draw();
        pb->Divide(ncol, nrow, 0.002, 0.002);
        return pb;
    };
    auto vline = [&](double x, double ymax, int col, int sty) {
        if (x < 0.) return;
        TLine l; l.SetLineColor(col); l.SetLineStyle(sty); l.SetLineWidth(2); l.DrawLine(x, 0., x, ymax);
    };
    auto pad_frame = [&](TPad* c, int ip) {
        c->cd(ip + 1);
        gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.12); gPad->SetRightMargin(0.04);
    };
    auto pad_title = [&](int ip) {
        TLatex t; t.SetNDC(); t.SetTextSize(0.055);
        t.DrawLatex(0.15, 0.91, PtLab(ptb[ip], ptb[ip + 1]).c_str());
    };

    // (a) OS vs SS (+ OS crossx-weighted), eta-integrated
    {
        TCanvas c("c_sign", "", 520 * ncol, 450 * nrow + 60);
        TPad* pb = split(c, ", #eta^{pair}-integrated");
        for (int ip = 0; ip < npt; ++ip) {
            pad_frame(pb, ip);
            auto* ho = mkh(vin[0][ip], Form("ho_%d", ip)); auto* hs = mkh(vin[1][ip], Form("hs_%d", ip));
            ho->SetLineColor(kRed + 1); hs->SetLineColor(kBlue + 1); ho->SetLineWidth(2); hs->SetLineWidth(2);
            TH1D* hwn = nullptr;
            if (hw[ip]) {   // 0.02 bins -> per-0.01 density to share the y axis
                hwn = (TH1D*)hw[ip]->Clone(Form("hwn_%d", ip)); hwn->SetDirectory(nullptr);
                if (hwn->Integral() > 0) hwn->Scale(0.5 / hwn->Integral());
                hwn->SetLineColor(kBlack); hwn->SetLineStyle(2); hwn->SetLineWidth(2);
            }
            const double ym = 1.25 * std::max({ho->GetMaximum(), hs->GetMaximum(), hwn ? hwn->GetMaximum() : 0.});
            ho->SetMaximum(ym); ho->SetMinimum(0.);
            ho->GetYaxis()->SetTitle("fraction of pairs / 0.01");
            ho->Draw("hist"); hs->Draw("hist same"); if (hwn) hwn->Draw("hist same");
            vline(qin[0][ip].q, ym, kRed + 1, 2); vline(qin[1][ip].q, ym, kBlue + 1, 2);
            if (qw[ip] > 0) vline(qw[ip], ym, kBlack, 3);
            pad_title(ip);
            TLegend lg(0.38, 0.60, 0.97, 0.86); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.040);
            lg.AddEntry(ho, Form("opposite sign, q = %.2f", qin[0][ip].q), "l");
            lg.AddEntry(hs, Form("same sign, q = %.2f", qin[1][ip].q), "l");
            if (hwn) lg.AddEntry(hwn, Form("opposite sign, corrected, q = %.2f", qw[ip]), "l");
            lg.DrawClone();
        }
        c.SaveAs((kPlotDir + "dr_signal_region_os_vs_ss.png").c_str());
    }

    // (b) 9 signed eta^pair cells and (c) 5 |eta^pair| bins, per sign
    const int col9[9] = {kViolet + 1, kBlue + 1, kAzure + 7, kCyan + 2, kBlack, kGreen + 2, kOrange + 1, kRed + 1, kMagenta + 1};
    const int col5[5] = {kBlack, kGreen + 2, kAzure + 7, kOrange + 1, kRed + 1};
    for (int mode = 0; mode < 2; ++mode) for (int s = 0; s < 2; ++s) {
        const int nc = mode == 0 ? neta : nabs;
        TCanvas c(Form("c_eta_%d_%d", mode, s), "", 520 * ncol, 450 * nrow + 60);
        TPad* pb = split(c, std::string(", ") + sglab[s]);
        for (int ip = 0; ip < npt; ++ip) {
            pad_frame(pb, ip);
            std::vector<TH1D*> hs; double ym = 0.;
            for (int k = 0; k < nc; ++k) {
                const auto& v = mode == 0 ? v9[s][ip * neta + k] : v5[s][ip * nabs + k];
                auto* h = mkh(v, Form("h%d_%d_%d_%d", mode, s, ip, k));
                h->SetLineColor(mode == 0 ? col9[k] : col5[k]); h->SetLineWidth(2);
                ym = std::max(ym, h->GetMaximum()); hs.push_back(h);
            }
            ym *= 1.25;
            TLegend lg(0.52, 0.40, 0.97, 0.87); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(mode == 0 ? 0.033 : 0.040);
            for (int k = 0; k < nc; ++k) {
                hs[k]->SetMaximum(ym); hs[k]->SetMinimum(0.); hs[k]->GetYaxis()->SetTitle("fraction of pairs / 0.01");
                hs[k]->Draw(k ? "hist same" : "hist");
            }
            for (int k = 0; k < nc; ++k) {
                const Q& r = mode == 0 ? q9[s][ip * neta + k] : q5[s][ip * nabs + k];
                vline(r.q, ym, hs[k]->GetLineColor(), 2);
                const auto& cell = mode == 0 ? eta9[k] : eta5[k];
                lg.AddEntry(hs[k], mode == 0 ? Form("%.1f < #eta^{pair} < %.1f, q = %.2f", cell.first, cell.second, r.q)
                                             : Form("%.1f < |#eta^{pair}| < %.1f, q = %.2f", cell.first, cell.second, r.q), "l");
            }
            pad_title(ip);
            lg.DrawClone();
        }
        c.SaveAs((kPlotDir + Form("dr_signal_region_%s_%s.png", mode == 0 ? "9_paireta_bin" : "5_abspaireta_bin", sglab[s][0] == 'o' ? "opposite_sign" : "same_sign")).c_str());
    }

    // (d) summary: q vs pair pT -- OS/SS eta-integrated and the 5 |eta^pair| bins (OS solid, SS open)
    {
        TCanvas c("c_sum", "", 1150, 750);
        gPad->SetLogx(); gPad->SetLeftMargin(0.11); gPad->SetRightMargin(0.38);
        TH1D fr("fr", ";p_{T}^{pair} [GeV];q_{2.5#sigma}(#DeltaR)", npt, ptb.data());
        fr.SetMinimum(0.); fr.SetMaximum(1.0); fr.GetXaxis()->SetMoreLogLabels(); fr.Draw("axis");
        TLegend lg(0.63, 0.15, 0.995, 0.90); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.025);
        std::vector<TH1D*> keep;
        for (int s = 0; s < 2; ++s) {
            for (int k = -1; k < nabs; ++k) {
                auto* h = new TH1D(Form("hsum_%d_%d", s, k), "", npt, ptb.data()); h->SetDirectory(nullptr); keep.push_back(h);
                for (int ip = 0; ip < npt; ++ip) {
                    const Q& r = k < 0 ? qin[s][ip] : q5[s][ip * nabs + k];
                    if (r.q < 0) continue;
                    h->SetBinContent(ip + 1, r.q); h->SetBinError(ip + 1, 0.5 * (r.hi - r.lo));
                }
                const int col = k < 0 ? kGray + 2 : col5[k];
                h->SetLineColor(col); h->SetMarkerColor(col); h->SetMarkerStyle(s == 0 ? (k < 0 ? 21 : 20) : (k < 0 ? 25 : 24));
                h->SetMarkerSize(1.1); h->SetLineWidth(2);
                h->Draw("e1 x0 same");
                lg.AddEntry(h, k < 0 ? Form("%s, #eta^{pair}-integrated", sglab[s])
                                     : Form("%s, %.1f < |#eta^{pair}| < %.1f", sglab[s], eta5[k].first, eta5[k].second), "pe");
            }
        }
        lg.Draw();
        TLatex t; t.SetNDC(); t.SetTextSize(0.026);
        t.DrawLatex(0.11, 0.94, Form("pp 2024 data, 2mu4, Tight, signal region: P(#DeltaR > q) = %.2g (one-sided %.1f#sigma)", p, kSigma));
        c.SaveAs((kPlotDir + "dr_signal_region_quantile_summary.png").c_str());
    }
    std::cout << "product: " << kProduct << "\nplots + table: " << kPlotDir << "\n";
}
