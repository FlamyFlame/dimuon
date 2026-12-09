// plot_pbpb_dr_signal_region_quantiles.cxx -- DIAGNOSIS (pbpb_overlay_full_efficiencies.md D30 (1)); Pb+Pb port of
// plot_dr_signal_region_quantiles.cxx (pp24_dr_fit_plateau_reach_highpt.md Stage 2, S1).
//
// Which DeltaR range do the Pb+Pb single-b signal-region pairs actually populate, per coarse pair-pT bin? The mu4 eps_dR
// fits only matter where pairs exist, so this sets which part of each fit (enhancement at low DeltaR vs the baseline) the
// cross section uses. Checked for sign, eta^pair (9 signed cells / 5 |eta^pair| bins) and centrality dependence.
//
// Sample: Pb+Pb DATA 2023 + 2024 + 2025 + 2026 combined (the years of the combined crossx / R_AA), HLT_mu4, the
// ntuple-processing output read by the crossx (muon_pairs_pbpb_20YY_single_mu4_mindR_0_02.root; sign2 = OS, sign1 = SS),
// Tight WP (pair_pass_tight), the crossx centrality acceptance (ParamsSet::ctrbins front..back) and EXACTLY the crossx
// signal_cuts of RDFBasedHistFillingPbPb::FillHistogramsCrossx (ParamsSet SignalMinv && SignalPairPt && FiducialGap(m1)
// && FiducialGap(m2) && PairFiducialEta). Raw (unweighted) pair counts. OS cross-check: the crossx-weighted (trigger +
// reco corrected) h3d_crossx_dr_vs_pair_eta_vs_pair_pt_w_signal_cuts_ctr* of each year's nominal crossx output, summed
// over the centrality classes, each year scaled to its own raw signal-region count (so years enter as in the raw sum).
//
// Line: the one-sided 2.5 sigma UPPER-tail quantile q = Q(1 - p), p = 1 - Phi(2.5) = 6.21e-3: distribution-free (exact
// sample quantile of the unbinned DeltaR values). Uncertainty: order-statistic 68 % band, ranks N(1-p) -+ sqrt(N p (1-p)).
//
// Binnings (never retyped): pair pT = ParamsSet::pair_pt_coarse_bins; eta^pair = CommonEffcyConfig::
// pair_eta_proj_ranges_coarse_incl_gap (9 signed cells) and its |eta^pair| fold (5 bins); centrality = ParamsSet::ctrbins.
//
// Outputs: PNGs + txt table in <plots>/pbpb_trigger_efficiency/mc_based/signal_region_dr_window/; the quantile product
// /usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_combined/dr_signal_region_quantiles_pbpb_23_24_25_26_single_mu4_tight.root
// (read by plot_pbpb_dr_fit_applied.cxx).
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/): root -l -b -q 'plot_pbpb_dr_signal_region_quantiles.cxx+'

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

const std::string kDataBase = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
const std::vector<int> kYears = {23, 24, 25, 26};
const std::string kProductDir = kDataBase + "pbpb_combined/";
const std::string kProduct    = kProductDir + "dr_signal_region_quantiles_pbpb_23_24_25_26_single_mu4_tight.root";
const std::string kPlotDir    = kDataBase + "plots/pbpb_trigger_efficiency/mc_based/signal_region_dr_window/";
const double kSigma = 2.5;

std::string InputFile(int y)  { return kDataBase + Form("pbpb_20%d/muon_pairs_pbpb_20%d_single_mu4_mindR_0_02.root", y, y); }
std::string CrossxFile(int y) { return kDataBase + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_no_trg_plots_nominal.root", y, y); }

struct Pair { float pt, eta, dr; int ctr; };
struct Q { double q = -1., lo = -1., hi = -1., qlow = -1.; long n = 0; };

double SampleQuantile(const std::vector<float>& v, double prob)   // type-7, v SORTED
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

void plot_pbpb_dr_signal_region_quantiles()
{
    gStyle->SetOptStat(0);
    const std::string plotbase = kDataBase + "plots/";
    if (kPlotDir.rfind(plotbase, 0) != 0) throw std::runtime_error("plot dir not under the data area");
    gSystem->mkdir(kPlotDir.c_str(), true);
    gSystem->mkdir(kProductDir.c_str(), true);
    const double p = ROOT::Math::normal_cdf_c(kSigma);

    ParamsSet pms;
    CommonEffcyConfig cfg;
    const std::vector<double>& ptb = pms.pair_pt_coarse_bins;
    const int npt = (int)ptb.size() - 1;
    if (npt != ParamsSet::N_COARSE_PAIR_PT_BINS) throw std::runtime_error("pair_pt_coarse_bins size mismatch");
    const auto& eta9 = cfg.pair_eta_proj_ranges_coarse_incl_gap;
    const int neta = (int)eta9.size();
    std::vector<std::pair<float,float>> eta5;
    for (const auto& c : eta9) if (c.second > 0.f) eta5.push_back({std::max(0.f, c.first), c.second});
    const int nabs = (int)eta5.size();
    const std::vector<int>& cb = ParamsSet::ctrbins;
    const int nctr = (int)cb.size() - 1;

    // ---- data: exact crossx selection, Tight, centrality acceptance -------------------------------------------------
    const std::string signal_cuts =
        ParamsSet::SignalMinvCutExpr("minv") + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
        + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
        + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
        + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
    const std::string ctr_acc = "avg_centrality >= " + std::to_string(cb.front()) + " && avg_centrality < " + std::to_string(cb.back());
    std::cout << "signal_cuts: " << signal_cuts << "\ncentrality acceptance: " << ctr_acc << "\n";
    ROOT::EnableImplicitMT();
    std::vector<Pair> pairs[2];   // 0 = OS, 1 = SS
    std::vector<long> nyear[2];
    const char* trees[2] = {"muon_pair_tree_sign2", "muon_pair_tree_sign1"};
    for (int s = 0; s < 2; ++s) for (int y : kYears) {
        ROOT::RDataFrame df(trees[s], InputFile(y));
        auto sel = df.Filter("pair_pass_tight", "tight WP").Filter(ctr_acc, "centrality acceptance").Filter(signal_cuts, "signal_cuts");
        auto vpt = sel.Take<float>("pair_pt"), veta = sel.Take<float>("pair_eta"), vdr = sel.Take<float>("dr");
        auto vc = sel.Take<int>("avg_centrality");
        const size_t n = vpt->size();
        for (size_t i = 0; i < n; ++i) pairs[s].push_back({(*vpt)[i], (*veta)[i], (*vdr)[i], (*vc)[i]});
        nyear[s].push_back((long)n);
        std::cout << "20" << y << " " << trees[s] << ": " << n << " signal-region Tight pairs\n";
    }

    auto ptbin = [&](float pt) { for (int i = 0; i < npt; ++i) if (pt >= ptb[i] && pt < ptb[i + 1]) return i; return -1; };
    auto etabin = [&](float e) { for (int i = 0; i < neta; ++i) if (e >= eta9[i].first && e < eta9[i].second) return i; return -1; };
    auto absbin = [&](float e) { const float a = std::fabs(e); for (int i = 0; i < nabs; ++i) if (a >= eta5[i].first && a < eta5[i].second) return i; return -1; };
    auto ctrbin = [&](int c) { for (int i = 0; i < nctr; ++i) if (c >= cb[i] && c < cb[i + 1]) return i; return -1; };

    std::vector<std::vector<float>> vin[2], v9[2], v5[2], vc[2];
    for (int s = 0; s < 2; ++s) {
        vin[s].assign(npt, {}); v9[s].assign(npt * neta, {}); v5[s].assign(npt * nabs, {}); vc[s].assign(npt * nctr, {});
        for (const auto& q : pairs[s]) {
            const int ip = ptbin(q.pt); if (ip < 0) continue;   // >= 150 GeV: outside the coarse eps_dR grid
            vin[s][ip].push_back(q.dr);
            if (int ie = etabin(q.eta); ie >= 0) v9[s][ip * neta + ie].push_back(q.dr);
            if (int ia = absbin(q.eta); ia >= 0) v5[s][ip * nabs + ia].push_back(q.dr);
            if (int ic = ctrbin(q.ctr); ic >= 0) vc[s][ip * nctr + ic].push_back(q.dr);
        }
    }

    // ---- quantiles + product --------------------------------------------------------------------------------------
    const char* sg[2] = {"os", "ss"};
    const char* sglab[2] = {"opposite sign", "same sign"};
    TFile fout(kProduct.c_str(), "RECREATE");
    std::vector<double> e9edges, e5edges, cedges(cb.begin(), cb.end());
    for (const auto& c : eta9) e9edges.push_back(c.first);
    e9edges.push_back(eta9.back().second);
    for (const auto& c : eta5) e5edges.push_back(c.first);
    e5edges.push_back(eta5.back().second);
    std::vector<Q> qin[2], q9[2], q5[2], qc[2];
    for (int s = 0; s < 2; ++s) { qin[s].assign(npt, Q{}); q9[s].assign(npt * neta, Q{}); q5[s].assign(npt * nabs, Q{}); qc[s].assign(npt * nctr, Q{}); }
    for (int s = 0; s < 2; ++s) {
        TH1D hin(Form("h_q_%s_pt", sg[s]), ";p_{T}^{pair} [GeV];q_{2.5#sigma}(#DeltaR)", npt, ptb.data());
        TH2D h9(Form("h_q_%s_pt_eta9", sg[s]), ";p_{T}^{pair} [GeV];#eta^{pair}", npt, ptb.data(), neta, e9edges.data());
        TH2D h5(Form("h_q_%s_pt_abseta5", sg[s]), ";p_{T}^{pair} [GeV];|#eta^{pair}|", npt, ptb.data(), nabs, e5edges.data());
        TH2D hc(Form("h_q_%s_pt_ctr", sg[s]), ";p_{T}^{pair} [GeV];centrality [%]", npt, ptb.data(), nctr, cedges.data());
        TH1D hnin(Form("h_n_%s_pt", sg[s]), ";p_{T}^{pair} [GeV];pairs", npt, ptb.data());
        TH2D hnc(Form("h_n_%s_pt_ctr", sg[s]), ";p_{T}^{pair} [GeV];centrality [%]", npt, ptb.data(), nctr, cedges.data());
        for (int ip = 0; ip < npt; ++ip) {
            qin[s][ip] = TailQuantile(vin[s][ip], p);
            hin.SetBinContent(ip + 1, qin[s][ip].q); hin.SetBinError(ip + 1, 0.5 * (qin[s][ip].hi - qin[s][ip].lo));
            hnin.SetBinContent(ip + 1, qin[s][ip].n);
            for (int ie = 0; ie < neta; ++ie) {
                const Q& r = q9[s][ip * neta + ie] = TailQuantile(v9[s][ip * neta + ie], p);
                h9.SetBinContent(ip + 1, ie + 1, r.q); h9.SetBinError(ip + 1, ie + 1, 0.5 * (r.hi - r.lo));
            }
            for (int ia = 0; ia < nabs; ++ia) {
                const Q& r = q5[s][ip * nabs + ia] = TailQuantile(v5[s][ip * nabs + ia], p);
                h5.SetBinContent(ip + 1, ia + 1, r.q); h5.SetBinError(ip + 1, ia + 1, 0.5 * (r.hi - r.lo));
            }
            for (int ic = 0; ic < nctr; ++ic) {
                const Q& r = qc[s][ip * nctr + ic] = TailQuantile(vc[s][ip * nctr + ic], p);
                hc.SetBinContent(ip + 1, ic + 1, r.q); hc.SetBinError(ip + 1, ic + 1, 0.5 * (r.hi - r.lo));
                hnc.SetBinContent(ip + 1, ic + 1, r.n);
            }
        }
        hin.Write(); h9.Write(); h5.Write(); hc.Write(); hnin.Write(); hnc.Write();
    }
    std::string inputs;
    for (int y : kYears) inputs += InputFile(y) + " ";
    TNamed("definition", Form("one-sided %.1f sigma upper-tail quantile of DeltaR, p = %.4g; Pb+Pb data 2023-2026 combined, HLT_mu4, "
           "Tight, centrality %s, crossx signal_cuts = %s; raw counts; inputs %s", kSigma, p, ctr_acc.c_str(), signal_cuts.c_str(),
           inputs.c_str())).Write();
    fout.Close();

    // ---- OS crossx-weighted cross-check ----------------------------------------------------------------------------
    std::vector<double> qw(npt, -1.);
    std::vector<TH1D*> hw(npt, nullptr);
    bool have_w = true;
    for (size_t iy = 0; iy < kYears.size() && have_w; ++iy) {
        TFile fx(CrossxFile(kYears[iy]).c_str());
        if (fx.IsZombie()) { have_w = false; break; }
        TH3D* h3 = nullptr;
        double raw = 0.;
        for (int ic = 0; ic < nctr; ++ic) {
            const std::string k = Form("h3d_crossx_dr_vs_pair_eta_vs_pair_pt_w_signal_cuts_ctr%d_%d", cb[ic], cb[ic + 1]);
            auto* h = dynamic_cast<TH3D*>(fx.Get(k.c_str()));
            auto* hcnt = dynamic_cast<TH3D*>(fx.Get((k + "_counts").c_str()));
            if (!h || !hcnt) { have_w = false; break; }
            raw += hcnt->Integral();
            if (!h3) { h3 = (TH3D*)h->Clone(Form("h3w_%d", kYears[iy])); h3->SetDirectory(nullptr); }
            else h3->Add(h);
        }
        if (!have_w) break;
        if (h3->Integral() > 0.) h3->Scale(raw / h3->Integral());   // year enters with its raw count
        for (int ip = 0; ip < npt; ++ip) {
            const int b1 = h3->GetXaxis()->FindFixBin(ptb[ip] + 1e-4), b2 = h3->GetXaxis()->FindFixBin(ptb[ip + 1] - 1e-4);
            if (std::fabs(h3->GetXaxis()->GetBinLowEdge(b1) - ptb[ip]) > 1e-3 || std::fabs(h3->GetXaxis()->GetBinUpEdge(b2) - ptb[ip + 1]) > 1e-3)
                throw std::runtime_error("crossx fine pT axis does not nest in pair_pt_coarse_bins");
            TH1D* pz = h3->ProjectionZ(Form("hwp_%d_%d", kYears[iy], ip), b1, b2, 1, h3->GetNbinsY());
            pz->SetDirectory(nullptr);
            if (!hw[ip]) { hw[ip] = (TH1D*)pz->Clone(Form("hw_%d", ip)); hw[ip]->SetDirectory(nullptr); }
            else hw[ip]->Add(pz);
            delete pz;
        }
        delete h3;
    }
    if (!have_w) { std::cout << "WARNING: crossx h3d missing in some year -- weighted cross-check skipped\n"; for (auto*& h : hw) { delete h; h = nullptr; } }
    else for (int ip = 0; ip < npt; ++ip) qw[ip] = HistTailQuantile(hw[ip], p);

    // ---- table ------------------------------------------------------------------------------------------------------
    std::ofstream tab(kPlotDir + "dr_signal_region_quantiles.txt");
    tab << "# Pb+Pb data 2023-2026, HLT_mu4, Tight, centrality " << ctr_acc << ", crossx signal_cuts, raw pair counts. q = one-sided "
        << kSigma << " sigma upper-tail DeltaR quantile Q(1-p), p = " << p << " (68% order-statistic band [lo,hi]); q_low = Q(p).\n"
        << "# q_w(OS) = same quantile of the crossx-WEIGHTED OS distribution (years scaled to raw counts; binned, linear within bin).\n"
        << "# pairs per year (OS / SS):";
    for (size_t iy = 0; iy < kYears.size(); ++iy) tab << " 20" << kYears[iy] << " " << nyear[0][iy] << " / " << nyear[1][iy] << ";";
    tab << "\n";
    for (int ip = 0; ip < npt; ++ip) {
        tab << "\n== " << Form("%.2f-%.2f GeV", ptb[ip], ptb[ip + 1]) << "\n";
        for (int s = 0; s < 2; ++s) {
            const Q& r = qin[s][ip];
            tab << Form("  %s integrated: N=%7ld  q=%.3f [%.3f,%.3f]  q_low=%.3f", sg[s], r.n, r.q, r.lo, r.hi, r.qlow);
            if (s == 0) tab << Form("   q_w=%.3f", qw[ip]);
            tab << "\n";
        }
        for (int s = 0; s < 2; ++s) {
            tab << "  " << sg[s] << " centrality:";
            for (int ic = 0; ic < nctr; ++ic) { const Q& r = qc[s][ip * nctr + ic]; tab << Form(" %d-%d%% %.3f [%.3f,%.3f](N=%ld)", cb[ic], cb[ic + 1], r.q, r.lo, r.hi, r.n); }
            tab << "\n  " << sg[s] << " 9 eta^pair:";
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
    auto split = [&](TCanvas& c, const std::string& extra) -> TPad* {
        c.cd();
        auto* ph = new TPad(Form("%s_h", c.GetName()), "", 0., 0.955, 1., 1.); ph->Draw(); ph->cd();
        TLatex t; t.SetNDC(); t.SetTextSize(0.36);
        t.DrawLatex(0.005, 0.55, ("Pb+Pb 2023-2026 data, HLT_mu4, Tight muons, 0-80%, signal region" + extra).c_str());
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

    // (a) OS vs SS (+ OS crossx-weighted), eta- and centrality-integrated
    {
        TCanvas c("c_sign", "", 520 * ncol, 450 * nrow + 60);
        TPad* pb = split(c, ", #eta^{pair}-integrated");
        for (int ip = 0; ip < npt; ++ip) {
            pad_frame(pb, ip);
            auto* ho = mkh(vin[0][ip], Form("ho_%d", ip)); auto* hs = mkh(vin[1][ip], Form("hs_%d", ip));
            ho->SetLineColor(kRed + 1); hs->SetLineColor(kBlue + 1); ho->SetLineWidth(2); hs->SetLineWidth(2);
            TH1D* hwn = nullptr;
            if (hw[ip]) {
                // crossx dR axis -> per-0.01 density to share the y axis
                hwn = (TH1D*)hw[ip]->Clone(Form("hwn_%d", ip)); hwn->SetDirectory(nullptr);
                if (hwn->Integral() > 0) hwn->Scale((0.01 / hwn->GetXaxis()->GetBinWidth(1)) / hwn->Integral());
                hwn->SetLineColor(kBlack); hwn->SetLineStyle(2); hwn->SetLineWidth(2);
            }
            const double ym = 1.25 * std::max({ho->GetBinContent(ho->GetMaximumBin()), hs->GetBinContent(hs->GetMaximumBin()),
                                               hwn ? hwn->GetBinContent(hwn->GetMaximumBin()) : 0.});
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

    // (b) 9 signed eta^pair cells, (c) 5 |eta^pair| bins, (d) centrality classes -- per sign
    const int col9[9] = {kViolet + 1, kBlue + 1, kAzure + 7, kCyan + 2, kBlack, kGreen + 2, kOrange + 1, kRed + 1, kMagenta + 1};
    const int col5[5] = {kBlack, kGreen + 2, kAzure + 7, kOrange + 1, kRed + 1};
    const int colc[6] = {kRed + 1, kOrange + 1, kGreen + 2, kAzure + 7, kBlue + 1, kBlack};
    if (nabs > 5 || neta > 9 || nctr > 6) throw std::runtime_error("colour tables too short for the binnings");
    for (int mode = 0; mode < 3; ++mode) for (int s = 0; s < 2; ++s) {
        const int nc = mode == 0 ? neta : (mode == 1 ? nabs : nctr);
        TCanvas c(Form("c_eta_%d_%d", mode, s), "", 520 * ncol, 450 * nrow + 60);
        TPad* pb = split(c, std::string(", ") + sglab[s]);
        for (int ip = 0; ip < npt; ++ip) {
            pad_frame(pb, ip);
            std::vector<TH1D*> hs; double ym = 0.;
            for (int k = 0; k < nc; ++k) {
                const auto& v = mode == 0 ? v9[s][ip * neta + k] : (mode == 1 ? v5[s][ip * nabs + k] : vc[s][ip * nctr + k]);
                auto* h = mkh(v, Form("h%d_%d_%d_%d", mode, s, ip, k));
                h->SetLineColor(mode == 0 ? col9[k] : (mode == 1 ? col5[k] : colc[k])); h->SetLineWidth(2);
                ym = std::max(ym, h->GetBinContent(h->GetMaximumBin())); hs.push_back(h);
            }
            ym *= 1.25;
            TLegend lg(0.50, 0.40, 0.97, 0.87); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(mode == 0 ? 0.033 : 0.040);
            for (int k = 0; k < nc; ++k) {
                hs[k]->SetMaximum(ym); hs[k]->SetMinimum(0.); hs[k]->GetYaxis()->SetTitle("fraction of pairs / 0.01");
                hs[k]->Draw(k ? "hist same" : "hist");
            }
            for (int k = 0; k < nc; ++k) {
                const Q& r = mode == 0 ? q9[s][ip * neta + k] : (mode == 1 ? q5[s][ip * nabs + k] : qc[s][ip * nctr + k]);
                vline(r.q, ym, hs[k]->GetLineColor(), 2);
                const std::string qs = r.n > 0 ? std::string(Form("q = %.2f", r.q)) : std::string("no pairs");
                if (mode == 0)      lg.AddEntry(hs[k], Form("%.1f < #eta^{pair} < %.1f, %s", eta9[k].first, eta9[k].second, qs.c_str()), "l");
                else if (mode == 1) lg.AddEntry(hs[k], Form("%.1f < |#eta^{pair}| < %.1f, %s", eta5[k].first, eta5[k].second, qs.c_str()), "l");
                else                lg.AddEntry(hs[k], Form("%d-%d%%, %s", cb[k], cb[k + 1], qs.c_str()), "l");
            }
            pad_title(ip);
            lg.DrawClone();
        }
        const char* tag = mode == 0 ? "9_paireta_bin" : (mode == 1 ? "5_abspaireta_bin" : "centrality");
        c.SaveAs((kPlotDir + Form("dr_signal_region_%s_%s.png", tag, s == 0 ? "opposite_sign" : "same_sign")).c_str());
    }

    // (e) summary: q vs pair pT -- OS/SS integrated, the 5 |eta^pair| bins and the centrality classes (OS solid, SS open)
    for (int mode = 0; mode < 2; ++mode) {
        TCanvas c(Form("c_sum_%d", mode), "", 1150, 750);
        gPad->SetLogx(); gPad->SetLeftMargin(0.11); gPad->SetRightMargin(0.38);
        TH1D fr(Form("fr_%d", mode), ";p_{T}^{pair} [GeV];q_{2.5#sigma}(#DeltaR)", npt, ptb.data());
        fr.SetMinimum(0.); fr.SetMaximum(1.0); fr.GetXaxis()->SetMoreLogLabels(); fr.Draw("axis");
        TLegend lg(0.63, 0.15, 0.995, 0.90); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.025);
        std::vector<TH1D*> keep;
        const int nk = mode == 0 ? nabs : nctr;
        for (int s = 0; s < 2; ++s) {
            for (int k = -1; k < nk; ++k) {
                auto* h = new TH1D(Form("hsum_%d_%d_%d", mode, s, k), "", npt, ptb.data()); h->SetDirectory(nullptr); keep.push_back(h);
                for (int ip = 0; ip < npt; ++ip) {
                    const Q& r = k < 0 ? qin[s][ip] : (mode == 0 ? q5[s][ip * nabs + k] : qc[s][ip * nctr + k]);
                    if (r.q < 0) continue;
                    h->SetBinContent(ip + 1, r.q); h->SetBinError(ip + 1, 0.5 * (r.hi - r.lo));
                }
                const int col = k < 0 ? kGray + 2 : (mode == 0 ? col5[k] : colc[k]);
                h->SetLineColor(col); h->SetMarkerColor(col); h->SetMarkerStyle(s == 0 ? (k < 0 ? 21 : 20) : (k < 0 ? 25 : 24));
                h->SetMarkerSize(1.1); h->SetLineWidth(2);
                h->Draw("e1 x0 same");
                if (k < 0) lg.AddEntry(h, Form("%s, integrated", sglab[s]), "pe");
                else if (mode == 0) lg.AddEntry(h, Form("%s, %.1f < |#eta^{pair}| < %.1f", sglab[s], eta5[k].first, eta5[k].second), "pe");
                else lg.AddEntry(h, Form("%s, %d-%d%%", sglab[s], cb[k], cb[k + 1]), "pe");
            }
        }
        lg.Draw();
        TLatex t; t.SetNDC(); t.SetTextSize(0.026);
        t.DrawLatex(0.11, 0.94, Form("Pb+Pb 2023-2026 data, HLT_mu4, Tight, 0-80%%, signal region: P(#DeltaR > q) = %.2g (one-sided %.1f#sigma)", p, kSigma));
        c.SaveAs((kPlotDir + (mode == 0 ? "dr_signal_region_quantile_summary_abspaireta.png" : "dr_signal_region_quantile_summary_centrality.png")).c_str());
    }
    std::cout << "product: " << kProduct << "\nplots + table: " << kPlotDir << "\n";
}
