// plot_overlay_full_qa_mu4_centrality_vs_run2.C
//
// DIAGNOSIS / QA plot (exempt from /review-plot): centrality dependence of the single-muon HLT_mu4 efficiency
// (Tight) in the Pythia8+HIJING-overlay Pb+Pb-2024 FULL MC, compared with the centrality factor of the Run 2
// back-to-back dimuon analysis (ATL-COM-PHYS-2021-1094 §3.1.3, Fig. 7; applied in EfficiencyCorrs/TrigEff.C
// GetTriggerEfficiency: 0.950 / 1.000 / 1.021 / 1.029 / 1.037 / 1.041 / 1.045 for 0-10 ... 50-60 / >60 %,
// the SAME factor at every pT and q*eta). Run 2 is DATA-driven (MinBias / HardProbes T&P); Run 3 here is MC.
// Tracking: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md.
//
// QUANTITY. Run 2 shows eps(cent)/eps(0-100 %) averaged over all q*eta intervals, in muon-pT intervals
// 4-5, 5-6, 6-8, 8-20 GeV (Fig. 7 rows). Our "0-100 %" would be the production's b mixture, which is not a
// Pb+Pb centrality distribution, so BOTH curves are normalized to the 10-20 % class instead (the Run 2 factor
// there is 1.000, so the Run 2 curve is unchanged). Run 3: per Run 2 q*eta bin
// (CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap_run2) and pT interval,
//   R = eps(cent) / eps(10-20 %),  eps = Sum w[pass_tight && passmu4] / Sum w[pass_tight]  (reco pT, reco q*eta),
// then the simple average over the q*eta bins (the note's "averaged over all q*eta intervals"),
// error = sqrt(Sum sigma_R^2) / n_q (weighted-binomial sigma per eps, independent classes).
// INPUT = NTP output only: ..._mc_trig_cfgset_b0to12_mupt4_single_muon.root (`muon_tree`; reco pT >= 4.0 GeV in
// pass_tight). ev_centrality = 1 % class from the 2023 FCal edges. "12+" (b = 0) is not in this file (checked).
//
// Usage: root -l -b -q 'plot_overlay_full_qa_mu4_centrality_vs_run2.C+'

#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <ROOT/RDataFrame.hxx>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../RDFBasedHistFilling/CommonEffcyConfig.h"

void plot_overlay_full_qa_mu4_centrality_vs_run2(
    std::string mu4_file = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/"
                           "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_mc_trig_cfgset_b0to12_mupt4_single_muon.root",
    std::string outdir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/trig_eff/")
{
    const std::string kPlotRoot = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
    if (outdir.empty() || outdir.rfind(kPlotRoot, 0) != 0) throw std::runtime_error("outdir must be under " + kPlotRoot);
    if (outdir.back() != '/') outdir += "/";
    gSystem->mkdir(outdir.c_str(), kTRUE);
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetEndErrorSize(0);

    // Run 2 Fig. 7 pT intervals and the applied centrality factor (TrigEff.C GetTriggerEfficiency)
    const std::vector<std::pair<double, double>> pt_int = {{4., 5.}, {5., 6.}, {6., 8.}, {8., 20.}};
    struct CC { int lo, hi; double run2; };
    const std::vector<CC> cents = {{0, 10, 0.950}, {10, 20, 1.000}, {20, 30, 1.021}, {30, 40, 1.029},
                                   {40, 50, 1.037}, {50, 60, 1.041}, {60, 80, 1.045}};
    const int iref = 1;   // 10-20 %
    static const CommonEffcyConfig cfg{};
    const auto& qb = cfg.q_eta_proj_ranges_coarse_incl_gap_run2;
    const int nQ = qb.size(), nP = pt_int.size(), nC = cents.size();

    ROOT::RDataFrame d0("muon_tree", mu4_file);
    if (*d0.Filter("ev_cfg_b == 3").Count() > 0) throw std::runtime_error("input holds \"12+\" muons");
    auto d = d0.Filter("pass_tight").Define("qeta", "charge * eta").Define("w", "(double)ev_weight").Define("w2", "(double)ev_weight * (double)ev_weight");
    // book Sum w, Sum w^2 for den and num per (cent, q, pT interval)
    struct S { ROOT::RDF::RResultPtr<double> W, W2, P, P2; };
    std::vector<std::vector<std::vector<S>>> s(nC, std::vector<std::vector<S>>(nQ, std::vector<S>(nP)));
    for (int ic = 0; ic < nC; ++ic)
        for (int iq = 0; iq < nQ; ++iq)
            for (int ip = 0; ip < nP; ++ip) {
                const std::string cut = Form("ev_centrality >= %d && ev_centrality < %d && qeta >= %f && qeta < %f && pt >= %f && pt < %f",
                                             cents[ic].lo, cents[ic].hi, qb[iq].first, qb[iq].second, pt_int[ip].first, pt_int[ip].second);
                auto dd = d.Filter(cut); auto dn = dd.Filter("passmu4");
                s[ic][iq][ip] = {dd.Sum<double>("w"), dd.Sum<double>("w2"), dn.Sum<double>("w"), dn.Sum<double>("w2")};
            }
    auto eff = [&](int ic, int iq, int ip, double& e, double& se) {
        const double W = *s[ic][iq][ip].W, W2 = *s[ic][iq][ip].W2, P = *s[ic][iq][ip].P, P2 = *s[ic][iq][ip].P2;
        if (W <= 0) return false;
        e = P / W;
        se = std::sqrt(std::max(0.0, (1 - e) * (1 - e) * P2 + e * e * std::max(0.0, W2 - P2))) / W;
        return W * W / W2 >= 10.;   // N_eff mask as in the efficiency macro
    };

    std::ofstream csv(outdir + "mu4_eff_centrality_dependence_vs_run2_tight.csv");
    csv << "pt_lo,pt_hi,cent_lo,cent_hi,run3_ratio_to_10_20,err,n_qeta_used,run2_factor\n";
    TCanvas c("c", "", 1400, 1100);
    c.Divide(2, 2, 0.001, 0.001);
    std::vector<TObject*> keep;
    for (int ip = 0; ip < nP; ++ip) {
        c.cd(ip + 1); gPad->SetTicks(1, 1); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12); gPad->SetRightMargin(0.03);
        auto* fr = new TH1D(Form("fr%d", ip), "", 1, 0, 80); keep.push_back(fr);
        fr->SetMinimum(0.80); fr->SetMaximum(1.30);
        fr->GetXaxis()->SetTitle("Centrality [%]"); fr->GetYaxis()->SetTitle("#varepsilon_{mu4}(cent) / #varepsilon_{mu4}(10-20%)");
        fr->GetXaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleOffset(1.35);
        fr->Draw("AXIS");
        auto* l1 = new TLine(0, 1, 80, 1); l1->SetLineStyle(3); l1->Draw(); keep.push_back(l1);
        auto* g3 = new TGraphErrors(); auto* h2 = new TH1D(Form("r2_%d", ip), "", nC, 0, 1); keep.push_back(g3); keep.push_back(h2);
        std::vector<double> edges; for (auto& cc : cents) edges.push_back(cc.lo); edges.push_back(cents.back().hi);
        h2->SetBins(nC, edges.data());
        for (int ic = 0; ic < nC; ++ic) {
            h2->SetBinContent(ic + 1, cents[ic].run2 / cents[iref].run2);
            double sumr = 0, sumv = 0; int n = 0;
            for (int iq = 0; iq < nQ; ++iq) {
                double e, se, er, ser;
                if (!eff(ic, iq, ip, e, se) || !eff(iref, iq, ip, er, ser) || er <= 0) continue;
                const double r = e / er;
                sumr += r; sumv += r * r * (std::pow(se / std::max(e, 1e-9), 2) + std::pow(ser / er, 2)); ++n;
            }
            if (n == 0) continue;
            const double R = sumr / n, sR = std::sqrt(sumv) / n;
            const int k = g3->GetN();
            g3->SetPoint(k, 0.5 * (cents[ic].lo + cents[ic].hi), R);
            g3->SetPointError(k, 0.5 * (cents[ic].hi - cents[ic].lo), sR);
            csv << pt_int[ip].first << "," << pt_int[ip].second << "," << cents[ic].lo << "," << cents[ic].hi << ","
                << R << "," << sR << "," << n << "," << cents[ic].run2 / cents[iref].run2 << "\n";
        }
        h2->SetLineColor(kRed + 1); h2->SetLineWidth(2); h2->Draw("hist same");
        g3->SetMarkerStyle(20); g3->SetMarkerSize(1.1); g3->SetMarkerColor(kBlack); g3->SetLineColor(kBlack); g3->Draw("P same");
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045);
        t.DrawLatex(0.17, 0.85, Form("%.0f < #it{p}_{T} < %.0f GeV, Tight muons", pt_int[ip].first, pt_int[ip].second));
        if (ip == nP - 1) {   // 8-20 GeV panel: its lower part is empty
            auto* lg = new TLegend(0.22, 0.14, 0.90, 0.30); keep.push_back(lg);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.040);
            lg->AddEntry(g3, "Run 3 Pythia8+HIJING MC, q#eta average", "pe");
            lg->AddEntry(h2, "Run 2 data, applied factor", "l");
            lg->Draw();
        }
    }
    c.SaveAs((outdir + "mu4_eff_centrality_dependence_vs_run2_tight.png").c_str());
    for (auto* o : keep) delete o;
}
