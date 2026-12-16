// plot_overlay_full_qa_mu4_centrality_vs_run2.C
//
// DIAGNOSIS / QA plot (exempt from /review-plot): centrality dependence of the single-muon HLT_mu4 efficiency
// (Tight) in the Pythia8+HIJING-overlay Pb+Pb-2024 FULL MC, compared with the Run 2 back-to-back dimuon analysis
// (ATL-COM-PHYS-2021-1094 §3.1.3, Fig. 7). Run 2 is DATA-driven (MinBias / HardProbes T&P); Run 3 here is MC.
// Tracking: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md.
//
// RUN 2 = the ACTUAL Fig. 7 efficiencies, read from the canvas macros the figure was made with
// (EfficiencyCorrs/EffFiles/PbPb_Mu4Effcy_Run2_CentrDep/can_eff_centdep_Mu4_RefAll<pTlo>_<pThi>_MuonSelectionCut1.C,
// one per pT interval 4-5/5-6/6-8/8-20 GeV): the black histogram of pad 2 (eps vs centrality, 7 classes
// 0-10/10-20/20-30/30-40/40-60/60-80/80-100 %, q*eta-integrated "RefAll", Tight) is parsed as text. It differs per
// pT interval. The dashed curves in pad 3 (the applied centrality-integrated factor and its +-3 % band) are NOT
// used: they are not what Run 2 measured, and are not used for the analysis. Cross-check in code: pad 3 (relative
// change = eps/eps(0-100 %)) must equal pad 2 / pad2[10-20 %] * pad3[10-20 %].
//
// QUANTITY. Both curves are eps(cent)/eps(10-20 %) (Run 2 Fig. 7 uses the 0-100 % reference, which our MC lacks:
// its "0-100 %" would be the production's b mixture, not a Pb+Pb centrality distribution). Run 2 error =
// ratio * sqrt((s_i/e_i)^2 + (s_ref/e_ref)^2) (independent classes; the 10-20 % point is 1 by definition, error 0).
// Run 3: per Run 2 q*eta bin (CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap_run2) and pT interval,
//   R = eps(cent) / eps(10-20 %),  eps = Sum w[pass_tight && passmu4] / Sum w[pass_tight]  (reco pT, reco q*eta),
// then the simple average over the q*eta bins (Run 2 is integrated over q*eta, not averaged),
// error = sqrt(Sum sigma_R^2) / n_q (weighted-binomial sigma per eps, independent classes).
// INPUT = NTP output only: ..._mc_trig_cfgset_b0to12p_mupt4_single_muon.root (`muon_tree`; reco pT >= 4.0 GeV in
// pass_tight). ev_centrality = occupancy class (D26). Config set b0to12p incl. b > 12 fm (2026-12-16).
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
#include "../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../RDFBasedHistFilling/CommonEffcyConfig.h"

// Run 2 Fig. 7 efficiency of one pT interval, parsed from the canvas macro text.
struct Run2Pt { std::vector<double> edges, e, se, rel; double ptlo = -1, pthi = -1; };
static Run2Pt ReadRun2CentDep(const std::string& path)
{
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open Run 2 file " + path);
    struct H { std::string yt; std::vector<double> edges; std::map<int, double> c, e; };
    std::map<std::string, H> hs; std::vector<std::string> order;
    std::vector<double> last_edges; std::string line, cur; Run2Pt out;
    auto num_after = [](const std::string& l, const std::string& key, int& b, double& v) {
        const auto p = l.find(key); if (p == std::string::npos) return false;
        return std::sscanf(l.c_str() + p + key.size(), "%d,%lf", &b, &v) == 2;
    };
    while (std::getline(f, line)) {
        if (line.find("Double_t xAxis") != std::string::npos) {
            last_edges.clear(); const auto p = line.find('{'); std::stringstream ss(line.substr(p + 1, line.find('}') - p - 1));
            std::string tok; while (std::getline(ss, tok, ',')) last_edges.push_back(std::stod(tok));
        }
        if (line.find("TProfile *") != std::string::npos) cur.clear();
        if (const auto p = line.find("TH1D *"); p != std::string::npos) {
            cur = line.substr(p + 6, line.find(" =", p) - p - 6); hs[cur].edges = last_edges; order.push_back(cur);
        }
        if (cur.empty()) continue;
        int b; double v;
        if (num_after(line, cur + "->SetBinContent(", b, v)) hs[cur].c[b] = v;
        if (num_after(line, cur + "->SetBinError(", b, v)) hs[cur].e[b] = v;
        if (const auto p = line.find(cur + "->GetYaxis()->SetTitle(\""); p != std::string::npos) {
            const auto q0 = line.find('"', p) + 1; hs[cur].yt = line.substr(q0, line.find('"', q0) - q0);
        }
        if (const auto p = line.find("Mu4, #it{p}_{T}#in("); p != std::string::npos)
            std::sscanf(line.c_str() + p + 19, "%lf,%lf", &out.ptlo, &out.pthi);
    }
    const H *eff = nullptr, *rel = nullptr;   // eps(cent) hist; data "Relative change" hist (the one with errors)
    for (auto& n : order) {
        if (hs[n].yt == "Efficiency" && !eff) eff = &hs[n];
        if (hs[n].yt == "Relative change" && !hs[n].e.empty() && !rel) rel = &hs[n];
    }
    if (!eff || !rel || out.ptlo < 0) throw std::runtime_error("Run 2 file not understood: " + path);
    out.edges = eff->edges;
    const int n = (int)out.edges.size() - 1;
    for (int i = 1; i <= n; ++i) {
        if (!eff->c.count(i) || !eff->e.count(i) || !rel->c.count(i)) throw std::runtime_error("missing bin in " + path);
        out.e.push_back(eff->c.at(i)); out.se.push_back(eff->e.at(i)); out.rel.push_back(rel->c.at(i));
    }
    return out;
}

void plot_overlay_full_qa_mu4_centrality_vs_run2(
    std::string mu4_file = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/"
                           "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_mc_trig_cfgset_b0to12p_mupt4_single_muon.root",
    std::string outdir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/trig_eff/",
    std::string run2dir = "/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/EfficiencyCorrs/EffFiles/PbPb_Mu4Effcy_Run2_CentrDep/")
{
    const std::string kPlotRoot = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
    if (outdir.empty() || outdir.rfind(kPlotRoot, 0) != 0) throw std::runtime_error("outdir must be under " + kPlotRoot);
    if (outdir.back() != '/') outdir += "/";
    gSystem->mkdir(outdir.c_str(), kTRUE);
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetEndErrorSize(0);

    // Fig. 7 pT intervals (file tag = Run 2 canvas-macro name, pT x10 in GeV) and the Run 3 centrality classes
    struct PT { double lo, hi; const char* tag; };
    const std::vector<PT> pt_int = {{4., 5., "40_50"}, {5., 6., "50_60"}, {6., 8., "60_80"}, {8., 20., "80_200"}};
    struct CC { int lo, hi; };
    const std::vector<CC> cents = {{0, 10}, {10, 20}, {20, 30}, {30, 40}, {40, 50}, {50, 60}, {60, 80}};
    const int iref = 1;   // 10-20 %
    static const CommonEffcyConfig cfg{};
    const auto& qb = cfg.q_eta_proj_ranges_coarse_incl_gap_run2;
    const int nQ = qb.size(), nP = pt_int.size(), nC = cents.size();

    // D29 (2026-12-07): mu4 = trigger efficiency -> the full-range N_trk weight tag
    if (OverlayEvGeo::Get().tag != OverlayEvGeo::kTrigTag)
        throw std::runtime_error("mu4 QA needs OVERLAY_EVGEO_WEIGHT=" + std::string(OverlayEvGeo::kTrigTag) + " (D29), got '" + OverlayEvGeo::Get().tag + "'");
    ROOT::RDataFrame d_raw("muon_tree", mu4_file);
    // D26: event-geometry weights + OCCUPANCY-matched centrality (ev_weight, ev_centrality redefined)
    ROOT::RDF::RNode d0 = OverlayEvGeo::ApplySingle(d_raw, mu4_file);
    // ev_cfg_b == 3 = b > 12 fm: valid since b0to12p (2026-12-16; the obsolete b = 0 production is refused by the NTP)
    auto d = d0.Filter("pass_tight").Define("qeta", "charge * eta").Define("w", "(double)ev_weight").Define("w2", "(double)ev_weight * (double)ev_weight");
    // book Sum w, Sum w^2 for den and num per (cent, q, pT interval)
    struct S { ROOT::RDF::RResultPtr<double> W, W2, P, P2; };
    std::vector<std::vector<std::vector<S>>> s(nC, std::vector<std::vector<S>>(nQ, std::vector<S>(nP)));
    for (int ic = 0; ic < nC; ++ic)
        for (int iq = 0; iq < nQ; ++iq)
            for (int ip = 0; ip < nP; ++ip) {
                const std::string cut = Form("ev_centrality >= %d && ev_centrality < %d && qeta >= %f && qeta < %f && pt >= %f && pt < %f",
                                             cents[ic].lo, cents[ic].hi, qb[iq].first, qb[iq].second, pt_int[ip].lo, pt_int[ip].hi);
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
    csv << "pt_lo,pt_hi,source,cent_lo,cent_hi,ratio_to_10_20,err,n_qeta_used\n";   // run2: q*eta-integrated -> n_qeta_used = 0
    TCanvas c("c", "", 1400, 1100);
    c.Divide(2, 2, 0.001, 0.001);
    std::vector<TObject*> keep;
    for (int ip = 0; ip < nP; ++ip) {
        c.cd(ip + 1); gPad->SetTicks(1, 1); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12); gPad->SetRightMargin(0.03);
        auto* fr = new TH1D(Form("fr%d", ip), "", 1, 0, 100); keep.push_back(fr);
        fr->SetMinimum(0.80); fr->SetMaximum(1.30);
        fr->GetXaxis()->SetTitle("Centrality [%]"); fr->GetYaxis()->SetTitle("#varepsilon_{mu4}(cent) / #varepsilon_{mu4}(10-20%)");
        fr->GetXaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleOffset(1.35);
        fr->Draw("AXIS");
        auto* l1 = new TLine(0, 1, 100, 1); l1->SetLineStyle(3); l1->Draw(); keep.push_back(l1);
        auto* g3 = new TGraphErrors(); auto* g2 = new TGraphErrors(); keep.push_back(g3); keep.push_back(g2);
        // Run 2: actual measured eps(cent) of this pT interval, normalized to its 10-20 % class
        const Run2Pt r2 = ReadRun2CentDep(run2dir + "can_eff_centdep_Mu4_RefAll" + pt_int[ip].tag + "_MuonSelectionCut1.C");
        if (std::fabs(r2.ptlo - pt_int[ip].lo) > 1e-6 || std::fabs(r2.pthi - pt_int[ip].hi) > 1e-6) throw std::runtime_error("Run 2 file pT label mismatch");
        const int n2 = r2.e.size(); int iref2 = -1;
        for (int j = 0; j < n2; ++j) if (r2.edges[j] == 10 && r2.edges[j + 1] == 20) iref2 = j;
        if (iref2 < 0) throw std::runtime_error("Run 2 has no 10-20 % class");
        for (int j = 0; j < n2; ++j) {
            const double R = r2.e[j] / r2.e[iref2];
            if (std::fabs(R - r2.rel[j] / r2.rel[iref2]) > 2e-3 * R) throw std::runtime_error("Run 2 pad-2 / pad-3 cross-check failed");
            const double sR = (j == iref2) ? 0. : R * std::sqrt(std::pow(r2.se[j] / r2.e[j], 2) + std::pow(r2.se[iref2] / r2.e[iref2], 2));
            g2->SetPoint(j, 0.5 * (r2.edges[j] + r2.edges[j + 1]), R);
            g2->SetPointError(j, 0.5 * (r2.edges[j + 1] - r2.edges[j]), sR);
            csv << pt_int[ip].lo << "," << pt_int[ip].hi << ",run2," << r2.edges[j] << "," << r2.edges[j + 1] << "," << R << "," << sR << ",0\n";
        }
        for (int ic = 0; ic < nC; ++ic) {
            double sumr = 0, sumv = 0; int n = 0;
            for (int iq = 0; iq < nQ; ++iq) {
                double e, se, er, ser;
                if (!eff(ic, iq, ip, e, se) || !eff(iref, iq, ip, er, ser) || er <= 0) continue;
                const double r = e / er;
                sumr += r; sumv += r * r * (std::pow(se / std::max(e, 1e-9), 2) + std::pow(ser / er, 2)); ++n;
            }
            if (n == 0) continue;
            const double R = sumr / n, sR = (ic == iref) ? 0. : std::sqrt(sumv) / n;
            const int k = g3->GetN();
            g3->SetPoint(k, 0.5 * (cents[ic].lo + cents[ic].hi), R);
            g3->SetPointError(k, 0.5 * (cents[ic].hi - cents[ic].lo), sR);
            csv << pt_int[ip].lo << "," << pt_int[ip].hi << ",run3," << cents[ic].lo << "," << cents[ic].hi << ","
                << R << "," << sR << "," << n << "\n";
        }
        g2->SetMarkerStyle(21); g2->SetMarkerSize(1.0); g2->SetMarkerColor(kRed + 1); g2->SetLineColor(kRed + 1); g2->SetLineWidth(2); g2->Draw("P same");
        g3->SetMarkerStyle(20); g3->SetMarkerSize(1.1); g3->SetMarkerColor(kBlack); g3->SetLineColor(kBlack); g3->Draw("P same");
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045);
        t.DrawLatex(0.17, 0.85, Form("%.0f < #it{p}_{T} < %.0f GeV, Tight muons", pt_int[ip].lo, pt_int[ip].hi));
        if (ip == nP - 1) {   // 8-20 GeV panel: its lower part is empty
            auto* lg = new TLegend(0.20, 0.13, 0.97, 0.34); keep.push_back(lg);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.040);
            lg->AddEntry(g3, "#splitline{Run 3 Pythia8+HIJING MC,}{occupancy centrality, q#eta average}", "pe");
            lg->AddEntry(g2, "Run 2 data, q#eta-integrated", "pe");
            lg->Draw();
        }
    }
    c.SaveAs((outdir + "mu4_eff_centrality_dependence_vs_run2_tight.png").c_str());
    for (auto* o : keep) delete o;
}
