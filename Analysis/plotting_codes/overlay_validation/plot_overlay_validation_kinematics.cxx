// HIJING-overlay TEST-sample validation: pair-level kinematics per pT-hat slice and muon-track
// distributions vs Pb+Pb data (hijing_overlay_pbpb24_test_6slices.md, Done (4)).
//
// Inputs are ntuple-processing OUTPUTS only (provenance rule):
//   MC   : muon_pairs_pythia_fullsim_<label>_no_data_resonance_cuts.root, per-slice trees
//          muon_pair_tree_kin<k>_sign{1,2} (they partition the inclusive trees), weight `weight`
//          = AMI sigma*eps_filt/N of the slice's Pythia evgen [nb] (pbpb24 TEST: e8613).
//   DATA : dimuon_data/pbpb_20<yy>/muon_pairs_pbpb_20<yy>_single_mu4_mindR_0_02.root (nominal).
// Selection ("signal reco") = the reco leg of the nominal signal region, composed from the same
// helpers as RDFBasedHistFillingPythiaFullsim::pass_signal_reco: minv window && pair pT > 9 &&
// fiducial gap cuts on both muons && |eta^pair| cut, plus the WP pair flag (Tight default) and
// FCal centrality [0,5) on MC and data alike (D4). MC additionally requires both muons reco-matched
// (unmatched muons carry 1e6 sentinels). Data carries its trigger requirement (mu4); the MC does not,
// so MC-vs-data panels are unit-normalised SHAPE comparisons.
//
// Usage: root -b -q 'plot_overlay_validation_kinematics.cxx+(24, true)'

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TH1D.h>
#include <THStack.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../RDFBasedHistFilling/CommonEffcyConfig.h"

// m1.x -> m2.x for the second muon of the pair
std::string ReplaceM1(std::string s) {
    for (size_t p = s.find("m1."); p != std::string::npos; p = s.find("m1.", p)) s.replace(p, 3, "m2.");
    return s;
}

namespace {

const int kNkn = 6;
const std::array<std::string, kNkn> kKnLabel = {"#hat{p}_{T} 8-14 GeV", "#hat{p}_{T} 14-24 GeV", "#hat{p}_{T} 24-40 GeV",
                                                "#hat{p}_{T} 40-70 GeV", "#hat{p}_{T} 70-125 GeV", "#hat{p}_{T} 125-300 GeV"};
const std::array<int, kNkn> kKnColor = {kRed + 1, kOrange + 1, kGreen + 2, kCyan + 2, kBlue + 1, kViolet + 1};

std::string g_mc_file, g_data_file, g_out, g_tag, g_tag2, g_wp_flag, g_year;
const int kCtrLo = 0, kCtrHi = 5;   // D4: MC and data both in FCal 0-5 %

std::string CtrCut() {
    return "avg_centrality >= " + std::to_string(kCtrLo) + " && avg_centrality < " + std::to_string(kCtrHi);
}
// Reco leg of the signal region -- same composition as RDFBasedHistFillingPythia::RecoGapCutExpr +
// RDFBasedHistFillingPythiaFullsim pass_signal_reco (never retyped values).
std::string SignalRecoCut() {
    return ParamsSet::SignalMinvCutExpr("minv") + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt")
         + " && " + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta")
         + " && " + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta")
         + " && " + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
}
std::string McSel()   { return "m1.reco_match && m2.reco_match && " + g_wp_flag + " && " + SignalRecoCut() + " && " + CtrCut(); }
std::string DataSel() { return "pair_pass_tight && " + SignalRecoCut() + " && " + CtrCut(); }   // data has the Tight flag only
std::string TruthSel(){ return "from_same_b && " + ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                             + ParamsSet::SignalPairPtCutExpr("truth_pair_pt") + " && " + CtrCut(); }

// show_wp = false for truth-level plots (no reco WP dependence): the WP line is dropped
void Header(double x, double y, const std::string& extra, bool sim = true, bool show_wp = true) {
    TLatex l; l.SetNDC(); l.SetTextSize(0.040);
    l.DrawLatex(x, y, sim ? "#bf{#it{ATLAS}} Simulation Internal" : "#bf{#it{ATLAS}} Internal");
    l.SetTextSize(0.032);
    double yy = y - 0.050;
    l.DrawLatex(x, yy, g_tag.c_str());
    if (show_wp) { yy -= 0.040; l.DrawLatex(x, yy, g_tag2.c_str()); }
    if (!extra.empty()) l.DrawLatex(x, yy - 0.040, extra.c_str());
}

// ---- pair pT per pT-hat slice: overlaid (left) + THStack (right) -----------------------------
void PlotSlices(const std::string& sign, const std::string& var, const std::string& sel,
                const std::vector<double>& edges, const std::string& xtitle, const std::string& name,
                const std::string& seltext, std::ofstream& tab, const std::string& outpng, bool show_wp = true) {
    std::vector<TH1D*> h(kNkn);
    std::vector<std::string> lab(kKnLabel.begin(), kKnLabel.end());   // a slice with no pairs (e.g. missing NTUP) is marked "(no pairs)"
    for (int k = 0; k < kNkn; ++k) {
        ROOT::RDataFrame df("muon_pair_tree_kin" + std::to_string(k) + "_" + sign, g_mc_file);
        auto r = df.Filter(sel).Histo1D(ROOT::RDF::TH1DModel(Form("h_%s_kn%d", name.c_str(), k), "", (int)edges.size() - 1, edges.data()), var, "weight");
        auto n = df.Filter(sel).Count();
        h[k] = (TH1D*)r->Clone(); h[k]->SetDirectory(nullptr);
        if (*n == 0) lab[k] += " (no pairs)";
        tab << name << "  slice " << k << "  N_pairs " << *n << "  sigma[nb] " << h[k]->Integral() << "\n";
        h[k]->Scale(1., "width");
        h[k]->SetLineColor(kKnColor[k]); h[k]->SetMarkerColor(kKnColor[k]); h[k]->SetFillColor(kKnColor[k]);
        h[k]->SetMarkerStyle(20); h[k]->SetMarkerSize(0.8);
    }
    TH1D* hsum = (TH1D*)h[0]->Clone(("hsum_" + name).c_str()); hsum->Reset();
    for (auto* x : h) hsum->Add(x);
    hsum->SetLineColor(kBlack); hsum->SetMarkerColor(kBlack); hsum->SetMarkerStyle(21); hsum->SetFillStyle(0);
    tab << name << "  SUM  sigma[nb] " << hsum->Integral("width") << "\n";

    double ymax = hsum->GetBinContent(hsum->GetMaximumBin()), ymin = 1e30;
    for (auto* x : h) for (int b = 1; b <= x->GetNbinsX(); ++b) if (x->GetBinContent(b) > 0) ymin = std::min(ymin, x->GetBinContent(b));
    if (ymin > 1e29) ymin = ymax * 1e-6;
    // log y: reserve the top ~45 % of the decades for the header (top left) and legend (top right)
    const double ylo = ymin * 0.3, yhi = ymax * std::pow(ymax / ylo, 0.85);

    TCanvas c(("c_" + name).c_str(), "", 1500, 650); c.Divide(2, 1);
    c.cd(1); gPad->SetLogx(); gPad->SetLogy(); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.13);
    hsum->GetXaxis()->SetTitle(xtitle.c_str()); hsum->GetYaxis()->SetTitle("d#sigma/dp_{T} [nb/GeV]");
    hsum->GetXaxis()->SetMoreLogLabels(); hsum->GetXaxis()->SetNoExponent(); hsum->GetYaxis()->SetRangeUser(ylo, yhi);
    hsum->Draw("E");
    for (auto* x : h) x->Draw("E same");
    hsum->Draw("E same");
    TLegend l1(0.63, 0.58, 0.95, 0.89); l1.SetBorderSize(0); l1.SetFillStyle(0); l1.SetTextSize(0.031);
    l1.AddEntry(hsum, "sum of slices", "lep");
    for (int k = 0; k < kNkn; ++k) l1.AddEntry(h[k], lab[k].c_str(), "lep");
    l1.Draw(); Header(0.19, 0.86, seltext, true, show_wp);

    // THStack with x = pair pT: log y is the documented wide-dynamic-range exception (the per-slice
    // dsigma/dpT spans several decades; linear y would flatten every slice but the lowest). Band
    // thickness is therefore not proportional to the contribution -- read values off the left panel.
    // Order: smallest sigma (= Integral("width") of the dsigma/dpT histogram) at the bottom.
    c.cd(2); gPad->SetLogx(); gPad->SetLogy(); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.13);
    std::vector<int> ord(kNkn); for (int k = 0; k < kNkn; ++k) ord[k] = k;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return h[a]->Integral("width") < h[b]->Integral("width"); });
    THStack hs(("hs_" + name).c_str(), "");
    for (int k : ord) hs.Add(h[k], "hist");
    hs.SetMinimum(ylo); hs.SetMaximum(yhi);
    hs.Draw();
    hs.GetXaxis()->SetTitle(xtitle.c_str()); hs.GetYaxis()->SetTitle("d#sigma/dp_{T} [nb/GeV]"); hs.GetXaxis()->SetMoreLogLabels(); hs.GetXaxis()->SetNoExponent();
    hsum->Draw("E same");
    TLegend l2(0.63, 0.58, 0.95, 0.89); l2.SetBorderSize(0); l2.SetFillStyle(0); l2.SetTextSize(0.031);
    l2.AddEntry(hsum, "sum of slices", "lep");
    for (int i = kNkn - 1; i >= 0; --i) l2.AddEntry(h[ord[i]], lab[ord[i]].c_str(), "f");
    l2.Draw(); Header(0.19, 0.86, seltext, true, show_wp);
    c.SaveAs(outpng.c_str());
    for (auto* x : h) delete x; delete hsum;
}

// ---- MC (weighted, all slices) vs data, unit-normalised, with data/MC ratio ----------------
// Binning: canonical axes where one exists (pair pT, eta^pair, m, dR, single-muon pT -- read from
// ParamsSet / CommonEffcyConfig, never retyped); quantities without an analysis axis (d0, z0, eta^mu,
// phi, dp/p) use uniform diagnostic bins.
struct Var { std::string mc_expr, data_expr, name, title; std::vector<double> edges; bool logy, logx = false; std::string unit = ""; };
std::vector<double> Uniform(int n, double lo, double hi) { std::vector<double> e(n + 1); for (int i = 0; i <= n; ++i) e[i] = lo + (hi - lo) * i / n; return e; }

void PlotMcVsData(const std::vector<Var>& vars, const std::string& outname, const std::string& sign) {
    const int n = vars.size();
    TCanvas c(("c_" + outname).c_str(), "", 520 * n, 620);
    c.Divide(n, 1);
    std::vector<TObject*> keep;
    for (int i = 0; i < n; ++i) {
        const Var& v = vars[i];
        ROOT::RDataFrame dmc("muon_pair_tree_" + sign, g_mc_file);
        ROOT::RDataFrame ddt("muon_pair_tree_" + sign, g_data_file);
        const int nb = (int)v.edges.size() - 1; const double* eb = v.edges.data();
        const double lo = v.edges.front(), hi = v.edges.back();
        TH1D* hm = new TH1D(Form("hm_%s_%d", outname.c_str(), i), "", nb, eb);
        TH1D* hd = new TH1D(Form("hd_%s_%d", outname.c_str(), i), "", nb, eb);
        hm->Sumw2(); hd->Sumw2();
        // both muons of each pair (m1 and m2)
        auto am = dmc.Filter(McSel()).Define("xa", v.mc_expr).Define("xb", ReplaceM1(v.mc_expr));
        auto ad = ddt.Filter(DataSel()).Define("xa", v.data_expr).Define("xb", ReplaceM1(v.data_expr));
        auto hma = am.Histo1D(ROOT::RDF::TH1DModel("a", "", nb, eb), "xa", "weight");
        auto hmb = am.Histo1D(ROOT::RDF::TH1DModel("b", "", nb, eb), "xb", "weight");
        auto hda = ad.Histo1D(ROOT::RDF::TH1DModel("c", "", nb, eb), "xa");
        auto hdb = ad.Histo1D(ROOT::RDF::TH1DModel("d", "", nb, eb), "xb");
        const bool per_muon = v.mc_expr.find("m1.") != std::string::npos;   // pair-level variables are filled once
        hm->Add(hma.GetPtr()); hd->Add(hda.GetPtr());
        if (per_muon) { hm->Add(hmb.GetPtr()); hd->Add(hdb.GetPtr()); }
        if (hm->Integral() <= 0 || hd->Integral() <= 0)
            throw std::runtime_error("PlotMcVsData: empty MC or data histogram for " + v.name);
        hm->Scale(1. / hm->Integral(), "width"); hd->Scale(1. / hd->Integral(), "width");   // unit-area density
        hm->SetLineColor(kRed + 1); hm->SetMarkerColor(kRed + 1); hm->SetMarkerStyle(24); hm->SetLineWidth(2);
        hd->SetLineColor(kBlack); hd->SetMarkerColor(kBlack); hd->SetMarkerStyle(20);
        c.cd(i + 1);
        TPad* up = new TPad(Form("up%d", i), "", 0, 0.30, 1, 1); up->SetBottomMargin(0.02); up->SetLeftMargin(0.19); up->SetRightMargin(0.04);
        TPad* dn = new TPad(Form("dn%d", i), "", 0, 0, 1, 0.30); dn->SetTopMargin(0.03); dn->SetBottomMargin(0.32); dn->SetLeftMargin(0.19); dn->SetRightMargin(0.04);
        up->Draw(); dn->Draw(); keep.push_back(up); keep.push_back(dn);
        up->cd(); if (v.logy) up->SetLogy(); if (v.logx) { up->SetLogx(); dn->SetLogx(); }
        const double ymx = std::max(hm->GetBinContent(hm->GetMaximumBin()), hd->GetBinContent(hd->GetMaximumBin()));
        // headroom: the peak sits at ~half the frame height, below the header and legend
        hd->GetYaxis()->SetRangeUser(v.logy ? ymx * 1e-5 : 0., v.logy ? ymx * 3e4 : ymx * 2.0);
        hd->GetYaxis()->SetTitle(("1/N dN/d" + v.name + v.unit).c_str()); hd->GetYaxis()->SetTitleOffset(1.6); hd->GetXaxis()->SetLabelSize(0);
        hd->Draw("E"); hm->Draw("E same"); hd->Draw("E same");
        TLegend lg(0.50, 0.55, 0.95, 0.67); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.036);
        lg.AddEntry(hd, ("Pb+Pb 20" + g_year + " data").c_str(), "lep");
        lg.AddEntry(hm, "Pythia+HIJING overlay", "lep");
        lg.DrawClone(); Header(0.23, 0.84, "opposite sign, signal selection", false);
        dn->cd();
        TH1D* r = (TH1D*)hd->Clone(Form("r_%s_%d", outname.c_str(), i)); r->Divide(hm); keep.push_back(r);
        r->GetYaxis()->SetRangeUser(0.0, 2.0); r->GetYaxis()->SetTitle("data / MC"); r->GetYaxis()->SetNdivisions(505);
        r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09); r->GetYaxis()->SetTitleOffset(0.6);
        r->GetXaxis()->SetTitle(v.title.c_str()); r->GetXaxis()->SetNoExponent(); r->GetXaxis()->SetTitleSize(0.11); r->GetXaxis()->SetLabelSize(0.10);
        r->Draw("E");
        TLine* one = new TLine(lo, 1, hi, 1); one->SetLineStyle(2); one->Draw(); keep.push_back(one);
        keep.push_back(hm); keep.push_back(hd);
    }
    c.SaveAs((g_out + "muon_tracks/" + outname + ".png").c_str());
    for (auto* o : keep) delete o;
}

} // namespace

void plot_overlay_validation_kinematics(int overlay_year = 24, bool use_tight = true) {
    gStyle->SetOptStat(0);
    const std::string dir = FullSimSampleInputDir(FullSimSampleType::hijing, /*is_test_sample=*/true, overlay_year);
    const std::string label = FullSimSampleLabel(FullSimSampleType::hijing, overlay_year);
    g_mc_file   = dir + "muon_pairs_pythia_fullsim_" + label + "_no_data_resonance_cuts.root";
    g_data_file = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20" + std::to_string(overlay_year)
                + "/muon_pairs_pbpb_20" + std::to_string(overlay_year) + "_single_mu4_mindR_0_02.root";
    g_year      = std::to_string(overlay_year);
    g_wp_flag   = use_tight ? "pair_pass_tight" : "pair_pass_medium";
    const std::string wp = use_tight ? "tight" : "medium";
    g_out = FullSimPlotsDir(dir) + "validation/" + wp + "/";
    g_tag  = "Pb+Pb 20" + std::to_string(overlay_year) + " conditions, FCal 0-5%";
    g_tag2 = std::string(use_tight ? "Tight" : "Medium") + " muons";
    for (const char* s : {"kinematics/", "muon_tracks/", "tables/"}) gSystem->mkdir((g_out + s).c_str(), kTRUE);
    if (!use_tight) std::cout << "NOTE: Pb+Pb data trees carry pair_pass_tight only -> data side stays Tight." << std::endl;

    ParamsSet pms;
    std::ofstream tab(g_out + "tables/pair_yields_per_pthat_slice.txt");
    tab << "# " << g_mc_file << "\n# weight = AMI sigma*eps_filt/N of the Pythia evgen [nb]\n";
    tab << "# reco OS/SS: " << McSel() << "\n# truth single-b: " << TruthSel() << "\n";
    PlotSlices("sign2", "pair_pt", McSel(), pms.pT_bins_150, "p_{T}^{pair} [GeV]", "pair_pt_pthat_slices_os_signal_reco", "opposite sign, signal selection", tab,
               g_out + "kinematics/pair_pt_pthat_slices_os_signal_reco.png");
    PlotSlices("sign1", "pair_pt", McSel(), pms.pT_bins_150, "p_{T}^{pair} [GeV]", "pair_pt_pthat_slices_ss_signal_reco", "same sign, signal selection", tab,
               g_out + "kinematics/pair_pt_pthat_slices_ss_signal_reco.png");
    // truth single-b has no reco-WP dependence: written once, outside the <wp> subtree, on the Tight pass only
    if (use_tight) {
        const std::string truth_dir = FullSimPlotsDir(dir) + "validation/kinematics_truth/";
        gSystem->mkdir(truth_dir.c_str(), kTRUE);
        PlotSlices("sign2", "truth_pair_pt", TruthSel(), pms.pT_bins_150, "p_{T}^{pair, truth} [GeV]", "truth_pair_pt_pthat_slices_single_b", "truth single-b, signal selection", tab,
                   truth_dir + "truth_pair_pt_pthat_slices_single_b.png", /*show_wp=*/false);
    }
    tab.close();

    // d0 and z0 sin(theta) carry the nominal |.| < 2 mm muon cuts; z0 (stored w.r.t. the PV) is shown too.
    const std::string z0s1 = "m1.z0 * sin(2. * atan(exp(-m1.eta)))";
    std::vector<Var> trk = {
        {"m1.d0", "m1.d0", "d_{0}", "d_{0} [mm]", Uniform(100, -1.0, 1.0), true, false, " [mm^{-1}]"},
        {z0s1, z0s1, "z_{0}sin#theta", "z_{0} sin#theta [mm]", Uniform(80, -1.0, 1.0), true, false, " [mm^{-1}]"},
        {"m1.z0", "m1.z0", "z_{0}", "z_{0} [mm]", Uniform(80, -2.0, 2.0), true, false, " [mm^{-1}]"}};
    PlotMcVsData(trk, "muon_d0_z0_os_signal_mc_vs_data", "sign2");
    CommonEffcyConfig ecfg;
    std::vector<double> eta_pair = {ecfg.pair_eta_proj_ranges_coarse_incl_gap.front().first};
    for (const auto& r : ecfg.pair_eta_proj_ranges_coarse_incl_gap) eta_pair.push_back(r.second);
    const std::vector<double> dr_edges(ecfg.dr_bins_edges_for_reco_effcy.begin(), ecfg.dr_bins_edges_for_reco_effcy.end());
    std::vector<Var> kin = {
        {"m1.pt", "m1.pt", "p_{T}", "p_{T}^{#mu} [GeV]", pms.single_mu_pt_coarse_bins, true, true, " [GeV^{-1}]"},
        {"m1.eta", "m1.eta", "#eta", "#eta^{#mu}", Uniform(48, -2.4, 2.4), false},
        {"m1.phi", "m1.phi", "#phi", "#phi^{#mu}", Uniform(32, -M_PI, M_PI), false},
        {"m1.dP_overP", "m1.dP_overP", "(#Deltap/p)", "#Deltap/p", Uniform(60, -0.3, 0.15), true}};
    PlotMcVsData(kin, "muon_kinematics_os_signal_mc_vs_data", "sign2");
    std::vector<Var> pair = {
        {"pair_pt", "pair_pt", "p_{T}", "p_{T}^{pair} [GeV]", pms.pT_bins_150, true, true, " [GeV^{-1}]"},
        {"pair_eta", "pair_eta", "#eta", "#eta^{pair}", eta_pair, false},
        {"minv", "minv", "m", "m_{#mu#mu} [GeV]", ParamsSet::SignalMinvRecoEffcyBins(), false, false, " [GeV^{-1}]"},
        {"dr", "dr", "#DeltaR", "#DeltaR_{#mu#mu}", dr_edges, false}};
    PlotMcVsData(pair, "pair_kinematics_os_signal_mc_vs_data", "sign2");
}
