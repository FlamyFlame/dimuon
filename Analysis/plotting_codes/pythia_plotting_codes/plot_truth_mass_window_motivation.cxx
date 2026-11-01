// Truth-level motivation of the signal mass window 1.08 < m_mumu < 2.9 GeV (IntNote truth section,
// docs/tracking/intnote_truth_studies_full_story.md).
//
// Sample: CENTRAL Pythia8 5.36 TeV truth-only evgen (4 isospin beams, nuclear PDF), NTuple-processing
// output; muon_pair_tree_sign1 = same sign (SS), muon_pair_tree_sign2 = opposite sign (OS); per-pair
// `weight` = AMI cross-section in nb (docs/ami_weights.md).
// Region ("truth signal region minus the mass window", user 2026-10-28): truth pair pT > 9 GeV,
// |truth eta^pair| < 2.2; single-muon truth pT > 4.5 GeV, |eta| < 2.4 applied at the NTuple stage. NO
// detector-gap cuts, NO mass cut.
// Categories: NTuple branches muon_pair_flavor_category (pair_flavor_index) and muon_pair_origin_category
// (muon_pair_both_from_open_HF_origin_catgr, filled for pairs of two different open-HF hadrons only; every
// other pair carries not_both_from_open_and_different_HF_hadrons and is split here by flavour so that the
// origin stack sums to the total). Single b (flavour) == `from_same_b` (checked: identical weight).
//
// Outputs (PNG only) in OutputDir():
//   truth_minv_flavor_stack.png        dsigma/dm stacked by flavour, SS | OS
//   truth_minv_origin_stack.png        dsigma/dm stacked by origin,  SS | OS
//   single_b_minv_in_pair_pt_bins.png  single-b OS mass shape in 4 log pair-pT bins + A_m per bin
//   mass_window_numbers.txt            category fractions in the window, A_m per bin
// A_m = N[window] / N[all masses] in a pair-pT bin, |eta^pair| < 2.2 = the interim mass-window acceptance
// A_sig^mass (SignalAcceptanceDefinition::NumExpr/DenomExpr), integrated over eta^pair. Illustrative only:
// it is NOT the final signal acceptance (no single-muon-cut factor).

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TH1D.h>
#include <THStack.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/muon_pair_enums_MC.h"
#include "../../Utilities/SignalAcceptanceDefinition.h"

namespace {

const char* kTruthFile =
    "/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/pythia_5p36TeV/"
    "muon_pairs_pythia_5p36TeV_no_data_resonance_cuts.root";
const std::string kPlotArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
std::string OutputDir() { return kPlotArea + "truth_level_studies/mass_window_motivation/"; }

// mass axis = the truth minv_zoomin axis of RDFBasedHistFilling/var1D_pythia_truth.json (50 bins, 0-4 GeV)
const int kNbinsM = 50;
const double kMmin = 0., kMmax = 4.;

struct Category { std::string name, label, expr; int color; };

const std::string kFlav = "muon_pair_flavor_category";
const std::string kOrig = "muon_pair_origin_category";
std::string Eq(const std::string& col, int v) { return col + " == " + std::to_string(v); }

std::vector<Category> FlavorCategories() {
    return {
        {"single_b", "single b",                 Eq(kFlav, pair_flavor_index::from_single_b),         kOrange},
        {"res",      "resonances",               Eq(kFlav, pair_flavor_index::from_resonance),        kCyan + 1},
        {"res_cont", "resonance + other #mu",   Eq(kFlav, pair_flavor_index::resonance_contaminated), kPink - 4},
        {"bb",       "b, b (two b hadrons)",     Eq(kFlav, pair_flavor_index::bb),                    kBlue},
        {"cc",       "c, c (two c hadrons)",     Eq(kFlav, pair_flavor_index::cc),                    kRed},
        {"bc",       "b, c",                     Eq(kFlav, pair_flavor_index::one_b_one_c),           kGreen + 2},
        {"gamma",    "#gamma #rightarrow #mu#mu", Eq(kFlav, pair_flavor_index::photon_to_dimuon_splitting), kViolet},
        {"dy",       "Drell-Yan",                Eq(kFlav, pair_flavor_index::drell_yan),             kGray + 2},
        {"other",    "other",                    Eq(kFlav, pair_flavor_index::other_flavor),          kGray},
    };
}

std::vector<Category> OriginCategories() {
    using O = muon_pair_both_from_open_HF_origin_catgr;
    const std::string not_hf = "(" + kOrig + " < 0 || " + kOrig + " >= " + std::to_string(O::nOrigins) + ")";
    return {
        {"fc",       "flavour creation",          Eq(kOrig, O::fc),                          kRed},
        {"gs_fsr",   "gluon splitting (FSR)",     Eq(kOrig, O::same_gs_fsr),                 kGreen + 1},
        {"phs_fsr",  "photon splitting (FSR)",    Eq(kOrig, O::same_phs_fsr),                kTeal + 3},
        {"gs_isr0",  "gluon splitting (ISR)",     Eq(kOrig, O::same_gs_isr_zero_hard_scatt), kOrange + 7},
        {"fe",       "flavour excitation",        Eq(kOrig, O::same_gs_isr_one_hard_scatt),  kBlue},
        {"diff_gs",  "two gluon splittings",      Eq(kOrig, O::diff_gs_same_hard_scatt),     kGray + 1},
        {"hf_other", "other open HF",             Eq(kOrig, O::others),                      kViolet + 1},
        {"single_b", "single b",    not_hf + " && " + Eq(kFlav, pair_flavor_index::from_single_b),  kOrange},
        {"res",      "resonances",  not_hf + " && " + Eq(kFlav, pair_flavor_index::from_resonance), kCyan + 1},
        {"rest",     "other pairs", not_hf + " && " + kFlav + " != " + std::to_string(pair_flavor_index::from_single_b)
                                    + " && " + kFlav + " != " + std::to_string(pair_flavor_index::from_resonance), kGray},
    };
}

void Header(const char* l1, const char* l2, double x, double y) {
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(17);
    t.DrawLatex(x, y, l1);
    t.DrawLatex(x, y - 0.055, l2);
}

void WindowLines(double ymax) {
    for (double m : {ParamsSet::signal_minv_min, ParamsSet::signal_minv_max}) {
        TLine* l = new TLine(m, 0., m, ymax);
        l->SetLineStyle(2); l->SetLineWidth(2); l->SetLineColor(kBlack); l->Draw();
    }
}

struct SignBooked {
    std::vector<ROOT::RDF::RResultPtr<TH1D>> h;
    std::vector<ROOT::RDF::RResultPtr<double>> w_win;
    ROOT::RDF::RResultPtr<double> w_win_tot, w_tot;
};

SignBooked Book(ROOT::RDF::RNode df, const std::vector<Category>& cats, const std::string& tag, const std::string& win) {
    SignBooked b;
    for (const auto& c : cats) {
        auto d = df.Filter(c.expr);
        b.h.push_back(d.Histo1D({("h_" + tag + "_" + c.name).c_str(), "", kNbinsM, kMmin, kMmax}, "truth_minv", "weight"));
        b.w_win.push_back(d.Filter(win).Sum("weight"));
    }
    b.w_win_tot = df.Filter(win).Sum("weight");
    b.w_tot = df.Sum("weight");
    return b;
}

// one canvas, SS | OS; legend in the right margin of each pad; percentages = share of that sign's pairs in the window
void DrawStacks(const std::vector<Category>& cats, SignBooked* sb[2], const std::string& fname, const char* what, FILE* txt) {
    TCanvas c(("c_" + fname).c_str(), "", 1700, 620);
    c.Divide(2, 1);
    const char* sign_label[2] = {"same-sign #mu#mu", "opposite-sign #mu#mu"};
    const char* sign_tag[2] = {"SS", "OS"};
    for (int s = 0; s < 2; s++) {
        c.cd(s + 1);
        gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.40); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.14);
        // THStack: LINEAR y (default rule); order by integral ascending -> most abundant on top
        std::vector<int> idx;
        for (int k = 0; k < (int) cats.size(); k++) if (sb[s]->h[k]->Integral(0, kNbinsM + 1) > 0) idx.push_back(k);
        std::sort(idx.begin(), idx.end(), [&](int a, int b){ return sb[s]->h[a]->Integral() < sb[s]->h[b]->Integral(); });
        THStack* hs = new THStack(("hs_" + fname + sign_tag[s]).c_str(), "");
        TLegend* leg = new TLegend(0.615, 0.86 - 0.06 * (idx.size() + 1), 0.995, 0.86);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(16);
        leg->SetHeader(Form("fraction in %g < m_{#mu#mu} < %g GeV", ParamsSet::signal_minv_min, ParamsSet::signal_minv_max));
        fprintf(txt, "\n[%s, %s] region, all masses: sigma(all m) = %.6g nb, sigma(window) = %.6g nb\n",
                what, sign_tag[s], *sb[s]->w_tot, *sb[s]->w_win_tot);
        std::vector<TH1D*> hdraw(cats.size(), nullptr);
        for (int k : idx) {
            TH1D* h = (TH1D*) sb[s]->h[k]->Clone();
            hdraw[k] = h;
            h->Scale(1., "width");   // dsigma/dm [nb/GeV]
            h->SetFillColor(cats[k].color); h->SetLineColor(cats[k].color);
            hs->Add(h, "hist");
            fprintf(txt, "  %-26s window share %.5f  (sigma_window %.6g nb)\n", cats[k].label.c_str(),
                    *sb[s]->w_win[k] / *sb[s]->w_win_tot, *sb[s]->w_win[k]);
        }
        for (auto it = idx.rbegin(); it != idx.rend(); ++it) {   // legend top-down = stack top-down
            const double f = 100. * *sb[s]->w_win[*it] / *sb[s]->w_win_tot;
            leg->AddEntry(hdraw[*it], Form("%s: %s%%", cats[*it].label.c_str(),
                                   f >= 0.1 ? Form("%.1f", f) : (f > 0 ? "<0.1" : "0")), "f");
        }
        hs->Draw();
        hs->GetXaxis()->SetTitle("m_{#mu#mu} [GeV]");
        hs->GetYaxis()->SetTitle("d#sigma / dm_{#mu#mu} [nb/GeV]");
        hs->GetXaxis()->SetTitleSize(0.05); hs->GetXaxis()->SetLabelSize(0.045);
        hs->GetYaxis()->SetTitleSize(0.05); hs->GetYaxis()->SetLabelSize(0.045); hs->GetYaxis()->SetTitleOffset(1.25);
        // linear y (THStack rule). The OS J/psi bin is ~10x the window continuum and would squeeze the window
        // into the bottom of the pad, so the range is set by the stacked maximum BELOW the window's upper edge
        // and the J/psi bin runs off scale (stated in the note caption). SS has no such peak: same rule, no clipping.
        double ymax = 0.;
        TH1* htot = (TH1*) hs->GetStack()->Last();
        for (int i = 1; i <= htot->GetNbinsX(); i++)
            if (htot->GetXaxis()->GetBinUpEdge(i) <= ParamsSet::signal_minv_max) ymax = std::max(ymax, htot->GetBinContent(i));
        ymax *= 1.5;
        hs->SetMaximum(ymax); hs->SetMinimum(0.);
        gPad->Modified(); gPad->Update();
        WindowLines(ymax);
        leg->Draw();
        Header(Form("Pythia 8, #sqrt{s} = 5.36 TeV, truth level, %s", sign_label[s]),
               Form("p_{T}^{pair} > %g GeV, |#eta^{pair}| < %g, p_{T}^{#mu} > %g GeV, |#eta^{#mu}| < %g", ParamsSet::signal_pair_pt_min,
                    ParamsSet::pair_eta_fiducial_max, ParamsSet::SINGLE_MU_PT_MIN, ParamsSet::SINGLE_MU_ETA_MAX), 0.13, 0.945);
    }
    c.SaveAs((OutputDir() + fname).c_str());
}

}  // namespace

void plot_truth_mass_window_motivation() {
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    ROOT::EnableImplicitMT(8);
    gSystem->mkdir(OutputDir().c_str(), true);
    if (OutputDir().rfind(kPlotArea, 0) != 0) throw std::runtime_error("output dir not in the data area");

    // region = A_sig denominator without from_same_b (all categories); window = the ParamsSet signal window
    const std::string region = ParamsSet::SignalPairPtCutExpr("truth_pair_pt") + " && "
                             + ParamsSet::PairFiducialEtaCutExpr("truth_pair_eta");
    const std::string win = ParamsSet::SignalMinvCutExpr("truth_minv");

    ROOT::RDataFrame d_ss("muon_pair_tree_sign1", kTruthFile);
    ROOT::RDataFrame d_os("muon_pair_tree_sign2", kTruthFile);
    ROOT::RDF::RNode r_ss = d_ss.Filter(region);
    ROOT::RDF::RNode r_os = d_os.Filter(region);

    const auto fcats = FlavorCategories();
    const auto ocats = OriginCategories();
    SignBooked f_ss = Book(r_ss, fcats, "fss", win), f_os = Book(r_os, fcats, "fos", win);
    SignBooked o_ss = Book(r_ss, ocats, "oss", win), o_os = Book(r_os, ocats, "oos", win);

    // single-b OS in the 4 log pair-pT bins 9-150 GeV (user 2026-10-28): ParamsSet 4-bin grid
    ParamsSet pms;
    const std::vector<double>& e4 = pms.pair_pt_coarse_bins_4bin;
    const std::vector<double>& e8 = pms.pair_pt_coarse_bins;
    if ((int) e4.size() != ParamsSet::N_COARSE_PAIR_PT_BINS_4BIN + 1 || 2 * (e4.size() - 1) != e8.size() - 1)
        throw std::runtime_error("4-bin grid is not a 2:1 merge of pair_pt_coarse_bins");
    for (size_t k = 0; k < e4.size(); k++)
        if (std::fabs(e4[k] - e8[2 * k]) > 1e-9 * e8[2 * k]) throw std::runtime_error("4-bin edge != coarse edge");

    ROOT::RDataFrame d_sb("muon_pair_tree_sign2", kTruthFile);
    ROOT::RDF::RNode sb_den = d_sb.Filter(SignalAcceptanceDefinition::DenomExpr());
    const int nb = (int) e4.size() - 1;
    std::vector<ROOT::RDF::RResultPtr<TH1D>> hm;
    std::vector<ROOT::RDF::RResultPtr<double>> w_den, w_num, w2_den, w2_num;
    for (int k = 0; k < nb; k++) {
        auto dk = sb_den.Filter(Form("truth_pair_pt >= %.10g && truth_pair_pt < %.10g", e4[k], e4[k + 1]))
                        .Define("w2", "weight * weight");
        hm.push_back(dk.Histo1D({Form("h_sb_m_%d", k), "", kNbinsM, kMmin, kMmax}, "truth_minv", "weight"));
        w_den.push_back(dk.Sum("weight"));  w2_den.push_back(dk.Sum("w2"));
        w_num.push_back(dk.Filter(win).Sum("weight")); w2_num.push_back(dk.Filter(win).Sum("w2"));
    }
    auto w_den_all = sb_den.Sum("weight");
    auto w_num_all = sb_den.Filter(win).Sum("weight");

    FILE* txt = fopen((OutputDir() + "mass_window_numbers.txt").c_str(), "w");
    fprintf(txt, "Central Pythia8 5.36 TeV truth; region: %s; window: %s\n", region.c_str(), win.c_str());
    fprintf(txt, "Shares = fraction of that sign's pairs inside the window, per category.\n");

    SignBooked* fs[2] = {&f_ss, &f_os};
    SignBooked* os[2] = {&o_ss, &o_os};
    DrawStacks(fcats, fs, "truth_minv_flavor_stack.png", "flavour", txt);
    DrawStacks(ocats, os, "truth_minv_origin_stack.png", "origin", txt);

    // ---- single-b mass shapes per pair-pT bin ----
    fprintf(txt, "\nSingle-b OS, |eta^pair| < 2.2: A_m = sigma(window)/sigma(all m); stat. error from the binomial with weights\n");
    const int colors[4] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2};
    const int markers[4] = {20, 21, 22, 33};
    TCanvas c("c_sb", "", 760, 640);
    c.SetLeftMargin(0.15); c.SetRightMargin(0.04); c.SetBottomMargin(0.13); c.SetTopMargin(0.13);
    TLegend leg(0.38, 0.58, 0.96, 0.86);
    leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextFont(43); leg.SetTextSize(16);
    leg.SetHeader(Form("A_{m} = #sigma(%g < m_{#mu#mu} < %g GeV) / #sigma(all m_{#mu#mu})",
                       ParamsSet::signal_minv_min, ParamsSet::signal_minv_max));
    std::vector<TH1D*> hd;
    double ymax = 0.;
    for (int k = 0; k < nb; k++) {
        const double A = *w_num[k] / *w_den[k];
        // weighted binomial: var(A) = [ (1-A)^2 sum_num w^2 + A^2 sum_fail w^2 ] / W_den^2
        const double s2_fail = *w2_den[k] - *w2_num[k];
        const double dA = std::sqrt((1 - A) * (1 - A) * *w2_num[k] + A * A * s2_fail) / *w_den[k];
        fprintf(txt, "  %.2f < pT^pair < %.2f GeV: A_m = %.4f +- %.4f  (sigma_den %.6g nb; fraction above 4 GeV %.5f)\n",
                e4[k], e4[k + 1], A, dA, *w_den[k], hm[k]->GetBinContent(kNbinsM + 1) / *w_den[k]);
        TH1D* h = (TH1D*) hm[k]->Clone(Form("h_sb_draw_%d", k));
        h->Scale(1. / *w_den[k]);   // unit area over ALL masses (incl. m > 4 GeV)
        h->Scale(1., "width");
        h->SetLineColor(colors[k]); h->SetMarkerColor(colors[k]); h->SetMarkerStyle(markers[k]); h->SetLineWidth(2);
        ymax = std::max(ymax, h->GetMaximum());
        hd.push_back(h);
        leg.AddEntry(h, Form("%.1f < p_{T}^{pair} < %.1f GeV, A_{m} = %.3f", e4[k], e4[k + 1], A), "lep");
    }
    fprintf(txt, "  all pT^pair > 9 GeV: A_m = %.4f\n", *w_num_all / *w_den_all);
    fclose(txt);
    hd[0]->GetXaxis()->SetTitle("m_{#mu#mu} [GeV]");
    hd[0]->GetYaxis()->SetTitle("(1/#sigma) d#sigma / dm_{#mu#mu} [GeV^{-1}]");
    hd[0]->GetYaxis()->SetTitleOffset(1.3);
    hd[0]->GetYaxis()->SetRangeUser(0., 1.8 * ymax);
    hd[0]->Draw("E");
    for (int k = 1; k < nb; k++) hd[k]->Draw("E same");
    WindowLines(1.8 * ymax * 0.55);
    leg.Draw();
    Header("Pythia 8, #sqrt{s} = 5.36 TeV, truth level",
           Form("Single-b opposite-sign #mu#mu, |#eta^{pair}| < %g, p_{T}^{#mu} > %g GeV, |#eta^{#mu}| < %g",
                ParamsSet::pair_eta_fiducial_max, ParamsSet::SINGLE_MU_PT_MIN, ParamsSet::SINGLE_MU_ETA_MAX), 0.15, 0.945);
    c.SaveAs((OutputDir() + "single_b_minv_in_pair_pt_bins.png").c_str());
}
