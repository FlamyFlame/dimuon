// =================================================================================================
// plot_pbpb_mc_trig_eff_closure.cxx -- Pb+Pb (HIJING overlay FULL) union-trigger MC closure versus CENTRALITY of the D20 opposite-sign
// dR procedure (user 2026-11-24, docs/tracking/pbpb_overlay_full_efficiencies.md D20). Reads FillPbPbMCTrigEffClosure.cxx outputs
// `_union_d20_nocorr_2eta` of the 6 centrality classes.
//
// Closure C = Sum_{pairs firing single mu4 (either leg)} w / p  /  Sum_{all pairs} w over a pair-pT range and all eta^pair, per centrality
// class, conditional (binomial-correct) error. Series (D21, no "option A / B" wording): no dR correction; dR-corrected with the
// NOMINAL-form fits wherever available; the same with the FORM-SYSTEMATIC form (D22 roles: DrCorrPbPbNominalForm /
// DrCorrPbPbFormSystForm, dr_correction_sample_cfg.h -- polyu_enh_rp05 nominal, expo_enh temporary systematic). Three pair-pT ranges
// (ParamsSet::pair_pt_coarse_bins edges): 9-74.24 GeV, 52.2-150 GeV (fits vs none above 52.23 = the D21 question), 9-150 GeV. Left pad: all opposite-sign pairs; right pad: single-b signal region.
// Output (PNG): <plots>/pbpb_trigger_efficiency/mc_based/opposite_sign/closure/closure_vs_centrality/closure_vs_centrality_pair_pt_<lo>_<hi>.png
// Usage: root -l -b -q 'plot_pbpb_mc_trig_eff_closure.cxx+'
// MU4-SINGLES COMPARISON (opt-in, docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md step 6, USER 2026-12-10): with
//   MCTRIGEFF_MU4_SINGLES_VARIANT=<v>, 'plot_pbpb_mc_trig_eff_closure.cxx+(true)' draws no-dR and nominal-form dR-corrected closures of
//   the ORIGINAL chain (production MC mu4 fits; filled markers) and of the VARIANT chain (MC mu4 = <v>, its own dR fits; open markers,
//   lighter shade). Output: <plots>/pbpb_trigger_efficiency/mu4_singles_<v>/mc_based/opposite_sign/closure/closure_vs_centrality_vs_original/
// =================================================================================================
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "dr_correction_sample_cfg.h"
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"

namespace PbPbClosurePlot {
TH2D* Get2(TFile& f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f.Get(n.c_str()));
    if (!h) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: missing " + n + " in " + f.GetName());
    return h;
}
// closure of series k over pair-pT bins [b1, b2] x all eta^pair, conditional error sqrt(A - R B)/D
std::pair<double, double> Closure(TFile& f, const std::string& ver, const std::string& k, int b1, int b2)
{
    const std::string pre = "h_closure_" + ver + "_";
    TH2D* d = Get2(f, pre + "den");
    const int ny = d->GetNbinsY();
    const double D = d->Integral(b1, b2, 1, ny);
    const double N = Get2(f, pre + "num_" + k)->Integral(b1, b2, 1, ny);
    const double A = Get2(f, pre + "A_" + k)->Integral(b1, b2, 1, ny), B = Get2(f, pre + "B_" + k)->Integral(b1, b2, 1, ny);
    const double R = N / D;
    return {R, std::sqrt(std::max(0.0, A - R * B)) / D};
}
// the series (D20) and their legend texts; combo_<key> in the file must match (checked)
struct Series { std::string key, combo, legend; Color_t col; int mk; bool orig = false; };
const std::vector<Series>& AllSeries()
{
    const std::string nom = DrCorrPbPbNominalForm();
    const std::string sys = DrCorrPbPbFormSystForm();
    static const std::vector<Series> v = {
        {"nodr", "", "no #DeltaR correction", kOrange + 7, 22},
        {"optA_nom", nom + "|" + nom + "|A", "#DeltaR-corrected, " + DrCorrFormShortText(nom) + " fits", kBlue + 1, 20},
        {"optA_syst", sys + "|" + sys + "|A", "#DeltaR-corrected, " + DrCorrFormShortText(sys) + " fits (" + DrCorrPbPbFormRoleText(sys) + ")",
         kMagenta + 1, 21}};
    return v;
}
// comparison mode: original vs variant chain, no-dR + nominal form
std::vector<Series> CompareSeries(const std::string& v)
{
    const std::string nom = DrCorrPbPbNominalForm();
    const std::string cnom = nom + "|" + nom + "|A", lnom = "#DeltaR-corrected (" + DrCorrFormShortText(nom) + ")";
    return {{"nodr", "", "no #DeltaR correction, original #varepsilon_{mu4}^{MC}", kOrange + 7, 22, true},
            {"nodr", "", "no #DeltaR correction, #varepsilon_{mu4}^{MC} " + v, kOrange - 3, 26, false},
            {"optA_nom", cnom, lnom + ", original #varepsilon_{mu4}^{MC}", kBlue + 1, 20, true},
            {"optA_nom", cnom, lnom + ", #varepsilon_{mu4}^{MC} " + v, kAzure + 6, 24, false}};
}
// axis-bin version: one line, starred for 50-80 %; the caveat is the corner footnote kCtrFootnote (D3)
std::string CtrAxisLabel(int lo, int hi) { return hi == 80 && DrCorrMCTopClassPartial() ? Form("%d-%d%%*", lo, hi) : Form("%d-%d%%", lo, hi); }
const char* kCtrFootnote = DrCorrMCCtrFootnote();
}  // namespace PbPbClosurePlot

void plot_pbpb_mc_trig_eff_closure(bool compare_original = false)
{
    using namespace PbPbClosurePlot;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    static const ParamsSet pms{};
    const auto& cpt = pms.pair_pt_coarse_bins;
    const int ncp = (int)cpt.size() - 1;
    if (ncp != kDrCorrD20NPtBins) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: pair_pt_coarse_bins != the D20 axis");
    // ranges by coarse-bin INDEX (D20: options A / B act from coarse bin 6 on; 74.24 GeV = the upper edge of bin 6)
    const std::vector<std::pair<int, int>> ranges = {{0, ncp - 2}, {ncp - 3, ncp}, {0, ncp}};   // edge indices into cpt

    const int nctr = DrCorrNCtrClasses(24);
    const std::string mu4v = DrCorrMu4SinglesVariant();
    if (compare_original && mu4v.empty()) throw std::invalid_argument("compare_original needs MCTRIGEFF_MU4_SINGLES_VARIANT (the variant chain)");
    const std::vector<Series> S = compare_original ? CompareSeries(mu4v) : AllSeries();
    std::vector<std::vector<std::vector<std::vector<std::pair<double, double>>>>> C(ranges.size(),
        std::vector<std::vector<std::vector<std::pair<double, double>>>>(2, std::vector<std::vector<std::pair<double, double>>>(S.size(),
        std::vector<std::pair<double, double>>(nctr))));   // [range][version][series][ctr]
    std::vector<int> clo, chi;
    DrCorrSample cfg0;
    auto barrel_edge_of = [](TFile& fe, const std::string& nm) {   // D31: the edge the closure evaluated (stamped by the filler)
        auto* t = dynamic_cast<TNamed*>(fe.Get(DrCorrClosureBarrelEdgeKey()));
        if (!t) throw std::runtime_error(std::string("no ") + DrCorrClosureBarrelEdgeKey() + " in " + nm + " -- rerun FillPbPbMCTrigEffClosure");
        return TString(t->GetTitle()).Atof();
    };
    double barrel_edge = -1.0;
    for (int ib = 0; ib < nctr; ++ib) {
        const DrCorrSample cfg = GetDrCorrSample("overlay", true, 24, ib);
        if (ib == 0) cfg0 = cfg;
        clo.push_back(cfg.ctr_lo); chi.push_back(cfg.ctr_hi);
        const std::string in = DrCorrClosureFile(cfg, true, "_union_d20_" + std::string(DrCorrD18Mode()));
        std::string in_orig = in;
        if (compare_original) {   // the ORIGINAL chain's file: the same identity with the variant env unset
            DrCorrMu4VariantEnvGuard env(true);
            in_orig = DrCorrClosureFile(GetDrCorrSample("overlay", true, 24, ib), true, "_union_d20_" + std::string(DrCorrD18Mode()));
            if (in_orig == in) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: original and variant closure files coincide");
        }
        TFile f(in.c_str(), "READ"), fo(in_orig.c_str(), "READ");
        if (f.IsZombie() || fo.IsZombie()) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: cannot open " + in + " / " + in_orig);
        for (TFile* fx : {&f, &fo}) {
            const double be = barrel_edge_of(*fx, fx->GetName());
            if (barrel_edge < 0.0) barrel_edge = be;
            else if (std::fabs(be - barrel_edge) > 1e-6) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: closures evaluated on different barrel edges");
        }
        for (const auto& s : S) {
            if (s.combo.empty()) continue;
            TFile& fs = s.orig ? fo : f;
            auto* fc = dynamic_cast<TNamed*>(fs.Get(("combo_" + s.key).c_str()));
            if (!fc || std::string(fc->GetTitle()) != s.combo)
                throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: combo_" + s.key + " missing or != " + s.combo + " in " + fs.GetName());
        }
        const TAxis* ax = Get2(f, "h_closure_all_os_den")->GetXaxis();
        {   // both chains must share the pair-pT axis
            const TAxis* axo = Get2(fo, "h_closure_all_os_den")->GetXaxis();
            if (axo->GetNbins() != ax->GetNbins() || std::fabs(axo->GetXmin() - ax->GetXmin()) > 1e-9 || std::fabs(axo->GetXmax() - ax->GetXmax()) > 1e-9)
                throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: closure axes differ between the chains");
        }
        auto edge_bin = [&](double e, bool upper) {
            for (int b = 1; b <= ax->GetNbins() + 1; ++b)
                if (std::fabs(ax->GetBinLowEdge(b) - e) < 1e-6 * e) return upper ? b - 1 : b;
            throw std::runtime_error(Form("plot_pbpb_mc_trig_eff_closure: coarse edge %g is not a closure-axis edge", e));
        };
        for (size_t ir = 0; ir < ranges.size(); ++ir) {
            const int b1 = edge_bin(cpt.at(ranges[ir].first), false), b2 = edge_bin(cpt.at(ranges[ir].second), true);
            for (int iv = 0; iv < 2; ++iv)
                for (size_t k = 0; k < S.size(); ++k) C[ir][iv][k][ib] = Closure(S[k].orig ? fo : f, iv == 0 ? "all_os" : "signal", S[k].key, b1, b2);
        }
    }

    const std::string sdir = DrCorrD18PlotBase(cfg0, true) + "opposite_sign/closure/" + (compare_original ? "closure_vs_centrality_vs_original/" : "closure_vs_centrality/");
    if (sdir.rfind("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/", 0) != 0) throw std::runtime_error("output outside the data area: " + sdir);
    gSystem->mkdir(sdir.c_str(), kTRUE);
    const char* vname[2] = {"all opposite-sign pairs", "single-b signal region"};
    const std::vector<std::string> cA = DrCorrD20CellText(barrel_edge);
    for (size_t ir = 0; ir < ranges.size(); ++ir) {
        const double plo = cpt.at(ranges[ir].first), phi = cpt.at(ranges[ir].second);
        TCanvas c(Form("c_incl_%zu", ir), "", 1800, 900);
        TPad top("top", "", 0, 0.76, 1, 1); top.Draw();
        TPad left("left", "", 0, 0, 0.5, 0.76); left.Draw();
        TPad right("right", "", 0.5, 0, 1, 0.76); right.Draw();
        std::vector<TObject*> keep;
        std::vector<TGraphErrors*> legg;
        for (int iv = 0; iv < 2; ++iv) {
            TPad& p = iv == 0 ? left : right;
            p.cd(); p.SetLeftMargin(0.14); p.SetBottomMargin(0.12); p.SetRightMargin(0.03); p.SetTopMargin(0.08);
            double lo = 1.0, hi = 1.0;
            for (size_t k = 0; k < S.size(); ++k)
                for (int ib = 0; ib < nctr; ++ib) { lo = std::min(lo, C[ir][iv][k][ib].first - C[ir][iv][k][ib].second); hi = std::max(hi, C[ir][iv][k][ib].first + C[ir][iv][k][ib].second); }
            const double pad = 0.15 * (hi - lo) + 0.005;
            auto* fr = new TH1D(Form("fr%zu_%d", ir, iv), ";Occupancy centrality class;#Sigma_{fired} w_{MC}/p / #Sigma_{all} w_{MC}", nctr, 0, nctr);
            fr->SetDirectory(nullptr); keep.push_back(fr);
            for (int ib = 0; ib < nctr; ++ib) fr->GetXaxis()->SetBinLabel(ib + 1, CtrAxisLabel(clo[ib], chi[ib]).c_str());
            fr->GetYaxis()->SetRangeUser(lo - pad, hi + pad);
            fr->GetXaxis()->SetLabelSize(0.050); fr->GetYaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetTitleSize(0.045);
            fr->GetXaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleOffset(1.45);
            fr->Draw("AXIS");
            auto* l = new TLine(0, 1, nctr, 1); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); keep.push_back(l);
            for (size_t k = 0; k < S.size(); ++k) {
                auto* g = new TGraphErrors();
                for (int ib = 0; ib < nctr; ++ib) {
                    g->SetPoint(ib, ib + (compare_original ? 0.2 + 0.2 * k : 0.35 + 0.15 * k), C[ir][iv][k][ib].first);
                    g->SetPointError(ib, 0, C[ir][iv][k][ib].second);
                }
                g->SetMarkerStyle(S[k].mk); g->SetMarkerColor(S[k].col); g->SetLineColor(S[k].col); g->SetMarkerSize(1.5);
                g->Draw("P SAME"); keep.push_back(g);
                if (iv == 0) legg.push_back(g);
            }
            TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045);
            t.DrawLatex(0.17, 0.86, Form("%s, %.4g < p_{T}^{pair} < %.4g GeV", vname[iv], plo, phi));
            t.SetTextSize(0.035); t.DrawLatex(0.60, 0.15, kCtrFootnote);
        }
        top.cd();
        TLatex h; h.SetNDC(); h.SetTextFont(42);
        h.SetTextSize(0.095);
        h.DrawLatex(0.01, 0.84, "Pythia8 + HIJING overlay, Pb+Pb 2024 conditions, Tight muons, single mu4 (either leg)");
        h.SetTextSize(0.068);
        {
            const std::string nom = DrCorrPbPbNominalForm();
            const std::string sys = DrCorrPbPbFormSystForm();
            h.DrawLatex(0.01, 0.66, ("p = #varepsilon_{#DeltaR}^{single}(#varepsilon_{1}+#varepsilon_{2}) #minus #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}^{cross};   "
                                     + DrCorrFormShortText(nom) + ": " + DrCorrEnhFormEqText(nom)
                                     + (compare_original ? std::string() : ";   " + DrCorrFormShortText(sys) + ": " + DrCorrEnhFormEqText(sys))
                                     + ";   A #geq 0;   #DeltaR < #DeltaR_{1} (first point): min[f(#DeltaR), f(#DeltaR_{1})]").c_str());   // D27
        }
        h.DrawLatex(0.01, 0.50, cA.at(0).c_str());
        h.DrawLatex(0.01, 0.34, (cA.at(1) + ";   " + cA.at(2)).c_str());
        TLegend lg(0.01, 0.0, 0.99, 0.28); lg.SetNColumns(2); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextFont(42); lg.SetTextSize(0.068);
        for (size_t k = 0; k < S.size(); ++k) lg.AddEntry(legg[k], S[k].legend.c_str(), "pe");
        lg.Draw();
        const std::string png = sdir + Form("closure_vs_centrality_pair_pt_%.1f_%.1f.png", plo, phi);
        c.SaveAs(png.c_str());
        for (int iv = 0; iv < 2; ++iv)
            for (size_t k = 0; k < S.size(); ++k) {
                std::cout << Form("%.4g-%.4g GeV | ", plo, phi) << vname[iv] << " | " << S[k].key << (compare_original ? (S[k].orig ? " [original]" : " [" + mu4v + "]") : std::string()) << ":";
                for (int ib = 0; ib < nctr; ++ib) std::cout << Form(" %d-%d%% %.4f+-%.4f", clo[ib], chi[ib], C[ir][iv][k][ib].first, C[ir][iv][k][ib].second);
                std::cout << std::endl;
            }
        for (auto* o : keep) delete o;
    }
}
