// Template-fit category stacks, MC vs data, in the reco fiducial of the template fit
// (docs/tracking/template_fit_analysis_decisions.md TF1-TF8 = the authoritative definitions).
//
// MC = the RECO-SEEDED ntuple-processing output (store_reco_seeded_pairs, "_reco_seeded"): every pair
// of selected reco muons, with per-muon RecoMuonProv (real_pythia / real_hijing / hadronic / fake) and
// TruthMatchGen (generator of the matched particle). NO trigger selection (TF1). Selection = the data
// template-fit selection (RDFBasedHistFilling{PP,PbPb}.cxx `signal_cuts_no_minv`) + the mass window,
// from the shared ParamsSet expressions, + the WP flag; overlay: avg_centrality in [0,5) (D4).
// Data = the template-fit data pass (`low_mass_template_calc`), h1d_crossx_minv_tf_{op,ss}_dsigma[_ctr0_5]:
// trigger-only weight (1/L x w_trig, no w_reco), same selection, TemplateFitMinvBins() axis.
//
// Categories (TF4/TF6/TF7/TF8); muon classes: F = fake, Pr = real Pythia, Ph = Pythia hadronic,
// H = HIJING-matched (real or hadronic):
//   fakes (i)   F-F                              (Pythia weight, TO BE DETERMINED -- TF4)
//   fakes (ii)  F-Pr, F-Ph                       (TF7)
//   fakes (iii) Pr-Pr with truth OUTSIDE the truth fiducial T (TF3/TF6; T as D7 + truth sign = reco sign, TF8)
//   hadronic    Ph-Ph, Ph-Pr
//   Pythia physics: Pr-Pr with truth in T, split by muon_pair_flavor_category
//   EXCLUDED (no template): any pair with an H muon (incl. F-H). Yield written to the table only.
// Normalization: pp -- MC weight [nb] x 1000 -> pb (data dsigma is 1/L_pp in pb^-1). Pb+Pb -- MC weight
// [nb] x f_c sigma_PbPb <T_AA> (D2), derived from PbPbBaseClass crossx factor and PbPbMu4SampledLumiNb so
// it can never drift from the R_AA normalization. Pb+Pb MC = the HIJING-overlay FULL production (D39,
// 2026-11-11; config set b0to12p (D25, since 2026-12-16), 4 isospin beams 4:6:6:9); overlay_test_sample = true selects the
// LEGACY test sample (pp beam only, few-% isospin mismatch).
//
// Usage: root -l -b -q 'plot_template_fit_category_stacks.cxx+("pp24", true)'      (or "pbpb24")
//        root -l -b -q 'plot_template_fit_category_stacks.cxx+("pbpb24", true, true)' (legacy overlay TEST sample)

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <THStack.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TArrow.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../MuonObjectsParamsAndHelpers/Muon.h"
#include "../../MuonObjectsParamsAndHelpers/muon_pair_enums_MC.h"
#include "../../MuonObjectsParamsAndHelpers/PbPbBaseClass.h"
#include "../../Utilities/PbPbSampledLumi.h"

namespace {

enum Cat { kFakeFF, kFakeFP, kFakeOutT, kHadronic, kSingleB, kBB, kCC, kBC, kReso, kOther, kNCat };
const int kExclHijing = -1;   // >= 1 HIJING-matched muon: no template (TF4)
const int kExclUnknown = -2;  // overlay hadronic muon with no generator (matched index not stored)

struct CatStyle { const char* label; int color; };
const CatStyle kStyle[kNCat] = {
    {"fake: unmatched + unmatched",     kAzure - 9},
    {"fake: unmatched + Pythia",        kAzure + 1},
    {"fake: Pythia, out of truth fid.", kBlue + 2},
    {"hadronic (Pythia)",               kCyan - 7},
    {"single-b",                        kRed + 1},
    {"b#bar{b}",                        kOrange + 7},
    {"c#bar{c}",                        kOrange - 3},
    {"b + c",                           kYellow - 3},
    {"resonance",                       kMagenta - 4},
    {"other Pythia",                    kGreen - 6}};

enum MuCls { kF, kPr, kPh, kH, kUnk };

// per-muon class from the NTP provenance fields (pp: no HIJING exists, so a hadronic muon whose
// matched index is not stored is still Pythia; overlay: unknown -> excluded and counted)
int MuonClass(int prov, int gen, bool is_overlay) {
    if (prov == RecoMuonProv::fake)        return kF;
    if (prov == RecoMuonProv::real_pythia) return kPr;
    if (prov == RecoMuonProv::real_hijing) return kH;
    if (prov == RecoMuonProv::hadronic) {
        if (gen == TruthMatchGen::pythia) return kPh;
        if (gen == TruthMatchGen::hijing) return kH;
        return is_overlay ? kUnk : kPh;
    }
    throw std::runtime_error("MuonClass: unset reco_prov (not a reco-seeded file?)");
}

int PairCategory(int c1, int c2, bool in_T, int flavor) {
    if (c1 == kH || c2 == kH) return kExclHijing;
    if (c1 == kUnk || c2 == kUnk) return kExclUnknown;
    if (c1 == kF && c2 == kF) return kFakeFF;
    if (c1 == kF || c2 == kF) return kFakeFP;                       // partner is Pr or Ph (TF7)
    if (c1 == kPr && c2 == kPr) {
        if (!in_T) return kFakeOutT;
        switch (flavor) {
        case pair_flavor_index::from_single_b: return kSingleB;
        case pair_flavor_index::bb:            return kBB;
        case pair_flavor_index::cc:            return kCC;
        case pair_flavor_index::one_b_one_c:   return kBC;
        case pair_flavor_index::from_resonance:
        case pair_flavor_index::resonance_contaminated: return kReso;
        default:                               return kOther;   // photon splitting, DY, other flavors (incl. Pythia combinatorics)
        }
    }
    return kHadronic;                                               // Ph-Ph or Ph-Pr
}

TH1D* GetHist(TFile& f, const std::string& name) {
    auto* h = dynamic_cast<TH1D*>(f.Get(name.c_str()));
    if (!h) throw std::runtime_error("missing histogram " + name + " in " + f.GetName());
    h = (TH1D*)h->Clone((name + "_c").c_str());
    h->SetDirectory(nullptr);
    return h;
}

void CheckSameAxis(const TH1D* a, const std::vector<double>& e) {
    if (a->GetNbinsX() != (int)e.size() - 1) throw std::runtime_error("data axis: wrong number of bins");
    for (int i = 0; i <= a->GetNbinsX(); ++i)
        if (std::fabs(a->GetXaxis()->GetBinUpEdge(i) - e[i]) > 1e-9 * std::max(1.0, std::fabs(e[i])))
            throw std::runtime_error("data axis: edge mismatch vs ParamsSet::TemplateFitMinvBins()");
}

void StyleStackAxes(THStack* st, const std::string& unit) {   // after Draw (the axes exist only then)
    st->GetXaxis()->SetTitle("#it{m}_{#mu#mu} [GeV]");
    st->GetYaxis()->SetTitle(Form("d#sigma/d#it{m}_{#mu#mu} [%s GeV^{-1}]", unit.c_str()));
    st->GetXaxis()->SetTitleSize(0.05); st->GetYaxis()->SetTitleSize(0.05);
    st->GetXaxis()->SetLabelSize(0.045); st->GetYaxis()->SetLabelSize(0.045);
    st->GetYaxis()->SetTitleOffset(1.45); st->GetYaxis()->SetMaxDigits(3);
}

} // namespace

void plot_template_fit_category_stacks(const std::string& system = "pp24", bool use_tight = true,
                                       bool overlay_test_sample = false) {
    gStyle->SetOptStat(0);
    gStyle->SetHatchesLineWidth(1);
    TH1::AddDirectory(kFALSE);   // clones must not attach to the files RDataFrame opens and closes
    const bool is_pp = (system == "pp24");
    int pbpb_year = 0;
    if (!is_pp) {
        if (system.rfind("pbpb", 0) != 0) throw std::runtime_error("system must be pp24 or pbpbYY");
        pbpb_year = std::stoi(system.substr(4));
    }
    const std::string wp = use_tight ? "tight" : "medium";
    const int ctr_lo = 0, ctr_hi = 5;   // D4: MC and data in 0-5 %
    // TODO (D39a, future agent): Pb+Pb in every centrality bin over 0-80 % (the FULL overlay covers b 0-12 fm).

    // ---- inputs ----
    const FullSimSampleType st = is_pp ? FullSimSampleType::pp : FullSimSampleType::hijing;
    if (is_pp && overlay_test_sample) throw std::runtime_error("overlay_test_sample applies to Pb+Pb only");
    // pp: the pp24 FULL sample; Pb+Pb: the HIJING-overlay FULL production (reco-seeded NTP mode
    // run_pythia_fullsim_overlay_full_sample.sh reco_seeded b0to12p + hadd), or the legacy TEST sample.
    const std::string mc_file = is_pp
        ? FullSimSampleInputDir(st, /*is_test_sample=*/false) + "muon_pairs_pythia_fullsim_"
              + FullSimSampleLabel(st) + "_no_data_resonance_cuts_reco_seeded_full.root"
        : FullSimOverlayNtpFile(overlay_test_sample, pbpb_year, "_reco_seeded", false, "");
    const std::string data_dir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
    const std::string data_file = is_pp
        ? data_dir + "pp_2024/histograms_real_pairs_pp_2024_2mu4_nominal_template_fit.root"
        : data_dir + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_no_trg_plots_nominal_template_fit.root", pbpb_year, pbpb_year);
    if (!use_tight) throw std::runtime_error("data template-fit pass is filled for the Tight WP only; Medium needs its own data pass");
    const std::string ctr_sfx = is_pp ? "" : Form("_ctr%d_%d", ctr_lo, ctr_hi);
    std::cout << "[io] MC   " << mc_file << "\n[io] data " << data_file << "\n";

    // ---- MC normalization to the data dsigma unit ----
    double mc_scale = 1.0;
    std::string unit;
    if (is_pp) { mc_scale = 1000.0; unit = "pb"; }    // AMI weight nb -> pb
    else {
        struct NormTag {};   // PbPbBaseClass is CRTP; its crossx-factor makers are static
        std::vector<double> cf;
        switch (pbpb_year) {
        case 23: cf = PbPbBaseClass<NormTag>::make_crossx_factors_pbpb_2023(); break;
        case 24: cf = PbPbBaseClass<NormTag>::make_crossx_factors_pbpb_2024(); break;
        case 25: cf = PbPbBaseClass<NormTag>::make_crossx_factors_pbpb_2025(); break;
        case 26: cf = PbPbBaseClass<NormTag>::make_crossx_factors_pbpb_2026(); break;
        default: throw std::runtime_error("no Pb+Pb crossx factors for year " + std::to_string(pbpb_year));
        }
        // crossx factor_c = 1 / (f_c sigma_PbPb[mb] <T_AA>_c[mb^-1] L[nb^-1]/1000)  =>  f_c sigma <T_AA> = 1000/(cf_c L)
        mc_scale = 1000.0 / (cf.at(0) * PbPbMu4SampledLumiNb(pbpb_year));
        unit = "nb";
        // OPEN (user decision pending, 2026-11-11): the overlay weight sums to sigma_NN over the WHOLE config
        // set (N(beam, slice) over b 0-12 fm for the FULL production, b 0-5 fm for the TEST sample), so the
        // MC selected in [ctr_lo, ctr_hi) carries an extra factor P_MC(centrality bin | set), which depends on
        // the set's b composition and is NOT removed here (unchanged from the test-sample code). Whether to
        // normalize per centrality bin (divide by the MC centrality fraction, or by a per-(beam, slice, b)
        // geometric weight) is a physics normalization choice -- not decided in code.
        // Until it is decided, the FULL production (whose 0-5 % fraction differs a lot from the 0-5 fm test sample's)
        // is REFUSED instead of silently drawn with a changed normalization (review 2026-11-11); opt in explicitly.
        if (!overlay_test_sample && !gSystem->Getenv("TEMPLATE_FIT_OVERLAY_FULL_NORM_ACK"))
            throw std::runtime_error("plot_template_fit_category_stacks: the Pb+Pb MC normalization of a centrality-selected "
                                     "FULL-overlay sample is an OPEN user decision (P_MC(bin|set) factor, see mc_scale); set "
                                     "TEMPLATE_FIT_OVERLAY_FULL_NORM_ACK=1 to draw it anyway, or pass overlay_test_sample=true");
    }
    std::cout << "[norm] MC scale = " << mc_scale << (is_pp ? " (nb->pb)" : " (f_c sigma_PbPb <T_AA>, 0-5 %)") << "\n";

    // ---- selection strings (shared ParamsSet expressions; mirrors the data template-fit pass) ----
    const std::string reco_sel = std::string(use_tight ? "pair_pass_tight" : "pair_pass_medium") + " && "
        + ParamsSet::SignalMinvCutExpr("minv") + " && "
        + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
        + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
        + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
        + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
    // truth fiducial T (D7 + TF8: truth sign = reco sign); evaluated for Pr-Pr pairs only. D7's T also
    // requires the truth pair on the reco-eff grid: truth pair pT below the last canonical coarse edge
    // (fill_pp24_fullsim_pair_bin_migration.C `inT`); the eta / mass grid edges coincide with the cuts.
    const ParamsSet pms;
    const std::string in_T = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
        + ParamsSet::SignalPairPtCutExpr("truth_pair_pt") + " && "
        + Form("(truth_pair_pt < %.10g)", pms.pair_pt_coarse_bins.back()) + " && "
        + ParamsSet::PairFiducialEtaCutExpr("truth_pair_eta") + " && "
        + ParamsSet::SingleMuTruthPtCutExpr("m1.truth_pt", "m2.truth_pt") + " && "
        + ParamsSet::SingleMuTruthEtaCutExpr("m1.truth_eta", "m2.truth_eta") + " && "
        + "(m1.truth_charge * m2.truth_charge * m1.charge * m2.charge > 0)";

    const std::vector<double> m26 = ParamsSet::TemplateFitMinvBins(1);
    TFile fd(data_file.c_str());
    if (fd.IsZombie()) throw std::runtime_error("cannot open " + data_file);

    // FULL overlay -> its own leaf (system + "_full"), so it never overwrites the legacy TEST-sample stacks.
    const std::string out_dir = data_dir + "plots/template_fitting/template_fit_categories_20261015/" + system
                              + (is_pp || overlay_test_sample ? "" : "_full") + "/" + wp + "/";
    gSystem->mkdir(out_dir.c_str(), kTRUE);
    std::ostringstream tab;   // written to category_yields.txt only after every event loop succeeded
    tab << "# " << system << " " << wp << "  reco fiducial (template-fit selection + mass window "
        << ParamsSet::signal_minv_min << "-" << ParamsSet::signal_minv_max << " GeV)"
        << (is_pp ? "" : "  centrality 0-5 %") << "\n# MC: " << mc_file << "\n# data: " << data_file
        << "\n# sigma in " << unit << " (MC x " << mc_scale << ")\n";

    struct SignResult { std::vector<TH1D*> h; TH1D* data; double excl_hijing, excl_unknown, all; long n_unknown; };
    std::map<std::string, SignResult> res;
    const bool is_overlay = !is_pp;

    ROOT::EnableImplicitMT();
    for (const std::string sgn : {"op", "ss"}) {
        const std::string tree = (sgn == "op") ? "muon_pair_tree_sign2" : "muon_pair_tree_sign1";   // sign2 = OS, sign1 = SS
        ROOT::RDataFrame df0(tree, mc_file);
        ROOT::RDF::RNode df = df0.Filter(reco_sel, "reco fiducial");
        if (is_overlay) df = df.Filter([ctr_lo, ctr_hi](int c) { return c >= ctr_lo && c < ctr_hi; }, {"avg_centrality"});
        auto dfc = df
            .Define("c1", [is_overlay](int p, int g) { return MuonClass(p, g, is_overlay); }, {"m1.reco_prov", "m1.truth_match_gen"})
            .Define("c2", [is_overlay](int p, int g) { return MuonClass(p, g, is_overlay); }, {"m2.reco_prov", "m2.truth_match_gen"})
            .Define("in_T", in_T)
            .Define("cat", PairCategory, {"c1", "c2", "in_T", "muon_pair_flavor_category"})
            .Define("w_plot", [mc_scale](double w) { return w * mc_scale; }, {"weight"});

        SignResult r;
        std::vector<ROOT::RDF::RResultPtr<TH1D>> hp;
        for (int k = 0; k < kNCat; ++k)
            hp.push_back(dfc.Filter([k](int c) { return c == k; }, {"cat"})
                .Histo1D(ROOT::RDF::TH1DModel(Form("h_%s_%d", sgn.c_str(), k), "", (int)m26.size() - 1, m26.data()), "minv", "w_plot"));
        auto s_excl = dfc.Filter([](int c) { return c == kExclHijing; }, {"cat"}).Sum<double>("w_plot");
        auto s_unk  = dfc.Filter([](int c) { return c == kExclUnknown; }, {"cat"}).Sum<double>("w_plot");
        auto n_unk  = dfc.Filter([](int c) { return c == kExclUnknown; }, {"cat"}).Count();
        auto s_all  = dfc.Sum<double>("w_plot");
        for (int k = 0; k < kNCat; ++k) { r.h.push_back((TH1D*)hp[k]->Clone(Form("hc_%s_%d", sgn.c_str(), k))); r.h.back()->SetDirectory(nullptr); }
        r.excl_hijing = *s_excl; r.excl_unknown = *s_unk; r.n_unknown = *n_unk; r.all = *s_all;
        r.data = GetHist(fd, "h1d_crossx_minv_tf_" + sgn + "_dsigma" + ctr_sfx);
        CheckSameAxis(r.data, m26);
        res[sgn] = r;

        double tot = 0; for (auto* h : r.h) tot += h->Integral(0, h->GetNbinsX() + 1);
        tab << "\n## " << (sgn == "op" ? "opposite sign" : "same sign") << "\n";
        for (int k = 0; k < kNCat; ++k) {
            const double v = r.h[k]->Integral(0, r.h[k]->GetNbinsX() + 1);
            tab << Form("  %-36s %12.5g  %6.2f %%\n", kStyle[k].label, v, tot > 0 ? 100. * v / tot : 0.);
        }
        tab << Form("  %-36s %12.5g\n", "templated MC total", tot);
        tab << Form("  %-36s %12.5g  (%.2f %% of all reco pairs)\n", "EXCLUDED: >=1 HIJING muon", r.excl_hijing, r.all > 0 ? 100. * r.excl_hijing / r.all : 0.);
        tab << Form("  %-36s %12.5g  (%ld pairs)\n", "EXCLUDED: hadronic, generator unknown", r.excl_unknown, r.n_unknown);
        const double dsum = r.data->Integral(0, r.data->GetNbinsX() + 1);
        tab << Form("  %-36s %12.5g   data/MC = %.3f\n", "data", dsum, tot > 0 ? dsum / tot : 0.);
    }
    { std::ofstream ft(out_dir + "category_yields.txt"); ft << tab.str(); }

    // ---- plots: 26-bin and 13-bin (merged pairs) views (TF5) ----
    const std::string sys_label = is_pp ? "#it{pp} 2024, #sqrt{#it{s}} = 5.36 TeV"
                                        : Form("Pb+Pb 20%d, 0#minus5%%; MC #times #LT#it{T}_{AA}#GT", pbpb_year);
    for (int merge : {1, 2}) {
        const int nb = ParamsSet::N_TEMPLATE_FIT_MINV_BINS / merge;
        const std::string tag = "_m" + std::to_string(nb);

        // ===== category stack vs data =====
        // upper pad: stack vs data; lower pad: data / templated MC total (the stack is NOT renormalized)
        TCanvas c("c_cat", "", 1500, 950);
        c.Divide(2, 1);
        std::vector<std::unique_ptr<TObject>> keep;
        for (int ip = 0; ip < 2; ++ip) {
            const std::string sgn = ip == 0 ? "op" : "ss";
            const SignResult& r = res.at(sgn);
            c.cd(ip + 1);
            const double ysplit = 0.30;
            auto* up = new TPad(Form("up_%s_%d", sgn.c_str(), merge), "", 0, ysplit, 1, 1);
            auto* dn = new TPad(Form("dn_%s_%d", sgn.c_str(), merge), "", 0, 0, 1, ysplit);
            up->SetLeftMargin(0.15); up->SetRightMargin(0.03); up->SetTopMargin(0.05); up->SetBottomMargin(0.02);
            dn->SetLeftMargin(0.15); dn->SetRightMargin(0.03); dn->SetTopMargin(0.03); dn->SetBottomMargin(0.33);
            up->Draw(); dn->Draw();
            up->cd();
            std::vector<TH1D*> hs;
            for (int k = 0; k < kNCat; ++k) {
                auto* h = (TH1D*)r.h[k]->Clone(Form("hs_%s_%d_%d", sgn.c_str(), k, merge));
                h->SetDirectory(nullptr);
                if (merge > 1) h->Rebin(merge);
                h->Scale(1.0, "width");
                h->SetFillColor(kStyle[k].color); h->SetLineColor(kStyle[k].color); h->SetLineWidth(1);
                hs.push_back(h); keep.emplace_back(h);
            }
            // THStack, LINEAR y (user request); ordered by integral ascending: smallest at the bottom
            std::vector<int> order(kNCat); for (int k = 0; k < kNCat; ++k) order[k] = k;
            // order by sigma: the hists are width-scaled and the mass bins are not uniform
            std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return hs[a]->Integral("width") < hs[b]->Integral("width"); });
            auto* stack = new THStack(Form("st_%s_%d", sgn.c_str(), merge), "");
            keep.emplace_back(stack);
            auto* tot = (TH1D*)hs[0]->Clone(Form("tot_%s_%d", sgn.c_str(), merge)); tot->Reset(); keep.emplace_back(tot);
            for (int k : order) { if (hs[k]->Integral() > 0) stack->Add(hs[k], "hist"); tot->Add(hs[k]); }
            auto* data = (TH1D*)r.data->Clone(Form("d_%s_%d", sgn.c_str(), merge)); data->SetDirectory(nullptr); keep.emplace_back(data);
            if (merge > 1) data->Rebin(merge);
            data->Scale(1.0, "width");
            data->SetMarkerStyle(20); data->SetMarkerSize(1.0); data->SetLineColor(kBlack);

            double ymax = 0;
            for (int b = 1; b <= tot->GetNbinsX(); ++b)
                ymax = std::max({ymax, tot->GetBinContent(b) + tot->GetBinError(b), data->GetBinContent(b) + data->GetBinError(b)});
            stack->SetMaximum(ymax * 2.3); stack->SetMinimum(0);   // headroom for header + legend
            stack->Draw("hist");
            StyleStackAxes(stack, unit);
            stack->GetXaxis()->SetLabelSize(0); stack->GetXaxis()->SetTitleSize(0);   // x axis on the ratio pad
            auto* band = (TH1D*)tot->Clone(Form("band_%s_%d", sgn.c_str(), merge)); keep.emplace_back(band);
            band->SetFillStyle(3354); band->SetFillColor(kGray + 2); band->SetMarkerSize(0); band->SetLineWidth(0);
            band->Draw("E2 same");
            data->Draw("E1 same");
            gPad->RedrawAxis();

            TLatex l; l.SetNDC(); l.SetTextFont(42);
            l.SetTextSize(0.048); l.DrawLatex(0.19, 0.885, "#bf{#it{ATLAS}} Internal");
            l.SetTextSize(0.038); l.DrawLatex(0.19, 0.835, sys_label.c_str());
            const double int_ratio = data->Integral("width") / tot->Integral("width");
            // the integral ratio is shown (and labelled) in the ratio pad only
            l.SetTextAlign(31);
            l.DrawLatex(0.95, 0.885, ip == 0 ? "Opposite sign" : "Same sign");

            auto* lg = new TLegend(0.17, 0.47, 0.97, 0.76); keep.emplace_back(lg);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.030); lg->SetNColumns(2);
            lg->SetColumnSeparation(0.02); lg->SetMargin(0.15);
            lg->AddEntry(data, "data (trigger-corrected)", "pe");
            for (int i = kNCat - 1; i >= 0; --i) { const int k = order[i]; if (hs[k]->Integral() > 0) lg->AddEntry(hs[k], kStyle[k].label, "f"); }
            lg->AddEntry(band, "MC stat. unc.", "f");
            lg->Draw();

            // ---- ratio pad: data / templated MC total (data stat. errors), line at 1, dashed line at the integral ratio
            dn->cd();
            auto* rat = (TH1D*)data->Clone(Form("rat_%s_%d", sgn.c_str(), merge)); keep.emplace_back(rat);
            double rlo = std::min(1.0, int_ratio), rhi = std::max(1.0, int_ratio);
            for (int b = 1; b <= rat->GetNbinsX(); ++b) {
                const double m = tot->GetBinContent(b);
                rat->SetBinContent(b, m > 0 ? data->GetBinContent(b) / m : 0.);
                rat->SetBinError(b, m > 0 ? data->GetBinError(b) / m : 0.);
                if (m > 0) { rlo = std::min(rlo, rat->GetBinContent(b)); rhi = std::max(rhi, rat->GetBinContent(b)); }
            }
            // y range from the central values, capped at 3x the integral ratio; the top 0.6 of the span is legend
            // space. Points beyond the cap are not drawn as markers but as an up arrow ending at the cap.
            rhi = std::min(rhi, 3.0 * std::max(1.0, int_ratio));
            const double rspan = rhi - rlo;
            const double ymin_r = std::max(0.0, rlo - 0.20 * rspan), ymax_r = rhi + 0.60 * rspan;
            std::vector<int> off_scale;
            for (int b = 1; b <= rat->GetNbinsX(); ++b)
                if (tot->GetBinContent(b) > 0 && (rat->GetBinContent(b) > rhi * (1 + 1e-9) || rat->GetBinContent(b) < ymin_r)) {
                    off_scale.push_back(b); rat->SetBinContent(b, -1e30); rat->SetBinError(b, 0.);   // below the axis: not drawn
                }
            rat->GetYaxis()->SetRangeUser(ymin_r, ymax_r);
            rat->GetYaxis()->SetTitle("data / MC"); rat->GetYaxis()->SetNdivisions(505); rat->GetYaxis()->CenterTitle();
            rat->GetYaxis()->SetTitleSize(0.11); rat->GetYaxis()->SetLabelSize(0.10); rat->GetYaxis()->SetTitleOffset(0.62);
            rat->GetXaxis()->SetTitle("#it{m}_{#mu#mu} [GeV]"); rat->GetXaxis()->SetTitleSize(0.12); rat->GetXaxis()->SetLabelSize(0.105);
            rat->GetXaxis()->SetTitleOffset(1.1); rat->GetXaxis()->SetTickLength(0.07);
            rat->Draw("E1");
            const double xlo = rat->GetXaxis()->GetXmin(), xhi = rat->GetXaxis()->GetXmax();
            auto* l1 = new TLine(xlo, 1, xhi, 1); keep.emplace_back(l1); l1->SetLineColor(kGray + 2); l1->Draw();
            auto* li = new TLine(xlo, int_ratio, xhi, int_ratio); keep.emplace_back(li); li->SetLineStyle(2); li->SetLineWidth(2); li->SetLineColor(kRed + 1); li->Draw();
            rat->Draw("E1 same");
            for (int b : off_scale) {
                const double x = rat->GetBinCenter(b), up_dir = data->GetBinContent(b) > 0 ? 1. : -1.;
                const double ytip = up_dir > 0 ? rhi : ymin_r, ytail = ytip - up_dir * 0.30 * rspan;
                auto* a = new TArrow(x, ytail, x, ytip, 0.012, "|>"); keep.emplace_back(a); a->SetLineWidth(2); a->Draw();
            }
            auto* lgr = new TLegend(0.50, 0.78, 0.96, 0.95); keep.emplace_back(lgr);
            lgr->SetBorderSize(0); lgr->SetFillStyle(0); lgr->SetTextSize(0.085); lgr->SetMargin(0.18);
            lgr->AddEntry(li, Form("data / MC integral = %.2f", int_ratio), "l");
            lgr->Draw();
            dn->RedrawAxis();
        }
        c.SaveAs((out_dir + "category_stack_vs_data" + tag + ".png").c_str());

        // ===== provenance stack (MC only): the template categories of TF4 =====
        TCanvas cp("c_prov", "", 1500, 700);
        cp.Divide(2, 1);
        struct Grp { const char* label; int color; std::vector<int> cats; };
        const std::vector<Grp> grps = {
            {"fake: unmatched + unmatched",     kAzure - 9, {kFakeFF}},
            {"fake: unmatched + Pythia",        kAzure + 1, {kFakeFP}},
            {"fake: Pythia, out of truth fid.", kBlue + 2,  {kFakeOutT}},
            {"hadronic (Pythia)",               kCyan - 7,  {kHadronic}},
            {"Pythia, in truth fid.",           kGray,      {kSingleB, kBB, kCC, kBC, kReso, kOther}}};
        for (int ip = 0; ip < 2; ++ip) {
            const std::string sgn = ip == 0 ? "op" : "ss";
            const SignResult& r = res.at(sgn);
            cp.cd(ip + 1);
            gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05); gPad->SetBottomMargin(0.12);
            std::vector<TH1D*> hg;
            double gtot = 0;
            for (size_t g = 0; g < grps.size(); ++g) {
                auto* h = (TH1D*)r.h[grps[g].cats[0]]->Clone(Form("hg_%s_%zu_%d", sgn.c_str(), g, merge)); h->SetDirectory(nullptr); h->Reset();
                for (int k : grps[g].cats) h->Add(r.h[k]);
                if (merge > 1) h->Rebin(merge);
                h->Scale(1.0, "width");
                h->SetFillColor(grps[g].color); h->SetLineColor(kBlack); h->SetLineWidth(1);
                hg.push_back(h); keep.emplace_back(h); gtot += h->Integral("width");
            }
            std::vector<int> order(grps.size()); for (size_t g = 0; g < grps.size(); ++g) order[g] = g;
            std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return hg[a]->Integral("width") < hg[b]->Integral("width"); });
            auto* stack = new THStack(Form("sp_%s_%d", sgn.c_str(), merge), ""); keep.emplace_back(stack);
            auto* tot = (TH1D*)hg[0]->Clone(Form("tp_%s_%d", sgn.c_str(), merge)); tot->Reset(); keep.emplace_back(tot);
            for (int g : order) { stack->Add(hg[g], "hist"); tot->Add(hg[g]); }
            stack->SetMaximum(tot->GetBinContent(tot->GetMaximumBin()) * 2.1); stack->SetMinimum(0);
            stack->Draw("hist");
            StyleStackAxes(stack, unit);
            gPad->RedrawAxis();
            TLatex l; l.SetNDC(); l.SetTextFont(42);
            l.SetTextSize(0.048); l.DrawLatex(0.19, 0.885, "#bf{#it{ATLAS}} Simulation Internal");
            l.SetTextSize(0.038); l.DrawLatex(0.19, 0.835, (is_pp ? std::string("Pythia8, #it{pp} 2024 conditions")
                                                                  : Form("Pythia8 + HIJING, Pb+Pb 20%d, 0#minus5%%", pbpb_year)).c_str());
            l.SetTextAlign(31);
            l.DrawLatex(0.95, 0.885, ip == 0 ? "Opposite sign" : "Same sign");
            auto* lg = new TLegend(0.37, 0.52, 0.97, 0.81); keep.emplace_back(lg);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.031);
            for (int i = (int)grps.size() - 1; i >= 0; --i) {
                const int g = order[i];
                lg->AddEntry(hg[g], Form("%s: %.1f%%", grps[g].label, gtot > 0 ? 100. * hg[g]->Integral("width") / gtot : 0.), "f");
            }
            lg->Draw();
        }
        cp.SaveAs((out_dir + "provenance_stack" + tag + ".png").c_str());
    }
    std::cout << "[out] " << out_dir << "\n";
}
