// =============================================================================
// FillPbPbMCTrigEffClosure.cxx
//
// MC CLOSURE of the Pb+Pb single-mu4 (UNION) trigger correction on the HIJING-overlay FULL production, ONE FCal
// centrality bin per run (docs/tracking/pbpb_overlay_full_efficiencies.md, Physics Procedure §2 / §3d; user 2026-11-12).
//
// Pb+Pb pairs are triggered by mu4 on AT LEAST ONE leg. The per-pair trigger probability the analysis applies is
//       p = eps_dR^single(dR) (eps1 + eps2) - eps1 * eps2 * eps_dR^cross(dR; pair pT, eta^pair)   (NOMINAL "full", user 2026-11-13;
//           the first version with eps_dR^single == 1 and the pp-shape cascade is kept as series "cascade")
// eps_j = the overlay MC single-muon mu4 turn-on of leg j (0.1 q*eta fits, same file Step 3 was inverse-weighted with),
// eps_dR^cross = the Step-3 dR fit cascade of THIS centrality bin (expo -> polyu -> interp -> raw; eps_dR = f, flat f(1)
// above dR = 1: dr_correction_apply.h). The test:
//       C = Sum_{pairs with m1.passmu4 || m2.passmu4} w / p   /   Sum_{all pairs} w   = 1 ?
// in (pair pT, eta^pair) on the CROSSX axes (ParamsSet::pT_bins_150 x the 9 pair_eta_proj_ranges_coarse_incl_gap panels)
// [+ (pair pT, m_mumu) for the signal version, ParamsSet::SignalMinvRecoEffcyBins()],
// for two versions: "all_os" (the Step-3 pair selection) and "signal" (+ the data-like single-b reco signal cuts).
// Series: "cascade" = eps_dR^cross from the pp cascade (expo with the pp A <= 0 restriction), eps_dR^single == 1 (the first
// requested version, kept); "nodr" = eps1 + eps2 - eps1 eps2; "interp" = cross term from the interp tier, no Step 4;
// "full" = NOMINAL (user 2026-11-13): eps_dR^single (eps1 + eps2) - eps1 eps2 eps_dR^cross, both interp (free dR shape).
// Errors: conditional (binomial-correct) as the pp closure: A = Sum_fired a^2, B = Sum_fired a^2 p, a = w/p; the plot
// stage applies SetConditionalRatioErrors (dr_correction_ratio.h).
//
// PROVENANCE: ntuple-processing output only (FullSimOverlayNtpFile(..., "_mc_trig", ...), muon_pair_tree_sign2 = OS);
// selection = MCTrigEffPairSel::Step3PairSelection + the centrality cut on avg_centrality, EXACTLY the Step-3
// population (FillMCTrigEffHists.cxx, overlay branch); weight = `weight` (sigma*eps r_iso w_z w_b, NTP).
// Guards: the singles file must carry the Step-3 file's mu4 form token and forward-exclusion token; the dR fit
// files likewise.
//
// Usage (from Analysis/RDFBasedHistFilling/):
//   root -l -b -q 'FillPbPbMCTrigEffClosure.cxx+(0)'      // 0-5 %;  ctr_bin 0..5 = PbPbBaseClass "default"
// Output: <overlay FULL>/mc_trig_eff/closure/mc_trig_eff_closure_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_union_nocorr.root
// =============================================================================
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TSystem.h>
#include <ROOT/RDataFrame.hxx>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../Utilities/SingleMuEffEvaluator.h"
#include "../Utilities/MCTrigEffPairPtBinning.h"
#include "../Utilities/MCTrigEffPairSelection.h"
#include "../plotting_codes/trig_effcy/mc_based/dr_correction_apply.h"
#include "../Utilities/DrCorrectionCascadeEvaluator.h"
#include "../Utilities/Mu4EffLowPtStitch.h"
#include "CommonEffcyConfig.h"

namespace PbPbClosure {
inline std::vector<double> RangesToEdges(const QEtaBinning& ranges)
{
    std::vector<double> e;
    for (size_t i = 0; i < ranges.size(); ++i) {
        if (i == 0) e.push_back(ranges[i].first);
        else if (std::fabs(ranges[i].first - ranges[i - 1].second) > 1e-6)
            throw std::runtime_error("RangesToEdges: non-contiguous ranges");
        e.push_back(ranges[i].second);
    }
    return e;
}
const char* kPairTree = "muon_pair_tree_sign2";   // opposite sign (the analysis sign)
const char* kSign = "os";
}  // namespace PbPbClosure

void FillPbPbMCTrigEffClosure(int ctr_bin = 0, bool use_tight_wp = true, const std::string& plateau_mode = "nocorr")
{
    using namespace PbPbClosure;
    if (!DrCorrModeNoPlateau(plateau_mode))
        throw std::invalid_argument("FillPbPbMCTrigEffClosure: plateau mode must be nocorr | nocorr_9eta");
    if (MCTrigEffBinning::IsTruth())
        throw std::invalid_argument("FillPbPbMCTrigEffClosure: reco binning space only");

    const DrCorrSample cfg = GetDrCorrSample("overlay", use_tight_wp, 24, ctr_bin);
    const std::string wp_col = use_tight_wp ? "pass_tight" : "pass_medium";
    const std::string pair_file = FullSimOverlayNtpFile(false, 24, "_mc_trig", false, "");
    const std::string ctr_cut = "avg_centrality >= " + std::to_string(cfg.ctr_lo) + " && avg_centrality < " + std::to_string(cfg.ctr_hi);
    std::cout << "\n=========== FillPbPbMCTrigEffClosure: overlay FULL, " << cfg.ctr_lo << "-" << cfg.ctr_hi << " %, "
              << (use_tight_wp ? "Tight" : "Medium") << ", OS, eps_dR mode " << plateau_mode << " ===========\n"
              << "  pair file : " << pair_file << std::endl;

    // ---- axes: the crossx presentation binning (never retyped)
    ParamsSet pms;
    static const CommonEffcyConfig ecfg{};
    const std::vector<double> pt_edges  = pms.pT_bins_150;
    const std::vector<double> eta_edges = RangesToEdges(ecfg.pair_eta_proj_ranges_coarse_incl_gap);

    // ---- efficiencies: eps_MC (overlay fits of this bin) + the Step-3 dR cascade of this bin
    auto* eps = new SingleMuEffEvaluator();
    eps->Load(SingleMuEffEvaluator::Src::kMCDirect, DrCorrSinglesFitFile(cfg, use_tight_wp), false);
    {
        const std::string s3 = DrCorrHistFile(cfg, use_tight_wp, MCTrigEffPairPt::FileSuffix() + "_step3");
        std::unique_ptr<TFile> f3(TFile::Open(s3.c_str(), "READ"));
        if (!f3 || f3->IsZombie()) throw std::runtime_error("FillPbPbMCTrigEffClosure: cannot open Step-3 file " + s3);
        auto* tn = dynamic_cast<TNamed*>(f3->Get(Mu4Stitch::FormKey()));
        const std::string s3_form = tn ? tn->GetTitle() : Mu4Stitch::ReadForm(nullptr);
        if (s3_form != eps->Token())
            throw std::runtime_error("FillPbPbMCTrigEffClosure: Step 3 (" + s3 + ") used mu4 form '" + s3_form
                                     + "', the singles file gives '" + eps->Token() + "'");
        const std::string s3_ex = Mu4FineQEta::ReadExclusion(f3.get()), ap_ex = Mu4FineQEta::ExclusionToken(eps->fine_q_eta);
        if (s3_ex != ap_ex)
            throw std::runtime_error("FillPbPbMCTrigEffClosure: Step 3 forward exclusion '" + s3_ex + "' != '" + ap_ex + "'");
    }
    auto* edr = new DrCorrectionCascadeEvaluator();
    edr->Load(cfg, use_tight_wp, kSign, plateau_mode);
    for (const auto& m : edr->methods) {
        const std::string path = DrCorrFitFile(cfg, use_tight_wp, 3, m, kSign, plateau_mode);
        std::unique_ptr<TFile> ff(TFile::Open(path.c_str(), "READ"));
        if (!ff || ff->IsZombie()) throw std::runtime_error("FillPbPbMCTrigEffClosure: cannot open " + path);
        if (Mu4FineQEta::ReadExclusion(ff.get()) != Mu4FineQEta::ExclusionToken(eps->fine_q_eta) || Mu4Stitch::ReadForm(ff.get()) != eps->Token())
            throw std::runtime_error("FillPbPbMCTrigEffClosure: dR fit file " + path + " has other form/exclusion tokens -- refit");
    }
    // DIAGNOSTIC series (2026-11-12): the `interp` tier ALONE (piecewise interpolation of the measured Step-3 bins, no
    // parametric shape) -- the cascade's expo tier carries the pp shape restriction A <= 0 (correlation = inefficiency),
    // which cannot follow the Pb+Pb small-dR ENHANCEMENT (pbpb_overlay_full_efficiencies.md R4).
    auto* edr_interp = new DrCorrectionEvaluator();
    edr_interp->Load(cfg, use_tight_wp, "interp", kSign, plateau_mode);
    // NOMINAL Pb+Pb series "full" (USER 2026-11-13, D10 of the tracking doc): the complete union weight with the Step-4
    // single-leg factor and a FREE dR shape for both terms (the pp expo restriction A <= 0 does not apply to Pb+Pb):
    //   p = eps_dR^single(dR) (eps1 + eps2) - eps1 eps2 eps_dR^cross(dR),  both = the `interp` tier (raw f, flat f(1) above 1)
    auto* esg_interp = new DrCorrectionEvaluator();
    esg_interp->Load(cfg, use_tight_wp, "interp", kSign, plateau_mode, 4);
    const double pt_lo = edr->pt_cell_edges.front(), pt_hi = edr->pt_cell_edges.back();
    const bool folded = DrCorrModeMergeEta(plateau_mode);
    const double eta_hi = edr->eta_cell_edges.back(), eta_lo = folded ? -eta_hi : edr->eta_cell_edges.front();
    if (std::fabs(pt_edges.front() - pt_lo) > 1e-6 || std::fabs(pt_edges.back() - pt_hi) > 1e-6
        || std::fabs(eta_edges.back() - eta_hi) > 1e-6 || std::fabs(eta_edges.front() - eta_lo) > 1e-6)
        throw std::runtime_error(Form("FillPbPbMCTrigEffClosure: crossx axes [%g,%g]x[%g,%g] != dR cells [%g,%g]x[%g,%g]",
                                      pt_edges.front(), pt_edges.back(), eta_edges.front(), eta_edges.back(), pt_lo, pt_hi, eta_lo, eta_hi));
    std::cout << "  mu4 eps   : " << eps->Token() << "\n  eps_dR    : " << edr->Describe() << std::endl;

    // ---- the pair sample = the Step-3 population of this bin
    ROOT::RDataFrame df(kPairTree, pair_file);
    const std::string pair_wp_col = MCTrigEffPairSel::PairWpBranch(use_tight_wp);
    MCTrigEffPairSel::RequirePairWpColumn(df.GetColumnNames(), pair_wp_col, pair_file + ":" + kPairTree);
    ROOT::RDF::RNode d = df;
    d = d.Alias("pair_wp", pair_wp_col)
         .Alias("m1_pt", "m1.pt").Alias("m1_eta", "m1.eta").Alias("m1_charge", "m1.charge")
         .Alias("m1_wp", "m1." + wp_col).Alias("m1_passmu4", "m1.passmu4")
         .Alias("m1_truth_pt", "m1.truth_pt").Alias("m1_truth_eta", "m1.truth_eta")
         .Alias("m2_pt", "m2.pt").Alias("m2_eta", "m2.eta").Alias("m2_charge", "m2.charge")
         .Alias("m2_wp", "m2." + wp_col).Alias("m2_passmu4", "m2.passmu4")
         .Alias("m2_truth_pt", "m2.truth_pt").Alias("m2_truth_eta", "m2.truth_eta");
    d = MCTrigEffBinning::DefinePairColumns(d);
    const std::string base_sel = MCTrigEffPairSel::Step3PairSelection(true, eps->fine_q_eta) + " && " + ctr_cut;
    d = d.Filter(base_sel, "Step-3 pair selection + centrality");
    d = d.Filter(Form("b_pair_pt >= %.10g && b_pair_pt < %.10g && b_pair_eta >= %.10g && b_pair_eta < %.10g",
                      pt_lo, pt_hi, eta_lo, eta_hi), "inside the dR cells");

    // ---- per-pair union probability and weights (triggered pairs only)
    ROOT::RDF::RNode dn = d.Filter("m1_passmu4 || m2_passmu4", "pair fires single mu4 (union)");
    dn = dn.Define("e1", [eps](float pt, float eta, int q) { return eps->Eval(pt, eta, q); }, {"b1_pt", "b1_eta", "b1_charge"})
           .Define("e2", [eps](float pt, float eta, int q) { return eps->Eval(pt, eta, q); }, {"b2_pt", "b2_eta", "b2_charge"})
           .Define("edr", [edr](float dr, float ppt, float peta) { return edr->Eval(dr, ppt, peta); }, {"b_dr", "b_pair_pt", "b_pair_eta"})
           .Define("edri", [edr_interp](float dr, float ppt, float peta) { return edr_interp->Eval(dr, ppt, peta); }, {"b_dr", "b_pair_pt", "b_pair_eta"})
           .Define("esgi", [esg_interp](float dr, float ppt, float peta) { return esg_interp->Eval(dr, ppt, peta); }, {"b_dr", "b_pair_pt", "b_pair_eta"});
    const std::map<std::string, std::string> pexpr = {{"cascade", "e1 + e2 - e1 * e2 * edr"}, {"nodr", "e1 + e2 - e1 * e2"},
                                                      {"interp", "e1 + e2 - e1 * e2 * edri"},
                                                      {"full", "esgi * (e1 + e2) - e1 * e2 * edri"}};
    for (const auto& [k, e] : pexpr)
        dn = dn.Define("p_" + k, e).Define("w_" + k, "weight / p_" + k)
               .Define("wA_" + k, "w_" + k + " * w_" + k).Define("wB_" + k, "w_" + k + " * w_" + k + " * p_" + k)
               .Define("pgt1_" + k, "p_" + k + " > 1.0 ? 1.0 : 0.0");

    std::map<std::string, ROOT::RDF::RNode> den = {{"all_os", d}, {"signal", d.Filter(MCTrigEffPairSel::SingleBSignalCutsReco(), "signal cuts")}};
    std::map<std::string, ROOT::RDF::RNode> num = {{"all_os", dn}, {"signal", dn.Filter(MCTrigEffPairSel::SingleBSignalCutsReco(), "signal cuts (trig)")}};
    const int npt = (int)pt_edges.size() - 1, net = (int)eta_edges.size() - 1;
    auto model = [&](const std::string& n) {
        return ROOT::RDF::TH2DModel(n.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#Sigma w", npt, pt_edges.data(), net, eta_edges.data());
    };
    std::map<std::string, ROOT::RDF::RResultPtr<TH2D>> h;
    std::map<std::string, ROOT::RDF::RResultPtr<double>> pgt1;
    for (const auto& v : {std::string("all_os"), std::string("signal")}) {
        const std::string pre = "h_closure_" + v + "_";
        h[pre + "den"] = den.at(v).Histo2D(model(pre + "den"), "b_pair_pt", "b_pair_eta", "weight");
        h[pre + "fired"] = num.at(v).Histo2D(model(pre + "fired"), "b_pair_pt", "b_pair_eta", "weight");   // uncorrected (raw trigger eff)
        for (const auto& kv : pexpr) {
            const std::string k = kv.first;
            h[pre + "num_" + k] = num.at(v).Histo2D(model(pre + "num_" + k), "b_pair_pt", "b_pair_eta", "w_" + k);
            h[pre + "A_" + k]   = num.at(v).Histo2D(model(pre + "A_" + k), "b_pair_pt", "b_pair_eta", "wA_" + k);
            h[pre + "B_" + k]   = num.at(v).Histo2D(model(pre + "B_" + k), "b_pair_pt", "b_pair_eta", "wB_" + k);
            pgt1[v + "_" + k] = num.at(v).Sum<double>("pgt1_" + k);
        }
    }
    // MASS VIEW (user 2026-11-14, pp analog FillMCTrigEffClosure.cxx "MASS VIEW"): the same closure on (pT_bins_150 x m_mumu),
    // SIGNAL version only (the all-OS version has no mass window); mass axis = ParamsSet::SignalMinvRecoEffcyBins() (the pp one).
    // Same nodes and weights as the (pT, eta^pair) books above.
    {
        const std::vector<double> m_edges = ParamsSet::SignalMinvRecoEffcyBins();
        const int nm = (int)m_edges.size() - 1;
        auto model_m = [&](const std::string& n) {
            return ROOT::RDF::TH2DModel(n.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV];#Sigma w", npt, pt_edges.data(), nm, m_edges.data());
        };
        const std::string pre = "h_closure_signal_minv_";
        h[pre + "den"] = den.at("signal").Histo2D(model_m(pre + "den"), "b_pair_pt", "b_minv", "weight");
        h[pre + "fired"] = num.at("signal").Histo2D(model_m(pre + "fired"), "b_pair_pt", "b_minv", "weight");
        for (const auto& kv : pexpr) {
            const std::string k = kv.first;
            h[pre + "num_" + k] = num.at("signal").Histo2D(model_m(pre + "num_" + k), "b_pair_pt", "b_minv", "w_" + k);
            h[pre + "A_" + k]   = num.at("signal").Histo2D(model_m(pre + "A_" + k), "b_pair_pt", "b_minv", "wA_" + k);
            h[pre + "B_" + k]   = num.at("signal").Histo2D(model_m(pre + "B_" + k), "b_pair_pt", "b_minv", "wB_" + k);
        }
    }
    auto n_den = den.at("all_os").Count();
    auto n_fired = num.at("all_os").Count();

    const std::string out = DrCorrClosureFile(cfg, use_tight_wp, "_union_" + plateau_mode);
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    // force the event loop BEFORE opening the output (an exception inside the loop must not leave a fresh empty file)
    const unsigned long long nd = *n_den, nf = *n_fired;
    if (nd == 0) throw std::runtime_error("FillPbPbMCTrigEffClosure: no pairs in this centrality bin");
    TFile fo(out.c_str(), "RECREATE");
    if (fo.IsZombie()) throw std::runtime_error("FillPbPbMCTrigEffClosure: cannot write " + out);
    for (auto& kv : h) kv.second->Write(kv.first.c_str());
    TNamed("provenance", Form("pair file %s:%s | selection: %s | weight = MC weight | p(cascade) = e1+e2-e1*e2*eps_dR^cross, "
                              "p(nodr) = e1+e2-e1*e2 | eps_MC: %s (%s) | eps_dR: %s | pairs %llu, fired %llu",
                              pair_file.c_str(), kPairTree, base_sel.c_str(), DrCorrSinglesFitFile(cfg, use_tight_wp).c_str(),
                              eps->Token().c_str(), edr->Describe().c_str(), nd, nf)).Write();
    TNamed("centrality", Form("%d-%d", cfg.ctr_lo, cfg.ctr_hi)).Write();
    MCTrigEffBinning::WriteStamp(&fo);
    Mu4FineQEta::WriteExclusion(&fo, Mu4FineQEta::ExclusionToken(eps->fine_q_eta));
    fo.Close();

    for (const auto& v : {std::string("all_os"), std::string("signal")}) {
        const double D = h.at("h_closure_" + v + "_den")->Integral(), F = h.at("h_closure_" + v + "_fired")->Integral();
        std::cout << "  [" << v << "] raw trigger eff " << F / D;
        for (const auto& kv : pexpr)
            std::cout << " | closure(" << kv.first << ") " << h.at("h_closure_" + v + "_num_" + kv.first)->Integral() / D
                      << " (p>1 in " << *pgt1.at(v + "_" + kv.first) << " pairs)";
        std::cout << std::endl;
    }
    edr->PrintStats();
    std::cout << "  pairs " << nd << ", fired " << nf << " -> " << out << std::endl;
}
