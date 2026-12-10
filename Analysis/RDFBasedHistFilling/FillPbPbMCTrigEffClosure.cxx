// =============================================================================
// FillPbPbMCTrigEffClosure.cxx
//
// MC CLOSURE of the Pb+Pb single-mu4 (UNION) trigger correction on the HIJING-overlay FULL production, ONE FCal
// centrality bin per run (docs/tracking/pbpb_overlay_full_efficiencies.md, Physics Procedure §2 / §3d; user 2026-11-12).
//
// Pb+Pb pairs are triggered by mu4 on AT LEAST ONE leg. The per-pair trigger probability the analysis applies is
//       p = eps_dR^single(dR) (eps1 + eps2) - eps1 * eps2 * eps_dR^cross(dR)     [both on (pair-pT cell, eta^pair cell)]
// eps_j = the overlay MC single-muon mu4 turn-on of leg j (0.1 q*eta fits, same file Step 3 was inverse-weighted with),
// eps_dR^cross = Step-3 dR FIT, eps_dR^single = Step-4 dR FIT of THIS centrality bin (raw f, flat f(1) above dR = 1:
// dr_correction_apply.h). D15 (user 2026-11-16, pbpb_overlay_full_efficiencies.md): FITTED eps_dR only -- no interpolation,
// no raw-bin fallback, no C / measured-plateau screen. Forms by D22 ROLE (user 2026-11-25; the forms come from
// DrCorrPbPbNominalForm / DrCorrPbPbFormSystForm, dr_correction_sample_cfg.h: nominal polyu_enh_rp05, form systematic expo_enh);
// the series are (Step-3 form / Step-4 form / high-pT option of the D20 cells, PbPbDrCorrD20Evaluator):
//   "optA_nom"   nominal / nominal / A  (0-80 % fits used in 52.2-74.2 GeV both cells and >= 74.2 GeV barrel)
//   "optB_nom"   nominal / nominal / B  (no dR correction there)
//   "optA_syst"  form systematic / form systematic / A  (the TEMPORARY form systematic)
// plus "nodr" = eps1 + eps2 - eps1 eps2 (no dR correction, reference). The test:
//       C = Sum_{pairs with m1.passmu4 || m2.passmu4} w / p   /   Sum_{all pairs} w   = 1 ?
// in (pair pT, eta^pair) on the CROSSX axes (ParamsSet::pT_bins_150 x the 9 pair_eta_proj_ranges_coarse_incl_gap panels)
// [+ (pair pT, m_mumu) for the signal version, ParamsSet::SignalMinvRecoEffcyBins()],
// for two versions: "all_os" (the Step-3 pair selection) and "signal" (+ the data-like single-b reco signal cuts).
// dR cells (D18 + D20): barrel / endcap |eta^pair| ("nocorr_2eta"); each (pair-pT bin, |eta| cell) served per the D20 rule
// (DrCorrD20CellRules: own class < 36.7 GeV with the neighbour-mean backup of an isolated rejected class, merged units above,
// options A / B at high pT). The per-cell S3 / S4 source census (F fit, M neighbour mean, 1 none) is written as TNamed
// "census_<series>" and every cell where ONE step is corrected and the other is not is printed (D20 item 6).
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
// Output: <overlay FULL>/mc_trig_eff/closure/mc_trig_eff_closure_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_union_d20_nocorr_2eta.root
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
#include <TParameter.h>
#include <TSystem.h>
#include <ROOT/RDataFrame.hxx>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../Utilities/SingleMuEffEvaluator.h"
#include "../Utilities/MCTrigEffPairPtBinning.h"
#include "../Utilities/MCTrigEffPairSelection.h"
#include "../plotting_codes/trig_effcy/mc_based/dr_correction_apply.h"
#include "../Utilities/Mu4EffLowPtStitch.h"
#include "CommonEffcyConfig.h"
#include "../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights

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
// D20 series (Step-3 method, Step-4 method, high-pT option) -> series key. THE list; the plotters read the keys from the file.
// Keys are form-NEUTRAL (role words); the forms come from the D22 single source (dr_correction_sample_cfg.h).
struct FormCombo { std::string key, s3, s4; char opt; };
inline const std::vector<FormCombo>& FormCombos()
{
    const std::string nom = DrCorrPbPbNominalForm();
    const std::string sys = DrCorrPbPbFormSystForm();
    static const std::vector<FormCombo> v = {{"optA_nom", nom, nom, 'A'},
                                             {"optB_nom", nom, nom, 'B'},
                                             {"optA_syst", sys, sys, 'A'}};
    return v;
}
}  // namespace PbPbClosure

void FillPbPbMCTrigEffClosure(int ctr_bin = 0, bool use_tight_wp = true, const std::string& plateau_mode = "nocorr_2eta")
{
    using namespace PbPbClosure;
    if (plateau_mode != DrCorrD18Mode())   // D18 / D20: barrel / endcap dR cells
        throw std::invalid_argument("FillPbPbMCTrigEffClosure: plateau mode must be " + std::string(DrCorrD18Mode()) + " (D18 / D20)");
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
    {   // D26: every efficiency input must carry the same event-geometry weights as the pair sample (ApplyPair below)
        const std::string sf = DrCorrSinglesFitFile(cfg, use_tight_wp);
        std::unique_ptr<TFile> fs(TFile::Open(sf.c_str(), "READ"));
        if (!fs || fs->IsZombie()) throw std::runtime_error("FillPbPbMCTrigEffClosure: cannot open singles fit file " + sf);
        OverlayEvGeo::RequireStamp(fs.get(), "FillPbPbMCTrigEffClosure singles fit file");
    }
    {
        const std::string s3 = DrCorrHistFile(cfg, use_tight_wp, MCTrigEffPairPt::FileSuffix() + "_step3");
        std::unique_ptr<TFile> f3(TFile::Open(s3.c_str(), "READ"));
        if (!f3 || f3->IsZombie()) throw std::runtime_error("FillPbPbMCTrigEffClosure: cannot open Step-3 file " + s3);
        OverlayEvGeo::RequireStamp(f3.get(), "FillPbPbMCTrigEffClosure Step-3 file");   // D26
        auto* tn = dynamic_cast<TNamed*>(f3->Get(Mu4Stitch::FormKey()));
        const std::string s3_form = tn ? tn->GetTitle() : Mu4Stitch::ReadForm(nullptr);
        if (s3_form != eps->Token())
            throw std::runtime_error("FillPbPbMCTrigEffClosure: Step 3 (" + s3 + ") used mu4 form '" + s3_form
                                     + "', the singles file gives '" + eps->Token() + "'");
        const std::string s3_ex = Mu4FineQEta::ReadExclusion(f3.get()), ap_ex = Mu4FineQEta::ExclusionToken(eps->fine_q_eta);
        if (s3_ex != ap_ex)
            throw std::runtime_error("FillPbPbMCTrigEffClosure: Step 3 forward exclusion '" + s3_ex + "' != '" + ap_ex + "'");
    }
    // ---- the fitted dR corrections: one D20 evaluator per (step, method, option), shared by the series
    std::map<std::string, PbPbDrCorrD20Evaluator*> ev;   // "<step>_<method>_<option>"
    auto ev_key = [](int st, const std::string& m, char o) { return std::to_string(st) + "_" + m + "_" + std::string(1, o); };
    for (const auto& fc : FormCombos())
        for (const auto& sm : {std::make_pair(3, fc.s3), std::make_pair(4, fc.s4)}) {
            const std::string k = ev_key(sm.first, sm.second, fc.opt);
            if (ev.count(k)) continue;
            auto* e = new PbPbDrCorrD20Evaluator();
            e->Load(ctr_bin, use_tight_wp, sm.second, sm.first, fc.opt, 24);
            // every unit's fit file must carry the mu4 form / forward-exclusion tokens of THIS class's singles
            for (const auto& u : e->by_unit) {
                const DrCorrSample ucfg = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, u.first);
                const std::string path = DrCorrFitFile(ucfg, use_tight_wp, sm.first, sm.second, kSign, plateau_mode);
                std::unique_ptr<TFile> ff(TFile::Open(path.c_str(), "READ"));
                if (!ff || ff->IsZombie()) throw std::runtime_error("FillPbPbMCTrigEffClosure: cannot open " + path);
                OverlayEvGeo::RequireStamp(ff.get(), "FillPbPbMCTrigEffClosure dR fit file");   // D26
                if (Mu4FineQEta::ReadExclusion(ff.get()) != Mu4FineQEta::ExclusionToken(eps->fine_q_eta) || Mu4Stitch::ReadForm(ff.get()) != eps->Token())
                    throw std::runtime_error("FillPbPbMCTrigEffClosure: dR fit file " + path + " has other form/exclusion tokens -- refit");
            }
            ev[k] = e;
        }
    const TH2D* hcell = ev.begin()->second->CellGrid();
    for (const auto& kv : ev) {   // every evaluator must sit on the same cell grid
        const TH2D* o = kv.second->CellGrid();
        bool same = o->GetNbinsX() == hcell->GetNbinsX() && o->GetNbinsY() == hcell->GetNbinsY();
        for (int i = 1; same && i <= hcell->GetNbinsX() + 1; ++i)
            same = std::fabs(o->GetXaxis()->GetBinLowEdge(i) - hcell->GetXaxis()->GetBinLowEdge(i)) <= 1e-6 * std::max(1.0, std::fabs(hcell->GetXaxis()->GetBinLowEdge(i)));
        for (int i = 1; same && i <= hcell->GetNbinsY() + 1; ++i)
            same = std::fabs(o->GetYaxis()->GetBinLowEdge(i) - hcell->GetYaxis()->GetBinLowEdge(i)) <= 1e-6;
        if (!same)
            throw std::runtime_error("FillPbPbMCTrigEffClosure: dR cell grids differ between the fit files (" + kv.first + ")");
    }
    const double pt_lo = hcell->GetXaxis()->GetXmin(), pt_hi = hcell->GetXaxis()->GetXmax();
    const bool folded = DrCorrModeMergeEta(plateau_mode);
    const double eta_hi = hcell->GetYaxis()->GetXmax(), eta_lo = folded ? -eta_hi : hcell->GetYaxis()->GetXmin();
    if (std::fabs(pt_edges.front() - pt_lo) > 1e-6 || std::fabs(pt_edges.back() - pt_hi) > 1e-6
        || std::fabs(eta_edges.back() - eta_hi) > 1e-6 || std::fabs(eta_edges.front() - eta_lo) > 1e-6)
        throw std::runtime_error(Form("FillPbPbMCTrigEffClosure: crossx axes [%g,%g]x[%g,%g] != dR cells [%g,%g]x[%g,%g]",
                                      pt_edges.front(), pt_edges.back(), eta_edges.front(), eta_edges.back(), pt_lo, pt_hi, eta_lo, eta_hi));
    std::cout << "  mu4 eps   : " << eps->Token() << "\n  eps_dR    : fitted only (D15), D20 cells, " << ev.size() << " (step, method, option) evaluators" << std::endl;
    // D20 item 6: per-cell S3 / S4 source census of every series; a cell where ONE step is corrected and the other is not is flagged
    std::map<std::string, std::string> census;
    int n_inconsistent = 0;
    for (const auto& fc : FormCombos()) {
        const PbPbDrCorrD20Evaluator* e3 = ev.at(ev_key(3, fc.s3, fc.opt));
        const PbPbDrCorrD20Evaluator* e4 = ev.at(ev_key(4, fc.s4, fc.opt));
        std::string c;
        for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
            c += (iz > 1 ? " | " : "") + std::string("eta") + std::to_string(iz) + ":";
            for (int ib = 1; ib <= kDrCorrD20NPtBins; ++ib) {
                const char a = e3->Code(ib, iz), b = e4->Code(ib, iz);
                c += std::string(" ") + a + b;
                if ((a == '1') != (b == '1')) {
                    ++n_inconsistent;
                    std::cout << "  ** D20 S3/S4 INCONSISTENT cell [" << fc.key << "]: pair-pT bin " << ib << ", |eta| cell " << iz
                              << ": S3 " << a << " (" << e3->Source(ib, iz).why << "), S4 " << b << " (" << e4->Source(ib, iz).why << ")" << std::endl;
                }
            }
        }
        census[fc.key] = c;
        std::cout << "  census [" << fc.key << "] (S3 S4 per pair-pT bin; F fit, M neighbour mean, 1 none): " << c << std::endl;
    }
    std::cout << "  D20 S3/S4 inconsistent cells (one step corrected, the other eps_dR = 1): " << n_inconsistent << std::endl;

    // ---- the pair sample = the Step-3 population of this bin
    ROOT::RDataFrame df(kPairTree, pair_file);
    const std::string pair_wp_col = MCTrigEffPairSel::PairWpBranch(use_tight_wp);
    MCTrigEffPairSel::RequirePairWpColumn(df.GetColumnNames(), pair_wp_col, pair_file + ":" + kPairTree);
    // D26 (pbpb_overlay_full_efficiencies.md): event-geometry weights + OCCUPANCY-matched centrality (avg_centrality redefined)
    ROOT::RDF::RNode d = OverlayEvGeo::ApplyPair(df, pair_file);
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
           .Define("e2", [eps](float pt, float eta, int q) { return eps->Eval(pt, eta, q); }, {"b2_pt", "b2_eta", "b2_charge"});
    std::map<std::string, std::string> pexpr = {{"nodr", "e1 + e2 - e1 * e2"}};
    for (const auto& kv : ev) {
        PbPbDrCorrD20Evaluator* e = kv.second;
        dn = dn.Define("edr_" + kv.first, [e](float dr, float ppt, float peta) { return e->Eval(dr, ppt, peta); },
                       {"b_dr", "b_pair_pt", "b_pair_eta"});
    }
    for (const auto& fc : FormCombos())
        pexpr[fc.key] = "edr_" + ev_key(4, fc.s4, fc.opt) + " * (e1 + e2) - e1 * e2 * edr_" + ev_key(3, fc.s3, fc.opt);
    for (const auto& [k, e] : pexpr)
        dn = dn.Define("p_" + k, e).Define("w_" + k, "weight / p_" + k)
               .Define("wA_" + k, "w_" + k + " * w_" + k).Define("wB_" + k, "w_" + k + " * w_" + k + " * p_" + k)
               .Define("pgt1_" + k, "p_" + k + " > 1.0 ? 1.0 : 0.0")
               .Define("ple0_" + k, "p_" + k + " <= 0.0 ? 1.0 : 0.0");   // unphysical p <= 0 (review 2026-11-14 WARNING)

    std::map<std::string, ROOT::RDF::RNode> den = {{"all_os", d}, {"signal", d.Filter(MCTrigEffPairSel::SingleBSignalCutsReco(), "signal cuts")}};
    std::map<std::string, ROOT::RDF::RNode> num = {{"all_os", dn}, {"signal", dn.Filter(MCTrigEffPairSel::SingleBSignalCutsReco(), "signal cuts (trig)")}};
    const int npt = (int)pt_edges.size() - 1, net = (int)eta_edges.size() - 1;
    auto model = [&](const std::string& n) {
        return ROOT::RDF::TH2DModel(n.c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};#Sigma w", npt, pt_edges.data(), net, eta_edges.data());
    };
    std::map<std::string, ROOT::RDF::RResultPtr<TH2D>> h;
    std::map<std::string, ROOT::RDF::RResultPtr<double>> pgt1, ple0;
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
            ple0[v + "_" + k] = num.at(v).Sum<double>("ple0_" + k);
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

    const std::string out = DrCorrClosureFile(cfg, use_tight_wp, "_union_d20_" + plateau_mode);
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    // force the event loop BEFORE opening the output (an exception inside the loop must not leave a fresh empty file)
    const unsigned long long nd = *n_den, nf = *n_fired;
    if (nd == 0) throw std::runtime_error("FillPbPbMCTrigEffClosure: no pairs in this centrality bin");
    TFile fo(out.c_str(), "RECREATE");
    if (fo.IsZombie()) throw std::runtime_error("FillPbPbMCTrigEffClosure: cannot write " + out);
    for (auto& kv : h) kv.second->Write(kv.first.c_str());
    std::string series_prov;
    for (const auto& kv : pexpr) series_prov += kv.first + ": p = " + kv.second + "; ";
    TNamed("provenance", Form("pair file %s:%s | selection: %s | weight = MC weight x event-geometry factor (D26) | %s| eps_MC: %s (%s) | eps_dR: FITTED only "
                              "(D15: no interp/raw fallback, no C/plateau screen), mode %s, D20 cells (units per pair-pT x |eta| cell, options A/B, neighbour-mean backup) | pairs %llu, fired %llu%s",
                              pair_file.c_str(), kPairTree, base_sel.c_str(), series_prov.c_str(), DrCorrSinglesFitFile(cfg, use_tight_wp).c_str(),
                              eps->Token().c_str(), plateau_mode.c_str(), nd, nf,
                              DrCorrMu4SinglesVariant().empty() ? "" : (" | mu4 singles variant: " + DrCorrMu4SinglesVariant()).c_str())).Write();
    {   // the series keys, for the plotters (never retyped there)
        std::string keys;
        for (const auto& fc : FormCombos()) keys += (keys.empty() ? "" : ",") + fc.key;
        TNamed("form_combos", keys.c_str()).Write();
        for (const auto& fc : FormCombos()) TNamed(("combo_" + fc.key).c_str(), (fc.s3 + "|" + fc.s4 + "|" + std::string(1, fc.opt)).c_str()).Write();
        for (const auto& kv : census) TNamed(("census_" + kv.first).c_str(), kv.second.c_str()).Write();
        TParameter<int>("n_s3s4_inconsistent", n_inconsistent).Write();
    }
    TNamed("centrality", Form("%s %d-%d", OverlayEvGeo::kCentralityKind, cfg.ctr_lo, cfg.ctr_hi)).Write();
    // D31: the barrel / endcap edge of the evaluated dR cells (every evaluator, S3 and S4, shares hcell -- checked above)
    TNamed(DrCorrClosureBarrelEdgeKey(), Form("%.6g", hcell->GetYaxis()->GetBinUpEdge(1))).Write();
    TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();   // D26 provenance
    // per-series counts of pairs with p > 1 / p <= 0 (fired pairs), persisted beside the histograms
    for (auto& kv : pgt1) TParameter<double>(("n_pgt1_" + kv.first).c_str(), *kv.second).Write();
    for (auto& kv : ple0) TParameter<double>(("n_ple0_" + kv.first).c_str(), *kv.second).Write();
    MCTrigEffBinning::WriteStamp(&fo);
    Mu4FineQEta::WriteExclusion(&fo, Mu4FineQEta::ExclusionToken(eps->fine_q_eta));
    fo.Close();

    for (const auto& v : {std::string("all_os"), std::string("signal")}) {
        const double D = h.at("h_closure_" + v + "_den")->Integral(), F = h.at("h_closure_" + v + "_fired")->Integral();
        std::cout << "  [" << v << "] raw trigger eff " << F / D;
        for (const auto& kv : pexpr)
            std::cout << " | closure(" << kv.first << ") " << h.at("h_closure_" + v + "_num_" + kv.first)->Integral() / D
                      << " (p>1 in " << *pgt1.at(v + "_" + kv.first) << ", p<=0 in " << *ple0.at(v + "_" + kv.first) << " pairs)";
        std::cout << std::endl;
    }
    for (const auto& kv : ev) { std::cout << "  eps_dR " << kv.first << ": "; kv.second->PrintStats(); }
    std::cout << "  pairs " << nd << ", fired " << nf << " -> " << out << std::endl;
}
