// =================================================================================================
// FillPPJetTrigEffHists.cxx -- pp24 JET-TRIGGERED sample: the two DATA trigger-efficiency inputs that need no muon tag
// (docs/tracking/pp24_jettrig_mu4_dr_data_check.md, Physics Procedure §3a + §3d). Mirrors the MC side, where the
// singles (Step 1) and the inverse-weighted eps_dR (Step 3) are also a standalone RDF macro (FillMCTrigEffHists.cxx).
//
//   (A) METHOD 1, direct mu4 efficiency  eps = P[mu4 fired & matched | offline Tight muon]   (§3a)
//       Unbiased here: no muon trigger selected these events. NO dR isolation from the other muon (user D9: the MC
//       P[mu4 | reco muon] feeding the MC eps_dR has none either). Known approximation: the prescale coin is per EVENT, so
//       two muons of one event in the same cell have correlated numerator terms that Var = A - R B ignores (error
//       slightly small for such cells; the point estimate is unbiased). Input = the jet single-muon tree (NTuple trigger_mode 0;
//       muons of pairs passing the trig-eff pair selection). Probe selection = the nominal probe's: the muon itself
//       Tight + the fiducial gap cut. NUMERATOR WEIGHT = the event's total mu4 prescale (HLT_mu4_L1MU3V is prescaled
//       in pp24, total L1xHLT PS per LB ~1-50, up to 2588 (skim doc R2); the prescale decision is random and muon-independent, so E[PS * 1_matched] = eps). NEVER a
//       "not prescaled" cut (the HLT prescale is only decided when the L1 seed fired -> muon-dependent -> biased).
//       Booked: den (1), num (PS), numraw (1), errA (PS^2), errB (PS) on the nominal (q*eta, pT) axes, per charge;
//       + errC (PS) / errD (1) on the DENOMINATOR = the expected-variance error terms (doc D12, SetExpectedRatioErrors);
//       error = conditional binomial Var = A - R B (the dr_correction_ratio.h formula with a_i = PS_i, p_i = eps/PS_i).
//
//   (B) DATA eps_dR inputs = MC Step 3 (FillMCTrigEffHists.cxx (C)) with weight 1 and the NOMINAL DATA mu4 fits (§3d):
//       selection MCTrigEffPairSel::Step3PairSelection(gap cut, MC's q*eta rule at this WP) VERBATIM -- incl. the MC
//       forward low-pT exclusion (user 2026-12-09, D5; Tight = D28 0.1-bin exclusion, Medium = round-7 veto, as MC) -- on the jet pair tree (trigger_mode 0); denom = all selected pairs,
//       num = pass2mu4 weighted 1/(eps1 eps2), numraw, errA, errB; + errC/errD on ALL pairs (expected variance, doc D12);
//       dR x pair_pt_coarse x pair_eta_coarse 3D, per sign.
//       No fit (§3d).
//
// Single-threaded on purpose: TF1::Eval is not thread-safe.
// Usage (from Analysis/RDFBasedHistFilling/):  root -l -b -q 'FillPPJetTrigEffHists.cxx+'   [('FillPPJetTrigEffHists.cxx+(false)') = Medium]
// Output: JetTrigCfg::EffHistFile(use_tight_wp)   (env JETTRIG_DIR = dev/stand-in tests only, Utilities/PPJetTrigConfig.h)
// =================================================================================================
#include <atomic>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <TFile.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TSystem.h>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "CommonEffcyConfig.h"
#include "../Utilities/MCTrigEffBinningSpace.h"
#include "../Utilities/MCTrigEffPairPtBinning.h"
#include "../Utilities/MCTrigEffPairSelection.h"
#include "../Utilities/Mu4FineQEta.h"
#include "../Utilities/SingleMuEffEvaluator.h"
#include "../Utilities/PPJetTrigConfig.h"

namespace JetTrigFill {

// Contiguous (lo,hi) ranges -> edges (same as FillMCTrigEffHists.cxx RangesToEdges)
inline std::vector<double> RangesToEdges(const QEtaBinning& r)
{
    std::vector<double> e;
    for (size_t i = 0; i < r.size(); ++i) {
        if (i == 0) e.push_back(r[i].first);
        else if (std::fabs(r[i].first - r[i - 1].second) > 1e-6) throw std::runtime_error("RangesToEdges: non-contiguous ranges");
        e.push_back(r[i].second);
    }
    return e;
}

// The column name of a split class member: "MuonObj.pt" or the bare leaf "pt", whichever the tree exposes.
inline std::string Col(ROOT::RDF::RNode& n, const std::string& obj, const std::string& leaf)
{
    const auto cols = n.GetColumnNames();
    for (const auto& c : cols) if (c == obj + "." + leaf) return c;
    for (const auto& c : cols) if (c == leaf) return c;
    throw std::runtime_error("FillPPJetTrigEffHists: column " + obj + "." + leaf + " not found");
}

void RequireFile(const std::string& p)
{
    if (gSystem->AccessPathName(p.c_str())) throw std::runtime_error("FillPPJetTrigEffHists: input not found: " + p);
}

}  // namespace JetTrigFill

// use_tight_wp: the muon working point (docs/muon_wp_registry.md): Tight = NOMINAL (default); Medium = the WP-systematic
// variant. Data pairs out of the NTuple are Medium pairs (requireTight = false), so Medium = every pair / every muon,
// Tight = pair_pass_tight / the muon's Tight bit; the inverse weight uses the nominal fit of the SAME WP.
void FillPPJetTrigEffHists(bool use_tight_wp = true)
{
    using namespace JetTrigFill;
    if (!JetTrigCfg::kMu4PrescaleIsTotal)
        throw std::runtime_error("FillPPJetTrigEffHists: the skim's mu4 prescale is NOT the total L1 x HLT prescale "
                                 "(JetTrigCfg::kMu4PrescaleIsTotal = false). The L1 factor of the method-1 weight must "
                                 "be decided with the user first (doc placeholder P2).");
    MCTrigEffBinning::RequireReco("FillPPJetTrigEffHists (data has reco only)");
    if (MCTrigEffPairPt::UseFineLowPt() || MCTrigEffPairPt::UseFourBin())
        throw std::runtime_error("FillPPJetTrigEffHists: a non-nominal pair-pT binning env (MCTRIGEFF_PAIRPT_*) is set; "
                                 "the data eps_dR is booked on the canonical ParamsSet::pair_pt_coarse_bins only");

    ParamsSet pms;
    static const CommonEffcyConfig ecfg{};

    // ---- axes. (q*eta, pT) = the nominal data probe axes (RDFBasedHistFillingData pt2nd: pT_bins_8 + pT_bins_60,
    // incl. the duplicated 8 GeV edge; q*eta = makeEtaTrigEffcyBinning(1)); the plot stage THROWS unless they equal the
    // nominal h_pt2nd_vs_q_eta2nd axes. dR / pair pT / pair eta = the MC Step-3 axes (FillMCTrigEffHists MakeBinnings:
    // dR zoom 20 x [0,1], full 23 x [0,5.75]; MCTrigEffPairPt::Edges = ParamsSet::pair_pt_coarse_bins;
    // pair_eta_proj_ranges_coarse_incl_gap); the plot stage THROWS unless they equal the MC Step-3 file's axes.
    std::vector<double> pt_ax = pms.pT_bins_8;
    pt_ax.insert(pt_ax.end(), pms.pT_bins_60.begin(), pms.pT_bins_60.end());
    const std::vector<double> qeta_ax = ParamsSet::makeEtaTrigEffcyBinning(1);
    std::vector<double> dr_zoom(21), dr_full(24);
    for (int i = 0; i <= 20; ++i) dr_zoom[i] = i * (1.0 / 20);
    for (int i = 0; i <= 23; ++i) dr_full[i] = i * (5.75 / 23);
    const std::vector<double> ppt = MCTrigEffPairPt::Edges(pms);
    const std::vector<double> peta = RangesToEdges(ecfg.pair_eta_proj_ranges_coarse_incl_gap);

    std::vector<TH1*> out;   // detached, written at the end

    // ============================== (A) METHOD 1: direct mu4 efficiency ==============================
    long long n_mu_total = 0, n_ps_bad = 0, n_match_no_decision = 0;
    {
        const std::string fin = JetTrigCfg::NtpFile("single_muon_trees", "_notrig");
        RequireFile(fin);
        ROOT::RDataFrame rdf("muon_tree", fin);
        ROOT::RDF::RNode n = rdf;
        const std::string cpt = Col(n, "MuonObj", "pt"), ceta = Col(n, "MuonObj", "eta"), cq = Col(n, "MuonObj", "charge"),
                          cqual = Col(n, "MuonObj", "quality"), cmu4 = Col(n, "MuonObj", "passmu4");
        n = n.Define("mu_pt", "(double)" + cpt).Define("mu_q_eta", "(double)(" + cq + " * " + ceta + ")")
             .Define("mu_charge", "(int)" + cq).Define("mu_passmu4", "(bool)" + cmu4)
             .Define("ps", "(double)ev_mu4_prescale");
        auto c_all = n.Count();
        auto c_ps_bad = n.Filter("ps <= 0").Count();                                        // must be 0 (P3)
        auto c_mnd = n.Filter("mu_passmu4 && !ev_pass_HLT_mu4").Count();                    // must be 0 (P3)
        // the nominal probe selection: the muon itself Tight (quality bit 16) + the fiducial gap cut (ParamsSet)
        const std::string wp_bit = use_tight_wp ? "16" : "8";   // muon quality bits: 16 = Tight, 8 = Medium
        auto sel = n.Filter("(" + cqual + " & " + wp_bit + ") != 0", "probe WP")
                    .Filter(ParamsSet::FiducialGapCutExpr("mu_q_eta"), "probe fiducial gap cut")
                    .Define("w_one", "1.0").Define("w_ps", "ps").Define("w_ps2", "ps * ps");
        struct Bk { std::string sign, nd, wcol; bool num; };
        std::vector<ROOT::RDF::RResultPtr<TH2D>> res;
        std::vector<std::string> names;
        for (const std::string sg : {"sign1", "sign2"}) {            // sign1 = mu+, sign2 = mu- (data convention)
            auto s = sel.Filter(sg == "sign1" ? "mu_charge > 0" : "mu_charge < 0", sg);
            auto m = s.Filter("mu_passmu4", "mu4 matched");
            // errC / errD on the DENOMINATOR node = the expected-variance terms (doc D12): a_i = PS_i, p_i = min(R,1)/PS_i
            //   => C = sum_all a^2 (1/PS) = sum_all PS,  Dq = sum_all a^2 (1/PS)^2 = n  (SetExpectedRatioErrors)
            for (const auto& b : std::vector<Bk>{{sg, "den", "w_one", false}, {sg, "num", "w_ps", true},
                                                 {sg, "numraw", "w_one", true}, {sg, "errA", "w_ps2", true},
                                                 {sg, "errB", "w_ps", true}, {sg, "errC", "w_ps", false},
                                                 {sg, "errD", "w_one", false}}) {
                const std::string nm = "h_m1_pt_vs_q_eta_" + b.nd + "_" + b.sign;
                auto& node = b.num ? m : s;
                res.push_back(node.Histo2D({nm.c_str(), ";q#eta;p_{T} [GeV]", (int)qeta_ax.size() - 1, qeta_ax.data(),
                                            (int)pt_ax.size() - 1, pt_ax.data()}, "mu_q_eta", "mu_pt", b.wcol));
                names.push_back(nm);
            }
        }
        for (size_t i = 0; i < res.size(); ++i) {
            auto* h = static_cast<TH2D*>(res[i]->Clone(names[i].c_str()));
            h->SetDirectory(nullptr);
            out.push_back(h);
        }
        n_mu_total = *c_all; n_ps_bad = *c_ps_bad; n_match_no_decision = *c_mnd;
        std::cout << "[method 1] single muons " << n_mu_total << ", prescale <= 0: " << n_ps_bad
                  << ", mu4 match without HLT_mu4 decision: " << n_match_no_decision << std::endl;
        if (n_ps_bad > 0)
            throw std::runtime_error("FillPPJetTrigEffHists: muons with mu4 prescale <= 0 (no prescale information) -- "
                                     "the direct mu4 efficiency cannot be formed (doc §3a, P2/P3)");
        // the numerator is "mu4 fired AND matched": a match without the event decision would be weighted by PS as if the
        // chain had fired -> refuse (doc P3)
        if (n_match_no_decision > 0)
            throw std::runtime_error("FillPPJetTrigEffHists: mu4-matched muons in events without the HLT_mu4_L1MU3V decision (doc P3)");
    }

    // ============================== (B) DATA Step 3: eps_dR inputs ==============================
    SingleMuEffEvaluator* eps = new SingleMuEffEvaluator();   // heap: outlives the lazy RDF loops
    const std::string fit_file = Mu4FineQEta::PPDataFitFile(JetTrigCfg::WpSuffix(use_tight_wp));   // NOMINAL-sample data fits, same WP (doc §2)
    eps->Load(SingleMuEffEvaluator::Src::kDataTagAndProbe, fit_file, /*want_low_pt_interp=*/true);
    // The forward low-pT exclusion of the pp24 MC Step 3 at THIS WP (FillMCTrigEffHists kMu4Fine): Tight = the 0.1 q*eta
    // D28 exclusion, Medium = the round-7 veto. Same rule, and the same consistency check against the inverse-weight fits.
    const bool mu4_fine = Mu4FineQEta::UsedForMC("pp_full", use_tight_wp, /*corrected_mc=*/false);
    if (eps->fine_q_eta != mu4_fine)
        throw std::runtime_error("FillPPJetTrigEffHists: the nominal data fit file's q*eta binning (fine = "
                                 + std::to_string(eps->fine_q_eta) + ") disagrees with the MC Step-3 rule at this WP");
    const std::string sel3 = MCTrigEffPairSel::Step3PairSelection(/*apply_gap_cut=*/true, mu4_fine);
    long long n_pass2mu4_no_decision = 0;
    {
        const std::string fin = JetTrigCfg::NtpFile("muon_pairs", "_notrig");
        RequireFile(fin);
        for (const std::string tree : {"muon_pair_tree_sign1", "muon_pair_tree_sign2"}) {
            const std::string sp = (tree == "muon_pair_tree_sign1") ? "ss_" : "os_";   // as FillMCTrigEffHists sign_prefix
            ROOT::RDataFrame rdf(tree, fin);
            ROOT::RDF::RNode dp = rdf;
            // Column names of the MC Step-3 selection. DATA HAS NO TRUTH: the truth columns are aliased to RECO, which
            // makes MCTrigEffPairSel::TruthFiducial() identical to the reco pT/|eta| cut already in the selection, so
            // the MC selection string is used VERBATIM (it cannot drift from MC).
            dp = use_tight_wp ? dp.Alias("pair_wp", "pair_pass_tight") : dp.Define("pair_wp", "true");   // Medium = every NTuple pair
            dp = dp.Alias("m1_pt", "m1.pt").Alias("m1_eta", "m1.eta").Alias("m1_charge", "m1.charge")
                   .Alias("m2_pt", "m2.pt").Alias("m2_eta", "m2.eta").Alias("m2_charge", "m2.charge")
                   .Alias("m1_truth_pt", "m1.pt").Alias("m1_truth_eta", "m1.eta")
                   .Alias("m2_truth_pt", "m2.pt").Alias("m2_truth_eta", "m2.eta");
            dp = MCTrigEffBinning::DefinePairColumns(dp);   // b_* = reco (RequireReco above)
            dp = dp.Filter(sel3, tree + " step3 selection").Define("w_pair", "1.0");   // data: every pair counts 1 (the stored pair `weight` is not used)

            auto c_tw = dp.Filter("pass2mu4 && !ev_pass_HLT_2mu4").Count();   // tripwire, must be 0 (P3)
            std::vector<std::pair<std::string, ROOT::RDF::RResultPtr<TH3D>>> res;
            std::vector<std::pair<std::string, ROOT::RDF::RResultPtr<TH2D>>> res2;
            auto book = [&](ROOT::RDF::RNode node, const std::string& nd, const std::string& wcol) {
                for (const auto& [rng, ax] : std::vector<std::pair<std::string, const std::vector<double>*>>{{"zoom", &dr_zoom}, {"full", &dr_full}}) {
                    const std::string nm = "h_data_dr_" + sp + rng + "_vs_pt_eta_" + nd;
                    res.push_back({nm, node.Histo3D({nm.c_str(), ";#DeltaR;p_{T}^{pair} [GeV];#eta^{pair}",
                                                     (int)ax->size() - 1, ax->data(), (int)ppt.size() - 1, ppt.data(),
                                                     (int)peta.size() - 1, peta.data()},
                                                    "b_dr", "b_pair_pt", "b_pair_eta", wcol)});
                }
            };
            // denominator: ALL selected pairs, no trigger requirement
            book(dp, "denom", "w_pair");
            res2.push_back({"h_data_paircount_vs_pt_eta_" + sp.substr(0, 2),
                            dp.Histo2D({("h_data_paircount_vs_pt_eta_" + sp.substr(0, 2)).c_str(), ";p_{T}^{pair} [GeV];#eta^{pair};muon pairs",
                                        (int)ppt.size() - 1, ppt.data(), (int)peta.size() - 1, peta.data()}, "b_pair_pt", "b_pair_eta")});
            // eps1/eps2 (NOMINAL data fits at each leg's (pT, eta, charge)) on ALL selected pairs: the numerator weight needs
            // them on the fired pairs, the expected-variance terms errC/errD (doc D12; = MC FillMCTrigEffHists D16 with SF = 1)
            // on every pair of the denominator: errC = sum_all w^2/(eps1 eps2), errD = sum_all w^2 (data w = 1).
            auto de = dp.Define("eps1", [eps](float pt, float eta, int q) { return eps->Eval(pt, eta, q); }, {"b1_pt", "b1_eta", "b1_charge"})
                        .Define("eps2", [eps](float pt, float eta, int q) { return eps->Eval(pt, eta, q); }, {"b2_pt", "b2_eta", "b2_charge"})
                        .Define("w_inv", "w_pair / (eps1 * eps2)")
                        .Define("w_errC", "w_inv * w_inv * eps1 * eps2")
                        .Define("w_errD", "w_pair * w_pair");
            book(de, "errC", "w_errC");
            book(de, "errD", "w_errD");
            // numerator: pass2mu4, weight 1/(eps1 eps2)
            auto dn = de.Filter("pass2mu4", tree + " step3 trigger")
                        .Define("w_errA", "w_inv * w_inv")
                        .Define("w_errB", "w_inv * w_inv * eps1 * eps2");
            book(dn, "num", "w_inv");
            book(dn, "numraw", "w_pair");
            book(dn, "errA", "w_errA");
            book(dn, "errB", "w_errB");
            for (auto& [nm, r] : res)  { auto* h = static_cast<TH3D*>(r->Clone(nm.c_str())); h->SetDirectory(nullptr); out.push_back(h); }
            for (auto& [nm, r] : res2) { auto* h = static_cast<TH2D*>(r->Clone(nm.c_str())); h->SetDirectory(nullptr); out.push_back(h); }
            n_pass2mu4_no_decision += *c_tw;
            std::cout << "[step 3] " << tree << ": selected pairs " << out.back()->GetEntries() << std::endl;
        }
        eps->PrintStats("jet-sample step 3");
        std::cout << "[step 3] pass2mu4 without HLT_2mu4 decision: " << n_pass2mu4_no_decision << std::endl;
    }

    // ---- write
    const std::string fout = JetTrigCfg::EffHistFile(use_tight_wp);
    std::unique_ptr<TFile> f(TFile::Open(fout.c_str(), "RECREATE"));
    if (!f || f->IsZombie()) throw std::runtime_error("FillPPJetTrigEffHists: cannot write " + fout);
    for (auto* h : out) h->Write();
    TNamed("jettrig_mu4_eps_fit_file", fit_file.c_str()).Write();
    TNamed("jettrig_mu4_eps_form", eps->Token().c_str()).Write();
    TNamed("jettrig_step3_selection", sel3.c_str()).Write();
    TNamed("jettrig_muon_wp", use_tight_wp ? "tight" : "medium").Write();
    Mu4FineQEta::WriteExclusion(f.get(), Mu4FineQEta::ExclusionToken(mu4_fine));   // checked against MC by the dR plot
    TNamed("jettrig_method1_weight", "total mu4 prescale (f_HLT_mu4_L1MU3V_prescale, kMu4PrescaleIsTotal)").Write();
    TNamed("jettrig_tripwires", Form("mu4 prescale<=0: %lld; mu4 match w/o decision: %lld; pass2mu4 w/o decision: %lld",
                                     n_ps_bad, n_match_no_decision, n_pass2mu4_no_decision)).Write();
    f->Close();
    std::cout << "FillPPJetTrigEffHists: wrote " << out.size() << " histograms to " << fout << std::endl;
}
