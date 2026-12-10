// =================================================================================================
// fill_pp24_fullsim_pair_eta_reweight_ref.C
//
// MC REFERENCE of the pp24 reco-efficiency eta^pair reweighting (docs/tracking/pp_reco_eff_pair_eta_reweighting.md §3b):
//   RECO: pp24 Pythia fullsim FULL, RECO-SEEDED ntuple-processing output (..._reco_seeded_full.root, muon_pair_tree_sign2 =
//         reco OS), ALL reco OS pairs passing the crossx reco selection (D2, USER 2026-11-23; string == the template-fit
//         reco_sel of plot_template_fit_category_stacks.cxx == RDFBasedHistFillingPP::FillHistogramsCrossx signal_cuts + WP),
//         weight x SF1 SF2 per Utilities/MuonRecoSFMap.h. Variants: sf2024 (NOMINAL, D1), sf2022 (map with the 2022 period =
//         the stored eff_sf for pT >= 5, [5,6) clamp below = D5), nosf. No trigger. Reco eta^pair on the 0.1 axis
//         PairEtaFineSmoothnessBins(), per coarse RECO pair-pT bin (ParamsSet::pair_pt_coarse_bins).
//   TRUTH (normalization N_g of the weight, §2): the truth-seeded ntuple (..._full.root, sign2), T = inT (VERBATIM the
//         migration / split-closure definition), weight, truth eta^pair on the 0.1 axis per coarse TRUTH pair-pT bin.
// Output: pythia_fullsim_full_sample/reco_eff/pair_eta_reweight/pair_eta_reweight_ref_pp24_full_<wp>WP.root
//   h_reco_<sf>_pt<k>, h_truthT_pt<k> (TH1D, Sumw2).
// kde_tree = true (KDE study, tracking doc "KDE STUDY"): ALSO a per-pair TTree kde_pairs of the NOMINAL reco reference (reco
//   pair_eta, pair_pt, w = weight x SF1SF2 SF_2024) for an unbinned kernel density estimate; output = the DISTINCT file ..._kde.root.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):  root -l -b -q 'fill_pp24_fullsim_pair_eta_reweight_ref.C+(true[, true])'
// =================================================================================================
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TTree.h>
#include <array>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../Utilities/MuonRecoSFMap.h"
#include "pair_eta_smoothness_common.h"

inline std::string ReweightRefFile(bool tight, bool kde = false)
{
    return FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/false))
         + "pair_eta_reweight/pair_eta_reweight_ref_pp24_full_" + (tight ? "tight" : "medium") + "WP" + (kde ? "_kde" : "") + ".root";
}

void fill_pp24_fullsim_pair_eta_reweight_ref(bool tight_WP = true, bool kde_tree = false)
{
    using EV = PairRecoEffRecoBinnedEvaluator;
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string sample_dir = FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/false);
    const std::string reco_file  = sample_dir + "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_reco_seeded_full.root";
    const std::string truth_file = sample_dir + "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_full.root";
    const std::string out = ReweightRefFile(tight_WP, kde_tree);
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);

    ROOT::EnableImplicitMT();
    TH1::SetDefaultSumw2(true);

    // ---------------- RECO reference
    const std::string reco_sel = std::string("pair_pass_") + wp + " && "
        + ParamsSet::SignalMinvCutExpr("minv") + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
        + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
        + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
        + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
    std::cout << "[rw-ref] reco_sel = " << reco_sel << "\n";
    auto sf24 = std::make_shared<const MuonRecoSFMap>(tight_WP, "2024");
    auto sf22 = std::make_shared<const MuonRecoSFMap>(tight_WP, "2022");
    ROOT::RDataFrame dfr0("muon_pair_tree_sign2", reco_file);
    auto dfr = dfr0.Filter(reco_sel, "crossx reco sel")
        .Define("w_sf2024", [sf24](double w, float p1, float e1, float f1, float p2, float e2, float f2) {
            return w * sf24->Eval(p1, e1, f1) * sf24->Eval(p2, e2, f2); },
            {"weight", "m1.pt", "m1.eta", "m1.phi", "m2.pt", "m2.eta", "m2.phi"})
        .Define("w_sf2022", [sf22](double w, float p1, float e1, float f1, float p2, float e2, float f2) {
            return w * sf22->Eval(p1, e1, f1) * sf22->Eval(p2, e2, f2); },
            {"weight", "m1.pt", "m1.eta", "m1.phi", "m2.pt", "m2.eta", "m2.phi"})
        .Define("w_nosf", "double(weight)");

    // ---------------- TRUTH T (verbatim inT of fill_pp24_fullsim_reco_eff_split_closure.C / the migration filler)
    const std::vector<double> eeta = EV::EtaEdges(), em = EV::MinvEdges();
    const TAxis apt((int)ept.size() - 1, ept.data()), aeta((int)eeta.size() - 1, eeta.data()), am((int)em.size() - 1, em.data());
    auto in = [](const TAxis& a, float v) { const int b = a.FindFixBin(v); return b >= 1 && b <= a.GetNbins(); };
    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                                + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    ROOT::RDataFrame dft0("muon_pair_tree_sign2", truth_file);
    auto dft = dft0.Define("pass_signal_truth", sig_truth)
        .Define("in_grid", [apt, aeta, am, in](float pt, float eta, float m) { return in(apt, pt) && in(aeta, eta) && in(am, m); },
                {"truth_pair_pt", "truth_pair_eta", "truth_minv"})
        .Filter("pass_signal_truth && in_grid", "inT");

    std::vector<ROOT::RDF::RResultPtr<TH1D>> hs;
    const std::vector<std::string> sfs = {"sf2024", "sf2022", "nosf"};
    for (size_t k = 0; k + 1 < ept.size(); ++k) {
        const std::string rc = Form("pair_pt >= %.10g && pair_pt < %.10g", ept[k], ept[k + 1]);
        const std::string tc = Form("truth_pair_pt >= %.10g && truth_pair_pt < %.10g", ept[k], ept[k + 1]);
        auto dk = dfr.Filter(rc);
        for (const auto& s : sfs) {
            const std::string n = "h_reco_" + s + Form("_pt%zu", k);
            hs.push_back(dk.Histo1D(ROOT::RDF::TH1DModel(n.c_str(), ";reco #eta^{pair};", (int)fine.size() - 1, fine.data()),
                                    "pair_eta", "w_" + s));
        }
        const std::string n = Form("h_truthT_pt%zu", k);
        hs.push_back(dft.Filter(tc).Histo1D(ROOT::RDF::TH1DModel(n.c_str(), ";truth #eta^{pair};", (int)fine.size() - 1, fine.data()),
                                            "truth_pair_eta", "weight"));
    }
    ROOT::RDF::RResultPtr<std::vector<std::array<double, 3>>> kde_rows;
    if (kde_tree)
        kde_rows = dfr.Define("kde_row", [](float eta, float pt, double w) { return std::array<double, 3>{eta, pt, w}; },
                              {"pair_eta", "pair_pt", "w_sf2024"}).Take<std::array<double, 3>>("kde_row");
    auto n_reco = dfr.Count();
    auto n_T = dft.Count();

    TFile f(out.c_str(), "RECREATE");
    for (auto& h : hs) h->Write();
    if (kde_tree) {
        double eta, pt, w;
        TTree t("kde_pairs", "pp24 fullsim reco-seeded OS, crossx reco sel: reco pair_eta, pair_pt, w = weight x SF1SF2 (SF_2024)");
        t.Branch("pair_eta", &eta); t.Branch("pair_pt", &pt); t.Branch("w", &w);
        for (const auto& r : *kde_rows) { eta = r[0]; pt = r[1]; w = r[2]; t.Fill(); }
        t.Write();
        std::cout << "[rw-ref] kde_pairs entries " << t.GetEntries() << "\n";
    }
    TNamed("reco_input", reco_file.c_str()).Write();
    TNamed("truth_input", truth_file.c_str()).Write();
    TNamed("reco_sel", reco_sel.c_str()).Write();
    TNamed("sf_release", MuonRecoSFMap::kRelease).Write();
    TNamed("definition", "reco = reco-seeded OS, crossx reco sel, weight x SF1SF2 (MuonRecoSFMap period 2024 nominal / 2022 / none); "
           "truthT = truth-seeded OS inT (migration definition), weight; eta^pair on pair_eta_measured_bins; pT = pair_pt_coarse_bins; "
           "docs/tracking/pp_reco_eff_pair_eta_reweighting.md 3b").Write();
    f.Close();
    std::cout << "[rw-ref] reco pairs " << *n_reco << ", truth T pairs " << *n_T << " -> " << out << "\n";
}
