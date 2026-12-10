// =================================================================================================
// fill_overlay_fullsim_pair_eta_reweight_ref.C
//
// MC REFERENCE of the Pb+Pb reco-efficiency eta^pair reweighting per N_trk^{HI Tight} class (STUDY;
// docs/tracking/pbpb_reco_eff_pair_eta_reweighting.md §4; the pp analogue is fill_pp24_fullsim_pair_eta_reweight_ref.C):
//   RECO: HIJING-overlay FULL (Pb+Pb 2024 conditions), RECO-SEEDED ntuple-processing output (FullSimOverlayNtpFile(..,
//         "_reco_seeded", ..), muon_pair_tree_sign2 = reco OS), BOTH muons reco_prov == RecoMuonProv::real_pythia (USER DD1: HIJING-
//         matched / hadronic / fake muons carry the Pythia event weight -> no physical rate), crossx reco selection (WP flag +
//         the string of RDFBasedHistFillingPbPb::FillHistogramsCrossx signal_cuts), weight x OverlayEvGeo factor (reco N_trk chain tag
//         PbPbRecoEffNtrk::kWeightsTag) x SF1 SF2 (SF_2024, Utilities/MuonRecoSFMap.h, as eps^{reco,SF}). No trigger, no centrality cut.
//   TRUTH T (normalisation N_{k,g} + acceptance classes): the truth-seeded FULL NTP (PairRecoEffSample "overlay_ntrk"), sign2,
//         inT = VERBATIM the migration / SF-cells definition, same event weight, truth eta^pair.
//   Class k = pair-level ntrk_HItight in [lo, hi) of PbPbRecoEffNtrkBins.h (reco AND truth legs: event-level quantity).
// Output: <overlay FULL>/reco_eff/pair_eta_reweight/pair_eta_reweight_ref_hijing_overlay_pbpb24_full_ntrk_<wp>WP.root
//   h_reco_sf2024<tag>_pt<j>, h_reco_counts<tag>_pt<j> (unweighted), h_truthT<tag>_pt<j>; <tag> = PbPbRecoEffNtrk::Tag(k),
//   j = coarse pair-pT bin of ParamsSet::pair_pt_coarse_bins (reco pT for reco, truth pT for T); eta^pair on PairEtaFineSmoothnessBins().
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   OVERLAY_EVGEO_WEIGHT=frozen20261125_sumkde_full root -l -b -q 'fill_overlay_fullsim_pair_eta_reweight_ref.C+(true)'
//   test: (true, "<scratch dir>", <max entries>)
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

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "../pair_reco_eff_sample_cfg.h"
#include "../../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"
#include "../../../MuonObjectsParamsAndHelpers/Muon.h"
#include "../../../Utilities/MuonRecoSFMap.h"
#include "pair_eta_smoothness_common.h"

inline std::string OverlayReweightRefFile(bool tight, const std::string& out_dir = "")
{
    const std::string d = out_dir.empty()
        ? FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::hijing, /*is_test_sample=*/false, 24)) + "pair_eta_reweight/"
        : (out_dir.back() == '/' ? out_dir : out_dir + "/");
    return d + "pair_eta_reweight_ref_hijing_overlay_pbpb24_full_ntrk_" + (tight ? "tight" : "medium") + "WP.root";
}

void fill_overlay_fullsim_pair_eta_reweight_ref(bool tight_WP = true, std::string out_dir = "", long long max_entries = 0)
{
    if (!out_dir.empty() && out_dir.find("/usatlasdata/") != std::string::npos)
        throw std::runtime_error("out_dir is a TEST override and must not point into usatlasdata");
    using EV = PairRecoEffRecoBinnedEvaluator;
    const PairRecoEffSample S = GetPairRecoEffSample("overlay_ntrk", 24, 0);   // truth-seeded NTP path; class 0 only for the lookup
    if (OverlayEvGeo::Get().tag != PbPbRecoEffNtrk::kWeightsTag)
        throw std::runtime_error("set OVERLAY_EVGEO_WEIGHT=" + std::string(PbPbRecoEffNtrk::kWeightsTag) + " (reco N_trk chain), got " + OverlayEvGeo::Get().tag);
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string reco_file  = FullSimOverlayNtpFile(false, 24, "_reco_seeded", false, "");
    const std::string truth_file = S.ntup_path;
    const std::string out = OverlayReweightRefFile(tight_WP, out_dir);
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    if (max_entries <= 0) ROOT::EnableImplicitMT();   // Range() needs a single thread
    TH1::SetDefaultSumw2(true);

    // ---------------- RECO reference (string == RDFBasedHistFillingPbPb::FillHistogramsCrossx signal_cuts + WP)
    const std::string reco_sel = std::string("pair_pass_") + wp + " && "
        + ParamsSet::SignalMinvCutExpr("minv") + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
        + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
        + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
        + ParamsSet::PairFiducialEtaCutExpr("pair_eta");
    const std::string pythia_real = Form("m1.reco_prov == %d && m2.reco_prov == %d", RecoMuonProv::real_pythia, RecoMuonProv::real_pythia);
    std::cout << "[rw-ref pbpb] reco_sel = " << reco_sel << "\n[rw-ref pbpb] population = " << pythia_real << "\n";
    auto sf24 = std::make_shared<const MuonRecoSFMap>(tight_WP, "2024");
    ROOT::RDataFrame dfr_all("muon_pair_tree_sign2", reco_file);
    ROOT::RDF::RNode dfr0 = dfr_all;
    if (max_entries > 0) dfr0 = dfr0.Range(max_entries);
    auto dfr_w = OverlayEvGeo::ApplyPair(dfr0, reco_file);
    auto dfr_sel = dfr_w.Filter(reco_sel, "crossx reco sel");
    auto dfr = dfr_sel.Filter(pythia_real, "Pythia-real pair")
        .Define("w_sf2024", [sf24](double w, float p1, float e1, float f1, float p2, float e2, float f2) {
            return w * sf24->Eval(p1, e1, f1) * sf24->Eval(p2, e2, f2); },
            {"weight", "m1.pt", "m1.eta", "m1.phi", "m2.pt", "m2.eta", "m2.phi"});

    // ---------------- TRUTH T (verbatim inT of the overlay migration / SF-cells fillers)
    const std::vector<double> eeta = EV::EtaEdges(), em = EV::MinvEdges();
    const std::vector<double> ptf = S.pt_edges;   // the eps^reco pT axis of the inT definition
    const TAxis apt((int)ptf.size() - 1, ptf.data()), aeta((int)eeta.size() - 1, eeta.data()), am((int)em.size() - 1, em.data());
    auto in = [](const TAxis& a, float v) { const int b = a.FindFixBin(v); return b >= 1 && b <= a.GetNbins(); };
    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && " + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    ROOT::RDataFrame dft_all("muon_pair_tree_sign2", truth_file);
    ROOT::RDF::RNode dft0 = dft_all;
    if (max_entries > 0) dft0 = dft0.Range(max_entries);
    auto dft = OverlayEvGeo::ApplyPair(dft0, truth_file)
        .Define("pass_signal_truth", sig_truth)
        .Define("in_grid", [apt, aeta, am, in](float pt, float eta, float m) { return in(apt, pt) && in(aeta, eta) && in(am, m); },
                {"truth_pair_pt", "truth_pair_eta", "truth_minv"})
        .Filter("pass_signal_truth && in_grid", "inT");

    std::vector<ROOT::RDF::RResultPtr<TH1D>> hs;
    std::string ntrk_list;
    for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) {
        const std::string tag = PbPbRecoEffNtrk::Tag(k);
        ntrk_list += (ntrk_list.empty() ? "" : ",") + tag.substr(1);
        const std::string cf = "ntrk_HItight >= " + std::to_string(PbPbRecoEffNtrk::Lo(k)) + " && ntrk_HItight < " + std::to_string(PbPbRecoEffNtrk::Hi(k));
        auto drk = dfr.Filter(cf);
        auto dtk = dft.Filter(cf);
        for (size_t j = 0; j + 1 < ept.size(); ++j) {
            const std::string rc = Form("pair_pt >= %.10g && pair_pt < %.10g", ept[j], ept[j + 1]);
            const std::string tc = Form("truth_pair_pt >= %.10g && truth_pair_pt < %.10g", ept[j], ept[j + 1]);
            auto drj = drk.Filter(rc);
            const std::string nw = "h_reco_sf2024" + tag + Form("_pt%zu", j), nc = "h_reco_counts" + tag + Form("_pt%zu", j);
            const std::string nt = "h_truthT" + tag + Form("_pt%zu", j);
            hs.push_back(drj.Histo1D(ROOT::RDF::TH1DModel(nw.c_str(), ";reco #eta^{pair};", (int)fine.size() - 1, fine.data()), "pair_eta", "w_sf2024"));
            hs.push_back(drj.Histo1D(ROOT::RDF::TH1DModel(nc.c_str(), ";reco #eta^{pair};", (int)fine.size() - 1, fine.data()), "pair_eta"));
            hs.push_back(dtk.Filter(tc).Histo1D(ROOT::RDF::TH1DModel(nt.c_str(), ";truth #eta^{pair};", (int)fine.size() - 1, fine.data()),
                                                "truth_pair_eta", "weight"));
        }
    }
    auto n_sel = dfr_sel.Count();
    auto n_reco = dfr.Count();
    auto n_T = dft.Count();

    TFile f(out.c_str(), "RECREATE");
    for (auto& h : hs) h->Write();
    TNamed("reco_input", reco_file.c_str()).Write();
    TNamed("truth_input", truth_file.c_str()).Write();
    TNamed("reco_sel", (reco_sel + " && " + pythia_real).c_str()).Write();
    TNamed("ntrk_bins", ntrk_list.c_str()).Write();
    TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();
    TNamed("sf_release", MuonRecoSFMap::kRelease).Write();
    if (max_entries > 0) TNamed("test_run", Form("TEST RUN: max_entries=%lld -- not a result", max_entries)).Write();
    TNamed("definition", "reco = overlay FULL reco-seeded OS, both muons real_pythia, crossx reco sel, weight x evgeo x SF1SF2 (SF_2024); "
           "counts = unweighted; truthT = truth-seeded OS inT, weight x evgeo; per N_trk^HI-Tight class (PbPbRecoEffNtrkBins.h, pair-level "
           "ntrk_HItight) and pair_pt_coarse_bins; eta^pair on pair_eta_measured_bins; docs/tracking/pbpb_reco_eff_pair_eta_reweighting.md 4").Write();
    f.Close();
    std::cout << "[rw-ref pbpb] reco sel pairs " << *n_sel << ", of which Pythia-real " << *n_reco << ", truth T pairs " << *n_T << " -> " << out << "\n";
}
