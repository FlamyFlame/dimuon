// =================================================================================================
// fill_pp24_fullsim_pair_bin_migration.C
//
// Bin-migration ingredients for the bin-by-bin vs full-unfolding decision
// (docs/tracking/pair_bin_migration_bin_by_bin_feasibility.md, Physics Procedure §2-§3a).
//
// Input : the ntuple-processing output muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_full.root,
//         tree muon_pair_tree_sign2 (truth OS pairs), weight `weight` -- exactly the RDF class's
//         `df_op_weighted` (RDFBasedHistFillingBaseClass::CreateBaseRDFsBaseCommon, no extra filter).
// Cuts  : the SAME expression builders as RDFBasedHistFillingPythiaFullsim.cxx
//         (ParamsSet::SignalMinvCutExpr / SignalPairPtCutExpr, RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr).
// Axes  : pair pT = PairRecoEffSample::pt_edges (pp_full: ParamsSet::pair_pt_reco_effcy_bins, finer low-pT bins,
//         docs/tracking/pair_reco_eff_fine_low_pt_interp.md; overlay FULL: the same, D17; overlay_test / opt-in
//         _ptcoarse: ParamsSet::pair_pt_coarse_bins),
//         CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap,
//         ParamsSet::SignalMinvRecoEffcyBins(), CommonEffcyConfig::dr_bins_edges_for_reco_effcy.
//
//   T = truth signal region (mass window, pair pT) with truth (pT, eta^pair, m) inside the axes
//   R = pair passes WP + RECO signal selection incl. gap cuts (= the applied eps_reco numerator's
//       reco leg); a reco value outside an axis goes to the overflow = migrated out of range
//
// Written per variable x (1D: pair_pt, pair_eta, minv, dr; 3D cell index: cell_minv = (pT,eta,m),
// cell_dr = (pT,eta,dR)):
//   h_<x>_T            N[T]        vs truth x           (WP-independent)
//   h_<x>_TR_<wp>      N[T and R]  vs truth x
//   h_<x>_M_<wp>       N[T and R]  truth x (X) vs reco x (Y)
//   h_<x>_R_<wp>       N[R]        vs reco x  (truth anywhere)
//   h_<x>_Rout_<wp>    N[R and !T] vs reco x  (feed-in from outside the measured range)
// 3D cells are flattened as (i_pt * N_eta + i_eta) * N_z + i_z, 0-based.
//   h_cell_minv_TRlnpt_<wp>  sum w * ln(RECO pair pT) of T and R pairs vs RECO cell_minv (pre-D11 node population, kept)
//   h_cell_minv_Rlnpt_<wp>   sum w * ln(RECO pair pT) of ALL R pairs vs RECO cell_minv (= the D11 numerator population
//                            N[R_j] = R^all_j, truth anywhere): / N[R_j] = the pair-pT interpolation node of the reco-binned eps
// WEIGHT w = `weight` x (PAIR_RECO_EFF_RW set, pp_full only) the truth eta^pair weight of Utilities/PairEtaReweightEvaluator.h
//   at the pair's TRUTH pT and eta^pair (docs/tracking/pp_reco_eff_pair_eta_reweighting.md D10); every leg (T, R, TR, M, nodes).
//   The closure against the (unweighted) RDF-class legs is run only without reweighting.
// TNamed "pair_pt_binning" = PairRecoEffSample::pt_binning_name.
// VERTEX-Z WEIGHT STUDY (env OVERLAY_EVGEO_STUDY = ntrk | ntrk_vtxz, overlay FULL only; D17 of
//   docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md): w = weight x OverlayEvGeo::StudyFactor (event fields of m1,
//   pair-level ntrk_HItight), centrality = OCCUPANCY-matched OverlayEvGeo::OccupancyCentrality(ntrk_HItight) instead of
//   avg_centrality on every leg, products _evgeo_<variant>, no closure vs the FCal-binned RDF legs.
//
// Closure: N[T] and N[T and R] in cell_dr / cell_minv (summed onto the coarse pT axis) are compared with the RDF-class 3D
// `h_truth_{dr,minv}_effcy_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse_op{_pass_signal_truth,
// _pass_<wp>_and_signal_truth_and_reco}` cell by cell; the macro THROWS on a mismatch.
//
// Sample: FillPairBinMigration(const PairRecoEffSample&) is the shared core (../pair_reco_eff_sample_cfg.h).
// The pp24 entry point below runs it on "pp_full" with the unchanged paths; the HIJING-overlay entry
// point (fill_overlay_fullsim_pair_bin_migration.C) runs it per FCal centrality bin: the SAME cuts and
// axes, plus the RDF overlay class's centrality selection avg_centrality in [lo, hi) on every leg, and
// the closure against its `_ctr<lo>_<hi>` 3D legs.
//
// Usage (from Analysis/plotting_codes/reco_effcy/bin_migration/):
//   root -l -b -q 'fill_pp24_fullsim_pair_bin_migration.C+'
// =================================================================================================

#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "../pair_reco_eff_sample_cfg.h"
#include "../../../Utilities/PairEtaReweightEvaluator.h"
#include "../../../Utilities/PairRecoEffDefinition.h"
#include "../../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights (FULL overlay)

namespace {

struct Axes {
    std::vector<double> pt, eta, minv, dr;
};

Axes CanonicalAxes(const PairRecoEffSample& S)
{
    static const CommonEffcyConfig cfg{};
    Axes a;
    a.pt = S.pt_edges;
    a.eta.push_back(cfg.pair_eta_proj_ranges_coarse_incl_gap.front().first);
    for (const auto& r : cfg.pair_eta_proj_ranges_coarse_incl_gap) a.eta.push_back(r.second);
    a.minv = ParamsSet::SignalMinvRecoEffcyBins();
    a.dr.assign(cfg.dr_bins_edges_for_reco_effcy.begin(), cfg.dr_bins_edges_for_reco_effcy.end());
    return a;
}

// 0-based bin index on the given edges (TAxis convention: low edge inclusive), -1 outside.
struct BinIdx {
    TAxis ax;
    explicit BinIdx(const std::vector<double>& e) : ax((int)e.size() - 1, e.data()) {}
    int operator()(double v) const
    {
        const int b = ax.FindFixBin(v);
        return (b >= 1 && b <= ax.GetNbins()) ? b - 1 : -1;
    }
};

} // namespace

void FillPairBinMigration(const PairRecoEffSample& S0)
{
    PairRecoEffSample S = S0;
    ApplyOverlayEvgeoStudy(S);   // env OVERLAY_EVGEO_STUDY (overlay FULL only; no-op when unset)
    const Axes A = CanonicalAxes(S);
    const int npt = A.pt.size() - 1, neta = A.eta.size() - 1, nm = A.minv.size() - 1,
              ndr = A.dr.size() - 1;
    const int ncell_m = npt * neta * nm, ncell_dr = npt * neta * ndr;

    const std::string in_file  = S.ntup_path;
    const std::string hist_file = S.hist_path;
    const std::string out_dir  = S.reco_dir;
    const std::string out_file = S.MigrationFile();
    std::cout << "[io] input " << in_file << "\n[io] closure hists " << hist_file << "\n[io] output " << out_file << "\n";
    gSystem->mkdir(out_dir.c_str(), true);

    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df_all("muon_pair_tree_sign2", in_file);
    // Overlay: one centrality bin (FULL: occupancy-matched, D26; TEST: FCal), the RDF overlay class's own filter (avg_centrality in [lo, hi)).
    ROOT::RDF::RNode df0 = df_all;
    // FULL overlay (D26): event-geometry weights + OCCUPANCY-matched centrality (weight, avg_centrality redefined; D17 study
    // variant honoured by OverlayEvGeo::ApplyPair). TEST samples: unchanged.
    if (S.evgeo_weighted) df0 = OverlayEvGeo::ApplyPair(df0, in_file, S.evgeo_study);
    if (S.is_overlay) df0 = S.ClassFilter(df0);   // event class: centrality (avg_centrality) or N_trk^{HI Tight} (overlay_ntrk)

    const BinIdx bpt(A.pt), beta(A.eta), bm(A.minv), bdr(A.dr);
    // Signal definitions: the RDF class's own strings (RDFBasedHistFillingPythiaFullsim.cxx).
    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                                + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    const std::string sig_reco  = "(m1.reco_match && m2.reco_match) ? (" + ParamsSet::SignalMinvCutExpr("minv")
                                + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
                                + RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr() + ") : false";

    ROOT::RDF::RNode df = df0
        .Define("pass_signal_truth", sig_truth)
        .Define("pass_signal_reco",  sig_reco)
        .Define("t_pt",   [bpt](float v)  { return bpt(v);  }, {"truth_pair_pt"})
        .Define("t_eta",  [beta](float v) { return beta(v); }, {"truth_pair_eta"})
        .Define("t_m",    [bm](float v)   { return bm(v);   }, {"truth_minv"})
        .Define("t_dr",   [bdr](float v)  { return bdr(v);  }, {"truth_dr"})
        .Define("r_pt",   [bpt](float v)  { return bpt(v);  }, {"pair_pt"})
        .Define("r_eta",  [beta](float v) { return beta(v); }, {"pair_eta"})
        .Define("r_m",    [bm](float v)   { return bm(v);   }, {"minv"})
        .Define("r_dr",   [bdr](float v)  { return bdr(v);  }, {"dr"})
        .Define("inT", "pass_signal_truth && t_pt >= 0 && t_eta >= 0 && t_m >= 0")
        .Define("t_cell_minv", Form("(t_pt >= 0 && t_eta >= 0 && t_m >= 0) ? (t_pt * %d + t_eta) * %d + t_m : -1", neta, nm))
        .Define("r_cell_minv", Form("(r_pt >= 0 && r_eta >= 0 && r_m >= 0) ? (r_pt * %d + r_eta) * %d + r_m : -1", neta, nm))
        .Define("t_cell_dr",   Form("(t_pt >= 0 && t_eta >= 0 && t_dr >= 0) ? (t_pt * %d + t_eta) * %d + t_dr : -1", neta, ndr))
        .Define("r_cell_dr",   Form("(r_pt >= 0 && r_eta >= 0 && r_dr >= 0) ? (r_pt * %d + r_eta) * %d + r_dr : -1", neta, ndr))
        // index columns as doubles (+0.5 -> bin centre) for the cell histograms
        .Define("t_cell_minv_d", "t_cell_minv + 0.5").Define("r_cell_minv_d", "r_cell_minv + 0.5")
        .Define("t_cell_dr_d",   "t_cell_dr + 0.5").Define("r_cell_dr_d",   "r_cell_dr + 0.5")
        ;
    // per-pair analysis weight: MC weight x (optional) truth eta^pair reweighting
    std::shared_ptr<PairEtaReweightEvaluator> rwev;
    if (!S.rw_version.empty()) {
        rwev = std::make_shared<PairEtaReweightEvaluator>();
        rwev->Load(PairEtaReweightFile(S.rw_version, true), S.rw_version);   // Tight-derived weights for BOTH WPs (D10; no Medium weight exists)
        df = df.Define("w_ana", [rwev](double w, float pt, float eta) { return w * rwev->Eval(pt, eta); },
                       {"weight", "truth_pair_pt", "truth_pair_eta"});
    } else {
        df = df.Define("w_ana", "double(weight)");
    }
    df = df.Define("w_lnpt_reco", "w_ana * std::log(double(pair_pt))");   // interpolation-node sums (reco pT)

    struct Var {
        std::string key, tcol, rcol;
        std::vector<double> edges;  // empty -> cell index axis with ncell bins
        int ncell;
    };
    const std::vector<Var> vars = {
        {"pair_pt",   "truth_pair_pt",  "pair_pt",  A.pt,   0},
        {"pair_eta",  "truth_pair_eta", "pair_eta", A.eta,  0},
        {"minv",      "truth_minv",     "minv",     A.minv, 0},
        {"dr",        "truth_dr",       "dr",       A.dr,   0},
        {"cell_minv", "t_cell_minv_d",  "r_cell_minv_d", {}, ncell_m},
        {"cell_dr",   "t_cell_dr_d",    "r_cell_dr_d",   {}, ncell_dr},
    };
    auto model1 = [](const Var& v, const std::string& n) {
        return v.edges.empty() ? ROOT::RDF::TH1DModel(n.c_str(), "", v.ncell, 0.0, v.ncell)
                               : ROOT::RDF::TH1DModel(n.c_str(), "", (int)v.edges.size() - 1, v.edges.data());
    };
    auto model2 = [](const Var& v, const std::string& n) {
        return v.edges.empty()
            ? ROOT::RDF::TH2DModel(n.c_str(), "", v.ncell, 0.0, v.ncell, v.ncell, 0.0, v.ncell)
            : ROOT::RDF::TH2DModel(n.c_str(), "", (int)v.edges.size() - 1, v.edges.data(),
                                   (int)v.edges.size() - 1, v.edges.data());
    };

    std::vector<ROOT::RDF::RResultPtr<TH1D>> h1;
    std::vector<ROOT::RDF::RResultPtr<TH2D>> h2;
    auto dT = df.Filter("inT");
    for (const auto& v : vars)
        h1.push_back(dT.Histo1D(model1(v, "h_" + v.key + "_T"), v.tcol, "w_ana"));
    for (const std::string wp : {"tight", "medium"}) {
        // R = the APPLIED eps_reco reco selection, nothing more: a reco value outside an axis
        // (reco pair pT > top edge; reco dR > top edge is possible in principle) lands in the overflow (cell index -1 -> underflow)
        // and counts as migrated OUT of the measured range.
        auto dR  = df.Filter("pair_pass_" + wp + " && pass_signal_reco");
        auto dTR = dR.Filter("inT");
        auto dRo = dR.Filter("!inT");
        for (const auto& v : vars) {
            h1.push_back(dTR.Histo1D(model1(v, "h_" + v.key + "_TR_" + wp), v.tcol, "w_ana"));
            h2.push_back(dTR.Histo2D(model2(v, "h_" + v.key + "_M_" + wp), v.tcol, v.rcol, "w_ana"));
            h1.push_back(dR.Histo1D(model1(v, "h_" + v.key + "_R_" + wp), v.rcol, "w_ana"));
            h1.push_back(dRo.Histo1D(model1(v, "h_" + v.key + "_Rout_" + wp), v.rcol, "w_ana"));
        }
        h1.push_back(dTR.Histo1D(model1(vars[4], "h_cell_minv_TRlnpt_" + wp), "r_cell_minv_d", "w_lnpt_reco"));
        h1.push_back(dR.Histo1D(model1(vars[4], "h_cell_minv_Rlnpt_" + wp), "r_cell_minv_d", "w_lnpt_reco"));   // D11 nodes
    }
    // overlay_ntrk (DD4 of docs/tracking/pbpb_reco_eff_ntrk_binning.md): the TRUTH-binned eps_reco legs, i.e. the TH3D the RDF
    // overlay class books per centrality (RDFBasedHistFillingPythiaFullsimOverlay.cxx: node filters pass_signal_truth and
    // pair_pass_<wp> && pass_signal_truth && pass_signal_reco, vars (truth_pair_pt_coarse, truth_pair_eta_coarse, truth_{dr,minv}_effcy),
    // weighted) -- here per N_trk class, on axes cloned from the RDF file's own centrality legs (identical binning by construction).
    std::vector<ROOT::RDF::RResultPtr<TH3D>> h3;
    if (S.truth_legs_in_migration) {
        TFile frdf(S.rdf_hist_path.c_str(), "READ");
        if (frdf.IsZombie()) throw std::runtime_error("truth legs: cannot open the RDF axis-reference file " + S.rdf_hist_path);
        const std::string pfx_ref = "_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse_op_ctr0_5_pass_signal_truth";
        for (const std::string z : {"dr", "minv"}) {
            auto* ref = dynamic_cast<TH3D*>(frdf.Get(("h_truth_" + z + "_effcy" + pfx_ref).c_str()));
            if (!ref) throw std::runtime_error("truth legs: no axis reference h_truth_" + z + "_effcy" + pfx_ref + " in " + S.rdf_hist_path);
            auto edges = [](const TAxis* ax) { std::vector<double> e; for (int i = 1; i <= ax->GetNbins() + 1; ++i) e.push_back(ax->GetBinLowEdge(i)); return e; };
            const std::vector<double> ex = edges(ref->GetXaxis()), ey = edges(ref->GetYaxis()), ez = edges(ref->GetZaxis());
            static const ParamsSet pms_ref{};
            auto same = [](const std::vector<double>& a, const std::vector<double>& b) {
                if (a.size() != b.size()) return false;
                for (size_t i = 0; i < a.size(); ++i) if (std::fabs(a[i] - b[i]) > 1e-5 * std::max(1.0, std::fabs(b[i]))) return false;
                return true; };
            if (!same(ex, pms_ref.pair_pt_coarse_bins) || !same(ey, A.eta) || !same(ez, z == "dr" ? A.dr : A.minv))
                throw std::runtime_error("truth legs: RDF reference axes differ from the canonical ones for " + z);
            const std::string zcol = z == "dr" ? "truth_dr" : "truth_minv";
            const std::string base = "h_truth_" + z + "_effcy_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse_op" + S.ctr_tag;
            auto model3 = [&](const std::string& n) {
                return ROOT::RDF::TH3DModel(n.c_str(), "", (int)ex.size() - 1, ex.data(), (int)ey.size() - 1, ey.data(), (int)ez.size() - 1, ez.data()); };
            h3.push_back(df.Filter("pass_signal_truth").Histo3D(model3(base + "_pass_signal_truth"), "truth_pair_pt", "truth_pair_eta", zcol, "w_ana"));
            for (const std::string wp : {"tight", "medium"})
                h3.push_back(df.Filter("pair_pass_" + wp + " && pass_signal_truth && pass_signal_reco")
                                 .Histo3D(model3(base + "_pass_" + wp + "_and_signal_truth_and_reco"), "truth_pair_pt", "truth_pair_eta", zcol, "w_ana"));
        }
    }
    // Bookkeeping: T pairs outside the dR axis (must be 0: dR is kinematically bounded) and
    // Tight-selected reco pairs outside the (pT, eta, m) axes.
    auto n_T_dr_out  = dT.Filter("t_dr < 0").Sum<double>("w_ana");
    auto n_R_axisout = df.Filter("pair_pass_tight && pass_signal_reco && !(r_pt >= 0 && r_eta >= 0 && r_m >= 0)").Sum<double>("w_ana");
    auto n_R_dr_out  = df.Filter("pair_pass_tight && pass_signal_reco && r_dr < 0").Sum<double>("w_ana");
    auto n_R_sel     = df.Filter("pair_pass_tight && pass_signal_reco").Sum<double>("w_ana");

    TFile fout(out_file.c_str(), "RECREATE");
    for (auto& h : h1) h->Write();   // RDF weighted fills already carry Sumw2
    for (auto& h : h2) h->Write();
    for (auto& h : h3) h->Write();
    if (S.truth_legs_in_migration)   // the truth-binned builder's definition guard reads it from this file (DD4)
        TNamed(PairRecoEffDefinition::Key(), PairRecoEffDefinition::Value()).Write();
    // Axes and the definition, for the plotter (it re-verifies them against the canonical source).
    TNamed("definition",
           "T = truth signal region (truth mass window && truth pair pT) && truth (pT, eta^pair, m) inside "
           "the canonical axes; R = pair_pass_<wp> && pass_signal_reco (reco mass window, pair pT, gap "
           "cuts incl. |eta^pair|) = exactly the applied eps_reco reco leg; a reco value outside an axis "
           "(only reco pT > top edge occurs) is in the overflow (underflow for the cell-index histograms) = migrated out; category = all truth OS "
           "pairs (_op); docs/tracking/pair_bin_migration_bin_by_bin_feasibility.md").Write();
    TNamed("input", in_file.c_str()).Write();
    TNamed("pair_pt_binning", S.pt_binning_name.c_str()).Write();
    TNamed("reweight", S.rw_version.empty() ? "none" : (S.rw_version + " " + PairEtaReweightFile(S.rw_version, true)).c_str()).Write();
    if (S.is_overlay)
        TNamed(S.class_key.c_str(), (S.ClassProvenance() + ": " + S.ClassRangeText() + " on every leg (T, R, M)").c_str()).Write();
    if (S.evgeo_weighted) TNamed("overlay_event_geometry_weight", OverlayEvGeo::Get().tag.c_str()).Write();
    if (!S.evgeo_study.empty())
        TNamed("overlay_evgeo_study", (S.evgeo_study + ", weights " + OverlayEvGeo::Get().tag).c_str()).Write();
    fout.Close();

    std::cout << "[info] T pairs outside the dR axis (weight): " << *n_T_dr_out << "\n"
              << "[info] Tight R pairs outside the dR axis: " << 100.0 * *n_R_dr_out / *n_R_sel << " %\n"
              << "[info] Tight R pairs outside the (pT, eta, m) axes: " << 100.0 * *n_R_axisout / *n_R_sel << " %\n";
    if (*n_T_dr_out != 0.0) throw std::runtime_error("T pairs outside the dR axis -- dR axis does not cover T");

    if (rwev) rwev->PrintStats();
    // ---- closure against the RDF-class 3D eps_reco legs (unweighted -> only without reweighting) ----
    if (!S.rw_version.empty()) { std::cout << "[closure] skipped: reweighted (" << S.rw_version << ") vs unweighted RDF legs\n[done] " << out_file << "\n"; return; }
    if (!S.evgeo_study.empty()) { std::cout << "[closure] skipped: event-geometry study variant (" << S.evgeo_study << ") vs the nominal RDF legs\n[done] " << out_file << "\n"; return; }
    TFile fh(hist_file.c_str(), "READ");
    TFile fm(out_file.c_str(), "READ");
    auto get = [&](const std::string& n) {
        auto* h = dynamic_cast<TH1D*>(fm.Get(n.c_str()));
        if (!h) throw std::runtime_error("missing " + n);
        return h;
    };
    const std::string b3 = "_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse_op" + S.ctr_tag;
    auto cmp = [&](const std::string& mine, const std::string& name3d, const std::string& what, int nz) {
        CompareCellsSummedToTH3(&fh, get(mine), name3d, what, A.pt, neta, nz); };
    cmp("h_cell_dr_T",   "h_truth_dr_effcy" + b3 + "_pass_signal_truth",   "cell_dr T", ndr);
    cmp("h_cell_minv_T", "h_truth_minv_effcy" + b3 + "_pass_signal_truth", "cell_minv T", nm);
    for (const std::string wp : {"tight", "medium"}) {
        cmp("h_cell_dr_TR_" + wp,   "h_truth_dr_effcy" + b3 + "_pass_" + wp + "_and_signal_truth_and_reco",   "cell_dr TR " + wp, ndr);
        cmp("h_cell_minv_TR_" + wp, "h_truth_minv_effcy" + b3 + "_pass_" + wp + "_and_signal_truth_and_reco", "cell_minv TR " + wp, nm);
    }
    std::cout << "[done] " << out_file << "\n";
}

void fill_pp24_fullsim_pair_bin_migration()
{
    FillPairBinMigration(GetPairRecoEffSample("pp_full"));
}
