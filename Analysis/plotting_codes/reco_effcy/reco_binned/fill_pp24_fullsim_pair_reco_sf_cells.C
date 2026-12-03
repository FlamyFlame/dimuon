// =================================================================================================
// fill_pp24_fullsim_pair_reco_sf_cells.C
//
// SF-weighted (pair pT, eta^pair, m_mumu) cell ingredients of the data-corrected reco-binned pair reco efficiency applied by
// the pp24 cross-section (docs/tracking/pp_crossx_propagation_202611.md, Physics Procedure §2, §3a):
//
//   eps^{reco,SF}_j = sum_{R_j} w_rw * weight * SF_1 * SF_2 / sum_{T_j} w_rw * weight
//   R_j : reco-matched + WP + reco signal cuts incl. gap cuts, RECO kinematics in j, truth ANYWHERE (D11, migration-in);
//   SF_i = SF_2024(reco pT, eta, phi), Utilities/MuonRecoSFMap.h (D1, USER 2026-11-24; pT < 5 GeV -> [5,6) GeV map bin);
//   w_rw = truth eta^pair weight (Utilities/PairEtaReweightEvaluator.h), env PAIR_RECO_EFF_RW = rw_smooth | rw_interp, unset = 1.
//
// Input : S.ntup_path, muon_pair_tree_sign2 (the migration file's own tree). Cuts / axes / weight: identical to
//         ../bin_migration/fill_pp24_fullsim_pair_bin_migration.C of the same version; ENFORCED: the cells without SF filled
//         here must equal that migration file cell by cell, else this THROWS.
// Output: reco_eff/pair_reco_sf_cells_<product_label>.root
//   h_cell_minv_T, h_cell_minv_{R,TR}_<wp>, h_cell_minv_M_<wp>        weight w_ana = w_rw * weight (identity check, errors)
//   h_cell_minv_{R,TR}_sf_<wp>, h_cell_minv_M_sf_<wp>                 w_ana * SF_1 * SF_2 (R leg only; T has no SF)
//   h_cell_minv_Rlnpt_sf_<wp>                                         same weight x ln(reco pair pT): interpolation nodes
//   h_pair_pt_T
// The 2026-10-13 version (stored SF_2022, coarse pT axis; still the anchor of the frozen Pb+Pb placeholder) is archived in
// reco_eff/backup/sf2022_coarse_20261013/.
//
// Sample: FillPairRecoSFCells(const PairRecoEffSample&) is the shared core (../pair_reco_eff_sample_cfg.h). The pp24 entry point
// below runs it on "pp_full" with the unchanged paths; fill_overlay_fullsim_pair_reco_sf_cells.C runs it on the HIJING-overlay FULL
// sample per centrality class (docs/tracking/pbpb_overlay_full_efficiencies.md): the SAME population, weights and centrality as
// the overlay migration filler -- D26 event-geometry weights + OCCUPANCY centrality (OverlayEvGeo::ApplyPair, nominal, never a D17
// study variant), avg_centrality in [lo, hi) on every leg, w_rw = 1 (no eta^pair reweighting for Pb+Pb) -- proven by the same
// cell-by-cell identity check against the overlay migration file. Overlay TEST samples and the _ptcoarse variant refuse.
//
// Usage: [PAIR_RECO_EFF_RW=<version>] root -l -b -q 'fill_pp24_fullsim_pair_reco_sf_cells.C+'
// =================================================================================================

#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "../../../Utilities/MuonRecoSFMap.h"
#include "../../../Utilities/PairEtaReweightEvaluator.h"
#include "../../../Utilities/PairRecoEffRecoBinnedEvaluator.h"
#include "../pair_reco_eff_sample_cfg.h"
#include "../../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights (FULL overlay)

namespace {

struct BinIdx {
    TAxis ax;
    explicit BinIdx(const std::vector<double>& e) : ax((int)e.size() - 1, e.data()) {}
    int operator()(double v) const
    {
        const int b = ax.FindFixBin(v);
        return (b >= 1 && b <= ax.GetNbins()) ? b - 1 : -1;
    }
};

void CompareIdentical(const TH1* mine, TFile* fmig, const std::string& name)
{
    auto* ref = dynamic_cast<TH1*>(fmig->Get(name.c_str()));
    if (!ref) throw std::runtime_error("identity check: migration file has no " + name);
    if (ref->GetNcells() != mine->GetNcells()) throw std::runtime_error("identity check: cell count differs for " + name);
    double max_rel = 0;
    for (int b = 0; b < ref->GetNcells(); ++b) {
        const double a = ref->GetBinContent(b), c = mine->GetBinContent(b);
        if (a == 0 && c == 0) continue;
        max_rel = std::max(max_rel, std::fabs(a - c) / std::max(std::fabs(a), std::fabs(c)));
    }
    std::cout << "[identity] " << name << " vs migration file: max |rel diff| = " << max_rel << "\n";
    if (max_rel > 1e-6) throw std::runtime_error("identity check FAILED for " + name);
}

// The overlay migration file's centrality TNamed (FillPairBinMigration), copied verbatim.
std::string CentralityStamp(const PairRecoEffSample& S)
{
    return Form("%s %d-%d %%: avg_centrality in [%d, %d) on every leg (T, R, M)", S.ctr_kind.c_str(), S.ctr_lo, S.ctr_hi, S.ctr_lo, S.ctr_hi);
}

}  // namespace

void FillPairRecoSFCells(const PairRecoEffSample& S)
{
    using EV = PairRecoEffRecoBinnedEvaluator;
    if (!S.SFAllowed())
        throw std::runtime_error("FillPairRecoSFCells: SF cells are defined for pp_full and the FULL overlay (fine pT axis) only, not '"
                                 + S.key + "' / " + S.pt_binning_name);
    if (!S.evgeo_study.empty()) throw std::runtime_error("FillPairRecoSFCells: D17 event-geometry study variants are not supported");
    const std::vector<double> ept = S.pt_edges, eeta = EV::EtaEdges(), em = EV::MinvEdges();
    const int npt = ept.size() - 1, neta = eeta.size() - 1, nm = em.size() - 1;
    const int ncell = npt * neta * nm;

    const std::string in_file  = S.ntup_path;
    const std::string mig_file = S.MigrationFile();
    const std::string out_file = S.SFCellsFile();
    const std::string rw_tag   = S.rw_version.empty() ? "none" : S.rw_version + " " + PairEtaReweightFile(S.rw_version, true);
    {   // the migration file must be the same version and axis (checked BEFORE the output is recreated)
        std::unique_ptr<TFile> fmg(TFile::Open(mig_file.c_str(), "READ"));
        if (!fmg || fmg->IsZombie()) throw std::runtime_error("cannot open " + mig_file);
        auto* tb = dynamic_cast<TNamed*>(fmg->Get("pair_pt_binning"));
        auto* tr = dynamic_cast<TNamed*>(fmg->Get("reweight"));
        if (!tb || S.pt_binning_name != tb->GetTitle()) throw std::runtime_error("SF cells: migration file pair-pT binning differs");
        if (!tr || rw_tag != tr->GetTitle()) throw std::runtime_error("SF cells: migration file reweighting differs from '" + rw_tag + "'");
        if (S.evgeo_weighted) OverlayEvGeo::RequireStamp(fmg.get(), "FillPairRecoSFCells (migration file)");   // D26, nominal only
        if (S.is_overlay) {   // the SAME centrality class and centrality kind (identity check below proves the population)
            auto* tc = dynamic_cast<TNamed*>(fmg->Get("centrality"));
            if (!tc || CentralityStamp(S) != tc->GetTitle())
                throw std::runtime_error("SF cells: migration file centrality '" + std::string(tc ? tc->GetTitle() : "none")
                                         + "' != '" + CentralityStamp(S) + "'");
        }
    }

    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df_all("muon_pair_tree_sign2", in_file);
    // Overlay: exactly FillPairBinMigration (../bin_migration/fill_pp24_fullsim_pair_bin_migration.C): FULL = D26 event-geometry
    // weights + occupancy centrality (weight, avg_centrality redefined), then avg_centrality in [lo, hi). pp: the tree as is.
    ROOT::RDF::RNode df0 = df_all;
    if (S.evgeo_weighted) df0 = OverlayEvGeo::ApplyPair(df0, in_file);
    if (S.is_overlay) {
        const int lo = S.ctr_lo, hi = S.ctr_hi;
        df0 = df0.Filter([lo, hi](int ctr) { return ctr >= lo && ctr < hi; }, {"avg_centrality"});
    }

    const BinIdx bpt(ept), beta(eeta), bm(em);
    // Same strings as fill_pp24_fullsim_pair_bin_migration.C.
    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                                + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    const std::string sig_reco  = "(m1.reco_match && m2.reco_match) ? (" + ParamsSet::SignalMinvCutExpr("minv")
                                + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
                                + RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr() + ") : false";

    ROOT::RDF::RNode df = df0
        .Define("pass_signal_truth", sig_truth)
        .Define("pass_signal_reco",  sig_reco)
        .Define("t_pt",  [bpt](float v)  { return bpt(v);  }, {"truth_pair_pt"})
        .Define("t_eta", [beta](float v) { return beta(v); }, {"truth_pair_eta"})
        .Define("t_m",   [bm](float v)   { return bm(v);   }, {"truth_minv"})
        .Define("r_pt",  [bpt](float v)  { return bpt(v);  }, {"pair_pt"})
        .Define("r_eta", [beta](float v) { return beta(v); }, {"pair_eta"})
        .Define("r_m",   [bm](float v)   { return bm(v);   }, {"minv"})
        .Define("inT", "pass_signal_truth && t_pt >= 0 && t_eta >= 0 && t_m >= 0")
        .Define("t_cell", Form("(t_pt >= 0 && t_eta >= 0 && t_m >= 0) ? (t_pt * %d + t_eta) * %d + t_m + 0.5 : -0.5", neta, nm))
        .Define("r_cell", Form("(r_pt >= 0 && r_eta >= 0 && r_m >= 0) ? (r_pt * %d + r_eta) * %d + r_m + 0.5 : -0.5", neta, nm));
    std::shared_ptr<PairEtaReweightEvaluator> rwev;
    if (!S.rw_version.empty()) {   // Tight-derived weights for both WPs, as in the migration filler
        rwev = std::make_shared<PairEtaReweightEvaluator>();
        rwev->Load(PairEtaReweightFile(S.rw_version, true), S.rw_version);
        df = df.Define("w_ana", [rwev](double w, float pt, float eta) { return w * rwev->Eval(pt, eta); },
                       {"weight", "truth_pair_pt", "truth_pair_eta"});
    } else {
        df = df.Define("w_ana", "double(weight)");
    }

    const ROOT::RDF::TH1DModel mcell("", "", ncell, 0.0, ncell);
    const ROOT::RDF::TH2DModel mcell2("", "", ncell, 0.0, ncell, ncell, 0.0, ncell);
    auto M1 = [&](const std::string& n) { auto m = mcell;  m.fName = n; return m; };
    auto M2 = [&](const std::string& n) { auto m = mcell2; m.fName = n; return m; };

    std::vector<ROOT::RDF::RResultPtr<TH1D>> h1;
    std::vector<ROOT::RDF::RResultPtr<TH2D>> h2;
    auto dT = df.Filter("inT");
    h1.push_back(dT.Histo1D(M1("h_cell_minv_T"), "t_cell", "w_ana"));
    h1.push_back(dT.Histo1D(ROOT::RDF::TH1DModel("h_pair_pt_T", ";p_{T}^{pair} [GeV]", npt, ept.data()), "truth_pair_pt", "w_ana"));
    std::vector<ROOT::RDF::RResultPtr<double>> sf_sum, w_sum;
    for (const std::string wp : {"tight", "medium"}) {
        auto sf = std::make_shared<const MuonRecoSFMap>(wp == "tight", "2024");
        auto dR  = df.Filter("pair_pass_" + wp + " && pass_signal_reco")
                     .Define("w_sf", [sf](double w, float p1, float e1, float f1, float p2, float e2, float f2) {
                                 return w * sf->Eval(p1, e1, f1) * sf->Eval(p2, e2, f2); },
                             {"w_ana", "m1.pt", "m1.eta", "m1.phi", "m2.pt", "m2.eta", "m2.phi"})
                     .Define("w_sf_lnpt", "w_sf * std::log(double(pair_pt))");
        auto dTR = dR.Filter("inT");
        h1.push_back(dR.Histo1D(M1("h_cell_minv_R_" + wp), "r_cell", "w_ana"));
        h1.push_back(dTR.Histo1D(M1("h_cell_minv_TR_" + wp), "t_cell", "w_ana"));
        h2.push_back(dTR.Histo2D(M2("h_cell_minv_M_" + wp), "t_cell", "r_cell", "w_ana"));
        h1.push_back(dR.Histo1D(M1("h_cell_minv_R_sf_" + wp), "r_cell", "w_sf"));
        h1.push_back(dTR.Histo1D(M1("h_cell_minv_TR_sf_" + wp), "t_cell", "w_sf"));
        h2.push_back(dTR.Histo2D(M2("h_cell_minv_M_sf_" + wp), "t_cell", "r_cell", "w_sf"));
        h1.push_back(dR.Histo1D(M1("h_cell_minv_Rlnpt_sf_" + wp), "r_cell", "w_sf_lnpt"));
        sf_sum.push_back(dR.Sum<double>("w_sf"));
        w_sum.push_back(dR.Sum<double>("w_ana"));
    }

    const std::string tmp_file = out_file + ".unverified";   // renamed only after the identity check passed
    TFile fout(tmp_file.c_str(), "RECREATE");
    for (auto& h : h1) h->Write();
    for (auto& h : h2) h->Write();
    TNamed("definition",
           "Cells as the migration file of the same version; _sf_<wp> = weight*SF_1*SF_2 (x w_rw; SF_2024 of MuonRecoSFMap at "
           "reco pT, eta, phi; pT < 5 GeV -> [5,6) GeV map bin) on the R leg; docs/tracking/pp_crossx_propagation_202611.md").Write();
    TNamed("input", in_file.c_str()).Write();
    TNamed("pair_pt_binning", S.pt_binning_name.c_str()).Write();
    TNamed("reweight", rw_tag.c_str()).Write();
    TNamed("sf_release", MuonRecoSFMap::kRelease).Write();
    TNamed("sf_period", "2024").Write();
    if (S.is_overlay) TNamed("centrality", CentralityStamp(S).c_str()).Write();
    if (S.evgeo_weighted) TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();
    fout.Close();

    const char* wps[2] = {"tight", "medium"};
    for (int i = 0; i < 2; ++i)
        std::cout << Form("[sf] %s: <SF_1 SF_2> over R = %.5f\n", wps[i], *sf_sum[i] / *w_sum[i]);
    if (rwev) rwev->PrintStats();

    std::unique_ptr<TFile> fm(TFile::Open(mig_file.c_str(), "READ"));
    std::unique_ptr<TFile> fo(TFile::Open(tmp_file.c_str(), "READ"));
    if (!fm || fm->IsZombie()) throw std::runtime_error("cannot open " + mig_file);
    auto mine = [&](const std::string& n) {
        auto* h = dynamic_cast<TH1*>(fo->Get(n.c_str()));
        if (!h) throw std::runtime_error("missing " + n);
        return h;
    };
    CompareIdentical(mine("h_cell_minv_T"), fm.get(), "h_cell_minv_T");
    for (const std::string wp : {"tight", "medium"})
        for (const std::string n : {"h_cell_minv_R_", "h_cell_minv_TR_", "h_cell_minv_M_"})
            CompareIdentical(mine(n + wp), fm.get(), n + wp);
    fo.reset();
    if (gSystem->Rename(tmp_file.c_str(), out_file.c_str()) != 0) throw std::runtime_error("cannot rename " + tmp_file);
    std::cout << "[done] " << out_file << "\n";
}

void fill_pp24_fullsim_pair_reco_sf_cells()
{
    FillPairRecoSFCells(GetPairRecoEffSample("pp_full"));
}
