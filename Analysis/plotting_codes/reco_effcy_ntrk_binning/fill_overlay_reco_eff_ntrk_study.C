// =================================================================================================
// fill_overlay_reco_eff_ntrk_study.C -- STUDY filler for the N_trk^{HI Tight} binning of the Pb+Pb pair reco efficiency
// (docs/tracking/pbpb_reco_eff_ntrk_binning.md, steps 1-3, DD1). Not a production product.
//
// Input : the FULL HIJING-overlay ntuple-processing output (PairRecoEffSample "overlay"), tree muon_pair_tree_sign2 (Pythia truth
//         OS pairs), event-geometry weights via OverlayEvGeo::ApplyPair with the weights tag of env OVERLAY_EVGEO_WEIGHT (this study:
//         frozen20261125_sumkde_full = ntp_qa D18). NO centrality cut (the N_trk axis replaces it).
// Cuts / axes: IDENTICAL to FillPairBinMigration (fill_pp24_fullsim_pair_bin_migration.C): same expression builders, same canonical
//         axes (pT = PairRecoEffSample::pt_edges = pair_pt_reco_effcy_bins for the reco-binned cells, pair_pt_coarse_bins for the
//         truth-binned (pT, eta^pair, dR) cells as the RDF overlay class), eta^pair coarse incl. gap, m reco-eff bins, dR reco-eff bins.
// Output: 2D histograms x = ntrk_HItight (10-track bins, 0-4000), y = flat 3D cell index (+0.5), weighted, Sumw2:
//   h2_T_minv   N[T]      vs truth cell_minv (fine pT)        h2_R_minv  N[R]   vs reco cell_minv (fine pT)   (reco-binned, D11)
//   h2_T_dr     N[T]      vs truth cell_dr (coarse pT)        h2_TR_dr   N[T&R] vs truth cell_dr (coarse pT)  (truth-binned)
//   h_ntrk_R    N[R] vs ntrk_HItight (1-track bins)  -- R = Tight, reco signal fiducial (step-1 distribution)
// split_vtxz (opt-in, 2026-12-08 vertex-z split study): additionally the four 2D maps per generated vertex-z point, suffix _vz<i>,
//   i = m1.ev_cfg_vtxz = index into OverlayPbPb24VtxZmm() (FullSimSampleType.h); same cuts / axes / weight (the D7c w_z is constant
//   inside one (slice, beam, b, z) group, so it only sets the group mix at that z); + h3_T_comp_vz: UNWEIGHTED T pairs per
//   (z, pT-hat slice ev_kin, beam*4+b) for the per-z production composition.
// =================================================================================================
#include <iostream>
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
#include <TVectorD.h>

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "../reco_effcy/pair_reco_eff_sample_cfg.h"
#include "../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"
#include <TH3D.h>

namespace {
struct BinIdx {
    TAxis ax;
    explicit BinIdx(const std::vector<double>& e) : ax((int)e.size() - 1, e.data()) {}
    int operator()(double v) const { const int b = ax.FindFixBin(v); return (b >= 1 && b <= ax.GetNbins()) ? b - 1 : -1; }
};
}

void fill_overlay_reco_eff_ntrk_study(std::string out_file, bool split_vtxz = false)
{
    if (out_file.find("/usatlasdata/") == std::string::npos) throw std::runtime_error("out_file must be in the data area");
    const PairRecoEffSample S = GetPairRecoEffSample("overlay", 24, 0);   // ctr_bin only for the label; NOT used as a cut
    if (!S.evgeo_weighted || S.pt_binning_name != "pair_pt_reco_effcy_bins") throw std::runtime_error("unexpected sample config");
    const std::string tag = OverlayEvGeo::Get().tag;
    if (tag != PbPbRecoEffNtrk::kWeightsTag) throw std::runtime_error("study requires OVERLAY_EVGEO_WEIGHT=" + std::string(PbPbRecoEffNtrk::kWeightsTag) + ", got " + tag);

    static const CommonEffcyConfig cfg{};
    static const ParamsSet pms{};
    std::vector<double> eta{cfg.pair_eta_proj_ranges_coarse_incl_gap.front().first};
    for (const auto& r : cfg.pair_eta_proj_ranges_coarse_incl_gap) eta.push_back(r.second);
    const std::vector<double> ptf = S.pt_edges, ptc = pms.pair_pt_coarse_bins, mv = ParamsSet::SignalMinvRecoEffcyBins();
    const std::vector<double> drv(cfg.dr_bins_edges_for_reco_effcy.begin(), cfg.dr_bins_edges_for_reco_effcy.end());
    const int neta = eta.size() - 1, nm = mv.size() - 1, ndr = drv.size() - 1, nptf = ptf.size() - 1, nptc = ptc.size() - 1;
    const int ncm = nptf * neta * nm, ncd = nptc * neta * ndr;

    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df_all("muon_pair_tree_sign2", S.ntup_path);
    ROOT::RDF::RNode df0 = OverlayEvGeo::ApplyPair(df_all, S.ntup_path);

    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && " + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    const std::string sig_reco  = "(m1.reco_match && m2.reco_match) ? (" + ParamsSet::SignalMinvCutExpr("minv") + " && "
                                + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && " + RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr() + ") : false";
    const BinIdx bptf(ptf), bptc(ptc), beta(eta), bm(mv), bdr(drv);
    auto df = df0.Define("pass_signal_truth", sig_truth).Define("pass_signal_reco", sig_reco)
        .Define("t_ptf", [bptf](float v) { return bptf(v); }, {"truth_pair_pt"})
        .Define("t_ptc", [bptc](float v) { return bptc(v); }, {"truth_pair_pt"})
        .Define("t_eta", [beta](float v) { return beta(v); }, {"truth_pair_eta"})
        .Define("t_m",   [bm](float v)   { return bm(v); },   {"truth_minv"})
        .Define("t_dr",  [bdr](float v)  { return bdr(v); },  {"truth_dr"})
        .Define("r_pt",  [bptf](float v) { return bptf(v); }, {"pair_pt"})
        .Define("r_eta", [beta](float v) { return beta(v); }, {"pair_eta"})
        .Define("r_m",   [bm](float v)   { return bm(v); },   {"minv"})
        .Define("inT", "pass_signal_truth && t_ptf >= 0 && t_eta >= 0 && t_m >= 0")
        .Define("t_cm", Form("(t_ptf >= 0 && t_eta >= 0 && t_m >= 0) ? (t_ptf * %d + t_eta) * %d + t_m + 0.5 : -0.5", neta, nm))
        .Define("r_cm", Form("(r_pt >= 0 && r_eta >= 0 && r_m >= 0) ? (r_pt * %d + r_eta) * %d + r_m + 0.5 : -0.5", neta, nm))
        .Define("t_cd", Form("(t_ptc >= 0 && t_eta >= 0 && t_dr >= 0) ? (t_ptc * %d + t_eta) * %d + t_dr + 0.5 : -0.5", neta, ndr))
        .Define("nt", "double(ntrk_HItight)")
        .Define("vz", "int(m1.ev_cfg_vtxz)").Define("kin", "double(m1.ev_kin)").Define("bb", "double(m1.ev_beam * 4 + m1.ev_cfg_b)");
    // truth-binned (coarse pT, dR) legs: T = truth signal + truth (pT_coarse, eta, dR) in axes, as the RDF overlay class's TH3D legs
    auto dT = df.Filter("inT");
    auto dTd = df.Filter("pass_signal_truth && t_cd >= 0");
    auto dR = df.Filter("pair_pass_tight && pass_signal_reco");
    auto dTRd = dTd.Filter("pair_pass_tight && pass_signal_reco");
    const int nx = 400; const double x0 = 0, x1 = 4000;
    auto hTm  = dT.Histo2D({"h2_T_minv", ";N_{trk}^{HI Tight};truth cell_minv", nx, x0, x1, ncm, 0., (double)ncm}, "nt", "t_cm", "weight");
    auto hRm  = dR.Histo2D({"h2_R_minv", ";N_{trk}^{HI Tight};reco cell_minv", nx, x0, x1, ncm, 0., (double)ncm}, "nt", "r_cm", "weight");
    auto hTd  = dTd.Histo2D({"h2_T_dr", ";N_{trk}^{HI Tight};truth cell_dr", nx, x0, x1, ncd, 0., (double)ncd}, "nt", "t_cd", "weight");
    auto hTRd = dTRd.Histo2D({"h2_TR_dr", ";N_{trk}^{HI Tight};truth cell_dr", nx, x0, x1, ncd, 0., (double)ncd}, "nt", "t_cd", "weight");
    auto hN   = dR.Histo1D({"h_ntrk_R", ";N_{trk}^{HI Tight};", 4000, 0., 4000.}, "nt", "weight");
    auto hNu  = dR.Histo1D({"h_ntrk_R_unw", ";N_{trk}^{HI Tight};", 4000, 0., 4000.}, "nt");
    auto nOut = dR.Filter("nt >= 4000 || nt < 0").Count();
    const int nvz = (int)OverlayPbPb24VtxZmm().size();
    std::vector<ROOT::RDF::RResultPtr<TH2D>> hz;
    ROOT::RDF::RResultPtr<TH3D> hComp;
    ROOT::RDF::RResultPtr<ULong64_t> nBadZ;
    if (split_vtxz) {
        for (int i = 0; i < nvz; ++i) {
            const std::string f = "vz == " + std::to_string(i), sfx = "_vz" + std::to_string(i);
            hz.push_back(dT.Filter(f).Histo2D({("h2_T_minv" + sfx).c_str(), ";N_{trk}^{HI Tight};truth cell_minv", nx, x0, x1, ncm, 0., (double)ncm}, "nt", "t_cm", "weight"));
            hz.push_back(dR.Filter(f).Histo2D({("h2_R_minv" + sfx).c_str(), ";N_{trk}^{HI Tight};reco cell_minv", nx, x0, x1, ncm, 0., (double)ncm}, "nt", "r_cm", "weight"));
            hz.push_back(dTd.Filter(f).Histo2D({("h2_T_dr" + sfx).c_str(), ";N_{trk}^{HI Tight};truth cell_dr", nx, x0, x1, ncd, 0., (double)ncd}, "nt", "t_cd", "weight"));
            hz.push_back(dTRd.Filter(f).Histo2D({("h2_TR_dr" + sfx).c_str(), ";N_{trk}^{HI Tight};truth cell_dr", nx, x0, x1, ncd, 0., (double)ncd}, "nt", "t_cd", "weight"));
        }
        hComp = dT.Histo3D({"h3_T_comp_vz", ";vtx z index;pT-hat slice index;beam*4+b index", nvz, 0., (double)nvz, 8, 0., 8., 16, 0., 16.}, "vz", "kin", "bb");
        nBadZ = df.Filter(Form("vz < 0 || vz >= %d", nvz)).Count();
    }

    gSystem->mkdir(gSystem->DirName(out_file.c_str()), true);
    TFile fo(out_file.c_str(), "RECREATE");
    hTm->Write(); hRm->Write(); hTd->Write(); hTRd->Write(); hN->Write(); hNu->Write();
    if (split_vtxz) {
        if (*nBadZ) throw std::runtime_error(Form("%llu pairs with ev_cfg_vtxz outside [0, %d)", *nBadZ, nvz));
        for (auto& h : hz) h->Write();
        hComp->Write();
        TVectorD vz(nvz, OverlayPbPb24VtxZmm().data()); vz.Write("vtxz_mm");
    }
    TVectorD vptf(ptf.size(), ptf.data()), vptc(ptc.size(), ptc.data()), veta(eta.size(), eta.data()), vm(mv.size(), mv.data()), vdr(drv.size(), drv.data());
    vptf.Write("pt_fine_edges"); vptc.Write("pt_coarse_edges"); veta.Write("eta_edges"); vm.Write("minv_edges"); vdr.Write("dr_edges");
    TVectorD vocc(OverlayEvGeo::Get().occN.size(), OverlayEvGeo::Get().occN.data()); vocc.Write("occ_ntrk_edges");
    TNamed(OverlayEvGeo::kStampKey, tag.c_str()).Write();
    TNamed("input", S.ntup_path.c_str()).Write();
    TNamed("definition", "T/R/TR as FillPairBinMigration (Tight); cells (i_pt*neta+i_eta)*nz+i_z; no centrality cut; x = ntrk_HItight").Write();
    fo.Close();
    std::cout << "[info] R pairs with ntrk outside [0,4000): " << *nOut << "\n[done] " << out_file << "\n";
    if (*nOut) throw std::runtime_error("ntrk outside the study axis");
}
