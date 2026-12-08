// =================================================================================================
// build_overlay_fullsim_pair_reco_eff.C
//
// HIJING-overlay entry point of build_pp24_fullsim_pair_reco_eff.C: the SAME core
// (BuildPairRecoEffTruthBinned -- TRUTH-binned eps_reco(pair pT, eta^pair, dR) with the 2D / inclusive
// fallbacks, definition-marker guard, canonical-axis guard) on the per-centrality legs
// h_truth_dr_effcy_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse_op_ctr<lo>_<hi>_* of the overlay
// RDF hist file, for ONE FCal centrality bin (ctr_bin 0 = 0-5 %, 1 = 5-10 %). See pair_reco_eff_sample_cfg.h.
//
//   output  <overlay sample>/reco_eff/pair_reco_eff_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root
//
// Usage (from Analysis/plotting_codes/reco_effcy/):
//   root -l -b -q 'build_overlay_fullsim_pair_reco_eff.C+(24, 0)'    // pbpb24, 0-5 %
//   root -l -b -q 'build_overlay_fullsim_pair_reco_eff.C+(24, 1)'    // pbpb24, 5-10 %
//   test: (23, 0, "<scratch out_dir>", "<scratch RDF hist file>", true)   (legacy pbpb23 TEST sample)
// =================================================================================================
#include "build_pp24_fullsim_pair_reco_eff.C"

int build_overlay_fullsim_pair_reco_eff(int overlay_year = 24, int ctr_bin = 0,
                                        std::string out_dir = "", std::string hist_file = "",
                                        bool overlay_test_sample = false,   // true = legacy TEST sample (key overlay_test; binning must be "ctr")
    std::string binning = "")   // "" (default) = "ntrk" FULL (ctr_bin = N_trk^{HI Tight} class, PbPbRecoEffNtrkBins.h) / "ctr" TEST; "ctr" on FULL = frozen centrality classes
{
    return BuildPairRecoEffTruthBinned(GetPairRecoEffSample(OverlayRecoEffKey(overlay_test_sample, binning),
                                                            overlay_year, ctr_bin, out_dir, hist_file));
}
