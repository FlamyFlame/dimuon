// =================================================================================================
// build_overlay_fullsim_pair_reco_eff_reco_binned.C
//
// HIJING-overlay entry point of build_pp24_fullsim_pair_reco_eff_reco_binned.C: the SAME core
// (BuildPairRecoEffRecoBinned; eps^reco_j = R^all_j / T_j, out-of-T migration-in INCLUDED, D11 2026-11-23 -- reverts D7) for ONE
// FCal centrality bin (ctr_bin 0 = 0-5 %, 1 = 5-10 %) of the Pb+Pb-2024 overlay FULL production (overlay_test_sample=true: legacy TEST sample of <overlay_year>).
// with_sf = false (default): MC only. with_sf = true (FULL sample only): the SF_2024-corrected product
// pair_reco_eff_reco_binned_sf_hijing_overlay_pbpb24_full_ctr<lo>_<hi>.root from reco_eff/pair_reco_sf_cells_<label>.root
// (fill_overlay_fullsim_pair_reco_sf_cells.C); TEST samples refuse. See ../pair_reco_eff_sample_cfg.h.
//
//   input   <overlay sample>/reco_eff/pair_bin_migration_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root
//           (fill_overlay_fullsim_pair_bin_migration.C), re-closed against the RDF `_ctr<lo>_<hi>` minv legs
//   output  <overlay sample>/reco_eff/pair_reco_eff_reco_binned_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'build_overlay_fullsim_pair_reco_eff_reco_binned.C+(24, 0)'   // pbpb24, 0-5 %
//   root -l -b -q 'build_overlay_fullsim_pair_reco_eff_reco_binned.C+(24, 1)'   // pbpb24, 5-10 %
//   root -l -b -q 'build_overlay_fullsim_pair_reco_eff_reco_binned.C+(24, 0, "", "", false, true)'   // SF-corrected, 0-5 %
//   test: (23, 0, "<scratch out_dir>", "<scratch RDF hist file>", true)   (legacy pbpb23 TEST sample)
// =================================================================================================
#include "build_pp24_fullsim_pair_reco_eff_reco_binned.C"

void build_overlay_fullsim_pair_reco_eff_reco_binned(int overlay_year = 24, int ctr_bin = 0,
                                                     std::string out_dir = "", std::string hist_file = "",
                                                     bool overlay_test_sample = false,   // true = legacy TEST sample (key overlay_test)
                                                     bool with_sf = false,               // true = SF_2024-corrected (FULL only)
                                                     std::string binning = "")       // "" = "ntrk" (N_trk^{HI Tight} class) for FULL; "ctr": frozen centrality
{
    BuildPairRecoEffRecoBinned(GetPairRecoEffSample(OverlayRecoEffKey(overlay_test_sample, binning), overlay_year, ctr_bin, out_dir, hist_file), with_sf);
}
