// =================================================================================================
// plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx
//
// HIJING-overlay entry point of plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx: the SAME views of the
// RECO-binned pair reco efficiency (with the truth-binned series on the same (pair pT, eta^pair, m) cells
// overlaid), from pair_bin_migration_/pair_reco_eff_reco_binned_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root,
// for ONE FCal centrality bin (ctr_bin 0 = 0-5 %, 1 = 5-10 %). See ../pair_reco_eff_sample_cfg.h.
//
//   figures <overlay sample>/plots/reco_eff_pair/<wp>/ctr<lo>_<hi>/reco_binned/
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx+(24, 0)'          // pbpb24, 0-5 %, Tight
//   root -l -b -q 'plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx+(24, 0, false)'   // pbpb24, 0-5 %, Medium
//   test: (23, 0, true, "<scratch out_dir>", true)   (legacy pbpb23 TEST sample)
// =================================================================================================
#include "plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx"

void plot_overlay_fullsim_pair_reco_eff_reco_binned(int overlay_year = 24, int ctr_bin = 0, bool tight_WP = true,
                                                    std::string out_dir = "",
                                                    bool overlay_test_sample = false,   // true = legacy TEST sample (key overlay_test; binning must be "ctr")
    std::string binning = "")   // "" (default) = "ntrk" FULL (ctr_bin = N_trk^{HI Tight} class, PbPbRecoEffNtrkBins.h) / "ctr" TEST; "ctr" on FULL = frozen centrality classes
{
    PlotPairRecoEffRecoBinned(GetPairRecoEffSample(OverlayRecoEffKey(overlay_test_sample, binning), overlay_year, ctr_bin, out_dir), tight_WP);
}
