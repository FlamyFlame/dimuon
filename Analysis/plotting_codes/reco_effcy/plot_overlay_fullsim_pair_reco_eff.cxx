// =================================================================================================
// plot_overlay_fullsim_pair_reco_eff.cxx
//
// HIJING-overlay entry point of plot_pp24_fullsim_pair_reco_eff.cxx: the SAME figures of the
// TRUTH-binned pair reco efficiency (vs pair pT / pair eta, dR-integrated map; NO DeltaR figures) from
// pair_reco_eff_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root (build_overlay_fullsim_pair_reco_eff.C), for
// ONE FCal centrality bin (ctr_bin 0 = 0-5 %, 1 = 5-10 %). See pair_reco_eff_sample_cfg.h.
//
//   figures <overlay sample>/plots/reco_eff_pair/<wp>/ctr<lo>_<hi>/truth_binned/
//
// Usage (from Analysis/plotting_codes/reco_effcy/):
//   root -l -b -q 'plot_overlay_fullsim_pair_reco_eff.cxx+(24, 0)'          // pbpb24, 0-5 %, Tight
//   root -l -b -q 'plot_overlay_fullsim_pair_reco_eff.cxx+(24, 0, false)'   // pbpb24, 0-5 %, Medium
//   test: (23, 0, true, "<scratch out_dir>", true)   (legacy pbpb23 TEST sample)
// =================================================================================================
#include "plot_pp24_fullsim_pair_reco_eff.cxx"

void plot_overlay_fullsim_pair_reco_eff(int overlay_year = 24, int ctr_bin = 0, bool tight_WP = true,
                                        std::string out_dir = "",
                                        bool overlay_test_sample = false,   // true = legacy TEST sample (key overlay_test; binning must be "ctr")
    std::string binning = "")   // "" (default) = "ntrk" FULL (ctr_bin = N_trk^{HI Tight} class, PbPbRecoEffNtrkBins.h) / "ctr" TEST; "ctr" on FULL = frozen centrality classes
{
    PlotPairRecoEffTruthBinned(GetPairRecoEffSample(OverlayRecoEffKey(overlay_test_sample, binning), overlay_year, ctr_bin, out_dir), tight_WP,
                        /*draw_dR=*/false);   // no DeltaR binning for the overlay (user 2026-10-16)
}
