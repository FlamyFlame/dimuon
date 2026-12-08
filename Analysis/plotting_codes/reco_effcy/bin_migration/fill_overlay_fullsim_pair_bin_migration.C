// =================================================================================================
// fill_overlay_fullsim_pair_bin_migration.C
//
// HIJING-overlay entry point of fill_pp24_fullsim_pair_bin_migration.C: the SAME core
// (FillPairBinMigration -- same cut-expression builders, canonical axes, closure) on the Pythia8 +
// HIJING overlay FULL production (Pb+Pb 2024; overlay_test_sample=true: the legacy TEST sample of <overlay_year>), for ONE FCal centrality bin of
// PbPbBaseClass's default binning (ctr_bin 0 = 0-5 %, 1 = 5-10 %). See ../pair_reco_eff_sample_cfg.h.
//
//   input   <overlay sample>/muon_pairs_pythia_fullsim_hijing_overlay_pbpb<yy>_no_data_resonance_cuts.root
//   closure <overlay sample>/histograms_pythia_fullsim_hijing_overlay_pbpb<yy>_no_data_resonance_cuts.root,
//           3D legs h_truth_{dr,minv}_effcy_..._op_ctr<lo>_<hi>_{pass_signal_truth,pass_<wp>_and_signal_truth_and_reco}
//   output  <overlay sample>/reco_eff/pair_bin_migration_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root
//
// Usage (from Analysis/plotting_codes/reco_effcy/bin_migration/):
//   root -l -b -q 'fill_overlay_fullsim_pair_bin_migration.C+(24, 0)'     // pbpb24, 0-5 %
//   root -l -b -q 'fill_overlay_fullsim_pair_bin_migration.C+(24, 1)'     // pbpb24, 5-10 %
//   test: (23, 0, "<scratch out_dir>", "<scratch RDF hist file>", true)   (legacy pbpb23 TEST sample)  -- out_dir must not be in usatlasdata
// =================================================================================================
#include "fill_pp24_fullsim_pair_bin_migration.C"

void fill_overlay_fullsim_pair_bin_migration(int overlay_year = 24, int ctr_bin = 0,
                                             std::string out_dir = "", std::string hist_file = "",
                                             bool overlay_test_sample = false,   // true = legacy TEST sample (key overlay_test; binning must be "ctr")
    std::string binning = "")   // "" (default) = "ntrk" FULL (ctr_bin = N_trk^{HI Tight} class, PbPbRecoEffNtrkBins.h) / "ctr" TEST; "ctr" on FULL = frozen centrality classes
{
    FillPairBinMigration(GetPairRecoEffSample(OverlayRecoEffKey(overlay_test_sample, binning), overlay_year, ctr_bin, out_dir, hist_file));
}
