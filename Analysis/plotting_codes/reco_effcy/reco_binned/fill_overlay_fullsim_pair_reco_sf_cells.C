// =================================================================================================
// fill_overlay_fullsim_pair_reco_sf_cells.C
//
// HIJING-overlay FULL entry point of fill_pp24_fullsim_pair_reco_sf_cells.C: the SAME core (FillPairRecoSFCells) for ONE
// centrality class of the Pb+Pb-2024 overlay FULL production (ctr_bin 0..5 = 0-5, 5-10, 10-20, 20-30, 30-50, 50-80 %;
// occupancy-matched centrality, D26 of docs/tracking/pbpb_overlay_full_efficiencies.md). See ../pair_reco_eff_sample_cfg.h.
//
//   eps^{reco,SF}_j = sum_{R_j} w * SF_1 * SF_2 / sum_{T_j} w,   w = overlay event weight x D26 event-geometry weight
//   (OverlayEvGeo::ApplyPair, nominal), SF_i = SF_2024 of Utilities/MuonRecoSFMap.h at the muon's RECO (pT, eta, phi),
//   no eta^pair reweighting; population = the overlay migration filler's, verified cell by cell (T, R, TR, M; both WPs).
//
//   input   <overlay sample>/muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12p.root
//           + <overlay sample>/reco_eff/pair_bin_migration_hijing_overlay_pbpb24_full_ctr<lo>_<hi>.root (identity check)
//   output  <overlay sample>/reco_eff/pair_reco_sf_cells_hijing_overlay_pbpb24_full_ctr<lo>_<hi>.root
//   next    build_overlay_fullsim_pair_reco_eff_reco_binned.C+(24, <ctr_bin>, "", "", false, true)
//           -> pair_reco_eff_reco_binned_sf_hijing_overlay_pbpb24_full_ctr<lo>_<hi>.root
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'fill_overlay_fullsim_pair_reco_sf_cells.C+(24, 0)'     // 0-5 %
// =================================================================================================
#include "fill_pp24_fullsim_pair_reco_sf_cells.C"

void fill_overlay_fullsim_pair_reco_sf_cells(int overlay_year = 24, int ctr_bin = 0,
                                             std::string binning = "")   // "" = "ntrk" (N_trk^{HI Tight} class) for FULL; "ctr": frozen centrality
{
    FillPairRecoSFCells(GetPairRecoEffSample(OverlayRecoEffKey(false, binning), overlay_year, ctr_bin));
}
