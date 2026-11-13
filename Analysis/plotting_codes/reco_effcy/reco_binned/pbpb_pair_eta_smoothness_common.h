#ifndef PBPB_PAIR_ETA_SMOOTHNESS_COMMON_H
#define PBPB_PAIR_ETA_SMOOTHNESS_COMMON_H
// =================================================================================================
// pbpb_pair_eta_smoothness_common.h -- the ONE place that names the Pb+Pb DATA fine-eta^pair target D_k of the
// HIJING-overlay reco-eff split closure's "rw" prior (user decision D6, 2026-11-12). Shared by the producer
// fill_pbpb_data_pair_eta_smoothness.C and the consumer fill_overlay_fullsim_reco_eff_split_closure.C.
//
// Layout (data area; shape-only intermediate inputs, never crossx products):
//   /usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_combined_reco_eff_rw/
//      pair_eta_smoothness_pbpb<yy>_single_mu4<wp>.root                       one data year
//      pair_eta_smoothness_pbpb_combined_<y1>_<y2>..._single_mu4<wp>.root      the summed target (years = PbPbRwYears())
//   <wp> = "" (Tight) | "_medium_wp" (crossx convention, WpSuffix of pair_eta_smoothness_common.h).
// Histograms (both files): h_pair_eta_fine_<w>_ctr<lo>_<hi>[_pt<k>], w in {counts, raw, trig}, k = coarse pair-pT bin of
// PairRecoEffRecoBinnedEvaluator::PtEdges(), eta^pair on PairEtaFineSmoothnessBins().
// out_dir (test override, default "") replaces the directory; it must not point into usatlasdata.
// =================================================================================================
#include <stdexcept>
#include <string>
#include <vector>

#include "pair_eta_smoothness_common.h"

inline std::vector<int> PbPbRwYears() { return {23, 24, 25, 26}; }   // D6: all Run 3 Pb+Pb years, summed

inline std::string PbPbRwDataDir(const std::string& out_dir = "")
{
    if (out_dir.empty()) return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_combined_reco_eff_rw/";
    if (out_dir.find("/usatlasdata/") != std::string::npos)
        throw std::runtime_error("PbPbRwDataDir: out_dir is a TEST override and must not point into usatlasdata");
    return out_dir.back() == '/' ? out_dir : out_dir + "/";
}
inline std::string PbPbRwYearFile(int year, bool tight, const std::string& out_dir = "")
{
    return PbPbRwDataDir(out_dir) + "pair_eta_smoothness_pbpb" + std::to_string(year) + "_single_mu4" + WpSuffix(tight) + ".root";
}
inline std::string PbPbRwCombinedFile(bool tight, const std::string& out_dir = "")
{
    std::string y;
    for (int yr : PbPbRwYears()) y += "_" + std::to_string(yr);
    return PbPbRwDataDir(out_dir) + "pair_eta_smoothness_pbpb_combined" + y + "_single_mu4" + WpSuffix(tight) + ".root";
}

#endif
