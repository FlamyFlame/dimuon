#ifndef PBPB_RECO_EFF_NTRK_BINS_H
#define PBPB_RECO_EFF_NTRK_BINS_H
// =================================================================================================
// PbPbRecoEffNtrkBins.h -- the ONE source of the N_trk^{HI Tight} event-class binning of the Pb+Pb pair RECONSTRUCTION efficiency
// (docs/tracking/pbpb_reco_eff_ntrk_binning.md, Physics Procedure §4; USER 2026-12-07, proposal A).
// The reco efficiency is driven by the inner-detector occupancy, so it is binned in N_trk^{HI Tight} VALUES (pair-level
// `ntrk_HItight` = trk_numqual[3], data AND overlay MC), not in FCal/occupancy-centrality percentiles. Trigger efficiencies keep
// the centrality classes. Bins are [lo, hi); the last bin is open (hi = kOpen, printed "inf").
// Never retype these edges anywhere (plots, slice lists, comments): read them from here.
// =================================================================================================
#include <climits>
#include <stdexcept>
#include <string>
#include <vector>

#include <TString.h>

namespace PbPbRecoEffNtrk {

inline constexpr int kOpen = INT_MAX;   // upper edge of the last (open) bin
// Event-geometry weights tag of the N_trk-binned reco chain (DD5; ntp_qa doc D18 full-range N_trk weight). Every overlay_ntrk
// product must be built with OverlayEvGeo::Get().tag == kWeightsTag (env OVERLAY_EVGEO_WEIGHT) -- GetPairRecoEffSample throws otherwise.
inline const char* kWeightsTag = "frozen20261215_sumkde_full";   // 2026-12-16: record 20261215, b0to12p (was frozen20261125_sumkde_full)

inline const std::vector<int>& Edges()
{
    static const std::vector<int> e = {0, 450, 900, 1100, 1300, 1550, 1800, 2000, 2250, 2550, kOpen};
    return e;
}
inline int NBins() { return (int)Edges().size() - 1; }
inline int Lo(int k) { if (k < 0 || k >= NBins()) throw std::runtime_error(Form("PbPbRecoEffNtrk: bin %d outside [0, %d)", k, NBins())); return Edges()[k]; }
inline int Hi(int k) { Lo(k); return Edges()[k + 1]; }
inline std::string HiStr(int k) { return Hi(k) == kOpen ? std::string("inf") : std::to_string(Hi(k)); }
// product / plot-directory tag: "_ntrk450_900", last "_ntrk2550_inf"
inline std::string Tag(int k) { return "_ntrk" + std::to_string(Lo(k)) + "_" + HiStr(k); }
// canvas text
inline std::string Text(int k)
{
    // integer N, inclusive range lo..hi-1; plain text: TLatex clips a superscript, detaches the subscript and pads #in/#geq/#leq in the shared headers in the shared plotters' top-line headers (plot review 2026-12-07)
    return Hi(k) == kOpen ? Form("> %d HI-Tight tracks", Lo(k) - 1) : Form("%d-%d HI-Tight tracks", Lo(k), Hi(k) - 1);
}
// provenance text (plain ASCII), also the prefix the consumers check
inline std::string Provenance(int k) { return "N_trk^HI-Tight [" + std::to_string(Lo(k)) + ", " + HiStr(k) + ")"; }
// bin index of an N_trk value, -1 below 0
inline int Find(int ntrk)
{
    if (ntrk < 0) return -1;
    for (int k = 0; k < NBins(); ++k) if (ntrk < Edges()[k + 1]) return k;
    return NBins() - 1;
}

}  // namespace PbPbRecoEffNtrk

#endif
