#ifndef MC_TRIG_EFF_PAIR_PT_BINNING_H
#define MC_TRIG_EFF_PAIR_PT_BINNING_H

#include <stdexcept>
#include <string>
#include "TString.h"   // Form(), for the composed range string
#include <vector>

#include <TSystem.h>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"

// =================================================================================================
// COARSE pair-pT binning FOR THE MC TRIGGER-EFFICIENCY Steps 2/3/4 -- selection + suffix in ONE
// place, so the FILL stage and the PLOT stage can never disagree about which binning is in use.
//
// WHY THIS HEADER EXISTS AT ALL. Two coexisting coarse pair-pT binnings once ran side by side for
// two weeks (R17): the plateau tables and the panel beside them described DIFFERENT cells, every
// plot rendered, every number came out. The only robust defence is that the binning AND the
// output name are derived from a single switch that both stages read. Never re-derive either.
//
// NOMINAL (default, no environment variable): `ParamsSet::pair_pt_coarse_bins`
//   = 8 logarithmic bins, 9 -> 150 GeV. This is the advisor's requested default: pair pT is the
//   key observable and 4 bins smear its dependence out of the efficiency correction.
//
// COMPARISON VARIANT (`MCTRIGEFF_PAIRPT_4BIN=1`): `ParamsSet::pair_pt_coarse_bins_4bin`
//   = 4 logarithmic bins over the SAME 9 -> 150 GeV range. Its purpose is a like-for-like
//   comparison against the 8-bin default with EVERYTHING else held fixed (same samples, same gap
//   cut, same q*eta binning, same plateau window, same fit methods), so the only difference is the
//   number of pair-pT cells. It answers whether the finer binning buys resolution or just noise:
//   on 8 bins the top cells run past where pp Pythia has yield (12 of 72 pp Step-3 cells fail the
//   plateau guard), and the 4-bin run is the control that shows what those cells look like when
//   merged.
//
//   It is OPT-IN and SUFFIXED, never a silent second default (.claude/CLAUDE.md §Binnings item 4):
//   histograms go to `..._pt4bin.root` and plots to a `pt4bin/` subdirectory, so a 4-bin run can
//   neither overwrite nor be mistaken for the nominal.
//
// FINE LOW-pT VARIANT (`MCTRIGEFF_PAIRPT_FINE=1`, 2026-10-31,
//   docs/tracking/mu4_low_pt_interp_dr_fine_pt.md): `ParamsSet::pair_pt_reco_effcy_bins`
//   = the reco-efficiency axis (15 bins: coarse bins 1, 2 split x4, bin 3 x2, the rest unchanged;
//   every coarse edge is an edge). Purpose: the Step-3 dR correction on the same finer low-pT
//   cells as the reco efficiency, compared against the coarse nominal before the user decides
//   which one the cross-section uses. Opt-in and suffixed like the 4-bin variant: `_ptfine` files,
//   `ptfine/` plots. The two variants are mutually exclusive (both set -> throw).
//
// SCOPE: Steps 2, 3 and 4 only -- the pair-pT-binned views. Step 1 (the eps_MC(pT,q*eta) map) and
// the sanity check carry no pair-pT binning and are unaffected.
// =================================================================================================
namespace MCTrigEffPairPt {

// The switch. Presence of the variable is what counts, matching MCTRIGEFF_NO_GAPCUT.
inline bool UseFineLowPt() {
    return gSystem->Getenv("MCTRIGEFF_PAIRPT_FINE") != nullptr;
}
inline bool UseFourBin() {
    const bool four = gSystem->Getenv("MCTRIGEFF_PAIRPT_4BIN") != nullptr;
    if (four && UseFineLowPt())
        throw std::runtime_error("MCTrigEffPairPt: MCTRIGEFF_PAIRPT_4BIN and MCTRIGEFF_PAIRPT_FINE "
                                 "are both set -- pick one pair-pT variant");
    return four;
}

// The edges actually used by the Step-3/Step-4 TH3D pair-pT axis.
inline std::vector<double> Edges(const ParamsSet& pms) {
    if (UseFourBin())   return pms.pair_pt_coarse_bins_4bin;
    if (UseFineLowPt()) return pms.pair_pt_reco_effcy_bins;
    return pms.pair_pt_coarse_bins;
}

inline int NBins() {
    if (UseFourBin())   return ParamsSet::N_COARSE_PAIR_PT_BINS_4BIN;
    if (UseFineLowPt()) return (int)ParamsSet{}.pair_pt_reco_effcy_bins.size() - 1;
    return ParamsSet::N_COARSE_PAIR_PT_BINS;
}

// Output-file token. Empty for the nominal so existing nominal filenames are untouched.
inline std::string PtFileSuffix() {
    if (UseFourBin())   return "_pt4bin";
    if (UseFineLowPt()) return "_ptfine";
    return "";
}
// The fit-only mu4 chain (MCTRIGEFF_MU4_FIT_ONLY, Mu4EffLowPtStitch.h) is a variant of the same
// Step-3 products, so it rides on this token. The truth-binned chain is always fit-only and has no
// such variant: its products carry `_truthbin` instead.
inline std::string Mu4FormSuffix() {
    const char* space = gSystem->Getenv("MCTRIGEFF_BINNING");
    const bool truth = space && std::string(space) == "truth";
    return (gSystem->Getenv("MCTRIGEFF_MU4_FIT_ONLY") && !truth) ? "_mu4fitonly" : "";
}
inline std::string FileSuffix() { return PtFileSuffix() + Mu4FormSuffix(); }

// Plot subdirectory, appended AFTER the step directory and BEFORE the working-point directory,
// so the 4-bin set mirrors the nominal tree instead of interleaving with it.
inline std::string PlotSubdir() {
    if (UseFourBin())   return "pt4bin/";
    if (UseFineLowPt()) return "ptfine/";
    return "";
}

// One line for the log, so a run always states which binning it used.
inline std::string Describe() {
    // Range COMPOSED from ParamsSet, never retyped: this string is written into job logs and
    // into the _pt4bin provenance, so a retyped range would emit a wrong claim with no error.
    // (It said "8-150 GeV" until 2026-09-08, when the axis moved to 9-150.)
    ParamsSet pms;
    const auto e = Edges(pms);
    const bool variant = UseFourBin() || UseFineLowPt();
    return std::string(variant ? "COMPARISON: " : "NOMINAL: ")
         + std::to_string(e.size() - 1)
         + (UseFineLowPt() ? " pair-pT bins (reco-eff fine low-pT axis, " : " log pair-pT bins (")
         + Form("%g-%g", e.front(), e.back()) + " GeV)"
         + (variant ? ", output tagged " + FileSuffix() : std::string());
}

}  // namespace MCTrigEffPairPt

#endif  // MC_TRIG_EFF_PAIR_PT_BINNING_H
