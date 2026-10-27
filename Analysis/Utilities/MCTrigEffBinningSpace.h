#ifndef MC_TRIG_EFF_BINNING_SPACE_H
#define MC_TRIG_EFF_BINNING_SPACE_H

#include <stdexcept>
#include <string>

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TSystem.h>
#include <ROOT/RDataFrame.hxx>

// =================================================================================================
// BINNING SPACE of the pp MC trigger-efficiency chain -- RECO (nominal) or TRUTH -- resolved in ONE
// place (docs/tracking/mc_trigeff_truth_binned.md).
//
// The switch decides which kinematic quantities every efficiency is BINNED in and EVALUATED at:
//   reco  (default, MCTRIGEFF_BINNING unset or "reco"): reco pT, q*eta, dR, pair pT, eta^pair, m
//   truth (MCTRIGEFF_BINNING=truth): the truth-matched partners' truth_pt, truth_charge*truth_eta,
//         truth_dr, truth_pair_pt, truth_pair_eta, truth_minv
// for the numerator AND the denominator alike. It does NOT change any SELECTION: the WP, the reco
// pT/eta cuts, the reco q*eta gap cut, the reco |eta^pair| window and the reco mass window stay
// reco in both spaces. The forward low-pT veto is defined on the BINNING variables (user,
// 2026-10-27), so it is reco in reco space and truth in truth space.
//
// How mixing is prevented:
//   1. every fill macro reads the binning variables ONLY through the neutral columns defined here
//      (bin_* on the single-muon tree; b1_*, b2_*, b_pair_* on the pair trees);
//   2. every product name carries FileSuffix() (via dr_correction_sample_cfg.h / PairTrigEff), and
//      the plot tree carries PlotTreeSuffix(), so the two spaces never share a file or a directory;
//   3. every product is stamped (WriteStamp) and every loader checks the stamp (CheckStamp) -- a
//      file without a stamp predates the switch and is reco;
//   4. consumers that apply the efficiency to DATA (the crossx) call RequireReco(): a truth-binned
//      efficiency has no data analogue (data has no truth) and must never reach it.
// =================================================================================================
namespace MCTrigEffBinning {

inline bool IsTruth()
{
    const char* v = gSystem->Getenv("MCTRIGEFF_BINNING");
    if (!v || std::string(v).empty() || std::string(v) == "reco") return false;
    if (std::string(v) == "truth") return true;
    throw std::runtime_error("MCTrigEffBinning: MCTRIGEFF_BINNING must be 'reco' or 'truth', got '"
                             + std::string(v) + "'");
}

inline std::string Name()           { return IsTruth() ? "truth" : "reco"; }
// Product-file token: empty for reco so every existing nominal file name is untouched.
inline std::string FileSuffix()     { return IsTruth() ? "_truthbin" : ""; }
// Plot-tree token appended to "mc_based": truth-binned single-space plots go to their own tree.
inline std::string PlotTreeSuffix() { return IsTruth() ? "_truth_binned/truth_binned_only" : ""; }
inline std::string Describe()
{
    return IsTruth() ? "TRUTH-binned (truth pT, q*eta, dR, pair pT, eta^pair, m; selections reco)"
                     : "RECO-binned (nominal)";
}

// For the truth-vs-reco COMPARISON plots only, which read both spaces' products in one process:
// sets the space for the lifetime of the object (product names are resolved inside that scope),
// and restores the caller's setting afterwards.
class ScopedSpace {
public:
    explicit ScopedSpace(bool truth)
    {
        const char* v = gSystem->Getenv("MCTRIGEFF_BINNING");
        had_ = (v != nullptr);
        if (had_) prev_ = v;
        gSystem->Setenv("MCTRIGEFF_BINNING", truth ? "truth" : "reco");
    }
    ~ScopedSpace()
    {
        if (had_) gSystem->Setenv("MCTRIGEFF_BINNING", prev_.c_str());
        else      gSystem->Unsetenv("MCTRIGEFF_BINNING");
    }
    ScopedSpace(const ScopedSpace&) = delete;
    ScopedSpace& operator=(const ScopedSpace&) = delete;
private:
    bool had_ = false;
    std::string prev_;
};

// ---------------------------------------------------------------- binning columns
// Single-muon tree (muon_tree): bin_pt, bin_eta, bin_charge, bin_phi, bin_q_eta.
inline ROOT::RDF::RNode DefineSingleColumns(ROOT::RDF::RNode n)
{
    const bool t = IsTruth();
    return n.Alias("bin_pt",     t ? "truth_pt"     : "pt")
            .Alias("bin_eta",    t ? "truth_eta"    : "eta")
            .Alias("bin_charge", t ? "truth_charge" : "charge")
            .Alias("bin_phi",    t ? "truth_phi"    : "phi")
            .Define("bin_q_eta", "(float)(bin_charge * bin_eta)");
}

// Pair trees: per leg b1_/b2_{pt,eta,charge}, pair b_pair_pt, b_pair_eta, b_dr, b_minv.
inline ROOT::RDF::RNode DefinePairColumns(ROOT::RDF::RNode n)
{
    const bool t = IsTruth();
    const std::string p = t ? "truth_" : "";
    return n.Alias("b1_pt",      "m1." + p + "pt")
            .Alias("b1_eta",     "m1." + p + "eta")
            .Alias("b1_charge",  "m1." + p + "charge")
            .Alias("b2_pt",      "m2." + p + "pt")
            .Alias("b2_eta",     "m2." + p + "eta")
            .Alias("b2_charge",  "m2." + p + "charge")
            .Alias("b_pair_pt",  p + "pair_pt")
            .Alias("b_pair_eta", p + "pair_eta")
            .Alias("b_dr",       p + "dr")
            .Alias("b_minv",     p + "minv");
}

// Forward low-pT veto (mc_trigger_efficiency.md §3.5): a leg is rejected iff pT < 7 AND q*eta < -2,
// in the BINNING variables (user, 2026-10-27).
inline std::string ForwardLowPtVetoPair()
{
    return "(b1_pt > 7 || b1_charge * b1_eta > -2) && "
           "(b2_pt > 7 || b2_charge * b2_eta > -2)";
}

// Both legs inside the q*eta range the single-muon turn-ons are fitted on ([lo, hi) of the coarse
// binning). In reco space the reco gap cut already guarantees it (no-op); in truth space a leg
// whose RECO q*eta passed the gap cut can have its TRUTH q*eta just outside (e.g. >= 2.2), where no
// efficiency exists -- such a pair is outside the binning domain, exactly like a pair whose truth
// pair pT falls outside the cell grid, and is not counted.
inline std::string EvalDomainPair(double qeta_lo, double qeta_hi)
{
    const std::string a = Form("%.10g", qeta_lo), b = Form("%.10g", qeta_hi);
    return "b1_charge * b1_eta >= " + a + " && b1_charge * b1_eta < " + b + " && "
           "b2_charge * b2_eta >= " + a + " && b2_charge * b2_eta < " + b;
}

// ---------------------------------------------------------------- provenance stamp
inline const char* StampKey() { return "mctrigeff_binning_space"; }

inline void WriteStamp(TDirectory* d)
{
    TDirectory* prev = gDirectory;
    d->cd();
    TNamed(StampKey(), Name().c_str()).Write(StampKey(), TObject::kOverwrite);
    if (prev) prev->cd();
}

// Throws if the file was written in the other binning space. No stamp = reco (pre-switch file).
inline void CheckStamp(TFile* f, const std::string& context)
{
    std::string got = "reco";
    if (auto* s = dynamic_cast<TNamed*>(f->Get(StampKey()))) got = s->GetTitle();
    if (got != Name())
        throw std::runtime_error("MCTrigEffBinning: " + context + " (" + f->GetName() + ") is "
                                 + got + "-binned but this job runs " + Name()
                                 + "-binned (MCTRIGEFF_BINNING) -- refusing to mix the two");
}

// For consumers that apply the MC trigger efficiency to DATA.
inline void RequireReco(const std::string& context)
{
    if (IsTruth())
        throw std::runtime_error("MCTrigEffBinning: " + context + " applies the MC trigger "
                                 "efficiency to data, which has no truth; it must run reco-binned "
                                 "(unset MCTRIGEFF_BINNING)");
}

}  // namespace MCTrigEffBinning

#endif  // MC_TRIG_EFF_BINNING_SPACE_H
