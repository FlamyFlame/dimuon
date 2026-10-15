#ifndef PAIR_RECO_EFF_SAMPLE_CFG_H
#define PAIR_RECO_EFF_SAMPLE_CFG_H
// =================================================================================================
// pair_reco_eff_sample_cfg.h -- WHICH fullsim sample (and, for the HIJING overlay, which centrality
// bin) the pair reco-efficiency / bin-migration chain runs on, and every input / product / plot path
// of that chain. Shared by
//   bin_migration/fill_pp24_fullsim_pair_bin_migration.C        (+ fill_overlay_fullsim_pair_bin_migration.C)
//   bin_migration/plot_pp24_fullsim_pair_bin_migration.cxx      (+ plot_overlay_fullsim_pair_bin_migration.cxx)
//   reco_binned/build_pp24_fullsim_pair_reco_eff_reco_binned.C  (+ build_overlay_fullsim_pair_reco_eff_reco_binned.C)
//   reco_binned/plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx (+ plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx)
//   build_pp24_fullsim_pair_reco_eff.C                          (+ build_overlay_fullsim_pair_reco_eff.C)
//   plot_pp24_fullsim_pair_reco_eff.cxx                         (+ plot_overlay_fullsim_pair_reco_eff.cxx)
// so a producer and its consumers cannot disagree about a file name.
//
// Samples:
//   "pp_full"  pp24 Pythia fullsim FULL sample -- the applied eps_reco. Every path, file name and
//              canvas text is EXACTLY what the pp24 macros used before this header existed.
//   "pp"       pp24 TEST sample (truth-binned product/plot only, as before).
//   "overlay"  Pythia8 + HIJING overlay TEST sample, Pb+Pb <overlay_year> conditions, ONE FCal
//              centrality bin `ctr_bin` of PbPbBaseClass's "default" binning (index 0 = 0-5 %,
//              1 = 5-10 %, ...). The centrality selection is the RDF overlay class's own
//              (RDFBasedHistFillingPythiaFullsimOverlay.cxx): avg_centrality in [lo, hi) on every
//              leg (T, R, M), so the closure against its `_ctr<lo>_<hi>` 3D legs is exact.
//              No muon SF exists for the overlay -> with_sf = false only.
//
// Test overrides (both default empty = the canonical sample layout):
//   out_dir    ROOT products go to <out_dir>/reco_eff/, plots to <out_dir>/plots/ (never into the
//              sample directory) -- for test runs.
//   hist_file  the RDF hist-filling file used for the closure / truth-binned legs, instead of the
//              sample's flat histograms_pythia_fullsim_* file -- for a test refill written elsewhere.
// =================================================================================================
#include <stdexcept>
#include <string>

#include <TString.h>

#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
// DrCorrPairRecoEffFile: the ONE truth-binned name; GetDrCorrCtrBin: the FCal centrality bins of
// PbPbBaseClass's "default" binning (the RDF overlay hist filling's), shared with the MC trig-eff chain.
#include "../trig_effcy/mc_based/dr_correction_sample_cfg.h"

struct PairRecoEffSample {
    std::string key;            // "pp" | "pp_full" | "overlay"
    bool is_overlay = false;
    int overlay_year = 24;
    int ctr_bin = -1;           // overlay only
    int ctr_lo = -1, ctr_hi = -1;
    std::string ctr_tag;        // "" (pp) | "_ctr0_5"
    std::string sample_dir;     // the sample directory (raw NTUP level)
    std::string ntup_path;      // ntuple-processing output (muon_pairs_*)
    std::string ntup_mc_trig_path;   // its _mc_trig twin (SF cells, pp_full only)
    std::string hist_path;      // RDF hist-filling output
    std::string reco_dir;       // ROOT products
    std::string plots_root;     // plot root (<sample>/plots/ or <out_dir>/plots/)
    std::string product_label;  // pp24_full | pp24 | hijing_overlay_pbpb24_ctr0_5
    // canvas / table texts (pp: exactly the pre-existing strings)
    std::string text_reco_binned;     // reco-binned plot header
    std::string text_bin_migration;   // bin-migration plot header
    std::string text_truth_binned;    // truth-binned plot header (", <category>" appended by the plotter)
    std::string text_table;           // value-table sample description

    std::string MigrationFile() const  { return reco_dir + "pair_bin_migration_" + product_label + ".root"; }
    std::string RecoBinnedFile() const { return reco_dir + "pair_reco_eff_reco_binned_" + product_label + ".root"; }
    std::string TruthBinnedFile() const { return reco_dir + "pair_reco_eff_" + product_label + ".root"; }
    // view: "truth_binned" | "reco_binned" | "bin_migration"
    std::string PlotDir(const std::string& wp, const std::string& view) const
    {
        if (view != "truth_binned" && view != "reco_binned" && view != "bin_migration")
            throw std::runtime_error("PairRecoEffSample::PlotDir: unknown view " + view);
        if (!is_overlay)   // the pp24 layout, unchanged
            return plots_root + "pp24_reco_effcy_plots/" + wp + "/"
                 + (view == "truth_binned" ? std::string("applied/") : "signal_region/all_os/" + view + "/");
        return plots_root + "reco_eff_pair/" + wp + "/" + ctr_tag.substr(1) + "/" + view + "/";
    }
};

inline PairRecoEffSample GetPairRecoEffSample(const std::string& key, int overlay_year = 24, int ctr_bin = -1,
                                              const std::string& out_dir = "", const std::string& hist_file = "")
{
    PairRecoEffSample s;
    s.key = key;
    const std::string cuts = "_no_data_resonance_cuts";
    if (key == "pp_full" || key == "pp") {
        if (ctr_bin != -1) throw std::runtime_error("GetPairRecoEffSample: pp has no centrality bin");
        const bool full = (key == "pp_full");
        const DrCorrSample id = GetDrCorrSample(key, true);
        s.sample_dir = id.sample_dir;
        const std::string sfx = full ? "_full" : "";
        s.ntup_path = s.sample_dir + "muon_pairs_pythia_fullsim_pp24" + cuts + sfx + ".root";
        s.ntup_mc_trig_path = s.sample_dir + "muon_pairs_pythia_fullsim_pp24" + cuts + "_mc_trig" + sfx + ".root";
        s.hist_path = s.sample_dir + "histograms_pythia_fullsim_pp24" + cuts + sfx + ".root";
        s.product_label = id.mc_label;   // pp24_full | pp24
        s.text_reco_binned = "Pythia8 full simulation, pp 2024 conditions";
        s.text_bin_migration = "Pythia 8 full simulation, #it{pp} 5.36 TeV, truth opposite-sign pairs";
        s.text_truth_binned = std::string("Pythia8 full simulation, ")
                            + (full ? "pp 2024 conditions" : "pp 2024 conditions (test sample)");
        s.text_table = full ? "pp24 fullsim FULL" : "pp24 fullsim TEST";
    } else if (key == "overlay") {
        FullSimCheckPbPbYear(overlay_year);
        const DrCorrCtrBin cb = GetDrCorrCtrBin(ctr_bin, overlay_year);   // throws outside the binning
        s.is_overlay = true;
        s.overlay_year = overlay_year;
        s.ctr_bin = ctr_bin;
        s.ctr_lo = cb.lo;
        s.ctr_hi = cb.hi;
        s.ctr_tag = cb.tag;   // "_ctr0_5": ALWAYS in the reco-eff product names (also for 0-5 %), unlike the
                              // trig-eff chain's ctr_file_suffix, which is empty for ctr_bin 0
        const DrCorrSample id = GetDrCorrSample("overlay", true, overlay_year);   // TEST sample (the only one)
        s.sample_dir = id.sample_dir;
        const std::string label = FullSimSampleLabel(FullSimSampleType::hijing, overlay_year);
        if (label != id.mc_label) throw std::runtime_error("GetPairRecoEffSample: overlay label mismatch");
        s.ntup_path = s.sample_dir + "muon_pairs_pythia_fullsim_" + label + cuts + ".root";
        s.hist_path = s.sample_dir + "histograms_pythia_fullsim_" + label + cuts + ".root";
        s.product_label = label + s.ctr_tag;
        // Kept as short as the pp headers (they share the canvas layout): "0-5%" is the FCal centrality.
        const std::string ctr_text = Form("%d-%d%%", s.ctr_lo, s.ctr_hi);
        const std::string cond = "Pb+Pb 20" + std::to_string(overlay_year) + " conditions";
        s.text_reco_binned = "Pythia8+HIJING full simulation, " + cond + ", " + ctr_text;
        s.text_bin_migration = "Pythia 8+HIJING Pb+Pb 20" + std::to_string(overlay_year) + ", " + ctr_text + ", opposite-sign pairs";   // 1D canvas is narrow
        s.text_truth_binned = "Pythia8+HIJING, " + cond + ", " + ctr_text;
        s.text_table = label + " fullsim TEST, FCal centrality " + ctr_text;
    } else {
        throw std::runtime_error("GetPairRecoEffSample: sample must be 'pp', 'pp_full' or 'overlay', got '" + key + "'");
    }
    const std::string od = (!out_dir.empty() && out_dir.back() != '/') ? out_dir + "/" : out_dir;
    s.reco_dir = od.empty() ? FullSimRecoEffDir(s.sample_dir) : od + "reco_eff/";
    s.plots_root = od.empty() ? FullSimPlotsDir(s.sample_dir) : od + "plots/";
    if (!hist_file.empty()) s.hist_path = hist_file;
    if (!out_dir.empty() && out_dir.find("/usatlasdata/") != std::string::npos)
        throw std::runtime_error("GetPairRecoEffSample: out_dir is a TEST override and must not point into usatlasdata");
    // The truth-binned product is READ by the crossx stage through DrCorrPairRecoEffFile: one name.
    if (!s.is_overlay && out_dir.empty() && s.TruthBinnedFile() != DrCorrPairRecoEffFile(GetDrCorrSample(key, true)))
        throw std::runtime_error("GetPairRecoEffSample: truth-binned file name differs from DrCorrPairRecoEffFile");
    return s;
}

#endif
