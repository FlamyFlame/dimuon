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
//   "overlay"  Pythia8 + HIJING overlay FULL production (Pb+Pb 2024 conditions, config set b0to12p (D25, since 2026-12-16);
//              user decision D39 2026-11-11), ONE FCal centrality bin `ctr_bin` of PbPbBaseClass's "default"
//              binning (index 0 = 0-5 %, 1 = 5-10 %, ...). Inputs = the config-set NTuple-processing / RDF
//              files (..._no_data_resonance_cuts_cfgset_b0to12p.root); product label
//              hijing_overlay_pbpb24_full_ctr<lo>_<hi>.
//              TODO (D39a, future agent): deliver every centrality bin over 0-80 % (loop ctr_bin).
//   "overlay_ntrk"  the SAME FULL production, bin index = an N_trk^{HI Tight} EVENT CLASS (PbPbRecoEffNtrkBins.h; NOMINAL Pb+Pb
//              reco-eff binning since 2026-12-07, docs/tracking/pbpb_reco_eff_ntrk_binning.md): pairs with ntrk_HItight in
//              [lo, hi) on every leg, NO centrality cut; product label hijing_overlay_pbpb24_full_ntrk<lo>_<hi>. The TRUTH-binned
//              legs come from the migration file (hist_path = MigrationFile(), DD4), not from the RDF overlay hist file.
//              "overlay" (occupancy-centrality classes) is kept FROZEN: the current Pb+Pb crossx reads its _sf_ ctr products.
//   "overlay_test"  the LEGACY overlay TEST samples, Pb+Pb <overlay_year> (24 or 23) conditions: every
//              name and text exactly as the "overlay" key produced before 2026-11-11.
//              The centrality selection is the RDF overlay class's own
//              (RDFBasedHistFillingPythiaFullsimOverlay.cxx): avg_centrality in [lo, hi) on every
//              leg (T, R, M), so the closure against its `_ctr<lo>_<hi>` 3D legs is exact.
//              SF-corrected product (with_sf): the FULL overlay ("overlay", fine pT axis) only -- SF_2024 of
//              Utilities/MuonRecoSFMap.h on the R leg (reco_binned/fill_overlay_fullsim_pair_reco_sf_cells.C); the TEST
//              samples and the opt-in _ptcoarse variant refuse with_sf (PairRecoEffSample::SFAllowed).
//
// TRUTH eta^pair REWEIGHTING (pp_full only; docs/tracking/pp_reco_eff_pair_eta_reweighting.md D10): env
//   PAIR_RECO_EFF_RW = "" (unset: no reweighting) | "rw_smooth" | "rw_interp" -> every pair of T, R, TR, M weighted by
//   Utilities/PairEtaReweightEvaluator (truth pT group, truth eta^pair); products carry the suffix _<version>, plots go to
//   .../signal_region/all_os/<version>/<view>/. One switch for the filler, builder and plotters, so they cannot disagree.
//
// Test overrides (both default empty = the canonical sample layout):
//   out_dir    ROOT products go to <out_dir>/reco_eff/, plots to <out_dir>/plots/ (never into the
//              sample directory) -- for test runs.
//   hist_file  the RDF hist-filling file used for the closure / truth-binned legs, instead of the
//              sample's flat histograms_pythia_fullsim_* file -- for a test refill written elsewhere.
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TString.h>
#include <TSystem.h>

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"

#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights + D17 study switch
#include "../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"         // N_trk^{HI Tight} event classes (overlay_ntrk)
// DrCorrPairRecoEffFile: the ONE truth-binned name; GetDrCorrCtrBin: the FCal centrality bins of
// PbPbBaseClass's "default" binning (the RDF overlay hist filling's), shared with the MC trig-eff chain.
#include "../trig_effcy/mc_based/dr_correction_sample_cfg.h"

struct PairRecoEffSample {
    std::string key;            // "pp" | "pp_full" | "overlay" | "overlay_ntrk" | "overlay_test"
    bool is_overlay = false;
    int overlay_year = 24;
    int ctr_bin = -1;           // overlay only
    int ctr_lo = -1, ctr_hi = -1;
    std::string ctr_tag;        // "" (pp) | "_ctr0_5"
    std::string sample_dir;     // the sample directory (raw NTUP level)
    std::string ntup_path;      // ntuple-processing output (muon_pairs_*)
    std::string ntup_mc_trig_path;   // its _mc_trig twin (SF cells, pp_full only)
    std::string hist_path;      // RDF hist-filling output (overlay_ntrk: the migration file, which carries the truth-binned legs, DD4)
    std::string rdf_hist_path;  // the RDF hist-filling output itself (axis reference of the overlay_ntrk truth legs)
    std::string reco_dir;       // ROOT products
    std::string plots_root;     // plot root (<sample>/plots/ or <out_dir>/plots/)
    std::string product_label;  // pp24_full | pp24 | hijing_overlay_pbpb24_full_ctr0_5 | hijing_overlay_pbpb24_ctr0_5 (test)
    // canvas / table texts (pp: exactly the pre-existing strings)
    std::string text_reco_binned;     // reco-binned plot header
    std::string text_bin_migration;   // bin-migration plot header
    std::string text_truth_binned;    // truth-binned plot header (", <category>" appended by the plotter)
    std::string text_table;           // value-table sample description
    // PAIR-pT axis of the 3D (pT, eta^pair, m) migration cells / reco-binned product
    // (docs/tracking/pair_reco_eff_fine_low_pt_interp.md D1/D4; pbpb_overlay_full_efficiencies.md D17):
    // "pp_full" and "overlay" (FULL) = ParamsSet::pair_pt_reco_effcy_bins (finer low-pT bins); "pp", "overlay_test" and the
    // opt-in "_ptcoarse" overlay variant = ParamsSet::pair_pt_coarse_bins. Written into the products as the TNamed
    // "pair_pt_binning" = pt_binning_name.
    std::vector<double> pt_edges;
    std::string pt_binning_name;      // "pair_pt_reco_effcy_bins" | "pair_pt_coarse_bins"
    std::string ctr_tag_plot_suffix;  // "" | "_ptcoarse" (FULL overlay opt-in coarse pT axis: plot root reco_eff_pair_ptcoarse/)
    std::string rw_version;           // "" | "rw_smooth" | "rw_interp" | "rw_pspline" (env PAIR_RECO_EFF_RW, pp_full only)
    bool evgeo_weighted = false;      // FULL overlay (D26, pbpb_overlay_full_efficiencies.md): event-geometry weights + occupancy centrality
    std::string ctr_kind;             // provenance / text: "Occupancy centrality" (FULL, D26) | "FCal centrality" (TEST samples)
    std::string evgeo_study;          // "" | "ntrk" | "ntrk_vtxz" (env OVERLAY_EVGEO_STUDY, overlay FULL only; D17 study of
                                      // hijing_overlay_pbpb24_full_sample_ntp_qa.md): event-geometry weight + OCCUPANCY centrality
    // EVENT CLASS of the overlay keys (one per run): centrality ("overlay", "overlay_test": avg_centrality in [ctr_lo, ctr_hi)) or
    // N_trk^{HI Tight} ("overlay_ntrk": ntrk_HItight in [class_lo, class_hi)). Every filter / provenance uses these, never ctr_* directly.
    std::string class_kind;           // "" (pp) | "ctr" | "ntrk"
    std::string class_col;            // "avg_centrality" | "ntrk_HItight"
    int class_lo = -1, class_hi = -1;
    std::string class_hi_str;         // class_hi as text ("inf" for the open last N_trk class)
    // "<col> in [lo, hi)" for provenance texts
    std::string ClassRangeText() const { return class_col + " in [" + std::to_string(class_lo) + ", " + class_hi_str + ")"; }
    std::string class_key;            // TNamed key of the class provenance: "centrality" | "ntrk_class"
    std::string class_text;           // canvas text: "0-5%" | "450 #leq N_{trk}^{HI Tight} < 900"
    std::string class_prov;           // provenance prefix: "Occupancy centrality 0-5 %" | "N_trk^HI-Tight [450, 900)"
    bool truth_legs_in_migration = false;   // overlay_ntrk: the truth-binned TH3D legs are written by the migration filler (DD4)
    std::string ClassProvenance() const { return class_prov; }
    // RDF filter on the event class (overlay keys only)
    ROOT::RDF::RNode ClassFilter(ROOT::RDF::RNode df) const
    {
        if (class_kind.empty()) throw std::runtime_error("PairRecoEffSample::ClassFilter: no event class for " + key);
        const int lo = class_lo, hi = class_hi;
        return df.Filter([lo, hi](int v) { return v >= lo && v < hi; }, {class_col});
    }

    std::string MigrationFile() const  { return reco_dir + "pair_bin_migration_" + product_label + ".root"; }
    std::string RecoBinnedFile() const { return reco_dir + "pair_reco_eff_reco_binned_" + product_label + ".root"; }
    std::string TruthBinnedFile() const { return reco_dir + "pair_reco_eff_" + product_label + ".root"; }
    // SF_2024-corrected chain (fill_*_pair_reco_sf_cells.C -> build_*_pair_reco_eff_reco_binned.C with_sf)
    std::string SFCellsFile() const       { return reco_dir + "pair_reco_sf_cells_" + product_label + ".root"; }
    std::string RecoBinnedSFFile() const  { return reco_dir + "pair_reco_eff_reco_binned_sf_" + product_label + ".root"; }
    // with_sf is defined for pp_full and the FULL overlay on its default fine pT axis (not the TEST samples, not _ptcoarse)
    bool SFAllowed() const
    {
        return key == "pp_full" || ((key == "overlay" || key == "overlay_ntrk") && evgeo_weighted && pt_binning_name == "pair_pt_reco_effcy_bins");
    }
    // view: "truth_binned" | "reco_binned" | "bin_migration"
    std::string PlotDir(const std::string& wp, const std::string& view) const
    {
        if (view != "truth_binned" && view != "reco_binned" && view != "bin_migration")
            throw std::runtime_error("PairRecoEffSample::PlotDir: unknown view " + view);
        if (!is_overlay)   // the pp24 layout (reweighted: all_os/<version>/<view>/)
            return plots_root + "pp24_reco_effcy_plots/" + wp + "/"
                 + (view == "truth_binned" ? std::string("applied/")
                                           : "signal_region/all_os/" + (rw_version.empty() ? "" : rw_version + "/") + view + "/");
        // N_trk classes: one subdirectory per class under ntrk_binned/ (DD10, docs/tracking/pbpb_reco_eff_ntrk_binning.md, 2026-12-16)
        return plots_root + "reco_eff_pair" + ctr_tag_plot_suffix + "/" + wp + "/" + (class_kind == "ntrk" ? "ntrk_binned/" : "")
             + ctr_tag.substr(1) + "/" + view + "/";
    }
};

// Key of an overlay entry point's `binning` argument: "" (DEFAULT) = "ntrk" for the FULL overlay (N_trk^{HI Tight} classes, since
// 2026-12-07) and "ctr" for the TEST samples (their only classes); "ntrk" | "ctr" explicit. "ctr" on FULL = the frozen
// occupancy-centrality key "overlay". An explicit "ntrk" with a TEST sample throws.
inline std::string OverlayRecoEffKey(bool overlay_test_sample, std::string binning)
{
    if (binning.empty()) binning = overlay_test_sample ? "ctr" : "ntrk";
    if (binning != "ntrk" && binning != "ctr") throw std::runtime_error("OverlayRecoEffKey: binning must be '', 'ntrk' or 'ctr', got '" + binning + "'");
    if (overlay_test_sample) {
        if (binning != "ctr") throw std::runtime_error("OverlayRecoEffKey: the TEST overlay samples have centrality classes only (binning = \"ctr\")");
        return "overlay_test";
    }
    return binning == "ntrk" ? "overlay_ntrk" : "overlay";
}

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
    } else if (DrCorrIsOverlay(key) || key == "overlay_ntrk") {
        const bool ntrk = (key == "overlay_ntrk");
        const std::string dkey = ntrk ? "overlay" : key;   // the dR-corr sample registry knows the FULL sample as "overlay"
        const bool is_test = DrCorrIsOverlayTest(dkey);
        FullSimCheckOverlaySample(is_test, overlay_year);
        s.is_overlay = true;
        s.overlay_year = overlay_year;
        s.ctr_bin = ctr_bin;
        if (ntrk) {   // N_trk^{HI Tight} class ctr_bin (PbPbRecoEffNtrk, throws outside); no centrality
            s.class_kind = "ntrk"; s.class_col = "ntrk_HItight";
            if (OverlayEvGeo::Get().tag != PbPbRecoEffNtrk::kWeightsTag)
                throw std::runtime_error("GetPairRecoEffSample: overlay_ntrk needs the event-geometry weights tag '" + std::string(PbPbRecoEffNtrk::kWeightsTag)
                                         + "' (export OVERLAY_EVGEO_WEIGHT), got '" + OverlayEvGeo::Get().tag + "'");
            s.class_lo = PbPbRecoEffNtrk::Lo(ctr_bin); s.class_hi = PbPbRecoEffNtrk::Hi(ctr_bin);
            s.class_hi_str = PbPbRecoEffNtrk::HiStr(ctr_bin);
            s.class_key = "ntrk_class"; s.class_text = PbPbRecoEffNtrk::Text(ctr_bin);
            s.class_prov = PbPbRecoEffNtrk::Provenance(ctr_bin);
            s.ctr_tag = PbPbRecoEffNtrk::Tag(ctr_bin);   // "_ntrk450_900": the event-class tag of every product / plot dir
            s.truth_legs_in_migration = true;
        } else {
            const DrCorrCtrBin cb = GetDrCorrCtrBin(ctr_bin, overlay_year);   // throws outside the binning
            s.ctr_lo = cb.lo;
            s.ctr_hi = cb.hi;
            s.ctr_tag = cb.tag;   // "_ctr0_5": ALWAYS in the reco-eff product names (also for 0-5 %), unlike the
                                  // trig-eff chain's ctr_file_suffix, which is empty for ctr_bin 0
            s.class_kind = "ctr"; s.class_col = "avg_centrality"; s.class_lo = cb.lo; s.class_hi = cb.hi; s.class_hi_str = std::to_string(cb.hi);
            s.class_key = "centrality"; s.class_text = Form("%d-%d%%", cb.lo, cb.hi);
        }
        const DrCorrSample id = GetDrCorrSample(dkey, true, overlay_year);   // FULL ("overlay") | TEST ("overlay_test")
        s.sample_dir = id.sample_dir;
        // NTuple-processing / RDF stem (identical for TEST and FULL; the FULL files carry the config-set
        // token, FullSimOverlayNtpSetSuffix) vs the PRODUCT label (FULL: ..._full, never a TEST name).
        const std::string label = FullSimSampleLabel(FullSimSampleType::hijing, overlay_year);
        const std::string set_sfx = FullSimOverlayNtpSetSuffix(is_test, overlay_year);
        if (FullSimOverlayProductLabel(is_test, overlay_year) != id.mc_label)
            throw std::runtime_error("GetPairRecoEffSample: overlay label mismatch");
        s.ntup_path = FullSimOverlayNtpFile(is_test, overlay_year, "", false, "");
        if (s.ntup_path != s.sample_dir + "muon_pairs_pythia_fullsim_" + label + cuts + set_sfx + ".root")
            throw std::runtime_error("GetPairRecoEffSample: overlay NTuple name mismatch");
        s.hist_path = s.sample_dir + "histograms_pythia_fullsim_" + label + cuts + set_sfx + ".root";   // RDF overlay class
        s.product_label = id.mc_label + s.ctr_tag;
        // Kept as short as the pp headers (they share the canvas layout): "0-5%" is the centrality (FULL: occupancy-matched, D26; TEST: FCal);
        // overlay_ntrk: the N_trk^{HI Tight} class text.
        const std::string ctr_text = s.class_text;
        const std::string cond = "Pb+Pb 20" + std::to_string(overlay_year) + (ntrk ? "" : " conditions");   // N_trk class text is longer
        s.text_reco_binned = "Pythia8+HIJING full simulation, " + cond + ", " + ctr_text;
        s.text_bin_migration = (ntrk ? std::string("Pythia 8+HIJING") : "Pythia 8+HIJING Pb+Pb 20" + std::to_string(overlay_year)) + ", " + ctr_text
                             + ", opposite-sign pairs";   // 1D canvas is narrow (N_trk class text is longer: year dropped there)
        s.text_truth_binned = "Pythia8+HIJING, " + cond + ", " + ctr_text;
        s.evgeo_weighted = !is_test;
        s.ctr_kind = ntrk ? "N_trk^HI-Tight class" : is_test ? "FCal centrality" : OverlayEvGeo::kCentralityKind;
        if (!ntrk) s.class_prov = Form("%s %d-%d %%", s.ctr_kind.c_str(), s.ctr_lo, s.ctr_hi);
        s.text_table = label + (is_test ? " fullsim TEST" : " fullsim FULL (config set " + FullSimOverlayProductionConfigSet() + ")")
                     + ", " + (ntrk ? s.class_prov : s.ctr_kind + " " + ctr_text) + (is_test ? "" : " [event-geometry weights z_vtx x N_trk^HI-Tight]");
    } else {
        throw std::runtime_error("GetPairRecoEffSample: sample must be 'pp', 'pp_full', 'overlay', 'overlay_ntrk' or 'overlay_test', got '" + key + "'");
    }
    {
        static const ParamsSet pms{};
        // FULL overlay: the pp fine low-pT axis pair_pt_reco_effcy_bins is the DEFAULT (pbpb_overlay_full_efficiencies.md D17,
        // user 2026-11-23; supersedes the coarse D9/D12). The coarse axis is OPT-IN (env PAIR_RECO_EFF_OVERLAY_PTCOARSE=1,
        // "_ptcoarse" products / plot root reco_eff_pair_ptcoarse/), used only by the coarse-vs-fine pt_binning_comparison.
        // The retired opt-in env PAIR_RECO_EFF_OVERLAY_PTFINE throws (it would silently be a no-op now).
        const char* ovl_fine_env = gSystem->Getenv("PAIR_RECO_EFF_OVERLAY_PTFINE");
        if (ovl_fine_env && *ovl_fine_env)
            throw std::runtime_error("GetPairRecoEffSample: PAIR_RECO_EFF_OVERLAY_PTFINE is retired (fine = overlay default, D17); "
                                     "use PAIR_RECO_EFF_OVERLAY_PTCOARSE=1 for the coarse variant");
        const char* ovl_coarse_env = gSystem->Getenv("PAIR_RECO_EFF_OVERLAY_PTCOARSE");
        const bool ovl_coarse = ovl_coarse_env && *ovl_coarse_env;
        if (ovl_coarse && std::string(ovl_coarse_env) != "1")
            throw std::runtime_error("GetPairRecoEffSample: PAIR_RECO_EFF_OVERLAY_PTCOARSE must be unset or \"1\"");
        if (ovl_coarse && key != "overlay")
            throw std::runtime_error("GetPairRecoEffSample: PAIR_RECO_EFF_OVERLAY_PTCOARSE applies to the FULL overlay only, not '" + key + "'");
        const bool fine = (key == "pp_full") || (key == "overlay" && !ovl_coarse) || key == "overlay_ntrk";
        if (ovl_coarse) { s.product_label += "_ptcoarse"; s.ctr_tag_plot_suffix = "_ptcoarse"; }
        s.pt_edges = fine ? pms.pair_pt_reco_effcy_bins : pms.pair_pt_coarse_bins;
        s.pt_binning_name = fine ? "pair_pt_reco_effcy_bins" : "pair_pt_coarse_bins";
    }
    {   // truth eta^pair reweighting switch (pp_full only)
        const char* rw_env = gSystem->Getenv("PAIR_RECO_EFF_RW");
        const std::string rwv = rw_env ? rw_env : "";
        if (!rwv.empty() && rwv != "rw_smooth" && rwv != "rw_interp" && rwv != "rw_pspline")
            throw std::runtime_error("GetPairRecoEffSample: PAIR_RECO_EFF_RW must be unset, rw_smooth, rw_interp or rw_pspline, got '" + rwv + "'");
        if (!rwv.empty() && key != "pp_full")
            throw std::runtime_error("GetPairRecoEffSample: PAIR_RECO_EFF_RW applies to pp_full only (Pb+Pb reweighting waits for "
                                     "its trigger-efficiency procedure), not '" + key + "'");
        s.rw_version = rwv;
        if (!rwv.empty()) {
            s.product_label += "_" + rwv;
            const std::string rwlab = rwv == "rw_smooth" ? "smooth" : rwv == "rw_interp" ? "interp." : "P-spline";
            s.text_reco_binned += ", #eta^{pair}-reweighted (" + rwlab + ")";
            s.text_bin_migration += ", #eta^{pair}-rew. (" + rwlab + ")";
            s.text_table += " [truth eta^pair reweighted: " + rwv + "]";
        }
    }
    const std::string od = (!out_dir.empty() && out_dir.back() != '/') ? out_dir + "/" : out_dir;
    s.reco_dir = od.empty() ? FullSimRecoEffDir(s.sample_dir) : od + "reco_eff/";
    s.plots_root = od.empty() ? FullSimPlotsDir(s.sample_dir) : od + "plots/";
    s.rdf_hist_path = s.hist_path;
    if (s.truth_legs_in_migration) s.hist_path = s.MigrationFile();   // DD4: truth-binned legs written by the migration filler
    if (!hist_file.empty()) s.hist_path = hist_file;
    if (!out_dir.empty() && out_dir.find("/usatlasdata/") != std::string::npos)
        throw std::runtime_error("GetPairRecoEffSample: out_dir is a TEST override and must not point into usatlasdata");
    // The truth-binned product is READ by the crossx stage through DrCorrPairRecoEffFile: one name.
    if (!s.is_overlay && out_dir.empty() && s.rw_version.empty() && s.TruthBinnedFile() != DrCorrPairRecoEffFile(GetDrCorrSample(key, true)))
        throw std::runtime_error("GetPairRecoEffSample: truth-binned file name differs from DrCorrPairRecoEffFile");
    return s;
}

// Closure of a (pT, eta, z) cell-index histogram (flat index (i_pt * neta + i_eta) * nz + i_z, 0-based, on the pT axis
// `pt_edges`) against an RDF-class TH3D on the COARSE pT axis: the fine cells are summed onto the coarse ones (every coarse
// edge must be an edge of pt_edges -- THROWS otherwise). Identical to a cell-by-cell comparison when pt_edges is coarse.
// VERTEX-Z WEIGHT EFFICIENCY-IMPACT STUDY (env OVERLAY_EVGEO_STUDY; D17 of hijing_overlay_pbpb24_full_sample_ntp_qa.md):
// EXPLICIT opt-in, called ONLY by the consumers that implement it (FillPairBinMigration, plot_evgeo_vtxz_eff_impact.cxx).
// GetPairRecoEffSample never reads the env; the variant reaches ApplyPair only as an explicit argument, so every other
// consumer (builders, closures, plotters) stays nominal even when the variable is exported. Sets evgeo_study + the _evgeo_<variant> product label; overlay FULL only.
inline void ApplyOverlayEvgeoStudy(PairRecoEffSample& s)
{
    const std::string ev = OverlayEvGeo::StudyVariant();
    if (ev.empty()) return;
    if (s.key != "overlay")
        throw std::runtime_error("ApplyOverlayEvgeoStudy: OVERLAY_EVGEO_STUDY applies to the FULL overlay only, not '" + s.key + "'");
    if (!s.rw_version.empty())
        throw std::runtime_error("ApplyOverlayEvgeoStudy: OVERLAY_EVGEO_STUDY and PAIR_RECO_EFF_RW are exclusive");
    s.evgeo_study = ev;
    s.product_label += OverlayEvGeo::StudySuffix(ev);
    s.text_table += " [event-geometry weight study: " + ev + ", occupancy centrality]";
}

inline void CompareCellsSummedToTH3(TFile* fh, const TH1D* mine, const std::string& name3d, const std::string& what,
                                    const std::vector<double>& pt_edges, int neta, int nz)
{
    auto* h = dynamic_cast<TH3D*>(fh->Get(name3d.c_str()));
    if (!h) throw std::runtime_error("closure: missing " + name3d);
    const int nx = h->GetNbinsX(), ny = h->GetNbinsY(), nzz = h->GetNbinsZ();
    const int npt = (int)pt_edges.size() - 1;
    if (ny != neta || nzz != nz || npt * neta * nz != mine->GetNbinsX())
        throw std::runtime_error("closure: cell layout differs for " + what);
    std::vector<int> to_coarse(npt, -1);   // fine pT bin -> coarse pT bin of h
    for (int i = 0; i < npt; ++i) {
        const double c = std::sqrt(pt_edges[i] * pt_edges[i + 1]);
        const int ix = h->GetXaxis()->FindFixBin(c);
        if (ix < 1 || ix > nx) throw std::runtime_error("closure: pT bin outside the RDF-class axis for " + what);
        if (pt_edges[i] < h->GetXaxis()->GetBinLowEdge(ix) - 1e-6 || pt_edges[i + 1] > h->GetXaxis()->GetBinUpEdge(ix) + 1e-6)
            throw std::runtime_error("closure: pT bin straddles an RDF-class pT edge for " + what);
        to_coarse[i] = ix - 1;
    }
    for (int ix = 1; ix <= nx + 1; ++ix)   // every coarse edge must be a fine edge
        if (std::none_of(pt_edges.begin(), pt_edges.end(), [&](double e) { return std::fabs(e - h->GetXaxis()->GetBinLowEdge(ix)) < 1e-5; }))
            throw std::runtime_error("closure: RDF-class pT edge is not an edge of the cell axis for " + what);
    std::vector<double> sum((size_t)nx * ny * nz, 0.0);
    for (int i = 0; i < npt; ++i)
        for (int j = 0; j < neta; ++j)
            for (int k = 0; k < nz; ++k)
                sum[((size_t)to_coarse[i] * ny + j) * nz + k] += mine->GetBinContent((i * neta + j) * nz + k + 1);
    double max_rel = 0.0;
    for (int ix = 1; ix <= nx; ++ix)
        for (int iy = 1; iy <= ny; ++iy)
            for (int iz = 1; iz <= nz; ++iz) {
                const double a = h->GetBinContent(ix, iy, iz), b = sum[((size_t)(ix - 1) * ny + (iy - 1)) * nz + (iz - 1)];
                if (a == 0.0 && b == 0.0) continue;
                max_rel = std::max(max_rel, std::fabs(a - b) / std::max(std::fabs(a), std::fabs(b)));
            }
    std::cout << "[closure] " << what << " (summed onto the coarse pT axis) vs " << name3d << ": max |rel diff| = " << max_rel << "\n";
    if (max_rel > 1e-6) throw std::runtime_error("closure FAILED for " + what);
}

#endif
