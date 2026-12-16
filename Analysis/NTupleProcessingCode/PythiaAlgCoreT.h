#pragma once

#include <algorithm>
#include <array>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <unordered_map>
#include <stdexcept>
#include <string>
#include <vector>
#include "../MuonObjectsParamsAndHelpers/Muon.h"
#include "../MuonObjectsParamsAndHelpers/MuonPairPythia.h"
#include "../MuonObjectsParamsAndHelpers/muon_pair_enums_MC.h"
#include "../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "DimuonAlgCoreT.c"

template <class PairT, class MuonT, class Derived, class... Extras>
class PythiaAlgCoreT
    : public DimuonAlgCoreT<PairT, MuonT, Derived>
{
    template <class, class> friend class PythiaTruthExtras;
    template <class, class, class> friend class PythiaFullSimExtras;
    template <class> friend class PythiaFullSimOverlayExtras;

public:
    using pair_t = PairT;

protected:
    using Base = DimuonAlgCoreT<PairT, MuonT, Derived>;
    using Base::self;
    using Base::fChainRef;
    using Base::mpairRef;
    using Base::pmsRef;
    using Base::h_cutAcceptanceRef;

    static const int nBeamTypes = 4;

// --------------------- general settings ---------------------------

    int run_year = 23;
    bool isRun3 = true;
    bool is_fullsim = false;
    bool is_fullsim_overlay = false;
    FullSimSampleType fullsim_sample_type = FullSimSampleType::pp;
    bool perform_truth = true;
    bool useLocal = false;
    bool only_pp_isospin = false;   // TRUTH path only (InitInputCentrProd)

    // Escape hatch only. -1 = derive from (sample type, isTestSample) -- the correct behaviour.
    // 0 = force pp-beam only | 1 = force 4 beams. Do NOT use to paper over a wrong isTestSample.
    // (isTestSample itself is PUBLIC -- see the config section below.)
    int isospin_beams_override = -1;

    int batch_num = 0;
    int kn_batch = 0;

// --------------------- kin ranges & file structure ---------------------------

    int nKinRanges = 5;
    std::vector<std::string> kin_dirs;
    std::vector<float> kinRanges;
    std::vector<Long64_t> nevents;
    std::vector<Long64_t> nevents_accum;
    std::vector<Long64_t> njobs_accum;
    std::vector<Long64_t> njobs;
    std::vector<int> nevents_per_file;
    std::vector<Long64_t> njobs_all_files_combined;
    std::vector<std::string> job_dirs;
    std::vector<std::string> beam_dirs = {"pp/", "pn/", "np/", "nn/"};
    int nfiles_base[4] = {4, 6, 6, 9};

    std::vector<std::vector<bool>> kn_in_job;
    std::vector<std::vector<int>> nfiles_factor;

    bool new_run = false;
    std::string batch_suffix;
    std::string outfile_name;
    std::string outhistfile_name;
    std::string py_dir;
    std::string fullsim_input_dir;  // directory holding Pythia fullsim NTUP files

// --------------------- input files & trees & data for setting branches ---------------------------

    TChain* evChain = nullptr;
    TChain* metaChain = nullptr;
    std::vector<std::vector<TChain*>> evChains_kn_beam;
    std::vector<std::vector<Long64_t>> nentries_kn_beam;
    std::vector<Long64_t> nentries_kn_sum;
    std::vector<std::vector<double>> ami_weight_kn_beam;
    std::map<std::string, double> nominal_beam_ratio;

    double efficiency = 1.;
    double ev_weight = 0.;

    // Event-level kinematic branches
    // private: double; Q_float used for non-private "Q" (float)
    double QHard = 0.;
    float  Q_float = 0.f;
    double pTHat = -1000.;
    double mHat = -1000.;

    // Muon-pair branches — named after the ROOT branch name
    // private sample: vector<double>*; non-private: vector<float>* (_f suffix)
    std::vector<double>* truth_mupair_pt1  = nullptr;
    std::vector<float>*  truth_mupair_pt1_f = nullptr;
    std::vector<double>* truth_mupair_eta1 = nullptr;
    std::vector<float>*  truth_mupair_eta1_f = nullptr;
    std::vector<double>* truth_mupair_phi1 = nullptr;
    std::vector<float>*  truth_mupair_phi1_f = nullptr;
    std::vector<int>*    truth_mupair_ch1  = nullptr;
    std::vector<int>*    truth_mupair_bar1 = nullptr;

    std::vector<double>* truth_mupair_pt2  = nullptr;
    std::vector<float>*  truth_mupair_pt2_f = nullptr;
    std::vector<double>* truth_mupair_eta2 = nullptr;
    std::vector<float>*  truth_mupair_eta2_f = nullptr;
    std::vector<double>* truth_mupair_phi2 = nullptr;
    std::vector<float>*  truth_mupair_phi2_f = nullptr;
    std::vector<int>*    truth_mupair_ch2  = nullptr;
    std::vector<int>*    truth_mupair_bar2 = nullptr;

    // Fullsim-specific branches (bound by InitInputFullsim_PythiaCore)
    std::vector<int>*    truth_muon_barcode = nullptr; // barcodes of truth muons (indexed by truth muon index)

    // Fullsim per-beam/kn normalization factor: ami_weight * isospin_ratio / N_beam
    double fullsim_weight_factor = 1.0;

// --------------------- output trees ---------------------------

    std::vector<long> nentries_per_kin;
    TTree* meta_tree_out = nullptr;
    // ---- FULLSIM event bookkeeping written to meta_tree_out (added 2026-09-09) ----
    // WHY: the event loop runs over N_proc = min(N_beam, nevents_max) (per sample when additional samples are
    // chained) and the weight is normalised to the PROCESSED events; a truncated run on a nominal path is
    // recognisable only because the file records both numbers.
    // Flat index [ikin * nBeamTypes + ibeam]; sized once in InitOutputTreesExtra_PythiaCore
    // and never resized after, so the Branch() addresses stay valid.
    std::vector<Long64_t> meta_nproc_kn_beam;   // events actually looped over
    std::vector<Long64_t> meta_nbeam_kn_beam;   // events the weight is normalised to
    bool meta_fullsim_truncated = false;        // true if any (kn,beam) had N_proc < N_beam
    std::vector<std::vector<TTree*>> muonPairOutTreeKinRange;

    int current_ikin = 0;  // set during ProcessData for FillMuonPairTreePythia

// --------------------- getters ---------------------------

    bool getIsPrivate() const { return self().isPrivate; }
    bool getIsFullsim() const { return is_fullsim; }
    bool getIsFullsimOverlay() const { return is_fullsim_overlay; }
    bool getPerformTruth() const { return perform_truth; }
    bool getUseLocal() const { return useLocal; }
    FullSimSampleType getFullSimSampleType() const { return fullsim_sample_type; }
    void setIsFullsim(bool v) { is_fullsim = v; }
    void setIsFullsimOverlay(bool v) { is_fullsim_overlay = v; }
    void setFullSimSampleType(FullSimSampleType t) { fullsim_sample_type = t; }

    void setPerformTruth(bool v) { perform_truth = v; }
    void setUseLocal(bool v) { useLocal = v; }

    std::vector<int>*& TruthMuonBarcodeRef() { return truth_muon_barcode; }

    // Reco-seeded mode: truth-CONTAINER index -> truth_muon_* index for the NOMINAL Pythia truth
    // muons (the first n_pythia = GetNPythiaTruthMuons() entries of truth_muon_*). truth_muon_* is
    // the container-ordered list of status-1 muons -- the same premise GetNPythiaTruthMuons rests
    // on -- and that premise is VERIFIED here entry by entry (barcode equality), throwing if broken.
    // (The NTUP's truth_muon_index branch is NOT this map: it is sized like the full container.)
    std::unordered_map<int, int> PythiaTruthMuonContainerIndex(int n_pythia) const {
        const auto* bc = self().truth_barcode;
        const auto* id = self().truth_id;
        const auto* st = self().truth_status;
        if (!bc || !id || !st || !truth_muon_barcode)
            throw std::runtime_error("PythiaTruthMuonContainerIndex: truth branches not bound");
        std::unordered_map<int, int> out;
        int j = 0;
        for (size_t k = 0; k < bc->size() && j < n_pythia; ++k) {
            if (st->at(k) != 1 || std::abs(id->at(k)) != 13) continue;
            if (truth_muon_barcode->at(j) != bc->at(k))
                throw std::runtime_error("PythiaTruthMuonContainerIndex: truth_muon_* is not the "
                                         "container-ordered status-1 muon list (barcode mismatch)");
            out.emplace(static_cast<int>(k), j++);
        }
        if (j != n_pythia)
            throw std::runtime_error("PythiaTruthMuonContainerIndex: found " + std::to_string(j)
                                     + " Pythia truth muons, expected " + std::to_string(n_pythia));
        return out;
    }

    TChain* GetChainForBranchSetup() const {
        if (getIsPrivate() && evChain) return evChain;
        if (!getIsPrivate() && !evChains_kn_beam.empty() && !evChains_kn_beam[0].empty())
            return evChains_kn_beam[0][0];
        return nullptr;
    }

// --------------------- core method declarations ---------------------------

    void InitInput_PythiaCore();
    void InitInputPrivate_PythiaCore();
    void InitInputCentrProd_PythiaCore();
    void InitInputTruthExternal_PythiaCore();          // truth_input_override mode only
    void BindTruthPairBranches_PythiaCore(TChain* ch); // non-private truth-pair branches
    bool IsTruthExternalInput() const { return !truth_input_override.empty(); }
    void InitInputFullsim_PythiaCore();
    void SetInputOutputFilesFromBatch_PythiaCore();
    void InputSanityCheck_PythiaCore();

    void InitParams_PythiaCore();
    void InitTempVariables_PythiaCore() {}
    void InitOutputTreesExtra_PythiaCore();
    void InitializeExtra_PythiaCore();

    void FillMuonPair_PythiaCore(int pair_ind);
    bool PassCuts_PythiaCore();
    void FillMuonPairTreePythia(int nkin);        // global pair tree + kn tree
    void FillMuonPairTreeKinRangePythia(int nkin); // kn tree only
    void FillMuonPairTreeRecoSignPythia(int nkin); // global + kn tree, split by RECO sign (reco-seeded mode)
    void HistAdjust_PythiaCore() {}
    void Finalize_PythiaCore();

// --------------------- Extras call helpers ---------------------------

    template <class E>
    void CallInitInput() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitInputExtra(); }) {
            static_cast<E&>(self()).InitInputExtra();
        }
    }
    template <class E>
    void CallInitParams() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitParamsExtra(); }) {
            static_cast<E&>(self()).InitParamsExtra();
        }
    }
    template <class E>
    void CallInitTempVariables() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitTempVariablesExtra(); }) {
            static_cast<E&>(self()).InitTempVariablesExtra();
        }
    }
    template <class E>
    void CallInitOutputTreesExtra() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitOutputTreesExtra(); }) {
            static_cast<E&>(self()).InitOutputTreesExtra();
        }
    }
    template <class E>
    void CallInitOutputHistsExtra() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitOutputHistsExtra(); }) {
            static_cast<E&>(self()).InitOutputHistsExtra();
        }
    }
    template <class E>
    void CallInitOutputExtra() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitOutputExtra(); }) {
            static_cast<E&>(self()).InitOutputExtra();
        }
    }
    template <class E>
    void CallInitializeExtra() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).InitializeExtra(); }) {
            static_cast<E&>(self()).InitializeExtra();
        }
    }
    template <class E>
    void CallPerformTruthPairAnalysis() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PerformTruthPairAnalysis(); }) {
            static_cast<E&>(self()).PerformTruthPairAnalysis();
        }
    }
    template <class E>
    void CallPerPairCrossxUpdate() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).PerPairCrossxUpdate(); }) {
            static_cast<E&>(self()).PerPairCrossxUpdate();
        }
    }
    template <class E>
    void CallFillNumMuonPairsHist(int nAfter, double w) {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).FillNumMuonPairsHist(nAfter, w); }) {
            static_cast<E&>(self()).FillNumMuonPairsHist(nAfter, w);
        }
    }
    template <class E>
    void CallProcessEventFullsim(int ev_num) {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).ProcessEventFullsim(ev_num); }) {
            static_cast<E&>(self()).ProcessEventFullsim(ev_num);
        }
    }
    template <class E>
    void CallHistAdjust() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).HistAdjustExtra(); }) {
            static_cast<E&>(self()).HistAdjustExtra();
        }
    }
    template <class E>
    void CallFinalize() {
        if constexpr (requires(Derived& d){ static_cast<E&>(d).FinalizeExtra(); }) {
            static_cast<E&>(self()).FinalizeExtra();
        }
    }

public:
    // public: let user set batch and kn index before Run()
    int GetKnBatch() const { return kn_batch; }
    void SetKnBatch(int kn) { kn_batch = kn; }

    // Beam content of a fullsim run. Derived from (sample type, isTestSample) -- ONE switch,
    // so the input path and the isospin weight cannot drift apart. See FullSimSampleType.h.
    bool UseFourIsospinBeams() const {
        if (isospin_beams_override >= 0) return isospin_beams_override == 1;  // escape hatch
        return FullSimSampleUsesFourBeams(fullsim_sample_type, isTestSample);
    }
    void setIsospinBeams(bool four_beams) { isospin_beams_override = four_beams ? 1 : 0; }

    bool turn_data_resonance_cuts_on = false;
    bool fill_kn_trees_fullsim = false;  // set true to bin fullsim pairs into per-kn trees
    std::string fullsim_input_dir_override;  // if non-empty, replaces computed fullsim_input_dir

    // ---- THE fullsim sample switch: TEST sample vs FULL production ----
    // ONE flag drives the input directory, the AMI cross-section directory, AND the isospin
    // treatment, so they can never disagree. The authoritative rule lives in FullSimSampleType.h
    // (FullSimSampleInputDir / FullSimSampleUsesFourBeams):
    //   isTestSample = false (DEFAULT) = the FULL production -- the physics sample
    //       pp conditions  -> pp full sample,      pp beam only, isospin weight 1
    //       HIJING overlay -> overlay full sample, 4 beams,      Pb ratio 4:6:6:9
    //   isTestSample = true            = the small TEST sample
    //       pp conditions  -> pp24 test sample,    4 beams (produced that way BY MISTAKE)
    //       HIJING overlay -> overlay test sample, pp beam only (only beam produced)
    // Default false because the full production is the physics sample; a test-sample run must
    // declare itself. NOTE: a cross-section from the 4-beam pp24 TEST sample carries the Pb
    // isospin average and is therefore NOT a physical pp cross-section -- label it honestly.
    bool isTestSample = false;

    // HIJING-overlay CONDITIONS YEAR (FullSimSampleType.h): 24 (DEFAULT) = Pb+Pb 2024 conditions,
    // pythia_fullsim_hijing_overlay_test_sample/ (r17864) and the coming full production;
    // 23 = Pb+Pb 2023 conditions, ..._test_sample_pbpb23/ (r17618 / r17662). Drives the input
    // directory AND the output label (hijing_overlay_pbpb<yy>) together, so an output can never
    // carry the wrong year. Ignored for every non-overlay sample type.
    int overlay_pbpb_year = 24;

    // DIAGNOSTIC ONLY (default false = strict). When true, a missing pT-hat slice is a
    // warning instead of a fatal error. Required for single-slice studies (e.g. the r17662
    // signal-only-truth sample, which exists ONLY for pTH8_14). NEVER set this for a
    // cross-section-weighted production run: a missing slice biases the sigma-weighted
    // combination (which is exactly what the strict check exists to prevent).
    bool allow_missing_slices = false;
    // Read a LOCALGROUPDISK symlink farm (".NTUP.partNN.root" -> /pnfs/...) over XROOTD instead of the
    // /pnfs NFS mount (opt-in; default false = NFS, unchanged). Reason: NFS reads of LGD files can hang
    // indefinitely in D state while the same files read fine over xrootd (2026-10-13 pbpb23 part2;
    // 2026-10-15: 18/75 pp24 FULL farm files). Same files, same order -> identical events and N_beam.
    // Needs a valid grid proxy. Endpoint: BNL door, port 1096, "//pnfs" (memory reference_lgd_pfn_endpoint).
    bool fullsim_farm_via_xrootd = false;

    // ---- HIJING-overlay FULL production: CONFIG-SET input (hijing_overlay_pbpb24_full_sample_ntp_qa.md) ----
    // Non-empty = read the Pb+Pb-2024 FULL production as one config set ("b0to12" | "b0to12p" | "b12p",
    // FullSimSampleType.h OverlayPbPb24ConfigSet). Per (beam, slice) the chain holds every NTUP part of
    // every merge tid of the set's configs that is RECORDED in <input dir>/merging-record.txt (entries
    // verified == AOD events by the skim bookkeeping) with the recorded part count -- so a rerun picks up
    // whatever has been farmed since, and never a half-farmed dataset. Missing (beam, slice) are skipped
    // (QA use; requires allow_missing_slices for the pp beam). Weight = sigma*eps * r_iso / N(beam, slice
    // over the whole set) * w_z (Gaussian vertex-z weight, FullSimSampleType.h). Output suffix
    // "_cfgset_<name>" is appended automatically. Requires hijing, isTestSample = false, overlay year 24.
    std::string overlay_config_set;
    // Farm record the config-set input reads (basename inside the sample dir). Default = the LIVE record the skim bookkeeping
    // appends to; a FROZEN copy (e.g. "merging-record_frozen_20261125.txt", user 2026-11-25) fixes the MC input of an analysis
    // pass. Stored in meta_tree_out UserInfo "overlay_farm_record".
    std::string overlay_farm_record = "merging-record.txt";
    // Process ONE pT-hat slice only (-1 = all). Normalization is per (beam, slice), so per-slice outputs
    // are hadd-able. Output suffix "_kin<k>" appended automatically.
    int fullsim_only_kin = -1;
    // Reco good-muon pT threshold [GeV]. 4.5 = the analysis cut (every mode). 4.0 is allowed ONLY for the
    // single-muon MC-trigger tree (store_mc_trigger && output_single_muon_tree): the mu4 turn-on fit
    // starts at 4 GeV like data (mu4_fine_q_eta_no_dr_scale.md D15). Output suffix "_mupt4".
    double fullsim_reco_mu_pt_min = 4.5;

    // pp24 FULL sample: chain the additional high-pT / same-sign samples (FullSimSampleType.h PP24AdditionalSamples)
    // onto their pT-hat slice and weight every event with w = 1/sum_i L_i Theta_i (no double counting; see
    // docs/tracking/pp24_fullsim_additional_highpt_ss_samples.md). Default ON; OFF = base sample only, output suffix
    // "_baseonly". No effect on any other sample.
    bool fullsim_use_additional_samples = true;
    bool IsPP24Full() const {
        return is_fullsim && !is_fullsim_overlay && fullsim_sample_type == FullSimSampleType::pp && !isTestSample;
    }
    bool UseAdditionalSamples() const { return fullsim_use_additional_samples && IsPP24Full(); }
    // One entry per sample of a slice, chain order, [0] = base sample (filter theta = 1 for every event).
    struct FullsimSample {
        std::string name; int dsid; bool base; bool same_sign; double pair_pt_min;
        double sigma_eff;                  // sigma * genFiltEff [nb], own AMI
        Long64_t first = 0, n = 0;         // entry range [first, first + n) in the slice chain
        Long64_t n_proc = 0; double lumi = 0.;   // events processed; L = n_proc / sigma_eff [1/nb]
        Long64_t n_fail_own = 0;           // additional sample: events failing their own emulated filter
        Long64_t n_pass = 0;               // BASE-sample events passing this filter (normalization closure)
    };
    std::vector<std::vector<FullsimSample>> fullsim_samples_kn;   // [ikin]; empty unless UseAdditionalSamples()

    std::string FullsimAutoSuffix() const {
        std::string x;
        if (IsPP24Full() && !fullsim_use_additional_samples) x += "_baseonly";
        if (!overlay_config_set.empty()) x += "_cfgset_" + overlay_config_set;
        if (fullsim_only_kin >= 0)       x += "_kin" + std::to_string(fullsim_only_kin);
        if (fullsim_reco_mu_pt_min != 4.5) {
            if (fullsim_reco_mu_pt_min != 4.0)
                throw std::runtime_error("fullsim_reco_mu_pt_min must be 4.5 (nominal) or 4.0 (mu4 trigger-efficiency mode)");
            x += "_mupt4";
        }
        return x;
    }
    // per (kin, beam): config-set index of every chained file (chain order) and its w_z
    std::vector<std::vector<std::vector<int>>>    fullsim_file_cfg_kn_beam;
    std::vector<std::vector<std::vector<double>>> fullsim_file_wz_kn_beam;
    std::vector<std::vector<std::vector<double>>> fullsim_file_wb_kn_beam;   // per chained file: w_b (cur_w_b)
    // current event (set in the fullsim event loop; read by the overlay Extras)
    int    cur_cfg_vtxz = -1, cur_cfg_b = -1, cur_beam = -1, cur_kin = -1;
    // config-set bookkeeping written to the output tree "cfgset_counts" (one row per chained
    // (kin, beam, config)): the record of what this run actually read
    struct CfgSetCount { int kin, beam, cfg_vtxz, cfg_b; long long n_events; double w_vtxz; double w_b; };
    std::vector<CfgSetCount> fullsim_cfgset_counts;
    // DUPLICATED PYTHIA EVENTS (config-set mode; user rule 2026-11-24, hijing_overlay_pbpb24_full_sample_ntp_qa.md): the
    // production simulated some EVNT files in more than one configuration. Per (kin, beam) every Pythia event enters once:
    // the first copy in chain order (b, z, merge tid) is kept, later copies are skipped and N excludes them. Found
    // from the events themselves (FindPythiaDuplicates) -> automatic for datasets farmed later. Reused HIJING events are kept.
    struct PythiaDuplicate { int kin, beam, cfg_vtxz, cfg_b, tid; Long64_t entry, event_number; };
    std::vector<PythiaDuplicate> fullsim_dropped_duplicates;                     // output tree "dropped_pythia_duplicates"
    std::vector<std::vector<std::set<Long64_t>>> fullsim_dup_entries_kn_beam;    // [kin][beam]: chain entries skipped
    double cur_w_vtxz = 1.;
    // b-interval weight (config-set mode): UNIFORM over the b intervals of the set (user 2026-11-12,
    // docs/tracking/pbpb_overlay_full_efficiencies.md D1): w_b = N(kin,beam) / (n_b * N(kin,beam,b)),
    // n_b = number of b intervals DEFINED in the set (fixed, not the number farmed), so each b interval
    // carries 1/n_b of sigma*eps*r_iso whatever its farmed size. Folded into fullsim_weight_factor.
    double cur_w_b = 1.;

    // ---- AMI provenance (BLOCKING; see InitInputFullsim and FullSimSampleType.h) ----
    // The AMI weight is that of the PYTHIA EVGEN a sample was simulated from (never of its AOD
    // chain, never of a copy inside the sample directory). `ami_evgen` is DERIVED from
    // (fullsim_sample_type, isTestSample) -- the same switch as the input directory and the
    // isospin treatment: pp24 FULL -> PDF (803015-803020, pp only, proton PDF); everything else
    // -> nPDF (802758-802781, 4 isospins, nuclear PDF). AMI files are named by BEAM+SLICE only,
    // and the two evgens' cross-sections differ SLICE-DEPENDENTLY, so a wrong directory would
    // silently corrupt every sigma-weighted quantity (and cancels in no ratio).
    //   ami_info_dir_override : diagnostic escape hatch; if non-empty, replaces PythiaEvgenAmiDir(ami_evgen)
    //   expected_ami_dsids    : the datasetNumber in each AMI file MUST be in this list, else
    //                           InitInputFullsim throws. Defaults to PythiaEvgenDsids(ami_evgen);
    //                           a run script may narrow it (e.g. the single-DSID noovl sample).
    PythiaEvgen ami_evgen = PythiaEvgen::nPDF;
    std::string ami_info_dir_override;
    std::vector<int> expected_ami_dsids;
    // Propagate trigger decisions/matching from the trigger-enabled MC skims (_July2026)
    // into the output trees (m1/m2.passmu4, pair pass2mu4). Adds "_mc_trig" to the output
    // file name so nominal outputs are never clobbered. Input files that lack the trigger
    // branches (old trigger-off skims) are skipped entirely — never default-filled, which
    // would bias any efficiency built from the output. See
    // docs/tracking/mc_trigger_efficiency.md (Physics Procedure + R1/R2).
    bool store_mc_trigger = false;

    // ---- RECO-SEEDED muon pairs (HIJING overlay or pp-conditions fullsim; opt-in; default false = nominal) ----
    // User decision 2026-10-15 (D1, background-provenance stack). Instead of the nominal
    // truth-seeded Pythia-only pairs, EVERY pair (OS and SS) of reconstructed muons passing the
    // nominal Medium selection (FillRecoQuantities / PassMuonMediumCuts -- unchanged) is written,
    // each muon carrying its provenance class (Muon.h RecoMuonProv):
    //   fake        : muon_truth_prob <= 0.5
    //   hadronic    : prob > 0.5 && (|muon_truth_id| != 13 || !muon_truth_IsPrimary)
    //   real_pythia : prob > 0.5 && |id| == 13 && IsPrimary && the matched truth particle is one
    //                 of the nominal Pythia truth muons (first GetNPythiaTruthMuons() entries);
    //                 pp only: if the index lookup fails, the nominal barcode match decides (counted)
    //   real_hijing : prob > 0.5 && |id| == 13 && IsPrimary, otherwise (HIJING muons ARE real)
    // plus, per muon, truth_match_gen (Muon.h TruthMatchGen: Pythia / HIJING / none, from the matched
    // particle's truth-container position) -- splits hadronic muons by generator (template fit TF4).
    // pp-conditions fullsim: no HIJING, so real_hijing / truth_match_gen == hijing must not occur (throws); matched muons get gen = pythia.
    // NORMALISATION CAVEAT (template_fit_analysis_decisions.md TF4, settles D5 of
    // hijing_overlay_pbpb24_test_6slices.md for the template fit): every pair carries
    // the Pythia slice weight sigma*eps/N -- right for pairs with >= 1 real_pythia muon (one HIJING event
    // per Pythia event), WRONG for HIJING-only pairs (real_hijing / hadronic / fake of HIJING origin),
    // which occur once per Pb+Pb collision, not once per filtered hard dimuon (~450x low after x T_AA).
    // Template fit: pairs with >= 1 HIJING-matched muon, and fake--HIJING pairs, enter NO template (TF4).
    // Same per-event AMI weight, same pair_pass_{medium,tight}, same resonance FLAGS (no veto
    // applied, as nominal). Truth fields + flavor/origin/from_same_b are filled ONLY for
    // real_pythia--real_pythia pairs (nominal tracing); every other pair gets the sentinel -10.
    // Trees are split by RECO charge sign. Adds "_reco_seeded" to the output file names.
    bool store_reco_seeded_pairs = false;

    // ---- EXTERNAL truth-only input (TRUTH path only; opt-in; all defaults = nominal) ----
    // Runs the SAME truth processing (pair building, PassCuts fiducial pT>4.5 GeV |eta|<2.4,
    // pair kinematics, ancestry tracing, output tree format) on truth-only NTUPs OTHER than the
    // central nPDF sample (same SkimCode TruthTrigRates.py format), e.g. new test samples that
    // have no AMI record yet. The ONLY differences from a nominal truth run are:
    //   input file source, output dir + name, and weight = 1 with the AMI read skipped.
    //   truth_input_override      : TRUTH0 NTUP file(s) of ONE pT-hat slice = kn_batch (the
    //                               constructor batch_num; kinRanges unchanged). A glob and/or a
    //                               list separated by spaces/commas. Chained as the pp slot (beam 0).
    //   truth_output_dir_override : output directory (required with truth_input_override)
    //   truth_output_label        : output tag (required) ->
    //                               muon_pairs_pythia_truth_<label>_kn<N>_no_data_resonance_cuts.root
    //   truth_raw_counts          : per-pair weight = 1 exactly, AMI read + DSID guard SKIPPED;
    //                               meta_tree_out records nproc_kin<N>_beam0 (events processed).
    // Both flags are REQUIRED together: raw counts without the override would silently alter a
    // nominal run; the override without raw counts would weight a NEW dataset with the central
    // sample's AMI cross-sections (AMI rule, docs/ami_weights.md). Either case THROWS.
    // ---- NOMINAL central-truth run, inputs from a LOCAL COPY (opt-in; default "" = nominal /pnfs dir) ----
    // Directory holding byte-identical copies (same file names) of the central TRUTH0 NTUPs of the
    // slice(s) being run, used INSTEAD of the /pnfs LGD symlink dir for the input path only. Reason:
    // NFS reads of LGD files can hang indefinitely in D state (2026-10-31: kn1 pn pTH14_24 hung 3 days,
    // Condor cluster 39); the copies are made over xrootd and checksum-verified by the caller. Same
    // files -> identical events, N_beam and AMI weights (AMI never comes from the input dir); output
    // names/dirs unchanged. A missing file THROWS in this mode (never a silently dropped beam).
    std::string truth_centrprod_input_dir_override;

    std::string truth_input_override;
    std::string truth_output_dir_override;
    std::string truth_output_label;
    bool truth_raw_counts = false;

    // ---- EXTERNAL input, PRODUCTION-WEIGHTED (the alternative to truth_raw_counts) ----
    // For a PRIVATE Athena production (EVNT -> TRUTH0 -> SkimCode NTUP, e.g. the no-muon-pT-filter
    // signal-acceptance sample, docs/private_pythia_sample_notes.md, signal_acceptance_mass_window.md D6):
    //   truth_external_sigma_eff_nb  : sigma * eps_filt [nb] of THIS production's pT-hat slice, from its
    //                                  OWN Gen_tf log.generate (never another dataset's AMI numbers).
    //                                  per-pair weight = sigma_eff / N_processed [nb] -- the same form and
    //                                  unit as the nominal AMI weight, so slices hadd to a sigma-weighted file.
    //   truth_external_weight_source : provenance (required with it); stored in the output (TNamed).
    //   truth_external_kin_edges     : optional pT-hat slice edges replacing kinRanges (kn_batch indexes
    //                                  them); labels/bookkeeping only.
    // Exactly ONE of truth_raw_counts / truth_external_sigma_eff_nb must be set with truth_input_override.
    double truth_external_sigma_eff_nb = -1.;
    std::string truth_external_weight_source;
    std::vector<float> truth_external_kin_edges;
    double meta_external_sigma_eff_nb = -1.;   // written to meta_tree_out in the weighted mode

    // ---- TARGET truth muon fiducial (signal acceptance, signal_acceptance_mass_window.md PD4/D7) ----
    // false (default) = nominal PassCuts: both truth muons pT > 4.5 GeV and |eta| < 2.4.
    // true = the A_sig TARGET muon phase space: both |eta| < 2.5 (ID coverage), NO pT cut; the muon cuts
    // then live in the A_sig numerator (Utilities/SignalAcceptanceDefinition.h). Only valid on EXTERNAL
    // input from a sample WITHOUT a muon-pT generator filter (a filtered sample truncates the target
    // denominator) -- refused on nominal / private / fullsim. Output names carry "_muon_fid_target".
    bool truth_muon_fiducial_target = false;

    explicit PythiaAlgCoreT(int batch_num_input, bool useLocal_input = false)
        : batch_num(batch_num_input)
        , useLocal(useLocal_input)
    {}

    void ProcessDataHook();
    void PerformTruthPairAnalysisHook() {
        (CallPerformTruthPairAnalysis<Extras>(), ...);
    }
    // Does the current event pass an additional-sample generator filter (FullSimSampleType.h PP24AdditionalSample)?
    // Evaluated by PythiaFullSimExtras on truth_muon_*; throws if no Extras provides it.
    bool PassGeneratorPairFilterHook(bool same_sign, double pair_pt_min) {
        if constexpr (requires { self().PassGeneratorPairFilter(same_sign, pair_pt_min); })
            return self().PassGeneratorPairFilter(same_sign, pair_pt_min);
        throw std::runtime_error("PassGeneratorPairFilterHook: no truth-muon branches in this class");
    }
    void ProcessEventFullsimHook(int ev_num) {
        (CallProcessEventFullsim<Extras>(ev_num), ...);
    }
    void OutputTreePathHook();
    void OutputHistPathHook();

    void InitInputHook() {
        InitInput_PythiaCore();
        (CallInitInput<Extras>(), ...);
    }
    void InitParamsHook() {
        (CallInitParams<Extras>(), ...);
        InitParams_PythiaCore();
    }
    void InitTempVariablesHook() {
        InitTempVariables_PythiaCore();
        (CallInitTempVariables<Extras>(), ...);
    }
    void InitOutputTreesExtraHook() {
        InitOutputTreesExtra_PythiaCore();
        (CallInitOutputTreesExtra<Extras>(), ...);
    }
    void InitOutputHistsExtraHook() {
        (CallInitOutputHistsExtra<Extras>(), ...);
    }
    void InitOutputExtraHook() {
        (CallInitOutputExtra<Extras>(), ...);
    }
    void InitializeExtraHook() {
        InitializeExtra_PythiaCore();
        (CallInitializeExtra<Extras>(), ...);
    }
    bool PassCutsHook() {
        return PassCuts_PythiaCore();
    }
    void FillMuonPairHook(int pair_ind) {
        FillMuonPair_PythiaCore(pair_ind);
    }
    // Called from DimuonAlgCoreT::FillMuonPairTree(), which has ALREADY filled the
    // global pair tree -- so only the kinematic-range tree is filled here.  (The
    // Pythia truth path bypasses this hook and calls FillMuonPairTreePythia directly.)
    void FillMuonPairTreeHook() {
        FillMuonPairTreeKinRangePythia(current_ikin);
    }
    void HistAdjustHook() {
        HistAdjust_PythiaCore();
        (CallHistAdjust<Extras>(), ...);
    }
    void FinalizeHook() {
        Finalize_PythiaCore();
        (CallFinalize<Extras>(), ...);
    }

    ~PythiaAlgCoreT() {}
};
