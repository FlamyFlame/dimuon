#include "PythiaAlgCoreT.h"
#include "../MuonObjectsParamsAndHelpers/muon_pair_enums_MC.h"
#include "Riostream.h"
#include "TFile.h"
#include "TLeaf.h"
#include "TTree.h"
#include "TSystem.h"   // gSystem (external truth-input mode: output dir check / mkdir)
#include "TLorentzVector.h"
#include <math.h>
#include <stdexcept>
#include <fstream>
#include <sstream>
#include <map>
#include <set>
#include <cstdio>
#include <algorithm>   // std::find (AMI DSID provenance check)
#include <ctime>
#include <glob.h>     // fullsim_farm_via_xrootd: expand the local farm glob
#include <unistd.h>   // readlink

// ---------------------------------------------------------------------------
// Params
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitParams_PythiaCore() {
    this->cutLabels = cutLabels_MC;
    this->numCuts = static_cast<int>(cutLabels_MC.size());
    this->isMC = true;

    // External truth-input mode guards (PythiaAlgCoreT.h). Checked FIRST, so a misconfigured
    // run can never reach a nominal input/output path.
    const bool external_weighted = truth_external_sigma_eff_nb > 0.;
    if ((truth_raw_counts || external_weighted || !truth_external_kin_edges.empty()
         || truth_muon_fiducial_target) && !IsTruthExternalInput())
        throw std::runtime_error("PythiaAlgCoreT: truth_raw_counts / truth_external_sigma_eff_nb / "
            "truth_external_kin_edges / truth_muon_fiducial_target require truth_input_override -- "
            "refusing to alter a NOMINAL run.");
    if (IsTruthExternalInput()) {
        if (truth_raw_counts == external_weighted)
            throw std::runtime_error("PythiaAlgCoreT: truth_input_override requires EXACTLY ONE of "
                "truth_raw_counts or truth_external_sigma_eff_nb (> 0, from the production's OWN "
                "log.generate) -- the AMI weights of the central truth sample must never be applied to "
                "another dataset (docs/ami_weights.md).");
        if (external_weighted && truth_external_weight_source.empty())
            throw std::runtime_error("PythiaAlgCoreT: truth_external_sigma_eff_nb requires "
                "truth_external_weight_source (provenance of sigma and eps_filt).");
        if (is_fullsim || is_fullsim_overlay || getIsPrivate())
            throw std::runtime_error("PythiaAlgCoreT: truth_input_override is for the NON-PRIVATE TRUTH "
                "path only (not fullsim / private).");
        if (truth_output_dir_override.empty() || truth_output_label.empty())
            throw std::runtime_error("PythiaAlgCoreT: truth_input_override requires truth_output_dir_override "
                "AND truth_output_label (outputs must never land on the nominal truth paths).");
        if (truth_output_label.find('/') != std::string::npos)
            throw std::runtime_error("PythiaAlgCoreT: truth_output_label must not contain '/'.");
        if (gSystem->AccessPathName(truth_output_dir_override.c_str()))
            throw std::runtime_error("PythiaAlgCoreT: truth_output_dir_override does not exist: "
                + truth_output_dir_override);
    }

    isRun3 = (run_year > 18);
    if (store_reco_seeded_pairs) {
        // Reco-seeded provenance pairs: HIJING overlay (Pythia vs HIJING split) or the pp-conditions
        // fullsim (no HIJING: every matched muon is Pythia) -- the two template-fit MC samples
        // (template_fit_analysis_decisions.md TF1/TF4). A PAIR product.
        const bool rs_overlay = is_fullsim_overlay && fullsim_sample_type == FullSimSampleType::hijing;
        const bool rs_pp      = is_fullsim && !is_fullsim_overlay && fullsim_sample_type == FullSimSampleType::pp;
        if (!rs_overlay && !rs_pp)
            throw std::runtime_error("PythiaAlgCoreT: store_reco_seeded_pairs requires the HIJING overlay "
                                     "(PythiaFullSimOverlayAnalysis, hijing) or the pp-conditions fullsim "
                                     "(PythiaFullSimAnalysis, pp)");
        if (store_mc_trigger || this->output_single_muon_tree)
            throw std::runtime_error("PythiaAlgCoreT: store_reco_seeded_pairs is incompatible with "
                                     "store_mc_trigger / output_single_muon_tree");
    }
    // 4.0 GeV reco threshold = the mu4 trigger-efficiency single-muon mode ONLY (PythiaAlgCoreT.h).
    if (fullsim_reco_mu_pt_min != 4.5 && !(store_mc_trigger && this->output_single_muon_tree && !store_reco_seeded_pairs))
        throw std::runtime_error("PythiaAlgCoreT: fullsim_reco_mu_pt_min != 4.5 is allowed only for the single-muon "
                                 "MC-trigger tree (store_mc_trigger && output_single_muon_tree)");
    (void)FullsimAutoSuffix();   // validates fullsim_reco_mu_pt_min early
    if (is_fullsim || is_fullsim_overlay) {
        nKinRanges = 6;
        kinRanges  = {8.f, 14.f, 24.f, 40.f, 70.f, 125.f, 300.f};
        py_dir = "/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/pythia_5p36TeV/";
        fullsim_input_dir = fullsim_input_dir_override.empty()
            ? FullSimSampleInputDir(fullsim_sample_type, isTestSample, overlay_pbpb_year)
            : fullsim_input_dir_override;
        // AMI: the weight is that of the PYTHIA EVGEN the sample was simulated from -- never of the
        // AOD chain, never of "the sample's own ami_info/" (the 2026-09-16 version of this block
        // preferred a copy inside the sample dir, which for the r17864 overlay held the AOD chain's
        // numbers; reverted 2026-09-17, user ruling). PythiaEvgen is derived from the SAME switch
        // as the input directory and the isospin treatment (FullSimSampleType.h), so the three can
        // never disagree. `ami_info_dir_override` remains a diagnostic escape hatch only.
        ami_evgen = FullSimSampleEvgen(fullsim_sample_type, isTestSample, overlay_pbpb_year);
        if (ami_info_dir_override.empty()) ami_info_dir_override = PythiaEvgenAmiDir(ami_evgen);
        if (expected_ami_dsids.empty())    expected_ami_dsids    = PythiaEvgenDsids(ami_evgen);
        std::cout << "PythiaAlgCoreT: fullsim sample = " << (isTestSample ? "TEST" : "FULL")
                  << ", input_dir=" << fullsim_input_dir
                  << ", evgen=" << PythiaEvgenName(ami_evgen)
                  << ", ami_dir=" << ami_info_dir_override << std::endl;
        const std::string label = FullSimSampleLabel(fullsim_sample_type, overlay_pbpb_year);
        outfile_name     = "muon_pairs_pythia_fullsim_" + label;
        outhistfile_name = "hists_pythia_ntuple_processing_fullsim_" + label;
        nevents.resize(nKinRanges, 0);
        nevents_accum.resize(nKinRanges, 0);
        njobs_accum.resize(nKinRanges, 0);
        njobs.resize(nKinRanges, 0);
        nentries_per_kin.resize(nKinRanges, 0);
        return;
    }

    if (getIsPrivate()) {
        py_dir = "/usatlas/u/yuhanguo/usatlasdata/pythia_private_sample/";
        nKinRanges = 5;
        kin_dirs = {"k0/", "k1/", "k2/", "k3/", "k4/"};
        kinRanges = {5.f, 10.f, 25.f, 60.f, 120.f, 3200.f};
        nevents_per_file = {10, 100, 5000, 20000, 20000};
        njobs_all_files_combined = {11991, 4500, 500, 125, 125};
    } else {
        const std::string ecom_str = (std::abs(self().E_COM - 5.36) < 0.01) ? "5p36TeV" : "5p02TeV";
        const std::string ecom_subdir = (std::abs(self().E_COM - 5.36) < 0.01) ? "pythia_5p36TeV" : "pythia_5TeV";
        const std::string pythia_local_dir = "/usatlas/u/yuhanguo/dcachearea/pythia_truth_full_sample/";
        const std::string pythia_pnfs_dir = "/pnfs/usatlas.bnl.gov/users/yuhanguo/pythia_truth_full_sample/";
        py_dir = (getUseLocal() ? pythia_local_dir : pythia_pnfs_dir) + ecom_subdir + "/";
        nKinRanges = 6;
        kin_dirs = {"k0/", "k1/", "k2/", "k3/", "k4/", "k5/"};
        kinRanges = {8.f, 14.f, 24.f, 40.f, 70.f, 125.f, 300.f};
        if (IsTruthExternalInput() && !truth_external_kin_edges.empty()) {
            // External production with its own pT-hat slicing (labels/bookkeeping only).
            if (truth_external_kin_edges.size() < 2
                || !std::is_sorted(truth_external_kin_edges.begin(), truth_external_kin_edges.end(),
                                   std::less_equal<float>()))
                throw std::runtime_error("PythiaAlgCoreT: truth_external_kin_edges must hold >= 2 strictly "
                    "increasing pT-hat edges.");
            kinRanges  = truth_external_kin_edges;
            nKinRanges = static_cast<int>(kinRanges.size()) - 1;
            kin_dirs.clear();
        }
        nevents_per_file.resize(nKinRanges, 0);
        njobs_all_files_combined.resize(nKinRanges, 0);
        SetKnBatch(batch_num);
        std::cout << "PythiaAlgCoreT: kn_batch=" << kn_batch << ", low=" << kinRanges[kn_batch] << ", high=" << kinRanges[kn_batch + 1] << std::endl;
        if (kn_batch < 0 || kn_batch >= nKinRanges)
            throw std::runtime_error("PythiaAlgCoreT (non-private): kn_batch=" + std::to_string(kn_batch)
                + " (from constructor batch_num=" + std::to_string(batch_num)
                + ") is out of range [0," + std::to_string(nKinRanges) + ").");

        if (getUseLocal()) {
            // Local mode reads from dcachearea (all kn, both 5.02 and 5.36 TeV)
        }

        std::cout << "PythiaAlgCoreT: useLocal=" << getUseLocal() << ", input_dir=" << py_dir << std::endl;
        outfile_name     = "muon_pairs_pythia_" + ecom_str + "_kn" + std::to_string(kn_batch);
        outhistfile_name = "hists_pythia_ntuple_processing_" + ecom_str + "_kn" + std::to_string(kn_batch);

        if (IsTruthExternalInput()) {
            // Distinct names + directory: never the nominal truth outputs. py_dir is only used
            // downstream for the ancestry-tracing diagnostic files (PythiaTruthExtras::
            // InitOutputExtra), which must not overwrite the nominal crossx_summary_pythia.txt.
            const std::string tag = "truth_" + truth_output_label + "_kn" + std::to_string(kn_batch)
                + (truth_muon_fiducial_target ? "_muon_fid_target" : "");
            outfile_name     = "muon_pairs_pythia_" + tag;
            outhistfile_name = "hists_pythia_ntuple_processing_" + tag;
            py_dir = truth_output_dir_override;
            if (py_dir.back() != '/') py_dir += "/";
            batch_suffix = "_" + tag;
            gSystem->mkdir((py_dir + "ancestor_tracing_output_diagnostic_files").c_str(), true);
            std::cout << "PythiaAlgCoreT: EXTERNAL truth input ("
                      << (truth_raw_counts ? std::string("raw counts, weight=1, no AMI")
                                           : "weight = sigma*eps_filt/N_processed = " + std::to_string(truth_external_sigma_eff_nb)
                                             + " nb / N, source: " + truth_external_weight_source)
                      << (truth_muon_fiducial_target ? ", TARGET muon fiducial |eta|<2.5, no pT cut" : "")
                      << "): '" << truth_input_override << "' -> " << py_dir << outfile_name << "*" << std::endl;
        }
    }
    nevents.resize(nKinRanges, 0);
    nevents_accum.resize(nKinRanges, 0);
    njobs_accum.resize(nKinRanges, 0);
    njobs.resize(nKinRanges, 0);
    nentries_per_kin.resize(nKinRanges, 0);
}

// ---------------------------------------------------------------------------
// SetInputOutputFilesFromBatch  (private only)
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::SetInputOutputFilesFromBatch_PythiaCore() {
    if (!getIsPrivate()) return;

    switch (batch_num) {
    case 1:
        new_run = false;
        batch_suffix = "_allto0318";
        outfile_name = "muon_pairs_pythia_allto0318";
        outhistfile_name = "hists_pythia_ntuple_processing_allto0318";
        job_dirs = {"0317_all_k/", "0318_all_k/", "0318_k0/"};
        kn_in_job = {{true,true,true,true,true},{true,true,true,true,true},{true,false,false,false,false}};
        nfiles_factor = {{20,10,4,1,1},{20,10,4,1,1},{40,0,0,0,0}};
        break;

    case 2:
        new_run = true;
        batch_suffix = "_after0322";
        outfile_name = "muon_pairs_pythia_after0322";
        outhistfile_name = "hists_pythia_ntuple_processing_after0322";
        job_dirs = {"0322_k0_k1/","0323_k0_k1/","0325_all_k/","0401_all_k/","0429_all_k/"};
        kn_in_job = {{true,true,false,false,false},{true,true,false,false,false},
                     {true,true,true,true,true},{true,true,true,true,true},{true,true,true,true,true}};
        nfiles_factor = {{80,20,0,0,0},{80,20,0,0,0},
                         {80,40,4,1,1},{80,40,4,1,1},{80,40,4,1,1}};
        break;

    default:
        std::cerr << "ERROR: batch_num must be 1 or 2 for private sample!" << std::endl;
        throw std::exception();
    }
}

// ---------------------------------------------------------------------------
// InputSanityCheck
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InputSanityCheck_PythiaCore() {
    if (!getIsPrivate()) return;

    if (job_dirs.size() != kn_in_job.size() || job_dirs.size() != nfiles_factor.size()) {
        std::cout << "job_dirs, kn_in_job and nfiles_factor must have the same length!" << std::endl;
        throw std::exception();
    }
    for (auto& v : kn_in_job) {
        if ((int)v.size() != nKinRanges) {
            std::cout << "Each vector in kn_in_job must have length " << nKinRanges << "!" << std::endl;
            throw std::exception();
        }
    }
    for (auto& v : nfiles_factor) {
        if ((int)v.size() != nKinRanges) {
            std::cout << "Each vector in nfiles_factor must have length " << nKinRanges << "!" << std::endl;
            throw std::exception();
        }
    }
}

// ---------------------------------------------------------------------------
// InitInputPrivate
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitInputPrivate_PythiaCore() {
    evChain = new TChain("PyTree", "PyTree");
    metaChain = new TChain("meta_tree", "meta_tree");
    evChain->SetMakeClass(1);
    metaChain->SetMakeClass(1);

    for (int ikin = 0; ikin < nKinRanges; ikin++) {
        std::cout << "Loading kin range " << ikin << " into TChains." << std::endl;
        clock_t t0 = clock();

        for (int jjob = 0; jjob < (int)job_dirs.size(); jjob++) {
            if (!kn_in_job.at(jjob).at(ikin)) continue;

            for (int kbeam = 0; kbeam < nBeamTypes; kbeam++) {
                std::string job_path = py_dir + job_dirs.at(jjob) + kin_dirs.at(ikin) + beam_dirs.at(kbeam);
                if (kbeam < 0 || kbeam >= 4) throw std::out_of_range("InitInputPrivate: kbeam out of range for nfiles_base");
                int nfiles = nfiles_base[kbeam] * nfiles_factor.at(jjob).at(ikin);
                njobs.at(ikin) += nfiles;
                nevents.at(ikin) += nfiles * nevents_per_file.at(ikin);

                for (int lfile = 1; lfile <= nfiles; lfile++) {
                    std::string fpath = job_path + "pytree_" + std::to_string(lfile) + ".root";
                    std::ifstream infile(fpath.c_str());
                    if (!infile.good()) {
                        std::cout << "Warning: file not found: " << fpath << ". Skip." << std::endl;
                        njobs.at(ikin) -= 1;
                        nevents.at(ikin) -= nevents_per_file.at(ikin);
                        continue;
                    }
                    evChain->Add((fpath + "?#PyTree").c_str());
                    metaChain->Add((fpath + "?#meta_tree").c_str());
                }
            }
        }

        double dt = static_cast<double>(clock() - t0) / CLOCKS_PER_SEC;
        std::cout << "Kin range " << ikin << " loaded in " << dt << " s." << std::endl;
        std::cout << "#events in k" << ikin << ": " << nevents[ikin]
                  << ", #jobs: " << njobs[ikin] << std::endl;

        nevents_accum.at(ikin) = (ikin == 0) ? nevents.at(ikin) : nevents_accum.at(ikin-1) + nevents.at(ikin);
        njobs_accum.at(ikin)   = (ikin == 0) ? njobs.at(ikin)   : njobs_accum.at(ikin-1)   + njobs.at(ikin);
    }

    // Update nentries_per_kin from nevents
    for (int i = 0; i < nKinRanges; i++) nentries_per_kin.at(i) = nevents.at(i);

    // Meta-chain branch addresses
    metaChain->SetBranchStatus("*", 0);
    metaChain->SetBranchStatus("efficiency", 1);
    metaChain->SetBranchAddress("efficiency", &efficiency);
    if (new_run) {
        metaChain->SetBranchStatus("eventWeight", 1);
        metaChain->SetBranchAddress("eventWeight", &ev_weight);
    } else {
        metaChain->SetBranchStatus("totalSigma", 1);
        metaChain->SetBranchAddress("totalSigma", &ev_weight);
    }

    // Event-chain branch addresses (core branches)
    evChain->SetBranchStatus("*", 0);
    evChain->SetBranchStatus("QHard",  1); evChain->SetBranchAddress("QHard",  &QHard);
    evChain->SetBranchStatus("pTHat",  1); evChain->SetBranchAddress("pTHat",  &pTHat);
    evChain->SetBranchStatus("mHat",   1); evChain->SetBranchAddress("mHat",   &mHat);

    evChain->SetBranchStatus("truth_mupair_pt1",  1); evChain->SetBranchAddress("truth_mupair_pt1",  &truth_mupair_pt1);
    evChain->SetBranchStatus("truth_mupair_eta1", 1); evChain->SetBranchAddress("truth_mupair_eta1", &truth_mupair_eta1);
    evChain->SetBranchStatus("truth_mupair_phi1", 1); evChain->SetBranchAddress("truth_mupair_phi1", &truth_mupair_phi1);
    evChain->SetBranchStatus("truth_mupair_ch1",  1); evChain->SetBranchAddress("truth_mupair_ch1",  &truth_mupair_ch1);
    evChain->SetBranchStatus("truth_mupair_bar1", 1); evChain->SetBranchAddress("truth_mupair_bar1", &truth_mupair_bar1);

    evChain->SetBranchStatus("truth_mupair_pt2",  1); evChain->SetBranchAddress("truth_mupair_pt2",  &truth_mupair_pt2);
    evChain->SetBranchStatus("truth_mupair_eta2", 1); evChain->SetBranchAddress("truth_mupair_eta2", &truth_mupair_eta2);
    evChain->SetBranchStatus("truth_mupair_phi2", 1); evChain->SetBranchAddress("truth_mupair_phi2", &truth_mupair_phi2);
    evChain->SetBranchStatus("truth_mupair_ch2",  1); evChain->SetBranchAddress("truth_mupair_ch2",  &truth_mupair_ch2);
    evChain->SetBranchStatus("truth_mupair_bar2", 1); evChain->SetBranchAddress("truth_mupair_bar2", &truth_mupair_bar2);
}

// ---------------------------------------------------------------------------
// InitInputCentrProd
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitInputCentrProd_PythiaCore() {
    // External truth-only input (opt-in): its own loader, NO AMI read (weight = 1).
    if (IsTruthExternalInput()) { InitInputTruthExternal_PythiaCore(); return; }

    // kn_batch already validated in InitParams_PythiaCore; only load that one range.
    const std::vector<std::string> beam_names = {"pp", "pn", "np", "nn"};

    evChains_kn_beam.resize(nKinRanges);
    nentries_kn_beam.resize(nKinRanges);
    nentries_kn_sum.assign(nKinRanges, 0);
    ami_weight_kn_beam.resize(nKinRanges);

    // Initialise all rows to null/zero; populate only kn_batch
    for (int i = 0; i < nKinRanges; i++) {
        evChains_kn_beam.at(i).assign(nBeamTypes, nullptr);
        nentries_kn_beam.at(i).assign(nBeamTypes, 0);
        ami_weight_kn_beam.at(i).assign(nBeamTypes, 0.);
    }

    std::string ecom_input_tag;
    std::string ami_campaign_tag;
    std::string ami_ecom_tag;
    if (std::abs(self().E_COM - 5.36) < 0.01) {
        ecom_input_tag = "5p36TeV";
        ami_campaign_tag = "mc23";
        ami_ecom_tag = "5p36TeV";
    } else if (std::abs(self().E_COM - 5.02) < 0.01) {
        ecom_input_tag = "5TeV";
        ami_campaign_tag = "mc15";
        ami_ecom_tag = "5TeV";
    } else {
        throw std::runtime_error("InitInputCentrProd: E_COM must be 5.02 or 5.36 TeV.");
    }

    int ikin   = kn_batch;
    int kin_lo = static_cast<int>(kinRanges.at(ikin));
    int kin_hi = static_cast<int>(kinRanges.at(ikin + 1));

    for (int ibeam = 0; ibeam < nBeamTypes; ibeam++) {
        if (only_pp_isospin && ibeam != 0) continue;
        TChain* ch = new TChain("HeavyIonD3PD", "HeavyIonD3PD");
        std::string in_dir = py_dir;
        if (!truth_centrprod_input_dir_override.empty()) {
            in_dir = truth_centrprod_input_dir_override;
            if (in_dir.back() != '/') in_dir += "/";
            // set after construction (run script); InitParams' input_dir print (before this) still shows /pnfs
            std::cout << "InitInputCentrProd: LOCAL COPY input override, beam " << beam_names.at(ibeam)
                      << ": " << in_dir << std::endl;
        }
        std::string path = in_dir + "pythia_" + ecom_input_tag + "_" + beam_names.at(ibeam)
            + "_hQCD_DiMu_pTH" + std::to_string(kin_lo) + "_" + std::to_string(kin_hi) + ".TRUTH0.NTUP.root";
        std::ifstream f(path);
        if (!f.good() && !truth_centrprod_input_dir_override.empty())
            throw std::runtime_error("InitInputCentrProd: truth_centrprod_input_dir_override is set but "
                                     "the local copy is missing: " + path);
        if (!f.good()) {
            std::cerr << "InitInputCentrProd: WARNING - missing file (skipping): " << path << std::endl;
            delete ch;
            continue;
        }
        f.close();

        int add_ret = ch->Add(path.c_str());
        if (add_ret <= 0) {
            std::cerr << "InitInputCentrProd: WARNING - failed to add nominal file: " << path << std::endl;
            delete ch;
            continue;
        }

        ch->SetMakeClass(1);
        Long64_t nent = ch->GetEntries();
        evChains_kn_beam.at(ikin).at(ibeam) = ch;
        nentries_kn_beam.at(ikin).at(ibeam) = nent;
        nentries_kn_sum.at(ikin) += nent;
    }
    std::cout << "CentrProd kn" << ikin << " (" << kin_lo << "-" << kin_hi << " GeV): "
              << nentries_kn_sum.at(ikin) << " total entries" << std::endl;

    // AMI weights for kn_batch only. The 5.36 TeV truth-only sample IS the nPDF evgen (e8599,
    // 802758-802781, 4 isospins, nuclear PDF), so its weights are PythiaEvgen::nPDF -- read from
    // the evgen's own ami_info_nPDF/ (FullSimSampleType.h), never from py_dir (the LGD symlink
    // farm carries no AMI files). The 5.02 TeV mc15 sample keeps its own ami_info/.
    const bool is_5p36 = (ami_ecom_tag == "5p36TeV");
    for (int ibeam = 0; ibeam < nBeamTypes; ibeam++) {
        if (!evChains_kn_beam.at(ikin).at(ibeam)) continue;
        const std::string ami_path = is_5p36
            ? PythiaEvgenAmiDir(PythiaEvgen::nPDF) + PythiaEvgenAmiFileName(PythiaEvgen::nPDF, beam_names.at(ibeam), kin_lo, kin_hi)
            : "/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/pythia_" + ami_ecom_tag + "/ami_info/"
              + "ami_info_" + ami_campaign_tag + "_" + ami_ecom_tag + "_Py8EG_A14_" + beam_names.at(ibeam)
              + "_hQCD_DiMu_pTH" + std::to_string(kin_lo) + "_" + std::to_string(kin_hi) + ".txt";
        std::ifstream ami(ami_path);
        if (!ami.good()) {
            // Fatal, not a warning: a skipped AMI file left ami_weight = 0 for that beam, i.e. a
            // silently zero-weighted isospin component (docs/ami_weights.md).
            throw std::runtime_error("InitInputCentrProd: missing AMI file: " + ami_path);
        }
        double crossSection = 0., genFiltEff = 0.;
        int datasetNumber = -1;
        std::string line;
        while (std::getline(ami, line)) {
            if (line.find("crossSection") != std::string::npos) {
                size_t c = line.find(':');
                if (c != std::string::npos) { std::istringstream(line.substr(c+1)) >> crossSection; break; }
            }
        }
        ami.close(); ami.open(ami_path);
        while (std::getline(ami, line)) {
            if (line.find("genFiltEff") != std::string::npos) {
                size_t c = line.find(':');
                if (c != std::string::npos) { std::istringstream(line.substr(c+1)) >> genFiltEff; break; }
            }
        }
        ami.close(); ami.open(ami_path);
        while (std::getline(ami, line)) {
            if (line.find("datasetNumber") != std::string::npos) {
                size_t c = line.find(':');
                if (c != std::string::npos) { std::istringstream(line.substr(c+1)) >> datasetNumber; break; }
            }
        }
        ami.close();
        if (is_5p36) {
            const std::vector<int> dsids = PythiaEvgenDsids(PythiaEvgen::nPDF);
            if (std::find(dsids.begin(), dsids.end(), datasetNumber) == dsids.end())
                throw std::runtime_error("InitInputCentrProd: AMI PROVENANCE MISMATCH: " + ami_path
                    + " has datasetNumber=" + std::to_string(datasetNumber) + ", not an nPDF evgen DSID (802758-802781)");
        }
        std::cout << "  AMI " << beam_names.at(ibeam) << " pTH" << kin_lo << "_" << kin_hi << ": DSID=" << datasetNumber
                  << " crossSection=" << crossSection << " nb, genFiltEff=" << genFiltEff
                  << " -> ami_weight=" << crossSection * genFiltEff << " nb (" << ami_path << ")" << std::endl;
        ami_weight_kn_beam.at(ikin).at(ibeam) = crossSection * genFiltEff;
    }

    nominal_beam_ratio["pp"] = 4./25.;
    nominal_beam_ratio["pn"] = 6./25.;
    nominal_beam_ratio["np"] = 6./25.;
    nominal_beam_ratio["nn"] = 9./25.;

    // Bind branches on the loaded chains
    for (int ibeam = 0; ibeam < nBeamTypes; ibeam++)
        if (evChains_kn_beam.at(ikin).at(ibeam))
            BindTruthPairBranches_PythiaCore(evChains_kn_beam.at(ikin).at(ibeam));
}

// Non-private truth-pair branch binding -- shared by the nominal central-production loader and
// the external truth-input loader, so both read the SAME branches into the SAME members.
template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::BindTruthPairBranches_PythiaCore(TChain* ch) {
    ch->SetBranchStatus("*", 0);
    ch->SetBranchStatus("Q",   1); ch->SetBranchAddress("Q",   &Q_float);

    ch->SetBranchStatus("truth_mupair_pt1",  1); ch->SetBranchAddress("truth_mupair_pt1",  &truth_mupair_pt1_f);
    ch->SetBranchStatus("truth_mupair_eta1", 1); ch->SetBranchAddress("truth_mupair_eta1", &truth_mupair_eta1_f);
    ch->SetBranchStatus("truth_mupair_phi1", 1); ch->SetBranchAddress("truth_mupair_phi1", &truth_mupair_phi1_f);
    ch->SetBranchStatus("truth_mupair_ch1",  1); ch->SetBranchAddress("truth_mupair_ch1",  &truth_mupair_ch1);
    ch->SetBranchStatus("truth_mupair_bar1", 1); ch->SetBranchAddress("truth_mupair_bar1", &truth_mupair_bar1);

    ch->SetBranchStatus("truth_mupair_pt2",  1); ch->SetBranchAddress("truth_mupair_pt2",  &truth_mupair_pt2_f);
    ch->SetBranchStatus("truth_mupair_eta2", 1); ch->SetBranchAddress("truth_mupair_eta2", &truth_mupair_eta2_f);
    ch->SetBranchStatus("truth_mupair_phi2", 1); ch->SetBranchAddress("truth_mupair_phi2", &truth_mupair_phi2_f);
    ch->SetBranchStatus("truth_mupair_ch2",  1); ch->SetBranchAddress("truth_mupair_ch2",  &truth_mupair_ch2);
    ch->SetBranchStatus("truth_mupair_bar2", 1); ch->SetBranchAddress("truth_mupair_bar2", &truth_mupair_bar2);
}

// ---------------------------------------------------------------------------
// InitInputTruthExternal  (truth_input_override mode; see PythiaAlgCoreT.h)
// ---------------------------------------------------------------------------
// Chains the user-given TRUTH0 NTUP file(s) of ONE pT-hat slice (kn_batch) into the pp slot
// (beam 0). NO AMI read and NO DSID guard: the weight is exactly 1 (truth_raw_counts) or the
// production's OWN sigma*eps_filt / N (truth_external_sigma_eff_nb) -- one of the two, enforced in
// InitParams. Everything downstream (branch binding, pair loop, PassCuts, ancestry tracing,
// output trees) is the nominal code.
template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitInputTruthExternal_PythiaCore() {
    evChains_kn_beam.resize(nKinRanges);
    nentries_kn_beam.resize(nKinRanges);
    nentries_kn_sum.assign(nKinRanges, 0);
    ami_weight_kn_beam.resize(nKinRanges);
    for (int i = 0; i < nKinRanges; i++) {
        evChains_kn_beam.at(i).assign(nBeamTypes, nullptr);
        nentries_kn_beam.at(i).assign(nBeamTypes, 0);
        ami_weight_kn_beam.at(i).assign(nBeamTypes, 0.);   // unused in this mode (weight set in ProcessDataHook)
    }

    const int ikin = kn_batch;
    TChain* ch = new TChain("HeavyIonD3PD", "HeavyIonD3PD");
    std::string spec = truth_input_override;
    std::replace(spec.begin(), spec.end(), ',', ' ');
    std::istringstream iss(spec);
    std::string tok;
    int nfiles = 0;
    while (iss >> tok) {
        // TChain::Add does not open a literal (non-glob) file, so a missing one would be dropped
        // later with only an Error() print -> check it here. Globs are checked by the match count.
        const bool is_glob = tok.find_first_of("*?[") != std::string::npos;
        if (!is_glob && tok.find("://") == std::string::npos && gSystem->AccessPathName(tok.c_str())) {
            delete ch;
            throw std::runtime_error("InitInputTruthExternal: input file does not exist: " + tok);
        }
        const int n = ch->Add(tok.c_str());   // TChain::Add expands a glob in the file name
        if (n <= 0) {
            delete ch;
            throw std::runtime_error("InitInputTruthExternal: no file matched '" + tok + "'");
        }
        nfiles += n;
    }
    if (nfiles == 0) { delete ch; throw std::runtime_error("InitInputTruthExternal: empty truth_input_override"); }

    ch->SetMakeClass(1);
    const Long64_t nent = ch->GetEntries();
    if (nent <= 0) {
        delete ch;
        throw std::runtime_error("InitInputTruthExternal: 0 entries in '" + truth_input_override
            + "' (tree HeavyIonD3PD missing or unreadable)");
    }
    evChains_kn_beam.at(ikin).at(0) = ch;
    nentries_kn_beam.at(ikin).at(0) = nent;
    nentries_kn_sum.at(ikin)        = nent;
    std::cout << "InitInputTruthExternal: kn" << ikin << " ("
              << static_cast<int>(kinRanges.at(ikin)) << "-" << static_cast<int>(kinRanges.at(ikin + 1))
              << " GeV): " << nent << " entries from " << nfiles << " file(s); "
              << (truth_raw_counts ? std::string("weight = 1 (raw counts, no AMI)")
                                   : "weight = " + std::to_string(truth_external_sigma_eff_nb) + " nb / N_processed (own log.generate, no AMI)")
              << std::endl;

    // Key must exist for ProcessDataHook's .at(); the value is NOT used in the external mode.
    nominal_beam_ratio["pp"] = 1.;
    nominal_beam_ratio["pn"] = 0.;
    nominal_beam_ratio["np"] = 0.;
    nominal_beam_ratio["nn"] = 0.;

    BindTruthPairBranches_PythiaCore(ch);
}

// ---------------------------------------------------------------------------
// InitInputFullsim_PythiaCore
// ---------------------------------------------------------------------------

// Overlay FULL production: the datasets the skim bookkeeping has farmed AND verified
// (hijing_overlay_pbpb24_full_sample_skim.md, `overlay_full_bookkeeping.py lgd`): one line per merge tid,
//   "<ntup base>.NTUP.root | <DID> -> LGD symlink farm <ntup base>.NTUP.partAA-BB | <date> | <N> entries[ !!! MISMATCH]".
// Returns ntup base (without ".NTUP.root") -> {number of parts, entries}. A MISMATCH line is fatal:
// the bookkeeping must resolve it before anything reads the dataset.
struct OverlayFarmRecord { int nparts; long long entries; };
inline std::map<std::string, OverlayFarmRecord> ReadOverlayMergingRecord(const std::string& dir, const std::string& fname) {
    std::map<std::string, OverlayFarmRecord> rec;
    if (fname.empty() || fname.find('/') != std::string::npos)
        throw std::runtime_error("ReadOverlayMergingRecord: record must be a basename inside the sample dir, got '" + fname + "'");
    std::ifstream in(dir + fname);
    if (!in.good()) throw std::runtime_error("ReadOverlayMergingRecord: cannot open " + dir + fname);
    std::string line;
    while (std::getline(in, line)) {
        if (line.find_first_not_of(" \t") == std::string::npos) continue;
        if (line.find("MISMATCH") != std::string::npos)
            throw std::runtime_error("ReadOverlayMergingRecord: MISMATCH line in merging-record.txt: " + line);
        const size_t e = line.find(".NTUP.root");
        const size_t pp = line.find(".NTUP.part");
        const size_t ne = line.rfind(" entries");
        if (e == std::string::npos || pp == std::string::npos || ne == std::string::npos)
            throw std::runtime_error("ReadOverlayMergingRecord: unparsable line: " + line);
        const std::string base = line.substr(0, e);
        int a = 0, b = 0;
        if (std::sscanf(line.c_str() + pp, ".NTUP.part%d-%d", &a, &b) != 2 || a != 1 || b < 1)
            throw std::runtime_error("ReadOverlayMergingRecord: bad part range in: " + line);
        const size_t bar = line.rfind('|', ne);
        const long long n = std::stoll(line.substr(bar + 1, ne - bar - 1));
        if (rec.count(base)) throw std::runtime_error("ReadOverlayMergingRecord: duplicate record for " + base);
        rec[base] = {b, n};
    }
    return rec;
}

// Open a ROOT file with retries (2026-12-16, hijing_overlay_full_rerun_20261215.md): the BNL LGD xrootd door returns transient
// "[3012] Internal timeout" errors on ~0.3 % of opens under load, and persistently for single files (tid53927513 part02 refused by the
// door for hours while readable over the /pnfs NFS mount). A failed open would otherwise throw (record check) and kill the job.
// After the xrootd attempts, a root://<door>//pnfs/... URL falls back to the /pnfs NFS path of the SAME file; `used_path` returns the
// path that opened (the chain must Add that one). Physics-neutral: the same file is read, or the caller throws.
inline TFile* OpenRootFileWithRetry(const std::string& path, std::string* used_path = nullptr, int attempts = 4) {
    std::vector<std::string> cands(attempts, path);
    const size_t pn = path.find("//pnfs/");
    if (path.rfind("root://", 0) == 0 && pn != std::string::npos) { cands.push_back(path.substr(pn + 1)); cands.push_back(path.substr(pn + 1)); }
    for (size_t i = 0; i < cands.size(); ++i) {
        TFile* f = TFile::Open(cands[i].c_str(), "READ");
        if (f && !f->IsZombie()) {
            if (cands[i] != path) std::cout << "OpenRootFileWithRetry: xrootd door refused, opened over NFS: " << cands[i] << std::endl;
            if (used_path) *used_path = cands[i];
            return f;
        }
        delete f;
        std::cout << "OpenRootFileWithRetry: attempt " << (i + 1) << "/" << cands.size() << " failed for " << cands[i] << std::endl;
        if (i + 1 < cands.size()) gSystem->Sleep(15000 * (i % attempts + 1));
    }
    return nullptr;
}

// Entries of the chained files (chain order, `off` = TChain tree offsets) that repeat a Pythia event of an EARLIER entry.
// All files belong to one (beam, pT-hat slice), where eventNumber identifies the EVNT event; a repeat is accepted only if
// the two leading-in-list truth muons also agree in pT within 1e-3 (the copies differ by <~ 1e-4 in pT in a few events).
// Same eventNumber with other muons = another event: kept, and reported.
inline std::vector<std::pair<Long64_t, Long64_t>> FindPythiaDuplicates(const std::vector<std::string>& files, const Long64_t* off,
                                                                        Long64_t& n_same_number_other_event) {
    std::vector<std::pair<Long64_t, Long64_t>> dup;   // (chain entry, eventNumber)
    struct Seen { std::array<float, 2> mu; std::string tid; };
    std::unordered_map<Long64_t, std::vector<Seen>> seen;
    auto tid_of = [](const std::string& p) { const size_t i = p.rfind(".tid"); return i == std::string::npos ? p : p.substr(i + 4, p.find('.', i + 4) - i - 4); };
    n_same_number_other_event = 0;
    for (size_t k = 0; k < files.size(); ++k) {
        std::unique_ptr<TFile> f(OpenRootFileWithRetry(files[k]));
        if (!f || f->IsZombie()) throw std::runtime_error("FindPythiaDuplicates: cannot open " + files[k]);
        TTree* t = dynamic_cast<TTree*>(f->Get("HeavyIonD3PD"));
        if (!t || t->GetEntries() != off[k + 1] - off[k]) throw std::runtime_error("FindPythiaDuplicates: entries differ from the chain: " + files[k]);
        const std::string tid = tid_of(files[k]);
        std::vector<float>* mu_pt = nullptr;
        t->SetBranchStatus("*", 0);
        t->SetBranchStatus("eventNumber", 1);
        t->SetBranchStatus("truth_muon_pt", 1);
        t->SetBranchAddress("truth_muon_pt", &mu_pt);
        TLeaf* en = t->GetLeaf("eventNumber");
        if (!en) throw std::runtime_error("FindPythiaDuplicates: no eventNumber in " + files[k]);
        for (Long64_t i = 0; i < t->GetEntries(); ++i) {
            if (t->GetEntry(i) <= 0) throw std::runtime_error("FindPythiaDuplicates: read error in " + files[k]);
            if (mu_pt->size() < 2) throw std::runtime_error("FindPythiaDuplicates: < 2 truth muons in " + files[k]);
            const Long64_t num = static_cast<Long64_t>(en->GetValue());
            const std::array<float, 2> mu = {mu_pt->at(0), mu_pt->at(1)};
            auto& v = seen[num];
            bool same = false;
            for (const auto& s : v) {
                // raw-NTUP readers skip by (merge tid, eventNumber): it must be unique within a dataset
                if (s.tid == tid) throw std::runtime_error("FindPythiaDuplicates: eventNumber " + std::to_string(num) + " twice in one dataset: " + files[k]);
                same |= std::fabs(s.mu[0] - mu[0]) <= 1e-3 * s.mu[0] && std::fabs(s.mu[1] - mu[1]) <= 1e-3 * s.mu[1];
            }
            if (same) { dup.push_back({off[k] + i, num}); continue; }
            if (!v.empty()) ++n_same_number_other_event;
            v.push_back({mu, tid});
        }
        t->ResetBranchAddresses();
        delete mu_pt;
    }
    return dup;
}

// Entries of one pp24 FULL sample as verified by the farm bookkeeping: last line of <dir>/merging-record.txt
// starting with `ntup_pattern` ("<pattern> | RSE | date | N entries ..."). -1 = not recorded.
inline Long64_t PP24FullRecordedEntries(const std::string& dir, const std::string& ntup_pattern) {
    std::ifstream f(dir + "merging-record.txt");
    std::string line; Long64_t n = -1;
    while (std::getline(f, line)) {
        if (line.rfind(ntup_pattern + " |", 0) != 0) continue;
        const size_t p = line.rfind("| ");
        std::istringstream(line.substr(p + 2)) >> n;
    }
    return n;
}

// sigma * genFiltEff [nb] of an additional pp24 sample from its OWN AMI file; DSID and e-tag are checked.
inline double ReadPP24AdditionalAmi(const PP24AdditionalSample& s) {
    const std::string path = PP24AdditionalAmiDir() + s.AmiFileName();
    std::ifstream ami(path);
    if (!ami.good()) throw std::runtime_error("PP24AdditionalSamples: missing AMI file " + path);
    double sigma = 0., eff = 0.; int dsid = -1; std::string etag, line;
    while (std::getline(ami, line)) {
        const size_t c = line.find(':');
        if (c == std::string::npos) continue;
        std::string key; std::istringstream(line.substr(0, c)) >> key;
        std::istringstream val(line.substr(c + 1));
        if      (key == "crossSection")  val >> sigma;
        else if (key == "genFiltEff")    val >> eff;
        else if (key == "datasetNumber") val >> dsid;
        else if (key == "version")       val >> etag;
    }
    if (dsid != s.dsid || etag != PP24AdditionalEvgenTag() || !(sigma > 0.) || !(eff > 0.))
        throw std::runtime_error("PP24AdditionalSamples: AMI PROVENANCE MISMATCH in " + path + ": datasetNumber="
            + std::to_string(dsid) + " version=" + etag + ", expected " + std::to_string(s.dsid) + " " + PP24AdditionalEvgenTag());
    return sigma * eff;
}

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitInputFullsim_PythiaCore() {
    // kn_batch is unused for fullsim (all ranges processed together)
    const std::vector<std::string> beam_names = {"pp", "pn", "np", "nn"};

    evChains_kn_beam.resize(nKinRanges);
    nentries_kn_beam.resize(nKinRanges);
    nentries_kn_sum.assign(nKinRanges, 0);
    ami_weight_kn_beam.resize(nKinRanges);

    for (int i = 0; i < nKinRanges; i++) {
        evChains_kn_beam[i].assign(nBeamTypes, nullptr);
        nentries_kn_beam[i].assign(nBeamTypes, 0);
        ami_weight_kn_beam[i].assign(nBeamTypes, 0.);
    }

    // ---- overlay FULL production, config-set input (see PythiaAlgCoreT.h overlay_config_set) ----
    const bool cfgset = !overlay_config_set.empty();
    std::vector<std::pair<int,int>> cfg_list;        // (iz, ib) per config-set index
    std::map<std::string, OverlayFarmRecord> farm_rec;
    if (cfgset) {
        if (fullsim_sample_type != FullSimSampleType::hijing || isTestSample || overlay_pbpb_year != 24)
            throw std::runtime_error("InitInputFullsim: overlay_config_set requires the HIJING overlay FULL "
                                     "production (hijing, isTestSample=false, overlay_pbpb_year=24)");
        cfg_list = OverlayPbPb24ConfigSet(overlay_config_set);
        farm_rec = ReadOverlayMergingRecord(fullsim_input_dir, overlay_farm_record);
        std::cout << "InitInputFullsim: config set '" << overlay_config_set << "' (" << cfg_list.size()
                  << " configs); " << overlay_farm_record << " lists " << farm_rec.size() << " farmed datasets" << std::endl;
        // Report every farmed dataset of the set's configs that is NOT in the record (excluded: not
        // verified yet, or dropped by the bookkeeping) -- exclusion must never be silent.
        fullsim_cfgset_counts.clear();
        for (const auto& [iz, ib] : cfg_list) {
            glob_t g;
            const std::string pat = fullsim_input_dir + "*.FullSimHIJINGOverlayPbPb24." + OverlayPbPb24ConfigTag(iz, ib) + ".tid*.NTUP.part*.root";
            if (glob(pat.c_str(), 0, nullptr, &g) == 0) {
                std::set<std::string> bases;
                for (size_t k = 0; k < g.gl_pathc; ++k) {
                    std::string f = g.gl_pathv[k];
                    f = f.substr(f.rfind('/') + 1);
                    bases.insert(f.substr(0, f.find(".NTUP.part")));
                }
                globfree(&g);
                for (const auto& b : bases)
                    if (!farm_rec.count(b)) std::cout << "InitInputFullsim: EXCLUDED (on farm, not in merging-record.txt): " << b << std::endl;
            }
        }
    }
    fullsim_samples_kn.assign(nKinRanges, {});
    fullsim_file_cfg_kn_beam.assign(nKinRanges, std::vector<std::vector<int>>(nBeamTypes));
    fullsim_dropped_duplicates.clear();
    fullsim_dup_entries_kn_beam.assign(nKinRanges, std::vector<std::set<Long64_t>>(nBeamTypes));
    fullsim_file_wz_kn_beam.assign(nKinRanges, std::vector<std::vector<double>>(nBeamTypes));
    fullsim_file_wb_kn_beam.assign(nKinRanges, std::vector<std::vector<double>>(nBeamTypes));
    if (fullsim_only_kin >= nKinRanges)
        throw std::runtime_error("InitInputFullsim: fullsim_only_kin out of range");

    const std::string file_tag = FullSimSampleFileTag(fullsim_sample_type, overlay_pbpb_year);
    // Beam content follows the SIMULATED SYSTEM, not the file layout: pp-conditions
    // fullsim = pp collisions = the pp beam alone; the HIJING overlay = Pb+Pb = the 4
    // isospin beams.  Overridable per run for the two test samples (PythiaAlgCoreT.h).
    const bool four_beams = UseFourIsospinBeams();
    std::cout << "InitInputFullsim: " << (four_beams ? "4 isospin beams {pp,pn,np,nn}"
                                                     : "pp beam only (isospin weight 1)")
              << std::endl;

    for (int ikin = 0; ikin < nKinRanges; ikin++) {
        int kin_lo = static_cast<int>(kinRanges.at(ikin));
        int kin_hi = static_cast<int>(kinRanges.at(ikin + 1));

        if (fullsim_only_kin >= 0 && ikin != fullsim_only_kin) continue;   // other slices: no chain at all

        for (int ibeam = 0; ibeam < nBeamTypes; ibeam++) {
            if (!four_beams && ibeam != 0) continue;

            const std::string fbase = fullsim_input_dir
                + "Pythia_5p36TeV_" + beam_names.at(ibeam)
                + "_hQCD_DiMu_pTH" + std::to_string(kin_lo) + "_" + std::to_string(kin_hi)
                + "." + file_tag + ".NTUP";

            // A slice is EITHER one hadded file (the test sample, and any locally downloaded
            // slice) OR the N unmerged grid outputs of the full sample, exposed as a
            // LOCALGROUPDISK symlink farm ".NTUP.partNN.root" -- the ~280 GB full sample is
            // never hadded onto GPFS (tracking doc pythia_fullsim_pp24_full_sample_skim.md,
            // Design Decision D1).
            // The two forms are MUTUALLY EXCLUSIVE: if both are present we THROW (below)
            // rather than pick one, because a stale hadded file silently shadowing a farm
            // would give a wrong N_beam with an unchanged sigma -> wrong normalization.
            const std::string fname = fbase + ".root";
            const std::string fparts = fbase + ".part*.root";

            std::ifstream fin(fname);
            const bool have_single = !cfgset && fin.good();   // config-set mode: farm only (merge-tid names)
            fin.close();

            // Ambiguous input is never intentional: a stale local hadded file would silently
            // SHADOW a (possibly more complete) farm, and N_beam would then be wrong while
            // sigma stayed the same -> wrong normalization, no error. Refuse instead.
            if (have_single) {
                TChain probe("HeavyIonD3PD");
                if (probe.Add(fparts.c_str()) > 0)
                    throw std::runtime_error("InitInputFullsim: AMBIGUOUS input for pTH"
                        + std::to_string(kin_lo) + "_" + std::to_string(kin_hi) + " beam "
                        + beam_names.at(ibeam) + ": BOTH the hadded '" + fname
                        + "' and the multi-part '" + fparts + "' exist. Remove one -- silently "
                          "preferring either risks a wrong event count N_beam in the "
                          "cross-section weight sigma*eff/N_beam.");
            }

            TChain* ch = new TChain("HeavyIonD3PD", "HeavyIonD3PD");
            // TChain::Add expands the glob and returns the number of files matched.
            int add_ret = 0;
            if (cfgset) {
                // every RECORDED merge tid of every config of the set, parts in order; part count must match
                const std::string pre = "Pythia_5p36TeV_" + beam_names.at(ibeam) + "_hQCD_DiMu_pTH"
                    + std::to_string(kin_lo) + "_" + std::to_string(kin_hi) + ".FullSimHIJINGOverlayPbPb24.";
                for (int ic = 0; ic < (int)cfg_list.size(); ++ic) {
                    const std::string cpre = pre + OverlayPbPb24ConfigTag(cfg_list[ic].first, cfg_list[ic].second) + ".tid";
                    for (const auto& [base, r] : farm_rec) {
                        if (base.rfind(cpre, 0) != 0) continue;
                        if (OverlayPbPb24BTags().at(cfg_list[ic].second) == "b12pfm") {   // b12pfm: only the RE-MERGED regenerated 12+ (obsolete b = 0 and old-HIJING-HITS 12+ refused; skim doc R9)
                            const long long tid = std::stoll(base.substr(base.rfind(".tid") + 4));   // MERGE tid of the NTUP base name
                            if (tid < OverlayPbPb24FirstValidIp12pTid())
                                throw std::runtime_error("InitInputFullsim: " + base + " is an OBSOLETE (b = 0) or SUPERSEDED (old HIJING HITS) \"12+\" dataset (merge tid < "
                                    + std::to_string(OverlayPbPb24FirstValidIp12pTid()) + ")");
                        }
                        glob_t g;
                        const std::string pat = fullsim_input_dir + base + ".NTUP.part*.root";
                        const int gr = glob(pat.c_str(), 0, nullptr, &g);
                        const int nfound = (gr == 0) ? (int)g.gl_pathc : 0;
                        if (nfound != r.nparts) {
                            if (gr == 0) globfree(&g);
                            throw std::runtime_error("InitInputFullsim: " + base + ": merging-record lists "
                                + std::to_string(r.nparts) + " parts, farm has " + std::to_string(nfound));
                        }
                        for (size_t k = 0; k < g.gl_pathc; ++k) {
                            std::string path = g.gl_pathv[k];
                            if (fullsim_farm_via_xrootd) {
                                char buf[4096];
                                const ssize_t len = readlink(g.gl_pathv[k], buf, sizeof(buf) - 1);
                                if (len <= 0) { globfree(&g); throw std::runtime_error("fullsim_farm_via_xrootd: not a symlink: " + path); }
                                buf[len] = '\0';
                                const std::string target(buf);
                                if (target.rfind("/pnfs/", 0) != 0 && target.rfind("//pnfs/", 0) != 0) { globfree(&g); throw std::runtime_error("fullsim_farm_via_xrootd: symlink target is not /pnfs: " + target); }
                                path = "root://dcgftp.usatlas.bnl.gov:1096/" + target;
                            }
                            // entries read once here, with retries, and handed to the chain (no second open by GetEntries)
                            Long64_t nent_file = TTree::kMaxEntries;
                            {
                                std::string used = path;
                                std::unique_ptr<TFile> fe(OpenRootFileWithRetry(path, &used));
                                TTree* te = fe ? dynamic_cast<TTree*>(fe->Get("HeavyIonD3PD")) : nullptr;
                                if (!te) { globfree(&g); throw std::runtime_error("InitInputFullsim: cannot open / no HeavyIonD3PD after retries: " + path); }
                                nent_file = te->GetEntries();
                                path = used;   // the chain reads the path that opened (xrootd, or the NFS fallback)
                            }
                            const int nadd = ch->Add(path.c_str(), nent_file);
                            if (nadd != 1) { globfree(&g); throw std::runtime_error("InitInputFullsim: cannot add " + path); }
                            add_ret += nadd;
                            fullsim_file_cfg_kn_beam[ikin][ibeam].push_back(ic);
                        }
                        globfree(&g);
                    }
                }
            }
            else if (have_single) add_ret = ch->Add(fname.c_str());
            else if (!fullsim_farm_via_xrootd) add_ret = ch->Add(fparts.c_str());
            else {
                // same glob (sorted, as TChain's), each symlink resolved to its /pnfs target and read
                // through the xrootd door -- never a partial chain: any non-/pnfs target throws
                glob_t g;
                if (glob(fparts.c_str(), 0, nullptr, &g) == 0) {
                    for (size_t k = 0; k < g.gl_pathc; ++k) {
                        char buf[4096];
                        const ssize_t len = readlink(g.gl_pathv[k], buf, sizeof(buf) - 1);
                        if (len <= 0) { globfree(&g); throw std::runtime_error(std::string("fullsim_farm_via_xrootd: not a symlink: ") + g.gl_pathv[k]); }
                        buf[len] = '\0';
                        const std::string target(buf);
                        if (target.rfind("/pnfs/", 0) != 0) { globfree(&g); throw std::runtime_error("fullsim_farm_via_xrootd: symlink target is not /pnfs: " + target); }
                        add_ret += ch->Add(("root://dcgftp.usatlas.bnl.gov:1096/" + target).c_str());
                    }
                    globfree(&g);
                }
            }
            if (add_ret <= 0) {
                delete ch;
                // The pp beam is ALWAYS required. Silently dropping it would remove an entire
                // pT-hat slice from a sigma-weighted combination -- a BIAS, not just a
                // statistics loss (a partial farm is self-correcting, since N_beam is measured
                // from the files actually chained; a missing slice is not).
                // FULL overlay (config set, 4 isospin beams): a missing pn/np/nn beam breaks the 4:6:6:9 mix just as
                // silently (pbpb_overlay_full_efficiencies.md, audit A2.2) -> fatal for EVERY beam in production mode.
                if ((ibeam == 0 || cfgset) && !allow_missing_slices)
                    throw std::runtime_error("InitInputFullsim: NO input for pTH"
                        + std::to_string(kin_lo) + "_" + std::to_string(kin_hi)
                        + " beam " + beam_names.at(ibeam) + " -- looked for '" + fname + "' and '" + fparts
                        + "'. Refusing to run: a missing pT-hat slice biases the "
                          "cross-section-weighted combination. (Symlink farm unreachable?)");
                if (ibeam == 0)
                    std::cout << "InitInputFullsim: WARNING - missing pT-hat slice pTH"
                              << kin_lo << "_" << kin_hi << " beam pp, SKIPPED "
                              << "(allow_missing_slices=true; diagnostic run only -- any "
                              << "cross-section-weighted result from this run is BIASED)" << std::endl;
                else
                    std::cout << "InitInputFullsim: no input (skip): " << fparts << std::endl;
                continue;
            }
            // chained == recorded entries, for the base and every additional sample: a file that cannot be opened
            // counts as 0 entries in GetEntries(), silently changing L_i between runs
            auto check_record = [&](const std::string& pattern, Long64_t n) {
                const Long64_t rec = PP24FullRecordedEntries(fullsim_input_dir, pattern);
                if (rec == n || (rec < 0 && allow_missing_slices)) return;
                throw std::runtime_error("InitInputFullsim: " + pattern + ": chained " + std::to_string(n)
                    + " entries, merging-record.txt says " + std::to_string(rec) + " (unreadable file / proxy / stale farm?)");
            };
            if (IsPP24Full() && ibeam == 0) check_record(fparts.substr(fullsim_input_dir.size()), ch->GetEntries());
            // ---- additional samples of this slice (pp24 FULL only): chained AFTER the base files ----
            if (UseAdditionalSamples() && ibeam == 0) {
                auto& smp = fullsim_samples_kn[ikin];
                smp.push_back({"base", -1, true, false, -1., 0.});
                smp.back().n = ch->GetEntries();
                for (const auto& a : PP24AdditionalSamples()) {
                    if (a.pth_lo != kin_lo || a.pth_hi != kin_hi) continue;
                    const std::string pat = fullsim_input_dir + a.NtupPattern();
                    glob_t g;
                    const int gr = glob(pat.c_str(), 0, nullptr, &g);
                    if (gr != 0) {
                        if (!allow_missing_slices)
                            throw std::runtime_error("InitInputFullsim: additional sample " + std::to_string(a.dsid)
                                + " has no files (" + pat + "); fullsim_use_additional_samples=false for a base-only run");
                        std::cout << "InitInputFullsim: WARNING additional sample missing, skipped: " << pat << std::endl;
                        continue;
                    }
                    const Long64_t first = ch->GetEntries();
                    for (size_t k = 0; k < g.gl_pathc; ++k) {
                        std::string path = g.gl_pathv[k];
                        if (fullsim_farm_via_xrootd) {
                            char buf[4096];
                            const ssize_t len = readlink(g.gl_pathv[k], buf, sizeof(buf) - 1);
                            const std::string target(buf, len > 0 ? len : 0);
                            if (target.rfind("/pnfs/", 0) != 0) { globfree(&g); throw std::runtime_error("fullsim_farm_via_xrootd: symlink target is not /pnfs: " + path); }
                            path = "root://dcgftp.usatlas.bnl.gov:1096/" + target;
                        }
                        if (ch->Add(path.c_str()) != 1) { globfree(&g); throw std::runtime_error("InitInputFullsim: cannot add " + path); }
                        ++add_ret;
                    }
                    const int nparts = (int)g.gl_pathc;
                    globfree(&g);
                    FullsimSample s{a.filter, a.dsid, false, a.same_sign, a.pair_pt_min, ReadPP24AdditionalAmi(a)};
                    s.first = first;
                    s.n     = ch->GetEntries() - first;
                    if (s.n <= 0) throw std::runtime_error("InitInputFullsim: 0 entries in " + pat);
                    check_record(a.NtupPattern(), s.n);
                    std::cout << "  additional sample " << a.dsid << " " << a.filter << ": " << s.n << " events, " << nparts
                              << " files, sigma*eff=" << s.sigma_eff << " nb" << std::endl;
                    smp.push_back(s);
                }
            }
            ch->SetMakeClass(1);
            Long64_t nent = ch->GetEntries();
            if (cfgset) {
                // entries per file (TChain tree offsets), per config, per b group -> w_z per file
                const auto& fcfg = fullsim_file_cfg_kn_beam[ikin][ibeam];
                const Long64_t* off = ch->GetTreeOffset();
                if ((int)fcfg.size() != ch->GetNtrees() || !off)
                    throw std::runtime_error("InitInputFullsim: config-set file bookkeeping out of step with the chain");
                std::vector<long long> n_cfg(cfg_list.size(), 0);
                for (int k = 0; k < (int)fcfg.size(); ++k) n_cfg[fcfg[k]] += off[k+1] - off[k];
                // cross-check against the recorded entries, per config (sum over its merge tids)
                std::vector<long long> n_rec(cfg_list.size(), 0);
                const std::string pre = "Pythia_5p36TeV_" + beam_names.at(ibeam) + "_hQCD_DiMu_pTH"
                    + std::to_string(kin_lo) + "_" + std::to_string(kin_hi) + ".FullSimHIJINGOverlayPbPb24.";
                for (int ic = 0; ic < (int)cfg_list.size(); ++ic) {
                    const std::string cpre = pre + OverlayPbPb24ConfigTag(cfg_list[ic].first, cfg_list[ic].second) + ".tid";
                    for (const auto& [base, r] : farm_rec) if (base.rfind(cpre, 0) == 0) n_rec[ic] += r.entries;
                    if (n_rec[ic] != n_cfg[ic])
                        throw std::runtime_error("InitInputFullsim: entries of config " + OverlayPbPb24ConfigTag(cfg_list[ic].first, cfg_list[ic].second)
                            + " " + pre + ": chained " + std::to_string(n_cfg[ic]) + " != recorded " + std::to_string(n_rec[ic]));
                }
                // one copy of every Pythia event: n_cfg (-> w_z, w_b, N) counts only the kept events from here on
                {
                    std::vector<std::string> paths;
                    for (TObject* o : *ch->GetListOfFiles()) paths.push_back(o->GetTitle());
                    Long64_t n_other = 0;
                    const std::vector<Long64_t> offs(off, off + paths.size() + 1);
                    std::map<std::pair<int,int>, Long64_t> per_ds;   // (config, tid) -> dropped
                    for (const auto& [entry, num] : FindPythiaDuplicates(paths, offs.data(), n_other)) {
                        const int k = std::upper_bound(offs.begin(), offs.end(), entry) - offs.begin() - 1;
                        const size_t pt = paths[k].rfind(".tid");
                        if (pt == std::string::npos) throw std::runtime_error("InitInputFullsim: no merge tid in " + paths[k]);
                        const int tid = std::stoi(paths[k].substr(pt + 4));
                        const int ic = fcfg[k];
                        --n_cfg[ic];
                        ++per_ds[{ic, tid}];
                        // a config emptied by the drop would be counted as present in the isospin completion
                        if (n_cfg[ic] <= 0) throw std::runtime_error("InitInputFullsim: every event of a config is a duplicated Pythia event: " + paths[k]);
                        fullsim_dup_entries_kn_beam[ikin][ibeam].insert(entry);
                        fullsim_dropped_duplicates.push_back({ikin, ibeam, cfg_list[ic].first, cfg_list[ic].second, tid, entry, num});
                    }
                    for (const auto& [key, n] : per_ds)
                        std::cout << "  duplicated Pythia events dropped: " << n << " of "
                                  << OverlayPbPb24ConfigTag(cfg_list[key.first].first, cfg_list[key.first].second) << ".tid" << key.second << std::endl;
                    if (n_other > 0)
                        std::cout << "  ##### WARNING: " << n_other << " events share an eventNumber with a different Pythia event (kept) #####" << std::endl;
                }
                // w_z = f_z / (N_z / N_g), g = b interval; f renormalized over the z points present in g
                std::vector<double> wz_cfg(cfg_list.size(), 1.);
                for (int ib = 0; ib < (int)OverlayPbPb24BTags().size(); ++ib) {
                    long long Ng = 0; double fsum = 0.;
                    for (int ic = 0; ic < (int)cfg_list.size(); ++ic)
                        if (cfg_list[ic].second == ib && n_cfg[ic] > 0) { Ng += n_cfg[ic]; fsum += OverlayPbPb24VtxZFrac().at(cfg_list[ic].first); }
                    for (int ic = 0; ic < (int)cfg_list.size(); ++ic)
                        if (cfg_list[ic].second == ib && n_cfg[ic] > 0)
                            wz_cfg[ic] = (OverlayPbPb24VtxZFrac().at(cfg_list[ic].first) / fsum)
                                       / (static_cast<double>(n_cfg[ic]) / static_cast<double>(Ng));
                }
                // w_b = N(kin,beam) / (n_b * N(kin,beam,b)): uniform b weights (D1 of
                // pbpb_overlay_full_efficiencies.md). n_b = b intervals DEFINED in the set; a b interval
                // with no farmed file of this (kin, beam) is reported (its 1/n_b share is then absent).
                std::set<int> b_def;
                for (const auto& c : cfg_list) b_def.insert(c.second);
                const double n_b = static_cast<double>(b_def.size());
                std::map<int, long long> N_b;
                long long N_all = 0;
                for (int ic = 0; ic < (int)cfg_list.size(); ++ic) { N_b[cfg_list[ic].second] += n_cfg[ic]; N_all += n_cfg[ic]; }
                std::vector<double> wb_cfg(cfg_list.size(), 0.);
                for (int ic = 0; ic < (int)cfg_list.size(); ++ic)
                    if (n_cfg[ic] > 0) wb_cfg[ic] = static_cast<double>(N_all) / (n_b * static_cast<double>(N_b[cfg_list[ic].second]));
                for (int ib : b_def)
                    if (N_b[ib] == 0)
                        std::cout << "InitInputFullsim: WARNING b interval " << OverlayPbPb24BTags().at(ib) << " has NO farmed events for pTH"
                                  << kin_lo << "_" << kin_hi << " " << beam_names.at(ibeam)
                                  << " -- its 1/" << n_b << " share of this (slice, beam) is absent" << std::endl;
                auto& fwz = fullsim_file_wz_kn_beam[ikin][ibeam];
                auto& fwb = fullsim_file_wb_kn_beam[ikin][ibeam];
                fwz.clear(); fwb.clear();
                for (int k = 0; k < (int)fcfg.size(); ++k) { fwz.push_back(wz_cfg[fcfg[k]]); fwb.push_back(wb_cfg[fcfg[k]]); }
                for (int ic = 0; ic < (int)cfg_list.size(); ++ic)
                    if (n_cfg[ic] > 0) fullsim_cfgset_counts.push_back({ikin, ibeam, cfg_list[ic].first, cfg_list[ic].second, n_cfg[ic], wz_cfg[ic], wb_cfg[ic]});
                std::cout << "  config-set pTH" << kin_lo << "_" << kin_hi << " " << beam_names.at(ibeam) << ":";
                for (int ic = 0; ic < (int)cfg_list.size(); ++ic)
                    if (n_cfg[ic] > 0) std::cout << " " << OverlayPbPb24ConfigTag(cfg_list[ic].first, cfg_list[ic].second)
                                                 << "=" << n_cfg[ic] << "(w_z=" << wz_cfg[ic] << ",w_b=" << wb_cfg[ic] << ")";
                std::cout << std::endl;
            }
            evChains_kn_beam[ikin][ibeam] = ch;
            nentries_kn_beam[ikin][ibeam] = nent;
            nentries_kn_sum[ikin] += nent;

            // Disable all branches; Extras will enable what they need
            ch->SetBranchStatus("*", 0);
            // Enable and bind core branches
            ch->SetBranchStatus("truth_muon_barcode", 1);
            ch->SetBranchAddress("truth_muon_barcode", &truth_muon_barcode);

            if (nent == 0)
                throw std::runtime_error("InitInputFullsim: 0 entries for pTH"
                    + std::to_string(kin_lo) + "_" + std::to_string(kin_hi) + " beam "
                    + beam_names.at(ibeam) + " -- input is present but unreadable. Refusing to "
                    "run: a silently-dropped pT-hat slice biases the sigma-weighted combination.");

            std::cout << "Loaded " << nent << " events from "
                      << (have_single ? fname : fparts) << (!have_single && fullsim_farm_via_xrootd ? " [via xrootd]" : "")
                      << " (" << add_ret << " file" << (add_ret == 1 ? "" : "s") << ")" << std::endl;

            // ---- AMI weight for this kn/beam ----
            // PROVENANCE (BLOCKING): the AMI file name is keyed by BEAM+SLICE only, so it does
            // NOT distinguish productions. The pp24 TEST sample (DSIDs 802758-802781) and the
            // pp24 FULL "_pdf" sample (803015-803020) have DIFFERENT cross-sections -- e.g.
            // pTH8_14: 23.78 nb (802781) vs 36.74 nb (803020), a 55% difference, and the
            // difference VARIES BY SLICE, so it does NOT cancel in any ratio. Reading the wrong
            // production's AMI would silently corrupt every sigma-weighted quantity.
            // => the AMI dir is overridable per sample, and the DSID in the file is CHECKED.
            const std::string ami_dir = ami_info_dir_override.empty()
                ? PythiaEvgenAmiDir(ami_evgen) : ami_info_dir_override;
            std::string ami_path = ami_dir + PythiaEvgenAmiFileName(ami_evgen, beam_names.at(ibeam), kin_lo, kin_hi);
            std::ifstream ami(ami_path);
            if (!ami.good()) {
                // Fatal, not a warning: a missing AMI file left ami_weight = 0, which silently
                // gives this pT-hat slice ZERO weight in every weighted quantity.
                throw std::runtime_error("InitInputFullsim: missing AMI file: " + ami_path
                    + " -- refusing to run with a zero-weight pT-hat slice.");
            } else {
                double crossSection = 0., genFiltEff = 0.;
                int datasetNumber = -1;
                std::string line;
                while (std::getline(ami, line)) {
                    if (line.find("crossSection") != std::string::npos) {
                        size_t c = line.find(':');
                        if (c != std::string::npos) { std::istringstream(line.substr(c+1)) >> crossSection; break; }
                    }
                }
                ami.close(); ami.open(ami_path);
                while (std::getline(ami, line)) {
                    if (line.find("genFiltEff") != std::string::npos) {
                        size_t c = line.find(':');
                        if (c != std::string::npos) { std::istringstream(line.substr(c+1)) >> genFiltEff; break; }
                    }
                }
                ami.close(); ami.open(ami_path);
                while (std::getline(ami, line)) {
                    if (line.find("datasetNumber") != std::string::npos) {
                        size_t c = line.find(':');
                        if (c != std::string::npos) { std::istringstream(line.substr(c+1)) >> datasetNumber; break; }
                    }
                }
                ami.close(); ami.open(ami_path);
                std::string ami_etag;
                while (std::getline(ami, line)) {
                    if (line.rfind("version", 0) == 0) {
                        size_t c = line.find(':');
                        if (c != std::string::npos) { std::istringstream(line.substr(c+1)) >> ami_etag; break; }
                    }
                }
                ami.close();
                // e-tag guard: nPDF (e8599) and e8613 share DSIDs 802776-802781, so the DSID check
                // below cannot catch the wrong one of the two (user ruling 2026-10-15).
                if (ami_info_dir_override == PythiaEvgenAmiDir(ami_evgen) && ami_etag != PythiaEvgenETag(ami_evgen))
                    throw std::runtime_error("InitInputFullsim: AMI EVGEN-TAG MISMATCH: " + ami_path
                        + " has version='" + ami_etag + "', expected '" + PythiaEvgenETag(ami_evgen)
                        + "' for evgen " + PythiaEvgenName(ami_evgen));

                if (!expected_ami_dsids.empty()
                    && std::find(expected_ami_dsids.begin(), expected_ami_dsids.end(), datasetNumber)
                       == expected_ami_dsids.end()) {
                    std::ostringstream oss;
                    oss << "InitInputFullsim: AMI PROVENANCE MISMATCH for pTH" << kin_lo << "_" << kin_hi
                        << " beam " << beam_names.at(ibeam) << ": " << ami_path
                        << " has datasetNumber=" << datasetNumber
                        << ", which is NOT in the expected DSID list for this sample {";
                    for (size_t q = 0; q < expected_ami_dsids.size(); ++q)
                        oss << (q ? "," : "") << expected_ami_dsids[q];
                    oss << "}. You are about to weight this sample with ANOTHER production's "
                           "cross-section. Set ami_info_dir_override to this sample's AMI directory.";
                    throw std::runtime_error(oss.str());
                }
                std::cout << "  AMI DSID=" << datasetNumber << " evgen tag=" << ami_etag << " (" << ami_path << ")" << std::endl;
                // UNITS: ATLAS AMI `crossSection` is in **nb** (NOT pb), e.g. pp pTH8_14
                // crossSection=4.816e6 = 4.816 mb for HardQCD:All pTHat 8-14 GeV (sensible in nb,
                // absurd in pb). So ami_weight (and the per-pair `weight` derived from it below) is
                // in nb. Consumers comparing an absolute MC dsigma to pp DATA (dsigma=N/L, L in pb^-1)
                // must convert nb->pb (x1000). The weight unit CANCELS in reco-eff ratios and
                // area-normalized fit templates, so most uses are unaffected.
                ami_weight_kn_beam[ikin][ibeam] = crossSection * genFiltEff;
                if (UseAdditionalSamples() && ibeam == 0) {   // base sample of the event-by-event combination
                    fullsim_samples_kn[ikin].at(0).sigma_eff = crossSection * genFiltEff;
                    fullsim_samples_kn[ikin].at(0).dsid      = datasetNumber;
                }
                std::cout << "  AMI: crossSection=" << crossSection << " nb, genFiltEff=" << genFiltEff
                          << " -> ami_weight=" << ami_weight_kn_beam[ikin][ibeam] << " nb" << std::endl;
            }
        }
    }

    // Nothing chained at all is never a legitimate diagnostic run -- with allow_missing_slices
    // it would otherwise exit 0 with empty outputs. The typical cause is a directory / file-tag
    // disagreement: fullsim_input_dir_override pointing at one conditions year while
    // overlay_pbpb_year (which names the file, FullSimSampleFileTag) says the other.
    {
        Long64_t n_total = 0;
        for (const auto& n : nentries_kn_sum) n_total += n;
        if (n_total == 0)
            throw std::runtime_error("InitInputFullsim: NO input slice found in '" + fullsim_input_dir
                + "' for file tag '" + file_tag + "' -- do the input directory and overlay_pbpb_year "
                  "(or fullsim_input_dir_override) describe the same production?");
    }

    // Isospin weight.  4:6:6:9 is the ISOSPIN CONTENT OF A Pb NUCLEUS (Z=82, N=126):
    // it exists to combine the four {pp,pn,np,nn} beams into a Pb+Pb collision.  It is
    // therefore meaningful ONLY when all four beams are read.  When the sample is read
    // as a single pp beam -- i.e. the pp-conditions fullsim, which simulates genuine pp
    // collisions and has nothing to isospin-average -- the weight is 1.
    //
    // Applying 4/25 to a single-beam sample (the previous behaviour) is a SLICE-INDEPENDENT
    // factor, and THAT -- not the absence of a weight -- is why it cancels in every ratio.
    // Be precise here, because the distinction is load-bearing:
    //   * reco-eff and detector-response hists ARE weighted. An empty weight *specifier*
    //     resolves to the `weight` COLUMN (RDFBasedHistFillingPythia.cxx:9 maps "" ->
    //     "weight"), so `make_pair(filter, "")` is weighted, not unweighted.
    //   * The MC trigger efficiency likewise carries `weight` in BOTH numerator and
    //     denominator (FillMCTrigEffHists.cxx:341, and the step-3 weight/(eps1*eps2)).
    // A factor that is the same in numerator and denominator AND the same for every pT-hat
    // slice therefore drops out of any efficiency/response ratio.
    // It does NOT cancel in an ABSOLUTE cross-section, where 4/25 = 0.16 was simply wrong.
    // NOTE the corollary: an error in the per-slice AMI cross-section is NOT slice-independent
    // and so does NOT cancel anywhere -- hence the DSID provenance guard above.
    if (UseFourIsospinBeams()) {
        nominal_beam_ratio["pp"] = 4./25.;
        nominal_beam_ratio["pn"] = 6./25.;
        nominal_beam_ratio["np"] = 6./25.;
        nominal_beam_ratio["nn"] = 9./25.;
    } else {
        nominal_beam_ratio["pp"] = 1.0;
        nominal_beam_ratio["pn"] = 0.0;
        nominal_beam_ratio["np"] = 0.0;
        nominal_beam_ratio["nn"] = 0.0;
    }

    // ---- FULL overlay (config set): ISOSPIN COMPLETION per (slice, b) ----
    // A (beam, slice, b) cell can be unfarmed while the other beams of that (slice, b) exist (e.g. np pTH14_24 b 5-9,
    // pp pTH125_300 b 0-5 on 2026-11-12). Each b interval feeds its own centrality range, so dropping the cell would
    // remove r_iso(beam) sigma(beam) from that slice's cross-section IN THAT CENTRALITY RANGE only, i.e. change the
    // pT-hat mixture there (a slice-dependent factor: does not cancel in efficiencies). Instead the present beams of
    // that (slice, b) are scaled by S_all / S_present, S = sum r_iso(beam) sigma*eps(beam) over all / present beams:
    // the slice keeps its full sigma in every b; only the isospin composition of that (slice, b) changes (a
    // percent-level effect on muon kinematics). pbpb_overlay_full_efficiencies.md D4. Folded into w_b.
    if (cfgset) {
        const std::vector<std::string> bn = {"pp", "pn", "np", "nn"};
        std::set<int> b_def;
        for (const auto& c : cfg_list) b_def.insert(c.second);
        for (int ikin = 0; ikin < nKinRanges; ++ikin) {
            double S_all = 0.;
            std::map<int, double> S_pres;
            for (int ibeam = 0; ibeam < nBeamTypes; ++ibeam) {
                if (!evChains_kn_beam[ikin][ibeam]) continue;
                const double rs = nominal_beam_ratio.at(bn.at(ibeam)) * ami_weight_kn_beam[ikin][ibeam];
                S_all += rs;
                std::set<int> b_here;
                for (int ic : fullsim_file_cfg_kn_beam[ikin][ibeam]) b_here.insert(cfg_list.at(ic).second);
                for (int ib : b_here) S_pres[ib] += rs;
            }
            if (S_all <= 0.) continue;
            for (int ib : b_def) {
                if (S_pres[ib] <= 0.) {
                    // a slice absent from a whole b interval changes the pT-hat mixture of that centrality range (slice-dependent,
                    // does not cancel): fatal in production (D25), reported for QA (allow_missing_slices)
                    if (!allow_missing_slices)
                        throw std::runtime_error("InitInputFullsim: slice " + std::to_string(ikin) + " b " + OverlayPbPb24BTags().at(ib)
                            + ": NO beam farmed (allow_missing_slices = false)");
                    std::cout << "InitInputFullsim: WARNING slice " << ikin << " b " << OverlayPbPb24BTags().at(ib)
                              << ": NO beam farmed -- this slice is absent from that b interval" << std::endl;
                    continue;
                }
                const double fac = S_all / S_pres[ib];
                if (std::fabs(fac - 1.) > 1e-12)
                    std::cout << "InitInputFullsim: isospin completion slice " << ikin << " b " << OverlayPbPb24BTags().at(ib)
                              << ": present beams scaled by " << fac << std::endl;
                for (int ibeam = 0; ibeam < nBeamTypes; ++ibeam) {
                    auto& fwb = fullsim_file_wb_kn_beam[ikin][ibeam];
                    const auto& fcfg = fullsim_file_cfg_kn_beam[ikin][ibeam];
                    for (size_t k = 0; k < fcfg.size(); ++k) if (cfg_list.at(fcfg[k]).second == ib) fwb[k] *= fac;
                }
                for (auto& c : fullsim_cfgset_counts) if (c.kin == ikin && c.cfg_b == ib) c.w_b *= fac;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// InitInput (dispatcher)
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitInput_PythiaCore() {
    SetInputOutputFilesFromBatch_PythiaCore();
    InputSanityCheck_PythiaCore();
    if (is_fullsim || is_fullsim_overlay) {
        InitInputFullsim_PythiaCore();
    } else if (getIsPrivate()) {
        InitInputPrivate_PythiaCore();
    } else {
        InitInputCentrProd_PythiaCore();
    }
}

// ---------------------------------------------------------------------------
// OutputTreePathHook / OutputHistPathHook
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::OutputTreePathHook() {
    std::string apply_suffix = turn_data_resonance_cuts_on ? "_with_data_resonance_cuts" : "_no_data_resonance_cuts";
    std::string local_suffix = getUseLocal() ? "_local_batch" : "";
    std::string trig_suffix  = store_mc_trigger ? "_mc_trig" : ""; // never clobber nominal outputs
    if (store_reco_seeded_pairs) trig_suffix += "_reco_seeded";    // never clobber nominal outputs

    std::string output_dir;
    if (is_fullsim || is_fullsim_overlay) {
        output_dir = fullsim_input_dir;
    } else if (IsTruthExternalInput()) {
        output_dir = py_dir;   // = truth_output_dir_override (InitParams), never the nominal dir
    } else if (getIsPrivate()) {
        output_dir = "/usatlas/u/yuhanguo/usatlasdata/pythia_private_sample/";
    } else {
        const std::string ecom_subdir = (std::abs(self().E_COM - 5.36) < 0.01) ? "pythia_5p36TeV" : "pythia_5TeV";
        output_dir = "/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/" + ecom_subdir + "/";
    }

    this->output_file_path = output_dir + outfile_name + apply_suffix + local_suffix + trig_suffix + FullsimAutoSuffix() + this->extra_output_suffix + ".root";
}

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::OutputHistPathHook() {
    std::string apply_suffix = turn_data_resonance_cuts_on ? "_with_data_resonance_cuts" : "_no_data_resonance_cuts";
    std::string local_suffix = getUseLocal() ? "_local_batch" : "";
    std::string trig_suffix  = store_mc_trigger ? "_mc_trig" : ""; // never clobber nominal outputs
    if (store_reco_seeded_pairs) trig_suffix += "_reco_seeded";    // never clobber nominal outputs

    std::string output_dir;
    if (is_fullsim || is_fullsim_overlay) {
        output_dir = fullsim_input_dir;
    } else if (IsTruthExternalInput()) {
        output_dir = py_dir;   // = truth_output_dir_override (InitParams), never the nominal dir
    } else if (getIsPrivate()) {
        output_dir = "/usatlas/u/yuhanguo/usatlasdata/pythia_private_sample/";
    } else {
        const std::string ecom_subdir = (std::abs(self().E_COM - 5.36) < 0.01) ? "pythia_5p36TeV" : "pythia_5TeV";
        output_dir = "/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/" + ecom_subdir + "/";
    }

    this->output_hist_file_path = output_dir + outhistfile_name + apply_suffix + local_suffix + trig_suffix + FullsimAutoSuffix() + this->extra_output_suffix + ".root";
}

// ---------------------------------------------------------------------------
// InitOutputTreesExtra_PythiaCore
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitOutputTreesExtra_PythiaCore() {
    meta_tree_out = new TTree("meta_tree_out", "meta_tree_out");
    for (int ikin = 0; ikin < nKinRanges; ikin++)
        meta_tree_out->Branch(Form("nentries_kin%d_with_3.7GeV_cuts", ikin),
            &nentries_per_kin.at(ikin),
            Form("nentries_kin%d_with_3.7GeV_cuts/L", ikin));

    // FULLSIM event bookkeeping -- see the member declarations in PythiaAlgCoreT.h for why.
    // Sized ONCE here and never resized, so the addresses handed to Branch() stay valid.
    meta_nproc_kn_beam.assign(static_cast<size_t>(nKinRanges) * nBeamTypes, 0);
    meta_nbeam_kn_beam.assign(static_cast<size_t>(nKinRanges) * nBeamTypes, 0);
    for (int ikin = 0; ikin < nKinRanges; ikin++) {
        for (int ibeam = 0; ibeam < nBeamTypes; ibeam++) {
            const size_t idx = static_cast<size_t>(ikin) * nBeamTypes + ibeam;
            meta_tree_out->Branch(Form("nproc_kin%d_beam%d", ikin, ibeam),
                &meta_nproc_kn_beam.at(idx), Form("nproc_kin%d_beam%d/L", ikin, ibeam));
            meta_tree_out->Branch(Form("nbeam_kin%d_beam%d", ikin, ibeam),
                &meta_nbeam_kn_beam.at(idx), Form("nbeam_kin%d_beam%d/L", ikin, ibeam));
        }
    }

    // provenance: a run that SKIPPED unfarmed (beam, slice) chains (QA only) must be recognisable downstream
    // (hadd_pythia_fullsim_overlay_full_sample.sh refuses such slices unless explicitly allowed; review 2026-11-11)
    meta_tree_out->GetUserInfo()->Add(new TNamed("allow_missing_slices", allow_missing_slices ? "true" : "false"));
    if (!overlay_config_set.empty())
        meta_tree_out->GetUserInfo()->Add(new TNamed("overlay_farm_record", overlay_farm_record.c_str()));
    if (truth_external_sigma_eff_nb > 0.) {
        meta_tree_out->Branch("external_sigma_eff_nb", &meta_external_sigma_eff_nb, "external_sigma_eff_nb/D");
        meta_tree_out->GetUserInfo()->Add(new TNamed("external_weight_source", truth_external_weight_source.c_str()));
    }
    if (IsTruthExternalInput())
        meta_tree_out->GetUserInfo()->Add(new TNamed("truth_muon_fiducial",
            truth_muon_fiducial_target ? "TARGET: both truth muons |eta|<=2.5, no pT cut"
                                       : "NOMINAL: both truth muons pT>=4.5, |eta|<=2.4"));

    muonPairOutTreeKinRange.resize(nKinRanges);
    for (int ikin = 0; ikin < nKinRanges; ikin++) {
        muonPairOutTreeKinRange.at(ikin).resize(ParamsSet::nSigns);
        for (unsigned int ksign = 0; ksign < ParamsSet::nSigns; ksign++) {
            muonPairOutTreeKinRange.at(ikin).at(ksign) = new TTree(
                Form("muon_pair_tree_kin%d_sign%u", ikin, ksign+1),
                Form("all muon pairs, kin range%u, sign%u", ikin, ksign+1));
            muonPairOutTreeKinRange.at(ikin).at(ksign)->Branch("MuonPairObj", &(this->mpair_raw_ptr));
        }
    }
}

// ---------------------------------------------------------------------------
// InitializeExtra_PythiaCore
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::InitializeExtra_PythiaCore() {
    if (getIsPrivate() && meta_tree_out) meta_tree_out->Fill();
}

// ---------------------------------------------------------------------------
// FillMuonPair_PythiaCore
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::FillMuonPair_PythiaCore(int pair_ind) {
    auto* p = mpairRef().get();
    if (!p) return;

    if (getIsPrivate()) {
        if (!truth_mupair_bar1 || !truth_mupair_bar2 || !truth_mupair_ch1 || !truth_mupair_ch2 ||
            !truth_mupair_pt1  || !truth_mupair_pt2  || !truth_mupair_eta1 || !truth_mupair_eta2 ||
            !truth_mupair_phi1 || !truth_mupair_phi2)
            throw std::runtime_error("FillMuonPair_PythiaCore (private): null branch vector pointer");
        p->m1.ind          = truth_mupair_bar1->at(pair_ind);
        p->m2.ind          = truth_mupair_bar2->at(pair_ind);
        p->m1.truth_bar    = p->m1.ind;
        p->m2.truth_bar    = p->m2.ind;
        p->m1.truth_charge = truth_mupair_ch1->at(pair_ind);
        p->m2.truth_charge = truth_mupair_ch2->at(pair_ind);
        p->m1.truth_pt     = static_cast<float>(truth_mupair_pt1->at(pair_ind));
        p->m2.truth_pt     = static_cast<float>(truth_mupair_pt2->at(pair_ind));
        p->m1.truth_eta    = static_cast<float>(truth_mupair_eta1->at(pair_ind));
        p->m2.truth_eta    = static_cast<float>(truth_mupair_eta2->at(pair_ind));
        p->m1.truth_phi    = static_cast<float>(truth_mupair_phi1->at(pair_ind));
        p->m2.truth_phi    = static_cast<float>(truth_mupair_phi2->at(pair_ind));
        p->QHard = QHard;  p->pTHat = pTHat;  p->mHat = mHat;
    } else {
        if (!truth_mupair_bar1 || !truth_mupair_bar2 || !truth_mupair_ch1 || !truth_mupair_ch2 ||
            !truth_mupair_pt1_f  || !truth_mupair_pt2_f  || !truth_mupair_eta1_f || !truth_mupair_eta2_f ||
            !truth_mupair_phi1_f || !truth_mupair_phi2_f)
            throw std::runtime_error("FillMuonPair_PythiaCore (non-private): null branch vector pointer");
        p->m1.ind          = truth_mupair_bar1->at(pair_ind);
        p->m2.ind          = truth_mupair_bar2->at(pair_ind);
        p->m1.truth_bar    = p->m1.ind;
        p->m2.truth_bar    = p->m2.ind;
        p->m1.truth_charge = truth_mupair_ch1->at(pair_ind);
        p->m2.truth_charge = truth_mupair_ch2->at(pair_ind);
        p->m1.truth_pt     = truth_mupair_pt1_f->at(pair_ind) / 1000.;  // Convert MeV to GeV
        p->m2.truth_pt     = truth_mupair_pt2_f->at(pair_ind) / 1000.;  // Convert MeV to GeV
        p->m1.truth_eta    = truth_mupair_eta1_f->at(pair_ind);
        p->m2.truth_eta    = truth_mupair_eta2_f->at(pair_ind);
        p->m1.truth_phi    = truth_mupair_phi1_f->at(pair_ind);
        p->m2.truth_phi    = truth_mupair_phi2_f->at(pair_ind);
        p->QHard = static_cast<double>(Q_float);
        p->pTHat = -1000.;  p->mHat = -1000.;
    }
    p->effcy = efficiency;
}

// ---------------------------------------------------------------------------
// PassCuts_PythiaCore
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
bool PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::PassCuts_PythiaCore() {
    auto* p = mpairRef().get();
    if (!p) return false;

    // TARGET muon fiducial (truth_muon_fiducial_target, external no-muon-pT-filter input only):
    // |eta| < 2.5 and NO pT cut -- the muon cuts are then part of the A_sig numerator.
    const double eta_max = truth_muon_fiducial_target ? ParamsSet::TARGET_MU_ETA_MAX : ParamsSet::SINGLE_MU_ETA_MAX;
    const double pt_min  = truth_muon_fiducial_target ? 0.                           : ParamsSet::SINGLE_MU_PT_MIN;

    if (std::fabs(p->m1.truth_eta) > eta_max || std::fabs(p->m2.truth_eta) > eta_max) return false;
    h_cutAcceptanceRef()[p->m1.truth_charge != p->m2.truth_charge]->Fill((int)pass_muon_eta + 0.5, p->weight);

    // Truth analog of the data reco threshold, 4.0 -> 4.5 GeV (user decision 2026-09-08,
    // mu_pt45_gap125_pairpt9_adoption.md §3(a)).
    if (p->m1.truth_pt < pt_min || p->m2.truth_pt < pt_min) return false;
    h_cutAcceptanceRef()[p->m1.truth_charge != p->m2.truth_charge]->Fill((int)pass_muon_pt + 0.5, p->weight);

    return true;
}

// ---------------------------------------------------------------------------
// FillMuonPairTreePythia
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::FillMuonPairTreePythia(int nkin) {
    auto* p = mpairRef().get();
    if (!p) return;
    this->mpair_raw_ptr = p;

    int nsign = p->truth_same_sign ? 0 : 1;

    // Fill global muon-pair tree (from DimuonAlgCoreT)
    if (this->muonPairOutTree[nsign])
        this->muonPairOutTree[nsign]->Fill();

    FillMuonPairTreeKinRangePythia(nkin);
}

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::FillMuonPairTreeKinRangePythia(int nkin) {
    auto* p = mpairRef().get();
    if (!p) return;
    this->mpair_raw_ptr = p;

    int nsign = p->truth_same_sign ? 0 : 1;

    // Fill kinematic-range-binned tree
    if (nkin >= 0 && nkin < (int)muonPairOutTreeKinRange.size() &&
        nsign < (int)muonPairOutTreeKinRange.at(nkin).size() &&
        muonPairOutTreeKinRange.at(nkin).at(nsign))
        muonPairOutTreeKinRange.at(nkin).at(nsign)->Fill();
}

// Reco-seeded mode (store_reco_seeded_pairs): the pair's charge sign is the RECO one
// (same_sign), not truth_same_sign -- most reco-seeded pairs have no Pythia truth.
template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::FillMuonPairTreeRecoSignPythia(int nkin) {
    auto* p = mpairRef().get();
    if (!p) return;
    this->mpair_raw_ptr = p;

    int nsign = 1;
    if constexpr (requires { p->same_sign; }) nsign = p->same_sign ? 0 : 1;
    else throw std::runtime_error("FillMuonPairTreeRecoSignPythia: PairT has no reco same_sign");

    if (this->muonPairOutTree[nsign]) this->muonPairOutTree[nsign]->Fill();
    if (nkin >= 0 && nkin < (int)muonPairOutTreeKinRange.size() &&
        nsign < (int)muonPairOutTreeKinRange.at(nkin).size() &&
        muonPairOutTreeKinRange.at(nkin).at(nsign))
        muonPairOutTreeKinRange.at(nkin).at(nsign)->Fill();
}

// ---------------------------------------------------------------------------
// ProcessDataHook (private + non-private loops)
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::ProcessDataHook() {

    // Fullsim branch: loop over all kn × beam, call ProcessEventFullsimHook per event
    if (is_fullsim || is_fullsim_overlay) {
        const std::vector<std::string> beam_names = {"pp", "pn", "np", "nn"};
        const bool cfgset = !overlay_config_set.empty();
        const std::vector<std::pair<int,int>> cfg_list =
            cfgset ? OverlayPbPb24ConfigSet(overlay_config_set) : std::vector<std::pair<int,int>>{};

        for (int ikin = 0; ikin < nKinRanges; ikin++) {
            int kin_lo = static_cast<int>(kinRanges.at(ikin));
            int kin_hi = static_cast<int>(kinRanges.at(ikin + 1));
            if (fill_kn_trees_fullsim) current_ikin = ikin;

            for (int ibeam = 0; ibeam < nBeamTypes; ibeam++) {
                TChain* ch = evChains_kn_beam.at(ikin).at(ibeam);
                Long64_t N_beam = nentries_kn_beam.at(ikin).at(ibeam);
                if (!ch || N_beam == 0) continue;

                double nom_ratio = nominal_beam_ratio.at(beam_names.at(ibeam));
                double ami_w     = ami_weight_kn_beam.at(ikin).at(ibeam);

                // N_proc is hoisted ABOVE the weight on purpose (2026-09-09). The weight used to
                // divide by N_beam while this loop covers only N_proc = min(N_beam, nevents_max),
                // so a run truncated by nevents_max produced an absolute cross-section low by
                // exactly N_proc/N_beam -- undetectably, since the weight, the NTUP chain entry
                // count and AMI totalEvents all return N_beam and agree with each other.
                // Normalising by the count ACTUALLY PROCESSED is a NO-OP for every nominal run
                // (N_proc == N_beam there) and fixes precisely the truncated case.
                Long64_t N_proc = (this->nevents_max <= 0) ? N_beam
                                  : std::min<Long64_t>(N_beam, this->nevents_max);
                // pp24 FULL with additional samples: nevents_max truncates EACH sample (N_proc = their sum) and
                // every sample enters with L_i of its own processed events.
                std::vector<FullsimSample>* smp = fullsim_samples_kn.at(ikin).size() > 1 ? &fullsim_samples_kn[ikin] : nullptr;
                if (smp) {
                    if (ibeam != 0 || nom_ratio != 1.) throw std::runtime_error("additional samples: pp beam with isospin weight 1 only");
                    N_proc = 0;
                    for (auto& s : *smp) {
                        s.n_proc = (this->nevents_max <= 0) ? s.n : std::min<Long64_t>(s.n, this->nevents_max);
                        s.lumi   = s.n_proc / s.sigma_eff;
                        N_proc  += s.n_proc;
                        std::cout << "  sample " << s.dsid << " " << s.name << ": N=" << s.n_proc << "/" << s.n
                                  << " sigma*eff=" << s.sigma_eff << " nb, L=" << s.lumi << " /nb" << std::endl;
                    }
                }

                else if (UseAdditionalSamples() && fullsim_samples_kn[ikin].size() == 1) fullsim_samples_kn[ikin][0].n_proc = N_proc;

                // fullsim_weight_factor is in **nb** (ami_w is nb; see AMI-read comment above).
                // N_norm = processed events that are not dropped duplicates (N_proc itself stays the entry-loop bound)
                const auto& dup_entries = fullsim_dup_entries_kn_beam.at(ikin).at(ibeam);
                const Long64_t n_dup_proc = std::distance(dup_entries.begin(), dup_entries.lower_bound(N_proc));
                const Long64_t N_norm = N_proc - n_dup_proc;
                fullsim_weight_factor = (N_norm > 0) ? ami_w * nom_ratio / static_cast<double>(N_norm) : 0.;
                std::cout << "Fullsim pTH" << kin_lo << "_" << kin_hi
                          << " beam=" << beam_names.at(ibeam)
                          << " N=" << N_norm << "/" << N_beam - (Long64_t)dup_entries.size()
                          << " w_factor=" << (smp ? std::string("event-by-event") : std::string(Form("%g", fullsim_weight_factor))) << std::endl;

                // Record BOTH numbers (see PythiaAlgCoreT.h): events processed vs available, so a consumer can
                // detect a truncated run. With additional samples (pp24 FULL) both are totals over the slice's
                // samples; the per-sample N, sigma*eff live in meta_tree_out UserInfo "pp24_full_samples".
                {
                    const size_t idx = static_cast<size_t>(ikin) * nBeamTypes + ibeam;
                    if (idx < meta_nproc_kn_beam.size()) {
                        meta_nproc_kn_beam.at(idx) = N_norm;
                        meta_nbeam_kn_beam.at(idx) = N_beam - (Long64_t)dup_entries.size();
                    }
                }
                if (N_proc < N_beam) {
                    meta_fullsim_truncated = true;
                    std::cout << "  ##### WARNING: TRUNCATED RUN (nevents_max) -- this chain's"
                              << " events: " << N_proc << " of " << N_beam << " processed; the weight is"
                              << " normalised to the PROCESSED events (per sample). #####" << std::endl;
                }

                int      is_cur = 0;                              // sample index / counter of the current sample
                const Long64_t jend = smp ? N_beam : N_proc;
                for (Long64_t jev = 0; jev < jend; jev++) {
                    if (smp) {   // per-sample truncation; jev (-> ev_num) is the entry in the slice chain, unique per slice
                        while (jev >= (*smp)[is_cur].first + (*smp)[is_cur].n) ++is_cur;
                        const auto& s = (*smp)[is_cur];
                        if (jev >= s.first + s.n_proc) { jev = s.first + s.n - 1; continue; }
                    }
                    if (dup_entries.count(jev)) continue;   // second copy of a Pythia event (not in N_norm)
                    if (jev % 10000 == 0)
                        std::cout << "  event " << jev << " / " << jend << std::endl;
                    // A file that cannot be (re)opened mid-loop makes LoadTree < 0 and GetEntry return 0 (not -1):
                    // just as fatal as a read error below (its events are in N_beam).
                    // retried (transient xrootd door errors, OpenRootFileWithRetry note); still fatal after the last attempt
                    for (int itry = 1; itry < 6 && ch->LoadTree(jev) < 0; ++itry) {
                        std::cout << "loop: LoadTree(" << jev << ") failed, retry " << itry << std::endl;
                        gSystem->Sleep(15000 * itry);
                    }
                    if (ch->LoadTree(jev) < 0)
                        throw std::runtime_error("InitInputFullsim/loop: cannot load entry " + std::to_string(jev)
                            + " of pTH" + std::to_string(ikin) + " beam " + std::to_string(ibeam)
                            + " (file not openable) -- refusing to skip it (N_beam would be wrong)");
                    // Per-event production configuration (config-set mode): which file -> which (z, b),
                    // and the vertex-z weight folded into the event weight (Physics Procedure §3).
                    cur_beam = ibeam;
                    cur_kin  = ikin;   // unconditional (current_ikin is only set with fill_kn_trees_fullsim)
                    if (cfgset) {
                        const int tn = ch->GetTreeNumber();
                        const int ic = fullsim_file_cfg_kn_beam.at(ikin).at(ibeam).at(tn);
                        cur_cfg_vtxz = cfg_list.at(ic).first;
                        cur_cfg_b    = cfg_list.at(ic).second;
                        cur_w_vtxz   = fullsim_file_wz_kn_beam.at(ikin).at(ibeam).at(tn);
                        cur_w_b      = fullsim_file_wb_kn_beam.at(ikin).at(ibeam).at(tn);
                        fullsim_weight_factor = ami_w * nom_ratio / static_cast<double>(N_norm) * cur_w_vtxz * cur_w_b;
                    }
                    int nb = ch->GetEntry(jev);
                    // A READ ERROR (nb < 0) is fatal: the event would be skipped while still counted in
                    // N_beam (= GetEntries), biasing sigma*eff/N per slice -- slice-dependent, does not cancel.
                    // Matters most for remote reads (fullsim_farm_via_xrootd: proxy expiry, door errors).
                    if (nb < 0)
                        throw std::runtime_error("InitInputFullsim/loop: read error at entry " + std::to_string(jev)
                            + " of pTH" + std::to_string(ikin) + " beam " + std::to_string(ibeam)
                            + " -- refusing to skip it (N_beam would be wrong)");
                    if (nb == 0 && smp) throw std::runtime_error("fullsim loop: empty read at entry " + std::to_string(jev)
                        + " (counted in L_i) -- refusing to skip it");
                    if (nb == 0) continue;
                    if (smp) {
                        // w = 1 / sum_i L_i Theta_i (tracking doc §3). Theta_own = 1 by construction (the generator
                        // filter accepted the event); a failure of the emulation is counted and bounded below.
                        double L = 0.;
                        for (int is = 0; is < (int)smp->size(); ++is) {
                            auto& s = (*smp)[is];
                            bool pass = s.base || PassGeneratorPairFilterHook(s.same_sign, s.pair_pt_min);
                            if (is == is_cur && !pass) { ++s.n_fail_own; pass = true; }
                            if (is_cur == 0 && pass) ++s.n_pass;
                            if (pass) L += s.lumi;
                        }
                        fullsim_weight_factor = 1. / L;
                    }
                    ProcessEventFullsimHook(static_cast<int>(jev));
                }
                if (smp) {
                    const auto& b = smp->at(0);
                    for (const auto& s : *smp) {
                        if (s.base) continue;
                        const double sig_base = s.n_pass / b.lumi;
                        std::cout << "  additional sample " << s.dsid << " " << s.name << ": own-filter failures " << s.n_fail_own << "/" << s.n_proc
                                  << "; sigma(base, in filter)/sigma*eff = " << sig_base / s.sigma_eff << " +- "
                                  << (s.n_pass > 0 ? sig_base / s.sigma_eff / std::sqrt((double)s.n_pass) : 0.) << std::endl;
                        if (s.n_fail_own > 2 + 1e-4 * s.n_proc)
                            throw std::runtime_error("additional sample " + std::to_string(s.dsid) + ": " + std::to_string(s.n_fail_own)
                                + " events fail their own generator filter -- wrong filter emulation or wrong files");
                    }
                }
            }
        }

        // Fill meta_tree_out on the FULLSIM path too. It used to be Filled only under
        // getIsPrivate() (InitializeExtra_PythiaCore), so every fullsim pair file carried an
        // EMPTY meta tree and recorded nothing about how many events it had processed.
        if (meta_tree_out) meta_tree_out->Fill();
        if (meta_tree_out && UseAdditionalSamples()) {   // provenance of the event-by-event combination
            std::ostringstream os;
            os << "w = 1/sum_i L_i Theta_i; ";
            for (int k = 0; k < nKinRanges; ++k)
                for (const auto& s : fullsim_samples_kn[k])
                    os << "kin" << k << " DSID=" << s.dsid << " " << s.name << " N=" << (s.n_proc > 0 ? s.n_proc : s.n)
                       << " sigma_eff_nb=" << s.sigma_eff << " n_base_pass=" << s.n_pass << " n_fail_own=" << s.n_fail_own << "; ";
            meta_tree_out->GetUserInfo()->Add(new TNamed("pp24_full_samples", os.str().c_str()));
        }
        if (meta_fullsim_truncated)
            std::cout << "##### NOTE: at least one (kn,beam) chain was truncated by"
                      << " nevents_max; meta_tree_out records N_proc vs N_beam per chain."
                      << " Do NOT use this file for an absolute cross-section. #####"
                      << std::endl;
        return;
    }

    // Non-private branch: one kinematic range per job (kn_batch, validated in InitParams)
    if (!getIsPrivate()) {
        const std::vector<std::string> beam_names = {"pp", "pn", "np", "nn"};

        {
            int ikin = kn_batch;
            current_ikin = ikin;
            std::cout << "ProcessData (non-private): kn" << ikin << " ["
                      << static_cast<int>(kinRanges.at(ikin)) << "-"
                      << static_cast<int>(kinRanges.at(ikin+1)) << " GeV]" << std::endl;

            for (int ibeam = 0; ibeam < nBeamTypes; ibeam++) {
                TChain* ch = evChains_kn_beam.at(ikin).at(ibeam);
                Long64_t N_beam = nentries_kn_beam.at(ikin).at(ibeam);
                if (N_beam == 0) continue;
                double nom_ratio = nominal_beam_ratio.at(beam_names.at(ibeam));
                efficiency = 1.;
                // Hoisted above the weight for the same reason as the fullsim branch -- see there.
                // NO-OP when nevents_max is unset (N_to_process == N_beam).
                Long64_t N_to_process = (this->nevents_max <= 0)
                    ? N_beam : std::min<Long64_t>(N_beam, this->nevents_max);
                // w_norm (the per-pair `weight`) is in **nb** (ami_weight is nb; see AMI-read comment).
                double w_norm = (N_to_process > 0)
                    ? ami_weight_kn_beam.at(ikin).at(ibeam) * nom_ratio
                      / static_cast<double>(N_to_process)
                    : 0.;
                // External truth input: raw counts, weight exactly 1 (no AMI, no isospin, no 1/N).
                // Record the events processed so per-event rates can be formed downstream.
                // External PRODUCTION-WEIGHTED input: sigma*eps_filt [nb] of THIS production's slice
                // (its own log.generate) / N_processed -- same form and unit as the AMI weight above.
                if (truth_raw_counts || truth_external_sigma_eff_nb > 0.) {
                    w_norm = truth_raw_counts ? 1.
                        : truth_external_sigma_eff_nb / static_cast<double>(N_to_process);
                    const size_t idx = static_cast<size_t>(ikin) * nBeamTypes + ibeam;
                    meta_nproc_kn_beam.at(idx) = N_to_process;
                    meta_nbeam_kn_beam.at(idx) = N_beam;
                    meta_external_sigma_eff_nb = truth_external_sigma_eff_nb;
                }
                std::cout << "  beam " << beam_names.at(ibeam) << ": " << N_to_process
                          << " / " << N_beam << " events" << std::endl;

                for (Long64_t jevent = 0; jevent < N_to_process; jevent++) {
                    if (jevent % 10000 == 0)
                        std::cout << "  event " << jevent << " / " << N_to_process << std::endl;
                    int nb = ch->GetEntry(jevent);
                    if (nb == 0) continue;
                    if (!truth_mupair_pt1_f)
                        throw std::runtime_error("ProcessData (non-private): truth_mupair_pt1_f is null after GetEntry");

                    this->muon_pair_list_cur_event_pre_resonance_cut.clear();
                    this->resonance_tagged_muon_index_list_v2.clear();
                    this->resonance_tagged_muon_index_list.clear();
                    int NPairsAfter = 0;

                    int NPairs = static_cast<int>(truth_mupair_pt1_f->size());

                    for (int pair_ind = 0; pair_ind < NPairs; pair_ind++) {
                        mpairRef() = std::make_shared<PairT>();
                        this->FillMuonPair(pair_ind);

                        auto* p = mpairRef().get();
                        p->m1.ev_num = static_cast<int>(jevent);
                        p->m2.ev_num = static_cast<int>(jevent);
                        p->weight = w_norm;
                        p->m1.ev_weight = p->weight;
                        p->m2.ev_weight = p->weight;
                        // Must multiply back the SAME count w_norm divided by, or crossx
                        // stops being sigma*eps_filt*ratio when a run is truncated.
                        p->crossx = p->weight * N_to_process / efficiency;

                        h_cutAcceptanceRef()[p->m1.truth_charge != p->m2.truth_charge]->Fill(
                            (int)nocut + 0.5, p->weight);
                        if (!this->PassCuts()) continue;

                        mpairRef()->Update();
                        this->ResonanceTagging();
                        this->ResonanceTaggingV2();
                        this->muon_pair_list_cur_event_pre_resonance_cut.push_back(std::move(mpairRef()));
                    }

                    for (size_t pair_ind2 = 0;
                         pair_ind2 < this->muon_pair_list_cur_event_pre_resonance_cut.size();
                         pair_ind2++) {
                        mpairRef() = std::move(this->muon_pair_list_cur_event_pre_resonance_cut[pair_ind2]);
                        if (!mpairRef()) continue;

                        auto* p = mpairRef().get();
                        p->Reco_resonance_or_reso_contam_tagged_old = false;

                        auto it1 = std::find(this->resonance_tagged_muon_index_list.begin(),
                                             this->resonance_tagged_muon_index_list.end(), p->m1.ind);
                        auto it2 = std::find(this->resonance_tagged_muon_index_list.begin(),
                                             this->resonance_tagged_muon_index_list.end(), p->m2.ind);
                        if (it1 != this->resonance_tagged_muon_index_list.end() ||
                            it2 != this->resonance_tagged_muon_index_list.end()) {
                            if (turn_data_resonance_cuts_on) continue;
                            p->Reco_resonance_or_reso_contam_tagged_old = true;
                        }
                        it1 = std::find(this->resonance_tagged_muon_index_list_v2.begin(),
                                        this->resonance_tagged_muon_index_list_v2.end(), p->m1.ind);
                        it2 = std::find(this->resonance_tagged_muon_index_list_v2.begin(),
                                        this->resonance_tagged_muon_index_list_v2.end(), p->m2.ind);
                        p->Reco_resonance_or_reso_contam_tagged_new =
                            (it1 != this->resonance_tagged_muon_index_list_v2.end() ||
                             it2 != this->resonance_tagged_muon_index_list_v2.end());

                        h_cutAcceptanceRef()[p->m1.truth_charge != p->m2.truth_charge]->Fill(
                            (int)pass_resonance + 0.5, p->weight);

                        PerformTruthPairAnalysisHook();
                        FillMuonPairTreePythia(ikin);
                        (CallPerPairCrossxUpdate<Extras>(), ...);
                        NPairsAfter++;
                        (CallFillNumMuonPairsHist<Extras>(NPairsAfter, mpairRef().get()->weight), ...);
                    }
                }
            }
        }
        // Raw-counts mode only: one meta entry carrying nproc/nbeam_kin<N>_beam<b>. (The nominal
        // truth path leaves meta_tree_out unfilled, as before.)
        if ((truth_raw_counts || truth_external_sigma_eff_nb > 0.) && meta_tree_out) meta_tree_out->Fill();
        return;
    }

    // Private branch
    for (int ikin = 0; ikin < nKinRanges; ikin++) {
        current_ikin = ikin;
        Long64_t nevent_start = (ikin == 0) ? 0 : nevents_accum.at(ikin-1);
        int njob_start   = (ikin == 0) ? 0 : njobs_accum.at(ikin-1);
        Long64_t nevent_end = nevents_accum.at(ikin);
        if (this->nevents_max > 0)
            nevent_end = std::min<Long64_t>(nevent_end, nevent_start + this->nevents_max);
        std::cout << "Processing kin range " << ikin
                  << ", events " << nevent_start << " to " << nevent_end - 1 << std::endl;

        for (Long64_t jevent = nevent_start; jevent < nevent_end; jevent++) {
            if (jevent % 10000 == 0)
                std::cout << "  event " << jevent << " / " << nevent_end << std::endl;
            int kjob    = njob_start + static_cast<int>((jevent - nevent_start) / nevents_per_file.at(ikin));
            int nb_ev   = evChain->GetEntry(jevent);
            int nb_job  = metaChain->GetEntry(kjob);

            if (nb_ev == 0) {
                std::cout << "Error: zero bytes for event " << jevent << std::endl;
                throw std::exception();
            }
            if (nb_job == 0) {
                std::cout << "Error: zero bytes for job " << kjob << std::endl;
                throw std::exception();
            }
            if (this->nevents_max <= 0 && jevent == nevents_accum.at(ikin) - 1 && kjob != njobs_accum.at(ikin) - 1) {
                std::cout << "Error: job count mismatch." << std::endl;
                throw std::exception();
            }

            this->muon_pair_list_cur_event_pre_resonance_cut.clear();
            this->resonance_tagged_muon_index_list_v2.clear();
            this->resonance_tagged_muon_index_list.clear();
            int NPairsAfter = 0;

            if (!truth_mupair_pt1)
                throw std::runtime_error("ProcessData (private): truth_mupair_pt1 is null after GetEntry");
            int NPairs = static_cast<int>(truth_mupair_pt1->size());

            for (int pair_ind = 0; pair_ind < NPairs; pair_ind++) {
                mpairRef() = std::make_shared<PairT>();
                this->FillMuonPair(pair_ind);

                auto* p = mpairRef().get();
                p->m1.ev_num = static_cast<int>(jevent);
                p->m2.ev_num = static_cast<int>(jevent);
                p->weight = ev_weight / njobs_all_files_combined.at(ikin);
                p->m1.ev_weight = p->weight;
                p->m2.ev_weight = p->weight;
                p->crossx = p->weight * nevents.at(ikin) / efficiency;

                h_cutAcceptanceRef()[p->m1.truth_charge != p->m2.truth_charge]->Fill(
                    (int)nocut + 0.5, p->weight);
                if (!this->PassCuts()) continue;

                mpairRef()->Update();
                this->ResonanceTagging();
                this->ResonanceTaggingV2();
                this->muon_pair_list_cur_event_pre_resonance_cut.push_back(std::move(mpairRef()));
            }

            for (int pair_ind2 = 0;
                 pair_ind2 < (int)this->muon_pair_list_cur_event_pre_resonance_cut.size();
                 pair_ind2++) {
                mpairRef() = std::move(this->muon_pair_list_cur_event_pre_resonance_cut[pair_ind2]);
                if (!mpairRef()) continue;

                auto* p = mpairRef().get();
                p->Reco_resonance_or_reso_contam_tagged_old = false;

                auto it1 = std::find(this->resonance_tagged_muon_index_list.begin(),
                                     this->resonance_tagged_muon_index_list.end(), p->m1.ind);
                auto it2 = std::find(this->resonance_tagged_muon_index_list.begin(),
                                     this->resonance_tagged_muon_index_list.end(), p->m2.ind);
                if (it1 != this->resonance_tagged_muon_index_list.end() ||
                    it2 != this->resonance_tagged_muon_index_list.end()) {
                    if (turn_data_resonance_cuts_on) continue;
                    p->Reco_resonance_or_reso_contam_tagged_old = true;
                }
                it1 = std::find(this->resonance_tagged_muon_index_list_v2.begin(),
                                this->resonance_tagged_muon_index_list_v2.end(), p->m1.ind);
                it2 = std::find(this->resonance_tagged_muon_index_list_v2.begin(),
                                this->resonance_tagged_muon_index_list_v2.end(), p->m2.ind);
                p->Reco_resonance_or_reso_contam_tagged_new =
                    (it1 != this->resonance_tagged_muon_index_list_v2.end() ||
                     it2 != this->resonance_tagged_muon_index_list_v2.end());

                h_cutAcceptanceRef()[p->m1.truth_charge != p->m2.truth_charge]->Fill(
                    (int)pass_resonance + 0.5, p->weight);

                PerformTruthPairAnalysisHook();
                FillMuonPairTreePythia(ikin);
                (CallPerPairCrossxUpdate<Extras>(), ...);
                NPairsAfter++;
                (CallFillNumMuonPairsHist<Extras>(NPairsAfter, mpairRef().get()->weight), ...);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Finalize_PythiaCore
// ---------------------------------------------------------------------------

template <class PairT, class MuonT, class Derived, class... Extras>
void PythiaAlgCoreT<PairT, MuonT, Derived, Extras...>::Finalize_PythiaCore() {
    // DimuonAlgCoreT::Finalize() writes and closes m_outfile / m_outHistFile.
    // Nothing extra for Core beyond what the base Finalize() already does.
}
