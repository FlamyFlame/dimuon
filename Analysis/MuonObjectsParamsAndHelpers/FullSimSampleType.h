#pragma once
#include <string>
#include <vector>
#include <stdexcept>
#include <utility>

// `noovl` = the r17663 NO-OVERLAY diagnostic sample: Pythia pp collisions reconstructed
// with the SAME PbPb23-conditions pass as the HIJING overlay (Athena 24.0.58,
// OFLCOND-MC23-SDR-RUN3-05, ConditionsRunNumber=460000, L1 MC_HI_run3_v1) but with
// `Digitization.PileUp=False` and no HIJING input. Single pT-hat slice (pTH8_14, DSID
// 802781). It exists ONLY to separate "conditions/L1 configuration" from "HIJING
// occupancy" as the cause of the forward-endcap L1 anomaly
// (mc_trigger_efficiency.md R8; round-4 outcome tree). It is NOT an overlay: no HIJING,
// no centrality, no overlay Extras.
enum class FullSimSampleType { pp, hijing, zmumu, data, noovl };

inline std::string FullSimSampleSuffix(FullSimSampleType t) {
    switch (t) {
    case FullSimSampleType::pp:     return "";
    case FullSimSampleType::hijing: return "_hijing";
    case FullSimSampleType::zmumu:  return "_zmumu";
    case FullSimSampleType::data:   return "_data";
    case FullSimSampleType::noovl:  return "_noovl";
    }
    throw std::runtime_error("FullSimSampleSuffix: unknown type");
}

// HIJING-OVERLAY SAMPLES. The PRODUCTION sample (user decision D39, 2026-11-11) is the Pb+Pb-2024
// FULL production, pythia_fullsim_hijing_overlay_full_sample/ (is_test_sample = false; config set
// A = "b0to12p" since 2026-12-16 (was "b0to12"), see FullSimOverlayProductionConfigSet below). Two overlay TEST productions
// stay reachable as LEGACY samples (is_test_sample = true), in two directories:
//   24 (DEFAULT) -> pythia_fullsim_hijing_overlay_test_sample/         Pb+Pb 2024 conditions
//                   (r17864; docs/tracking/hijing_overlay_pbpb24_test_sample_skim.md).
//   23           -> pythia_fullsim_hijing_overlay_test_sample_pbpb23/  Pb+Pb 2023 conditions
//                   (r17618 / r17662; the sample every overlay result up to 2026-09 was made on).
// The FULL production exists for 2024 conditions only (year 23 + FULL throws).
// The year is an explicit knob, never an implicit default that changed underneath the code: every
// overlay product carries it in its label (hijing_overlay_pbpb<yy>) and the MC trigger-efficiency
// chain exposes it as `overlay_year` (dr_correction_sample_cfg.h). Sanity-check codes that study
// the r17618 / r17662 / r17663 productions name the _pbpb23 directory explicitly.
// Ignored for every other sample type.
inline void FullSimCheckPbPbYear(int pbpb_year) {
    if (pbpb_year != 23 && pbpb_year != 24)
        throw std::runtime_error("FullSimSampleType: HIJING-overlay conditions year must be 23 or 24, got "
                                 + std::to_string(pbpb_year));
}

// Input directory. `is_test_sample` selects the small TEST sample vs the FULL production.
// It is the SAME switch that selects the isospin treatment (FullSimSampleUsesFourBeams below)
// -- deliberately one flag, so the input path and the isospin weight can never disagree.
inline std::string FullSimSampleInputDir(FullSimSampleType t, bool is_test_sample, int pbpb_year = 24) {
    switch (t) {
    case FullSimSampleType::pp:
        return is_test_sample
            ? "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_test_sample/"
            : "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/";
    case FullSimSampleType::hijing:
        FullSimCheckPbPbYear(pbpb_year);
        if (!is_test_sample)
            return "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/";
        return pbpb_year == 24
            ? "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_test_sample/"
            : "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_test_sample_pbpb23/";
    case FullSimSampleType::zmumu:
        return "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_zmumu_overlay_test_sample/";
    case FullSimSampleType::data:
        return "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_data_overlay_test_sample/";
    case FullSimSampleType::noovl:
        // Only one production exists (10 k events, single slice) -- the same directory
        // either way, so the isTestSample switch cannot point it anywhere wrong.
        return "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_no_overlay_test_sample/";
    }
    throw std::runtime_error("FullSimSampleInputDir: unknown type");
}

// "Overlay" = a minimum-bias/underlying event was overlaid on the Pythia signal, so the
// event carries a heavy-ion environment (centrality, FCal, HIJING truth). `noovl` is
// reconstructed with PbPb conditions but has NO overlaid event -> NOT an overlay.
inline bool FullSimSampleIsOverlay(FullSimSampleType t) {
    return t != FullSimSampleType::pp && t != FullSimSampleType::noovl;
}

// ISOSPIN CONTENT OF THE SIMULATED COLLISION SYSTEM -- the single rule, in one place.
//
//   pp CONDITIONS fullsim simulates pp COLLISIONS
//       -> ONE beam (pp), isospin weight 1. There is nothing to isospin-average.
//   PbPb CONDITIONS HIJING overlay simulates Pb+Pb, whose nucleons are a p/n mix
//       -> FOUR beams {pp,pn,np,nn}, combined with the Pb ratio 4:6:6:9 (Z=82, N=126).
//
// The two TEST samples are exceptions in OPPOSITE directions -- they are what happens to
// exist on disk, not what the physics wants:
//   pp24 TEST sample        : produced with 4 isospin beams BY MISTAKE  -> 4 beams
//   HIJING overlay TEST smp : only the pp beam was produced             -> 1 beam
// so the exception is exactly "is this a test sample?", and the rule collapses to a XOR:
inline bool FullSimSampleUsesFourBeams(FullSimSampleType t, bool is_test_sample) {
    // r17663: pp COLLISIONS, and only the pp-beam DSID (802781) was ever produced ->
    // one beam, isospin weight 1, regardless of the test/full switch. (It is a
    // single-slice diagnostic anyway: one global weight cancels in every ratio.)
    if (t == FullSimSampleType::noovl) return false;
    return FullSimSampleIsOverlay(t) != is_test_sample;
}

// =============================================================================================
// PYTHIA EVGEN PRODUCTION -> AMI CROSS-SECTION WEIGHT (user ruling 2026-09-17; docs/ami_weights.md)
//
// The per-event MC weight of EVERY Pythia sample -- truth-only, pp24 fullsim, HIJING overlay --
// is sigma * genFiltEff of the PYTHIA EVGEN dataset the event was generated in. A fullsim /
// overlay AOD only re-uses those already-generated events as simulation input (that is why the
// Pythia e-tag is not even visible in an overlay's AMI tag chain: the e8613 of the r17864 chain is
// the HIJING evgen), so the AMI weight is a property of the evgen, never of the AOD chain. It is
// also why only PYTHIA truth muons enter the overlay's efficiency numerators/denominators: HIJING
// is the environment, and a HIJING muon would carry the Pythia weight, which is wrong for it.
//
// Two Pythia evgen productions exist at 5.36 TeV, and they differ SLICE-DEPENDENTLY (so the
// difference cancels in no ratio):
//   nPDF : e8599, DSIDs 802758-802781, FOUR isospin beams pp/pn/np/nn weighted 4:6:6:9, nuclear
//          PDF LHAPDF6:nNNPDF30_nlo_as_0118_A208_Z82 -- the Pb+Pb-suitable evgen. Used by the
//          truth-only analysis, the pp24 TEST fullsim (produced on it by mistake), every HIJING
//          overlay (pbpb23 r17618/r17662, pbpb24 r17864, the full production) and the future
//          data overlay.
//   PDF  : "_pdf", DSIDs 803015-803020, pp beam ONLY, proton PDF NNPDF23_lo_as_0119_qed -- the
//          pp-suitable evgen re-generated for pp conditions. Used by the pp24 fullsim FULL
//          sample (and by a truth-only skim of it, should one ever be made).
// The AMI files live with the evgen, in ONE place each:
//   pythia_truth_full_sample/pythia_5p36TeV/ami_info_nPDF/  ami_info_mc23_5p36TeV_Py8EG_A14_<beam>_hQCD_DiMu_pTH<lo>_<hi>.txt
//   pythia_truth_full_sample/pythia_5p36TeV/ami_info_PDF/   ami_info_mc23_5p36TeV_Py8EG_A14_pp_hQCD_DiMu_pTH<lo>_<hi>_pdf.txt
// (fetch scripts fetch_ami_info_{nPDF,PDF}.sh next to them). A copy inside a fullsim sample
// directory is NOT read by code: reading "a sample's own ami_info/" is exactly how the r17864
// overlay picked up its AOD chain's numbers on 2026-09-16 (reverted).
//
//   e8613: THIRD evgen (USER RULING 2026-10-15). The Pythia events of the Pb+Pb-2024 HIJING-overlay
//          TEST sample (r17913, 6 slices, pp beam only) were (re)generated by the production team
//          under evgen tag e8613 (Pythia8 v312, DSIDs 802776-802781 *.evgen.EVNT.e8613), not taken
//          from e8599 -> that sample is weighted with the e8613 numbers, ami_info_e8613/
//          (fetch_ami_info_e8613.sh). The FULL overlay production is simulated from the e8599 nPDF
//          evgen (NOT regenerated) -> nPDF. The DSIDs are the SAME as nPDF's pp beam, so the DSID
//          guard cannot tell the two apart: PythiaAlgCoreT also checks the AMI `version` (e-tag)
//          against PythiaEvgenETag().
enum class PythiaEvgen { nPDF, PDF, e8613 };

inline std::string PythiaTruthSampleDir() {
    return "/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/pythia_5p36TeV/";
}

// Which Pythia evgen a fullsim sample was simulated from. The pp24 FULL sample is the only
// sample on the proton-PDF evgen; the Pb+Pb-2024 overlay TEST sample is the only one on e8613;
// everything else (pp24 TEST, pbpb23 overlay TEST, the FULL overlay production) is nPDF.
inline PythiaEvgen FullSimSampleEvgen(FullSimSampleType t, bool is_test_sample, int pbpb_year) {   // no default: the year picks the evgen
    if (t == FullSimSampleType::pp && !is_test_sample) return PythiaEvgen::PDF;
    if (t == FullSimSampleType::hijing && is_test_sample && pbpb_year == 24) return PythiaEvgen::e8613;
    return PythiaEvgen::nPDF;
}

inline std::string PythiaEvgenName(PythiaEvgen e) {
    switch (e) {
    case PythiaEvgen::nPDF:  return "nPDF (e8599, 4 isospins, nuclear PDF)";
    case PythiaEvgen::PDF:   return "PDF (e8599 _pdf, pp only, proton PDF)";
    case PythiaEvgen::e8613: return "e8613 (Pythia8 v312, pp only, pbpb24 overlay TEST)";
    }
    throw std::runtime_error("PythiaEvgenName: unknown evgen");
}

// The e-tag every AMI file of the evgen must carry in its `version` field.
inline std::string PythiaEvgenETag(PythiaEvgen e) {
    return e == PythiaEvgen::e8613 ? "e8613" : "e8599";
}

inline std::string PythiaEvgenAmiDir(PythiaEvgen e) {
    switch (e) {
    case PythiaEvgen::nPDF:  return PythiaTruthSampleDir() + "ami_info_nPDF/";
    case PythiaEvgen::PDF:   return PythiaTruthSampleDir() + "ami_info_PDF/";
    case PythiaEvgen::e8613: return PythiaTruthSampleDir() + "ami_info_e8613/";
    }
    throw std::runtime_error("PythiaEvgenAmiDir: unknown evgen");
}

// AMI file name (basename) for one (beam, pT-hat slice) of an evgen production.
inline std::string PythiaEvgenAmiFileName(PythiaEvgen e, const std::string& beam, int pth_lo, int pth_hi) {
    if (e != PythiaEvgen::nPDF && beam != "pp")
        throw std::runtime_error("PythiaEvgenAmiFileName: evgen " + PythiaEvgenName(e) + " has the pp beam only, asked for " + beam);
    return "ami_info_mc23_5p36TeV_Py8EG_A14_" + beam + "_hQCD_DiMu_pTH" + std::to_string(pth_lo) + "_"
         + std::to_string(pth_hi) + (e == PythiaEvgen::PDF ? "_pdf" : "") + ".txt";
}

// The DSIDs of an evgen production -- the provenance guard (PythiaAlgCoreT::expected_ami_dsids
// defaults to this list): a file whose datasetNumber is not in it is from another production.
inline std::vector<int> PythiaEvgenDsids(PythiaEvgen e) {
    if (e == PythiaEvgen::PDF)   return {803015, 803016, 803017, 803018, 803019, 803020};
    if (e == PythiaEvgen::e8613) return {802776, 802777, 802778, 802779, 802780, 802781};
    std::vector<int> v;
    for (int d = 802758; d <= 802781; ++d) v.push_back(d);
    return v;
}

// ADDITIONAL SAMPLES OF THE pp24 FULL SAMPLE (docs/tracking/pp24_fullsim_additional_highpt_ss_samples.md).
// Same process as the base FULL sample (PythiaEvgen::PDF) with a tighter generator filter: at least one pair of
// final-state truth muons (pT >= 3.7 GeV, |eta| <= 2.5 each) with 0 < m < 10 GeV, pair pT > pair_pt_min and, if
// same_sign, equal charges (xAODDiLeptonMassFilter). They overlap the base sample and each other, so they are
// combined event by event: w = 1 / sum_i L_i Theta_i, L_i = N_i/(sigma_i eps_i) (PythiaAlgCoreT). Evgen tag e8631;
// each sample has its OWN AMI file (ami_info_PDF_e8631_filtered/, keyed by slice + filter) and DSID.
struct PP24AdditionalSample {
    int dsid; int pth_lo; int pth_hi; std::string filter; bool same_sign; double pair_pt_min;   // pair_pt_min [GeV]; < 0 = none
    std::string NtupPattern() const {
        return "Pythia_5p36TeV_pp_hQCD_DiMu_pTH" + std::to_string(pth_lo) + "_" + std::to_string(pth_hi) + "_" + filter
             + ".FullSimPP24.NTUP.part*.root";
    }
    std::string AmiFileName() const {
        return "ami_info_mc23_5p36TeV_Py8EG_A14_pp_hQCD_DiMu_pTH" + std::to_string(pth_lo) + "_" + std::to_string(pth_hi)
             + "_pdf_" + filter + ".txt";
    }
};
inline const std::vector<PP24AdditionalSample>& PP24AdditionalSamples() {
    static const std::vector<PP24AdditionalSample> v = {
        {803342,  24,  40, "SS_m10",      true,  -1.},
        {803340,  40,  70, "SS_m10_pT20", true,  20.},
        {803341,  70, 125, "m10_pT45",    false, 45.},
        {803336,  70, 125, "SS_m10_pT20", true,  20.},
        {803338, 125, 300, "m10_pT45",    false, 45.},
        {803339, 125, 300, "SS_m10_pT20", true,  20.},
        {803337, 125, 300, "SS_m10_pT50", true,  50.}};
    return v;
}
inline std::string PP24AdditionalAmiDir()  { return PythiaTruthSampleDir() + "ami_info_PDF_e8631_filtered/"; }
inline std::string PP24AdditionalEvgenTag() { return "e8631"; }

// HIJING-OVERLAY PRODUCTION CONFIGURATION TAG (user decision 2026-09-17). Every overlay
// dataset is one point of a (vertex z, impact-parameter interval) grid on top of the
// (isospin beam, pT-hat slice) grid already spelled out in the sample name, so the NTUP
// name carries it:  vtxz<z>mm_b<lo>_<hi>fm   (z in mm, '.' -> '_', sign kept; b = the
// HIJING HITS "ip" range, e.g. ip0_5 -> b0_5fm).  Pb+Pb 2024 requests FIVE z points
// -71.2 / -28.5 / -4.8 / 18.9 / 61.6 mm (x = -0.7, y = -0.6 mm always) x FOUR b intervals
// 0-5 / 5-9 / 9-12 / 12+ fm; the pbpb23 sample was one point, z = -3.3 mm, b = 0-5 fm.
// TEST SAMPLES ONLY (the full production is read by config set, OverlayPbPb24ConfigSet below).
// This returns the ONE configuration that exists on disk per conditions year: the reader
// chains exactly one config per (beam, slice). Combining several configs (b intervals carry
// different cross-section fractions; z points are to be averaged) is a physics decision the
// user takes when the other points arrive -- it must NOT become a glob here.
inline std::string FullSimOverlayConfigTag(int pbpb_year) {
    FullSimCheckPbPbYear(pbpb_year);
    return pbpb_year == 24 ? "vtxz-71_2mm_b0_5fm"    // r17864: vtx (-0.7,-0.6,-71.2) mm, ip0_5
                           : "vtxz-3_3mm_b0_5fm";    // r17618: vtx (-0.6,-0.4,-3.3) mm,  ip0_5
}

// PB+PB-2024 FULL-PRODUCTION CONFIGURATION GRID (docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md;
// request table in hijing_overlay_pbpb24_full_sample_skim.md). 5 pinned vertex z points x 4 HIJING b
// intervals. The FIRST "12+" production (HITS 860253 ip12p) generated b = 0 fm (skim doc R3; OBSOLETE, removed from the
// farm). The REGENERATED 12+ (b in [12, 26] fm, skim doc R6) re-uses the cfg tag b12pfm with merge tids
// >= OverlayPbPb24FirstValidIp12pTid() (the NTP throws on an older b12pfm tid). USER 2026-11-25 (D25,
// pbpb_overlay_full_efficiencies.md): 12+ joins the analysis config set "b0to12p" (4 b intervals, uniform 1/4 each).
// Vertex-z weight (user decision 2026-10-29, reconfirmed 2026-11-09): the production is UNIFORM in z;
// combined plots/products reweight to a Gaussian beam spot (mu = -4.8, sigma = 47.4 mm) with the
// fractions below, w_z = f_z / (N_z / N_g) per (beam, slice, b) group g, f renormalized over the z
// points present in g (PythiaAlgCoreT::InitInputFullsim_PythiaCore).
inline const std::vector<double>&      OverlayPbPb24VtxZmm()   { static const std::vector<double> v = {-71.2, -28.5, -4.8, 18.9, 61.6}; return v; }
inline const std::vector<std::string>& OverlayPbPb24VtxZTags() { static const std::vector<std::string> v = {"vtxz-71_2mm", "vtxz-28_5mm", "vtxz-4_8mm", "vtxz18_9mm", "vtxz61_6mm"}; return v; }
inline const std::vector<double>&      OverlayPbPb24VtxZFrac() { static const std::vector<double> v = {0.08, 0.23, 0.38, 0.23, 0.08}; return v; }
inline const std::vector<std::string>& OverlayPbPb24BTags()    { static const std::vector<std::string> v = {"b0_5fm", "b5_9fm", "b9_12fm", "b12pfm"}; return v; }
inline const std::vector<std::string>& OverlayPbPb24BLabels()  { static const std::vector<std::string> v = {"b 0-5 fm", "b 5-9 fm", "b 9-12 fm", "b > 12 fm"}; return v; }
// First valid b12pfm MERGE tid = the lowest merge of the RE-MERGED regenerated 12+ chains (ATLHI-668, skim doc R9; user 2026-12-09).
// Below it: the obsolete b = 0 production (merge tids <= 53440925, skim doc R3/R5) AND the regenerated 12+ on the OLD HIJING HITS
// (merge tids 53813027-53813069, same HIJING-pool bug as the old b 0-12 chains; superseded, deleted by production). Was 53813025
// (first regenerated pile tid) until 2026-12-09, which let the old-HITS 12+ through.
inline long long OverlayPbPb24FirstValidIp12pTid() { return 53867003; }
// Config set: "b0to12" = the 15 (z, b in {0-5, 5-9, 9-12}) configs; "b0to12p" = the 20 configs incl. b > 12 fm (D25);
// "b12p" = the 5 b > 12 fm configs alone (QA).
// Returns (z index, b index) pairs; the config tag is OverlayPbPb24VtxZTags()[iz] + "_" + OverlayPbPb24BTags()[ib].
inline std::vector<std::pair<int,int>> OverlayPbPb24ConfigSet(const std::string& set_name) {
    std::vector<int> bs;
    if (set_name == "b0to12") bs = {0, 1, 2};
    else if (set_name == "b0to12p") bs = {0, 1, 2, 3};
    else if (set_name == "b12p") bs = {3};
    else throw std::runtime_error("OverlayPbPb24ConfigSet: unknown set '" + set_name + "' (b0to12 | b0to12p | b12p)");
    std::vector<std::pair<int,int>> v;
    for (int ib : bs) for (int iz = 0; iz < (int)OverlayPbPb24VtxZTags().size(); ++iz) v.push_back({iz, ib});
    return v;
}
inline std::string OverlayPbPb24ConfigTag(int iz, int ib) { return OverlayPbPb24VtxZTags().at(iz) + "_" + OverlayPbPb24BTags().at(ib); }

// NTUP file tag, baked into the skimmed NTUP file names on disk
// (SkimCode/run_pythia_fullsim_HIJING_overlay/grid_sub*.sh, OUT_TAG).
// HIJING overlay: "FullSimHIJINGOverlayPbPb<yy>.<config>" -- the overlay is Pb+Pb (never pp)
// and the name says which conditions year and which production configuration the file is.
// Renamed 2026-09-17 from the legacy "FullSimHIJINGOverlayPP24" (the on-disk files were
// mv'd; the GRID datasets skimmed before that date keep the old name -- grid_monitor.sh
// still parses them but downloads to the LEGACY local name, so mv after any re-download).
// `pbpb_year` is ignored for every other sample type.
inline std::string FullSimSampleFileTag(FullSimSampleType t, int pbpb_year = 24) {
    switch (t) {
    case FullSimSampleType::pp:     return "FullSimPP24";
    case FullSimSampleType::hijing:
        return "FullSimHIJINGOverlayPbPb" + std::to_string(pbpb_year) + "." + FullSimOverlayConfigTag(pbpb_year);
    case FullSimSampleType::zmumu:  return "FullSimZmumuOverlayPP24";
    case FullSimSampleType::data:   return "FullSimDataOverlayPP24";
    // r17663: pp collisions reconstructed with the Pb+Pb-2023 conditions but NO overlay (no
    // HIJING, so no impact parameter): kept under its original skim name, distinguished by
    // the _r17663 suffix (grid_sub_r17663_nooverlay.sh). Not part of the overlay renaming.
    case FullSimSampleType::noovl:  return "FullSimHIJINGOverlayPP24_r17663";
    }
    throw std::runtime_error("FullSimSampleFileTag: unknown type");
}

// Output-file / plot-directory label.  The HIJING overlay simulates Pb+Pb collisions,
// never pp: the label carries the Pb+Pb CONDITIONS year (see FullSimSampleInputDir) --
// "hijing_overlay_pbpb23" for the r17618 / r17662 test sample (ConditionsRunNumber=460000),
// "hijing_overlay_pbpb24" for the r17864 test sample and the full production (= the NTuple-processing
// output STEM; products of the full production use FullSimOverlayProductLabel = ..._full).
inline std::string FullSimSampleLabel(FullSimSampleType t, int pbpb_year = 24) {
    switch (t) {
    case FullSimSampleType::pp:     return "pp24";
    case FullSimSampleType::hijing:
        FullSimCheckPbPbYear(pbpb_year);
        return "hijing_overlay_pbpb" + std::to_string(pbpb_year);
    case FullSimSampleType::zmumu:  return "zmumu_overlay_pp24";
    case FullSimSampleType::data:   return "data_overlay_pp24";
    case FullSimSampleType::noovl:  return "r17663_no_overlay";
    }
    throw std::runtime_error("FullSimSampleLabel: unknown type");
}

// ---------------------------------------------------------------------------------------------
// HIJING-OVERLAY FULL PRODUCTION AS THE PRODUCTION SAMPLE (user decision D39, 2026-11-11;
// docs/tracking/mu4_fine_q_eta_no_dr_scale.md D37/D39, hijing_overlay_pbpb24_full_sample_ntp_qa.md).
//
// CONFIG SET: every production chain reads ONE config set. Since 2026-12-16 "b0to12p" (5 vertex z x b 0-5/5-9/9-12/>12 fm,
// uniform 1/4; D25, first used on merging-record_frozen_20261215.txt -- hijing_overlay_full_rerun_20261215.md); was "b0to12"
// (2026-11-25 frozen-record pass, D23). Change HERE and in the shell twin pipelines/fullsim_sample_layout.sh
// (fullsim_overlay_ntp_set_suffix), together. Every product file name carries the set token, so the switch cannot
// silently mix a 3-interval and a 4-interval product.
inline const std::string& FullSimOverlayProductionConfigSet() {
    static const std::string s = "b0to12p";
    return s;
}
inline void FullSimCheckOverlaySample(bool is_test_sample, int pbpb_year) {
    FullSimCheckPbPbYear(pbpb_year);
    if (!is_test_sample && pbpb_year != 24)
        throw std::runtime_error("FullSimSampleType: the HIJING-overlay FULL production exists for Pb+Pb 2024 "
                                 "conditions only (got year " + std::to_string(pbpb_year)
                                 + "); the pbpb23 sample is a TEST sample (key overlay_test)");
}
// The NTuple-processing output token of the overlay sample = what PythiaAlgCoreT::FullsimAutoSuffix
// inserts for the config-set input: "" for the TEST samples, "_cfgset_b0to12p" for the FULL production.
inline std::string FullSimOverlayNtpSetSuffix(bool is_test_sample, int pbpb_year = 24) {
    FullSimCheckOverlaySample(is_test_sample, pbpb_year);
    if (is_test_sample) return "";
    (void)OverlayPbPb24ConfigSet(FullSimOverlayProductionConfigSet());   // validates the set name
    return "_cfgset_" + FullSimOverlayProductionConfigSet();
}
// NTuple-processing output file of a HIJING-overlay sample, composed in the order of
// PythiaAlgCoreT::OutputTreePathHook: stem + "_no_data_resonance_cuts" + <trig tokens> +
// <FullsimAutoSuffix: _cfgset_<set> [_mupt4]> + <extra> + ".root".
//   trig_tokens = "" | "_mc_trig" | "_reco_seeded";  mupt4 = the 4.0 GeV single-muon MC-trigger mode;
//   extra = "" | "_single_muon".  The per-slice "_kin<k>" files are NEVER read: chains read the hadd
//   (NTupleProcessingCode/hadd_pythia_fullsim_overlay_full_sample.sh).
inline std::string FullSimOverlayNtpFile(bool is_test_sample, int pbpb_year, const std::string& trig_tokens,
                                         bool mupt4, const std::string& extra) {
    return FullSimSampleInputDir(FullSimSampleType::hijing, is_test_sample, pbpb_year)
         + "muon_pairs_pythia_fullsim_" + FullSimSampleLabel(FullSimSampleType::hijing, pbpb_year)
         + "_no_data_resonance_cuts" + trig_tokens + FullSimOverlayNtpSetSuffix(is_test_sample, pbpb_year)
         + (mupt4 ? "_mupt4" : "") + extra + ".root";
}
// PRODUCT label of a HIJING-overlay sample (MC trig-eff / reco-eff products, plot leaves): the TEST
// samples keep "hijing_overlay_pbpb<yy>" (legacy products stay byte-identical); the FULL production is
// "hijing_overlay_pbpb24_full" (as pp24 / pp24_full), so a FULL product can never overwrite a TEST one
// even where only the label (not the directory) tells them apart. NOT the NTuple-processing stem
// (that is FullSimSampleLabel, identical for both, distinguished by directory + set token).
inline std::string FullSimOverlayProductLabel(bool is_test_sample, int pbpb_year = 24) {
    FullSimCheckOverlaySample(is_test_sample, pbpb_year);
    return FullSimSampleLabel(FullSimSampleType::hijing, pbpb_year) + (is_test_sample ? "" : "_full");
}

inline std::string FullSimSamplePlotDir(FullSimSampleType t, int pbpb_year = 24) {
    // Identical to the label today; kept as its own function because plot directories and file
    // labels are allowed to diverge (they did for the pp samples' _full suffix).
    return FullSimSampleLabel(t, pbpb_year);
}

// =============================================================================================
// PER-SAMPLE DIRECTORY LAYOUT (docs/tracking/fullsim_sample_dir_layout.md, user decision
// 2026-09-16). THE single source of truth for where a product lives inside a sample directory;
// nothing composes one of these subdirectory names anywhere else (the shell twin is
// Analysis/pipelines/fullsim_sample_layout.sh -- keep the two in step).
//
//   <sample>/                          raw NTUP, merging-record.txt, r-tag / AOD-AMI records,
//                                      grid-monitor state -- the SAMPLE itself (SkimCode-owned).
//                                      NO ami_info/ here: AMI weights are keyed by the Pythia
//                                      EVGEN and read from PythiaEvgenAmiDir (above), never from
//                                      a sample directory.
//     muon_pairs_*.root                ntuple-processing output        } FLAT, exactly like the
//     hists_pythia_ntuple_processing_* ntuple-processing histograms    } data directories
//     histograms_pythia_fullsim_*.root RDF hist-filling output         } (dimuon_data/pp_2024/)
//     mc_trig_eff/hists/               mc_trig_eff_hists_<label>*.root      FillMCTrigEffHists
//     mc_trig_eff/singles_fits/        single_mu_effcy_pT_fit_mc_<label>*   FitMCSinglesEffcy
//     mc_trig_eff/dr_correction/       dr_correction_plateaus_* / _fits_*   plot_mc_trig_eff,
//                                                                           fit_dr_corrections
//     mc_trig_eff/pair_eff/            pair_trig_eff_<label>*.root          FillMCTrigEffPairEff
//     mc_trig_eff/closure/             mc_trig_eff_closure_<label>*.root    FillMCTrigEffClosure
//     reco_eff/                        pair_reco_eff_<label>.root           build_pp24_fullsim_pair_reco_eff
//     plots/                           per-sample plots (reco-eff, det-response, kn tables, ...)
//     backup/                          *.bak_<date> copies -- NEVER read by code
//     logs/                            pipeline / farm logs
//
// MC-ONLY derived products go into subtrees; the ntuple-processing and hist-filling outputs stay
// flat because that is the layout of the DATA directories and one convention is easier to keep
// than two. Producers create their subdirectory (mkdir -p / gSystem->mkdir(..., kTRUE)).
inline std::string FullSimMCTrigEffDir(const std::string& sample_dir)           { return sample_dir + "mc_trig_eff/"; }
inline std::string FullSimMCTrigEffHistsDir(const std::string& sample_dir)      { return sample_dir + "mc_trig_eff/hists/"; }
inline std::string FullSimMCTrigEffSinglesFitDir(const std::string& sample_dir) { return sample_dir + "mc_trig_eff/singles_fits/"; }
inline std::string FullSimMCTrigEffDrCorrDir(const std::string& sample_dir)     { return sample_dir + "mc_trig_eff/dr_correction/"; }
inline std::string FullSimMCTrigEffPairEffDir(const std::string& sample_dir)    { return sample_dir + "mc_trig_eff/pair_eff/"; }
inline std::string FullSimMCTrigEffClosureDir(const std::string& sample_dir)    { return sample_dir + "mc_trig_eff/closure/"; }
inline std::string FullSimRecoEffDir(const std::string& sample_dir)             { return sample_dir + "reco_eff/"; }
inline std::string FullSimPlotsDir(const std::string& sample_dir)               { return sample_dir + "plots/"; }
inline std::string FullSimBackupDir(const std::string& sample_dir)              { return sample_dir + "backup/"; }
inline std::string FullSimLogsDir(const std::string& sample_dir)                { return sample_dir + "logs/"; }

// The MC single-muon mu4 turn-on fit file (FitMCSinglesEffcy). The sample LABEL is part of the
// basename (mc_trigger_efficiency.md RW 3c): before 2026-09-16 the basename was identical across
// pp24 / overlay / noovl and only the directory told them apart, so a wrong directory would have
// silently overwritten a sibling. `corr_suffix` = "" | "_corrected" | "_corrected_sfclosure";
// `wp_suffix` = "" (Tight) | "_medium_wp".
inline std::string FullSimMCSinglesFitFile(const std::string& sample_dir, const std::string& label,
                                           const std::string& corr_suffix, const std::string& wp_suffix) {
    return FullSimMCTrigEffSinglesFitDir(sample_dir) + "single_mu_effcy_pT_fit_mc_" + label
         + corr_suffix + wp_suffix + ".root";
}
