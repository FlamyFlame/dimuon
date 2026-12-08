// =================================================================================================
// build_pp24_fullsim_pair_reco_eff.C
//
// Persist the PAIR reconstruction efficiency eps_reco(pair pT, pair eta, dR) that the
// pp24 cross-section applies, from the pp24-condition Pythia fullsim RDF hist-filling output.
//
// WHY THIS FILE EXISTS. Until now the fullsim reco-efficiency chain produced PNGs only -- there was
// no persisted efficiency product anywhere, so the cross-section had to fall back on the Run-2
// single-muon PLACEHOLDER (eps_1*eps_2, no dR dependence;
// docs/tracking/reco_eff_placeholder_run2.md). This macro writes the ROOT product the
// cross-section reads through Utilities/PairRecoEffEvaluator.h.
//
// DEFINITION (docs/tracking/pair_reco_eff_gap_acceptance.md Physics Procedure §2, 2026-09-17;
// supersedes pp24_crossx_rerun_2026_08.md 3d):
//
//   eps_reco(cell) = N[ truth OS pair in the TRUTH signal region, both muons reco-matched, pair
//                       passes the WP, and the RECO pair passes the DATA signal selection: mass
//                       window, pair pT, the fiducial gap windows on RECO q*eta of both muons and
//                       RECO |eta^pair| < 2.2 ]
//                  / N[ truth OS pair in the TRUTH signal region: truth mass window and truth
//                       pair pT ONLY -- NO gap cut of any kind on the truth leg ]
//
// OS pair = ALL truth opposite-sign pairs, any origin (PairRecoEffDefinition::CategoryRdfTag() =
// `_op`; was `_single_b` = from_same_b until 2026-10-06 -- the origin test found no cell-level
// difference in populated cells and `_op` adds 18 % effective statistics;
// docs/tracking/pair_reco_eff_origin_test_and_views.md R1, D3). The category is written into the
// product as a TNamed marker so the plotter labels it from the file, never from a guess.
// Numerator and denominator are the `_op_pass_{tight,medium}_and_signal_truth_and_reco` and
// `_op_pass_signal_truth` filters of RDFBasedHistFillingPythiaFullsim, binned in TRUTH
// kinematics on the CANONICAL coarse axes and weighted by the MC event weight. The gap cuts are
// DETECTOR-ACCEPTANCE cuts, not signal cuts, so their loss is carried HERE, differentially: a
// truth pair whose reconstructed muon lands in a gap window, or whose reconstructed |eta^pair|
// crosses 2.2, is in the denominator and not in the numerator. There is NO separate eps_acc.
// A truth pair with |eta^pair| >= 2.2 falls in the eta-axis overflow of BOTH legs (the coarse
// axis tiles the data's surviving region) and enters no cell and no fallback -- it is bin
// migration into the measured range, handled by the detector-response step, not here.
//
// The input file MUST carry the `pair_reco_eff_definition` TNamed marker written by the filler
// on/after 2026-09-17: the histogram NAMES did not change when the denominator lost the truth
// gap cuts, so a stale file would silently deliver the old fiducial definition. Refused.
//
// TWO FALLBACK LEVELS ARE WRITTEN ALONGSIDE THE 3D MAP, and they are not optional. The three
// variables are strongly correlated inside the signal region (dR ~< 2 m_uu / pT^pair, so high
// pair pT forces small dR): about half of the 3D cells have NO denominator at all (measured: 143 of 288 empty, plus one
// cell with a denominator but no reconstructed pair, so 144 of 288 deliver no efficiency). A pair landing
// in one of those must not be left uncorrected -- w_reco = 1 would be a silent, one-sided bias.
// So the evaluator falls back, per pair and counted:
//     3D cell  ->  the dR-INTEGRATED efficiency of the same (pair pT, pair eta) cell
//              ->  the INCLUSIVE efficiency of the whole signal region.
//
// Sample: BuildPairRecoEffTruthBinned(const PairRecoEffSample&) is the shared core
// (pair_reco_eff_sample_cfg.h); the pp24 entry point below runs it on "pp_full" / "pp" with the
// unchanged paths. HIJING overlay, per FCal centrality bin: build_overlay_fullsim_pair_reco_eff.C
// (legs `..._op_ctr<lo>_<hi>_*` of the overlay RDF file, output
// reco_eff/pair_reco_eff_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root).
//
// Usage:  root -l -b -q 'build_pp24_fullsim_pair_reco_eff.C+()'
//         root -l -b -q 'build_pp24_fullsim_pair_reco_eff.C+(false)'   // TEST sample instead
// =================================================================================================

#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <TFile.h>
#include <TSystem.h>   // gSystem->mkdir for the reco_eff/ subtree
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TParameter.h>

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"   // the fiducial-cut expressions, for provenance
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"   // sample dir + reco_eff/ layout
#include "../trig_effcy/mc_based/dr_correction_sample_cfg.h"          // DrCorrPairRecoEffFile: the ONE name
#include "../../Utilities/PairEtaPanelBins.h"
#include "../../Utilities/PairRecoEffDefinition.h"   // the definition marker: refused if absent
#include "pair_reco_eff_sample_cfg.h"                 // sample selector + the chain's file names

namespace {

// std::to_string on a float always yields six decimals ("2.200000"); the provenance string is
// read by people, so trim the trailing zeros.
std::string FormatEdge(float v)
{
    std::string s = std::to_string(v);
    s.erase(s.find_last_not_of('0') + 1);
    if (!s.empty() && s.back() == '.') s.pop_back();
    return s;
}

const std::string kBase =
    std::string("h_truth_dr_effcy_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse")
    + PairRecoEffDefinition::CategoryRdfTag();

TH3D* Get3D(TFile* f, const std::string& name)
{
    auto* h = dynamic_cast<TH3D*>(f->Get(name.c_str()));
    if (!h) {
        std::cerr << "build_pp24_fullsim_pair_reco_eff: MISSING " << name << " in "
                  << f->GetName() << "\n  -- rerun the fullsim RDF hist filling "
                     "(pipelines/pipeline_pythia_fullsim_pp.sh, stage 5) after the "
                     "2026-08-17 binning addition." << std::endl;
        return nullptr;
    }
    return h;
}

}  // namespace

int BuildPairRecoEffTruthBinned(const PairRecoEffSample& S)
{
    // Input: the RDF hist-filling output, flat at the sample root. Output: the reco_eff/ subtree
    // (FullSimSampleType.h "PER-SAMPLE DIRECTORY LAYOUT"); for pp named by the SAME helper the crossx
    // stage reads it back with (DrCorrPairRecoEffFile -- asserted in GetPairRecoEffSample).
    const std::string in_path  = S.hist_path;
    const std::string out_path = S.TruthBinnedFile();
    std::cout << "[io] input " << in_path << "\n[io] output " << out_path << std::endl;
    gSystem->mkdir(gSystem->DirName(out_path.c_str()), kTRUE);

    std::unique_ptr<TFile> fin(TFile::Open(in_path.c_str(), "READ"));
    if (!fin || fin->IsZombie()) {
        std::cerr << "build_pp24_fullsim_pair_reco_eff: cannot open " << in_path << std::endl;
        return 1;
    }
    if (S.evgeo_weighted) OverlayEvGeo::RequireStamp(fin.get(), "build truth-binned pair reco eff (RDF hist file)");   // D26

    // Definition guard (see the header). BEFORE any output is touched.
    {
        auto* def = dynamic_cast<TNamed*>(fin->Get(PairRecoEffDefinition::Key()));
        const std::string expect = PairRecoEffDefinition::Value();
        if (!def || std::string(def->GetTitle()) != expect) {
            std::cerr << "build_pp24_fullsim_pair_reco_eff: " << in_path << " carries "
                      << (def ? "a DIFFERENT" : "NO") << " '"
                      << PairRecoEffDefinition::Key()
                      << "' marker -- its *_pass_signal_truth* legs are not the current definition"
                         " (truth denominator WITHOUT gap cuts). Rerun the fullsim RDF hist filling"
                         " (pipelines/pipeline_pythia_fullsim_pp.sh, stage 5).\n  expected: " << expect
                      << "\n  found   : " << (def ? def->GetTitle() : "(none)") << std::endl;
            return 4;
        }
    }

    TH3D* h_den = Get3D(fin.get(), std::string(kBase) + S.ctr_tag + "_pass_signal_truth");
    if (!h_den) return 2;

    // The provenance written at the end CLAIMS this file is celled on
    // CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap and carries the pair-level window
    // |eta^pair| < ParamsSet::pair_eta_fiducial_max. Check that here, in the WRITER -- both
    // consumers (PairRecoEffEvaluator, plot_pp24_fullsim_pair_reco_eff.cxx) do verify the axis,
    // but only after a mislabelled file already exists. A writer must not stamp a claim its own
    // axis contradicts. h_den's Y axis IS the 9-bin panel axis, so panel i <-> bin i+1.
    // BEFORE the RECREATE, deliberately: throwing after it would destroy a good previous output
    // and leave a partial one in its place.
    {
        const CommonEffcyConfig eff_cfg{};
        const auto& panels = eff_cfg.pair_eta_proj_ranges_coarse_incl_gap;
        PairEtaPanels::CheckPanelsMatchFiducialCut();
        for (std::size_t i = 0; i < panels.size(); ++i)
            PairEtaPanels::CheckAxisAligned(h_den->GetYaxis(), panels[i],
                                            static_cast<int>(i) + 1, static_cast<int>(i) + 1,
                                            "build_pp24_fullsim_pair_reco_eff");
    }

    std::unique_ptr<TFile> fout(TFile::Open(out_path.c_str(), "RECREATE"));

    for (const std::string wp : {std::string("tight"), std::string("medium")}) {
        TH3D* h_num = Get3D(fin.get(),
                            std::string(kBase) + S.ctr_tag + "_pass_" + wp + "_and_signal_truth_and_reco");
        if (!h_num) { fout->Close(); return 3; }

        // ---- 3D map ----------------------------------------------------------------------
        auto* eff = static_cast<TH3D*>(h_num->Clone(("h_pair_reco_eff_" + wp).c_str()));
        eff->SetDirectory(nullptr);
        eff->Divide(h_num, h_den, 1.0, 1.0, "B");
        eff->SetTitle(("OS pair reco efficiency, " + wp
                     + " WP;p_{T}^{pair,truth} [GeV];#eta^{pair,truth};#DeltaR^{truth}").c_str());

        // ---- dR-integrated 2D fallback ---------------------------------------------------
        h_num->SetName(("num3d_" + wp).c_str());
        h_den->SetName("den3d");
        auto* n2 = static_cast<TH2D*>(h_num->Project3D("yx"));   // -> "num3d_<wp>_yx"
        auto* d2 = static_cast<TH2D*>(h_den->Project3D("yx"));   // -> "den3d_yx"
        auto* eff2 = static_cast<TH2D*>(n2->Clone(("h_pair_reco_eff_" + wp + "_dr_integrated").c_str()));
        eff2->SetDirectory(nullptr);
        eff2->Divide(n2, d2, 1.0, 1.0, "B");
        eff2->SetTitle(("OS pair reco efficiency, dR-integrated, " + wp
                      + " WP;p_{T}^{pair,truth} [GeV];#eta^{pair,truth}").c_str());

        // ---- inclusive scalar fallback ---------------------------------------------------
        const double N = h_num->Integral(), D = h_den->Integral();
        const double eff_incl = (D > 0.) ? N / D : -1.0;

        // ---- census, so the placeholder fraction is never invisible ----------------------
        int n_cells = 0, n_empty = 0, n_empty2 = 0, n_cells2 = 0;
        double w_in_empty = 0., w_tot = 0.;
        for (int ix = 1; ix <= eff->GetNbinsX(); ++ix)
            for (int iy = 1; iy <= eff->GetNbinsY(); ++iy) {
                for (int iz = 1; iz <= eff->GetNbinsZ(); ++iz) {
                    ++n_cells;
                    const double d = h_den->GetBinContent(ix, iy, iz);
                    w_tot += d;
                    // "No measure" = the cell delivers no usable efficiency: either the truth
                    // denominator is empty, or it is populated but nothing was reconstructed
                    // there. Both route to the dR-integrated fallback; the SECOND kind is the
                    // one that costs signal, so its denominator weight is tracked separately.
                    if (d <= 0.) { ++n_empty; }
                    else if (eff->GetBinContent(ix, iy, iz) <= 0.) { ++n_empty; w_in_empty += d; }
                }
                ++n_cells2;
                if (d2->GetBinContent(ix, iy) <= 0.) ++n_empty2;
            }

        std::cout << "\n=== eps_reco, " << wp << " WP ===\n"
                  << "  3D cells                 : " << n_cells << " (" << eff->GetNbinsX()
                  << " pair pT x " << eff->GetNbinsY() << " pair eta x " << eff->GetNbinsZ()
                  << " dR)\n"
                  << "  3D cells with no measure : " << n_empty << "  ("
                  << (n_cells ? 100.0 * n_empty / n_cells : 0.0) << " % of cells) -> dR-integrated"
                     " fallback\n"
                  << "  2D (pT,eta) cells empty  : " << n_empty2 << " of " << n_cells2
                  << " -> inclusive fallback\n"
                  << "  MC denominator weight in an empty 3D cell : "
                  << (w_tot > 0. ? 100.0 * w_in_empty / w_tot : 0.0) << " %\n"
                  << "  INCLUSIVE eps_reco       : " << eff_incl << std::endl;

        fout->cd();
        eff->Write();
        eff2->Write();
        TParameter<double> p_incl(("pair_reco_eff_inclusive_" + wp).c_str(), eff_incl);
        p_incl.Write();
        // Keep the raw ingredients in the same file: a consumer that wants a different error
        // treatment must not have to guess which histograms these came from.
        h_num->Clone(("h_pair_reco_eff_num_" + wp).c_str())->Write();
        n2->Clone(("h_pair_reco_eff_num2d_" + wp).c_str())->Write();
    }

    fout->cd();
    h_den->Clone("h_pair_reco_eff_denom")->Write();
    if (S.evgeo_weighted) TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();   // D26 provenance
    static_cast<TH2D*>(h_den->Project3D("yx"))->Clone("h_pair_reco_eff_denom2d")->Write();
    TNamed prov("provenance",
                (std::string(PairRecoEffDefinition::CategoryValue()) + ": pair reco efficiency INCLUDING the detector-gap acceptance: the gap "
                 "cuts (ParamsSet::single_mu_fiducial_gap_cuts on both muons PLUS the pair-level "
                 "window |eta^pair| < " + FormatEdge(ParamsSet::pair_eta_fiducial_max)
                 + ") are applied on the RECO leg only; the truth denominator carries the signal "
                   "cuts only (mass window, pair pT). NO separate eps_acc is to be applied. "
                   "source " + in_path
                 + "; axes = ParamsSet::pair_pt_coarse_bins x "
                   "CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap x "
                   "RDFBasedHistFillingPythia::dr_bins_edges_for_reco_effcy; "
                   "docs/tracking/pair_reco_eff_gap_acceptance.md").c_str());
    prov.Write();
    // The input's definition marker travels with the product, so a consumer can tell which
    // denominator built it without opening the histogram file.
    TNamed(PairRecoEffDefinition::Key(),
           PairRecoEffDefinition::Value()).Write();
    TNamed(PairRecoEffDefinition::CategoryKey(),
           PairRecoEffDefinition::CategoryValue()).Write();
    if (S.is_overlay)
        TNamed(S.class_key.c_str(), (S.ClassProvenance() + ": " + S.ClassRangeText()
                                     + (S.truth_legs_in_migration ? " (legs " + S.ctr_tag + " of the migration file, DD4)"
                                                                  : " (RDF legs " + S.ctr_tag + ")")).c_str()).Write();
    fout->Close();

    std::cout << "\nWrote " << out_path << std::endl;
    return 0;
}

int build_pp24_fullsim_pair_reco_eff(bool use_full_sample = true)
{
    // pp24 TEST = "pp", FULL = "pp_full".
    return BuildPairRecoEffTruthBinned(GetPairRecoEffSample(use_full_sample ? "pp_full" : "pp"));
}
