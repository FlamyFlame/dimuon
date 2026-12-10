// =================================================================================================
// build_pp24_fullsim_pair_reco_eff_reco_binned.C
//
// The RECO-BINNED pair reco efficiency of the 3D bin-by-bin correction in (pair pT, eta^pair,
// m_mumu), docs/tracking/pair_reco_eff_bin_by_bin_reco_binned.md Physics Procedure §2, §3a:
//
//   eps^reco_j = N[R_j] / N[T_j]   (numerator binned in RECO, denominator in TRUTH, same axes;
//                                   N[R_j] = R^all_j: truth ANYWHERE incl. out-of-T migration-in, corrected by the
//                                   1/eps weight (user decision D11 2026-11-23, REVERTS D7); NOT capped)
//   Truth eta^pair REWEIGHTING (pp_full, env PAIR_RECO_EFF_RW = rw_smooth | rw_interp; pp_reco_eff_pair_eta_reweighting.md
//   D10): read from the migration file filled with the same switch (TNamed "reweight" checked); products _<version>.
//
// Input : reco_eff/pair_bin_migration_pp24_full.root (fill_pp24_fullsim_pair_bin_migration.C), built
//         from the ntuple-processing output with the RDF class's expression builders. Its cell
//         index histograms are re-verified here: cell count vs the canonical axes, the 1D axis
//         histograms' edges vs the canonical source, the definition TNamed, and N[T], N[T and R]
//         re-closed cell by cell against the RDF-class 3D legs of the CURRENT fullsim hist file.
// Output: reco_eff/pair_reco_eff_reco_binned_pp24_full.root, per WP (tight, medium):
//   h_eps_reco_binned_<wp>                    TH3D eps^reco (pT, eta^pair, m), errors per reco_binned_cells.h
//   h_eps_reco_binned_<wp>_minv_integrated    TH2D eps^reco (pT, eta^pair) = sum_m R / sum_m T (A over the column)
//   eps_reco_binned_inclusive_<wp>            TParameter<double> (+ _err)
//   h_NR_<wp>, h_NT (TH3D, Sum w^2 kept), h_NA_<wp> (TH3D diagonal M_jj), h_NF_<wp> (out-of-T feed-in, info)
//   + definition marker (PairRecoEffRecoBinnedDefinition) and the input path.
//   PAIR-pT AXIS = PairRecoEffSample::pt_edges (pp_full: ParamsSet::pair_pt_reco_effcy_bins, finer low-pT bins;
//   overlay FULL: pair_pt_reco_effcy_bins (D17); overlay_test / opt-in _ptcoarse: pair_pt_coarse_bins), TNamed "pair_pt_binning"; must equal the migration file's.
//   pp_full AND the FULL overlay on its fine axis (D17) (docs/tracking/pair_reco_eff_fine_low_pt_interp.md D2/D3): pair-pT interpolation nodes
//   h_lnpt_node_<wp> (TH3D) / h_lnpt_node_<wp>_minv_integrated (TH2D) = sum_R w ln(reco pT) / N[R] per cell (R = the
//   D11 numerator population R^all, h_cell_minv_Rlnpt_<wp>) + the PairRecoEffRecoBinnedDefinition::InterpKey marker -> the evaluator
//   interpolates in ln pT. The eps cell values are unchanged by this.
//
// SF mode (with_sf = true; docs/tracking/crossx_raa_reco_binned_propagation_20261013.md §2, §3b):
//   input  reco_eff/pair_reco_sf_cells_<product_label>.root (fill_pp24_fullsim_pair_reco_sf_cells.C; its unweighted
//          cells were verified identical to the migration file there), cell set "sf_<wp>" = R, TR, M weighted
//          by w*SF_1*SF_2, T without SF; output reco_eff/pair_reco_eff_reco_binned_sf_<product_label>.root with the
//          same keys and the ValueSF marker. Value = N^SF[R]/N[T] (exact); error = the MC-only A/B/D RELATIVE
//          error carried over (see the RatioOverCells lambda below).
//   Since 2026-11-24 (pp_crossx_propagation_202611.md D1): SF_2024, fine pT axis + ln-pT interpolation nodes (SF-weighted R),
//   D11 numerator, and the three versions none / rw_smooth / rw_interp (PAIR_RECO_EFF_RW). This is the pp24 crossx input.
//
// Sample: BuildPairRecoEffRecoBinned(const PairRecoEffSample&, bool with_sf) is the shared core
// (../pair_reco_eff_sample_cfg.h); the pp24 entry point below runs it on "pp_full" with the unchanged
// paths. HIJING overlay, per FCal centrality bin: build_overlay_fullsim_pair_reco_eff_reco_binned.C
// (input pair_bin_migration_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root, closure against the `_ctr<lo>_<hi>`
// RDF legs, output pair_reco_eff_reco_binned_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root). SF mode for the overlay: FULL sample on
// its fine pT axis only (PairRecoEffSample::SFAllowed; input fill_overlay_fullsim_pair_reco_sf_cells.C, which carries the D26
// event-geometry stamp and the centrality TNamed of the migration file it was verified against; TEST samples / _ptcoarse refuse).
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'build_pp24_fullsim_pair_reco_eff_reco_binned.C+'            (MC only)
//   root -l -b -q 'build_pp24_fullsim_pair_reco_eff_reco_binned.C+(true)'      (SF-corrected)
// =================================================================================================
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../Utilities/PairRecoEffRecoBinnedEvaluator.h"
#include "reco_binned_cells.h"
#include "../pair_reco_eff_sample_cfg.h"
#include "../../../Utilities/PairEtaReweightEvaluator.h"


void BuildPairRecoEffRecoBinned(const PairRecoEffSample& S, bool with_sf)
{
    if (with_sf && !S.SFAllowed())
        throw std::runtime_error("BuildPairRecoEffRecoBinned: with_sf is defined for pp_full and the FULL overlay (fine pT axis) only, not '"
                                 + S.key + "' / " + S.pt_binning_name);
    using EV = PairRecoEffRecoBinnedEvaluator;
    const std::vector<double> ept = S.pt_edges, eeta = EV::EtaEdges(), em = EV::MinvEdges();
    // D3: interpolation for the pp24 MC-only product; the FULL overlay gets the SAME procedure (fine axis + ln-pT
    // interpolation) on its default fine axis (pbpb_overlay_full_efficiencies.md D17); opt-in _ptcoarse stays cell-wise
    // overlay_ntrk (N_trk^{HI Tight} classes, same FULL production + fine axis): same interpolation (pbpb_reco_eff_ntrk_binning.md R4
    // "ptfine3D_m_interp (nominal)"; the key was missing here until 2026-12-10, crossx_raa_propagation_20261210.md DD6)
    const bool write_nodes = (S.key == "pp_full")
                          || ((S.key == "overlay" || S.key == "overlay_ntrk") && S.pt_binning_name == "pair_pt_reco_effcy_bins");
    const int npt = ept.size() - 1, neta = eeta.size() - 1, nm = em.size() - 1;

    const std::string reco_dir   = S.reco_dir;
    const std::string in_path    = with_sf ? S.SFCellsFile()
                                           : S.MigrationFile();
    const std::string hist_path  = S.hist_path;
    const std::string ntup_path  = S.ntup_path;
    const std::string out_path   = with_sf ? S.RecoBinnedSFFile()
                                           : S.RecoBinnedFile();
    std::cout << "[io] input " << in_path << "\n[io] closure hists " << hist_path << "\n[io] output " << out_path << "\n";
    const std::string set_prefix = with_sf ? "sf_" : "";   // cell set read by LoadMigrationCells

    std::unique_ptr<TFile> fin(TFile::Open(in_path.c_str(), "READ"));
    if (!fin || fin->IsZombie()) throw std::runtime_error("cannot open " + in_path);

    // ---- provenance checks of the migration file ----
    auto* tin = dynamic_cast<TNamed*>(fin->Get("input"));
    if (!tin || std::string(tin->GetTitle()) != ntup_path)
        throw std::runtime_error("migration file input is not the current ntuple: "
                                 + std::string(tin ? tin->GetTitle() : "none"));
    auto* tdef = dynamic_cast<TNamed*>(fin->Get("definition"));
    if (!with_sf && (!tdef || std::string(tdef->GetTitle()).find("R = pair_pass_<wp> && pass_signal_reco") == std::string::npos
              || std::string(tdef->GetTitle()).find("category = all truth OS pairs (_op)") == std::string::npos))
        throw std::runtime_error("migration file definition TNamed missing/unexpected");
    if (with_sf && (!tdef || std::string(tdef->GetTitle()).find("SF_2024 of MuonRecoSFMap") == std::string::npos))
        throw std::runtime_error("SF cells file definition TNamed missing/unexpected");
    if (S.evgeo_weighted) OverlayEvGeo::RequireStamp(fin.get(), with_sf ? "BuildPairRecoEffRecoBinned (SF cells file)"
                                                                      : "BuildPairRecoEffRecoBinned (migration file)");   // D26
    if (S.is_overlay) {   // the migration file must be the SAME centrality bin
        auto* tc = dynamic_cast<TNamed*>(fin->Get(S.class_key.c_str()));
        const std::string want = S.ClassProvenance();
        if (!tc || std::string(tc->GetTitle()).rfind(want, 0) != 0)
            throw std::runtime_error("migration file centrality TNamed missing/different, expected '" + want + "'");
    }
    {
        FileStat_t s_in, s_nt;
        gSystem->GetPathInfo(in_path.c_str(), s_in);
        gSystem->GetPathInfo(ntup_path.c_str(), s_nt);
        if (s_in.fMtime < s_nt.fMtime) throw std::runtime_error("cell file is OLDER than the ntuple -- refill it");
        std::cout << "[provenance] migration file mtime " << s_in.fMtime << " > ntuple mtime " << s_nt.fMtime << "\n";
    }
    auto axis_of = [&](const std::string& n) {
        auto* h = dynamic_cast<TH1D*>(fin->Get(n.c_str()));
        if (!h) throw std::runtime_error("missing " + n);
        return h->GetXaxis();
    };
    {   // the cell file's pair-pT binning must be the sample's (absent = written before 2026-10-30 = coarse)
        auto* tb = dynamic_cast<TNamed*>(fin->Get("pair_pt_binning"));
        const std::string b = tb ? tb->GetTitle() : "pair_pt_coarse_bins";
        if (b != S.pt_binning_name)
            throw std::runtime_error("cell file pair_pt_binning '" + b + "' != sample's '" + S.pt_binning_name + "' -- refill it");
    }
    EV::CheckAxis(axis_of("h_pair_pt_T"),  ept,  "pair-pT",  in_path);
    if (!with_sf) {   // the SF cells file carries only the pT axis histogram (cells are re-verified there)
        EV::CheckAxis(axis_of("h_pair_eta_T"), eeta, "pair-eta", in_path);
        EV::CheckAxis(axis_of("h_minv_T"),     em,   "m_mumu",   in_path);
    }
    {   // the migration file's truth eta^pair weighting must be the sample's (absent = written before 2026-11-23 = none)
        auto* tr = dynamic_cast<TNamed*>(fin->Get("reweight"));
        const std::string got = tr ? std::string(tr->GetTitle()) : "none";
        const std::string want = S.rw_version.empty() ? "none" : S.rw_version + " " + PairEtaReweightFile(S.rw_version, true);
        if (got != want)
            throw std::runtime_error("migration file reweight '" + got + "' != requested '" + want + "' -- refill it");
        if (!tr) throw std::runtime_error("migration file has no 'reweight' TNamed (pre-D11 file) -- refill it");
    }
    if (S.rw_version.empty()) {   // re-close against the CURRENT RDF-class hist file (unweighted legs: only without reweighting)
        std::unique_ptr<TFile> fh(TFile::Open(hist_path.c_str(), "READ"));
        if (!fh || fh->IsZombie()) throw std::runtime_error("cannot open " + hist_path);
        const std::string b3 = "h_truth_minv_effcy_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse_op" + S.ctr_tag;
        auto cell = [&](const std::string& n) {
            auto* h = dynamic_cast<TH1D*>(fin->Get(n.c_str()));
            if (!h) throw std::runtime_error("missing " + n + " in " + in_path);
            return h; };
        CompareCellsSummedToTH3(fh.get(), cell("h_cell_minv_T"), b3 + "_pass_signal_truth", "h_cell_minv_T", ept, neta, nm);
        for (const std::string wp : {"tight", "medium"})   // unweighted TR (present in both input files)
            CompareCellsSummedToTH3(fh.get(), cell("h_cell_minv_TR_" + wp), b3 + "_pass_" + wp + "_and_signal_truth_and_reco",
                                    "h_cell_minv_TR_" + wp, ept, neta, nm);
    }

    TFile fout(out_path.c_str(), "RECREATE");
    auto make3 = [&](const std::string& n, const std::string& t) {
        auto* h = new TH3D(n.c_str(), t.c_str(), npt, ept.data(), neta, eeta.data(), nm, em.data());
        h->SetDirectory(nullptr);
        h->Sumw2();
        return h;
    };
    auto make2 = [&](const std::string& n, const std::string& t) {
        auto* h = new TH2D(n.c_str(), t.c_str(), npt, ept.data(), neta, eeta.data());
        h->SetDirectory(nullptr);
        h->Sumw2();
        return h;
    };
    const std::string ax3 = ";reco/truth p_{T}^{pair} [GeV];#eta^{pair};m_{#mu#mu} [GeV]";

    bool wrote_T = false;
    for (const std::string wp : {"tight", "medium"}) {
        const MigrationCells C  = LoadMigrationCells(fin.get(), set_prefix + wp, npt, neta, nm);
        const MigrationCells Cu = LoadMigrationCells(fin.get(), wp, npt, neta, nm);   // unweighted (== C if !with_sf)
        // Value: (A+B)/(A+D) == N[R_S]/N[T_S] algebraically, so the SF-weighted R over the unweighted T is exact.
        // Error: the A/B/D propagation assumes ONE weight per pair in numerator and denominator, which SF-on-R
        // breaks; the SF product is ~constant inside a cell (rms 0.025 per muon), so the MC-only RELATIVE error
        // is carried over: err_SF = eps_SF * err_MC / eps_MC.
        auto RatioOverCells = [&](const MigrationCells&, const std::vector<int>& cells) {
            CellRatio r = ::RatioOverCells(C, cells);
            if (with_sf && r.measured) {
                const CellRatio u = ::RatioOverCells(Cu, cells);
                r.err = u.measured && u.eps > 0 ? r.eps * u.err / u.eps : 0.0;
            }
            return r;
        };
        TH3D* heps = make3("h_eps_reco_binned_" + wp, "#varepsilon^{reco}_{j} = N[R_{j}]/N[T_{j}]" + ax3);
        TH3D* hNR  = make3("h_NR_" + wp, "N[R_{j}] (reco cell, truth anywhere, D11)" + ax3);
        TH3D* hNF  = make3("h_NF_" + wp, "N[F_{j}] (reco cell, truth outside T: migration-in part of N[R_{j}])" + ax3);
        TH3D* hNA  = make3("h_NA_" + wp, "M_{jj} = N[T_{j} #wedge R_{j}]" + ax3);
        TH3D* hNT  = make3("h_NT", "N[T_{j}] (truth cell)" + ax3);
        TH2D* h2   = make2("h_eps_reco_binned_" + wp + "_minv_integrated", ";p_{T}^{pair} [GeV];#eta^{pair}");
        TH3D* hU   = make3("h_lnpt_node_" + wp, "pair-p_{T} interpolation node <ln p_{T}^{reco}>_{R_{j}}" + ax3);
        TH2D* hU2  = make2("h_lnpt_node_" + wp + "_minv_integrated", ";p_{T}^{pair} [GeV];#eta^{pair}");
        TH1D* hLn  = write_nodes ? dynamic_cast<TH1D*>(fin->Get(("h_cell_minv_Rlnpt_" + set_prefix + wp).c_str())) : nullptr;
        if (write_nodes && (!hLn || hLn->GetNbinsX() != npt * neta * nm))
            throw std::runtime_error("missing/mis-sized h_cell_minv_Rlnpt_" + wp + " in " + in_path + " -- refill the migration file");
        int n_gt1 = 0, n_meas = 0, n_unmeas_T = 0, n_unmeas_R = 0;
        double max_eps = 0, min_eps = 1e9;
        for (int i = 0; i < npt; ++i)
            for (int j = 0; j < neta; ++j) {
                for (int k = 0; k < nm; ++k) {
                    const int c = C.Cell(i, j, k);
                    const CellRatio r = RatioOverCells(C, {c});
                    hNR->SetBinContent(i + 1, j + 1, k + 1, r.nR); hNR->SetBinError(i + 1, j + 1, k + 1, std::sqrt(r.s2R));
                    hNT->SetBinContent(i + 1, j + 1, k + 1, r.nT); hNT->SetBinError(i + 1, j + 1, k + 1, std::sqrt(r.s2T));
                    hNA->SetBinContent(i + 1, j + 1, k + 1, r.nA); hNA->SetBinError(i + 1, j + 1, k + 1, std::sqrt(r.s2A));
                    hNF->SetBinContent(i + 1, j + 1, k + 1, r.nF);
                    if (!r.measured) {
                        if (r.nT <= 0) ++n_unmeas_T; else ++n_unmeas_R;
                        continue;
                    }
                    ++n_meas;
                    heps->SetBinContent(i + 1, j + 1, k + 1, r.eps);
                    heps->SetBinError(i + 1, j + 1, k + 1, r.err);
                    if (r.eps > 1) ++n_gt1;
                    max_eps = std::max(max_eps, r.eps); min_eps = std::min(min_eps, r.eps);
                }
                const CellRatio r2 = RatioOverCells(C, CellsIn(C, i, i, j, j, 0, nm - 1));
                if (r2.measured) { h2->SetBinContent(i + 1, j + 1, r2.eps); h2->SetBinError(i + 1, j + 1, r2.err); }
                if (write_nodes) {   // node = sum_R w ln pT / N[R] (R = R^all, D11; h_cell_minv_Rlnpt), 3D and m-integrated
                    double sl = 0, sr = 0;
                    for (int k = 0; k < nm; ++k) {
                        const int c = C.Cell(i, j, k);
                        const double l = hLn->GetBinContent(c + 1), nr = hNR->GetBinContent(i + 1, j + 1, k + 1);
                        if (nr > 0) hU->SetBinContent(i + 1, j + 1, k + 1, l / nr);
                        sl += l; sr += nr;
                    }
                    if (sr > 0) hU2->SetBinContent(i + 1, j + 1, sl / sr);
                }
            }
        std::vector<int> all;
        for (int c = 0; c < npt * neta * nm; ++c) all.push_back(c);
        const CellRatio ri = RatioOverCells(C, all);
        // Reco pairs outside the axes (only reco pT > top edge), truth in T: the reco-index underflow of M.
        const int nc = npt * neta * nm;
        const double r_out = C.M->Integral(1, nc, 0, 0), r_tot = C.M->Integral(1, nc, 0, nc);
        int n2_gt1 = 0;
        for (int i = 1; i <= npt; ++i) for (int j = 1; j <= neta; ++j) if (h2->GetBinContent(i, j) > 1) ++n2_gt1;

        fout.cd();
        heps->Write(); h2->Write(); hNR->Write(); hNA->Write(); hNF->Write();
        if (write_nodes) { hU->Write(); hU2->Write(); }
        if (!wrote_T) { hNT->Write(); wrote_T = true; }
        TParameter<double>(("eps_reco_binned_inclusive_" + wp).c_str(), ri.eps).Write();
        TParameter<double>(("eps_reco_binned_inclusive_" + wp + "_err").c_str(), ri.err).Write();
        TParameter<double>(("frac_R_outside_axes_" + wp).c_str(), r_out / r_tot).Write();

        std::cout << Form("[%s] cells measured %d/%d (N[T]=0: %d, N[R]=0 with N[T]>0: %d); eps>1: %d 3D cells, %d 2D cells; "
                          "3D eps range [%.4f, %.4f]; inclusive eps^reco = %.5f +- %.5f (N[R]=%.5g, N[T]=%.5g, A=%.5g, "
                          "out-of-T migration-in N[F]=%.5g = %.3f %% of R); R(in T) outside axes: %.3g %% of R(in T)\n",
                          wp.c_str(), n_meas, npt * neta * nm, n_unmeas_T, n_unmeas_R, n_gt1, n2_gt1, min_eps, max_eps,
                          ri.eps, ri.err, ri.nR, ri.nT, ri.nA, ri.nF, 100.0 * ri.nF / ri.nR, 100.0 * r_out / r_tot);
    }
    TNamed(PairRecoEffRecoBinnedDefinition::Key(),
           with_sf ? PairRecoEffRecoBinnedDefinition::ValueSF() : PairRecoEffRecoBinnedDefinition::Value()).Write();
    TNamed("input", in_path.c_str()).Write();
    if (S.evgeo_weighted) TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();   // D26 provenance
    TNamed("pair_pt_binning", S.pt_binning_name.c_str()).Write();
    TNamed("reweight", S.rw_version.empty() ? "none" : (S.rw_version + " " + PairEtaReweightFile(S.rw_version, true)).c_str()).Write();
    if (write_nodes) TNamed(PairRecoEffRecoBinnedDefinition::InterpKey(), PairRecoEffRecoBinnedDefinition::InterpValue()).Write();
    if (S.is_overlay)
        TNamed(S.class_key.c_str(), (S.ClassProvenance() + ": " + S.ClassRangeText()).c_str()).Write();
    fout.Close();

    // Read-back through the evaluator: marker + canonical axes + a lookup.
    PairRecoEffRecoBinnedEvaluator ev;
    ev.Load(out_path, true, with_sf, S.rw_version);
    std::cout << "[readback] eps(20 GeV, 0.0, 1.5 GeV) = " << ev.Eval(20.0, 0.0, 1.5) << "\n";
    for (double pt : {9.0, 9.5, 10.0, 11.0, 12.0, 13.0, 16.0, 20.0, 30.0, 45.0, 60.0, 90.0, 140.0})
        std::cout << Form("[readback] eps(%5.1f GeV, eta 0.0, m 1.5) = %.4f\n", pt, ev.Eval(pt, 0.0, 1.5));
    std::cout << "[done] " << out_path << "\n";
}

void build_pp24_fullsim_pair_reco_eff_reco_binned(bool with_sf = false)
{
    BuildPairRecoEffRecoBinned(GetPairRecoEffSample("pp_full"), with_sf);
}
