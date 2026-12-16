#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TSystem.h>
#include <TStyle.h>
#include <TGraphAsymmErrors.h>
#include <ROOT/RDataFrame.hxx>
#include <string>
#include <vector>
#include <utility>
#include <iostream>
#include <stdexcept>
#include "../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights (FULL overlay)
#include "../../MuonObjectsParamsAndHelpers/PbPbBaseClass.h"

struct CtrBinDef {
    int lo, hi;
    std::string suffix;
    std::string label;
};

static std::vector<CtrBinDef> BuildCtrBins(const std::string& ctr_binning_version) {
    struct Helper : public PbPbBaseClass<Helper> {
        friend class PbPbBaseClass<Helper>;
        int RunYear() const { return 24; }
        using PbPbBaseClass<Helper>::InitializePbPb;
        using PbPbBaseClass<Helper>::nCtrBins;
        using PbPbBaseClass<Helper>::ctr_bin_edges;
        using PbPbBaseClass<Helper>::ctr_bins;
    };
    Helper h;
    h.ctr_binning_version = ctr_binning_version;
    h.InitializePbPb();

    std::vector<CtrBinDef> bins;
    bins.push_back({0, 80, "_ctr_inclusive", "0-80%"});
    // 0-10% = union of the canonical 0-5% and 5-10% bins: the Run 2 dimuon note's reco-eff centrality bin
    // (ATL-COM-PHYS-2021-1094), for a like-for-like cross-check. A comparison view, not an analysis binning.
    bins.push_back({0, 10, "_ctr0_10", "0-10%"});
    for (int i = 0; i < h.nCtrBins; ++i)
        bins.push_back({h.ctr_bin_edges[i], h.ctr_bin_edges[i+1],
                        h.ctr_bins[i],
                        std::to_string(h.ctr_bin_edges[i]) + "-" + std::to_string(h.ctr_bin_edges[i+1]) + "%"});
    return bins;
}

static const int colors[] = {kBlack, kRed+1, kBlue+1, kGreen+2, kMagenta+1,
                              kOrange+1, kCyan+2, kViolet+1, kTeal+2};

void plot_single_muon_reco_effcy(
    const std::string& mode = "pp",
    const std::string& ctr_binning_version = "default",
    bool useTight = true,   // NOMINAL muon WP = Tight (2026-07-07). false -> Medium (distinct output).
    // Which fullsim production to read. TRUE = the small TEST sample; FALSE = the FULL production
    // (files end in "_full"; plots go to that sample's own plots/ dir, so no clobber).
    // The SAME switch fixes the isospin treatment upstream (FullSimSampleType.h) -- one switch,
    // input path and isospin weight cannot drift apart.
    // pp mode only: the HIJING overlay picks its production by MODE (D39, 2026-11-11): "overlay" = the
    // FULL production (config set b0to12p, ..._cfgset_b0to12p_single_muon.root), "overlay_test" = the
    // LEGACY test sample; is_test_sample is ignored there.
    bool is_test_sample = true,
    // HIJING-overlay conditions year (overlay modes only): 24 (default; the only year of the FULL
    // production), 23 = the _pbpb23 test sample ("overlay_test"). Drives directory AND label together.
    int overlay_year = 24,
    // true -> the Run 2 q*eta binning (CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap_run2), for a direct
    // comparison with the Run 2 dimuon note; outputs get a "_run2qeta" tag. Default = the canonical binning.
    bool run2_qeta_binning = false)
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);

    if (mode != "pp" && mode != "overlay" && mode != "overlay_test")
        throw std::runtime_error("plot_single_muon_reco_effcy: mode must be pp, overlay or overlay_test, got " + mode);
    const bool is_overlay = (mode == "overlay" || mode == "overlay_test");
    const bool overlay_is_test = (mode == "overlay_test");

    // Muon working-point selection. Only the quality bit differs; every other cut is unchanged.
    const std::string wp_filter = useTight ? "pass_tight" : "pass_medium";
    const std::string wp_label  = useTight ? "tight"      : "medium";

    // SUFFIX RULE: "_full" is always the LAST suffix on a full-sample product, so consumers just
    // append it (see the run scripts run_pythia_fullsim_*_full_sample.sh).
    const std::string sample_suffix = is_test_sample ? "" : "_full";

    std::string data_dir, plot_dir_base, input_file, sample_label;
    if (is_overlay) {
        // Directory AND label from the same helper (default = the pbpb24 overlay), so the two can
        // never disagree about the conditions year.
        const std::string label = FullSimSampleLabel(FullSimSampleType::hijing, overlay_year);
        data_dir   = FullSimSampleInputDir(FullSimSampleType::hijing, overlay_is_test, overlay_year);
        // NTuple-processing single_muon mode: TEST ..._single_muon.root, FULL ..._cfgset_b0to12p_single_muon.root
        input_file = FullSimOverlayNtpFile(overlay_is_test, overlay_year, "", false, "_single_muon");
        plot_dir_base = data_dir + "plots/" + label + "_single_muon_reco_effcy/";
        sample_label = "Pythia fullsim HIJING overlay";
    } else {
        data_dir   = FullSimSampleInputDir(FullSimSampleType::pp, is_test_sample);
        input_file = data_dir + "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_single_muon"
                   + sample_suffix + ".root";
        plot_dir_base = data_dir + "plots/pp24_single_muon_reco_effcy/";
        sample_label = is_test_sample ? "Pythia fullsim pp24 (TEST)" : "Pythia fullsim pp24 (FULL)";
    }

    TFile* f = TFile::Open(input_file.c_str(), "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "ERROR: cannot open " << input_file << "\n";
        return;
    }
    TTree* tree = dynamic_cast<TTree*>(f->Get("muon_tree"));
    if (!tree) {
        std::cerr << "ERROR: muon_tree not found in " << input_file << "\n";
        f->Close(); return;
    }
    std::cout << "Input: " << input_file << " (" << tree->GetEntries() << " entries)\n";
    f->Close();
    delete f;

    static const CommonEffcyConfig ecfg;
    const QEtaBinning& qeta_bins = run2_qeta_binning ? ecfg.q_eta_proj_ranges_coarse_incl_gap_run2
                                                     : ecfg.q_eta_proj_ranges_coarse_incl_gap;
    const std::string qeta_tag = run2_qeta_binning ? "_run2qeta" : "";
    const int nQEta = (int)qeta_bins.size();

    // Low edge follows the muon cut (4 -> 4.5, 2026-09-08); the truth denominator is gated at
// 4.5, so a first bin starting at 4 would be partly empty and dilute the efficiency there.
    const std::vector<double> pt_edges = {4.5, 5, 6, 7, 8, 10, 12, 15, 20, 30, 50, 80, 120};
    const int nPtBins = (int)pt_edges.size() - 1;

    std::vector<CtrBinDef> ctr_bins;
    if (is_overlay) {
        ctr_bins = BuildCtrBins(ctr_binning_version);
    } else {
        ctr_bins.push_back({0, 100, "", "pp24"});
    }

    ROOT::RDataFrame df("muon_tree", input_file);

    // FULL overlay (D26, pbpb_overlay_full_efficiencies.md): event-geometry weights + OCCUPANCY-matched centrality
    // (ev_weight, ev_centrality redefined); TEST samples and pp unchanged.
    const bool evgeo = (mode == "overlay");
    ROOT::RDF::RNode df_root = df;
    if (evgeo) df_root = OverlayEvGeo::ApplySingle(df_root, input_file);
    auto df_base = df_root.Define("q_eta", "truth_charge * truth_eta");

    ROOT::RDF::RNode df_with_ctr = df_base;

    // Route Medium (systematic) to a distinct subdir so it never clobbers the Tight nominal.
    if (!useTight) plot_dir_base += "medium_wp/";
    gSystem->mkdir(plot_dir_base.c_str(), kTRUE);

    for (const auto& ctr : ctr_bins) {
        ROOT::RDF::RNode df_ctr = df_with_ctr;
        if (is_overlay) {
            int lo = ctr.lo, hi = ctr.hi;
            df_ctr = df_with_ctr.Filter([lo, hi](int c){ return c >= lo && c < hi; }, {"ev_centrality"});
        }

        std::vector<TH1D*> h_eff_per_qeta;
        std::vector<std::string> qeta_labels;

        for (int iq = 0; iq < nQEta; ++iq) {
            float qeta_lo = qeta_bins[iq].first;
            float qeta_hi = qeta_bins[iq].second;

            auto df_qeta = df_ctr.Filter(
                [qeta_lo, qeta_hi](float qe){ return qe >= qeta_lo && qe < qeta_hi; },
                {"q_eta"});

            std::string tag = ctr.suffix + "_qeta" + std::to_string(iq);

            auto h_denom = df_qeta.Histo1D(
                {"h_denom", "", nPtBins, pt_edges.data()}, "truth_pt", "ev_weight");
            auto h_num = df_qeta.Filter(wp_filter).Histo1D(
                {"h_num", "", nPtBins, pt_edges.data()}, "truth_pt", "ev_weight");

            TH1D* hd = (TH1D*)h_denom->Clone(("h_denom_" + tag).c_str());
            TH1D* hn = (TH1D*)h_num->Clone(("h_num_" + tag).c_str());
            hd->SetDirectory(nullptr);
            hn->SetDirectory(nullptr);

            TH1D* h_eff = (TH1D*)hn->Clone(("h_eff_" + tag).c_str());
            h_eff->SetDirectory(nullptr);
            h_eff->Divide(hn, hd, 1.0, 1.0, "B");

            for (int ib = 1; ib <= h_eff->GetNbinsX(); ++ib) {
                double den_val = hd->GetBinContent(ib);
                double den_err = hd->GetBinError(ib);
                if (den_err <= 0 || (den_val / den_err) * (den_val / den_err) < 10.0) {
                    h_eff->SetBinContent(ib, 0);
                    h_eff->SetBinError(ib, 0);
                }
            }

            h_eff_per_qeta.push_back(h_eff);
            char buf[64];
            snprintf(buf, sizeof(buf), "%.1f < q#eta < %.1f", qeta_lo, qeta_hi);
            qeta_labels.push_back(buf);

            delete hd; delete hn;
        }

        TCanvas c("c", "c", 1100, 800);
        c.SetTicks(1,1);
        c.SetLogx(true);

        double ymin = 0.0, ymax = 1.15;
        TH1D* h_frame = new TH1D("frame", "", nPtBins, pt_edges.data());
        h_frame->SetMinimum(ymin);
        h_frame->SetMaximum(ymax);
        h_frame->GetXaxis()->SetTitle("Truth p_{T} [GeV]");
        h_frame->GetYaxis()->SetTitle(("Single-muon reco efficiency (" + wp_label + " WP)").c_str());
        h_frame->GetXaxis()->SetTitleSize(0.045);
        h_frame->GetYaxis()->SetTitleSize(0.045);
        h_frame->GetXaxis()->SetLabelSize(0.038);
        h_frame->GetYaxis()->SetLabelSize(0.038);
        h_frame->GetXaxis()->SetMoreLogLabels(true);
        h_frame->GetXaxis()->SetNoExponent(true);
        h_frame->Draw();

        TLegend leg(0.55, 0.15, 0.90, 0.15 + 0.035 * nQEta);
        leg.SetBorderSize(0);
        leg.SetFillStyle(0);
        leg.SetTextSize(0.028);

        for (int iq = 0; iq < nQEta; ++iq) {
            int ci = colors[iq % 9];
            h_eff_per_qeta[iq]->SetLineColor(ci);
            h_eff_per_qeta[iq]->SetMarkerColor(ci);
            h_eff_per_qeta[iq]->SetMarkerStyle(20 + iq % 10);
            h_eff_per_qeta[iq]->SetMarkerSize(0.8);
            h_eff_per_qeta[iq]->SetLineWidth(2);
            h_eff_per_qeta[iq]->Draw("PE1 SAME");
            leg.AddEntry(h_eff_per_qeta[iq], qeta_labels[iq].c_str(), "lpe");
        }
        leg.Draw("SAME");

        TLatex lat;
        lat.SetNDC();
        lat.SetTextSize(0.040);
        lat.DrawLatex(0.16, 0.92, sample_label.c_str());
        if (is_overlay) {
            lat.SetTextSize(0.036);
            lat.DrawLatex(0.16, 0.87, ((evgeo ? "Occupancy centrality: " : "Centrality: ") + ctr.label).c_str());
        }

        std::string outname = plot_dir_base + "single_muon_reco_effcy_vs_pt" + ctr.suffix + qeta_tag + ".png";
        c.SaveAs(outname.c_str());
        std::cout << "  Saved: " << outname << "\n";

        // --- Multi-panel version: one subplot per q*eta bin ---
        {
            const int ncols = 3, nrows = (nQEta + ncols - 1) / ncols;   // every q*eta bin gets a pad
            // Header strip = its OWN pad above the panel grid (fixed height in pixels), so the
            // sample/centrality header can never be clipped at the canvas edge or overlap the
            // top-row panels (plot review 6c: drawn on the canvas at y=0.98 it did both).
            const int header_px = 50, panel_px = 330;
            const int canvas_h  = panel_px * nrows + header_px;
            const double y_split = 1.0 - static_cast<double>(header_px) / canvas_h;
            TCanvas c_sub("c_sub", "c_sub", 1500, canvas_h);
            TPad* pad_header = new TPad(("pad_header" + ctr.suffix).c_str(), "", 0., y_split, 1., 1.);
            TPad* pad_panels = new TPad(("pad_panels" + ctr.suffix).c_str(), "", 0., 0., 1., y_split);
            pad_header->SetMargin(0., 0., 0., 0.);
            pad_header->Draw();
            pad_panels->Draw();
            pad_panels->Divide(ncols, nrows, 0.002, 0.002);

            std::vector<TH1D*> sub_frames;
            for (int iq = 0; iq < nQEta; ++iq) {
                pad_panels->cd(iq + 1);
                gPad->SetTicks(1, 1);
                gPad->SetLogx(true);
                gPad->SetLeftMargin(0.15);
                gPad->SetBottomMargin(0.13);
                gPad->SetTopMargin(0.06);
                gPad->SetRightMargin(0.04);

                TH1D* hf = new TH1D(("frame_sub_" + std::to_string(iq) + ctr.suffix).c_str(),
                                     "", nPtBins, pt_edges.data());
                hf->SetMinimum(0.0);
                hf->SetMaximum(1.15);
                hf->GetXaxis()->SetTitle("Truth p_{T} [GeV]");
                hf->GetYaxis()->SetTitle(("#varepsilon_{reco} (" + wp_label + ")").c_str());
                hf->GetXaxis()->SetTitleSize(0.055);
                hf->GetYaxis()->SetTitleSize(0.055);
                hf->GetXaxis()->SetLabelSize(0.048);
                hf->GetYaxis()->SetLabelSize(0.048);
                hf->GetXaxis()->SetTitleOffset(1.1);
                hf->GetYaxis()->SetTitleOffset(1.2);
                hf->GetXaxis()->SetMoreLogLabels(true);
                hf->GetXaxis()->SetNoExponent(true);
                hf->Draw();
                sub_frames.push_back(hf);

                h_eff_per_qeta[iq]->SetLineColor(kBlack);
                h_eff_per_qeta[iq]->SetMarkerColor(kBlack);
                h_eff_per_qeta[iq]->SetMarkerStyle(20);
                h_eff_per_qeta[iq]->SetMarkerSize(0.9);
                h_eff_per_qeta[iq]->SetLineWidth(2);
                h_eff_per_qeta[iq]->Draw("PE1 SAME");

                TLatex lat_sub;
                lat_sub.SetNDC();
                lat_sub.SetTextSize(0.055);
                lat_sub.DrawLatex(0.20, 0.88, qeta_labels[iq].c_str());
            }

            // Global header, in the reserved strip (NDC of the strip: text size is a fraction of
            // the strip height, vertically centred).
            pad_header->cd();
            TLatex lat_title;
            lat_title.SetNDC();
            lat_title.SetTextFont(42);
            lat_title.SetTextAlign(12);
            lat_title.SetTextSize(0.50);
            std::string header_text = sample_label;
            if (is_overlay) header_text += (evgeo ? ",  Occupancy centrality: " : ",  Centrality: ") + ctr.label;
            lat_title.DrawLatex(0.05, 0.50, header_text.c_str());

            std::string outname_sub = plot_dir_base + "single_muon_reco_effcy_vs_pt_subplots" + ctr.suffix + qeta_tag + ".png";
            c_sub.SaveAs(outname_sub.c_str());
            std::cout << "  Saved: " << outname_sub << "\n";

            for (auto* hf : sub_frames) delete hf;
        }

        delete h_frame;
        for (auto* h : h_eff_per_qeta) delete h;

        // --- q*eta-integrated efficiency plot ---
        {
            auto h_denom_int = df_ctr.Histo1D(
                {"h_denom_int", "", nPtBins, pt_edges.data()}, "truth_pt", "ev_weight");
            auto h_num_int = df_ctr.Filter(wp_filter).Histo1D(
                {"h_num_int", "", nPtBins, pt_edges.data()}, "truth_pt", "ev_weight");

            TH1D* hd_int = (TH1D*)h_denom_int->Clone(("h_denom_int_" + ctr.suffix).c_str());
            TH1D* hn_int = (TH1D*)h_num_int->Clone(("h_num_int_" + ctr.suffix).c_str());
            hd_int->SetDirectory(nullptr);
            hn_int->SetDirectory(nullptr);

            TH1D* h_eff_int = (TH1D*)hn_int->Clone(("h_eff_int_" + ctr.suffix).c_str());
            h_eff_int->SetDirectory(nullptr);
            h_eff_int->Divide(hn_int, hd_int, 1.0, 1.0, "B");

            for (int ib = 1; ib <= h_eff_int->GetNbinsX(); ++ib) {
                double den_val = hd_int->GetBinContent(ib);
                double den_err = hd_int->GetBinError(ib);
                if (den_err <= 0 || (den_val / den_err) * (den_val / den_err) < 10.0) {
                    h_eff_int->SetBinContent(ib, 0);
                    h_eff_int->SetBinError(ib, 0);
                }
            }

            std::cout << "  Integrated efficiency at plateau (pT>20 GeV bins):\n";
            for (int ib = 1; ib <= h_eff_int->GetNbinsX(); ++ib) {
                double lo = h_eff_int->GetBinLowEdge(ib);
                double hi = lo + h_eff_int->GetBinWidth(ib);
                if (lo >= 20.0 && h_eff_int->GetBinContent(ib) > 0)
                    printf("    pT [%.0f, %.0f]: eff = %.4f +/- %.4f\n",
                           lo, hi, h_eff_int->GetBinContent(ib), h_eff_int->GetBinError(ib));
            }

            TCanvas c_int("c_int", "c_int", 900, 700);
            c_int.SetTicks(1,1);
            c_int.SetLogx(true);

            TH1D* h_frame_int = new TH1D("frame_int", "", nPtBins, pt_edges.data());
            h_frame_int->SetMinimum(0.0);
            h_frame_int->SetMaximum(1.15);
            h_frame_int->GetXaxis()->SetTitle("Truth p_{T} [GeV]");
            h_frame_int->GetYaxis()->SetTitle(("Single-muon reco efficiency (" + wp_label + " WP)").c_str());
            h_frame_int->GetXaxis()->SetTitleSize(0.045);
            h_frame_int->GetYaxis()->SetTitleSize(0.045);
            h_frame_int->GetXaxis()->SetLabelSize(0.038);
            h_frame_int->GetYaxis()->SetLabelSize(0.038);
            h_frame_int->GetXaxis()->SetMoreLogLabels(true);
            h_frame_int->GetXaxis()->SetNoExponent(true);
            h_frame_int->Draw();

            h_eff_int->SetLineColor(kBlack);
            h_eff_int->SetMarkerColor(kBlack);
            h_eff_int->SetMarkerStyle(20);
            h_eff_int->SetMarkerSize(1.0);
            h_eff_int->SetLineWidth(2);
            h_eff_int->Draw("PE1 SAME");

            TLatex lat_int;
            lat_int.SetNDC();
            lat_int.SetTextSize(0.040);
            lat_int.DrawLatex(0.16, 0.92, sample_label.c_str());
            lat_int.SetTextSize(0.034);
            lat_int.DrawLatex(0.16, 0.87, "q#eta-integrated");
            if (is_overlay) {
                lat_int.SetTextSize(0.034);
                lat_int.DrawLatex(0.16, 0.82, ((evgeo ? "Occupancy centrality: " : "Centrality: ") + ctr.label).c_str());
            }

            std::string outname_int = plot_dir_base + "single_muon_reco_effcy_vs_pt_integrated" + ctr.suffix + qeta_tag + ".png";
            c_int.SaveAs(outname_int.c_str());
            std::cout << "  Saved: " << outname_int << "\n";

            delete h_frame_int; delete hd_int; delete hn_int; delete h_eff_int;
        }
    }

    std::cout << "Done.\n";
}
