#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include <cmath>
#include <stdexcept>
#include "TMath.h"
#include "TStyle.h"
#include "TROOT.h"
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <cstdio>

#include "MuonObjectsParamsAndHelpers/PbPbBaseClass.h"
#include "Utilities/proj_range_to_suffix.cxx"
#include "RDFBasedHistFilling/CommonEffcyConfig.h"
#include <TSystem.h>
#include "Utilities/Mu4FineQEta.h"

// ============================================================
// Base class: all shared logic
// ============================================================
class SingleMuEffcyPtTurnOnFitterBase {
protected:
    // ---- I/O that differs by dataset ----
    std::string data_dir;
    std::string fitting_outdir;
    std::string plot_outdir;   // PNG output directory (under plots/)
    std::string infile_name;
    std::string outfile_name;

    // ---- ROOT I/O ----
    TFile* f = nullptr;
    TFile* fout_pT_fit = nullptr;
    FILE* f_txtout = nullptr;

    // ---- reference histogram ----
    std::string h2d_ref_name;
    TH1D* h_pt_ref = nullptr; // reference histogram for setting the log axis correctly for the TGraph

    // ---- common maps ----
    std::map<std::string, std::string> trg_maps;
    std::map<std::string, std::string> musign_maps;

    std::vector<std::string> musigns = {"sign1", "sign2"};

    // DERIVED from CommonEffcyConfig -- never retyped. This list used to be a hand-maintained
    // copy of q_eta_proj_ranges_fine_excl_gap that had to be edited in lockstep with three other
    // copies. Since round 8 the NOMINAL binning is the CONTIGUOUS COARSE one (gaps INCLUDED), so
    // every muon has a fitted turn-on and the unfitted-2D gap fallback is gone.
    std::vector<std::string> q_eta_bins_for_pT_trg_effcy_graphs = [] {
        static const CommonEffcyConfig cfg{};
        std::vector<std::string> v;
        for (const auto& r : cfg.q_eta_proj_ranges_coarse_incl_gap) v.push_back(pairToSuffix(r));
        return v;
    }();

    static bool fileExists(const std::string& dir){
        return (gSystem->AccessPathName(dir.c_str()) == kFALSE);
    }
    static void makeDirIfNeeded(const std::string& dir){
        if (!fileExists(dir)) gSystem->mkdir(dir.c_str(), kTRUE /*recursive*/);
    }

public:
    bool debug_mode = false;
    bool isBNL = true;

    // Muon working-point selector for the trigger turn-on. Default = TIGHT (nominal WP as of
    // 2026-07-07; docs/tracking/tight_wp_default_change.md). The WP is NOT applied in this fitter:
    // it is applied UPSTREAM in the RDF hist-filling that produces the input q*eta trigger-eff
    // graphs (probe/pair tight selection). This suffix is inserted into BOTH the input-graph
    // filename and the output fit filename + PNG dir, so it MUST match the suffix the hist-filling
    // writes on the graph file. Medium (legacy, unsuffixed graph/fit files) = "".
    std::string wp_suffix = "";

    enum FittingMode {
        erf_plus_log,
        fermi_plus_log,
        erf_plus_linear,
        fermi_plus_linear,
        erf,
        pp_default        // the DEFAULT pp form (doc D43, fermi_expu_wmin0p2_lmax15): Mu4FineQEta::DefaultFormula, multi-start FitBestDefault
    };
    int fitting_mode = erf_plus_log;

    // pp24: q*eta bins of width 0.1 and the Mu4FineQEta pT grouping. The graphs are built here from
    // the num/den 2D hists, because the RDF stage writes graphs on the coarse bins only.
    bool use_fine_q_eta = false;

    explicit SingleMuEffcyPtTurnOnFitterBase(bool debug_mode_input=false)
      : debug_mode(debug_mode_input) {}

    virtual ~SingleMuEffcyPtTurnOnFitterBase() {
        if (f_txtout) { fclose(f_txtout); f_txtout = nullptr; }
        if (fout_pT_fit) { fout_pT_fit->Close(); delete fout_pT_fit; fout_pT_fit = nullptr; }
        if (f) { f->Close(); delete f; f = nullptr; }
    }

    // ---- Run is shared except for centrality list + dataset naming ----
    void Run() {
        configureIO();     // dataset-specific (pp vs pbpb)
        initialize();      // shared

        // shared loops; centrality list comes from derived
        const auto ctrs = centralitySuffixes(); // default: {""} for pp

        for (const auto& [single_mu_trg_name, /*dimu_trg_name*/ _] : trg_maps) {
            for (const auto& musign : musigns) {
                for (const auto& ctr : ctrs) {
                    drawOneCanvas(single_mu_trg_name, musign, ctr);
                }
            }
        }

        // close happens in destructor too, but keeping your explicit style is fine:
        if (f_txtout) { fclose(f_txtout); f_txtout = nullptr; }
        if (f) { f->Close(); }
        if (fout_pT_fit) { fout_pT_fit->Close(); }
    }

protected:
    // dataset-specific knobs:
    virtual void configureIO() = 0;  // must set data_dir + infile_name
    virtual std::vector<std::string> centralitySuffixes() const { return {""}; } // pp default

    // =========================================================================
    // Ensure a TGraph drawn on a log-x pad spans the full histogram range
    // =========================================================================
    void adjustLogXRange(TGraphAsymmErrors* g, const TH1* hRef) const
    {
        if (!g || !hRef) return;
        double xmin = hRef->GetXaxis()->GetBinLowEdge(1);
        double xmax = hRef->GetXaxis()->GetBinLowEdge(hRef->GetNbinsX() + 1);
        g->GetXaxis()->SetRangeUser(xmin, xmax);
    }

    virtual void initialize() {
        // fitting outdir (same as your two versions) :contentReference[oaicite:5]{index=5} :contentReference[oaicite:6]{index=6}
        switch (fitting_mode){
        case erf_plus_log:       fitting_outdir = "trg_effcy_pT_fitting_to_erf_plus_log/"; break;
        case fermi_plus_log:     fitting_outdir = "trg_effcy_pT_fitting_to_fermi_plus_log/"; break;
        case erf:                fitting_outdir = "trg_effcy_pT_fitting_to_erf/"; break;
        case erf_plus_linear:    fitting_outdir = "trg_effcy_pT_fitting_to_erf_plus_linear/"; break;
        case fermi_plus_linear:  fitting_outdir = "trg_effcy_pT_fitting_to_fermi_plus_linear/"; break;
        case pp_default:         fitting_outdir = std::string("trg_effcy_pT_fitting_to_") + Mu4FineQEta::DefaultFormName() + "/"; break;
        default:
            std::cerr << "Fitting mode invalid; defaulting to erf_plus_log\n";
            fitting_outdir = "trg_effcy_pT_fitting_to_erf_plus_log/";
        }

        outfile_name = data_dir + fitting_outdir + "single_mu_effcy_pT_fit" + wp_suffix + ".root";
        // the default form's file is the one every consumer reads through Mu4FineQEta::PPDataFitFile
        if (fitting_mode == pp_default && isBNL && outfile_name != Mu4FineQEta::PPDataFitFile(wp_suffix))
            throw std::runtime_error("SingleMuEffcyPtTurnOnFitter: " + outfile_name + " != Mu4FineQEta::PPDataFitFile");
        makeDirIfNeeded(data_dir + fitting_outdir);
        if (!plot_outdir.empty()) makeDirIfNeeded(plot_outdir);

        // text output
        // one summary per WP: a Medium run used to overwrite the Tight summary (plot review 2026-11-11)
        f_txtout = fopen((data_dir + fitting_outdir + "fit_results" + wp_suffix + ".txt").c_str(), "w");
        if (!f_txtout) perror("Error opening fit_results.txt");

        // trigger maps (same as your code) :contentReference[oaicite:9]{index=9} :contentReference[oaicite:10]{index=10}
        trg_maps.clear();
        trg_maps["mu4noL1"] = "mu4_mu4noL1";
        trg_maps["mu4"]     = "2mu4";
        // trg_maps["mu4_AND_mu4noL1"]     = "2mu4_AND_mu4_mu4noL1";
        if (use_fine_q_eta) trg_maps.erase("mu4noL1");   // mu4_mu4noL1 is not maintained

        musign_maps.clear();
        musign_maps["sign1"] = "mu+";
        musign_maps["sign2"] = "mu-";

        // open input/output ROOT files
        f = TFile::Open(infile_name.c_str(), "READ");
        if (!f || f->IsZombie()) {
            std::cerr << "Error: cannot open file " << infile_name << "\n";
            return;
        }

        fout_pT_fit = TFile::Open(outfile_name.c_str(), "recreate");
        if (!fout_pT_fit || fout_pT_fit->IsZombie()) {
            std::cerr << "Error: cannot open file " << outfile_name << "\n";
            return;
        }
        if (use_fine_q_eta) {
            Mu4FineQEta::WriteStamp(fout_pT_fit);
            q_eta_bins_for_pT_trg_effcy_graphs.clear();
            for (const auto& r : Mu4FineQEta::Ranges()) q_eta_bins_for_pT_trg_effcy_graphs.push_back(pairToSuffix(r));
        }

        initializeHistRef();
    }

    virtual void initializeHistRef() {
        TH2D* h2d_ref = dynamic_cast<TH2D*>(f->Get(h2d_ref_name.c_str()));
        if (!h2d_ref) {
            std::cerr << "Warning: reference TH2D histogram " << h2d_ref_name << " not found in file " << infile_name << std::endl;
            return;
        }

        h_pt_ref = h2d_ref->ProjectionY(Form("%s_py", h2d_ref->GetName()));
    }

private:
    TF1* fitTurnOnErfPlusLog(TGraphAsymmErrors* g){
        std::string fname = g->GetName() ? g->GetName() : "graph";
        if (fname.rfind("g_", 0) == 0) fname.replace(0, 2, "f_"); else fname = "f_" + fname;

        // The DATA fitter deliberately STAYS at a 4.0 GeV low edge, while the MC twin
        // FitMCSinglesEffcy uses 4.5 (docs/tracking/mu_pt45_gap125_pairpt9_adoption.md,
        // decisions D8/D9/D11). Do NOT "fix" this to 4.5: the trigger-efficiency NTuple mode
        // keeps 4.0 GeV probes on purpose, and cutting them would remove ~40 % of the 4->6
        // GeV mu4 rise and leave the turn-on midpoint outside the fitted range in 63-80 % of
        // q*eta cells -- a degeneracy no existing warning can detect (R3).
        double pT_min = 4;    // DATA probes keep the 4.0-4.5 GeV population (D8/D11):
                              // eps^nc is a PER-MUON efficiency, so its measurement
                              // population need not equal the 4.5 GeV analysis one,
                              // and the 4-6 GeV rise is where the turn-on shape is
                              // actually constrained. The MC twin FitMCSinglesEffcy
                              // uses 4.5 -- see its header for why the mirror breaks.
        double pT_max = 60;

        // Build from a TFormula STRING (not a lambda) so the analytic formula
        // PERSISTS when the TF1 is written to a ROOT file. A lambda/compiled TF1
        // can only be saved as a sampled grid (fSave) over [pT_min,pT_max], and on
        // read-back Eval interpolates that grid and returns 0 outside the range —
        // the trigger-eff high-pT bug. The pivot of the log/linear correction term IS
        // pT_min, so it is COMPOSED from pT_min rather than retyped: the two used to be
        // independent literals ("4.0", with a comment asserting they were the same
        // number), which is exactly how a range change silently leaves the pivot behind.
        const std::string pivot = Form("%g", pT_min);
        std::string erf_core = "[2]*0.5*(1.0+TMath::Erf((x-[0])/(sqrt(2.0)*[1])))";
        std::string formula  = (fitting_mode == erf_plus_log)
            ? erf_core + "*(1.0+[3]*TMath::Log(1.0+(x-" + pivot + ")/" + pivot + "))"
            : erf_core + "*(1.0+[3]*((x-" + pivot + ")/" + pivot + "))";
        TF1* fTurnOn = new TF1(fname.c_str(), formula.c_str(), pT_min, pT_max);

        // The mean init/limits are a PHYSICS PRIOR on where the mu4 turn-on sits (L1 MU3V +
        // HLT mu4; the rise is ~4-6 GeV), a trigger/detector property. They are deliberately
        // NOT moved with the fit range, which is an offline-analysis choice.
        fTurnOn->SetParNames("mean", "sigma", "plateau", "corrCoef");
        fTurnOn->SetParameters(4.0, 2.0, 1.0, 0.);
        fTurnOn->SetParLimits(0, 0, 10);
        fTurnOn->SetParLimits(1, 0.01, 50);
        fTurnOn->SetParLimits(2, 0.5, 1.2);
        fTurnOn->SetParLimits(3, 0, (fitting_mode == erf_plus_log ? 0.1 : 0.2));

        if (use_fine_q_eta) {   // x errors off, several starts
            if (Mu4FineQEta::FitBest(g, fTurnOn) != 0)
                std::cerr << "WARNING: no start converged for " << fname << std::endl;
        }
        else                g->Fit(fTurnOn, "QR");

        if (f_txtout){
            fprintf(f_txtout, "=== Fit results ===\n");
            fprintf(f_txtout, "Mean   = %.3f\n", fTurnOn->GetParameter(0));
            fprintf(f_txtout, "Sigma  = %.3f\n", fTurnOn->GetParameter(1));
            fprintf(f_txtout, "Plateau= %.3f\n", fTurnOn->GetParameter(2));
            fprintf(f_txtout, "Correction Coefficient= %.3f\n", fTurnOn->GetParameter(3));
        }
        return fTurnOn;
    }

    TF1* fitTurnOnFermiPlusLog(TGraphAsymmErrors* g){
        std::string fname = g->GetName() ? g->GetName() : "graph";
        if (fname.rfind("g_", 0) == 0) fname.replace(0, 2, "f_"); else fname = "f_" + fname;

        // The DATA fitter deliberately STAYS at a 4.0 GeV low edge, while the MC twin
        // FitMCSinglesEffcy uses 4.5 (docs/tracking/mu_pt45_gap125_pairpt9_adoption.md,
        // decisions D8/D9/D11). Do NOT "fix" this to 4.5: the trigger-efficiency NTuple mode
        // keeps 4.0 GeV probes on purpose, and cutting them would remove ~40 % of the 4->6
        // GeV mu4 rise and leave the turn-on midpoint outside the fitted range in 63-80 % of
        // q*eta cells -- a degeneracy no existing warning can detect (R3).
        // Kept identical between the two forms on purpose.
        double pT_min = 4;    // DATA probes keep the 4.0-4.5 GeV population (D8/D11):
                              // eps^nc is a PER-MUON efficiency, so its measurement
                              // population need not equal the 4.5 GeV analysis one,
                              // and the 4-6 GeV rise is where the turn-on shape is
                              // actually constrained. The MC twin FitMCSinglesEffcy
                              // uses 4.5 -- see its header for why the mirror breaks.
        double pT_max = 60;

        // TFormula STRING (not a lambda) so the analytic formula PERSISTS on Write
        // (a lambda TF1 saves only a sampled grid → Eval returns 0 outside
        // [pT_min,pT_max], which for the DATA fitter is [4,60]). The pivot of the log/linear
        // term IS pT_min and is
        // COMPOSED from it, never retyped (see fitTurnOnErfPlusLog).
        const std::string pivot = Form("%g", pT_min);
        std::string fermi_core = "[0]/(1.0+TMath::Exp(([1]-x)/[2]))";
        std::string formula    = (fitting_mode == fermi_plus_log)
            ? fermi_core + "*(1.0+[3]*TMath::Log(1.0+(x-" + pivot + ")/" + pivot + "))"
            : fermi_core + "*(1.0+[3]*((x-" + pivot + ")/" + pivot + "))";
        TF1* fTurnOn = new TF1(fname.c_str(), formula.c_str(), pT_min, pT_max);

        // pT0 init 4.0 and its [2.5,5.5] limits are a PHYSICS PRIOR on the mu4 turn-on
        // midpoint (trigger/detector property), NOT an artefact of the old [4,60] fit range;
        // they are deliberately left where they were. Consequence to be aware of: 2.5-4.5 GeV
        // of that interval now lies BELOW the fitted range, so pT0 is partly extrapolated.
        fTurnOn->SetParNames("normFermi", "pT0", "Delta", "corrCoef");
        fTurnOn->SetParameters(0.9, 4.0, 1.5, 0.);
        fTurnOn->SetParLimits(0, 0.6, 1.0);
        fTurnOn->SetParLimits(1, 2.5, 5.5);
        fTurnOn->SetParLimits(2, 0, 10);
        fTurnOn->SetParLimits(3, 0, (fitting_mode == fermi_plus_log ? 0.1 : 0.2));

        g->Fit(fTurnOn, "QR");

        if (f_txtout){
            fprintf(f_txtout, "=== Fit results ===\n");
            fprintf(f_txtout, "normFermi   = %.3f\n", fTurnOn->GetParameter(0));
            fprintf(f_txtout, "pT0  = %.3f\n", fTurnOn->GetParameter(1));
            fprintf(f_txtout, "Delta  = %.3f\n", fTurnOn->GetParameter(2));
            fprintf(f_txtout, "Correction Coefficient  = %.3f\n", fTurnOn->GetParameter(3));
        }
        return fTurnOn;
    }

    TF1* fitTurnOnErf(TGraphAsymmErrors* g){
        std::string fname = g->GetName() ? g->GetName() : "graph";
        if (fname.rfind("g_", 0) == 0) fname.replace(0, 2, "f_"); else fname = "f_" + fname;

        // The DATA fitter deliberately STAYS at a 4.0 GeV low edge, while the MC twin
        // FitMCSinglesEffcy uses 4.5 (docs/tracking/mu_pt45_gap125_pairpt9_adoption.md,
        // decisions D8/D9/D11). Do NOT "fix" this to 4.5: the trigger-efficiency NTuple mode
        // keeps 4.0 GeV probes on purpose, and cutting them would remove ~40 % of the 4->6
        // GeV mu4 rise and leave the turn-on midpoint outside the fitted range in 63-80 % of
        // q*eta cells -- a degeneracy no existing warning can detect (R3).
        // This form has no log/linear term, hence no pivot; the TF1 lower limit stays
        // pT_min - 0.1 (the relationship, not the number, is preserved).
        double pT_min = 4;    // DATA probes keep the 4.0-4.5 GeV population (D8/D11):
                              // eps^nc is a PER-MUON efficiency, so its measurement
                              // population need not equal the 4.5 GeV analysis one,
                              // and the 4-6 GeV rise is where the turn-on shape is
                              // actually constrained. The MC twin FitMCSinglesEffcy
                              // uses 4.5 -- see its header for why the mirror breaks.
        double pT_max = 60;

        // TFormula STRING (not a lambda) so the analytic formula PERSISTS on Write.
        TF1* fTurnOn = new TF1(fname.c_str(),
                               "[2]*0.5*(1.0+TMath::Erf((x-[0])/(sqrt(2.0)*[1])))",
                               pT_min - 0.1, pT_max);

        // mean init/limits: physics prior on the mu4 turn-on location, NOT moved with the
        // fit range (see fitTurnOnErfPlusLog).
        fTurnOn->SetParNames("mean", "sigma", "plateau");
        fTurnOn->SetParameters(4.0, 2.0, 1.0);
        fTurnOn->SetParLimits(0, 0, 10);
        fTurnOn->SetParLimits(1, 0.01, 50);
        fTurnOn->SetParLimits(2, 0.5, 1.2);

        g->Fit(fTurnOn, "QR");

        if (f_txtout){
            fprintf(f_txtout, "=== Fit results ===\n");
            fprintf(f_txtout, "Mean   = %.3f\n", fTurnOn->GetParameter(0));
            fprintf(f_txtout, "Sigma  = %.3f\n", fTurnOn->GetParameter(1));
            fprintf(f_txtout, "Plateau= %.3f\n", fTurnOn->GetParameter(2));
        }
        return fTurnOn;
    }

    // DEFAULT pp form (doc D43): same TF1, limits and multi-start as the MC fitter (one definition, Mu4FineQEta.h);
    // data low edge = pivot = 4 GeV (D8/D11), x errors off (EX0) in fine and coarse binning alike.
    TF1* fitTurnOnDefault(TGraphAsymmErrors* g){
        std::string fname = g->GetName() ? g->GetName() : "graph";
        if (fname.rfind("g_", 0) == 0) fname.replace(0, 2, "f_"); else fname = "f_" + fname;
        TF1* fTurnOn = Mu4FineQEta::MakeDefaultTF1(fname, Mu4FineQEta::kDataFitMinPt, Mu4FineQEta::kFitMaxPt);
        if (Mu4FineQEta::FitBestDefault(g, fTurnOn) != 0)
            std::cerr << "WARNING: no start converged for " << fname << " (lowest chi2 kept)" << std::endl;
        if (f_txtout) {
            fprintf(f_txtout, "=== Fit results (%s) ===\n", fname.c_str());
            for (int i = 0; i < fTurnOn->GetNpar(); ++i) {
                double lo = 0., hi = 0.; fTurnOn->GetParLimits(i, lo, hi);
                const double v = fTurnOn->GetParameter(i);
                const bool pinned = hi > lo && (std::fabs(v - lo) < 1e-4 || std::fabs(v - hi) < 1e-4);
                fprintf(f_txtout, "%s = %.4f%s\n", fTurnOn->GetParName(i), v, pinned ? "   * AT FIT LIMIT" : "");
            }
        }
        return fTurnOn;
    }

    TF1* fitTurnOn(TGraphAsymmErrors* g){
        switch(fitting_mode){
        case pp_default:        return fitTurnOnDefault(g);
        case erf_plus_log:      return fitTurnOnErfPlusLog(g);
        case fermi_plus_log:    return fitTurnOnFermiPlusLog(g);
        case erf:               return fitTurnOnErf(g);
        case erf_plus_linear:   return fitTurnOnErfPlusLog(g);
        case fermi_plus_linear: return fitTurnOnFermiPlusLog(g);
        default:
            std::cerr << "Fitting mode invalid; defaulting to erf_plus_log\n";
            return fitTurnOnErfPlusLog(g);
        }
    }

    // shared canvas drawing; ctr is "" for pp, and "_ctrX_Y" for PbPb :contentReference[oaicite:11]{index=11} :contentReference[oaicite:12]{index=12}
    void drawOneCanvas(const std::string& trg, const std::string& musign, const std::string& ctr)
    {
        if (debug_mode)
            std::cout << "drawOneCanvas trg=" << trg << " musign=" << musign_maps[musign] << " ctr=" << ctr << "\n";

        gStyle->SetOptStat(0);

        std::string cname = ctr.empty()
            ? Form("c_%s_%s", trg.c_str(), musign.c_str())
            : Form("c_%s%s_%s", trg.c_str(), ctr.c_str(), musign.c_str());

        const bool big = q_eta_bins_for_pT_trg_effcy_graphs.size() > 20;
        TCanvas* c = new TCanvas(cname.c_str(), "Trigger Turn-on Curves", big ? 3200 : 1500, big ? 3000 : 1300);
        // pad grid derived from the bin count (10 coarse bins + legend since round 8);
        // a hardcoded 4x3 silently drew into the wrong pads when the count changed
        {
            const int nb = static_cast<int>(q_eta_bins_for_pT_trg_effcy_graphs.size());
            // ncols = ceil(sqrt(N)) >= nrows (subplot rule); N = bins + 1 legend pad
            const int ncols = big ? 7 : static_cast<int>(std::ceil(std::sqrt(nb + 1.0))), nrows = (nb + 1 + ncols - 1) / ncols;
            c->Divide(ncols, nrows);
        }
        c->SetGrid();

        int idx = 0;
        for (const auto& q_eta_bin : q_eta_bins_for_pT_trg_effcy_graphs){
            c->cd(idx + 1);
            gPad->SetLogx();

            // The legend lives in the reserved strip ABOVE the frame. Inside the frame there is
            // no safe corner: the turn-on sweeps the lower left and plateaus across the upper
            // right, and on the peripheral Pb+Pb panels the old box was drawn straight through
            // both the points and the fit.
            TLegend* leg = new TLegend(0.56, 0.735, 0.98, 0.795);
            leg->SetNColumns(2);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextSize(0.055);

            // graph name differs only by ctr insertion (exactly like your two files) :contentReference[oaicite:13]{index=13} :contentReference[oaicite:14]{index=14}
            std::string gname;
            if (ctr.empty()){
                gname = "g_pt2nd_vs_q_eta2nd_" + musign + "_" + trg_maps.at(trg) + "_sepr_py_" + q_eta_bin + "_divided";
            } else {
                gname = "g_pt2nd_vs_q_eta2nd";
                gname += ctr + "_" + musign + "_" + trg_maps.at(trg) + "_sepr_py_" + q_eta_bin + "_divided";
            }

            TGraphAsymmErrors* g = nullptr;
            if (use_fine_q_eta) {
                auto* hn = dynamic_cast<TH2*>(f->Get(("h_pt2nd_vs_q_eta2nd_" + musign + "_" + trg_maps.at(trg) + "_sepr").c_str()));
                auto* hd = dynamic_cast<TH2*>(f->Get(("h_pt2nd_vs_q_eta2nd_" + musign + "_" + trg + "_sepr").c_str()));
                if (!hn || !hd) throw std::runtime_error("fitter: num/den 2D hists missing for " + gname);
                g = Mu4FineQEta::MakeGraph(hn, hd, Mu4FineQEta::Ranges().at(idx), Mu4FineQEta::PtEdges(true), gname);
            } else {
                g = dynamic_cast<TGraphAsymmErrors*>(f->Get(gname.c_str()));
            }
            if (!g) {
                std::cerr << "Warning: graph " << gname << " not found in file.\n";
            ++idx;
                continue;
            }

            TF1* fit = fitTurnOn(g);
            if (!fit){
                std::cerr << "Warning: fit for graph " << gname << " is null\n";
            ++idx;
                continue;
            }

            // write fit function into output root file
            fit->Write();
            // ...and the points it was fitted to, under the graph's own name (g_<rest> beside
            // f_<rest>): the pp24 mu4 efficiency is applied as the INTERPOLATION of these points
            // below 6 GeV (blended into the fit over 6-8 GeV; Utilities/Mu4EffLowPtStitch.h,
            // docs/tracking/mu4_low_pt_interp_dr_fine_pt.md). Written BEFORE the drawing styles.
            g->Write(gname.c_str());

            g->SetMarkerColor(kBlack);
            g->SetLineColor(kBlack);
            g->SetMarkerStyle(20);
            g->SetMarkerSize(0.9);

            fit->SetLineColor(kRed);
            fit->SetLineWidth(2);

            // Axis text sized for a 3-column pad grid on a 1500x1000 canvas: at the ROOT
            // defaults the titles and labels come out at ~3 pt in the saved PNG, which is
            // unreadable once the figure is placed in a document. SetMoreLogLabels() adds the
            // intermediate decade ticks -- without it a 4-60 GeV log axis carries a single "10".
            gPad->SetLeftMargin(0.17);
            gPad->SetBottomMargin(0.18);
            gPad->SetTopMargin(0.30);   // reserved strip: equation, parameters, bin label, legend
            g->GetXaxis()->SetTitle("p_{T} [GeV]");
            g->GetYaxis()->SetTitle("#varepsilon_{single}");
            g->GetYaxis()->SetRangeUser(0, 1.1);
            g->GetXaxis()->SetTitleSize(0.085);  g->GetXaxis()->SetLabelSize(0.072);
            g->GetYaxis()->SetTitleSize(0.085);  g->GetYaxis()->SetLabelSize(0.072);
            g->GetYaxis()->SetTitleOffset(0.90);
            g->GetXaxis()->SetTitleOffset(0.95);
            g->GetXaxis()->SetMoreLogLabels();
            g->GetXaxis()->SetNoExponent();
            g->Draw("AP");
            // Draw over the FITTED range, taken from the TF1 itself so the number is never
            // retyped. adjustLogXRange stretches the axis to the reference histogram's first bin
            // (0.4 GeV), a decade below the lowest measured point, which squeezed the whole
            // turn-on into the right half of the frame.
            g->GetXaxis()->SetLimits(fit->GetXmin(), fit->GetXmax());
            if (use_fine_q_eta) {
                // pp24 0.1 q*eta: draw the fit AS APPLIED -- from the first measured point
                // (Mu4FineQEta::FitEvalMin), clamped to its range, capped at 1 (doc D7/D12).
                const double x0 = Mu4FineQEta::FitEvalMin(fit, g), x1 = fit->GetXmax();
                auto* ga = new TGraph(300);
                for (int k = 0; k < 300; ++k) {
                    const double x = x0 * std::pow(x1 / x0, k / 299.0);
                    ga->SetPoint(k, x, std::min(fit->Eval(x), 1.0));
                }
                ga->SetLineColor(fit->GetLineColor()); ga->SetLineWidth(fit->GetLineWidth()); ga->SetLineStyle(fit->GetLineStyle());
                ga->Draw("L SAME");
            } else {
                fit->Draw("SAME");
            }

            std::string musign_label = (musign == "sign1")? "#mu^{+}" : "#mu^{-}";
            auto q_eta_pair = hProjNameToPair(gname);
            std::string q_eta_label = Form("%.1f < q#upoint#eta < %.1f", q_eta_pair.first, q_eta_pair.second);

            leg->AddEntry(g, (trg_maps.at(trg) + ", " + musign_label).c_str(), "lp");
            leg->AddEntry(fit, "fit", "l");
            leg->Draw("SAME");

            // The fitted parameters, with the equation above them (atlas-plotting.md P2: a
            // drawn fit without its exact form and its parameter values fails). Written in the
            // upper-left, which the turn-on leaves empty at low pT.
            TLatex ft;
            ft.SetNDC();
            ft.SetTextFont(42);
            ft.SetTextSize(0.056);
            // two-line equation for the 0.1 binning AND the 5-parameter default form (one line is clipped in a
            // ceil(sqrt N)-column grid; plot review 2026-11-11); the q*eta label then moves to the bottom centre
            const bool two_line = use_fine_q_eta || fitting_mode == pp_default;
            if (!two_line) ft.DrawLatex(0.19, 0.750, q_eta_label.c_str());
            // 0.1 q*eta panels: the top is full (2-line equation + parameters + legend).
            else {
                // bottom CENTRE of the frame, above the inward tick marks: eps > ~0.5 at ~8-20 GeV in
                // every 0.1 panel, while the lower-right corner can hold a low high-pT point (plot review).
                ft.SetTextAlign(21); ft.SetTextSize(0.045);
                ft.DrawLatex(0.5 * (gPad->GetLeftMargin() + 1.0 - gPad->GetRightMargin()), gPad->GetBottomMargin() + 0.04, q_eta_label.c_str());
                ft.SetTextAlign(11); ft.SetTextSize(0.056);
            }
            ft.SetTextSize(0.058);
            // Written FLAT, not as nested fractions: a superscript inside a fraction denominator
            // inside an outer fraction renders as a smudge at this text size, which defeats the
            // point of drawing the equation at all.
            if (fitting_mode != erf_plus_log && fitting_mode != fermi_plus_log && fitting_mode != pp_default)
                throw std::runtime_error("SingleMuEffcyPtTurnOnFitter: the drawn equation is only "
                                         "written for erf_plus_log, fermi_plus_log and pp_default; add the "
                                         "form before enabling another fitting_mode");
            // The pivot printed in the equation is READ BACK from the fitted TF1 rather than
            // retyped: for the two drawn forms the log pivot IS pT_min, which is the TF1's
            // lower limit (only the pure-erf form offsets it by 0.1, and that form throws
            // just above). A hardcoded "4" here survived the 4 -> 4.5 range move as a figure
            // that misstated the function it was drawn from.
            const double log_pivot = fit->GetXmin();
            const char* eq_fmt = (fitting_mode == erf_plus_log)
                ? "#varepsilon = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))] "
                  "[1 + c ln(1+(p_{T}-%g)/%g)]"
                : (fitting_mode == pp_default)
                ? "#varepsilon = P / [1 + exp((x_{0}-p_{T})/w)] [1 + b u + d u^{2}], u = exp(-(p_{T}-%g)/#lambda)"   /* the 2nd pivot argument is unused */
                : "#varepsilon = P / [1 + exp((x_{0}-p_{T})/w)] #times "
                  "[1 + c ln(1+(p_{T}-%g)/%g)]";
            if (two_line) {   // two lines: one line is clipped at the pad edge
                ft.SetTextSize(0.050);
                if (fitting_mode == pp_default) {
                    ft.DrawLatex(0.19, 0.950, "#varepsilon = P / [1 + exp((x_{0}-p_{T})/w)]");
                    ft.DrawLatex(0.19, 0.900, Form("#times [1 + b u + d u^{2}], u = e^{-(p_{T}-%g)/#lambda}%s", log_pivot,
                                                   use_fine_q_eta ? ";  drawn: min(#varepsilon, 1)" : ""));   // coarse: note in the spare pad
                } else if (fitting_mode == erf_plus_log) {
                    ft.DrawLatex(0.19, 0.950, "#varepsilon = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))]");
                    ft.DrawLatex(0.19, 0.900, Form("#times [1 + c ln(1+(p_{T}-%g)/%g)];  drawn: min(#varepsilon, 1)", log_pivot, log_pivot));
                } else {
                    ft.DrawLatex(0.19, 0.950, "#varepsilon = P / [1 + exp((x_{0}-p_{T})/w)]");
                    ft.DrawLatex(0.19, 0.900, Form("#times [1 + c ln(1+(p_{T}-%g)/%g)];  drawn: min(#varepsilon, 1)", log_pivot, log_pivot));
                }
            } else {
                ft.DrawLatex(0.19, 0.945, Form(eq_fmt, log_pivot, log_pivot));
            }
            // EVERY free parameter of the drawn equation is printed: the logarithmic term adds
            // up to ~20 % by 60 GeV, so a reader given only P cannot reconstruct the curve they
            // are looking at.
            const double chi2ndf = fit->GetNDF() > 0 ? fit->GetChisquare() / fit->GetNDF() : 0.0;

            // A parameter that has run onto one of its own fit limits is a CONSTRAINT, not a
            // measurement, and must be identifiable as such. ABSOLUTE tolerance 1e-4 (as the fit_results
            // summary and the split plots): a tolerance relative to the limit range stops meaning anything
            // for wide ranges (memory reference_paratlimit_tolerance_scales; plot review 2026-11-11).
            auto at_limit = [&fit](int ipar) {
                double lo = 0., hi = 0.;
                fit->GetParLimits(ipar, lo, hi);
                if (hi <= lo) return "";                      // unbounded: nothing to report
                const double v = fit->GetParameter(ipar);
                const double tol = 1e-4;
                return (std::fabs(v - lo) < tol || std::fabs(v - hi) < tol) ? "*" : "";
            };
            const bool inv = (fitting_mode == pp_default);   // 6 parameters: P, x0, w, b, d, lambda
            const int i_plateau = (fitting_mode == erf_plus_log) ? 2 : 0;
            const int i_shape1  = (fitting_mode == erf_plus_log) ? 0 : 1;
            const int i_shape2  = (fitting_mode == erf_plus_log) ? 1 : 2;
            const bool any_at_limit = *at_limit(i_plateau) || *at_limit(i_shape1)
                                   || *at_limit(i_shape2)  || *at_limit(3) || (inv && (*at_limit(4) || *at_limit(5)));

            ft.SetTextSize(0.048);
            const double y_p1 = two_line ? 0.850 : 0.885, y_p2 = two_line ? 0.800 : 0.825;
            ft.DrawLatex(0.19, y_p1,
                         Form((fitting_mode == erf_plus_log)
                                  ? "P = %.3f%s, m = %.2f%s GeV, s = %.2f%s GeV"
                                  : "P = %.3f%s, x_{0} = %.2f%s GeV, w = %.2f%s GeV",
                              fit->GetParameter(i_plateau), at_limit(i_plateau),
                              fit->GetParameter(i_shape1),  at_limit(i_shape1),
                              fit->GetParameter(i_shape2),  at_limit(i_shape2)));
            if (inv)
                ft.DrawLatex(0.19, y_p2,
                             Form("b = %.3f%s, d = %.3f%s, #lambda = %.2f%s GeV,  #chi^{2}/ndf = %.2f%s",
                                  fit->GetParameter(3), at_limit(3), fit->GetParameter(4), at_limit(4),
                                  fit->GetParameter(5), at_limit(5), chi2ndf,
                                  (any_at_limit && use_fine_q_eta) ? "  (*: at limit)" : ""));
            else
                ft.DrawLatex(0.19, y_p2,
                             Form("c = %.4f%s,  #chi^{2}/ndf = %.2f%s",
                                  fit->GetParameter(3), at_limit(3), chi2ndf,
                                  (any_at_limit && use_fine_q_eta) ? "  (*: at limit)" : ""));

            ++idx;
        }

        std::string png_dir = plot_outdir.empty() ? (data_dir + fitting_outdir) : (plot_outdir + "/");
        // 0.1 q*eta (44 panels): no full-canvas PNG (user 2026-11-11, doc D38) -- the split PNGs are drawn by
        // plotting_codes/trig_effcy/mc_based/plot_mu4_singles_qeta_split.cxx into the same directory.
        if (use_fine_q_eta) return;
        if (trg == "mu4noL1") return;
        // coarse grid: the spare pad after the last q*eta panel carries the notes that do not fit above the frames
        if (fitting_mode == pp_default) {
            c->cd(static_cast<int>(q_eta_bins_for_pT_trg_effcy_graphs.size()) + 1);
            TLatex nt; nt.SetNDC(); nt.SetTextFont(42); nt.SetTextSize(0.065);
            // headline: what is plotted (sample, WP from wp_suffix, method; same wording as the 0.1-bin split plots)
            const std::string wp_text = wp_suffix.empty() ? "Tight" : (wp_suffix == "_medium_wp" ? "Medium" : wp_suffix);
            nt.DrawLatex(0.08, 0.88, ("pp 2024 data, " + wp_text + " muons, " + (musign == "sign1" ? "#mu^{+}" : "#mu^{-}")).c_str());
            nt.DrawLatex(0.08, 0.79, "#varepsilon_{single}: tag-and-probe");
            nt.DrawLatex(0.08, 0.71, "P(2mu4 | mu4 tag, #DeltaR > 0.8)");
            nt.DrawLatex(0.08, 0.57, "drawn: min(#varepsilon(p_{T}), 1)");
            nt.DrawLatex(0.08, 0.48, "*: fit parameter at its limit");
        }   // mu4_mu4noL1 is not maintained: fits kept in the file, no PNG (user rule)
        if (ctr.empty()){
            c->SaveAs(Form("%strg_effcy_pT_fitting_%s_%s.png",
                           png_dir.c_str(),
                           trg_maps.at(trg).c_str(), musign_maps.at(musign).c_str()));
        } else {
            c->SaveAs(Form("%strg_effcy_pT_fitting_%s%s_%s.png",
                           png_dir.c_str(),
                           trg_maps.at(trg).c_str(), ctr.c_str(), musign_maps.at(musign).c_str()));
        }
    }
};

// ============================================================
// Derived: PP
// ============================================================
class SingleMuEffcyPtTurnOnFitterPP : public SingleMuEffcyPtTurnOnFitterBase {
public:
    using SingleMuEffcyPtTurnOnFitterBase::SingleMuEffcyPtTurnOnFitterBase;

protected:
    void configureIO() override {
        std::string base = isBNL ? "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/"
                                 : "/Users/yuhanguo/Documents/physics/heavy-ion/dimuon/datasets/";
        data_dir = base + "pp_2024/";
        infile_name = data_dir + "histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid" + wp_suffix + ".root";
        h2d_ref_name = "h_pt2nd_vs_q_eta2nd_sign1_mu4";
        // D38: mu4/pT_fitting/{data_pp24, data_pp24_medium_wp, mc_pp24_full}/ (default form)
        plot_outdir = base + "plots/pp_trigger_efficiency/mu4/pT_fitting/" + (wp_suffix.empty() ? std::string("data_pp24") : "data_pp24" + wp_suffix);
        use_fine_q_eta = wp_suffix.empty();   // Tight; Medium stays coarse until it is rerun
    }
};

// ============================================================
// Derived: PbPb
// ============================================================
class SingleMuEffcyPtTurnOnFitterPbPb : public SingleMuEffcyPtTurnOnFitterBase, public PbPbBaseClass<SingleMuEffcyPtTurnOnFitterPbPb> {
public:
    int run_year = 25;
    int RunYear() const { return run_year; }

    SingleMuEffcyPtTurnOnFitterPbPb(
                                    int run_year_input = 25,
                                    const std::string ctr_binning_version_input = "default",
                                    bool debug_mode_input=false)
                    : SingleMuEffcyPtTurnOnFitterBase(debug_mode_input),
                      run_year(run_year_input){
                        ctr_binning_version = ctr_binning_version_input;
                    }


protected:
    void initialize() override {
        PbPbBaseClass<SingleMuEffcyPtTurnOnFitterPbPb>::InitializePbPb();
        SingleMuEffcyPtTurnOnFitterBase::initialize();
    }

    void configureIO() override {
        std::string yr = std::to_string(run_year);
        std::string base = isBNL ? "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/"
                                 : "/Users/yuhanguo/Documents/physics/heavy-ion/dimuon/datasets/";
        data_dir = base + "pbpb_20" + yr + "/";
        infile_name = data_dir + "histograms_real_pairs_pbpb_20" + yr + "_single_mu4_coarse_q_eta_bin_qeta_fid" + wp_suffix + ".root";
        h2d_ref_name = "h_pt2nd_vs_q_eta2nd_ctr0_5_sign1_mu4";
        plot_outdir = base + "plots/pbpb_trigger_efficiency/mu4/pT_fitting/pbpb" + yr + wp_suffix;
    }

    std::vector<std::string> centralitySuffixes() const override {
        return ctr_bins;
    }
};

// ------------------------------------------------------------
// ROOT entry points (like your originals)
// ------------------------------------------------------------
// wp_suffix: "" (nominal = TIGHT, default — unsuffixed filenames, matches the crossx convention) or
// "_medium_wp" (Medium systematic). Must match the suffix the RDF
// hist-filling writes on the input q*eta trigger-eff graph file.
void single_muon_trig_effcy_pT_fitting(const std::string& wp_suffix = "") {
    auto* fitter = new SingleMuEffcyPtTurnOnFitterPP();
    fitter->wp_suffix = wp_suffix;
    fitter->fitting_mode = SingleMuEffcyPtTurnOnFitterBase::pp_default;   // DEFAULT pp form, Tight and Medium (D43)
    fitter->Run();
    delete fitter;
}

void single_muon_trig_effcy_pT_fitting_PbPb(int year = 25, const std::string& wp_suffix = "") {
    auto* fitter = new SingleMuEffcyPtTurnOnFitterPbPb(year);
    fitter->wp_suffix = wp_suffix;
    fitter->fitting_mode = SingleMuEffcyPtTurnOnFitterBase::fermi_plus_log;
    fitter->Run();
    delete fitter;
}
