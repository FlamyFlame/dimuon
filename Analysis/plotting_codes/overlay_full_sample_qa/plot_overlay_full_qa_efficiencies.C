// plot_overlay_full_qa_efficiencies.C
//
// DIAGNOSIS / QA plots (exempt from /review-plot) of the Pythia8+HIJING-overlay Pb+Pb-2024 FULL MC
// production: single-muon mu4 trigger efficiency and single-muon reconstruction efficiency.
// Purpose: expose a production misconfiguration (b, vertex, slice, isospin). NOT a final result.
// Tracking: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (Physics Procedure §4-§7).
//
// INPUTS = ntuple-processing (NTP) OUTPUT ONLY (provenance rule): the single-muon `muon_tree` of
//   (reco eff) ..._cfgset_b0to12p_single_muon.root          (truth-seeded; gate truth pT>4.5, |truth eta|<2.4)
//   (mu4 eff)  ..._mc_trig_cfgset_b0to12p_mupt4_single_muon.root (store_mc_trigger mode, reco pT cut 4.0 GeV;
//              gate = reco-matched Pythia muon, reco pT>3, |eta|<2.6; pass_tight already holds reco pT>=4.0,
//              |eta|<2.4, dp/p, d0/z0)
// All muons are Pythia muons (NTP truth-seeded on the generator block); no HIJING selection is added.
// ev_weight = AMI sigma*eff_filt(e8599) * r_iso / N(beam,slice) * w_z  (MC is ALWAYS weighted).
//
// DEFINITIONS (WP = Tight by default, Medium reachable via useTight=false; distinct output subdir):
//   reco eff  eps = Sum w [reco_match && pass_WP] / Sum w [all]     vs TRUTH pT, TRUTH q*eta = truth_charge*truth_eta
//   mu4 eff   eps = Sum w [pass_WP && passmu4]   / Sum w [pass_WP]  vs RECO  pT, RECO  q*eta = charge*eta
//   (Pb+Pb trigger = HLT_mu4; numerator has NO other requirement.)
//
// BINNINGS (never retyped):
//   pT   : ParamsSet::pT_bins_8 ++ ParamsSet::pT_bins_60 = the single-muon mu4 Step-1 axis of the data
//          tag-and-probe and of FillMCTrigEffHists ("pT_bins_single_muon", 4.0 -> 60 GeV, log). That axis
//          contains the 8.0 edge twice (one zero-width bin); the duplicate is dropped here (it holds nothing).
//          mu4: the full axis (from 4.0, the 4.0-4.5 segment included).
//          reco: the SAME axis, starting at its edge ParamsSet::single_mu_pt_coarse_bins.front() (= 4.5, the
//          truth gate of the reco-eff tree) so no bin is partly below the gate.
//   q*eta: mu4  -> CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap (contiguous; q*eta >= 2.2 not drawn).
//          reco -> CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap_run2 (the 9 Run 2 bins, user 2026-11-11,
//                  so Run 3 and Run 2 points are compared in identical cells).
//   centrality: mu4  -> PbPbBaseClass ctr_binning_map["default"] with 0-5 and 5-10 merged = 0-10, 10-20, 20-30,
//          30-50, 50-80 % (50-80 drawn only if usable: >= half of its (q*eta, pT) cells pass the N_eff mask;
//          show_ctr50_80 overrides).
//          reco -> the Run 2 Appendix F.1 classes (ATL-COM-PHYS-2021-1094 Figs. 86-92; user 2026-11-11):
//          0-10, 10-20, 20-30, 30-40, 40-50, 50-60, 60-80 %. ev_centrality = 1% OCCUPANCY-matched class (D26: OverlayEvGeo::ApplySingle; was the 2023 FCal edges)
//          (FCal_ET_Bins_PbPb2023, computed in the NTP; -1 beyond 85%). A class whose Run 3 cells all fail the
//          N_eff mask shows Run 2 alone in its own canvas (before 2026-12-16 the MC reached only ~65 %, b <= 12 fm).
//   b    : ev_cfg_b index -> FullSimSampleType.h OverlayPbPb24BLabels() (0-5, 5-9, 9-12, > 12 fm; config set b0to12p since
//          2026-12-16 -- b > 12 fm = the re-merged regenerated 12+, the obsolete b = 0 production is refused by the NTP).
//
// ERRORS: weighted events, so plain binomial counting does not apply. Per bin, with W = Sum w (den),
//   eps = Sum w_pass / W and Var(eps) = [ (1-eps)^2 Sum w_pass^2 + eps^2 Sum w_fail^2 ] / W^2
//   (the weighted-binomial variance with the denominator weights held fixed; identical to TH1::Divide(..,"B")
//   on Sumw2 histograms). TEfficiency was not used: with weights it allows only the Bayesian/normal
//   options, which for this many-slice weight mixture add nothing over the formula above. Bins with
//   N_eff(den) = W^2 / Sum w^2 < kMinNeff are not drawn (and are flagged in the CSV): the variance formula
//   is not reliable there (e.g. eps = 0 or 1 with zero error).
//
// RUN 2 REFERENCE (reco eff only): the RAW Run 2 MC efficiency points (no fit; user 2026-11-11) of the
//   colleague's Run 2 HIJING-overlay MC (ATL-COM-PHYS-2021-1094 App. F.1), EfficiencyCorrs/EffFiles/
//   MuonRecoEffcyRun2MC_{tight,medium}.root, TGraphAsymmErrors gr_Eff_cent{C}_eta{E}: numerator AND denominator
//   filled at TRUTH pT (EfficiencyCorrs/NoOverlayMC.C h_Eff_Num/h_Eff_Den) = the same definition as here
//   (gr_Eff_rec puts the numerator at reco pT and is NOT used). Eta index E == our q*eta bin index (identical
//   binning, checked). Centrality index C from the file definition EffFiles/muon_reco_effcy_run2.txt
//   (original 0-5,5-10,10-15,15-20,20-30,30-40,40-50,50-60,60-80,80-90,90-100 = idx 0-10; added {0,100},
//   {0,10},{10,20},{20,40},{40,60},{0,20},{80,100} = idx 11-17): 0-10 -> 12, 10-20 -> 13, 20-30 -> 4,
//   30-40 -> 5, 40-50 -> 6, 50-60 -> 7, 60-80 -> 8. Run 2 is Pb+Pb 5.02 TeV with its own centrality calibration.
//   Drawn only in the per-centrality canvases (view A); all other views are Run 3 only.
//   View D: one HIGH-RESOLUTION PNG (gStyle image scaling) with all centrality classes overlaid in each q*eta
//   subplot (= all view-B canvases on one page), for zooming in.
//
// Usage (ROOT, after `source /usatlas/u/yuhanguo/setup.sh`, from any cwd):
//   D29: mu4 and reco need different weight tags -> one process each:
//   OVERLAY_EVGEO_WEIGHT=<OverlayEvGeo::kTrigTag> root -l -b -q 'plot_overlay_full_qa_efficiencies.C+("<reco_file>","<mu4_file>","<outdir>",true,-1,"mu4")'
//   root -l -b -q 'plot_overlay_full_qa_efficiencies.C+("<reco_file>","<mu4_file>","<outdir>",true,-1,"reco")'
//   defaults = the FINAL full-sample files and the final output base.

#include <algorithm>
#include <TFile.h>
#include <TF1.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TGraphAsymmErrors.h>
#include <ROOT/RDataFrame.hxx>
#include "../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/PbPbBaseClass.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../RDFBasedHistFilling/CommonEffcyConfig.h"

namespace ovqa {

const std::string kPlotRoot   = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
const std::string kDataDir    = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/";
const std::string kRun2Dir    = "/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/EfficiencyCorrs/EffFiles/";
const double      kMinNeff    = 10.0;   // per-bin N_eff(den) below which a point is not drawn

const int kColors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 1, kCyan + 2, kGray + 2};
const int kMarkers[] = {20, 21, 22, 33, 34, 29, 23, 47};

// ---- event classes -------------------------------------------------------------------------------
struct EvClass {
    std::string tag, label, cut;
    bool is_ctr;
    int ctr_lo, ctr_hi;        // centrality classes only
    int run2_cent = -1;        // Run 2 file centrality index (Run 2 binning only)
};

std::vector<EvClass> CentralityClasses() {
    struct Helper : public PbPbBaseClass<Helper> {
        friend class PbPbBaseClass<Helper>;
        int RunYear() const { return 24; }
        using PbPbBaseClass<Helper>::InitializePbPb;
        using PbPbBaseClass<Helper>::ctr_bin_edges;
    };
    Helper h;
    h.ctr_binning_version = "default";
    h.InitializePbPb();
    std::vector<int> e = h.ctr_bin_edges;
    // merge 0-5 + 5-10 -> 0-10 (Physics Procedure §4); require the edge to exist rather than assume it
    auto it5 = std::find(e.begin(), e.end(), 5);
    if (it5 == e.end() || e.front() != 0) throw std::runtime_error("CentralityClasses: default edges lack 0/5");
    e.erase(it5);
    const std::vector<int> expect = {0, 10, 20, 30, 50, 80};   // §4 classes, checked against the source
    if (e != expect) throw std::runtime_error("CentralityClasses: default ctr binning no longer gives the §4 classes");
    std::vector<EvClass> v;
    for (size_t i = 0; i + 1 < e.size(); ++i) {
        const int lo = e[i], hi = e[i + 1];
        v.push_back({"ctr" + std::to_string(lo) + "_" + std::to_string(hi),
                     std::to_string(lo) + "-" + std::to_string(hi) + "% occupancy",
                     "ev_centrality >= " + std::to_string(lo) + " && ev_centrality < " + std::to_string(hi),
                     true, lo, hi});
    }
    return v;
}

// Run 2 Appendix F.1 centrality classes and their index in the Run 2 file (see header)
std::vector<EvClass> Run2CentralityClasses() {
    const std::vector<std::array<int, 3>> c = {{0, 10, 12}, {10, 20, 13}, {20, 30, 4}, {30, 40, 5},
                                               {40, 50, 6}, {50, 60, 7}, {60, 80, 8}};
    std::vector<EvClass> v;
    for (const auto& x : c) {
        const int lo = x[0], hi = x[1];
        EvClass e{"ctr" + std::to_string(lo) + "_" + std::to_string(hi), std::to_string(lo) + "-" + std::to_string(hi) + "% occupancy",
                  "ev_centrality >= " + std::to_string(lo) + " && ev_centrality < " + std::to_string(hi), true, lo, hi};
        e.run2_cent = x[2];
        v.push_back(e);
    }
    return v;
}

std::vector<EvClass> BClasses() {
    const auto& tags = OverlayPbPb24BTags();
    const auto& labs = OverlayPbPb24BLabels();
    std::vector<int> idx;   // b intervals of the production config set (b0to12p since 2026-12-16: incl. b > 12 fm)
    for (const auto& zb : OverlayPbPb24ConfigSet(FullSimOverlayProductionConfigSet())) if (std::find(idx.begin(), idx.end(), zb.second) == idx.end()) idx.push_back(zb.second);
    std::sort(idx.begin(), idx.end());
    std::vector<EvClass> v;
    for (int ib : idx) {
        std::string lab = labs.at(ib);   // "b 0-5 fm" -> "b = 0-5 fm"
        if (lab.rfind("b ", 0) == 0) lab = "b = " + lab.substr(2);
        v.push_back({tags.at(ib), lab, "ev_cfg_b == " + std::to_string(ib), false, -1, -1});
    }
    return v;
}

// ---- per-cell histograms -------------------------------------------------------------------------
struct Cell {   // one (event class, q*eta bin)
    ROOT::RDF::RResultPtr<TH1D> den_w, num_w, den_raw, num_raw;
};
struct Point { double lo, hi, eff, err, sumw_den, neff_den; long raw_den, raw_num; bool ok; };

std::vector<Point> MakePoints(Cell& c) {   // non-const: RResultPtr deref is non-const
    std::vector<Point> pts;
    const TH1D& d = *c.den_w; const TH1D& n = *c.num_w;
    for (int ib = 1; ib <= d.GetNbinsX(); ++ib) {
        Point p{};
        p.lo = d.GetXaxis()->GetBinLowEdge(ib); p.hi = d.GetXaxis()->GetBinUpEdge(ib);
        const double W = d.GetBinContent(ib), W2 = std::pow(d.GetBinError(ib), 2);
        const double P = n.GetBinContent(ib), P2 = std::pow(n.GetBinError(ib), 2);
        p.sumw_den = W;
        p.neff_den = (W2 > 0) ? W * W / W2 : 0.0;
        p.raw_den = std::lround(c.den_raw->GetBinContent(ib));
        p.raw_num = std::lround(c.num_raw->GetBinContent(ib));
        if (W > 0) {
            p.eff = P / W;
            const double F2 = std::max(0.0, W2 - P2);   // Sum w_fail^2
            p.err = std::sqrt(std::max(0.0, (1 - p.eff) * (1 - p.eff) * P2 + p.eff * p.eff * F2)) / W;
        }
        p.ok = (W > 0 && p.neff_den >= kMinNeff);
        if (p.ok && (p.eff < -1e-9 || p.eff > 1 + 1e-9))
            throw std::runtime_error("efficiency outside [0,1] in bin [" + std::to_string(p.lo) + "," + std::to_string(p.hi) + ")");
        pts.push_back(p);
    }
    return pts;
}

TGraphAsymmErrors* MakeGraph(const std::vector<Point>& pts, int icol) {
    auto* g = new TGraphAsymmErrors();
    for (const auto& p : pts) {
        if (!p.ok) continue;
        const double x = std::sqrt(p.lo * p.hi);   // log-axis bin centre
        const int k = g->GetN();
        g->SetPoint(k, x, p.eff);
        g->SetPointError(k, x - p.lo, p.hi - x, p.err, p.err);
    }
    g->SetMarkerStyle(kMarkers[icol % 8]); g->SetMarkerSize(0.8);
    g->SetMarkerColor(kColors[icol % 8]); g->SetLineColor(kColors[icol % 8]);
    return g;
}

// ---- Run 2 reference: raw efficiency points ------------------------------------------------------
TGraphAsymmErrors* GetRun2Graph(TFile* f, int cidx, int eidx) {
    const std::string nm = "gr_Eff_cent" + std::to_string(cidx) + "_eta" + std::to_string(eidx);
    auto* t = dynamic_cast<TGraphAsymmErrors*>(f->Get(nm.c_str()));
    if (!t) throw std::runtime_error("Run 2 efficiency graph missing: " + nm);
    auto* g = (TGraphAsymmErrors*)t->Clone((nm + "_c").c_str());
    g->SetMarkerStyle(24); g->SetMarkerSize(0.8); g->SetMarkerColor(kRed + 1); g->SetLineColor(kRed + 1);
    return g;
}

// ---- drawing helpers -------------------------------------------------------------------------------
std::string QEtaLabel(const std::pair<float, float>& q) {
    char b[64]; snprintf(b, sizeof(b), "%.1f < q#eta < %.1f", q.first, q.second); return b;
}

TH1D* Frame(const std::vector<double>& edges, const std::string& xtitle, const std::string& ytitle, double ts) {
    static int nf = 0;
    auto* h = new TH1D(("frame" + std::to_string(nf++)).c_str(), "", 1, edges.front(), edges.back());
    h->SetMinimum(0.0); h->SetMaximum(1.15);
    h->GetXaxis()->SetTitle(xtitle.c_str()); h->GetYaxis()->SetTitle(ytitle.c_str());
    h->GetXaxis()->SetMoreLogLabels(); h->GetXaxis()->SetNoExponent();
    h->GetXaxis()->SetTitleSize(ts); h->GetYaxis()->SetTitleSize(ts);
    h->GetXaxis()->SetLabelSize(ts * 0.85); h->GetYaxis()->SetLabelSize(ts * 0.85);
    h->GetXaxis()->SetTitleOffset(1.1); h->GetYaxis()->SetTitleOffset(1.2);
    h->SetStats(0);
    h->Draw("AXIS");
    TLine* l = new TLine(edges.front(), 1.0, edges.back(), 1.0); l->SetLineStyle(3); l->SetLineColor(kGray + 1); l->Draw();
    return h;
}

void Latex(double x, double y, const std::string& s, double size, int align = 11) {
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(size); t.SetTextAlign(align); t.DrawLatex(x, y, s.c_str());
}

struct EffSpec {
    std::string name;      // "mu4" | "reco"
    std::string subdir;    // "trig_eff" | "reco_eff"
    std::string file, ptvar, qetaexpr, den, num;
    std::string xtitle, ytitle;
    std::vector<double> edges;
    bool run2;             // reco: Run 2 binnings + Run 2 raw points + high-resolution view D
};

// ---- one efficiency: book, fill, print counts, CSV, plots -----------------------------------------
void RunOne(const EffSpec& s, const std::string& outdir, const std::string& wp, int show_ctr50_80,
            const std::string& sample_label) {
    static const CommonEffcyConfig ecfg{};
    const QEtaBinning& qbins = s.run2 ? ecfg.q_eta_proj_ranges_coarse_incl_gap_run2 : ecfg.q_eta_proj_ranges_coarse_incl_gap;
    const int nQ = (int)qbins.size();
    const std::vector<EvClass> ctrs = s.run2 ? Run2CentralityClasses() : CentralityClasses();
    const std::vector<EvClass> bs   = BClasses();

    std::cout << "\n==== " << s.name << " efficiency (" << wp << ") ====\n  input: " << s.file << "\n";
    if (gSystem->AccessPathName(s.file.c_str())) throw std::runtime_error("input missing: " + s.file);

    ROOT::RDataFrame df_raw("muon_tree", s.file);
    // D26 (pbpb_overlay_full_efficiencies.md, user 2026-12-02): event-geometry weights + OCCUPANCY-matched centrality
    // (ev_weight, ev_centrality redefined; class labels say "occupancy")
    ROOT::RDF::RNode df0 = OverlayEvGeo::ApplySingle(df_raw, s.file);
    // b index 3 = b > 12 fm: VALID since the re-merged regenerated 12+ (b0to12p, 2026-12-16); the obsolete b = 0 production is
    // refused upstream by the NTP (merge tid guard), so no b filter here
    auto nall = df0.Count();
    auto nbad = df0.Filter("ev_cfg_b < 0 || ev_cfg_b > 3").Count();
    auto df = df0.Define("qeta_v", s.qetaexpr).Define("ptv", s.ptvar);

    std::vector<std::vector<Cell>> cells;       // [class][q]
    std::vector<EvClass> all = ctrs; all.insert(all.end(), bs.begin(), bs.end());
    const int nB = (int)s.edges.size() - 1;
    for (size_t ic = 0; ic < all.size(); ++ic) {
        auto dc = df.Filter(all[ic].cut);
        std::vector<Cell> row;
        for (int iq = 0; iq < nQ; ++iq) {
            const float lo = qbins[iq].first, hi = qbins[iq].second;
            auto dq = dc.Filter([lo, hi](float q) { return q >= lo && q < hi; }, {"qeta_v"});
            auto dd = dq.Filter(s.den);
            auto dn = dq.Filter(s.num);
            const std::string t = s.name + "_" + all[ic].tag + "_q" + std::to_string(iq);
            Cell c;
            c.den_w   = dd.Histo1D({("dw_" + t).c_str(), "", nB, s.edges.data()}, "ptv", "ev_weight");
            c.num_w   = dn.Histo1D({("nw_" + t).c_str(), "", nB, s.edges.data()}, "ptv", "ev_weight");
            c.den_raw = dd.Histo1D({("dr_" + t).c_str(), "", nB, s.edges.data()}, "ptv");
            c.num_raw = dn.Histo1D({("nr_" + t).c_str(), "", nB, s.edges.data()}, "ptv");
            row.push_back(c);
        }
        cells.push_back(row);
    }
    if (*nbad > 0) throw std::runtime_error(s.file + ": ev_cfg_b outside 0-3");
    std::cout << "  muon_tree entries: " << *nall << "\n";

    // points + per-class count printout
    std::vector<std::vector<std::vector<Point>>> pts(all.size());
    std::vector<double> frac_ok(all.size(), 0.0);
    printf("  %-14s %12s %14s %12s %12s %10s\n", "class", "raw_den", "sumw_den", "N_eff_den", "minQ_N_eff", "cells_ok");
    for (size_t ic = 0; ic < all.size(); ++ic) {
        double W = 0, W2 = 0, minq = 1e300; long R = 0; int nok = 0;
        for (int iq = 0; iq < nQ; ++iq) {
            pts[ic].push_back(MakePoints(cells[ic][iq]));
            const TH1D& d = *cells[ic][iq].den_w;
            double wq = 0, w2q = 0;
            for (int ib = 1; ib <= d.GetNbinsX(); ++ib) { wq += d.GetBinContent(ib); w2q += std::pow(d.GetBinError(ib), 2); }
            W += wq; W2 += w2q; minq = std::min(minq, w2q > 0 ? wq * wq / w2q : 0.0);
            R += std::lround(cells[ic][iq].den_raw->Integral(1, d.GetNbinsX()));
            for (const auto& p : pts[ic][iq]) nok += p.ok;
        }
        frac_ok[ic] = double(nok) / double(nQ * nB);
        printf("  %-14s %12ld %14.6g %12.1f %12.1f %6d/%d\n", all[ic].label.c_str(), R, W, W2 > 0 ? W * W / W2 : 0.0,
               minq, nok, nQ * nB);
    }

    // 50-80 % decision
    std::vector<int> ctr_draw;   // indices into all[] of drawn centrality classes
    std::vector<int> ctr_view_a;   // per-centrality canvases (Run 2 binning: every class; Run 2 is always there)
    for (size_t ic = 0; ic < ctrs.size(); ++ic) {
        if (s.run2) {
            ctr_view_a.push_back((int)ic);
            if (frac_ok[ic] > 0) ctr_draw.push_back((int)ic);   // overlays: classes with any usable Run 3 point
            else std::cout << "  " << ctrs[ic].label << ": no Run 3 cell passes N_eff>=" << kMinNeff << " -> Run 2 only in its canvas, not in overlays\n";
            continue;
        }
        if (ctrs[ic].ctr_lo == 50 && ctrs[ic].ctr_hi == 80) {
            const bool usable = frac_ok[ic] >= 0.5;
            const bool draw = (show_ctr50_80 < 0) ? usable : (show_ctr50_80 > 0);
            std::cout << "  50-80%: " << (100 * frac_ok[ic]) << "% of (q*eta,pT) cells pass N_eff>=" << kMinNeff
                      << " -> " << (usable ? "usable" : "NOT usable") << "; " << (draw ? "DRAWN" : "not drawn")
                      << (show_ctr50_80 < 0 ? " (auto)" : " (forced)") << "\n";
            if (!draw) continue;
        }
        ctr_draw.push_back((int)ic);
        ctr_view_a.push_back((int)ic);
    }

    const std::string od = outdir + s.subdir + "/" + (wp == "tight" ? "" : "medium_wp/");
    gSystem->mkdir(od.c_str(), kTRUE);

    // CSV (all classes, drawn or not)
    {
        std::ofstream csv(od + s.name + "_eff_vs_pt_" + wp + ".csv");
        csv << "view,class,qeta_lo,qeta_hi,pt_lo,pt_hi,eff,err,raw_den,raw_num,sumw_den,neff_den,drawn\n";
        for (size_t ic = 0; ic < all.size(); ++ic)
            for (int iq = 0; iq < nQ; ++iq)
                for (const auto& p : pts[ic][iq])
                    csv << (all[ic].is_ctr ? "centrality" : "b") << "," << all[ic].label << "," << qbins[iq].first << ","
                        << qbins[iq].second << "," << p.lo << "," << p.hi << "," << p.eff << "," << p.err << ","
                        << p.raw_den << "," << p.raw_num << "," << p.sumw_den << "," << p.neff_den << "," << p.ok << "\n";
    }

    std::unique_ptr<TFile> fr2;
    double frame_lo = s.edges.front();
    if (s.run2) {
        const std::string r2 = kRun2Dir + "MuonRecoEffcyRun2MC_" + wp + ".root";
        fr2.reset(TFile::Open(r2.c_str(), "READ"));
        if (!fr2 || fr2->IsZombie()) throw std::runtime_error("cannot open " + r2);
        // identical q*eta binning is what makes eta index == our bin index; check it, don't assume it
        if (qbins.size() != 9) throw std::runtime_error("Run 2 q*eta binning must have 9 bins");
        // the Run 2 axis starts below our 4.5 GeV gate: extend the frame to the Run 2 range
        auto* g0 = GetRun2Graph(fr2.get(), ctrs[0].run2_cent, 0);
        frame_lo = std::min(frame_lo, g0->GetX()[0] - g0->GetEXlow()[0]);
        delete g0;
    }
    std::vector<double> frame_edges = {frame_lo, s.edges.back()};

    const int ncols = (int)std::ceil(std::sqrt((double)nQ));
    const int nrows = (int)std::ceil((double)nQ / ncols);
    const std::string wp_lab = (wp == "tight") ? "Tight" : "Medium";

    // ---- view A: one canvas per class (centrality classes drawn + b classes), q*eta subplots ----
    // the b classes are overlaid together on one grid canvas (view C) below; view A loops centrality only
    for (int ic : ctr_view_a) {
        TCanvas c("cA", "", 380 * ncols, 320 * nrows);
        c.Divide(ncols, nrows, 0.001, 0.001);
        std::vector<TObject*> keep;
        TGraphAsymmErrors *g_leg = nullptr, *r2_leg = nullptr;
        for (int iq = 0; iq < nQ; ++iq) {
            c.cd(iq + 1); gPad->SetLogx(); gPad->SetTicks(1, 1);
            gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.04);
            Frame(frame_edges, s.xtitle, s.ytitle, 0.055);
            if (s.run2) {
                auto* r = GetRun2Graph(fr2.get(), all[ic].run2_cent, iq); r->Draw("P same"); keep.push_back(r);
                if (iq == 0) r2_leg = r;
            }
            auto* g = MakeGraph(pts[ic][iq], 0); g->Draw("P same"); keep.push_back(g);
            if (iq == 0) g_leg = g;
            Latex(0.20, 0.88, QEtaLabel(qbins[iq]), 0.055);
        }
        // legend: in a free pad if the grid has one, else in the empty low-efficiency corner of pad 1
        const bool free_pad = nQ + 1 <= ncols * nrows;
        c.cd(free_pad ? nQ + 1 : 1);
        TLegend* lg = free_pad ? new TLegend(0.05, 0.25, 0.95, 0.65) : new TLegend(0.40, 0.18, 0.97, 0.42);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(free_pad ? 0.065 : 0.045);
        lg->SetHeader((wp_lab + " muons, " + all[ic].label).c_str());
        lg->AddEntry(g_leg, "Run 3 Pythia8+HIJING", "pe");
        if (r2_leg) lg->AddEntry(r2_leg, "Run 2 HIJING overlay MC", "pe");
        lg->Draw();
        c.SaveAs((od + s.name + "_eff_vs_pt_" + all[ic].tag + "_" + wp + ".png").c_str());
        for (auto* o : keep) delete o;
    }

    // ---- view B: one canvas per q*eta bin, centrality classes overlaid ----
    for (int iq = 0; iq < nQ; ++iq) {
        TCanvas c("cB", "", 800, 650);
        c.SetLogx(); c.SetTicks(1, 1); c.SetLeftMargin(0.12); c.SetBottomMargin(0.12); c.SetRightMargin(0.04); c.SetTopMargin(0.05);
        Frame(s.edges, s.xtitle, s.ytitle, 0.045);
        TLegend* lg = new TLegend(0.50, 0.14, 0.95, 0.14 + 0.045 * ctr_draw.size());
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.032);
        std::vector<TObject*> keep;
        for (size_t k = 0; k < ctr_draw.size(); ++k) {
            const int ic = ctr_draw[k];
            auto* g = MakeGraph(pts[ic][iq], (int)k); g->Draw("P same"); keep.push_back(g);
            lg->AddEntry(g, ("Pythia8+HIJING, " + all[ic].label).c_str(), "pe");
        }
        lg->Draw();
        Latex(0.16, 0.89, sample_label, 0.038);
        Latex(0.16, 0.84, wp_lab + " muons, " + QEtaLabel(qbins[iq]), 0.038);
        c.SaveAs((od + s.name + "_eff_vs_pt_ctr_overlay_qeta" + std::to_string(iq) + "_" + wp + ".png").c_str());
        for (auto* o : keep) delete o;
    }

    // ---- view C: impact-parameter sanity check, b intervals overlaid, centrality inclusive ----
    {
        TCanvas c("cC", "", 380 * ncols, 320 * nrows);
        c.Divide(ncols, nrows, 0.001, 0.001);
        std::vector<TObject*> keep; std::vector<TGraphAsymmErrors*> gl;
        for (int iq = 0; iq < nQ; ++iq) {
            c.cd(iq + 1); gPad->SetLogx(); gPad->SetTicks(1, 1);
            gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.04);
            Frame(s.edges, s.xtitle, s.ytitle, 0.055);
            for (size_t k = 0; k < bs.size(); ++k) {
                const int ic = (int)(ctrs.size() + k);
                auto* g = MakeGraph(pts[ic][iq], (int)k); g->Draw("P same"); keep.push_back(g);
                if (iq == 0) gl.push_back(g);
            }
            Latex(0.20, 0.88, QEtaLabel(qbins[iq]), 0.055);
        }
        {
            const bool free_pad = nQ + 1 <= ncols * nrows;
            c.cd(free_pad ? nQ + 1 : 1);
            TLegend* lg = free_pad ? new TLegend(0.05, 0.25, 0.95, 0.65) : new TLegend(0.40, 0.18, 0.97, 0.48);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(free_pad ? 0.065 : 0.045);
            lg->SetHeader((sample_label + ", " + wp_lab + " muons, all centralities").c_str());
            for (size_t k = 0; k < bs.size(); ++k) lg->AddEntry(gl[k], bs[k].label.c_str(), "pe");
            lg->Draw();
        }
        c.SaveAs((od + s.name + "_eff_vs_pt_b_overlay_" + wp + ".png").c_str());
        for (auto* o : keep) delete o;
    }
    // ---- view D (reco): all view-B overlays on ONE high-resolution page, q*eta subplots ----
    if (s.run2) {
        const float scale_old = gStyle->GetImageScaling();
        gStyle->SetImageScaling(4.);   // PNG rendered at 4x the canvas size (~6800 x 5800 px): zoomable
        TCanvas c("cD", "", 570 * ncols, 480 * nrows);
        c.Divide(ncols, nrows, 0.001, 0.001);
        std::vector<TObject*> keep;
        for (int iq = 0; iq < nQ; ++iq) {
            c.cd(iq + 1); gPad->SetLogx(); gPad->SetTicks(1, 1);
            gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.04);
            Frame(s.edges, s.xtitle, s.ytitle, 0.050);
            TLegend* lg = new TLegend(0.55, 0.15, 0.96, 0.15 + 0.050 * ctr_draw.size());
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.040);
            for (size_t k = 0; k < ctr_draw.size(); ++k) {
                const int ic = ctr_draw[k];
                auto* g = MakeGraph(pts[ic][iq], (int)k); g->SetMarkerSize(0.7); g->Draw("P same"); keep.push_back(g);
                lg->AddEntry(g, all[ic].label.c_str(), "pe");
            }
            lg->Draw();
            Latex(0.16, 0.89, QEtaLabel(qbins[iq]), 0.050);
            if (iq == 0) Latex(0.16, 0.82, sample_label + ", " + wp_lab + " muons", 0.040);
        }
        c.SaveAs((od + s.name + "_eff_vs_pt_ctr_overlay_all_qeta_hires_" + wp + ".png").c_str());
        for (auto* o : keep) delete o;
        gStyle->SetImageScaling(scale_old);
    }
    std::cout << "  outputs -> " << od << "\n";
}

}  // namespace ovqa

void plot_overlay_full_qa_efficiencies(
    std::string reco_file = ovqa::kDataDir + "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12p_single_muon.root",
    std::string mu4_file  = ovqa::kDataDir + "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_mc_trig_cfgset_b0to12p_mupt4_single_muon.root",
    std::string outdir    = ovqa::kPlotRoot + "hijing_overlay_full_sample_qa/",
    bool useTight = true,       // nominal WP = Tight; false -> Medium (pass_medium, Run 2 medium fits, medium_wp/ subdir)
    int show_ctr50_80 = -1,     // -1 auto (usability rule), 0 never, 1 always
    std::string which = "")     // REQUIRED: "mu4" | "reco" (no default, no "both"): D29 (2026-12-07) -- the mu4 (trigger) and reco parts use DIFFERENT event-geometry
                                // weight tags (mu4: OVERLAY_EVGEO_WEIGHT = OverlayEvGeo::kTrigTag; reco: default), one tag per process
{
    using namespace ovqa;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetEndErrorSize(0);

    // output-location guard: plots/results only in the DATA area, absolute paths
    if (outdir.empty() || outdir[0] != '/' || outdir.rfind(kPlotRoot, 0) != 0 || outdir.find("..") != std::string::npos)
        throw std::runtime_error("outdir must be an absolute path under " + kPlotRoot + " (got '" + outdir + "')");
    if (outdir.back() != '/') outdir += "/";

    const std::string wp = useTight ? "tight" : "medium";
    const std::string pass_wp = useTight ? "pass_tight" : "pass_medium";

    // pT axis (see header): pT_bins_8 ++ pT_bins_60, duplicate 8.0 edge removed
    ParamsSet pms;
    std::vector<double> pt = pms.pT_bins_8;
    pt.insert(pt.end(), pms.pT_bins_60.begin(), pms.pT_bins_60.end());
    pt.erase(std::unique(pt.begin(), pt.end(), [](double a, double b) { return std::fabs(a - b) < 1e-9; }), pt.end());
    for (size_t i = 1; i < pt.size(); ++i) if (!(pt[i] > pt[i - 1])) throw std::runtime_error("pT axis not increasing");
    const double reco_lo = pms.single_mu_pt_coarse_bins.front();   // truth gate of the reco-eff tree
    auto it = std::find_if(pt.begin(), pt.end(), [&](double e) { return std::fabs(e - reco_lo) < 1e-6; });
    if (it == pt.end()) throw std::runtime_error("reco-eff start " + std::to_string(reco_lo) + " is not an edge of the pT axis");
    std::vector<double> pt_reco(it, pt.end());

    const std::string sample_label = "Pythia8+HIJING Pb+Pb 2024 MC";

    EffSpec mu4{"mu4", "trig_eff", mu4_file, "pt", "charge * eta", pass_wp, pass_wp + " && passmu4",
                "#it{p}_{T}^{reco} [GeV]", "#varepsilon_{mu4}", pt, false};
    EffSpec reco{"reco", "reco_eff", reco_file, "truth_pt", "truth_charge * truth_eta", "true", "reco_match && " + pass_wp,
                 "#it{p}_{T}^{truth} [GeV]", "#varepsilon_{reco}", pt_reco, true};

    if (which != "mu4" && which != "reco") throw std::runtime_error("which must be mu4 | reco (D29: the two parts need different weight tags, one per process), got '" + which + "'");
    const std::string tag = OverlayEvGeo::Get().tag;
    if (which != "reco" && tag != OverlayEvGeo::kTrigTag)
        throw std::runtime_error("mu4 part needs OVERLAY_EVGEO_WEIGHT=" + std::string(OverlayEvGeo::kTrigTag) + " (D29), got '" + tag + "'");
    if (which != "mu4" && tag != OverlayEvGeo::kDefaultTag)
        throw std::runtime_error("reco part needs the default weight tag " + std::string(OverlayEvGeo::kDefaultTag) + ", got '" + tag + "'");
    if (which != "reco") RunOne(mu4, outdir, wp, show_ctr50_80, sample_label);
    if (which != "mu4") RunOne(reco, outdir, wp, show_ctr50_80, sample_label);
}
