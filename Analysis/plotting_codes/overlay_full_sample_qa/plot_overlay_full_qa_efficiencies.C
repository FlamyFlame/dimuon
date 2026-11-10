// plot_overlay_full_qa_efficiencies.C
//
// DIAGNOSIS / QA plots (exempt from /review-plot) of the Pythia8+HIJING-overlay Pb+Pb-2024 FULL MC
// production: single-muon mu4 trigger efficiency and single-muon reconstruction efficiency.
// Purpose: expose a production misconfiguration (b, vertex, slice, isospin). NOT a final result.
// Tracking: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (Physics Procedure §4-§7).
//
// INPUTS = ntuple-processing (NTP) OUTPUT ONLY (provenance rule): the single-muon `muon_tree` of
//   (reco eff) ..._cfgset_b0to12_single_muon.root          (truth-seeded; gate truth pT>4.5, |truth eta|<2.4)
//   (mu4 eff)  ..._mc_trig_cfgset_b0to12_mupt4_single_muon.root (store_mc_trigger mode, reco pT cut 4.0 GeV;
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
//   q*eta: CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap (contiguous; q*eta >= 2.2 is not drawn).
//   centrality: PbPbBaseClass ctr_binning_map["default"] with 0-5 and 5-10 merged = the Physics Procedure
//          §4 classes 0-10, 10-20, 20-30, 30-50, 50-80 %. ev_centrality is the 1% class computed in the NTP
//          from the 2023 FCal edges (FCal_ET_Bins_PbPb2023; -1 beyond 85%). 50-80% is drawn only if usable
//          (rule: >= half of its (q*eta, pT) cells pass the N_eff mask below; show_ctr50_80 overrides).
//   b    : ev_cfg_b index -> FullSimSampleType.h OverlayPbPb24BLabels() (0-5, 5-9, 9-12 fm). "12+" (index 3,
//          b = 0 in truth) must never be mixed in: the macro THROWS if the input holds any ev_cfg_b == 3.
//
// ERRORS: weighted events, so plain binomial counting does not apply. Per bin, with W = Sum w (den),
//   eps = Sum w_pass / W and Var(eps) = [ (1-eps)^2 Sum w_pass^2 + eps^2 Sum w_fail^2 ] / W^2
//   (the weighted-binomial variance with the denominator weights held fixed; identical to TH1::Divide(..,"B")
//   on Sumw2 histograms). TEfficiency was not used: with weights it allows only the Bayesian/normal
//   options, which for this many-slice weight mixture add nothing over the formula above. Bins with
//   N_eff(den) = W^2 / Sum w^2 < kMinNeff are not drawn (and are flagged in the CSV): the variance formula
//   is not reliable there (e.g. eps = 0 or 1 with zero error).
//
// RUN 2 REFERENCE (reco eff only): the colleague's exact Run 2 MC fits (ATL-COM-PHYS-2021-1094)
//   EfficiencyCorrs/EffFiles/MuonRecoEffcyRun2MC_{tight,medium}.root, TF1 tf1_eff_fit_cent{C}_eta{E},
//   drawn as continuous functions (exact pT) over their own fitted range only (no extrapolation).
//   q*eta map: each Run 3 coarse bin -> the Run 2 bin (CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap_run2,
//     colleague eta index E == that slice index, see build_run2_reco_eff_placeholder.C) that CONTAINS it:
//     (-0.5,0) and (0,0.5) -> Run 2 (-0.5,0.5); (2.0,2.2) -> Run 2 (2.0,2.4).
//   centrality map (colleague file definition EffFiles/muon_reco_effcy_run2.txt: original 0-5,5-10,10-15,
//     15-20,20-30,30-40,40-50,50-60,60-80,80-90,90-100 = idx 0-10; added {0,100},{0,10},{10,20},{20,40},
//     {40,60},{0,20},{80,100} = idx 11-17; same map as build_run2_reco_eff_placeholder.C):
//     0-10 -> 12, 10-20 -> 13, 20-30 -> 4 (exact matches).  30-50 and 50-80 have NO single Run 2 bin:
//     both sub-curves are drawn (30-40 -> 5 and 40-50 -> 6; 50-60 -> 7 and 60-80 -> 8), never averaged.
//   Per-b views carry no Run 2 curve (their centrality mixture matches no Run 2 bin).
//
// Usage (ROOT, after `source /usatlas/u/yuhanguo/setup.sh`, from any cwd):
//   root -l -b -q 'plot_overlay_full_qa_efficiencies.C+("<reco_file>","<mu4_file>","<outdir>",true,-1)'
//   defaults = the FINAL full-sample files and the final output base.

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

#include <algorithm>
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

const int kColors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 1};
const int kMarkers[] = {20, 21, 22, 33, 34, 29};

// ---- event classes -------------------------------------------------------------------------------
struct EvClass {
    std::string tag, label, cut;
    bool is_ctr;
    int ctr_lo, ctr_hi;        // centrality classes only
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
                     std::to_string(lo) + "-" + std::to_string(hi) + "%",
                     "ev_centrality >= " + std::to_string(lo) + " && ev_centrality < " + std::to_string(hi),
                     true, lo, hi});
    }
    return v;
}

std::vector<EvClass> BClasses() {
    const auto& tags = OverlayPbPb24BTags();
    const auto& labs = OverlayPbPb24BLabels();
    const std::vector<int> idx = {0, 1, 2};   // config set b0to12 (OverlayPbPb24ConfigSet); "12+" never mixed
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
    g->SetMarkerStyle(kMarkers[icol % 6]); g->SetMarkerSize(0.8);
    g->SetMarkerColor(kColors[icol % 6]); g->SetLineColor(kColors[icol % 6]);
    return g;
}

// ---- Run 2 reference ------------------------------------------------------------------------------
// colleague centrality index per Run 2 sub-interval, for each of our centrality classes (see header)
std::vector<std::pair<std::string, int>> Run2CentFor(int lo, int hi) {
    if (lo == 0  && hi == 10) return {{"0-10%", 12}};
    if (lo == 10 && hi == 20) return {{"10-20%", 13}};
    if (lo == 20 && hi == 30) return {{"20-30%", 4}};
    if (lo == 30 && hi == 50) return {{"30-40%", 5}, {"40-50%", 6}};
    if (lo == 50 && hi == 80) return {{"50-60%", 7}, {"60-80%", 8}};
    throw std::runtime_error("Run2CentFor: no Run 2 centrality mapping for " + std::to_string(lo) + "-" + std::to_string(hi));
}

int Run2EtaFor(const std::pair<float, float>& q3) {
    static const CommonEffcyConfig cfg{};
    const auto& r2 = cfg.q_eta_proj_ranges_coarse_incl_gap_run2;
    for (size_t i = 0; i < r2.size(); ++i)
        if (q3.first >= r2[i].first - 1e-4 && q3.second <= r2[i].second + 1e-4) return (int)i;
    throw std::runtime_error("Run2EtaFor: Run 3 q*eta bin not contained in any Run 2 bin");
}

TF1* GetRun2(TFile* f, int cidx, int eidx, double xlo, double xhi, int icol, int lstyle) {
    const std::string nm = "tf1_eff_fit_cent" + std::to_string(cidx) + "_eta" + std::to_string(eidx);
    TF1* t = dynamic_cast<TF1*>(f->Get(nm.c_str()));
    if (!t) throw std::runtime_error("Run 2 fit missing: " + nm);
    TF1* c = (TF1*)t->Clone((nm + "_c" + std::to_string(icol) + std::to_string(lstyle)).c_str());
    c->SetRange(std::max(xlo, t->GetXmin()), std::min(xhi, t->GetXmax()));   // fitted range only
    c->SetNpx(lstyle == 1 ? 400 : 60);   // few points keep the dash pattern visible in PNG
    c->SetLineColor(kColors[icol % 6]); c->SetLineStyle(lstyle); c->SetLineWidth(2);
    return c;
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
    bool run2;
};

// ---- one efficiency: book, fill, print counts, CSV, plots -----------------------------------------
void RunOne(const EffSpec& s, const std::string& outdir, const std::string& wp, int show_ctr50_80,
            const std::string& sample_label) {
    static const CommonEffcyConfig ecfg{};
    const QEtaBinning& qbins = ecfg.q_eta_proj_ranges_coarse_incl_gap;
    const int nQ = (int)qbins.size();
    const std::vector<EvClass> ctrs = CentralityClasses();
    const std::vector<EvClass> bs   = BClasses();

    std::cout << "\n==== " << s.name << " efficiency (" << wp << ") ====\n  input: " << s.file << "\n";
    if (gSystem->AccessPathName(s.file.c_str())) throw std::runtime_error("input missing: " + s.file);

    ROOT::RDataFrame df0("muon_tree", s.file);
    // "12+" (b = 0 fm in truth) must never be combined with the other b intervals (Physics Procedure §1, §8)
    auto n12 = df0.Filter("ev_cfg_b == 3").Count();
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
    if (*n12 > 0) throw std::runtime_error(s.file + " holds " + std::to_string(*n12) + " \"12+\" muons (ev_cfg_b==3): never mix");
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
    for (size_t ic = 0; ic < ctrs.size(); ++ic) {
        if (ctrs[ic].ctr_lo == 50 && ctrs[ic].ctr_hi == 80) {
            const bool usable = frac_ok[ic] >= 0.5;
            const bool draw = (show_ctr50_80 < 0) ? usable : (show_ctr50_80 > 0);
            std::cout << "  50-80%: " << (100 * frac_ok[ic]) << "% of (q*eta,pT) cells pass N_eff>=" << kMinNeff
                      << " -> " << (usable ? "usable" : "NOT usable") << "; " << (draw ? "DRAWN" : "not drawn")
                      << (show_ctr50_80 < 0 ? " (auto)" : " (forced)") << "\n";
            if (!draw) continue;
        }
        ctr_draw.push_back((int)ic);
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
    if (s.run2) {
        const std::string r2 = kRun2Dir + "MuonRecoEffcyRun2MC_" + wp + ".root";
        fr2.reset(TFile::Open(r2.c_str(), "READ"));
        if (!fr2 || fr2->IsZombie()) throw std::runtime_error("cannot open " + r2);
    }

    const int ncols = (int)std::ceil(std::sqrt((double)nQ));
    const int nrows = (int)std::ceil((double)nQ / ncols);
    const std::string wp_lab = (wp == "tight") ? "Tight" : "Medium";
    const double xlo = s.edges.front(), xhi = s.edges.back();

    // ---- view A: one canvas per class (centrality classes drawn + b classes), q*eta subplots ----
    // the b classes are overlaid together on one grid canvas (view C) below; view A loops centrality only
    for (int ic : ctr_draw) {
        TCanvas c("cA", "", 380 * ncols, 320 * nrows);
        c.Divide(ncols, nrows, 0.001, 0.001);
        std::vector<TObject*> keep;
        TGraphAsymmErrors* g_leg = nullptr; std::vector<std::pair<TF1*, std::string>> f_leg;
        for (int iq = 0; iq < nQ; ++iq) {
            c.cd(iq + 1); gPad->SetLogx(); gPad->SetTicks(1, 1);
            gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.04);
            Frame(s.edges, s.xtitle, s.ytitle, 0.055);
            if (s.run2) {
                const int e2 = Run2EtaFor(qbins[iq]);
                const auto r2c = Run2CentFor(all[ic].ctr_lo, all[ic].ctr_hi);
                int ls = 1;
                for (const auto& rc : r2c) {
                    TF1* f = GetRun2(fr2.get(), rc.second, e2, xlo, xhi, 1, ls == 1 ? 1 : 2);
                    f->Draw("same"); keep.push_back(f);
                    if (iq == 0) f_leg.push_back({f, "Run 2 MC fit, " + rc.first});
                    ++ls;
                }
            }
            auto* g = MakeGraph(pts[ic][iq], 0); g->Draw("P same"); keep.push_back(g);
            if (iq == 0) g_leg = g;
            Latex(0.20, 0.88, QEtaLabel(qbins[iq]), 0.055);
        }
        c.cd(nQ + 1 <= ncols * nrows ? nQ + 1 : nQ);
        TLegend* lg = new TLegend(0.05, 0.25, 0.95, 0.65); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.065);
        lg->AddEntry(g_leg, ("Pythia8+HIJING, " + all[ic].label).c_str(), "pe");
        for (auto& fl : f_leg) lg->AddEntry(fl.first, fl.second.c_str(), "l");
        if (nQ + 1 <= ncols * nrows) {
            lg->Draw();
            Latex(0.05, 0.85, sample_label, 0.07);
            Latex(0.05, 0.75, wp_lab + " muons, " + all[ic].label, 0.07);
        }
        c.SaveAs((od + s.name + "_eff_vs_pt_" + all[ic].tag + "_" + wp + ".png").c_str());
        for (auto* o : keep) delete o;
    }

    // ---- view B: one canvas per q*eta bin, centrality classes overlaid ----
    for (int iq = 0; iq < nQ; ++iq) {
        TCanvas c("cB", "", 800, 650);
        c.SetLogx(); c.SetTicks(1, 1); c.SetLeftMargin(0.12); c.SetBottomMargin(0.12); c.SetRightMargin(0.04); c.SetTopMargin(0.05);
        Frame(s.edges, s.xtitle, s.ytitle, 0.045);
        TLegend* lg = new TLegend(0.50, 0.14, 0.95, 0.14 + 0.045 * (s.run2 ? 2.2 : 1.0) * ctr_draw.size());
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.032);
        std::vector<TObject*> keep;
        for (size_t k = 0; k < ctr_draw.size(); ++k) {
            const int ic = ctr_draw[k];
            if (s.run2) {
                int ls = 0;
                for (const auto& rc : Run2CentFor(all[ic].ctr_lo, all[ic].ctr_hi)) {
                    TF1* f = GetRun2(fr2.get(), rc.second, Run2EtaFor(qbins[iq]), xlo, xhi, (int)k, ls == 0 ? 1 : 2);
                    f->Draw("same"); keep.push_back(f);
                    lg->AddEntry(f, ("Run 2 MC fit, " + rc.first).c_str(), "l");
                    ++ls;
                }
            }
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
        if (nQ + 1 <= ncols * nrows) {
            c.cd(nQ + 1);
            TLegend* lg = new TLegend(0.05, 0.25, 0.95, 0.65); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.065);
            for (size_t k = 0; k < bs.size(); ++k) lg->AddEntry(gl[k], ("Pythia8+HIJING, " + bs[k].label).c_str(), "pe");
            lg->Draw();
            Latex(0.05, 0.85, sample_label, 0.07);
            Latex(0.05, 0.75, wp_lab + " muons, all centralities", 0.07);
        }
        c.SaveAs((od + s.name + "_eff_vs_pt_b_overlay_" + wp + ".png").c_str());
        for (auto* o : keep) delete o;
    }
    std::cout << "  outputs -> " << od << "\n";
}

}  // namespace ovqa

void plot_overlay_full_qa_efficiencies(
    std::string reco_file = ovqa::kDataDir + "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12_single_muon.root",
    std::string mu4_file  = ovqa::kDataDir + "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_mc_trig_cfgset_b0to12_mupt4_single_muon.root",
    std::string outdir    = ovqa::kPlotRoot + "hijing_overlay_full_sample_qa/",
    bool useTight = true,       // nominal WP = Tight; false -> Medium (pass_medium, Run 2 medium fits, medium_wp/ subdir)
    int show_ctr50_80 = -1)     // -1 auto (usability rule), 0 never, 1 always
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

    RunOne(mu4, outdir, wp, show_ctr50_80, sample_label);
    RunOne(reco, outdir, wp, show_ctr50_80, sample_label);
}
