// diag_pair_eta_fwd_plateau.cxx  --  DIAGNOSIS plots (exempt from /review-plot, user rule 2026-10-12)
//
// Question (user 2026-11-23): the pp24 2mu4 Step-3 dR fits show a large-dR baseline C >~ 1.1 in the
// pair-pT cells 3..5 of ParamsSet::pair_pt_coarse_bins (25.8-36.7, 36.7-52.2, 52.2-74.2 GeV) x the forward
// |eta^pair| cell (last range of CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap and its mirror),
// in both the 3- and 9-cell eta^pair groupings. Hypothesis: a pair in a 0.2-wide |eta^pair| cell with
// dR > 0.4 needs a large |dphi|, so the dR plateau probes the phi modularity of the MS / toroid.
//
// PROVENANCE (NTuple-Processing Provenance rule): reads the ntuple-processing OUTPUT (the mc_trig pair
// tree of pp_full, opposite-sign tree sign2 = the live Step-3 series) and reproduces Step 3 by
// INCLUDING FillMCTrigEffHists.cxx: same sample config, same MCTrigEffBinning::DefinePairColumns,
// same MCTrigEffPairSel::Step3PairSelection(gap cut on, Mu4FineQEta::UsedForMC), same MCEffEvaluator
// on the same MC singles fit file (DrCorrSinglesFitFile, applied form), same trigger (pass2mu4),
// same weights (denominator `weight`, numerator weight/(eps1 eps2)), same conditional errors
// (dr_correction_ratio.h). Self-check: the dR ratio filled here is compared bin by bin with the
// live Step-3 product (h_mc_dr_os_zoom_vs_pt_eta_{num,denom}), and the macro THROWS on a mismatch.
// Domain: dR < dr_zoom upper edge (= the Step-3 fit range [0, 1]). |deta|, |dphi| are the
// ntuple-processing deta = eta1 - eta2 and dphi = phi1 - phi2 folded to [-pi, pi], in absolute value
// (the m1/m2 order carries no physics here). Binning of the new axes: the dr_zoom edges (0.05 wide).
//
// Run (ACLiC, from this directory, after `source /usatlas/u/yuhanguo/setup.sh`):
//   root -l -b -q 'diag_pair_eta_fwd_plateau.cxx+'
// Output: <out_base>/step3_dr_fit/pair_eta_2_2.2_plateau_diagnosis/*.png + diag_hists.root

#include "../../../RDFBasedHistFilling/FillMCTrigEffHists.cxx"
#include "dr_correction_ratio.h"

#include <TCanvas.h>
#include <TLatex.h>
#include <TLine.h>
#include <TProfile.h>
#include <TStyle.h>

namespace DiagFwd {

struct Cell {
    int ipt;                    // index into pair_pt_coarse
    double pt_lo, pt_hi;
    std::string tag, text;
    ROOT::RDF::RResultPtr<TH2D> h_deta_dphi, h_eta_phi, h_dphi_dr;
    ROOT::RDF::RResultPtr<TProfile> p_dphi_dr;
    // [var][num, denom, errA, errB], var = 0 |deta|, 1 |dphi|, 2 dR (self-check)
    ROOT::RDF::RResultPtr<TH1D> h1[3][4];
};

void DrawText(const std::vector<std::string>& lines, double x, double y, double dy = 0.052, double sz = 0.040)
{
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(sz);
    for (size_t i = 0; i < lines.size(); ++i) t.DrawLatex(x, y - i * dy, lines[i].c_str());
}

} // namespace DiagFwd

void diag_pair_eta_fwd_plateau(int ipt_first = 3, int ipt_last = 5)
{
    using namespace MCTrigEff;
    using namespace DiagFwd;
    const std::string sample = "pp_full";
    const bool use_tight_wp = true;
    if (MCTrigEffBinning::IsTruth())
        throw std::runtime_error("diag_pair_eta_fwd_plateau: reco binning space only (unset MCTRIGEFF_BINNING)");
    if (gSystem->Getenv("MCTRIGEFF_NO_GAPCUT"))
        throw std::runtime_error("diag_pair_eta_fwd_plateau: the gap cut is part of the nominal Step 3");

    const SampleConfig cfg = GetSampleConfig(sample, use_tight_wp, 24, 0);
    const Binnings bins = MakeBinnings();
    const bool kMu4Fine = Mu4FineQEta::UsedForMC(sample, use_tight_wp, false);
    const bool mu4_stitch = true;   // as FillMCTrigEffHists for pp_full, nominal (Effective() decides)

    MCEffEvaluator* ev = new MCEffEvaluator();
    ev->LoadFits(DrCorrSinglesFitFile(cfg.products, use_tight_wp, ""), mu4_stitch);
    if (ev->fine_q_eta != kMu4Fine) throw std::runtime_error("singles fit stamp disagrees with Mu4FineQEta::UsedForMC");

    // forward |eta^pair| cell = last coarse range and its mirror (bins of the Step-3 3D)
    const std::vector<double>& pe = bins.pair_eta_coarse;
    const size_t ne = pe.size();
    if (std::fabs(pe[0] + pe[ne - 1]) > 1e-6 || std::fabs(pe[1] + pe[ne - 2]) > 1e-6)
        throw std::runtime_error("pair_eta_coarse is not mirror-symmetric");
    const double aeta_lo = pe[ne - 2], aeta_hi = pe[ne - 1];
    const std::string fwd_sel = Form("((b_pair_eta >= %.10g && b_pair_eta < %.10g) || (b_pair_eta >= %.10g && b_pair_eta < %.10g))",
                                     pe[ne - 2], pe[ne - 1], pe[0], pe[1]);
    const double dr_max = bins.dr_zoom.back();
    const std::vector<double>& ax = bins.dr_zoom;   // 0.05-wide edges, reused for |deta|, |dphi|, dR
    const int nax = (int)ax.size() - 1;

    // ---- Step-3 node, opposite sign (sign2), mirrors FillMCTrigEffHists (C) ----
    const std::string tree = "muon_pair_tree_sign2";
    ROOT::RDataFrame rdf(tree, cfg.pair_file);
    const std::string pair_wp_col = MCTrigEffPairSel::PairWpBranch(use_tight_wp);
    const std::string wp_col = use_tight_wp ? "pass_tight" : "pass_medium";
    MCTrigEffPairSel::RequirePairWpColumn(rdf.GetColumnNames(), pair_wp_col, cfg.pair_file + ":" + tree);
    ROOT::RDF::RNode dp = rdf;
    dp = dp.Alias("pair_wp", pair_wp_col)
           .Alias("m1_pt", "m1.pt").Alias("m1_eta", "m1.eta").Alias("m1_charge", "m1.charge")
           .Alias("m1_wp", "m1." + wp_col).Alias("m1_passmu4", "m1.passmu4")
           .Alias("m1_truth_pt", "m1.truth_pt").Alias("m1_truth_eta", "m1.truth_eta")
           .Alias("m2_pt", "m2.pt").Alias("m2_eta", "m2.eta").Alias("m2_charge", "m2.charge")
           .Alias("m2_wp", "m2." + wp_col).Alias("m2_passmu4", "m2.passmu4")
           .Alias("m2_truth_pt", "m2.truth_pt").Alias("m2_truth_eta", "m2.truth_eta");
    dp = MCTrigEffBinning::DefinePairColumns(dp);
    dp = dp.Filter(MCTrigEffPairSel::Step3PairSelection(true, kMu4Fine), "step3 selection")
           .Filter(fwd_sel, "forward |eta^pair| cell")
           .Filter(Form("b_dr < %.10g", dr_max), "dR fit domain")
           .Define("adeta", "(double)fabs(deta)")
           .Define("adphi", "(double)fabs(dphi)")
           .Define("pphi", "(double)pair_phi")
           .Define("aeta_pair", "(double)fabs(b_pair_eta)");
    auto add_eps = [&](ROOT::RDF::RNode n, const std::string& tag, const std::string& cpt,
                       const std::string& ceta, const std::string& cq) {
        return n.Define("eps" + tag, [ev](float pt, float eta, int q) { return ev->Eval(pt, eta, q); }, {cpt, ceta, cq});
    };

    std::vector<Cell> cells;
    for (int i = ipt_first; i <= ipt_last; ++i) {
        Cell c; c.ipt = i; c.pt_lo = bins.pair_pt_coarse.at(i); c.pt_hi = bins.pair_pt_coarse.at(i + 1);
        c.tag = Form("pairpt_%.1f_%.1f", c.pt_lo, c.pt_hi);
        c.text = Form("p_{T}^{pair} #in [%.1f, %.1f) GeV", c.pt_lo, c.pt_hi);
        auto d = dp.Filter(Form("b_pair_pt >= %.10g && b_pair_pt < %.10g", c.pt_lo, c.pt_hi), c.tag);
        const std::string u = "_" + c.tag;
        c.h_deta_dphi = d.Histo2D({("h_deta_dphi" + u).c_str(), ";|#Delta#phi|;|#Delta#eta|", nax, ax.data(), nax, ax.data()},
                                  "adphi", "adeta", "weight");
        c.h_eta_phi = d.Histo2D({("h_eta_phi" + u).c_str(), ";#phi^{pair};|#eta^{pair}|", 64, -M_PI, M_PI, 10, aeta_lo, aeta_hi},
                                "pphi", "aeta_pair", "weight");
        c.h_dphi_dr = d.Histo2D({("h_dphi_dr" + u).c_str(), ";#DeltaR;|#Delta#phi|", nax, ax.data(), nax, ax.data()},
                                "b_dr", "adphi", "weight");
        c.p_dphi_dr = d.Profile1D({("p_dphi_dr" + u).c_str(), ";#DeltaR;#LT|#Delta#phi|#GT", nax, ax.data()},
                                  "b_dr", "adphi", "weight");
        auto dn = add_eps(add_eps(d.Filter("pass2mu4", "2mu4"), "1", "b1_pt", "b1_eta", "b1_charge"),
                          "2", "b2_pt", "b2_eta", "b2_charge")
                      .Define("w_inv", "weight / (eps1 * eps2)")
                      .Define("w_errA", "w_inv * w_inv")
                      .Define("w_errB", "w_inv * w_inv * eps1 * eps2");
        const char* vars[3] = {"adeta", "adphi", "b_dr"};
        const char* vn[3] = {"deta", "dphi", "dr"};
        for (int v = 0; v < 3; ++v) {
            auto mk = [&](const std::string& nd) {
                return ROOT::RDF::TH1DModel((std::string("h_") + vn[v] + "_" + nd + u).c_str(), "", nax, ax.data());
            };
            c.h1[v][0] = dn.Histo1D(mk("num"), vars[v], "w_inv");
            c.h1[v][1] = d.Histo1D(mk("denom"), vars[v], "weight");
            c.h1[v][2] = dn.Histo1D(mk("errA"), vars[v], "w_errA");
            c.h1[v][3] = dn.Histo1D(mk("errB"), vars[v], "w_errB");
        }
        cells.push_back(c);
    }
    std::cout << "event loop over " << cfg.pair_file << ":" << tree << std::endl;
    cells[0].h_deta_dphi->GetEntries();   // trigger the loop
    std::cout << "evaluations: " << ev->n_eval << ", floor firings: " << ev->n_floor << std::endl;

    auto ratio = [](Cell& c, int v) {
        TH1D* r = (TH1D*)c.h1[v][0]->Clone(Form("r_%d_%s", v, c.tag.c_str()));
        r->SetDirectory(nullptr);
        r->Divide(c.h1[v][1].GetPtr());
        SetConditionalRatioErrors(r, c.h1[v][1].GetPtr(), c.h1[v][2].GetPtr(), c.h1[v][3].GetPtr());
        return r;
    };

    // ---- self-check against the live Step-3 product ----
    {
        const std::string pf = DrCorrHistFile(cfg.products, use_tight_wp, "_step3");
        TFile f(pf.c_str(), "READ");
        auto* n3 = (TH3D*)f.Get("h_mc_dr_os_zoom_vs_pt_eta_num");
        auto* d3 = (TH3D*)f.Get("h_mc_dr_os_zoom_vs_pt_eta_denom");
        if (!n3 || !d3) throw std::runtime_error("self-check: Step-3 OS zoom 3D missing in " + pf);
        const int nz = d3->GetNbinsZ();
        double maxrel = 0;
        for (auto& c : cells) {
            const int iy = c.ipt + 1;
            for (int ix = 1; ix <= nax; ++ix) {
                const double N = n3->GetBinContent(ix, iy, 1) + n3->GetBinContent(ix, iy, nz);
                const double D = d3->GetBinContent(ix, iy, 1) + d3->GetBinContent(ix, iy, nz);
                const double mN = c.h1[2][0]->GetBinContent(ix), mD = c.h1[2][1]->GetBinContent(ix);
                if (D > 0) maxrel = std::max(maxrel, std::fabs(mD / D - 1));
                if (N > 0) maxrel = std::max(maxrel, std::fabs(mN / N - 1));
            }
            TH1D* r = ratio(c, 2);
            printf("  %s dR ratio:", c.tag.c_str());
            for (int ix = 1; ix <= nax; ++ix) printf(" %.3f", r->GetBinContent(ix));
            printf("\n");
        }
        printf("self-check vs %s: max |rel diff| num/denom = %.2e\n", pf.c_str(), maxrel);
        if (maxrel > 1e-6) throw std::runtime_error("self-check FAILED: this fill does not reproduce the live Step 3");
    }

    // ---- plots ----
    const std::string outdir = cfg.products.out_base + DrCorrStepDir(sample, "step3_fit")
                             + "/pair_eta_2_2.2_plateau_diagnosis/";
    if (outdir.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0) throw std::runtime_error("outdir not in the data area: " + outdir);
    gSystem->mkdir(outdir.c_str(), true);
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    const std::string eta_text = Form("%.1f #leq |#eta^{pair}| < %.1f, #DeltaR < %.0f", aeta_lo, aeta_hi, dr_max);
    std::string hdr = cfg.products.sample_text;   // keep the physical identity only (up to the first ")")
    if (hdr.find(')') != std::string::npos) hdr = hdr.substr(0, hdr.find(')') + 1);
    const std::string sel_text = "Tight, opposite sign";

    auto pad_style = [](TVirtualPad* p, bool twod) {
        p->SetLeftMargin(0.14); p->SetBottomMargin(0.13); p->SetTopMargin(0.20);
        p->SetRightMargin(twod ? 0.16 : 0.04);
    };
    auto axis_style = [](TH1* h) {
        h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05);
        h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045);
        h->GetZaxis()->SetLabelSize(0.04); h->GetYaxis()->SetTitleOffset(1.3);
    };
    auto heads = [&](const Cell& c) {
        DrawText({hdr, sel_text + ", " + c.text, eta_text}, 0.14, 0.95, 0.055, 0.042);
    };

    auto draw2d = [&](const std::string& name, auto getter, bool with_prof) {
        TCanvas cv(("c_" + name).c_str(), "", 1950, 620);
        cv.Divide(3, 1);
        for (size_t i = 0; i < cells.size(); ++i) {
            auto* p = cv.cd(i + 1); pad_style(p, true);
            TH2D* h = getter(cells[i]);
            h->SetTitle(""); axis_style(h); h->GetZaxis()->SetTitle("");
            // log z: the pair density falls by ~4 decades from (0,0) to the dR ~ 1 edge; linear hides the plateau region
            p->SetLogz(); h->Draw("COLZ");
            if (with_prof) {
                TProfile* pr = cells[i].p_dphi_dr.GetPtr();
                pr->SetLineColor(kRed); pr->SetLineWidth(2); pr->SetMarkerColor(kRed);
                pr->SetMarkerStyle(20); pr->SetMarkerSize(0.6);
                pr->Draw("E1 SAME");   // empty bins are not drawn (a step line would fall to 0 there)
            }
            heads(cells[i]);
        }
        cv.SaveAs((outdir + name + ".png").c_str());
    };
    draw2d("deta_vs_dphi", [](Cell& c) { return c.h_deta_dphi.GetPtr(); }, false);
    draw2d("pair_eta_vs_pair_phi", [](Cell& c) { return c.h_eta_phi.GetPtr(); }, false);
    draw2d("dphi_vs_dr_profile", [](Cell& c) { return c.h_dphi_dr.GetPtr(); }, true);

    {   // 2 x 3: row 1 |deta|, row 2 |dphi|
        TCanvas cv("c_ratio", "", 1950, 1200);
        cv.Divide(3, 2);
        const char* xt[2] = {"|#Delta#eta(#mu_{1}, #mu_{2})|", "|#Delta#phi(#mu_{1}, #mu_{2})|"};
        for (int v = 0; v < 2; ++v)
            for (size_t i = 0; i < cells.size(); ++i) {
                auto* p = cv.cd(v * 3 + i + 1); pad_style(p, false);
                TH1D* r = ratio(cells[i], v);
                double lo = 1e9, hi = -1e9;
                for (int b = 1; b <= r->GetNbinsX(); ++b) {
                    // range from well-measured points only (rel. error < 25 %); sparse tail bins may fall outside
                    if (r->GetBinContent(b) <= 0 || r->GetBinError(b) > 0.25 * r->GetBinContent(b)) continue;
                    lo = std::min(lo, r->GetBinContent(b) - r->GetBinError(b));
                    hi = std::max(hi, r->GetBinContent(b) + r->GetBinError(b));
                }
                const double m = 0.1 * (hi - lo);
                r->SetMinimum(std::min(lo - m, 0.95)); r->SetMaximum(std::max(hi + m, 1.05));
                r->SetTitle(""); axis_style(r);
                r->GetXaxis()->SetTitle(xt[v]);
                r->GetYaxis()->SetTitle("#varepsilon_{2mu4}^{pair} / (#varepsilon_{1}#varepsilon_{2})");
                r->SetMarkerStyle(20); r->SetMarkerSize(1.0); r->SetLineColor(kBlack); r->SetMarkerColor(kBlack);
                r->Draw("E1");
                TLine l(ax.front(), 1, ax.back(), 1); l.SetLineStyle(2); l.SetLineColor(kGray + 2); l.Draw();
                r->Draw("E1 SAME");
                heads(cells[i]);
            }
        cv.SaveAs((outdir + "dr_correction_vs_deta_dphi.png").c_str());
    }

    TFile fo((outdir + "diag_hists.root").c_str(), "RECREATE");
    for (auto& c : cells) {
        c.h_deta_dphi->Write(); c.h_eta_phi->Write(); c.h_dphi_dr->Write(); c.p_dphi_dr->Write();
        for (int v = 0; v < 3; ++v) for (int k = 0; k < 4; ++k) c.h1[v][k]->Write();
    }
    fo.Close();
    std::cout << "wrote " << outdir << std::endl;
}
