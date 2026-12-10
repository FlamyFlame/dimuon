// =================================================================================================
// build_pbpb24_pair_eta_reweight_ntrk.cxx
//
// Pb+Pb reco-efficiency eta^pair REWEIGHTING per N_trk^{HI Tight} class (STUDY; docs/tracking/pbpb_reco_eff_pair_eta_reweighting.md
// §2-§5): the pp procedure (build_pp24_pair_eta_reweight.cxx, its rw:: core and ps::FitGroup INCLUDED, not copied) run per class k
// on Pb+Pb inputs:
//   D_{k,g} = Pb+Pb 2024 data target h_pair_eta_fine_trig<tag>_pt<j> of PbPbRwYearFile(24, wp) (fill_pbpb_data_pair_eta_smoothness.C;
//             crossx selection, weight x w_trig, D29 fits; USER DD2/DD3);
//   M_{k,g} = overlay FULL reco-seeded Pythia-real reference h_reco_sf2024<tag>_pt<j>, T_{k,g} = h_truthT<tag>_pt<j>
//             (fill_overlay_fullsim_pair_eta_reweight_ref.C; USER DD1);
//   g = the pp pT groups (pair_pt_coarse_bins, bins >= rw::kMergeFromPtBin merged).
// VERSIONS (USER 2026-12-10): rw_smooth ("piecewise smooth": gap bins raw merged ratio, plateaus pol0/pol1 with 2-sigma breakpoints)
//   and rw_pspline ("P-spline", pp R10). No rw_interp, no KDE. Each normalised per (k, g): sum_T w weight = sum_T weight.
// Output (study, never read by eps^reco): <overlay FULL>/reco_eff/pair_eta_reweight/
//   pair_eta_reweight_weights_hijing_overlay_pbpb24_full<tag>_<wp>WP_<version>.root (Utilities/PairEtaReweightEvaluator.h format);
//   plots <overlay FULL>/plots/reco_eff_pair/<wp>/pair_eta_reweight_ntrk/pair_eta_reweight<tag>_<wp>WP.png (one per class: top =
//   D, M, M x w per pT group; ratio panel = raw 0.1-bin data/MC + both weights read back through the evaluator, gap bins shaded)
//   + pair_eta_reweight_ntrk_report_<wp>WP.txt.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):  root -l -b -q 'build_pbpb24_pair_eta_reweight_ntrk.cxx+(true)'
// =================================================================================================
#include "build_pp24_pair_eta_reweight.cxx"
#include "pbpb_pair_eta_smoothness_common.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"
#include "../../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // kStampKey (provenance check of M)

namespace rwpb {
std::string SampleDir() { return FullSimSampleInputDir(FullSimSampleType::hijing, /*is_test_sample=*/false, 24); }
std::string Dir() { return FullSimRecoEffDir(SampleDir()) + "pair_eta_reweight/"; }
std::string RefFile(bool t) { return Dir() + "pair_eta_reweight_ref_hijing_overlay_pbpb24_full_ntrk_" + std::string(t ? "tight" : "medium") + "WP.root"; }
std::string WeightFile(const std::string& tag, bool t, const std::string& version)
{
    return Dir() + "pair_eta_reweight_weights_hijing_overlay_pbpb24_full" + tag + "_" + (t ? "tight" : "medium") + "WP_" + version + ".root";
}
std::string PlotDir(bool t) { return FullSimPlotsDir(SampleDir()) + "reco_eff_pair/" + (t ? "tight" : "medium") + "/pair_eta_reweight_ntrk/"; }
const std::vector<std::string> kVersions = {"rw_smooth", "rw_pspline"};
std::string Legend(const std::string& v) { return v == "rw_smooth" ? "piecewise smooth" : "P-spline"; }
}  // namespace rwpb

void build_pbpb24_pair_eta_reweight_ntrk(bool tight_WP = true)
{
    using namespace rw;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const int npt = ept.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nf = fine.size() - 1;
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string dfile = PbPbRwYearFile(24, tight_WP), mfile = rwpb::RefFile(tight_WP);

    TFile fd(dfile.c_str()), fm(mfile.c_str());
    if (fd.IsZombie() || fm.IsZombie()) throw std::runtime_error("cannot open inputs " + dfile + " / " + mfile);
    {   // provenance: same N_trk classes in both inputs, the reco-chain event-geometry weights, a non-test reference
        auto* nd = dynamic_cast<TNamed*>(fd.Get("ntrk_bins"));
        auto* nm = dynamic_cast<TNamed*>(fm.Get("ntrk_bins"));
        if (!nd || !nm || std::string(nd->GetTitle()) != nm->GetTitle()) throw std::runtime_error("N_trk classes differ between D and M");
        auto* st = dynamic_cast<TNamed*>(fm.Get(OverlayEvGeo::kStampKey));
        if (!st || std::string(st->GetTitle()) != PbPbRecoEffNtrk::kWeightsTag) throw std::runtime_error("M: wrong event-geometry weights tag");
        if (fm.Get("test_run")) throw std::runtime_error("M is a test run");
        auto* wd = dynamic_cast<TNamed*>(fd.Get("working_point"));
        if (!wd || std::string(wd->GetTitle()) != wp) throw std::runtime_error("D: working point differs");
    }
    std::vector<double> gedges;
    for (int g = 0; g <= kMergeFromPtBin && g < npt; ++g) { if (gedges.empty()) gedges.push_back(ept[g]); gedges.push_back(ept[g == kMergeFromPtBin ? npt : g + 1]); }
    const int ng = gedges.size() - 1;

    std::ostringstream rep;
    rep << "# Pb+Pb 2024 eta^pair reweighting per N_trk^{HI Tight} class (" << wp << "), sigma_r/r <= " << kMaxRelErrNominal
        << ", gap = A/A_75% < " << kGapAccFracNominal << ", plateau breakpoint " << kJumpSigNominal << " sigma\n# data " << dfile
        << "\n# MC ref " << mfile << "\n";
    gSystem->mkdir(rwpb::Dir().c_str(), kTRUE);
    const std::string pd = rwpb::PlotDir(tight_WP);
    gSystem->mkdir(pd.c_str(), kTRUE);

    for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) {
        const std::string tag = PbPbRecoEffNtrk::Tag(k);
        std::vector<Group> G;
        std::vector<ps::Fit> PF;
        for (int g = 0; g < ng; ++g) {
            const int k0 = g, k1 = (g == kMergeFromPtBin) ? npt : g + 1;
            Group gr;
            gr.label = Form("%.1f < p_{T}^{pair} < %.1f GeV", ept[k0], ept[k1]);
            gr.pt_hi = ept[k1];
            gr.D = Get(fd, "h_pair_eta_fine_trig" + tag, k0, k1);
            gr.M = Get(fm, "h_reco_sf2024" + tag, k0, k1);
            gr.T = Get(fm, "h_truthT" + tag, k0, k1);
            if ((int)gr.D.size() != nf || (int)gr.M.size() != nf || (int)gr.T.size() != nf) throw std::runtime_error("axis mismatch");
            Classify(gr, kGapAccFracNominal);
            MergeRegions(gr, fine, kMaxRelErrNominal);
            gr.nsplit = SplitAtJumps(gr, kJumpSigNominal);
            SmoothPlateaus(gr);
            G.push_back(gr);
            PF.push_back(ps::FitGroup(gr, fine, true, kGapAccFracNominal));
        }
        rep << "\n######## " << PbPbRecoEffNtrk::Provenance(k) << "\n";
        for (int g = 0; g < ng; ++g) {
            const Group& q = G[g];
            int nmp = 0, nfail = 0; for (auto& R : q.reg) { nmp += R.pts.size(); nfail += R.stat_fail; }
            double nD = 0, nM = 0; for (int i = 0; i < nf; ++i) { nD += q.D[i].s; nM += q.M[i].s; }
            Bin bD, bM; for (int i = 0; i < nf; ++i) { bD.s += q.D[i].s; bD.s2 += q.D[i].s2; bM.s += q.M[i].s; bM.s2 += q.M[i].s2; }
            rep << "[" << q.label << "] Neff D " << Form("%.0f", Neff(bD)) << ", M " << Form("%.0f", Neff(bM)) << "; merged points " << nmp << "/" << nf
                << ", plateau breakpoints " << q.nsplit << ", regions failing min-stat " << nfail
                << Form("; P-spline lambda %.3g rho %.0e EDF %.1f chi2 %.1f (%zu raw bins)", PF[g].lambda, PF[g].rho, PF[g].edf, PF[g].chi2, PF[g].use.size()) << "\n";
            for (const auto& R : q.reg) {
                rep << Form("  %s [%+.1f,%+.1f): ", R.gap ? "GAP    " : "PLATEAU", fine[R.i0], fine[R.i1]);
                if (!R.gap) rep << Form("pol%d chi2/ndf %.1f/%d  ", R.order, R.chi2, R.ndf);
                if (R.stat_fail) rep << "[FAILS MIN-STAT AS A WHOLE] ";
                for (const auto& p : R.pts) rep << Form("[%+.1f,%+.1f) %.3f+-%.3f  ", fine[p.i0], fine[p.i1], p.r, p.er);
                rep << "\n";
            }
        }
        // ---- weights files (evaluator format), normalised per group with T at fine-bin centres (== pp builder)
        std::map<std::string, std::vector<double>> Nver;
        for (const std::string& version : rwpb::kVersions) {
            TFile fo(rwpb::WeightFile(tag, tight_WP, version).c_str(), "RECREATE");
            TNamed(PairEtaReweightDefinition::Key(), PairEtaReweightDefinition::Value()).Write();
            TNamed("version", version.c_str()).Write();
            TNamed("ntrk_class", PbPbRecoEffNtrk::Provenance(k).c_str()).Write();
            TNamed("study", "Pb+Pb study weights (pbpb_reco_eff_pair_eta_reweighting.md) -- not applied to eps^reco").Write();
            TVectorD vp(gedges.size(), gedges.data()), ve(fine.size(), fine.data());
            vp.Write("pt_group_edges"); ve.Write("eta_edges");
            rep << "# " << tag.substr(1) << " " << version << " N_g =";
            for (int g = 0; g < ng; ++g) {
                const bool pspl = (version == "rw_pspline");
                std::vector<double> p0, p1, x, y;
                auto unnorm = [&](double eta) {
                    if (pspl) return PF[g].Eval(eta);
                    int i = 0; while (i + 1 < nf && eta >= fine[i + 1]) ++i;
                    return p0[i] + p1[i] * eta;
                };
                if (pspl) {
                    const int ns = (int)std::lround((fine.back() - fine.front()) / 0.002);
                    for (int s = 0; s <= ns; ++s) { const double e = fine.front() + s * (fine.back() - fine.front()) / ns; x.push_back(e); y.push_back(PF[g].Eval(e)); }
                } else SmoothForm(G[g], p0, p1);
                double sT = 0, sTw = 0;
                for (int i = 0; i < nf; ++i) { sT += G[g].T[i].s; sTw += G[g].T[i].s * unnorm(0.5 * (fine[i] + fine[i + 1])); }
                if (!(sTw > 0)) throw std::runtime_error("non-positive normalisation in " + tag + " " + G[g].label);
                const double N = sT / sTw;
                Nver[version].push_back(N);
                rep << Form(" %.4f", N);
                TNamed(Form("form_g%d", g), pspl ? "graph" : "bin_linear").Write();
                if (pspl) {
                    for (double& v : y) v *= N;
                    TGraph gw(x.size(), x.data(), y.data()); gw.Write(Form("g_w_g%d", g));
                    TNamed(Form("pspline_g%d", g), Form("lambda %.6g rho %.3g EDF %.3f chi2 %.3f AIC %.3f", PF[g].lambda, PF[g].rho, PF[g].edf, PF[g].chi2, PF[g].aic)).Write();
                } else {
                    TH1D h0(Form("h_p0_g%d", g), "", nf, fine.data()), h1(Form("h_p1_g%d", g), "", nf, fine.data());
                    for (int i = 0; i < nf; ++i) { h0.SetBinContent(i + 1, N * p0[i]); h1.SetBinContent(i + 1, N * p1[i]); }
                    h0.Write(); h1.Write();
                }
            }
            rep << "\n";
            TNamed("data_input", dfile.c_str()).Write();
            TNamed("mc_input", mfile.c_str()).Write();
        }

        // ---- plot: one PNG per class, both versions read back through the evaluator
        std::map<std::string, PairEtaReweightEvaluator> ev;
        for (const auto& v : rwpb::kVersions) ev[v].Load(rwpb::WeightFile(tag, tight_WP, v), v);
        const int ncol = (int)std::ceil(std::sqrt((double)ng)), nrow = (int)std::ceil((double)ng / ncol);
        TCanvas c("c", "", 650 * ncol, 620 * nrow);
        c.Divide(ncol, nrow);
        std::vector<TObject*> keep;
        const int col[2] = {kOrange + 7, kAzure + 1};
        for (int g = 0; g < ng; ++g) {
            const Group& q = G[g];
            const double ptc = std::sqrt(gedges[g] * gedges[g + 1]);
            c.cd(g + 1);
            auto* top = new TPad(Form("t%d", g), "", 0, 0.36, 1, 1); top->SetBottomMargin(0.02); top->SetLeftMargin(0.15); top->Draw();
            auto* bot = new TPad(Form("b%d", g), "", 0, 0, 1, 0.36); bot->SetTopMargin(0.03); bot->SetBottomMargin(0.30); bot->SetLeftMargin(0.15); bot->Draw();
            keep.push_back(top); keep.push_back(bot);
            const double sD = Sum(q.D), sM = Sum(q.M);
            auto* hD = new TH1D(Form("hD%d", g), "", nf, fine.data());
            auto* hM = new TH1D(Form("hM%d", g), "", nf, fine.data());
            std::vector<TH1D*> hMw;
            for (int v = 0; v < 2; ++v) hMw.push_back(new TH1D(Form("hMw%d_%d", g, v), "", nf, fine.data()));
            for (int i = 0; i < nf; ++i) {
                const double wd = fine[i + 1] - fine[i];
                hD->SetBinContent(i + 1, q.D[i].s / sD / wd); hD->SetBinError(i + 1, std::sqrt(q.D[i].s2) / sD / wd);
                hM->SetBinContent(i + 1, q.M[i].s / sM / wd); hM->SetBinError(i + 1, std::sqrt(q.M[i].s2) / sM / wd);
                for (int v = 0; v < 2; ++v) {
                    double wm = 0; for (int s = 0; s < 10; ++s) wm += ev[rwpb::kVersions[v]].Eval(ptc, fine[i] + (s + 0.5) * wd / 10.) / 10.;
                    hMw[v]->SetBinContent(i + 1, q.M[i].s * wm);
                }
            }
            for (auto* h : hMw) { h->Scale(1. / h->Integral() / (fine[1] - fine[0])); keep.push_back(h); }
            keep.push_back(hD); keep.push_back(hM);
            top->cd();
            double ymax = 0; for (int i = 1; i <= nf; ++i) ymax = std::max(ymax, hD->GetBinContent(i) + hD->GetBinError(i));
            hM->SetMaximum(1.75 * ymax); hM->SetMinimum(0);
            hM->GetYaxis()->SetTitle("(1/N) dN/d#eta^{pair}"); hM->GetYaxis()->SetTitleSize(0.065); hM->GetYaxis()->SetLabelSize(0.055);
            hM->GetYaxis()->SetTitleOffset(1.05); hM->GetXaxis()->SetLabelSize(0);
            hM->SetLineColor(kGray + 2); hM->SetLineWidth(2); hM->Draw("hist");
            for (int v = 0; v < 2; ++v) { hMw[v]->SetLineColor(col[v]); hMw[v]->SetLineWidth(2); hMw[v]->SetLineStyle(v ? 7 : 2); hMw[v]->Draw("hist same"); }
            hD->SetMarkerStyle(20); hD->SetMarkerSize(0.8); hD->SetLineColor(kBlack); hD->Draw("e1 same");
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.055);
            lt.DrawLatex(0.19, 0.85, q.label.c_str());
            lt.DrawLatex(0.19, 0.78, PbPbRecoEffNtrk::Text(k).c_str());
            auto* leg = new TLegend(0.47, 0.62, 0.97, 0.90); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.043);
            leg->AddEntry(hD, "Pb+Pb 2024 data, trigger-corrected", "pe");
            leg->AddEntry(hM, "HIJING overlay, reco #times SF", "l");
            for (int v = 0; v < 2; ++v) leg->AddEntry(hMw[v], ("overlay #times w (" + rwpb::Legend(rwpb::kVersions[v]) + ")").c_str(), "l");
            leg->Draw(); keep.push_back(leg);

            bot->cd();
            auto* fr = new TH1D(Form("fr%d", g), "", nf, fine.data());
            fr->SetMinimum(0.4); fr->SetMaximum(2.0);
            fr->GetXaxis()->SetTitle("#eta^{pair}"); fr->GetXaxis()->SetTitleSize(0.12); fr->GetXaxis()->SetLabelSize(0.10); fr->GetXaxis()->SetTitleOffset(1.0);
            fr->GetYaxis()->SetTitle("w = data / MC"); fr->GetYaxis()->SetTitleSize(0.10); fr->GetYaxis()->SetLabelSize(0.09);
            fr->GetYaxis()->SetTitleOffset(0.65); fr->GetYaxis()->SetNdivisions(505);
            fr->Draw("axis"); keep.push_back(fr);
            TBox* boxref = nullptr;
            for (const auto& R : q.reg) {
                if (!R.gap) continue;
                auto* b = new TBox(fine[R.i0], 0.4, fine[R.i1], 2.0); b->SetFillColorAlpha(kGray, 0.45); b->SetLineWidth(0);
                b->Draw(); keep.push_back(b); boxref = b;
            }
            fr->Draw("axis same");
            auto* l1 = new TLine(fine.front(), 1, fine.back(), 1); l1->SetLineStyle(3); l1->Draw(); keep.push_back(l1);
            // raw unmerged 0.1-bin ratios on the piecewise-smooth normalisation (N_g of the two versions agree to ~1 %, see report)
            const double N = Nver.at("rw_smooth")[g];
            auto* gs = new TGraphErrors();
            for (const auto& p : PF[g].raw) if (p.r > 0) { const int ip = gs->GetN(); gs->SetPoint(ip, p.x, p.r * N); gs->SetPointError(ip, 0., p.er * N); }
            gs->SetMarkerStyle(20); gs->SetMarkerSize(0.6); gs->Draw("pe same"); keep.push_back(gs);
            std::vector<TGraph*> gw;
            for (int v = 0; v < 2; ++v) {
                auto* gv = new TGraph();
                for (double x = fine.front(); x <= fine.back() + 1e-9; x += 0.002) gv->AddPoint(x, ev[rwpb::kVersions[v]].Eval(ptc, std::min(x, fine.back() - 1e-9)));
                gv->SetLineColor(col[v]); gv->SetLineWidth(2); gv->SetLineStyle(v ? 7 : 1); gv->Draw("l same"); keep.push_back(gv); gw.push_back(gv);
            }
            auto* lf = new TLegend(0.17, 0.80, 0.97, 0.97); lf->SetBorderSize(0); lf->SetFillStyle(0); lf->SetTextSize(0.065); lf->SetNColumns(4);
            lf->AddEntry(gs, "data / MC", "pe");
            if (boxref) lf->AddEntry(boxref, "gap bins", "f");
            for (int v = 0; v < 2; ++v) lf->AddEntry(gw[v], rwpb::Legend(rwpb::kVersions[v]).c_str(), "l");
            lf->Draw(); keep.push_back(lf);
        }
        const std::string out = pd + "pair_eta_reweight" + tag + "_" + wp + "WP.png";
        c.SaveAs(out.c_str());
        for (auto* o : keep) delete o;
    }
    const std::string rep_s = rep.str();
    std::cout << rep_s;
    std::ofstream(pd + "pair_eta_reweight_ntrk_report_" + wp + "WP.txt") << rep_s;
    std::cout << "[rw pbpb] plots + report -> " << pd << "\n";
}
