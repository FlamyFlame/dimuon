// =================================================================================================
// fit_pbpb_mu4_highpt_stitch_smooth.cxx -- procedure B (D6) of docs/tracking/pbpb_mu4_highpt_coarse_ctr_stitch.md: the per-class
// low-pT fits L_c blended in ln pT (C^1 smoothstep over [p_a, p_b] = [8, 13.24] GeV) into s_c * H_C, where H_C = the coarse-class
// (0-10 / 10-80 %) high-pT fit of procedure A (read from its file, not refitted) and s_c = ONE free normalisation per fine class,
// fitted to that class's own T&P points >= 9.79 GeV (same aligned hists + H pT grouping as A) with the shape fixed to H_C.
//   eps_c^B(pT) = [1 - t] L_c(pT) + t s_c H_C(pT),   t = 3u^2 - 2u^3,   u = clamp(ln(pT/p_a)/ln(p_b/p_a), 0, 1)
//   applied as min(eps, 1) from the first measured point (Split::AppliedFit), as every Mu4FineQEta fit.
// Procedure A's products are untouched (new file names only).
// Inputs:  <sample dir>/single_mu_effcy_pT_fit_stitch10_<hform>.root (fH_ = H_C), single_mu_effcy_pT_fit_<default form>.root (L_c),
//          the `_qeta_fid_unrebinned_q_eta` T&P hists (fine-class points for s_c)
// Outputs: <sample dir>/single_mu_effcy_pT_fit_smooth10_<hform>.root: fH_ (H_C, copied), gS_/fS_<fine base> (s_c points + fit),
//          g_<fine base> (L_c graph, copied), f_<fine base> (procedure-B TF1); smooth10_<hform>_summary.txt; stdout digest.
// Usage:   root -l -b -q 'fit_pbpb_mu4_highpt_stitch_smooth.cxx+("data24")'
// =================================================================================================
#include "fit_pbpb_mu4_highpt_stitch.cxx"   // PbPbStitch: HighPtEdges, HFormula, GetSample, G, Quant

namespace PbPbSmooth {
using namespace PbPbStitch;

// blend window: the last pT_bins_8 edge (8 GeV) and the H grouping's first edge above 9.79 GeV (13.24 GeV); geometric centre ~ p_s
std::pair<double, double> BlendWindow()
{
    static const ParamsSet pms{};
    const auto e = HighPtEdges();
    return {pms.pT_bins_8.back(), e.at(1)};
}
std::string Formula(const TF1* L, const HForm& h, int is)
{
    const auto w = BlendWindow();
    const int nL = L->GetNpar();
    const std::string U = Form("TMath::Max(0.0,TMath::Min(1.0,TMath::Log(x/%.10g)/%.10g))", w.first, std::log(w.second / w.first));
    const std::string T = "(3.0*" + U + "*" + U + "-2.0*" + U + "*" + U + "*" + U + ")";
    return "(1.0-" + T + ")*(" + Mu4FineQEta::DefaultFormula(L->GetXmin()) + ")+" + T + "*[" + std::to_string(is) + "]*(" + HFormula(h.tag, nL) + ")";
}
}  // namespace PbPbSmooth

void fit_pbpb_mu4_highpt_stitch_smooth(const std::string& sample, const std::string& hform = "hi_invpt1")
{
    using namespace PbPbSmooth;
    gROOT->SetBatch(kTRUE);
    const SampleSpec S = GetSample(sample);
    const auto edges = HighPtEdges();
    const auto win = BlendWindow();
    const auto& qr = Mu4FineQEta::Ranges();
    const char* sg[2] = {"sign1", "sign2"};
    const char* chg[2] = {"muplus", "muminus"};
    const HForm* hf = nullptr;
    for (const auto& h : HForms()) if (h.tag == hform) hf = &h;
    if (!hf) throw std::runtime_error("unknown high-pT form " + hform);

    auto openR = [](const std::string& p) {
        TFile* f = TFile::Open(p.c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
        return f;
    };
    TFile* fL = openR(S.dir + "single_mu_effcy_pT_fit_" + Mu4FineQEta::DefaultFormName() + ".root");
    TFile* fA = openR(S.dir + "single_mu_effcy_pT_fit_stitch10_" + hform + ".root");
    for (TFile* f : {fL, fA}) {
        if (!Mu4FineQEta::IsStamped(f)) throw std::runtime_error(std::string("not Mu4FineQEta-stamped: ") + f->GetName());
        if (std::string(G<TNamed>(f, "sample")->GetTitle()) != sample) throw std::runtime_error(std::string("sample mismatch: ") + f->GetName());
    }
    if (std::string(G<TNamed>(fA, "high_pt_form")->GetTitle()) != HFormula(hform, 0)) throw std::runtime_error("H form mismatch in the stitch file");
    std::vector<TFile*> fin;
    for (int y : S.years)
        fin.push_back(openR(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y)));
    std::vector<DrCorrCtrBin> cb;
    for (int ib = 0; ib < kNCtr; ++ib) cb.push_back(GetDrCorrCtrBin(ib, 24));
    if (cb.front().lo != 0 || cb.back().hi != 80) throw std::runtime_error("centrality classes are not 0-5 ... 50-80");
    auto sumH = [&](int ib, const std::string& sign, const std::string& trig) {
        TH2* h = nullptr;
        for (TFile* f : fin) {
            TH2* t = G<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sign + "_" + trig + "_sepr");
            if (!h) { h = (TH2*)t->Clone(Form("hs_%d_%s_%s", ib, sign.c_str(), trig.c_str())); h->SetDirectory(nullptr); }
            else if (!h->Add(t)) throw std::runtime_error("cannot add " + std::string(t->GetName()));
        }
        Mu4FineQEta::RequireAlignedQEta(h, "fit_pbpb_mu4_highpt_stitch_smooth");
        return h;
    };

    const std::string fout_p = S.dir + "single_mu_effcy_pT_fit_smooth10_" + hform + ".root";
    const std::string sum_p = S.dir + "smooth10_" + hform + "_summary.txt";
    TFile fout(fout_p.c_str(), "RECREATE");
    if (fout.IsZombie()) throw std::runtime_error("cannot write " + fout_p);
    Mu4FineQEta::WriteStamp(&fout);
    TNamed("sample", sample.c_str()).Write();
    TNamed("high_pt_form", HFormula(hform, 0).c_str()).Write();
    TNamed("blend_window", Form("%.10g %.10g", win.first, win.second)).Write();
    TNamed("s_fit_min_pt", Form("%.10g", edges.front())).Write();   // lower edge of the s_c fit points (plot label reads it)
    FILE* sum = fopen(sum_p.c_str(), "w");
    if (!sum) throw std::runtime_error("cannot write " + sum_p);
    fprintf(sum, "# %s  procedure B: (1-t) L_c + t s_c H_C, smoothstep in ln pT over [%.4g, %.4g] GeV, H = %s\n", sample.c_str(), win.first, win.second,
            HFormula(hform, 0).c_str());
    fprintf(sum, "# ctr charge qeta_lo qeta_hi npts_hi s_c err chi2 ndf status  k_c(A)\n");

    std::vector<double> ds, dsk, chis; int nunit = 0, nbad = 0, nzero = 0, nlim = 0, c2n = 0; double c2 = 0;
    const double kSLo = 0.3, kSHi = 2.0;   // s_c limits (D6): far outside the observed |s_c - 1| <= 0.35; railed units are counted
    for (int ic = 0; ic < 2; ++ic)
        for (int ib = 0; ib < kNCtr; ++ib) {
            TH2* hn = sumH(ib, sg[ic], "2mu4");
            TH2* hd = sumH(ib, sg[ic], "mu4");
            const std::string ctag = cb[ib].hi <= 10 ? "_ctr0_10" : "_ctr10_80";
            for (const auto& r : qr) {
                const std::string sfx = pairToSuffix(r);
                const std::string fb = "pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                const std::string hb = "pt2nd_vs_q_eta2nd" + ctag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                TF1* L = G<TF1>(fL, "f_" + fb);
                if (!Mu4FineQEta::IsDefaultForm(L)) throw std::runtime_error("low-pT fit is not the default form: " + fb);
                TF1* H = G<TF1>(fA, "fH_" + hb);
                const double kA = G<TF1>(fA, "f_" + fb)->GetParameter(G<TF1>(fA, "f_" + fb)->GetNpar() - 1);
                // s_c: one-parameter fit of s * H_C (H parameters fixed) to the fine class's points >= 9.79 GeV
                TGraphAsymmErrors* gS = Mu4FineQEta::MakeGraph(hn, hd, r, edges, "gS_" + fb);
                auto* fS = new TF1(("fS_" + fb).c_str(), ("[0]*(" + HFormula(hform, 1) + ")").c_str(), edges.front(), kPtMax);
                for (int i = 0; i < hf->npar; ++i) fS->FixParameter(1 + i, H->GetParameter(i));
                fS->SetParameter(0, 1.0); fS->SetParLimits(0, kSLo, kSHi);
                ++nunit;
                if (gS->GetN() < 1) throw std::runtime_error("no high-pT point for the s_c fit: " + fb);
                const int st = gS->Fit(fS, (std::string(Mu4FineQEta::FitOption()) + "N").c_str());
                if (st != 0) ++nbad;
                const double s = fS->GetParameter(0);
                if (std::fabs(s - kSLo) < 1e-4 || std::fabs(s - kSHi) < 1e-4) ++nlim;
                if (fS->GetNDF() > 0) { c2 += fS->GetChisquare(); c2n += fS->GetNDF(); }
                if (gS->GetN() == 1) ++nzero;
                ds.push_back(std::fabs(s - 1.)); dsk.push_back(std::fabs(s / kA - 1.));
                TF1* fB = new TF1(("f_" + fb).c_str(), Formula(L, *hf, L->GetNpar() + hf->npar).c_str(), L->GetXmin(), L->GetXmax());
                for (int i = 0; i < L->GetNpar(); ++i) fB->SetParameter(i, L->GetParameter(i));
                for (int i = 0; i < hf->npar; ++i) fB->SetParameter(L->GetNpar() + i, H->GetParameter(i));
                fB->SetParameter(L->GetNpar() + hf->npar, s);
                // pieces: L below p_a, s H above p_b; value and slope continuous at both window ends (C^1 blend)
                auto eB = [&](double x) { return fB->Eval(x); };
                const double h = 1e-4;
                if (!(std::fabs(eB(win.first - 0.01) - L->Eval(win.first - 0.01)) <= 1e-9) || !(std::fabs(eB(30.) - s * H->Eval(30.)) <= 1e-9))
                    throw std::runtime_error("procedure-B TF1 does not reproduce its pieces: " + fb);
                for (double xe : {win.first, win.second}) {
                    const double dl = (eB(xe) - eB(xe - h)) / h, dr = (eB(xe + h) - eB(xe)) / h;
                    if (!std::isfinite(dl) || !(std::fabs(dl - dr) <= 1e-3 * std::max(1.0, std::fabs(dl))))
                        throw std::runtime_error(Form("procedure-B slope not continuous at %.3g GeV: ", xe) + fb);
                }
                auto* gL = (TGraphAsymmErrors*)G<TGraphAsymmErrors>(fL, "g_" + fb)->Clone(("g_" + fb).c_str());
                fout.cd(); gS->Write(); fS->Write(); gL->Write(); fB->Write();
                fprintf(sum, "%s %s %5.2f %5.2f %d %.4f %.4f %8.3f %2d %3d  %.4f\n", cb[ib].tag.substr(1).c_str(), chg[ic], r.first, r.second, gS->GetN(),
                        s, fS->GetParError(0), fS->GetChisquare(), fS->GetNDF(), st, kA);
            }
        }
    fout.cd();
    for (int ic = 0; ic < 2; ++ic)   // H_C copied, so the file is self-contained
        for (const std::string& ctag : {std::string("_ctr0_10"), std::string("_ctr10_80")})
            for (const auto& r : qr) {
                const std::string hb = "pt2nd_vs_q_eta2nd" + ctag + "_" + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                G<TF1>(fA, "fH_" + hb)->Clone(("fH_" + hb).c_str())->Write();
            }
    fclose(sum);
    fout.Close();
    auto q3 = [](const std::vector<double>& v) { return Form("%.3f / %.3f / %.3f", Quant(v, 0.5), Quant(v, 0.9), Quant(v, 1.0)); };
    std::cout << "[smooth] " << sample << " " << hform << ": s_c units " << nunit << " (not converged " << nbad << ", single point " << nzero << ", s_c at a limit " << nlim
              << "), s_c-fit chi2/ndf " << Form("%.3f", c2n ? c2 / c2n : 0.) << " (ndf " << c2n << ")\n"
              << "  |s_c - 1|         median/90%/max: " << q3(ds) << "\n"
              << "  |s_c / k_c(A) - 1| median/90%/max: " << q3(dsk) << "\n  -> " << fout_p << std::endl;
}
