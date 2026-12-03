// =================================================================================================
// toy_pbpb_mu4_iso_lrt.cxx -- docs/tracking/pbpb_mu4_ctr_isotonic_fit.md §3e: is the data consistent with the ordering hypothesis?
// Likelihood-ratio-type statistic per sample: D = sum over units of [chi2(constrained) - chi2(free)] (fit_pbpb_mu4_ctr_isotonic.cxx,
// split methods). Under H0 "truth satisfies the constraint" D follows a chi-bar^2 mixture that depends on how close the truth is to the
// boundary -> calibrated by a parametric bootstrap: truth = the constrained fit H_c (capped at 1) of every class; per H-grouping pT group,
// num ~ Binomial(den, truth(x)) with the REAL den counts (unweighted, checked) and x = the real den mean pT; graph by BayesDivide as
// Mu4FineQEta::MakeGraph; both fits redone exactly as on data (FitUnit). p = fraction of toys with D_toy >= D_data.
// Outputs: <sample dir>/iso_<method>_toys_seed<seed>.txt (D per toy) and a stdout digest.
// Usage:   root -l -b -q 'toy_pbpb_mu4_iso_lrt.cxx+("data24", "split_sb_d03", 30, 1)'
// =================================================================================================
#include <TRandom3.h>
#include "fit_pbpb_mu4_ctr_isotonic.cxx"

void toy_pbpb_mu4_iso_lrt(const std::string& sample, const std::string& method, int ntoys = 30, int seed = 1)
{
    using namespace PbPbIso;
    gROOT->SetBatch(kTRUE);
    const Method* M = nullptr;
    for (const auto& m : Methods()) if (m.tag == method) M = &m;
    if (!M || M->kind == "full" || !M->constrained) throw std::runtime_error("toys: constrained split methods only");
    const SampleSpec S = GetSample(sample);
    const auto hedges = HighPtEdges();
    const auto win = PbPbSmooth::BlendWindow();
    const auto& qr = Mu4FineQEta::Ranges();
    const auto grid = Grid();
    const char* sg[2] = {"sign1", "sign2"};
    auto openR = [](const std::string& p) {
        TFile* f = TFile::Open(p.c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
        return f;
    };
    TFile* fL = openR(S.dir + "single_mu_effcy_pT_fit_" + Mu4FineQEta::DefaultFormName() + ".root");
    TFile* fI = openR(S.dir + "single_mu_effcy_pT_fit_iso_" + method + ".root");
    if (std::string(G<TNamed>(fI, "iso_method")->GetTitle()) != method || std::string(G<TNamed>(fI, "sample")->GetTitle()) != sample)
        throw std::runtime_error("iso file mismatch");
    std::vector<TFile*> fin;
    for (int y : S.years)
        fin.push_back(openR(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y)));
    std::vector<DrCorrCtrBin> cb;
    for (int ib = 0; ib < kNC; ++ib) cb.push_back(GetDrCorrCtrBin(ib, 24));
    auto sumH = [&](int ib, const std::string& sign, const std::string& trig) {
        TH2* h = nullptr;
        for (TFile* f : fin) {
            TH2* t = G<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sign + "_" + trig + "_sepr");
            if (!h) { h = (TH2*)t->Clone(Form("ht_%d_%s_%s", ib, sign.c_str(), trig.c_str())); h->SetDirectory(nullptr); }
            else if (!h->Add(t)) throw std::runtime_error("cannot add " + std::string(t->GetName()));
        }
        Mu4FineQEta::RequireAlignedQEta(h, "toy_pbpb_mu4_iso_lrt");
        return h;
    };
    // per unit: data D, den groups, x means, truth, the fixed Unit set-up
    struct TU { Unit U; std::vector<double> st; std::unique_ptr<TH1D> den[kNC]; std::vector<double> xm[kNC]; double truthP[kNC], truthB[kNC]; double Ddata; };
    std::vector<std::unique_ptr<TU>> units;
    double Ddata = 0;
    for (int ic = 0; ic < 2; ++ic) {
        TH2 *hn[kNC], *hd[kNC];
        for (int c = 0; c < kNC; ++c) { hn[c] = sumH(c, sg[ic], "2mu4"); hd[c] = sumH(c, sg[ic], "mu4"); }
        for (const auto& r : qr) {
            auto tu = std::make_unique<TU>();
            Unit& U = tu->U; U.m = M; U.grid = grid;
            for (int c = 0; c < kNC; ++c) {
                const std::string fb = "pt2nd_vs_q_eta2nd" + cb[c].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                TF1* L = G<TF1>(fL, "f_" + fb);
                std::vector<double> lg; for (double x : grid) lg.push_back(L->Eval(x));
                U.Lgrid[c] = lg;
                tu->den[c].reset(Mu4FineQEta::detail::Group(hd[c], r, hedges, "td_" + fb, &tu->xm[c]));
                for (int b = 1; b <= tu->den[c]->GetNbinsX(); ++b) {   // binomial toys need unweighted counts
                    const double v = tu->den[c]->GetBinContent(b), e = tu->den[c]->GetBinError(b);
                    if (std::fabs(v - std::round(v)) > 1e-6 || std::fabs(e * e - v) > 1e-6 * std::max(1.0, v))
                        throw std::runtime_error("toy_pbpb_mu4_iso_lrt: den is not an unweighted count: " + fb);
                }
                std::unique_ptr<TGraphAsymmErrors> g(Mu4FineQEta::MakeGraph(hn[c], hd[c], r, hedges, "tg_" + fb));
                U.pts[c] = ToPts(g.get());
                TF1* fI1 = G<TF1>(fI, "f_" + fb);
                const int nL = L->GetNpar();
                tu->truthP[c] = fI1->GetParameter(nL); tu->truthB[c] = fI1->GetParameter(nL + 1);
            }
            for (double x : grid) U.tgrid.push_back(Smoothstep(x, win.first, win.second));
            const int nb = M->kind == "inv" ? kNC : M->kind == "sb" ? 1 : 0;
            U.npar = kNC + nb;
            for (int c = 0; c < kNC; ++c) { U.lo.push_back(0.3); U.hi.push_back(1.2); tu->st.push_back(0.9); }
            for (int k = 0; k < nb; ++k) { U.lo.push_back(-1.0); U.hi.push_back(1.0); tu->st.push_back(0.0); }
            MinResult fr, best; int bs;
            FitUnit(*M, U, tu->st, fr, best, bs);
            Method Mf = *M; Mf.constrained = false; Unit Uf = U; Uf.m = &Mf;
            tu->Ddata = U.Chi2Sum(best.par.data()) - Uf.Chi2Sum(fr.par.data());
            Ddata += tu->Ddata;
            units.push_back(std::move(tu));
        }
    }
    TRandom3 rng(seed);
    const std::string outp = S.dir + "iso_" + method + Form("_toys_seed%d.txt", seed);
    FILE* out = fopen(outp.c_str(), "w");
    if (!out) throw std::runtime_error("cannot write " + outp);
    fprintf(out, "# %s %s  D_data = %.3f  (D = sum_units chi2(constrained) - chi2(free))\n", sample.c_str(), method.c_str(), Ddata);
    std::vector<double> Dt;
    for (int it = 0; it < ntoys; ++it) {
        double D = 0;
        for (auto& tu : units) {
            Unit U = tu->U;
            for (int c = 0; c < kNC; ++c) {
                std::unique_ptr<TH1D> num((TH1D*)tu->den[c]->Clone("tnum")); num->SetDirectory(nullptr); num->Reset();
                for (int b = 1; b <= num->GetNbinsX(); ++b) {
                    const int N = (int)std::lround(tu->den[c]->GetBinContent(b));
                    if (N <= 0) continue;
                    const double x = tu->xm[c][b - 1];
                    const double p = std::min(1.0, std::max(0.0, tu->truthP[c] * (1.0 + tu->truthB[c] * (kPs / x))));
                    const double k = rng.Binomial(N, p);
                    num->SetBinContent(b, k); num->SetBinError(b, std::sqrt(k));
                }
                TGraphAsymmErrors g; g.BayesDivide(num.get(), tu->den[c].get());
                for (int i = 0; i < g.GetN(); ++i) {   // x = den mean pT, as MakeGraph
                    const int b = tu->den[c]->FindBin(g.GetX()[i]);
                    const double x = tu->xm[c][b - 1], lo = tu->den[c]->GetBinLowEdge(b), hi = lo + tu->den[c]->GetBinWidth(b);
                    g.SetPoint(i, x, g.GetY()[i]); g.SetPointEXlow(i, x - lo); g.SetPointEXhigh(i, hi - x);
                }
                U.pts[c] = ToPts(&g);
            }
            MinResult fr, best; int bs;
            FitUnit(*M, U, tu->st, fr, best, bs);
            Method Mf = *M; Mf.constrained = false; Unit Uf = U; Uf.m = &Mf;
            D += U.Chi2Sum(best.par.data()) - Uf.Chi2Sum(fr.par.data());
        }
        Dt.push_back(D);
        fprintf(out, "%d %.3f\n", it, D); fflush(out);
    }
    fclose(out);
    int nge = 0; double m = 0, s2 = 0;
    for (double d : Dt) { nge += d >= Ddata; m += d; }
    m /= Dt.size();
    for (double d : Dt) s2 += (d - m) * (d - m);
    std::cout << "[toys] " << sample << " " << method << ": D_data " << Form("%.1f", Ddata) << "  toys mean " << Form("%.1f", m) << " rms "
              << Form("%.1f", std::sqrt(s2 / std::max<size_t>(1, Dt.size() - 1))) << "  n(D_toy >= D_data) " << nge << " / " << Dt.size() << "  -> " << outp << std::endl;
}
