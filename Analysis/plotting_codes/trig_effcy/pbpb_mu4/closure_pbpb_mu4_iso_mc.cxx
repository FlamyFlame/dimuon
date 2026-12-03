// =================================================================================================
// closure_pbpb_mu4_iso_mc.cxx -- §3f of docs/tracking/pbpb_mu4_ctr_isotonic_fit.md: MC METHOD CLOSURE of the Pb+Pb mu4 efficiency
// fit procedures O (per-class default form), B (stitch procedure B), split_inv_d03, split_sb_d03, full_d03.
// Toys from a KNOWN smooth truth with the statistics of the MC or of a data sample, fitted exactly as data, compared with the truth.
//   truth T1 = overlay-MC production per-class fits (f_mc_pt_vs_q_eta_<charge>_<q*eta>, default form) of the 6 crossx classes;
//   truth T2 = (1 - t) T1_c + t H_c^sb, H^sb = split_sb_d03 (FitUnit) fitted to the Asimov H-grouping points of T1 with MC errors
//              (the closest ordered shared-shape version of T1).
//   statistics: "mc" (den = MC effective counts round(sumw^2/sumw2) per native bin), "data24", "data24_25_26" (den = the data T&P den
//              counts per native bin, years summed). MC and data (q*eta, pT) axes are identical (checked here).
//   toy: num ~ Binomial(den, min(T(pT bin centre), 1)) per native bin; then MakeGraph / fits exactly as the data procedures.
// Output: one TTree per job, entry per (toy, method, charge, q*eta, class): d[k] = eps_applied(x_k) - min(T(x_k), 1) at kXs,
//         mabs_hi = mean |d| over a log grid 13.24-60 GeV, mabs_lo = mean |d| over first point - 8 GeV, ok (method converged/ran).
//   -> /usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/mc_closure/
//      closure_<truth>_<stats>_seed<seed>.root
// Usage:   root -l -b -q 'closure_pbpb_mu4_iso_mc.cxx+("T1", "data24", 10, 1)'
// =================================================================================================
#include <TRandom3.h>
#include <TTree.h>
#include "fit_pbpb_mu4_ctr_isotonic.cxx"

namespace PbPbClos {
using namespace PbPbIso;
const std::string kOutDir = kDA + "pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/mc_closure/";
const std::string kMCHist = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/mc_trig_eff/hists/mc_trig_eff_hists_hijing_overlay_pbpb24_full";
const std::string kMCFit = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_hijing_overlay_pbpb24_full";
const std::vector<double> kXs = {5., 7., 10., 15., 20., 30., 45., 60.};
const std::vector<std::string> kMethods = {"O", "B", "split_inv_d03", "split_sb_d03", "full_d03"};
const char* kChMC[2] = {"muplus", "muminus"};
const char* kChData[2] = {"sign1", "sign2"};

const Method& M(const std::string& tag) { for (const auto& m : Methods()) if (m.tag == tag) return m; throw std::runtime_error("no method " + tag); }
// curve as applied: from the first measured point, clamped to [x0, xmax], capped at 1
struct Curve { std::function<double(double)> f; double x0, xmax; double operator()(double x) const { return std::min(f(std::min(std::max(x, x0), xmax)), 1.0); } };

// one unit (charge, q*eta): truth curves per class
struct Truth { std::function<double(double)> T[kNC]; };
}  // namespace PbPbClos

void closure_pbpb_mu4_iso_mc(const std::string& truth, const std::string& stats, int ntoys, int seed)
{
    using namespace PbPbClos;
    gROOT->SetBatch(kTRUE);
    if (truth != "T1" && truth != "T2") throw std::runtime_error("truth = T1 | T2");
    const auto& qr = Mu4FineQEta::Ranges();
    const auto dE = Mu4FineQEta::PtEdges(true);
    const auto hE = HighPtEdges();
    const auto win = PbPbSmooth::BlendWindow();
    const auto grid = Grid();
    const HForm& hinv = HForms().at(0);
    std::vector<DrCorrCtrBin> cb;
    for (int ib = 0; ib < kNC; ++ib) cb.push_back(GetDrCorrCtrBin(ib, 24));
    auto openR = [](const std::string& p) { TFile* f = TFile::Open(p.c_str(), "READ"); if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p); return f; };

    // ---- truth T1 (MC production fits) and MC effective counts
    std::vector<TFile*> fmF, fmH;
    for (int c = 0; c < kNC; ++c) {
        fmF.push_back(openR(kMCFit + cb[c].tag + ".root"));
        fmH.push_back(openR(kMCHist + cb[c].tag + ".root"));
        if (!Mu4FineQEta::IsStamped(fmF.back())) throw std::runtime_error("MC fit file not Mu4FineQEta-stamped");
    }
    // den per (charge, class) on the native binning, as integer counts
    TH2* den[2][kNC];
    TH2* ref = G<TH2>(fmH[0], "h_mc_pt_vs_q_eta_denom_muplus");
    Mu4FineQEta::RequireAlignedQEta(ref, "closure_pbpb_mu4_iso_mc");
    TH2* mcNeff[2][kNC];
    for (int ic = 0; ic < 2; ++ic)
        for (int c = 0; c < kNC; ++c) {
            TH2* h = G<TH2>(fmH[c], std::string("h_mc_pt_vs_q_eta_denom_") + kChMC[ic]);
            auto* n = (TH2*)h->Clone(Form("neff_%d_%d", ic, c)); n->SetDirectory(nullptr); n->Reset();
            for (int i = 1; i <= h->GetNbinsX(); ++i)
                for (int j = 1; j <= h->GetNbinsY(); ++j) {
                    const double v = h->GetBinContent(i, j), e = h->GetBinError(i, j);
                    const double ne = e > 0 ? std::round(v * v / (e * e)) : 0.;
                    n->SetBinContent(i, j, ne); n->SetBinError(i, j, std::sqrt(ne));
                }
            mcNeff[ic][c] = n;
        }
    if (stats == "mc") { for (int ic = 0; ic < 2; ++ic) for (int c = 0; c < kNC; ++c) den[ic][c] = mcNeff[ic][c]; }
    else {
        const SampleSpec S = GetSample(stats);
        for (int ic = 0; ic < 2; ++ic)
            for (int c = 0; c < kNC; ++c) {
                TH2* h = nullptr;
                for (int y : S.years) {
                    TFile* f = openR(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y));
                    TH2* t = G<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[c].tag + "_" + kChData[ic] + "_mu4_sepr");
                    if (!h) { h = (TH2*)t->Clone(Form("dd_%d_%d", ic, c)); h->SetDirectory(nullptr); } else if (!h->Add(t)) throw std::runtime_error("add");
                    f->Close();
                }
                Mu4FineQEta::RequireAlignedQEta(h, "closure_pbpb_mu4_iso_mc");
                if (h->GetNbinsX() != ref->GetNbinsX() || h->GetNbinsY() != ref->GetNbinsY()) throw std::runtime_error("data/MC axes differ");
                for (int i = 1; i <= ref->GetNbinsX() + 1; ++i) if (std::fabs(h->GetXaxis()->GetBinLowEdge(i) - ref->GetXaxis()->GetBinLowEdge(i)) > 1e-6) throw std::runtime_error("q*eta axes differ");
                for (int j = 1; j <= ref->GetNbinsY() + 1; ++j) if (std::fabs(h->GetYaxis()->GetBinLowEdge(j) - ref->GetYaxis()->GetBinLowEdge(j)) > 1e-6) throw std::runtime_error("pT axes differ");
                den[ic][c] = h;
            }
    }
    // ---- truths per unit
    const int NU = 2 * (int)qr.size();
    std::vector<Truth> TR(NU);
    for (int ic = 0; ic < 2; ++ic)
        for (size_t iq = 0; iq < qr.size(); ++iq) {
            Truth& tr = TR[ic * qr.size() + iq];
            TF1* T1[kNC];
            for (int c = 0; c < kNC; ++c) {
                T1[c] = G<TF1>(fmF[c], std::string("f_mc_pt_vs_q_eta_") + kChMC[ic] + "_" + pairToSuffix(qr[iq]));
                if (!Mu4FineQEta::IsDefaultForm(T1[c])) throw std::runtime_error("T1 not the default form");
                TF1* f = T1[c];
                tr.T[c] = [f](double x) { return f->Eval(std::min(std::max(x, f->GetXmin()), f->GetXmax())); };
            }
            if (truth == "T2") {   // ordered shared-shape version: split_sb_d03 on the Asimov H points of T1 with MC errors
                Unit U; U.m = &M("split_sb_d03"); U.grid = grid;
                for (int c = 0; c < kNC; ++c) {
                    std::vector<double> xm;
                    std::unique_ptr<TH1D> g(Mu4FineQEta::detail::Group(mcNeff[ic][c], qr[iq], hE, "asimov", &xm));
                    Pts p;
                    for (int b = 1; b <= g->GetNbinsX(); ++b) {
                        const double N = g->GetBinContent(b);
                        if (N <= 0) continue;
                        const double y = std::min(tr.T[c](xm[b - 1]), 1.0), e = std::max(std::sqrt(y * (1 - y) / N), 1e-3);
                        p.x.push_back(xm[b - 1]); p.y.push_back(y); p.el.push_back(e); p.eh.push_back(e);
                    }
                    U.pts[c] = p;
                    std::vector<double> lg; for (double x : grid) lg.push_back(tr.T[c](x));
                    U.Lgrid[c] = lg;
                }
                for (double x : grid) U.tgrid.push_back(Smoothstep(x, win.first, win.second));
                U.npar = kNC + 1;
                std::vector<double> st;
                for (int c = 0; c < kNC; ++c) { U.lo.push_back(0.3); U.hi.push_back(1.2); st.push_back(0.9); }
                U.lo.push_back(-1.0); U.hi.push_back(1.0); st.push_back(0.0);
                MinResult fr, best; int bs;
                FitUnit(*U.m, U, st, fr, best, bs);
                const std::vector<double> p = best.par;
                for (int c = 0; c < kNC; ++c) {
                    auto t1 = tr.T[c]; const double A = p[c], b = p[kNC];
                    tr.T[c] = [t1, A, b, win](double x) { const double t = Smoothstep(x, win.first, win.second); return (1 - t) * t1(x) + t * A * (1 + b * kPs / x); };
                }
            }
        }
    std::cout << "[closure] " << truth << " " << stats << ": truths built" << std::endl;

    // ---- output
    gSystem->mkdir(kOutDir.c_str(), kTRUE);
    const std::string outp = kOutDir + "closure_" + truth + "_" + stats + Form("_seed%d.root", seed);
    TFile fout(outp.c_str(), "RECREATE");
    if (fout.IsZombie()) throw std::runtime_error("cannot write " + outp);
    TNamed("truth", truth.c_str()).Write(); TNamed("stats", stats.c_str()).Write();
    TNamed("x_points", "5 7 10 15 20 30 45 60").Write();
    TNamed("blend_window", Form("%.10g %.10g", win.first, win.second)).Write();
    TTree tree("clos", "MC method closure");
    int b_toy, b_meth, b_ch, b_iq, b_ctr, b_ok; float b_d[8], b_mhi, b_mlo, b_T60;
    tree.Branch("toy", &b_toy); tree.Branch("method", &b_meth); tree.Branch("charge", &b_ch); tree.Branch("iq", &b_iq); tree.Branch("ctr", &b_ctr);
    tree.Branch("ok", &b_ok); tree.Branch("d", b_d, "d[8]/F"); tree.Branch("mabs_hi", &b_mhi); tree.Branch("mabs_lo", &b_mlo); tree.Branch("T60", &b_T60);
    TRandom3 rng(1000 + seed);
    std::vector<double> gHi; for (int k = 0; k < 12; ++k) gHi.push_back(win.second * std::pow(60.0 / win.second, k / 11.0));

    for (int it = 0; it < ntoys; ++it) {
        // toy num/den on the native binning
        TH2* tn[2][kNC];
        for (int ic = 0; ic < 2; ++ic)
            for (int c = 0; c < kNC; ++c) {
                auto* n = (TH2*)den[ic][c]->Clone(Form("tn_%d_%d_%d", it, ic, c)); n->SetDirectory(nullptr); n->Reset();
                for (size_t iq = 0; iq < qr.size(); ++iq) {
                    const Truth& tr = TR[ic * qr.size() + iq];
                    const int b1 = n->GetXaxis()->FindBin(qr[iq].first + 1e-4), b2 = n->GetXaxis()->FindBin(qr[iq].second - 1e-4);
                    for (int i = b1; i <= b2; ++i)
                        for (int j = 1; j <= n->GetNbinsY(); ++j) {
                            if (n->GetYaxis()->GetBinWidth(j) < 1e-9) continue;
                            const int N = (int)std::lround(den[ic][c]->GetBinContent(i, j));
                            if (N <= 0) continue;
                            const double p = std::min(1.0, std::max(0.0, tr.T[c](n->GetYaxis()->GetBinCenter(j))));
                            const double k = rng.Binomial(N, p);
                            n->SetBinContent(i, j, k); n->SetBinError(i, j, std::sqrt(k));
                        }
                }
                tn[ic][c] = n;
            }
        for (int ic = 0; ic < 2; ++ic)
            for (size_t iq = 0; iq < qr.size(); ++iq) {
                const auto& r = qr[iq];
                const Truth& tr = TR[ic * qr.size() + iq];
                // --- O
                TGraphAsymmErrors* gD[kNC]; TGraphAsymmErrors* gH[kNC]; TF1* fO[kNC]; bool okO[kNC];
                for (int c = 0; c < kNC; ++c) {
                    gD[c] = Mu4FineQEta::MakeGraph(tn[ic][c], den[ic][c], r, dE, Form("cD_%d_%d", ic, c));
                    gH[c] = Mu4FineQEta::MakeGraph(tn[ic][c], den[ic][c], r, hE, Form("cH_%d_%d", ic, c));
                    fO[c] = Mu4FineQEta::MakeDefaultTF1(Form("cO_%d_%d_%zu_%d", ic, c, iq, it), Mu4FineQEta::kDataFitMinPt, Mu4FineQEta::kFitMaxPt);
                    okO[c] = gD[c]->GetN() >= 7 && Mu4FineQEta::FitBestDefault(gD[c], fO[c]) == 0;
                }
                std::vector<std::vector<Curve>> curves(kMethods.size(), std::vector<Curve>(kNC));
                std::vector<std::vector<int>> ok(kMethods.size(), std::vector<int>(kNC, 0));
                auto x0of = [&](int c) { return gD[c]->GetN() > 0 ? std::max(Mu4FineQEta::kDataFitMinPt, gD[c]->GetX()[0]) : Mu4FineQEta::kDataFitMinPt; };
                for (int c = 0; c < kNC; ++c) {
                    TF1* f = fO[c];
                    curves[0][c] = {[f](double x) { return f->Eval(x); }, x0of(c), Mu4FineQEta::kFitMaxPt};
                    ok[0][c] = okO[c];
                }
                // --- B: coarse H_C (classes 0-1 | 2-5) + per-class s_c + blend
                {
                    for (int k = 0; k < 2; ++k) {   // coarse classes 0-10 | 10-80 % from the class edges (as fit_pbpb_mu4_highpt_stitch.cxx)
                        int c0 = -1, c1 = -1;
                        for (int c = 0; c < kNC; ++c) if ((cb[c].hi <= 10) == (k == 0)) { if (c0 < 0) c0 = c; c1 = c; }
                        if (k == 0 && (c0 != 0 || c1 != 1)) throw std::runtime_error("coarse class 0-10 % is not classes 0-1");
                        if (k == 1 && (c0 != 2 || c1 != kNC - 1)) throw std::runtime_error("coarse class 10-80 % is not classes 2-5");
                        std::unique_ptr<TH2> sn((TH2*)tn[ic][c0]->Clone("sn")), sd((TH2*)den[ic][c0]->Clone("sd"));
                        sn->SetDirectory(nullptr); sd->SetDirectory(nullptr);
                        for (int c = c0 + 1; c <= c1; ++c) { sn->Add(tn[ic][c]); sd->Add(den[ic][c]); }
                        std::unique_ptr<TGraphAsymmErrors> g(Mu4FineQEta::MakeGraph(sn.get(), sd.get(), r, hE, "cHC"));
                        TF1* H = MakeH(hinv, Form("cHC_%d_%d_%zu_%d", ic, k, iq, it), hE.front());
                        const bool okH = g->GetN() >= hinv.npar + 1 && FitH(hinv, g.get(), H) == 0;
                        for (int c = c0; c <= c1; ++c) {
                            auto* fS = new TF1(Form("cS_%d_%d_%zu_%d", ic, c, iq, it), ("[0]*(" + HFormula(hinv.tag, 1) + ")").c_str(), hE.front(), kPtMax);
                            for (int i = 0; i < hinv.npar; ++i) fS->FixParameter(1 + i, H->GetParameter(i));
                            fS->SetParameter(0, 1.0); fS->SetParLimits(0, 0.3, 2.0);
                            const bool okS = okH && gH[c]->GetN() >= 1 && gH[c]->Fit(fS, (std::string(Mu4FineQEta::FitOption()) + "N").c_str()) == 0;
                            const double s = fS->GetParameter(0);
                            TF1* L = fO[c];
                            curves[1][c] = {[L, H, s, win](double x) { const double t = Smoothstep(x, win.first, win.second); return (1 - t) * L->Eval(x) + t * s * H->Eval(x); },
                                            x0of(c), Mu4FineQEta::kFitMaxPt};
                            ok[1][c] = okO[c] && okS;
                        }
                    }
                }
                // --- split_inv_d03, split_sb_d03, full_d03 (FitUnit)
                for (size_t im = 2; im < kMethods.size(); ++im) {
                    const Method& mm = M(kMethods[im]);
                    Unit U; U.m = &mm; U.grid = grid;
                    std::vector<double> st;
                    if (mm.kind == "full") {
                        U.p0 = Mu4FineQEta::kDataFitMinPt; U.npar = kNDef * kNC;
                        for (int c = 0; c < kNC; ++c) {
                            U.pts[c] = ToPts(gD[c]);
                            for (int i = 0; i < kNDef; ++i) { double a, b; fO[c]->GetParLimits(i, a, b); U.lo.push_back(a); U.hi.push_back(b); st.push_back(fO[c]->GetParameter(i)); }
                        }
                    } else {
                        for (int c = 0; c < kNC; ++c) {
                            U.pts[c] = ToPts(gH[c]);
                            std::vector<double> lg; for (double x : grid) lg.push_back(fO[c]->Eval(x));
                            U.Lgrid[c] = lg;
                        }
                        for (double x : grid) U.tgrid.push_back(Smoothstep(x, win.first, win.second));
                        const int nb = mm.kind == "inv" ? kNC : 1;
                        U.npar = kNC + nb;
                        for (int c = 0; c < kNC; ++c) { U.lo.push_back(0.3); U.hi.push_back(1.2); st.push_back(0.9); }
                        for (int k = 0; k < nb; ++k) { U.lo.push_back(-1.0); U.hi.push_back(1.0); st.push_back(0.0); }
                    }
                    bool okU = true;
                    for (int c = 0; c < kNC; ++c) okU = okU && okO[c] && !U.pts[c].x.empty();
                    MinResult fr, best; int bs = 0;
                    if (okU) FitUnit(mm, U, st, fr, best, bs);
                    const std::vector<double> p = okU ? best.par : std::vector<double>(U.npar, 0.);
                    for (int c = 0; c < kNC; ++c) {
                        ok[im][c] = okU;
                        if (mm.kind == "full") {
                            std::vector<double> q(p.begin() + kNDef * c, p.begin() + kNDef * (c + 1));
                            const double p0 = U.p0;
                            curves[im][c] = {[q, p0](double x) { return DefEval(q.data(), x, p0); }, x0of(c), Mu4FineQEta::kFitMaxPt};
                        } else {
                            const double A = p[c], b = mm.kind == "inv" ? p[kNC + c] : p[kNC];
                            TF1* L = fO[c];
                            curves[im][c] = {[L, A, b, win](double x) { const double t = Smoothstep(x, win.first, win.second); return (1 - t) * L->Eval(x) + t * A * (1 + b * kPs / x); },
                                             x0of(c), Mu4FineQEta::kFitMaxPt};
                        }
                    }
                }
                // --- metrics
                for (size_t im = 0; im < kMethods.size(); ++im)
                    for (int c = 0; c < kNC; ++c) {
                        b_toy = it; b_meth = (int)im; b_ch = ic; b_iq = (int)iq; b_ctr = c; b_ok = ok[im][c];
                        const Curve& cv = curves[im][c];
                        auto Tc = [&](double x) { return std::min(tr.T[c](x), 1.0); };
                        for (size_t k = 0; k < kXs.size(); ++k) b_d[k] = b_ok ? cv(kXs[k]) - Tc(kXs[k]) : 0.f;
                        double s = 0; for (double x : gHi) s += std::fabs(cv(x) - Tc(x));
                        b_mhi = b_ok ? s / gHi.size() : 0.f;
                        s = 0; int n = 0; for (double x = cv.x0; x <= 8.0; x *= 1.02) { s += std::fabs(cv(x) - Tc(x)); ++n; }
                        b_mlo = b_ok && n ? s / n : 0.f;
                        b_T60 = Tc(60.);
                        tree.Fill();
                    }
                for (int c = 0; c < kNC; ++c) { delete gD[c]; delete gH[c]; }
            }
        for (int ic = 0; ic < 2; ++ic) for (int c = 0; c < kNC; ++c) delete tn[ic][c];
        std::cout << "[closure] " << truth << " " << stats << " toy " << it << " done" << std::endl;
    }
    fout.cd(); tree.Write(); fout.Close();
    std::cout << "[closure] -> " << outp << std::endl;
}
