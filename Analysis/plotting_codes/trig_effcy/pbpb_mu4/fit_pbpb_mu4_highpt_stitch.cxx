// =================================================================================================
// fit_pbpb_mu4_highpt_stitch.cxx -- Pb+Pb DATA single-muon mu4 efficiency: the existing per-class (6 centrality classes) default-form
// fits below p_s = 10 GeV, STITCHED to a dedicated high-pT fit in two COARSE centrality classes (0-10 %, 10-80 %) above p_s.
// Tracking doc + AUTHORITATIVE Physics Procedure: docs/tracking/pbpb_mu4_highpt_coarse_ctr_stitch.md.
//
//   eps_c(pT) = L_c(pT)                         pT <  p_s
//             = L_c(p_s) * H_C(pT) / H_C(p_s)    pT >= p_s       (anchor k_c = L_c(p_s) / H_C(p_s), USER D1)
//   applied as min(eps_c, 1) from the first measured point of class c (Split::AppliedFit), as every Mu4FineQEta fit.
//
// L_c  = <sample dir>/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_<default form>.root (fit_pbpb_mu4_forms.cxx; NOT refitted)
// H_C  = new fit, per (sample, charge, 0.1 q*eta, C): T&P num (2mu4) / den (mu4) raw counts summed over the fine classes of C (and
//        the years of 24+25+26) from the `_qeta_fid_unrebinned_q_eta` hists (q*eta axis aligned with the 0.1 bins), pT grouping
//        = every 3rd edge of ParamsSet::pT_bins_60 from its 9.79 GeV edge (USER D2), fit range [9.79, 60] GeV, option EX0.
//        Forms (USER D3: both, compare):  hi_invpt1  H = P [1 + b (p_s/pT)]
//                                         hi_expu1   H = P [1 + b exp(-(pT - p_s)/lambda)],  lambda in [0.2, 15] GeV
// Samples: data23 | data24 | data25 | data26 (per year) | data24_25_26 (benchmark).
// Outputs: <sample dir>/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_stitch10_<hform>.root
//            gH_/fH_<coarse base>  (H points + fit),  g_/f_<fine base> (the fine class's low-pT graph, copied; the STITCHED TF1)
//          <same dir>/stitch10_<hform>_summary.txt (per-unit H fit + k_c) and stdout digest.
// Usage:   root -l -b -q 'fit_pbpb_mu4_highpt_stitch.cxx+("data24")'
// =================================================================================================
#include "../alt_fit_study/fit_plot_mu4_alt_forms.cxx"   // AltForms::NFail / AtLimit, Split::AppliedFit
#include "../mc_based/dr_correction_sample_cfg.h"        // GetDrCorrCtrBin: the Pb+Pb "default" centrality classes

namespace PbPbStitch {

const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
const double kPs = 10.0;      // stitch point p_s (USER)
const double kPtMax = 60.0;   // = Mu4FineQEta::kFitMaxPt
const int kNCtr = 6;

// ---- H pT grouping: every 3rd edge of pT_bins_60 from the first edge >= 9.7 GeV (USER D2) ----
std::vector<double> HighPtEdges()
{
    static const ParamsSet pms{};
    const auto& e = pms.pT_bins_60;
    size_t i0 = 0;
    while (i0 < e.size() && e[i0] < 9.7) ++i0;
    if (i0 == e.size() || std::fabs(e[i0] - 9.79) > 0.01 || (e.size() - 1 - i0) % 3 != 0)
        throw std::runtime_error("HighPtEdges: pT_bins_60 no longer has the 9.79 GeV edge with a stride-3 grouping to 60 GeV");
    std::vector<double> v;
    for (size_t i = i0; i < e.size(); i += 3) v.push_back(e[i]);
    if (std::fabs(v.back() - kPtMax) > 1e-6) throw std::runtime_error("HighPtEdges: grouping does not end at 60 GeV");
    return v;
}

// ---- H forms (parameter offset o: the H parameters inside the stitched formula start at [o]) ----
struct HForm { std::string tag; int npar; };
const std::vector<HForm>& HForms() { static const std::vector<HForm> v = {{"hi_invpt1", 2}, {"hi_expu1", 3}}; return v; }
std::string HFormula(const std::string& tag, int o)
{
    if (tag == "hi_invpt1") return Form("[%d]*(1.0+[%d]*(%g/x))", o, o + 1, kPs);
    if (tag == "hi_expu1")  return Form("[%d]*(1.0+[%d]*TMath::Exp(-(x-%g)/[%d]))", o, o + 1, kPs, o + 2);
    throw std::runtime_error("unknown high-pT form " + tag);
}
TF1* MakeH(const HForm& h, const std::string& name, double xlo)
{
    auto* f = new TF1(name.c_str(), HFormula(h.tag, 0).c_str(), xlo, kPtMax);
    f->SetParLimits(0, 0.3, 1.2); f->SetParLimits(1, -1.0, 1.0);
    if (h.npar == 3) f->SetParLimits(2, 0.2, 15.0);
    return f;
}
// multi-start, lowest chi2 among converged (as Mu4FineQEta::FitBest); returns 0 if a start converged
int FitH(const HForm& h, TGraphAsymmErrors* g, TF1* f)
{
    const std::string opt = Mu4FineQEta::FitOption();
    double best = 1e300, best_any = 1e300; std::vector<double> bp, ap; int any_st = -1;
    const std::vector<double> lams = h.npar == 3 ? std::vector<double>{1., 3., 8.} : std::vector<double>{0.};
    for (double P : {0.6, 0.8, 0.95})
        for (double b : {-0.2, 0.0, 0.2})
            for (double l : lams) {
                f->SetParameters(P, b, l);
                const int st = g->Fit(f, (opt + "N").c_str());
                const double c2 = f->GetChisquare();
                if (st == 0 && c2 < best) { best = c2; bp.assign(f->GetParameters(), f->GetParameters() + h.npar); }
                if (c2 < best_any) { best_any = c2; any_st = st; ap.assign(f->GetParameters(), f->GetParameters() + h.npar); }
            }
    const bool ok = !bp.empty();
    const std::vector<double>& par = ok ? bp : ap;
    f->SetParameters(par.data());
    if (g->Fit(f, opt.c_str()) != 0) { f->SetParameters(par.data()); f->SetChisquare(ok ? best : best_any); }
    g->GetListOfFunctions()->Clear();
    return ok ? 0 : any_st;
}

// stitched TF1: low default form [0..5], H at [6..], k_c the last (fixed) parameter
TF1* MakeStitched(const std::string& name, const TF1* L, const TF1* H, const HForm& h, double kc)
{
    if (!Mu4FineQEta::IsDefaultForm(L)) throw std::runtime_error(std::string("low-pT fit is not the default form: ") + L->GetName());
    const int nL = L->GetNpar(), ik = nL + h.npar;
    const std::string fs = "(x<" + std::string(Form("%g", kPs)) + ")*(" + Mu4FineQEta::DefaultFormula(L->GetXmin()) + ")+(x>="
                         + Form("%g", kPs) + ")*[" + std::to_string(ik) + "]*(" + HFormula(h.tag, nL) + ")";
    auto* f = new TF1(name.c_str(), fs.c_str(), L->GetXmin(), L->GetXmax());
    for (int i = 0; i < nL; ++i) f->SetParameter(i, L->GetParameter(i));
    for (int i = 0; i < h.npar; ++i) f->SetParameter(nL + i, H->GetParameter(i));
    f->SetParameter(ik, kc);
    // continuity check at p_s
    const double l = L->Eval(kPs), r = kc * H->Eval(kPs);
    // NaN-safe: written as !(... <= tol) so a non-finite k_c (H(p_s) = 0) also throws
    if (!std::isfinite(kc) || !(std::fabs(l - r) <= 1e-9 * std::max(1.0, std::fabs(l)))) throw std::runtime_error("stitch not continuous / k_c not finite: " + name);
    if (!(std::fabs(f->Eval(kPs - 1e-6) - L->Eval(kPs - 1e-6)) <= 1e-9) || !(std::fabs(f->Eval(30.) - kc * H->Eval(30.)) <= 1e-9))
        throw std::runtime_error("stitched TF1 does not reproduce its pieces: " + name);
    return f;
}

struct SampleSpec { std::string key, dir; std::vector<int> years; };
SampleSpec GetSample(const std::string& key)
{
    if (key == "data24_25_26") return {key, kDA + "pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/", {24, 25, 26}};
    if (key.size() == 6 && key.rfind("data", 0) == 0) {
        const int y = std::stoi(key.substr(4));
        if (y < 23 || y > 26) throw std::runtime_error("unknown year " + key);
        return {key, kDA + Form("pbpb_20%d/trig_eff_fit_form_study_0p1_q_eta/", y), {y}};
    }
    throw std::runtime_error("sample = data23 | data24 | data25 | data26 | data24_25_26");
}
template <class T> T* G(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("missing " + n + " in " + f->GetName());
    return o;
}
double Quant(std::vector<double> v, double q) { if (v.empty()) return 0.; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(q * v.size()))]; }

}  // namespace PbPbStitch

void fit_pbpb_mu4_highpt_stitch(const std::string& sample)
{
    using namespace PbPbStitch;
    gROOT->SetBatch(kTRUE);
    const SampleSpec S = GetSample(sample);
    const auto edges = HighPtEdges();
    const auto& qr = Mu4FineQEta::Ranges();
    const char* sg[2] = {"sign1", "sign2"};
    const char* chg[2] = {"muplus", "muminus"};

    // low-pT fits (existing, not refitted)
    TFile* fL = TFile::Open((S.dir + "single_mu_effcy_pT_fit_" + Mu4FineQEta::DefaultFormName() + ".root").c_str(), "READ");
    if (!fL || fL->IsZombie()) throw std::runtime_error("cannot open the low-pT fit file in " + S.dir);
    if (!Mu4FineQEta::IsStamped(fL)) throw std::runtime_error("low-pT fit file not Mu4FineQEta-stamped");
    if (std::string(G<TNamed>(fL, "sample")->GetTitle()) != sample) throw std::runtime_error("low-pT fit file sample is not " + sample);

    // T&P hists (aligned q*eta axis)
    std::vector<TFile*> fin;
    for (int y : S.years) {
        const std::string p = kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y);
        TFile* f = TFile::Open(p.c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
        fin.push_back(f);
    }
    std::vector<DrCorrCtrBin> cb;
    for (int ib = 0; ib < kNCtr; ++ib) cb.push_back(GetDrCorrCtrBin(ib, 24));
    struct Coarse { std::string tag; std::vector<int> fine; };
    std::vector<Coarse> C = {{"_ctr0_10", {}}, {"_ctr10_80", {}}};
    for (int ib = 0; ib < kNCtr; ++ib) C[cb[ib].hi <= 10 ? 0 : 1].fine.push_back(ib);
    if (C[0].fine.size() != 2 || C[1].fine.size() != 4 || cb.front().lo != 0 || cb.back().hi != 80)
        throw std::runtime_error("centrality classes are not 0-5,5-10 | 10-20..50-80");
    auto sumH = [&](const std::vector<int>& fine, const std::string& sign, const std::string& trig) {
        TH2* h = nullptr;
        for (TFile* f : fin)
            for (int ib : fine) {
                TH2* t = G<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sign + "_" + trig + "_sepr");
                if (!h) { h = (TH2*)t->Clone(Form("hsum_%s_%s_%s_%d", sign.c_str(), trig.c_str(), cb[ib].tag.c_str(), (int)fine.size())); h->SetDirectory(nullptr); }
                else if (!h->Add(t)) throw std::runtime_error("cannot add " + std::string(t->GetName()));
            }
        Mu4FineQEta::RequireAlignedQEta(h, "fit_pbpb_mu4_highpt_stitch");
        return h;
    };

    for (const auto& hf : HForms()) {
        const std::string fout_p = S.dir + "single_mu_effcy_pT_fit_stitch10_" + hf.tag + ".root";
        const std::string sum_p = S.dir + "stitch10_" + hf.tag + "_summary.txt";
        TFile fout(fout_p.c_str(), "RECREATE");
        if (fout.IsZombie()) throw std::runtime_error("cannot write " + fout_p);
        Mu4FineQEta::WriteStamp(&fout);
        TNamed("sample", sample.c_str()).Write();
        TNamed("high_pt_form", HFormula(hf.tag, 0).c_str()).Write();
        TNamed("stitch_pt", Form("%g", kPs)).Write();
        FILE* sum = fopen(sum_p.c_str(), "w");
        if (!sum) throw std::runtime_error("cannot write " + sum_p);
        fprintf(sum, "# %s  H = %s  stitch at %g GeV;  n_abn = H points |F/y-1|>1%% & >2.5 sigma\n", sample.c_str(), HFormula(hf.tag, 0).c_str(), kPs);
        fprintf(sum, "# coarse charge qeta_lo qeta_hi npts chi2 ndf status n_abn at_limit P b [lambda] H60/H10  k_c(fine classes)\n");

        int nunit = 0, nbad = 0, nabn = 0, nlim = 0, nunfit = 0; double c2 = 0; int ndf = 0;
        std::vector<double> dk, shape, spr30S, spr60S, spr30L, spr60L;
        for (int ic = 0; ic < 2; ++ic) {
            TH2 *hn[2], *hd[2];
            for (int k = 0; k < 2; ++k) { hn[k] = sumH(C[k].fine, sg[ic], "2mu4"); hd[k] = sumH(C[k].fine, sg[ic], "mu4"); }
            for (const auto& r : qr) {
                const std::string sfx = pairToSuffix(r);
                TF1* fH[2];
                for (int k = 0; k < 2; ++k) {
                    const std::string base = "pt2nd_vs_q_eta2nd" + C[k].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                    TGraphAsymmErrors* g = Mu4FineQEta::MakeGraph(hn[k], hd[k], r, edges, "gH_" + base);
                    fH[k] = MakeH(hf, "fH_" + base, edges.front());
                    if (g->GetN() < hf.npar + 1)   // no anchor without a fitted H: k_c = L(10)/H(10) would be undefined
                        throw std::runtime_error("fit_pbpb_mu4_highpt_stitch: " + std::to_string(g->GetN()) + " points, too few to fit " + base);
                    const int st = FitH(hf, g, fH[k]);
                    ++nunit;
                    if (st == -99) ++nunfit; else if (st != 0) ++nbad;
                    const int na = st == -99 ? -1 : AltForms::NFail(fH[k], g, 2.5);
                    const std::string lim = AltForms::AtLimit(fH[k]);
                    if (na > 0) ++nabn;
                    if (lim != "-" && !lim.empty()) ++nlim;
                    if (st != -99) { c2 += fH[k]->GetChisquare(); ndf += fH[k]->GetNDF(); }
                    const double sh = fH[k]->Eval(kPtMax) / fH[k]->Eval(kPs);
                    shape.push_back(std::fabs(sh - 1.));
                    fout.cd(); g->Write(); fH[k]->Write();
                    fprintf(sum, "%s %s %5.2f %5.2f %d %8.3f %2d %4d %2d %-10s %.4f %+.4f %s %.4f ", C[k].tag.substr(1).c_str(), chg[ic], r.first, r.second,
                            g->GetN(), fH[k]->GetChisquare(), fH[k]->GetNDF(), st, na, lim.c_str(), fH[k]->GetParameter(0), fH[k]->GetParameter(1),
                            hf.npar == 3 ? Form("%.3f", fH[k]->GetParameter(2)) : "-", sh);
                    for (int ib : C[k].fine) {
                        const std::string fb = "pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                        const double kc = G<TF1>(fL, "f_" + fb)->Eval(kPs) / fH[k]->Eval(kPs);
                        fprintf(sum, " %.4f", kc);
                    }
                    fprintf(sum, "\n");
                }
                // stitched per fine class + diagnostics
                double s30[2] = {1e9, -1e9}, s60[2] = {1e9, -1e9}, l30[2] = {1e9, -1e9}, l60[2] = {1e9, -1e9};
                for (int ib = 0; ib < kNCtr; ++ib) {
                    const int k = cb[ib].hi <= 10 ? 0 : 1;
                    const std::string fb = "pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                    TF1* L = G<TF1>(fL, "f_" + fb);
                    auto* gL = (TGraphAsymmErrors*)G<TGraphAsymmErrors>(fL, "g_" + fb)->Clone(("g_" + fb).c_str());
                    const double kc = L->Eval(kPs) / fH[k]->Eval(kPs);
                    dk.push_back(std::fabs(kc - 1.));
                    TF1* fS = MakeStitched("f_" + fb, L, fH[k], hf, kc);
                    fout.cd(); gL->Write(); fS->Write();
                    auto upd = [](double* m, double v) { m[0] = std::min(m[0], v); m[1] = std::max(m[1], v); };
                    upd(s30, Split::AppliedFit(fS, gL, 30.)); upd(s60, Split::AppliedFit(fS, gL, 60.));
                    upd(l30, Split::AppliedFit(L, gL, 30.));  upd(l60, Split::AppliedFit(L, gL, 60.));
                }
                spr30S.push_back(s30[1] - s30[0]); spr60S.push_back(s60[1] - s60[0]);
                spr30L.push_back(l30[1] - l30[0]); spr60L.push_back(l60[1] - l60[0]);
            }
        }
        fclose(sum);
        fout.Close();
        auto q3 = [](const std::vector<double>& v) { return Form("%.3f / %.3f / %.3f", Quant(v, 0.5), Quant(v, 0.9), Quant(v, 1.0)); };
        std::cout << "[stitch] " << sample << " " << hf.tag << ": H units " << nunit << " (not fitted " << nunfit << ", not converged " << nbad
                  << "), chi2/ndf " << Form("%.3f", ndf ? c2 / ndf : 0.) << " (ndf " << ndf << "), units with >=1 abnormal point " << nabn
                  << ", units with a parameter at a limit " << nlim << "\n"
                  << "  |H(60)/H(10)-1|     median/90%/max: " << q3(shape) << "\n"
                  << "  |k_c - 1|           median/90%/max: " << q3(dk) << "\n"
                  << "  6-class spread 30 GeV  stitched " << q3(spr30S) << "   low-pT fit alone " << q3(spr30L) << "\n"
                  << "  6-class spread 60 GeV  stitched " << q3(spr60S) << "   low-pT fit alone " << q3(spr60L) << "\n"
                  << "  -> " << fout_p << std::endl;
    }
}
