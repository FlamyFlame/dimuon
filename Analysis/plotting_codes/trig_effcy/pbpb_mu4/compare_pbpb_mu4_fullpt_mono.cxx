// =================================================================================================
// compare_pbpb_mu4_fullpt_mono.cxx -- §4 of docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md: full-pT monotonic joint fits vs O (per-class
// default form), split_sb_d03 (current R_AA input) and the old full_d03, all APPLIED (Split::AppliedFit: from the first point of the file's
// g_ graph, TF1 range [4, 60] held above, capped at 1), scored on the SAME raw points (data: aligned-hist PtEdges(data) points; mc: the
// production graphs).
// Metrics per method (per sample):
//   chi2 / N on all points and in pT ranges [<8, 8-20, >=20] GeV;
//   ordering: per unit max_{i<j} (e_i - e_j) over a log grid in [4.5, 60] GeV, i more central; fraction of units > delta_ref + 1e-3;
//   flatness: d30_60 = e(60) - e(30) per class curve: median |d|, fraction |d| > 0.02, fraction d > 0.02 (rising);
//   kinks: per curve max |d2 e / d(ln pT)^2| over [8, 14] GeV (the split blend window +-) relative to that over [14, 30] -> median;
//   cap20 / cap60: class curves at the cap (applied value 1) at 20 / 60 GeV; spread60 = 6-class max - min at 60 GeV, median.
// Output: <plots>/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_fullpt_mono/<sample>_metrics.txt (overwritten per run; + stdout)
// Usage:  root -l -b -q 'compare_pbpb_mu4_fullpt_mono.cxx+("data24", "fp_U_c10_free,fp_U_c10_d03")'
// =================================================================================================
#include <fstream>
#include <sstream>
#include "fit_pbpb_mu4_ctr_fullpt_mono.cxx"

namespace PbPbMonoCmp {
const std::string kOut = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_fullpt_mono/";
struct Res {
    std::string tag, grid = "-"; double c2[4] = {0, 0, 0, 0}; int n[4] = {0, 0, 0, 0};
    std::vector<double> inv, invLo, invHi, d3060, kink, spread60; int cap20 = 0, cap60 = 0, ncurve = 0;
};
double Chi2Pt(const TGraphAsymmErrors* g, int i, double F)
{
    const double y = g->GetY()[i], e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
    return (F - y) * (F - y) / (e * e);
}
}  // namespace PbPbMonoCmp

void compare_pbpb_mu4_fullpt_mono(const std::string& sample, const std::string& tags_csv)
{
    using namespace PbPbMonoCmp;
    using namespace PbPbMono;
    gROOT->SetBatch(kTRUE);
    const bool mc = sample == "mc";
    std::vector<std::string> tags;
    { std::stringstream ss(tags_csv); std::string t; while (std::getline(ss, t, ',')) if (!t.empty()) tags.push_back(t); }
    const auto& qr = Mu4FineQEta::Ranges();
    const auto dedges = Mu4FineQEta::PtEdges(true);
    const char* sg[2] = {"sign1", "sign2"};
    const char* chg[2] = {"muplus", "muminus"};
    std::vector<DrCorrCtrBin> cb;
    for (int ib = 0; ib < kNC; ++ib) cb.push_back(GetDrCorrCtrBin(ib, 24));
    auto openR = [](const std::string& p) { TFile* f = TFile::Open(p.c_str(), "READ"); if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p); return f; };

    // points (the same for every method)
    std::string dir;
    std::vector<TFile*> fmc;
    TH2 *hn[2][kNC], *hd[2][kNC];
    if (mc) {
        dir = kMCDir + "fullpt_mono/";
        for (int c = 0; c < kNC; ++c) {
            DrCorrRequireNoMu4Variant("compare_pbpb_mu4_fullpt_mono (MC)");
            fmc.push_back(openR(DrCorrSinglesFitFile(GetDrCorrSample("overlay", true, 24, c), true)));
            MCTrigEffBinning::CheckStamp(fmc.back(), "compare_pbpb_mu4_fullpt_mono (MC)");
            if (!Mu4FineQEta::IsStamped(fmc.back())) throw std::runtime_error("MC fit file not Mu4FineQEta-stamped");
        }
    } else {
        const SampleSpec S = GetSample(sample);
        dir = S.dir;
        std::vector<TFile*> fin;
        for (int y : S.years) fin.push_back(openR(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y)));
        auto sumH = [&](int ib, const std::string& sign, const std::string& trig) {
            TH2* h = nullptr;
            for (TFile* f : fin) {
                TH2* t = G<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sign + "_" + trig + "_sepr");
                if (!h) { h = (TH2*)t->Clone(Form("hc_%d_%s_%s", ib, sign.c_str(), trig.c_str())); h->SetDirectory(nullptr); } else if (!h->Add(t)) throw std::runtime_error("cannot add " + std::string(t->GetName()));
            }
            Mu4FineQEta::RequireAlignedQEta(h, "compare_pbpb_mu4_fullpt_mono");
            return h;
        };
        for (int ic = 0; ic < 2; ++ic) for (int ib = 0; ib < kNC; ++ib) { hn[ic][ib] = sumH(ib, sg[ic], "2mu4"); hd[ic][ib] = sumH(ib, sg[ic], "mu4"); }
    }
    std::vector<double> igrid;
    for (int i = 0; i < 40; ++i) igrid.push_back(4.5 * std::pow(60. / 4.5, i / 39.));

    std::vector<Res> out;
    for (const auto& tag : tags) {
        Res R; R.tag = tag;
        const bool isO = tag == "O";
        const std::string fp = isO ? (mc ? std::string() : dir + "single_mu_effcy_pT_fit_" + Mu4FineQEta::DefaultFormName() + ".root")
                                   : dir + "single_mu_effcy_pT_fit_" + (tag.rfind("smooth", 0) == 0 ? tag : "iso_" + tag) + ".root";
        TFile* f = isO && mc ? nullptr : openR(fp);
        if (f) if (auto* gn = dynamic_cast<TNamed*>(f->Get("iso_grid"))) { R.grid = gn->GetTitle(); for (auto& ch : R.grid) if (ch == ' ') ch = '_'; }
        for (int ic = 0; ic < 2; ++ic)
            for (const auto& r : qr) {
                const std::string sfx = pairToSuffix(r);
                TF1* F[kNC]; TGraph* G0[kNC]; TGraphAsymmErrors* P[kNC];
                for (int c = 0; c < kNC; ++c) {
                    const std::string fb = "pt2nd_vs_q_eta2nd" + cb[c].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                    const std::string mb = std::string("mc_pt_vs_q_eta_") + chg[ic] + "_" + sfx;
                    if (isO && mc) { F[c] = G<TF1>(fmc[c], "f_" + mb); G0[c] = G<TGraphAsymmErrors>(fmc[c], "g_" + mb); }
                    else { F[c] = G<TF1>(f, "f_" + fb); G0[c] = G<TGraphAsymmErrors>(f, "g_" + fb); }
                    P[c] = mc ? G<TGraphAsymmErrors>(fmc[c], "g_" + mb) : Mu4FineQEta::MakeGraph(hn[ic][c], hd[ic][c], r, dedges, "p_" + fb);
                }
                double vmax = -1e9, vlo = -1e9, vhi = -1e9;
                for (int c = 0; c < kNC; ++c) {
                    auto A = [&](double x) { return Split::AppliedFit(F[c], G0[c], x); };
                    for (int i = 0; i < P[c]->GetN(); ++i) {
                        const double x = P[c]->GetX()[i], ch = Chi2Pt(P[c], i, A(x));
                        const int k = x < 8 ? 1 : x < 20 ? 2 : 3;
                        R.c2[0] += ch; R.n[0]++; R.c2[k] += ch; R.n[k]++;
                    }
                    ++R.ncurve;
                    if (A(20.) >= 1.0 - 1e-9) ++R.cap20;
                    if (A(60.) >= 1.0 - 1e-9) ++R.cap60;
                    R.d3060.push_back(A(60.) - A(30.));
                    auto d2 = [&](double lo, double hi) {   // max |d2 e/d(ln pT)^2|, step h in ln pT
                        const double h = 0.02; double m = 0;
                        for (double l = std::log(lo); l <= std::log(hi); l += h) {
                            const double v = (A(std::exp(l + h)) - 2 * A(std::exp(l)) + A(std::exp(l - h))) / (h * h);
                            m = std::max(m, std::fabs(v));
                        }
                        return m;
                    };
                    const double kb = d2(8., 14.), kr = d2(14., 30.);
                    R.kink.push_back(kb / std::max(kr, 1e-3));
                    for (int j = c + 1; j < kNC; ++j)
                        for (double x : igrid) {
                            const double v = A(x) - Split::AppliedFit(F[j], G0[j], x);
                            vmax = std::max(vmax, v);
                            if (x < 10) vlo = std::max(vlo, v); else vhi = std::max(vhi, v);
                        }
                }
                double mn = 9, mx = -9;
                for (int c = 0; c < kNC; ++c) { const double v = Split::AppliedFit(F[c], G0[c], 60.); mn = std::min(mn, v); mx = std::max(mx, v); }
                R.spread60.push_back(mx - mn);
                R.inv.push_back(vmax); R.invLo.push_back(vlo); R.invHi.push_back(vhi);
            }
        out.push_back(R);
    }
    gSystem->mkdir(kOut.c_str(), kTRUE);
    const std::string op = kOut + sample + "_metrics.txt";
    std::ofstream os(op, std::ios::trunc);   // one run = one table (review it.1)
    auto frac = [](const std::vector<double>& v, double t) { int n = 0; for (double x : v) n += x > t; return v.empty() ? 0. : n / double(v.size()); };
    auto fracAbs = [](const std::vector<double>& v, double t) { int n = 0; for (double x : v) n += std::fabs(x) > t; return v.empty() ? 0. : n / double(v.size()); };
    auto medAbs = [](std::vector<double> v) { for (auto& x : v) x = std::fabs(x); return Quant(v, 0.5); };
    char hdr[512];
    snprintf(hdr, sizeof hdr, "# %s  %-22s %8s %6s | %6s %6s %6s | %6s %6s %6s %6s | %6s %6s %6s | %6s %5s %5s %6s  %s",
             sample.c_str(), "method", "chi2", "chi2/N", "<8", "8-20", ">=20", "inv50", "f>3.5", "f>3.5lo", "f>3.5hi", "|d|med", "f|d|2", "fd>2", "kink", "cap20", "cap60", "spr60", "penalty grid");
    std::cout << hdr << "\n"; os << hdr << "\n";
    for (const auto& R : out) {
        char l[512];
        snprintf(l, sizeof l, "  %-30s %8.1f %6.3f | %6.3f %6.3f %6.3f | %6.3f %6.2f %6.2f %6.2f | %6.4f %6.2f %6.2f | %6.2f %5d %5d %6.3f  %s",
                 R.tag.c_str(), R.c2[0], R.c2[0] / R.n[0], R.c2[1] / R.n[1], R.c2[2] / R.n[2], R.c2[3] / R.n[3],
                 Quant(R.inv, 0.5), frac(R.inv, 0.035), frac(R.invLo, 0.035), frac(R.invHi, 0.035),
                 medAbs(R.d3060), fracAbs(R.d3060, 0.02), frac(R.d3060, 0.02), Quant(R.kink, 0.5), R.cap20, R.cap60, Quant(R.spread60, 0.5), R.grid.c_str());
        std::cout << l << "\n"; os << l << "\n";
    }
    std::cout << "  -> " << op << std::endl;
}
