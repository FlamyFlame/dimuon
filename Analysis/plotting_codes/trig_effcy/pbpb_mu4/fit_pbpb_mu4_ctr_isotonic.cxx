// =================================================================================================
// fit_pbpb_mu4_ctr_isotonic.cxx -- Pb+Pb DATA single-muon mu4 efficiency: JOINT fit of the 6 fine centrality classes of one
// (sample, charge, 0.1 q*eta) unit with a relaxed-isotonic high-pT ordering penalty.
// Tracking doc + AUTHORITATIVE Physics Procedure: docs/tracking/pbpb_mu4_ctr_isotonic_fit.md.
//
//   Phi = sum_c chi2_c(eps_c) + sum_{i<j} sum_{p in G} [ max(0, e_i(p) - e_j(p) - delta) / tau ]^2
//   i < j: i more central (0-5 % first); e = min(eps, 1) (as applied); G = 16 log points in [10, 80] GeV; tau 1e-2 -> 3e-3 -> 1e-3.
//   chi2_c = sum (e_c(x) - y)^2 / sigma^2, sigma = the point's error on the side of the curve (floor 1e-4).
// Methods (doc §3):
//   split_<h>: eps_c = [1 - t] L_c + t H_c, t = procedure-B smoothstep in ln pT over [8, 13.24] GeV (PbPbSmooth::BlendWindow);
//              L_c = the EXISTING per-class default-form fit (not refitted); H_c fitted to the class's H-grouping points (>= 9.79 GeV);
//              h = inv (P_c [1 + b_c 10/pT]) | sb (P_c [1 + b 10/pT], b common) | const (P_c). Penalty on the CAPPED H_c (doc D5: on the
//              blended curve the fixed, unordered L_c inside the blend window forced H_c to the cap; above 13.24 GeV applied = H_c).
//   full:      eps_c = the default form over the full range, fitted to the class's PtEdges(data) points; 36 parameters joint.
//   *_free:    the same model without the penalty (per-class fits under the same chi2) = reference.
// Inputs:  <sample dir>/single_mu_effcy_pT_fit_<default form>.root (L_c), the `_qeta_fid_unrebinned_q_eta` T&P hists (aligned q*eta)
// Outputs: <sample dir>/single_mu_effcy_pT_fit_iso_<method>.root: g_<fine base> (graph defining the first applied point), gF_<fine base>
//          (the points fitted), f_<fine base> (TF1 as applied); iso_<method>_summary.txt (per unit); stdout digest.
// Usage:   root -l -b -q 'fit_pbpb_mu4_ctr_isotonic.cxx+("data24")'            all methods
//          root -l -b -q 'fit_pbpb_mu4_ctr_isotonic.cxx+("data24", "split_inv_d03")'
// =================================================================================================
#include <functional>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include "fit_pbpb_mu4_highpt_stitch_smooth.cxx"   // PbPbStitch (HighPtEdges, HFormula, HForms, GetSample, G, Quant), PbPbSmooth

namespace PbPbIso {
using namespace PbPbStitch;

struct Method { std::string tag, kind; double delta; bool constrained; };   // kind: inv | sb | const | full
const std::vector<Method>& Methods()
{
    static const std::vector<Method> v = {
        {"split_inv_free", "inv", 0.00, false}, {"split_inv_d03", "inv", 0.03, true}, {"split_inv_d05", "inv", 0.05, true},
        {"split_inv_d00", "inv", 0.00, true},   {"split_sb_d03", "sb", 0.03, true},   {"split_const_d03", "const", 0.03, true},
        {"split_sb_d05", "sb", 0.05, true},     {"split_sb_d00", "sb", 0.00, true},
        {"full_free", "full", 0.00, false},     {"full_d03", "full", 0.03, true},     {"full_d00", "full", 0.00, true}};
    return v;
}
const int kNC = 6;                 // fine classes per unit
const int kNDef = 6;               // default-form parameters
const double kGridLo = 10.0, kGridHi = 80.0;
const int kNGrid = 16;
const std::vector<double> kTaus = {1e-2, 3e-3, 1e-3};
std::vector<double> Grid()
{
    std::vector<double> g;
    for (int i = 0; i < kNGrid; ++i) g.push_back(kGridLo * std::pow(kGridHi / kGridLo, i / double(kNGrid - 1)));
    return g;
}
struct Pts { std::vector<double> x, y, el, eh; };
Pts ToPts(const TGraphAsymmErrors* g)
{
    Pts p;
    for (int i = 0; i < g->GetN(); ++i) { p.x.push_back(g->GetX()[i]); p.y.push_back(g->GetY()[i]); p.el.push_back(g->GetErrorYlow(i)); p.eh.push_back(g->GetErrorYhigh(i)); }
    return p;
}
template <class Fn> double Chi2(const Pts& p, Fn f)
{
    double c = 0;
    for (size_t i = 0; i < p.x.size(); ++i) {
        const double F = std::min(f(p.x[i]), 1.0), e = std::max(F > p.y[i] ? p.eh[i] : p.el[i], 1e-4);
        c += (F - p.y[i]) * (F - p.y[i]) / (e * e);
    }
    return c;
}
// default form (Mu4FineQEta::DefaultFormula), p0 = the fit's low edge
inline double DefEval(const double* q, double x, double p0)
{
    const double u = std::exp(-(x - p0) / q[5]);
    return q[0] / (1.0 + std::exp((q[1] - x) / q[2])) * (1.0 + q[3] * u + q[4] * u * u);
}
double Smoothstep(double x, double pa, double pb)
{
    const double u = std::max(0.0, std::min(1.0, std::log(x / pa) / std::log(pb / pa)));
    return 3 * u * u - 2 * u * u * u;
}
// increasing isotonic projection (pool adjacent violators, equal weights)
std::vector<double> Pava(const std::vector<double>& v)
{
    std::vector<double> val, w;
    for (double x : v) {
        val.push_back(x); w.push_back(1);
        while (val.size() > 1 && val[val.size() - 2] > val.back()) {
            const double nw = w[w.size() - 2] + w.back(), nv = (val[val.size() - 2] * w[w.size() - 2] + val.back() * w.back()) / nw;
            val.pop_back(); w.pop_back(); val.back() = nv; w.back() = nw;
        }
    }
    std::vector<double> o;
    for (size_t k = 0; k < val.size(); ++k) for (int n = 0; n < (int)w[k]; ++n) o.push_back(val[k]);
    return o;
}

// one unit's joint problem
struct Unit {
    const Method* m;
    int npar = 0;
    std::vector<double> lo, hi;
    Pts pts[kNC];
    std::vector<double> grid, Lgrid[kNC], tgrid;   // split: L_c and t on the grid (fixed)
    double p0 = 0;                                  // full: default-form pivot
    // class model value at x (uncapped)
    double Model(const double* p, int c, double x, double Lx = 0, double tx = 0) const
    {
        if (m->kind == "full") return DefEval(p + kNDef * c, x, p0);
        double H;
        if (m->kind == "inv") H = p[c] * (1.0 + p[kNC + c] * (kPs / x));
        else if (m->kind == "sb") H = p[c] * (1.0 + p[kNC] * (kPs / x));
        else H = p[c];
        return (1.0 - tx) * Lx + tx * H;   // split: blended (chi2 calls it with tx = 1: H alone)
    }
    double Chi2Sum(const double* p) const
    {
        double c2 = 0;
        for (int c = 0; c < kNC; ++c) c2 += Chi2(pts[c], [&](double x) { return Model(p, c, x, 0., 1.); });
        return c2;
    }
    // constrained (capped) curves on the grid: full = the applied curve; split = H_c alone (tx = 1, doc D5)
    void GridVals(const double* p, double e[kNC][kNGrid]) const
    {
        for (int c = 0; c < kNC; ++c)
            for (int k = 0; k < kNGrid; ++k)
                e[c][k] = std::min(m->kind == "full" ? Model(p, c, grid[k]) : Model(p, c, grid[k], 0., 1.), 1.0);
    }
    double MaxViolation(const double* p) const   // max_{i<j,G} (e_i - e_j)  (inversion size, before subtracting delta)
    {
        double e[kNC][kNGrid], v = -1e9;
        GridVals(p, e);
        for (int i = 0; i < kNC; ++i) for (int j = i + 1; j < kNC; ++j) for (int k = 0; k < kNGrid; ++k) v = std::max(v, e[i][k] - e[j][k]);
        return v;
    }
    double Penalty(const double* p, double tau) const
    {
        if (!m->constrained) return 0.;
        double e[kNC][kNGrid], pen = 0;
        GridVals(p, e);
        for (int i = 0; i < kNC; ++i) for (int j = i + 1; j < kNC; ++j) for (int k = 0; k < kNGrid; ++k) {
            const double d = e[i][k] - e[j][k] - m->delta;
            if (d > 0) pen += (d / tau) * (d / tau);
        }
        return pen;
    }
};

struct MinResult { std::vector<double> par; double phi = 1e300; int status = -1; };
MinResult Minimise(const Unit& U, const std::vector<double>& start, double tau, const std::vector<bool>& fixed = {}, const char* algo = "Migrad")
{
    auto fcn = [&](const double* p) { return U.Chi2Sum(p) + U.Penalty(p, tau); };
    ROOT::Math::Functor F(fcn, U.npar);
    std::unique_ptr<ROOT::Math::Minimizer> mn(ROOT::Math::Factory::CreateMinimizer("Minuit2", algo));
    mn->SetPrintLevel(-1); mn->SetMaxFunctionCalls(200000); mn->SetTolerance(1e-3); mn->SetStrategy(1);
    mn->SetFunction(F);
    for (int i = 0; i < U.npar; ++i) {
        const double s = std::min(std::max(start[i], U.lo[i]), U.hi[i]);
        if (!fixed.empty() && fixed[i]) mn->SetFixedVariable(i, Form("p%d", i), s);
        else mn->SetLimitedVariable(i, Form("p%d", i), s, 0.01 * std::max(0.05, U.hi[i] - U.lo[i]), U.lo[i], U.hi[i]);
    }
    mn->Minimize();
    MinResult r;
    r.par.assign(mn->X(), mn->X() + U.npar);
    r.phi = fcn(r.par.data());
    r.status = mn->Status();
    std::vector<double> sc(U.npar);   // the start, clamped to the limits as Minuit saw it
    for (int i = 0; i < U.npar; ++i) sc[i] = std::min(std::max(start[i], U.lo[i]), U.hi[i]);
    const double phis = fcn(sc.data());
    if (phis < r.phi) { r.par = sc; r.phi = phis; }   // never worse than the start
    return r;
}
// continuation in tau from one start; returns the final (tau = 1e-3) result
// The cap min(eps, 1) and the hinge make Phi only piecewise smooth (Migrad status 1/3 is common): every minimisation is followed by a
// Simplex -> Migrad polish; gPolished counts polishes that lowered Phi by > 0.01 (a local-minimum diagnostic, printed).
int gPolished = 0;
MinResult Polish(const Unit& U, MinResult r, double tau)
{
    for (int it = 0; it < 5; ++it) {   // to a fixed point (Phi change < 0.01), at most 5 rounds
        MinResult s = Minimise(U, r.par, tau, {}, "Simplex");
        s = Minimise(U, s.par, tau);
        if (!(s.phi < r.phi - 0.01)) { if (s.phi < r.phi) r = s; break; }
        ++gPolished; r = s;
    }
    return r;
}
MinResult Continuation(const Unit& U, const std::vector<double>& start)
{
    if (!U.m->constrained) return Polish(U, Minimise(U, start, 1.0), 1.0);
    MinResult r; std::vector<double> s = start;
    for (double tau : kTaus) { r = Minimise(U, s, tau); s = r.par; }
    return Polish(U, r, kTaus.back());
}
// Free and constrained fits of one unit. Free: per-class fits under the same chi2 (multi-start for split; for full from `st` = O's
// parameters and the extra starts). Constrained: tau continuation from (a) the free solution, (b) its PAVA-levelled version (per-class level
// scaled so the applied value at the first grid point >= 60 GeV is the isotonic projection of the free values), (c) split only: pooled
// (all classes = the 10-20 % class); best Phi kept, bstart = its start index.
void FitUnit(const Method& M, const Unit& U, const std::vector<double>& st, MinResult& fr, MinResult& best, int& bstart,
             const std::vector<std::vector<double>>& extra_free_starts = {})
{
    const bool full = M.kind == "full";
    Method Mfree = M; Mfree.constrained = false;
    Unit Uf = U; Uf.m = &Mfree;
    fr = MinResult();
    if (full) {
        fr = Continuation(Uf, st);
        for (const auto& s0 : extra_free_starts) { MinResult t = Continuation(Uf, s0); if (t.phi < fr.phi) fr = t; }
    } else {
        for (double P : {0.6, 0.8, 0.95})
            for (double b : {-0.2, 0.0, 0.2}) {
                std::vector<double> s0 = st;
                for (int c = 0; c < kNC; ++c) s0[c] = P;
                for (int k = kNC; k < U.npar; ++k) s0[k] = b;
                MinResult t = Continuation(Uf, s0);
                if (t.phi < fr.phi) fr = t;
            }
        for (const auto& s0 : extra_free_starts) { MinResult t = Continuation(Uf, s0); if (t.phi < fr.phi) fr = t; }
    }
    best = fr; bstart = 0;
    if (!M.constrained) return;
    best = MinResult();
    std::vector<std::vector<double>> starts = {fr.par};
    {
        double e[kNC][kNGrid]; U.GridVals(fr.par.data(), e);
        std::vector<double> v60;
        const int k60 = (int)(std::lower_bound(U.grid.begin(), U.grid.end(), 60. - 1e-9) - U.grid.begin());
        for (int c = 0; c < kNC; ++c) v60.push_back(e[c][std::min(k60, kNGrid - 1)]);
        const auto iso = Pava(v60);
        std::vector<double> s1 = fr.par;
        for (int c = 0; c < kNC; ++c) {
            const double sc = v60[c] > 0 ? iso[c] / v60[c] : 1.;
            const int iP = full ? kNDef * c : c;
            s1[iP] = std::min(std::max(s1[iP] * sc, U.lo[iP]), U.hi[iP]);
        }
        starts.push_back(s1);
    }
    if (!full) {
        std::vector<double> s2 = fr.par;
        for (int c = 0; c < kNC; ++c) s2[c] = fr.par[2];
        if (M.kind == "inv") for (int c = 0; c < kNC; ++c) s2[kNC + c] = fr.par[kNC + 2];
        starts.push_back(s2);
    }
    for (size_t k = 0; k < starts.size(); ++k) {
        MinResult t = Continuation(U, starts[k]);
        if (t.phi < best.phi) { best = t; bstart = (int)k; }
    }
}
}  // namespace PbPbIso

void fit_pbpb_mu4_ctr_isotonic(const std::string& sample, const std::string& only = "")
{
    using namespace PbPbIso;
    gROOT->SetBatch(kTRUE);
    const SampleSpec S = GetSample(sample);
    const auto hedges = HighPtEdges();
    const auto dedges = Mu4FineQEta::PtEdges(true);
    const auto win = PbPbSmooth::BlendWindow();
    const auto& qr = Mu4FineQEta::Ranges();
    const auto grid = Grid();
    const char* sg[2] = {"sign1", "sign2"};
    const char* chg[2] = {"muplus", "muminus"};
    const HForm& hinv = HForms().at(0);
    if (hinv.tag != "hi_invpt1") throw std::runtime_error("expected hi_invpt1 first in HForms");

    auto openR = [](const std::string& p) {
        TFile* f = TFile::Open(p.c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
        return f;
    };
    TFile* fL = openR(S.dir + "single_mu_effcy_pT_fit_" + Mu4FineQEta::DefaultFormName() + ".root");
    if (!Mu4FineQEta::IsStamped(fL) || std::string(G<TNamed>(fL, "sample")->GetTitle()) != sample) throw std::runtime_error("bad low-pT fit file");
    std::vector<TFile*> fin;
    for (int y : S.years)
        fin.push_back(openR(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y)));
    std::vector<DrCorrCtrBin> cb;
    for (int ib = 0; ib < kNC; ++ib) cb.push_back(GetDrCorrCtrBin(ib, 24));
    if (cb.front().lo != 0 || cb.back().hi != 80) throw std::runtime_error("centrality classes are not 0-5 ... 50-80");
    for (int ib = 1; ib < kNC; ++ib) if (cb[ib].lo != cb[ib - 1].hi) throw std::runtime_error("centrality classes not ordered central -> peripheral");
    auto sumH = [&](int ib, const std::string& sign, const std::string& trig) {
        TH2* h = nullptr;
        for (TFile* f : fin) {
            TH2* t = G<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sign + "_" + trig + "_sepr");
            if (!h) { h = (TH2*)t->Clone(Form("hi_%d_%s_%s", ib, sign.c_str(), trig.c_str())); h->SetDirectory(nullptr); }
            else if (!h->Add(t)) throw std::runtime_error("cannot add " + std::string(t->GetName()));
        }
        Mu4FineQEta::RequireAlignedQEta(h, "fit_pbpb_mu4_ctr_isotonic");
        return h;
    };
    TH2 *hn[2][kNC], *hd[2][kNC];
    for (int ic = 0; ic < 2; ++ic) for (int ib = 0; ib < kNC; ++ib) { hn[ic][ib] = sumH(ib, sg[ic], "2mu4"); hd[ic][ib] = sumH(ib, sg[ic], "mu4"); }

    for (const Method& M : Methods()) {
        if (!only.empty() && M.tag != only) continue;
        const bool full = M.kind == "full";
        const std::string fout_p = S.dir + "single_mu_effcy_pT_fit_iso_" + M.tag + ".root";
        const std::string sum_p = S.dir + "iso_" + M.tag + "_summary.txt";
        TFile fout(fout_p.c_str(), "RECREATE");
        if (fout.IsZombie()) throw std::runtime_error("cannot write " + fout_p);
        Mu4FineQEta::WriteStamp(&fout);
        TNamed("sample", sample.c_str()).Write();
        TNamed("iso_method", M.tag.c_str()).Write();
        TNamed("iso_kind", M.kind.c_str()).Write();
        TNamed("iso_delta", Form("%.10g", M.constrained ? M.delta : -1.)).Write();
        TNamed("iso_grid", Form("%g %g %d", kGridLo, kGridHi, kNGrid)).Write();
        if (!full) {
            TNamed("blend_window", Form("%.10g %.10g", win.first, win.second)).Write();
            TNamed("s_fit_min_pt", Form("%.10g", hedges.front())).Write();
        }
        FILE* sum = fopen(sum_p.c_str(), "w");
        if (!sum) throw std::runtime_error("cannot write " + sum_p);
        fprintf(sum, "# %s  iso method %s (kind %s, delta %s); Phi = sum chi2 + ordering penalty (tau 1e-3); grid %g-%g GeV x %d\n", sample.c_str(), M.tag.c_str(),
                M.kind.c_str(), M.constrained ? Form("%.2f", M.delta) : "none", kGridLo, kGridHi, kNGrid);
        fprintf(sum, "# charge qeta_lo qeta_hi  npts  chi2 chi2_free  pen  maxinv maxinv_free  status start\n");

        gPolished = 0;
        int nunit = 0, nbad = 0, nact = 0; double c2tot = 0, c2free_tot = 0; int nptot = 0;
        std::vector<double> vmax, vmaxfree, dchi;
        for (int ic = 0; ic < 2; ++ic)
            for (const auto& r : qr) {
                const std::string sfx = pairToSuffix(r);
                std::string fb[kNC];
                TF1* L[kNC];
                TGraphAsymmErrors* gfit[kNC];
                Unit U; U.m = &M; U.grid = grid;
                for (int c = 0; c < kNC; ++c) {
                    fb[c] = "pt2nd_vs_q_eta2nd" + cb[c].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                    L[c] = G<TF1>(fL, "f_" + fb[c]);
                    if (!Mu4FineQEta::IsDefaultForm(L[c])) throw std::runtime_error("low-pT fit is not the default form: " + fb[c]);
                    gfit[c] = Mu4FineQEta::MakeGraph(hn[ic][c], hd[ic][c], r, full ? dedges : hedges, "gF_" + fb[c]);
                    if (gfit[c]->GetN() < 1) throw std::runtime_error("no points: " + fb[c]);
                    U.pts[c] = ToPts(gfit[c]);
                }
                // parameters, limits, free starts
                std::vector<double> st;
                if (full) {
                    U.p0 = L[0]->GetXmin();
                    if (std::fabs(U.p0 - Mu4FineQEta::kDataFitMinPt) > 1e-9) throw std::runtime_error("unexpected low-pT fit edge");
                    U.npar = kNDef * kNC;
                    for (int c = 0; c < kNC; ++c) {
                        if (std::fabs(L[c]->GetXmin() - U.p0) > 1e-9) throw std::runtime_error("pivot differs between classes");
                        for (int i = 0; i < kNDef; ++i) {
                            double a, b; L[c]->GetParLimits(i, a, b);
                            U.lo.push_back(a); U.hi.push_back(b); st.push_back(L[c]->GetParameter(i));
                        }
                        // DefEval reproduces the TF1
                        for (double x : {4.3, 7., 20., 60.})
                            if (std::fabs(DefEval(L[c]->GetParameters(), x, U.p0) - L[c]->Eval(x)) > 1e-9) throw std::runtime_error("DefEval mismatch " + fb[c]);
                    }
                } else {
                    for (int c = 0; c < kNC; ++c) {
                        std::vector<double> lg;
                        for (double x : grid) lg.push_back(L[c]->Eval(x));
                        U.Lgrid[c] = lg;
                    }
                    for (double x : grid) U.tgrid.push_back(Smoothstep(x, win.first, win.second));
                    const int nb = M.kind == "inv" ? kNC : M.kind == "sb" ? 1 : 0;
                    U.npar = kNC + nb;
                    for (int c = 0; c < kNC; ++c) { U.lo.push_back(0.3); U.hi.push_back(1.2); st.push_back(0.9); }
                    for (int k = 0; k < nb; ++k) { U.lo.push_back(-1.0); U.hi.push_back(1.0); st.push_back(0.0); }
                }
                // (1) free + (2) constrained fits of the unit (FitUnit)
                MinResult fr, best; int bstart = 0;
                FitUnit(M, U, st, fr, best, bstart);
                Method Mfree = M; Mfree.constrained = false;   // chi2 of the free solution below
                Unit Uf = U; Uf.m = &Mfree;
                ++nunit;
                if (best.status != 0) ++nbad;
                const double c2 = U.Chi2Sum(best.par.data()), c2f = Uf.Chi2Sum(fr.par.data()), pen = U.Penalty(best.par.data(), kTaus.back());
                const double vb = U.MaxViolation(best.par.data()), vf = U.MaxViolation(fr.par.data());
                if (M.constrained && vf > M.delta) ++nact;
                vmax.push_back(vb); vmaxfree.push_back(vf); dchi.push_back(c2 - c2f);
                c2tot += c2; c2free_tot += c2f;
                int npu = 0;
                for (int c = 0; c < kNC; ++c) npu += (int)U.pts[c].x.size();
                nptot += npu;
                fprintf(sum, "%s %5.2f %5.2f  %3d  %8.3f %8.3f  %8.4f  %+.4f %+.4f  %d %d\n", chg[ic], r.first, r.second, npu, c2, c2f, pen, vb, vf, best.status, bstart);

                // TF1s as applied
                fout.cd();
                for (int c = 0; c < kNC; ++c) {
                    TF1* f = nullptr;
                    const double* p = best.par.data();
                    TGraphAsymmErrors* gfirst;
                    if (full) {
                        f = Mu4FineQEta::MakeDefaultTF1("f_" + fb[c], U.p0, Mu4FineQEta::kFitMaxPt);
                        f->SetParameters(p + kNDef * c);
                        gfirst = gfit[c];                                   // fitted on these points: they define the first applied point
                    } else {
                        const int nL = L[c]->GetNpar();
                        f = new TF1(("f_" + fb[c]).c_str(), PbPbSmooth::Formula(L[c], hinv, nL + hinv.npar).c_str(), L[c]->GetXmin(), L[c]->GetXmax());
                        for (int i = 0; i < nL; ++i) f->SetParameter(i, L[c]->GetParameter(i));
                        const double b = M.kind == "inv" ? p[kNC + c] : M.kind == "sb" ? p[kNC] : 0.0;
                        f->SetParameter(nL, p[c]); f->SetParameter(nL + 1, b); f->SetParameter(nL + 2, 1.0);
                        gfirst = (TGraphAsymmErrors*)G<TGraphAsymmErrors>(fL, "g_" + fb[c])->Clone(("g_" + fb[c]).c_str());   // as B
                    }
                    // the TF1 reproduces the internal model
                    for (double x : {5., 9., 11., 20., 45.}) {
                        const double mod = full ? U.Model(p, c, x) : U.Model(p, c, x, L[c]->Eval(x), Smoothstep(x, win.first, win.second));
                        if (!(std::fabs(f->Eval(x) - mod) <= 1e-9)) throw std::runtime_error(Form("TF1 != model at %g: ", x) + fb[c]);
                    }
                    if (full) { auto* g = (TGraphAsymmErrors*)gfit[c]->Clone(("g_" + fb[c]).c_str()); g->Write(); }
                    else gfirst->Write();
                    gfit[c]->Write();
                    f->Write();
                }
            }
        fclose(sum);
        fout.Close();
        auto q3 = [](const std::vector<double>& v) { return Form("%+.3f / %+.3f / %+.3f", Quant(v, 0.5), Quant(v, 0.9), Quant(v, 1.0)); };
        std::cout << "[iso] " << sample << " " << M.tag << ": units " << nunit << " (Migrad status != 0: " << nbad << ", polishes that lowered Phi: " << gPolished << "), chi2 " << Form("%.1f", c2tot)
                  << " vs free " << Form("%.1f", c2free_tot) << " (" << nptot << " pts)" << (M.constrained ? Form(", constraint active in %d units", nact) : "") << "\n"
                  << "  max inversion (e_i - e_j, i central)  median/90%/max: " << q3(vmax) << "   free: " << q3(vmaxfree) << "\n"
                  << "  dchi2 vs free per unit                median/90%/max: " << q3(dchi) << "\n  -> " << fout_p << std::endl;
    }
}
