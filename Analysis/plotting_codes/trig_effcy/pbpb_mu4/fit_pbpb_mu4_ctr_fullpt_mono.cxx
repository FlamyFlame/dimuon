// =================================================================================================
// fit_pbpb_mu4_ctr_fullpt_mono.cxx -- Pb+Pb single-muon mu4 efficiency: ONE full-pT-range JOINT fit of the 6 fine centrality classes of
// a (sample, charge, 0.1 q*eta) unit, approximate monotonic centrality ordering imposed over the FULL pT range, with a turn-on form whose
// high-pT part asymptotes to a constant.
// Tracking doc + AUTHORITATIVE Physics Procedure: docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md.
//
//   Phi = sum_c chi2_c(eps_c) + sum_{i<j} sum_{p in G} [ max(0, e_i(p) - e_j(p) - delta) / tau ]^2
//   eps_c = A / [1 + exp((x0 - pT)/w)] * S_c(pT);  e = min(eps, 1) (as applied);  i < j: i more central (0-5 % first)
//   G = 0.05 GeV steps over [4.5, 8] GeV (steep turn-on) + kNGLog log points over (8, 80] GeV (4.5 = analysis single-muon threshold);
//   e = the APPLIED curve on G: min(eps(clamp(x, max(4, first point), 60)), 1) (review it.1: no penalty on unapplied extrapolation);  tau 1e-2 -> 3e-3 -> 1e-3 (PbPbIso::kTaus)
//   S forms (doc §3):  U  1 + b [pT/(pT+c)]^a          H  1 + b pT^n/(pT^n + c^n)
//                      E  1 + b [1 - exp(-(pT-4)/l)]    D  1 + b u + d u^2, u = exp(-(pT-4)/l)  (= Mu4FineQEta default form)
//   "_sh" variants: the S shape parameters (all but b) common to the 6 classes; b, A, x0, w per class.
// Points: data = per-class T&P points in Mu4FineQEta::PtEdges(data) from the aligned `_qeta_fid_unrebinned_q_eta` hists (as the
//         isotonic `full` method); mc = the production per-class graphs g_mc_pt_vs_q_eta_<charge>_<q*eta> of the overlay FULL fits
//         (FitMCSinglesEffcy; forward exclusion already applied).
// Outputs: <dir>/single_mu_effcy_pT_fit_iso_<tag>.root (g_/gF_/f_<fine base>, iso_* TNamed as the isotonic files) + iso_<tag>_summary.txt
//          data: <sample dir> (trig_eff_fit_form_study_0p1_q_eta/);  mc: <overlay>/mc_trig_eff/singles_fits/fullpt_mono/
// Usage:   root -l -b -q 'fit_pbpb_mu4_ctr_fullpt_mono.cxx+("data24", "fp_U_c10_d03")'     (tag list: MMethods())
// =================================================================================================
#include "fit_pbpb_mu4_ctr_isotonic.cxx"   // PbPbIso: Pts, ToPts, Chi2, Pava, kTaus; PbPbStitch: GetSample, G, Quant, kDA

namespace PbPbMono {
using namespace PbPbIso;

const double kP0 = 4.0;                      // pivot of E/D (= Mu4FineQEta::kDataFitMinPt = MCStep1MinPt(overlay))
const double kGLo = 4.5, kGHi = 80.0;        // ordering grid (doc §2, D1)
const double kGStepLow = 0.05, kGSplit = 8.0;   // dense turn-on part (a 24/48-point log grid left inversions > 3.5 % between points, doc R)
const int kNGLog = 30;                           // log points in (8, 80] GeV
std::vector<double> MakeGrid()
{
    std::vector<double> g;
    for (int i = 0; kGLo + i * kGStepLow < kGSplit - 1e-9; ++i) g.push_back(kGLo + i * kGStepLow);
    for (int i = 0; i < kNGLog; ++i) g.push_back(kGSplit * std::pow(kGHi / kGSplit, i / double(kNGLog - 1)));
    return g;
}
const std::string kMCDir = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/mc_trig_eff/singles_fits/";

struct SForm {
    std::string tag;                 // U | H | E | D
    int ns;                          // S parameters (first = b)
    std::vector<std::string> names;  // S parameter names
};
const SForm& GetForm(const std::string& t)
{
    static const std::vector<SForm> v = {{"U", 3, {"b", "a", "c"}}, {"H", 3, {"b", "n", "c"}}, {"E", 2, {"b", "l"}}, {"D", 3, {"b", "d", "l"}},
                                          {"KE", 2, {"b", "l"}}, {"KD", 3, {"b", "d", "l"}}, {"R", 3, {"b", "d", "c"}}};
    for (const auto& f : v) if (f.tag == t) return f;
    throw std::runtime_error("unknown form " + t);
}
struct MMethod {
    std::string tag, form;
    double slo, shi;      // limits of the scale (c or lambda)
    double shape_lo, shape_hi;   // limits of a / n (U, H); unused for E/D
    double delta; bool constrained; bool shared;
    double whi = 10.0;   // Fermi width upper limit (default-form limit 10 GeV)
};
const std::vector<MMethod>& MMethods()
{
    static std::vector<MMethod> v;
    if (!v.empty()) return v;
    auto add = [&](const std::string& t, const std::string& f, double slo, double shi, double alo, double ahi, bool sh, double whi = 10.0) {
        v.push_back({t + "_free", f, slo, shi, alo, ahi, 0.00, false, sh, whi});
        v.push_back({t + "_d03", f, slo, shi, alo, ahi, 0.03, true, sh, whi});
        v.push_back({t + "_d00", f, slo, shi, alo, ahi, 0.00, true, sh, whi});
    };
    // bound scan (doc §3): U c upper bound; U with the USER's c > 10; H c upper bound; E lambda upper bound; D = the default form
    for (double c : {3., 5., 10., 20., 40.}) add(Form("fp_U_c%g", c), "U", 0.1, c, 0.2, 5.0, false);
    add("fp_U_cgt10", "U", 10.0, 60.0, 0.2, 5.0, false);
    for (double c : {5., 10., 20., 40.}) add(Form("fp_H_c%g", c), "H", 1.0, c, 1.0, 8.0, false);
    for (double l : {3., 5., 10., 15.}) add(Form("fp_E_l%g", l), "E", 0.2, l, 0, 0, false);
    for (double l : {3., 5., 8., 15.}) add(Form("fp_D_l%g", l), "D", 0.2, l, 0, 0, false);
    for (double l : {3., 5., 8., 15.}) add(Form("fp_KE_l%g", l), "KE", 0.2, l, 0, 0, false);
    for (double l : {3., 5., 8., 15.}) add(Form("fp_KD_l%g", l), "KD", 0.2, l, 0, 0, false);
    for (double c : {1., 2., 5., 10.}) add(Form("fp_R_c%g", c), "R", 0.05, c, 0, 0, false);
    // Fermi width bound (a wide Fermi = a slow rise up to 60 GeV)
    for (double l : {5., 8., 15.}) for (double w : {1., 2.}) add(Form("fp_D_l%g_w%g", l, w), "D", 0.2, l, 0, 0, false, w);
    for (double c : {5., 10., 20.}) add(Form("fp_U_c%g_sh", c), "U", 0.1, c, 0.2, 5.0, true);
    for (double c : {10., 20.}) add(Form("fp_H_c%g_sh", c), "H", 1.0, c, 1.0, 8.0, true);
    return v;
}
const MMethod& GetMethod(const std::string& t)
{
    for (const auto& m : MMethods()) if (m.tag == t) return m;
    throw std::runtime_error("unknown method " + t);
}

// S(x) of one class from its S parameters s[0..ns-1]
inline double SEval(const std::string& f0, const double* s, double x)
{
    const std::string f = (f0[0] == 'K') ? f0.substr(1) : f0;   // K* = curvature turn-on, same S
    if (f == "U") return 1.0 + s[0] * std::pow(x / (x + s[2]), s[1]);
    if (f == "H") { const double r = std::pow(x / s[2], s[1]); return 1.0 + s[0] * r / (1.0 + r); }
    if (f == "E") return 1.0 + s[0] * (1.0 - std::exp(-(x - kP0) / s[1]));
    const double u = f == "R" ? s[2] / (x - kP0 + s[2]) : std::exp(-(x - kP0) / s[2]);   // R: rational variable, 1/pT tail
    return 1.0 + s[0] * u + s[1] * u * u;
}
// turn-on: Fermi in pT (default)  A / [1 + exp((x0 - pT)/w)];  K* forms: Fermi in CURVATURE 1/pT,  A / [1 + exp((x0/pT - 1) x0/w)]
// (same x0 = 50 % point and slope at x0; the tail toward high pT approaches A/(1 + exp(-x0/w)) as 1/pT: the resolution-smeared
// curvature threshold, doc §3)
inline double TurnOn(const std::string& f, const double* q, double x)
{
    if (f[0] == 'K') return q[0] / (1.0 + std::exp((q[1] / x - 1.0) * q[1] / q[2]));
    return q[0] / (1.0 + std::exp((q[1] - x) / q[2]));
}
// TFormula of one class; parameters [0..2] Fermi, [3..] S
std::string Formula(const std::string& f0)
{
    const bool K = f0[0] == 'K';
    const std::string f = K ? f0.substr(1) : f0;
    const std::string F = K ? "[0]/(1.0+TMath::Exp(([1]/x-1.0)*[1]/[2]))" : "[0]/(1.0+TMath::Exp(([1]-x)/[2]))";
    if (f == "U") return F + "*(1.0+[3]*TMath::Power(x/(x+[5]),[4]))";
    if (f == "H") return F + "*(1.0+[3]*TMath::Power(x/[5],[4])/(1.0+TMath::Power(x/[5],[4])))";
    const std::string u = f == "R" ? Form("([5]/(x-%g+[5]))", kP0) : Form("TMath::Exp(-(x-%g)/[%d])", kP0, f == "E" ? 4 : 5);
    if (f == "E") return F + "*(1.0+[3]*(1.0-" + u + "))";
    return F + "*(1.0+[3]*" + u + "+[4]*" + u + "*" + u + ")";
}

// joint problem of one unit: global parameter vector, idx[c][k] = position of class c's k-th parameter (k < 3 Fermi, then S)
struct MUnit {
    const MMethod* m; const SForm* fm;
    int npc = 0, npar = 0;
    std::vector<int> idx[kNC];
    std::vector<double> lo, hi;
    Pts pts[kNC];
    double xfirst[kNC] = {0, 0, 0, 0, 0, 0};   // first measured point per class (applied curve held below it)
    std::vector<double> grid;
    double Applied(const double* p, int c, double x) const
    {
        return std::min(Eval(p, c, std::min(std::max(x, std::max(kP0, xfirst[c])), Mu4FineQEta::kFitMaxPt)), 1.0);
    }
    double Eval(const double* p, int c, double x) const
    {
        double q[8];
        for (int k = 0; k < npc; ++k) q[k] = p[idx[c][k]];
        return TurnOn(fm->tag, q, x) * SEval(fm->tag, q + 3, x);
    }
    double Chi2Class(const double* p, int c) const { return Chi2(pts[c], [&](double x) { return Eval(p, c, x); }); }
    double Chi2Sum(const double* p) const { double s = 0; for (int c = 0; c < kNC; ++c) s += Chi2Class(p, c); return s; }
    void GridVals(const double* p, std::vector<std::vector<double>>& e) const
    {
        e.assign(kNC, std::vector<double>(grid.size()));
        for (int c = 0; c < kNC; ++c) for (size_t k = 0; k < grid.size(); ++k) e[c][k] = Applied(p, c, grid[k]);
    }
    double MaxViolation(const double* p) const
    {
        std::vector<std::vector<double>> e; GridVals(p, e);
        double v = -1e9;
        for (int i = 0; i < kNC; ++i) for (int j = i + 1; j < kNC; ++j) for (size_t k = 0; k < grid.size(); ++k) v = std::max(v, e[i][k] - e[j][k]);
        return v;
    }
    double Penalty(const double* p, double tau) const
    {
        if (!m->constrained) return 0.;
        std::vector<std::vector<double>> e; GridVals(p, e);
        double pen = 0;
        for (int i = 0; i < kNC; ++i) for (int j = i + 1; j < kNC; ++j) for (size_t k = 0; k < grid.size(); ++k) {
            const double d = e[i][k] - e[j][k] - m->delta;
            if (d > 0) pen += (d / tau) * (d / tau);
        }
        return pen;
    }
};
// per-class limits: Fermi as Mu4FineQEta::MakeDefaultTF1; b [-1, 1]; shape / scale from the method
void ClassLimits(const MMethod& M, std::vector<double>& lo, std::vector<double>& hi)
{
    lo = {0.3, 0.0, 0.2, -1.0}; hi = {1.2, 10.0, M.whi, 1.0};
    if (M.form == "U" || M.form == "H") { lo.push_back(M.shape_lo); hi.push_back(M.shape_hi); lo.push_back(M.slo); hi.push_back(M.shi); }
    else if (M.form == "E" || M.form == "KE") { lo.push_back(M.slo); hi.push_back(M.shi); }
    else { lo.push_back(-1.0); hi.push_back(1.0); lo.push_back(M.slo); hi.push_back(M.shi); }
}
void BuildIndex(const MMethod& M, MUnit& U)
{
    const SForm& fm = GetForm(M.form);
    U.m = &M; U.fm = &fm; U.npc = 3 + fm.ns;
    std::vector<double> lo, hi; ClassLimits(M, lo, hi);
    U.lo.clear(); U.hi.clear();
    int n = 0;
    // per-class parameters: Fermi + b (+ the shape parameters unless shared)
    const int nper = M.shared ? 4 : U.npc;
    for (int c = 0; c < kNC; ++c) {
        U.idx[c].assign(U.npc, -1);
        for (int k = 0; k < nper; ++k) { U.idx[c][k] = n++; U.lo.push_back(lo[k]); U.hi.push_back(hi[k]); }
    }
    if (M.shared) for (int k = 4; k < U.npc; ++k) { for (int c = 0; c < kNC; ++c) U.idx[c][k] = n; U.lo.push_back(lo[k]); U.hi.push_back(hi[k]); ++n; }
    U.npar = n;
}

struct MinRes { std::vector<double> par; double phi = 1e300; int status = -1; };
template <class Fcn>
MinRes Minimise(Fcn fcn, int npar, const std::vector<double>& lo, const std::vector<double>& hi, const std::vector<double>& start, const char* algo = "Migrad")
{
    ROOT::Math::Functor F(fcn, npar);
    std::unique_ptr<ROOT::Math::Minimizer> mn(ROOT::Math::Factory::CreateMinimizer("Minuit2", algo));
    mn->SetPrintLevel(-1); mn->SetMaxFunctionCalls(200000); mn->SetTolerance(1e-3); mn->SetStrategy(1);
    mn->SetFunction(F);
    std::vector<double> sc(npar);
    for (int i = 0; i < npar; ++i) {
        sc[i] = std::min(std::max(start[i], lo[i]), hi[i]);
        mn->SetLimitedVariable(i, Form("p%d", i), sc[i], 0.01 * std::max(0.05, hi[i] - lo[i]), lo[i], hi[i]);
    }
    mn->Minimize();
    MinRes r; r.par.assign(mn->X(), mn->X() + npar); r.phi = fcn(r.par.data()); r.status = mn->Status();
    const double ps = fcn(sc.data());
    if (ps < r.phi) { r.par = sc; r.phi = ps; }
    return r;
}
template <class Fcn>
MinRes Polish(Fcn fcn, int npar, const std::vector<double>& lo, const std::vector<double>& hi, MinRes r)
{
    for (int it = 0; it < 5; ++it) {
        MinRes s = Minimise(fcn, npar, lo, hi, r.par, "Simplex");
        s = Minimise(fcn, npar, lo, hi, s.par);
        if (!(s.phi < r.phi - 0.01)) { if (s.phi < r.phi) r = s; break; }
        r = s;
    }
    return r;
}
MinRes Joint(const MUnit& U, const std::vector<double>& start)
{
    if (!U.m->constrained) {
        auto f = [&](const double* p) { return U.Chi2Sum(p); };
        return Polish(f, U.npar, U.lo, U.hi, Minimise(f, U.npar, U.lo, U.hi, start));
    }
    MinRes r; std::vector<double> s = start;
    for (double tau : kTaus) { auto f = [&](const double* p) { return U.Chi2Sum(p) + U.Penalty(p, tau); }; r = Minimise(f, U.npar, U.lo, U.hi, s); s = r.par; }
    auto f = [&](const double* p) { return U.Chi2Sum(p) + U.Penalty(p, kTaus.back()); };
    return Polish(f, U.npar, U.lo, U.hi, r);
}
// per-class free fit (multi-start) -> class parameter vector (npc)
std::vector<double> FitClass(const MMethod& M, const MUnit& U, int c, const std::vector<double>& fermi_start)
{
    std::vector<double> lo, hi; ClassLimits(M, lo, hi);
    const int n = U.npc;
    auto f = [&](const double* q) {
        return Chi2(U.pts[c], [&](double x) { return TurnOn(M.form, q, x) * SEval(M.form, q + 3, x); });
    };
    std::vector<std::vector<double>> fs = {fermi_start, {0.8, 4.0, 0.5}, {0.9, 3.0, 1.0}};
    std::vector<double> scales = {lo.back() + 0.25 * (hi.back() - lo.back()), lo.back() + 0.75 * (hi.back() - lo.back())};
    std::vector<double> shapes = (M.form == "U" || M.form == "H") ? std::vector<double>{M.form == "U" ? 1.0 : 2.0, 3.0} : std::vector<double>{0.0};
    MinRes best;
    for (const auto& F0 : fs)
        for (double b : {-0.3, 0.0, 0.3})
            for (double sh : shapes)
                for (double sc : scales) {
                    std::vector<double> s = F0;
                    s.push_back(b);
                    if (M.form == "U" || M.form == "H") { s.push_back(sh); s.push_back(sc); }
                    else if (M.form == "E" || M.form == "KE") s.push_back(sc);
                    else { s.push_back(0.0); s.push_back(sc); }
                    MinRes r = Minimise(f, n, lo, hi, s);
                    if (r.phi < best.phi) best = r;
                }
    return Polish(f, n, lo, hi, best).par;
}
// assemble a global start from per-class vectors (shared parameters: median over classes)
std::vector<double> Assemble(const MUnit& U, const std::vector<std::vector<double>>& pc)
{
    std::vector<double> p(U.npar, 0.0);
    std::vector<std::vector<double>> sh(U.npar);
    for (int c = 0; c < kNC; ++c) for (int k = 0; k < U.npc; ++k) sh[U.idx[c][k]].push_back(pc[c][k]);
    for (int i = 0; i < U.npar; ++i) { auto v = sh[i]; std::sort(v.begin(), v.end()); p[i] = v[v.size() / 2]; }
    return p;
}
void MFitUnit(const MMethod& M, const MUnit& U, const std::vector<std::vector<double>>& fermi0, MinRes& fr, MinRes& best, int& bstart)
{
    MMethod Mf = M; Mf.constrained = false;
    MUnit Uf = U; Uf.m = &Mf;
    std::vector<std::vector<double>> pc;
    for (int c = 0; c < kNC; ++c) pc.push_back(FitClass(M, U, c, fermi0[c]));
    fr = Joint(Uf, Assemble(U, pc));   // = the per-class fits for non-shared methods (joint chi2 separable)
    best = fr; bstart = 0;
    if (!M.constrained) return;
    // starts: free; PAVA-levelled (A_c scaled so the class values at 30 GeV are the isotonic projection); pooled (all = 10-20 %)
    std::vector<std::vector<double>> starts = {fr.par};
    {
        std::vector<double> v; for (int c = 0; c < kNC; ++c) v.push_back(std::min(U.Eval(fr.par.data(), c, 30.0), 1.0));
        const auto iso = Pava(v);
        std::vector<double> s = fr.par;
        for (int c = 0; c < kNC; ++c) { const int i = U.idx[c][0]; s[i] = std::min(std::max(s[i] * (v[c] > 0 ? iso[c] / v[c] : 1.), U.lo[i]), U.hi[i]); }
        starts.push_back(s);
    }
    {
        std::vector<double> s = fr.par;
        for (int c = 0; c < kNC; ++c) for (int k = 0; k < U.npc; ++k) s[U.idx[c][k]] = fr.par[U.idx[2][k]];
        starts.push_back(s);
    }
    best = MinRes();
    for (size_t k = 0; k < starts.size(); ++k) { MinRes t = Joint(U, starts[k]); if (t.phi < best.phi) { best = t; bstart = (int)k; } }
}
}  // namespace PbPbMono

void fit_pbpb_mu4_ctr_fullpt_mono(const std::string& sample, const std::string& tag)
{
    using namespace PbPbMono;
    gROOT->SetBatch(kTRUE);
    const MMethod& M = GetMethod(tag);
    const bool mc = sample == "mc";
    const auto dedges = Mu4FineQEta::PtEdges(true);
    const auto& qr = Mu4FineQEta::Ranges();
    const std::vector<double> grid = MakeGrid();
    const char* sg[2] = {"sign1", "sign2"};
    const char* chg[2] = {"muplus", "muminus"};
    std::vector<DrCorrCtrBin> cb;
    for (int ib = 0; ib < kNC; ++ib) cb.push_back(GetDrCorrCtrBin(ib, 24));
    if (cb.front().lo != 0 || cb.back().hi != 80) throw std::runtime_error("centrality classes are not 0-5 ... 50-80");
    for (int ib = 1; ib < kNC; ++ib) if (cb[ib].lo != cb[ib - 1].hi) throw std::runtime_error("centrality classes not ordered central -> peripheral");
    auto openR = [](const std::string& p) {
        TFile* f = TFile::Open(p.c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
        return f;
    };

    // inputs: O fits (Fermi starts) + points
    std::string odir;
    TFile* fL = nullptr; std::vector<TFile*> fmc;
    TH2 *hn[2][kNC], *hd[2][kNC];
    if (mc) {
        DrCorrRequireNoMu4Variant("fit_pbpb_mu4_ctr_fullpt_mono (MC)");   // inputs = the production singles; output path is fixed
        odir = kMCDir + "fullpt_mono/";
        gSystem->mkdir(odir.c_str(), kTRUE);
        for (int c = 0; c < kNC; ++c) {
            fmc.push_back(openR(DrCorrSinglesFitFile(GetDrCorrSample("overlay", true, 24, c), true)));   // FitMCSinglesEffcy production, Tight
            MCTrigEffBinning::CheckStamp(fmc.back(), "fit_pbpb_mu4_ctr_fullpt_mono (MC)");
            if (!Mu4FineQEta::IsStamped(fmc.back())) throw std::runtime_error("MC fit file not Mu4FineQEta-stamped");
        }
    } else {
        const SampleSpec S = GetSample(sample);
        odir = S.dir;
        fL = openR(S.dir + "single_mu_effcy_pT_fit_" + Mu4FineQEta::DefaultFormName() + ".root");
        if (!Mu4FineQEta::IsStamped(fL) || std::string(G<TNamed>(fL, "sample")->GetTitle()) != sample) throw std::runtime_error("bad O fit file");
        std::vector<TFile*> fin;
        for (int y : S.years) fin.push_back(openR(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y)));
        auto sumH = [&](int ib, const std::string& sign, const std::string& trig) {
            TH2* h = nullptr;
            for (TFile* f : fin) {
                TH2* t = G<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sign + "_" + trig + "_sepr");
                if (!h) { h = (TH2*)t->Clone(Form("hm_%d_%s_%s", ib, sign.c_str(), trig.c_str())); h->SetDirectory(nullptr); }
                else if (!h->Add(t)) throw std::runtime_error("cannot add " + std::string(t->GetName()));
            }
            Mu4FineQEta::RequireAlignedQEta(h, "fit_pbpb_mu4_ctr_fullpt_mono");
            return h;
        };
        for (int ic = 0; ic < 2; ++ic) for (int ib = 0; ib < kNC; ++ib) { hn[ic][ib] = sumH(ib, sg[ic], "2mu4"); hd[ic][ib] = sumH(ib, sg[ic], "mu4"); }
    }

    const std::string fout_p = odir + "single_mu_effcy_pT_fit_iso_" + M.tag + ".root";
    const std::string sum_p = odir + "iso_" + M.tag + "_summary.txt";
    TFile fout(fout_p.c_str(), "RECREATE");
    if (fout.IsZombie()) throw std::runtime_error("cannot write " + fout_p);
    Mu4FineQEta::WriteStamp(&fout);
    TNamed("sample", sample.c_str()).Write();
    TNamed("iso_method", M.tag.c_str()).Write();
    TNamed("iso_kind", ("fullpt_" + M.form + (M.shared ? "_sh" : "")).c_str()).Write();
    TNamed("iso_delta", Form("%.10g", M.constrained ? M.delta : -1.)).Write();
    TNamed("iso_grid", Form("%g %g %d dense%gto%g_log%d", kGLo, kGHi, (int)grid.size(), kGStepLow, kGSplit, kNGLog)).Write();
    TNamed("iso_scale_limits", Form("%g %g", M.slo, M.shi)).Write();
    TNamed("iso_shape_limits", Form("%g %g", M.shape_lo, M.shape_hi)).Write();
    TNamed("iso_formula", Formula(M.form).c_str()).Write();
    TNamed("iso_width_max", Form("%g", M.whi)).Write();
    FILE* sum = fopen(sum_p.c_str(), "w");
    if (!sum) throw std::runtime_error("cannot write " + sum_p);
    fprintf(sum, "# %s  %s (form %s%s, scale [%g, %g], delta %s); grid %g-%g GeV x %d\n", sample.c_str(), M.tag.c_str(), M.form.c_str(), M.shared ? " shared shape" : "",
            M.slo, M.shi, M.constrained ? Form("%.2f", M.delta) : "none", kGLo, kGHi, (int)grid.size());
    fprintf(sum, "# charge qeta_lo qeta_hi  npts  chi2 chi2_free  pen  maxinv maxinv_free  status start\n");

    int nunit = 0, nact = 0, nptot = 0; double c2tot = 0, c2free = 0;
    std::vector<double> vmax, vmaxf, dchi;
    for (int ic = 0; ic < 2; ++ic)
        for (const auto& r : qr) {
            const std::string sfx = pairToSuffix(r);
            std::string fb[kNC];
            TGraphAsymmErrors* gfit[kNC];
            std::vector<std::vector<double>> fermi0;
            MUnit U; U.grid = grid;
            BuildIndex(M, U);
            for (int c = 0; c < kNC; ++c) {
                fb[c] = "pt2nd_vs_q_eta2nd" + cb[c].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                TF1* L;
                if (mc) {
                    const std::string mb = std::string("mc_pt_vs_q_eta_") + chg[ic] + "_" + sfx;
                    L = G<TF1>(fmc[c], "f_" + mb);
                    gfit[c] = (TGraphAsymmErrors*)G<TGraphAsymmErrors>(fmc[c], "g_" + mb)->Clone(("gF_" + fb[c]).c_str());
                } else {
                    L = G<TF1>(fL, "f_" + fb[c]);
                    gfit[c] = Mu4FineQEta::MakeGraph(hn[ic][c], hd[ic][c], r, dedges, "gF_" + fb[c]);
                }
                if (!Mu4FineQEta::IsDefaultForm(L)) throw std::runtime_error("O fit is not the default form: " + fb[c]);
                if (std::fabs(L->GetXmin() - kP0) > 1e-9) throw std::runtime_error("O fit low edge != 4 GeV: " + fb[c]);
                if (gfit[c]->GetN() < 1) throw std::runtime_error("no points: " + fb[c]);
                U.pts[c] = ToPts(gfit[c]);
                U.xfirst[c] = gfit[c]->GetX()[0];   // = the g_ graph written below (Split::AppliedFit / FitEvalMin)
                fermi0.push_back({L->GetParameter(0), L->GetParameter(1), L->GetParameter(2)});
            }
            MinRes fr, best; int bstart = 0;
            MFitUnit(M, U, fermi0, fr, best, bstart);
            MMethod Mf = M; Mf.constrained = false;
            MUnit Uf = U; Uf.m = &Mf;
            const double c2 = U.Chi2Sum(best.par.data()), c2f = Uf.Chi2Sum(fr.par.data()), pen = U.Penalty(best.par.data(), kTaus.back());
            const double vb = U.MaxViolation(best.par.data()), vf = U.MaxViolation(fr.par.data());
            ++nunit; if (M.constrained && vf > M.delta) ++nact;
            vmax.push_back(vb); vmaxf.push_back(vf); dchi.push_back(c2 - c2f);
            c2tot += c2; c2free += c2f;
            int npu = 0; for (int c = 0; c < kNC; ++c) npu += (int)U.pts[c].x.size();
            nptot += npu;
            fprintf(sum, "%s %5.2f %5.2f  %3d  %8.3f %8.3f  %8.4f  %+.4f %+.4f  %d %d\n", chg[ic], r.first, r.second, npu, c2, c2f, pen, vb, vf, best.status, bstart);
            fout.cd();
            for (int c = 0; c < kNC; ++c) {
                auto* f = new TF1(("f_" + fb[c]).c_str(), Formula(M.form).c_str(), kP0, Mu4FineQEta::kFitMaxPt);
                for (int k = 0; k < U.npc; ++k) f->SetParameter(k, best.par[U.idx[c][k]]);
                for (double x : {4.5, 7., 11., 20., 45., 60.})
                    if (!(std::fabs(f->Eval(x) - U.Eval(best.par.data(), c, x)) <= 1e-9)) throw std::runtime_error(Form("TF1 != model at %g: ", x) + fb[c]);
                auto* g = (TGraphAsymmErrors*)gfit[c]->Clone(("g_" + fb[c]).c_str());
                g->Write(); gfit[c]->Write(); f->Write();
            }
        }
    fclose(sum);
    fout.Close();
    auto q3 = [](const std::vector<double>& v) { return Form("%+.3f / %+.3f / %+.3f", Quant(v, 0.5), Quant(v, 0.9), Quant(v, 1.0)); };
    std::cout << "[mono] " << sample << " " << M.tag << ": units " << nunit << ", chi2 " << Form("%.1f", c2tot) << " vs free " << Form("%.1f", c2free) << " (" << nptot << " pts)"
              << (M.constrained ? Form(", constraint active in %d units", nact) : "") << "\n"
              << "  max inversion median/90%/max: " << q3(vmax) << "   free: " << q3(vmaxf) << "\n"
              << "  dchi2 vs free per unit median/90%/max: " << q3(dchi) << "\n  -> " << fout_p << std::endl;
}
