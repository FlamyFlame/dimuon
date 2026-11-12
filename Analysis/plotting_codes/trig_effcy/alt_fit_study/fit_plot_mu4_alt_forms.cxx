// =================================================================================================
// fit_plot_mu4_alt_forms.cxx -- ALTERNATIVE turn-on forms for the pp24 single-muon mu4 efficiency
// (doc mu4_fine_q_eta_no_dr_scale.md D22/D27/D30/D32/D34/D38), data + MC, split PNGs only (D38):
//
//   fermi_linlog (D27): eps = P / [1 + exp((x0 - pT)/w)] * [1 + c L]   -- the Fermi turn-on with a log-linear plateau
//            term; Fermi limits as D21 (P [0.3,1.2], x0 [0,10], w [0.01,10]), c in [-0.3, 0.1] (D11).
//   fermi_logquad_monotone (D30): eps = P / [1 + exp((x0 - pT)/w)] * [1 + a (L - L_v)^2] with the vertex L_v OUTSIDE
//            [0, L(pT_max)] (monotonic): two disjoint intervals, each graph is fitted twice (vertex below / above the
//            range) and the lower chi2 is kept; a in [-0.5, 0.5], L_v within 5 units of the range.
//   D41 twists of the default Fermi x [1 + b u + d u^2] (user 2026-11-11; STUDY, nothing applied), u normalised to 1 at the
//            pivot so b, d keep the default's meaning and [-1, 1] limits; every twist contains the default (C = 0, a = 1, e = 0)
//            and is also started from the default's fitted parameters:
//     fermi_invpt2_shift     u = (p0 + C)/(pT + C),            C in [-3.5, 50]
//     fermi_invpt2_shift_pow u = [(p0 + C)/(pT + C)]^a,        C in [-3.5, 50], a in [0.1, 5]
//     fermi_invpt2_pow       u = (p0/pT)^a,                    a in [0.1, 5]          (agent suggestion)
//     fermi_invpt3           [1 + b u + d u^2 + e u^3], u = p0/pT, e in [-1, 1]     (agent suggestion)
//     fermi_expu_wmin0p2_lmax15  u = exp(-(pT - p0)/lambda) (agent suggestion: the C, a -> inf limit of shift_pow at fixed
//                            C/a = lambda, where shift_pow's a rails at its limit in the transition slices), Fermi width
//                            w >= 0.2 GeV (unconstrained, data fits collapse the turn-on to a step under the single data point
//                            below 4.5 GeV and the exp term makes a bump; MC, resolved by 4 points below 5 GeV, has w >= 0.2 in
//                            84/88 fits), lambda in [0.2, 15] GeV (u decays inside the fit range: F flat by 60 GeV, no slope jump
//                            at the >60 GeV hold). The unconstrained and w-only versions were REMOVED (user 2026-11-11: slope
//                            discontinuities, must not be used; doc R15/D42).
//     fermi_invpt2_shift_pow_wide   shift_pow with C in [-3.5, 500], a in [0.1, 100] (limit check of the above)
//   REMOVED: erf x [1 + b u + d u^2], erf x monotone quad(L) (D32). Fermi x [1 + b u + d u^2], u = p0/pT was the NOMINAL
//            2026-11-11 (D34); its fits are frozen (kDataInvPt2Fit / kMCInvPt2Fit) and not refitted here.
//   SINCE 2026-11-12 (D43) the NOMINAL is fermi_expu_wmin0p2_lmax15 (Mu4FineQEta::DefaultFormula, same start grid), so that
//            study form reproduces the nominal; D44: fermi_invpt2_shift_pow = the trigger-efficiency systematic form.
// MC points excluded as MC mis-simulation (Mu4FineQEta::SplitMCExcluded, doc D28) are not fitted; written as <g>_excluded.
// As nominal: the same num/den 2D hists, 0.1 q*eta bins and live pT grouping (Mu4FineQEta), fit range
// [p0, 60] with p0 = 4 GeV for data and (since D33) MC, option EX0, multi-start (lowest chi2 among
// converged), the fit drawn and compared as applied (Split::AppliedFit).
// Outputs: fits  pp_2024/trig_eff_alt_fit_study/single_mu_effcy_pT_fit_<form>.root,
//                mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full_<form>.root
//          plots plots/pp_trigger_efficiency/mu4/alt_fit_<form>/{data_pp24,mc_pp24_full}/eff_pt_in_q_eta_bins_<chg>_q_eta_<group>.png
//          summaries pp_2024/trig_eff_alt_fit_study/<form>_vs_nominal_summary.txt (nominal = the default-form fit files)
// Usage  : root -l -b -q 'fit_plot_mu4_alt_forms.cxx+'   (from Analysis/plotting_codes/trig_effcy/alt_fit_study/)
// =================================================================================================
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace AltForms {

const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/";
const std::string kDataIn  = kDA + "dimuon_data/pp_2024/histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid.root";
const std::string kMCIn    = kDA + "pythia_fullsim_full_sample/mc_trig_eff/hists/mc_trig_eff_hists_pp24_full.root";
const std::string kDataNomFit = Mu4FineQEta::PPDataFitFile("");   // the default form (D43: fermi_expu_wmin0p2_lmax15)
// The D41 twists are twists of Fermi x [1 + b u + d u^2], u = p0/pT (the D34 default until 2026-11-12) and are also started
// from ITS fitted parameters: the frozen D34 fits (data = the D34 nominal file, its own directory; MC = the frozen D34 nominal
// backup copy, identical (max |dF| = 0) to the D30 study file singles_fits/..._fermi_invpt2.root, checked 2026-11-12). Keeps the D44 systematic form (fermi_invpt2_shift_pow) reproducible.
const std::string kDataInvPt2Fit = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trg_effcy_pT_fitting_to_fermi_invpt2/single_mu_effcy_pT_fit.root";
const std::string kMCInvPt2Fit   = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/backup/fermi_invpt2_7interp_coarse_20261111/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full.root";
const std::string kMCNomFit   = kDA + "pythia_fullsim_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full.root";
const std::string kStudyDir   = kDA + "dimuon_data/pp_2024/trig_eff_alt_fit_study/";
const std::string kMCFitDir   = kDA + "pythia_fullsim_full_sample/mc_trig_eff/singles_fits/";
const std::string kPlotBase   = kDA + "dimuon_data/plots/pp_trigger_efficiency/mu4/";
const double kPtMax = 60.0;

std::string Lexpr(double p0) { return Form("TMath::Log(1.0+(x-%g)/%g)", p0, p0); }

enum class Kind { FermiLin, FermiLogQuad, Shift, ShiftPow, Pow, Cubic, ShiftPowWide, ExpUWL };   // all Fermi turn-ons (D32); ExpUWL = the nominal since D43
bool IsLogQuad(Kind k) { return k == Kind::FermiLogQuad; }
std::string Tag(Kind k)
{
    switch (k) {
        case Kind::FermiLin: return "fermi_linlog";
        case Kind::Shift:    return "fermi_invpt2_shift";
        case Kind::ShiftPow: return "fermi_invpt2_shift_pow";
        case Kind::Pow:      return "fermi_invpt2_pow";
        case Kind::Cubic:    return "fermi_invpt3";
        case Kind::ExpUWL:   return "fermi_expu_wmin0p2_lmax15";
        case Kind::ShiftPowWide: return "fermi_invpt2_shift_pow_wide";
        default: return "fermi_logquad_monotone";
    }
}
std::string PlotDir(Kind k) { return "alt_fit_" + Tag(k); }
const std::string kFermi = "[0]/(1.0+TMath::Exp(([1]-x)/[2]))";
bool IsTwist(Kind k) { return k == Kind::Shift || k == Kind::ShiftPow || k == Kind::Pow || k == Kind::Cubic || k == Kind::ShiftPowWide || k == Kind::ExpUWL; }
bool IsExpU(Kind k) { return k == Kind::ExpUWL; }
bool IsSP(Kind k) { return k == Kind::ShiftPow || k == Kind::ShiftPowWide; }
// u of the D41 twists (parameters [5] = C or a or e, [6] = a)
std::string Uexpr(Kind k, double p0)
{
    switch (k) {
        case Kind::Shift:    return Form("((%g+[5])/(x+[5]))", p0);
        case Kind::ShiftPow: case Kind::ShiftPowWide: return Form("TMath::Power((%g+[5])/(x+[5]),[6])", p0);
        case Kind::ExpUWL: return Form("TMath::Exp(-(x-%g)/[5])", p0);
        case Kind::Pow:      return Form("TMath::Power(%g/x,[5])", p0);
        default:             return Form("(%g/x)", p0);
    }
}
std::string Formula(Kind k, double p0)
{
    if (IsTwist(k)) {
        const std::string u = Uexpr(k, p0);
        return kFermi + "*(1.0+[3]*" + u + "+[4]*" + u + "*" + u + (k == Kind::Cubic ? "+[5]*" + u + "*" + u + "*" + u : "") + ")";
    }
    if (k == Kind::FermiLin) return kFermi + "*(1.0+[3]*" + Lexpr(p0) + ")";
    const std::string L = Lexpr(p0);
    return kFermi + "*(1.0+[3]*(" + L + "-[4])*(" + L + "-[4]))";
}
const Split::FitForm& FormOf(Kind k)
{
    static const Split::FitForm fs{{"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + b u + d u^{2}],  u = (%g+C)/(p_{T}+C)"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::Shift, t->GetXmin()); }, "fermi_invpt2_shift"};
    static const Split::FitForm fsp{{"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + b u + d u^{2}],  u = [(%g+C)/(p_{T}+C)]^{a}"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::ShiftPow, t->GetXmin()); }, "fermi_invpt2_shift_pow"};
    static const Split::FitForm fp{{"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + b u + d u^{2}],  u = (%g/p_{T})^{a}"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::Pow, t->GetXmin()); }, "fermi_invpt2_pow"};
    static const Split::FitForm fc{{"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + b u + d u^{2} + e u^{3}],  u = %g/p_{T}"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::Cubic, t->GetXmin()); }, "fermi_invpt3"};
    static const Split::FitForm fspw{{"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + b u + d u^{2}],  u = [(%g+C)/(p_{T}+C)]^{a}"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::ShiftPowWide, t->GetXmin()); }, "fermi_invpt2_shift_pow_wide"};
    static const Split::FitForm fewl{{"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)],  w #geq 0.2 GeV", "    #times [1 + b u + d u^{2}],  u = exp(-(p_{T}-%g)/#lambda),  #lambda #leq 15 GeV"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::ExpUWL, t->GetXmin()); }, "fermi_expu_wmin0p2_lmax15"};
    if (k == Kind::ExpUWL) return fewl;
    if (k == Kind::ShiftPowWide) return fspw;
    if (k == Kind::Shift) return fs;
    if (k == Kind::ShiftPow) return fsp;
    if (k == Kind::Pow) return fp;
    if (k == Kind::Cubic) return fc;
    static const Split::FitForm fl{
        {"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + c ln(1 + (p_{T}-%g)/%g)]"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::FermiLin, t->GetXmin()); }, "fermi_linlog"};
    static const Split::FitForm flq{
        {"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + a (L - L_{v})^{2}],  L = ln(1 + (p_{T}-%g)/%g)",
         "    L_{v} outside the fitted L range (monotonic)"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(Kind::FermiLogQuad, t->GetXmin()); }, "fermi_logquad_monotone"};
    return k == Kind::FermiLin ? fl : flq;
}

TF1* MakeTF1(Kind k, const std::string& name, double p0)
{
    auto* f = new TF1(name.c_str(), Formula(k, p0).c_str(), p0, kPtMax);
    f->SetParLimits(0, 0.3, 1.2); f->SetParLimits(1, 0.0, 10.0); f->SetParLimits(2, 0.01, 10.0);
    if (IsTwist(k)) {   // b, d as the default (Mu4FineQEta::MakeDefaultTF1)
        f->SetParLimits(3, -1.0, 1.0); f->SetParLimits(4, -1.0, 1.0);
        if (k == Kind::Shift || k == Kind::ShiftPow) f->SetParLimits(5, -3.5, 50.0);
        if (k == Kind::ShiftPow) f->SetParLimits(6, 0.1, 5.0);
        if (k == Kind::ShiftPowWide) { f->SetParLimits(5, -3.5, 500.0); f->SetParLimits(6, 0.1, 100.0); }
        if (k == Kind::ExpUWL) f->SetParLimits(2, 0.2, 10.0);
        if (k == Kind::ExpUWL) f->SetParLimits(5, 0.2, 15.0);
        if (k == Kind::Pow) f->SetParLimits(5, 0.1, 5.0);
        if (k == Kind::Cubic) f->SetParLimits(5, -1.0, 1.0);
    }
    else if (k == Kind::FermiLin) f->SetParLimits(3, -0.3, 0.1);
    else f->SetParLimits(3, -0.5, 0.5);   // L_v limits set per branch in FitBestK
    return f;
}

// multi-start (as Mu4FineQEta::FitBest): Fermi starts (x0, w) x plateau-term starts; logquad: both vertex branches
// D41 twists: the default's start grid (Mu4FineQEta::FitBestDefault) x starts of the extra parameters, plus the default's
// own fitted parameters with the twist at its identity (C = 0, a = 1, e = 0) -> the twist can only lower chi2 vs the default
std::vector<std::vector<double>> TwistStarts(Kind k, const TF1* fnom)
{
    std::vector<std::vector<double>> extra;
    if (k == Kind::Shift) extra = {{0.}, {3.}, {15.}};
    if (k == Kind::ShiftPow) for (double C : {0., 3., 15.}) for (double a : {0.5, 1., 2.}) extra.push_back({C, a});
    if (k == Kind::ShiftPowWide) for (double C : {0., 3., 15., 60.}) for (double a : {0.5, 1., 2., 8.}) extra.push_back({C, a});
    if (IsExpU(k)) extra = {{1.}, {3.}, {8.}, {20.}};
    if (k == Kind::Pow) extra = {{0.5}, {1.}, {2.}};
    if (k == Kind::Cubic) extra = {{0.}};
    // the default is contained (identity) in every twist except ExpUWL, which has no identity point
    std::vector<std::vector<double>> out;
    if (!IsExpU(k)) {
        const std::vector<double> ident = IsSP(k) ? std::vector<double>{0., 1.} : k == Kind::Pow ? std::vector<double>{1.} : std::vector<double>{0.};
        std::vector<double> s(fnom->GetParameters(), fnom->GetParameters() + 5);
        s.insert(s.end(), ident.begin(), ident.end());
        out.push_back(s);
    }
    for (double P : {0.6, 0.75, 0.9, 1.0})
        for (double x0 : {4.5, 3., 4., 5.})
            for (double w : {0.3, 0.7})
                for (double b : {0.0, -0.05})
                    for (const auto& e : extra) {
                        std::vector<double> v{P, x0, w, b, 0.};
                        v.insert(v.end(), e.begin(), e.end());
                        out.push_back(v);
                    }
    return out;
}
int FitBestTwist(Kind k, TGraphAsymmErrors* g, TF1* f, const TF1* fnom)
{
    const std::string opt = Mu4FineQEta::FitOption();
    double best = 1e300, best_any = 1e300; std::vector<double> bp, ap; int any_st = -1;
    for (const auto& v : TwistStarts(k, fnom)) {
        f->SetParameters(v.data());
        const int st = g->Fit(f, (opt + "N").c_str());
        const double c2 = f->GetChisquare();
        if (st == 0 && c2 < best) { best = c2; bp.assign(f->GetParameters(), f->GetParameters() + f->GetNpar()); }
        if (c2 < best_any) { best_any = c2; any_st = st; ap.assign(f->GetParameters(), f->GetParameters() + f->GetNpar()); }
    }
    const bool ok = !bp.empty();
    const std::vector<double>& par = ok ? bp : ap;
    f->SetParameters(par.data());
    if (g->Fit(f, opt.c_str()) != 0) { f->SetParameters(par.data()); f->SetChisquare(ok ? best : best_any); }
    g->GetListOfFunctions()->Clear();
    return ok ? 0 : any_st;
}

int FitBestK(Kind k, TGraphAsymmErrors* g, TF1* f, double p0)
{
    const std::string opt = Mu4FineQEta::FitOption();
    const double Lmax = std::log(1.0 + (kPtMax - p0) / p0);
    std::vector<std::pair<double, double>> lv_ranges = {{0., 0.}};
    if (IsLogQuad(k)) lv_ranges = {{-5.0, 0.0}, {Lmax, Lmax + 5.0}};
    double best = 1e300, best_any = 1e300;
    std::vector<double> bp, ap; std::pair<double, double> blv{0, 0}, alv{0, 0}; int any_st = -1;
    const int np = f->GetNpar();
    for (const auto& lv : lv_ranges) {
        if (IsLogQuad(k)) f->SetParLimits(4, lv.first, lv.second);
        for (double P : {0.6, 0.75, 0.9, 1.0})
            for (double m : {1., 3., 4., 5.})
                for (double sg : {0.5, 1., 2.5})
                    for (double sh : {0.0, 0.05}) {
                        // x0 {3,4,5,4.5}, w {0.3,0.7}; plateau-term starts as the removed erf versions had
                        if (sg == 2.5) continue;
                        const double x0 = m < 2 ? 4.5 : m, w = sg == 0.5 ? 0.3 : 0.7;
                        if (k == Kind::FermiLin) f->SetParameters(P, x0, w, sh);
                        else f->SetParameters(P, x0, w, sh, lv.first < 0 ? -1.0 : Lmax + 1.0);
                        const int st = g->Fit(f, (opt + "N").c_str());
                        const double c2 = f->GetChisquare();
                        if (st == 0 && c2 < best) { best = c2; bp.assign(f->GetParameters(), f->GetParameters() + np); blv = lv; }
                        if (c2 < best_any) { best_any = c2; any_st = st; ap.assign(f->GetParameters(), f->GetParameters() + np); alv = lv; }
                    }
    }
    const bool ok = !bp.empty();
    const std::vector<double>& par = ok ? bp : ap;
    if (IsLogQuad(k)) { const auto& lv = ok ? blv : alv; f->SetParLimits(4, lv.first, lv.second); }
    f->SetParameters(par.data());
    if (g->Fit(f, opt.c_str()) != 0) { f->SetParameters(par.data()); f->SetChisquare(ok ? best : best_any); }
    g->GetListOfFunctions()->Clear();
    return ok ? 0 : any_st;
}

int NFail(const TF1* f, const TGraphAsymmErrors* g, double nsig = 3.0)   // D18 test: |F/p - 1| > 1 % and > nsig sigma, F as applied
{
    int n = 0;
    for (int i = 0; i < g->GetN(); ++i) {
        const double y = g->GetY()[i];
        if (y <= 0) continue;
        const double F = Split::AppliedFit(f, g, g->GetX()[i]);
        const double e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
        n += std::fabs(F / y - 1) > 0.01 && std::fabs(F - y) / e > nsig;
    }
    return n;
}
TFile* OpenR(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("alt_forms: cannot open " + p);
    return f;
}
// parameters within 1e-4 of a limit (reference_paratlimit_tolerance_scales)
std::string AtLimit(const TF1* f)
{
    std::string s;
    for (int i = 0; i < f->GetNpar(); ++i) {
        double lo, hi; f->GetParLimits(i, lo, hi);
        if (lo >= hi) continue;
        const double v = f->GetParameter(i);
        if (std::fabs(v - lo) < 1e-4 || std::fabs(v - hi) < 1e-4) s += std::string(s.empty() ? "" : ",") + Form("p%d", i);
    }
    return s.empty() ? "-" : s;
}
template <class T> T* G(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("alt_forms: missing " + n + " in " + f->GetName());
    return o;
}

void Run(Kind k, bool data, FILE* sum)
{
    const std::string tag = Tag(k);
    TFile* fin = OpenR(data ? kDataIn : kMCIn);
    TFile* fnom = OpenR(data ? kDataNomFit : kMCNomFit);
    TFile* finv = OpenR(data ? kDataInvPt2Fit : kMCInvPt2Fit);   // twist starts (see kDataInvPt2Fit)
    if (!Mu4FineQEta::IsStamped(fnom)) throw std::runtime_error("alt_forms: nominal fit file is not a 0.1 q*eta file");
    const std::string fitout = data ? kStudyDir + "single_mu_effcy_pT_fit_" + tag + ".root"
                                    : kMCFitDir + "single_mu_effcy_pT_fit_mc_pp24_full_" + tag + ".root";
    const std::string plotdir = kPlotBase + PlotDir(k) + "/" + (data ? "data_pp24/" : "mc_pp24_full/");
    Split::RequireDataArea(plotdir);
    const double p0 = data ? 4.0 : Mu4FineQEta::kMCMinPt;   // MC inputs checked in the preflight (D33)
    const char* chg[2] = {"muplus", "muminus"};
    const char* sg[2]  = {"sign1", "sign2"};
    TFile fout(fitout.c_str(), "RECREATE");
    if (fout.IsZombie()) throw std::runtime_error("alt_forms: cannot write " + fitout);
    Mu4FineQEta::WriteStamp(&fout);
    TNamed("fit_form", Formula(k, p0).c_str()).Write();
    const auto& qr = Mu4FineQEta::Ranges();
    const std::string lab = data ? "data" : "mc";
    for (int ic = 0; ic < 2; ++ic) {
        TH2* hn = G<TH2>(fin, data ? std::string("h_pt2nd_vs_q_eta2nd_") + sg[ic] + "_2mu4_sepr" : std::string("h_mc_pt_vs_q_eta_num_") + chg[ic]);
        TH2* hd = G<TH2>(fin, data ? std::string("h_pt2nd_vs_q_eta2nd_") + sg[ic] + "_mu4_sepr"  : std::string("h_mc_pt_vs_q_eta_denom_") + chg[ic]);
        std::vector<Split::Item> all;
        int nbad = 0;
        for (const auto& r : qr) {
            const std::string base = data ? std::string("pt2nd_vs_q_eta2nd_") + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided"
                                          : std::string("mc_pt_vs_q_eta_") + chg[ic] + "_" + pairToSuffix(r);
            TGraphAsymmErrors* g = Mu4FineQEta::MakeGraph(hn, hd, r, Mu4FineQEta::PtEdges(data), "g_" + base);
            TGraphAsymmErrors* gx = data ? nullptr : Mu4FineQEta::SplitMCExcluded(g, r);   // MC mis-simulation points: not fitted
            auto* gn = G<TGraphAsymmErrors>(fnom, "g_" + base);
            auto* fnm = G<TF1>(fnom, "f_" + base);
            TF1* f = MakeTF1(k, "f_" + base, p0);
            auto* fiv = G<TF1>(finv, "f_" + base);
            if (fiv->GetNpar() != 5) throw std::runtime_error("alt_forms: twist start " + std::string(fiv->GetName()) + " is not the 5-parameter D34 form");
            if ((IsTwist(k) ? FitBestTwist(k, g, f, fiv) : FitBestK(k, g, f, p0)) != 0) { ++nbad; std::cerr << "WARNING alt_forms " << tag << ": no start converged for " << f->GetName() << std::endl; }
            fout.cd(); g->Write(); f->Write();
            if (gx && gx->GetN() > 0) gx->Write();
            all.push_back({r, g, nullptr, f, gx});
            if (gn->GetN() != g->GetN()) throw std::runtime_error("alt_forms: point count differs from the nominal graph " + base);
            std::string extra;
            if (IsTwist(k)) for (int ip = 5; ip < f->GetNpar(); ++ip) extra += Form(" p%d=%8.3f", ip, f->GetParameter(ip));
            fprintf(sum, "%-4s %-7s [%5.2f,%5.2f]  chi2/ndf nominal %7.2f (ndf %2d)  new %7.2f (ndf %2d) | n_fail(3s) nominal %d new %d"
                         " | n_abn(2.5s) nominal %d new %d | at-limit nominal %-8s new %-12s%s\n", lab.c_str(), chg[ic],
                    r.first, r.second, fnm->GetChisquare() / std::max(1, fnm->GetNDF()), fnm->GetNDF(),
                    f->GetChisquare() / std::max(1, f->GetNDF()), f->GetNDF(),
                    NFail(fnm, gn), NFail(f, g), NFail(fnm, gn, 2.5), NFail(f, g, 2.5), AtLimit(fnm).c_str(), AtLimit(f).c_str(), extra.c_str());
        }
        std::cout << "[alt_forms] " << tag << " " << lab << " " << chg[ic] << ": " << all.size() << " fits, " << nbad << " unconverged" << std::endl;
        const Split::SetStyle st = data
            ? Split::SetStyle{Split::RatioKind::FitOverPts, Split::kDataColor, kBlue + 1, 20, "efficiency", "fit / data",
                              Split::kDataLeg, "", "fit", Split::kChargeTex[ic], &FormOf(k)}
            : Split::SetStyle{Split::RatioKind::FitOverPts, Split::kMCColor, Split::kMCColor, 21, "#varepsilon_{MC}(mu4)", "fit / MC",
                              "MC, P(mu4 | reconstructed #mu)", "", "fit", Split::kChargeTex[ic], &FormOf(k)};
        Split::DrawSplitSet(plotdir, std::string("eff_pt_in_q_eta_bins_") + chg[ic], tag + lab + chg[ic], qr, all, st);
    }
    fout.Close();
}

}  // namespace AltForms

void fit_plot_mu4_alt_forms(const std::string& only = "")   // only = a form tag to run just that one
{
    using namespace AltForms;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::kXhi = kPtMax;
    gSystem->mkdir(kStudyDir.c_str(), kTRUE);
    // PREFLIGHT before any output is touched (D33): MC Step 1 filled from kMCMinPt, nominal MC fits start there
    Mu4FineQEta::RequireMCSingleMinPt(OpenR(kMCIn), Mu4FineQEta::kMCMinPt, "alt_forms");
    Mu4FineQEta::RequireMCFitLowEdge(OpenR(kMCNomFit), Mu4FineQEta::kMCMinPt, "alt_forms");
    for (Kind k : {Kind::FermiLin, Kind::FermiLogQuad, Kind::Shift, Kind::ShiftPow, Kind::Pow, Kind::Cubic, Kind::ShiftPowWide, Kind::ExpUWL}) {
        if (!only.empty() && Tag(k) != only) continue;
        const std::string sp = kStudyDir + Tag(k) + "_vs_nominal_summary.txt";
        FILE* sum = fopen(sp.c_str(), "w");
        if (!sum) throw std::runtime_error("alt_forms: cannot write " + sp);
        fprintf(sum, "# %s vs the nominal default form (%s, D43); n_fail = points with |F/p-1| > 1%% and > 3 sigma (D18), F as applied\n", Tag(k).c_str(), Mu4FineQEta::DefaultFormName());
        Run(k, true, sum);
        Run(k, false, sum);
        fclose(sum);
        std::cout << "[alt_forms] " << Tag(k) << " summary -> " << sp << std::endl;
    }
}
