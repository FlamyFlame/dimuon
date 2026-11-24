// =================================================================================================
// fit_pbpb_mu4_forms.cxx -- Pb+Pb single-muon mu4 efficiency in 0.1 q*eta bins x FCal centrality: fit EVERY
// pp turn-on form (doc mu4_fine_q_eta_no_dr_scale.md D27/D30/D35/D41/D43/D44) to Pb+Pb DATA (tag-and-probe,
// per year) and to the HIJING-overlay FULL MC (truth-seeded Pythia muons, Step 1 from 4 GeV), and write the
// per-unit fit-quality summary used to RANK the forms on Pb+Pb (docs/tracking/pbpb_overlay_full_efficiencies.md
// step 4, Physics Procedure §3b-c).
//
// Procedure = the pp one (Mu4FineQEta): same num/den 2D hists granularity, 0.1 q*eta bins (Mu4FineQEta::Ranges),
// the pp pT grouping (Mu4FineQEta::PtEdges(true) for data; MC: PtEdges(false), [4, 4.5) bin since D33), graph x =
// weighted mean pT, BayesDivide errors, fit range [4, 60] GeV with pivot p0 = 4 GeV, option EX0, multi-start, the
// fit judged AS APPLIED (Split::AppliedFit: from the first point, clamped, capped at 1). Forms and fitters are the
// pp study's own code (included, not copied): fermi_linlog (= the form Pb+Pb applied so far, Fermi x [1 + c L]),
// fermi_logquad_monotone, the D41 twists (shift, shift_pow, pow, invpt3, expu_wmin0p2_lmax15 = the pp DEFAULT D43)
// + fermi_invpt2 (the D34 default) and fermi_poly2log (D35) whose code lives in the pp macros too. The twists are
// started from this sample's own fermi_invpt2 fit of the same unit (pp: from the frozen D34 fits).
// MC forward low-pT exclusion: the pp D28 list (Mu4FineQEta::SplitMCExcluded) IS applied to the overlay MC (USER 2026-11-12,
// pbpb_overlay_full_efficiencies.md D8: the overlay MC/data shows the same forward-negative low-pT excess, 1.5-2.9 at 4.25-4.57 GeV
// in -2.4 < q*eta < -2.0, all centralities); the excluded points are written as <g>_excluded and not fitted. Data: no exclusion.
// No interpolation anywhere (D45).
//
// Ranking metrics per unit (charge, 0.1 q*eta, centrality): chi2, ndf, n_abn = points |F/y-1| > 1 % and > 2.5 sigma
// (D36/D41 criterion; a unit with >= 3 is "abnormal"), n_fail3 (> 3 sigma), converged, parameters at a limit
// (|p - limit| < 1e-4), D42 slope audit: w < 0.05 GeV (step turn-on), max F > 1 in [x1, 60] (cap kink),
// |dlnF/dlnpT|(60) > 0.05 (hold kink above 60 GeV).
//
// Inputs:  data  dimuon_data/pbpb_20<yy>/histograms_real_pairs_pbpb_20<yy>_single_mu4_coarse_q_eta_bin_qeta_fid.root
//                h_pt2nd_vs_q_eta2nd_ctr<lo>_<hi>_sign{1,2}_{2mu4,mu4}_sepr  (num = probe fires mu4, den = tag)
//          data24_25_26: the three years' histograms summed (raw counts) before the division, from the
//                ..._qeta_fid_unrebinned_q_eta.root variant (the per-year keys still read the default files, whose 30-50 / 50-80 %
//                q*eta axes are misaligned with the 0.1 bins: R1 of docs/tracking/pbpb_mu4_year_combined_baseline.md)
//          MC    the overlay FULL Step-1 hists per centrality (mc_input argument; FillMCTrigEffHists "overlay")
//                h_mc_pt_vs_q_eta_{num,denom}_{muplus,muminus}
// Outputs: fits     <out_dir>/single_mu_effcy_pT_fit_<form>.root  (graphs g_<base>, TF1 f_<base>, base carries ctr)
//          summary  <out_dir>/<form>_summary.txt
//          plots    (plot = true) <plot_dir>/<form>/<ctr>/eff_pt_in_q_eta_bins_<chg>_q_eta_<group>.png
// Usage: root -l -b -q 'fit_pbpb_mu4_forms.cxx+("data24")'           // all forms, no plots
//        root -l -b -q 'fit_pbpb_mu4_forms.cxx+("data24", "fermi_expu_wmin0p2_lmax15", true)'
//        root -l -b -q 'fit_pbpb_mu4_forms.cxx+("overlay", "", false, "<mc_input pattern with %s = ctr tag>")'
// =================================================================================================
#include "../alt_fit_study/fit_plot_mu4_alt_forms.cxx"
#include "../mc_based/dr_correction_sample_cfg.h"   // GetDrCorrCtrBin: the Pb+Pb "default" centrality binning

// ---- fermi_poly2log (D35), copied VERBATIM from alt_fit_study/fit_plot_mu4_fermi_poly2log.cxx (Formula, MakeTF1, FitBest5,
//      Form5): that macro cannot be included next to fit_plot_mu4_alt_forms.cxx (both include the guard-less split drawer).
//      Keep in step with it.
namespace FermiP2 {
std::string Formula(double p0)
{
    const std::string L = Form("TMath::Log(1.0+(x-%g)/%g)", p0, p0);
    return "[0]/(1.0+TMath::Exp(([1]-x)/[2]))*(1.0+[3]*" + L + "+[4]*" + L + "*" + L + ")";
}
const Split::FitForm& Form5()
{
    static const Split::FitForm f{
        {"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + c_{1} L + c_{2} L^{2}]",
         "    L = ln(1 + (p_{T}-%g)/%g)"},
        [](const TF1* t) { return std::string(t->GetTitle()) == Formula(t->GetXmin()); }, "fermi_poly2log"};
    return f;
}
TF1* MakeTF1(const std::string& name, double p0)
{
    auto* f = new TF1(name.c_str(), Formula(p0).c_str(), p0, 60.0);
    f->SetParNames("P", "x0", "w", "c1", "c2");
    f->SetParLimits(0, 0.3, 1.2);
    f->SetParLimits(1, 0.0, 10.0);
    f->SetParLimits(2, 0.01, 10.0);
    f->SetParLimits(3, -0.5, 0.5);
    f->SetParLimits(4, -0.5, 0.5);
    return f;
}
int FitBest5(TGraphAsymmErrors* g, TF1* f)
{
    const std::string opt = Mu4FineQEta::FitOption();
    double best = 1e300, best_any = 1e300;
    std::vector<double> bp, ap; int any_st = -1;
    for (double P : {0.6, 0.75, 0.9, 1.0})
        for (double x0 : {3., 4., 5.})
            for (double w : {0.3, 0.7, 1.5})
                for (double c1 : {0.0, 0.05}) {
                    f->SetParameters(P, x0, w, c1, 0.);
                    const int st = g->Fit(f, (opt + "N").c_str());
                    const double c2 = f->GetChisquare();
                    if (st == 0 && c2 < best) { best = c2; bp.assign(f->GetParameters(), f->GetParameters() + 5); }
                    if (c2 < best_any) { best_any = c2; any_st = st; ap.assign(f->GetParameters(), f->GetParameters() + 5); }
                }
    const bool ok = !bp.empty();
    const std::vector<double>& par = ok ? bp : ap;
    f->SetParameters(par.data());
    if (g->Fit(f, opt.c_str()) != 0) { f->SetParameters(par.data()); f->SetChisquare(ok ? best : best_any); }
    g->GetListOfFunctions()->Clear();
    return ok ? 0 : any_st;
}
}  // namespace FermiP2

namespace PbPbMu4 {

const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/";
const std::string kPlotBase = kDA + "dimuon_data/plots/pbpb_trigger_efficiency/mu4_fine_q_eta/";
const double kP0 = 4.0, kPtMax = 60.0;

// ---- the D34 default (fermi_invpt2), formula byte-identical to Mu4FineQEta::FormNameOf's "fermi_invpt2" ----
std::string InvPt2Formula(double p0)
{
    const std::string u = Form("(%g/x)", p0);
    return "[0]/(1.0+TMath::Exp(([1]-x)/[2]))*(1.0+[3]*" + u + "+[4]*" + u + "*" + u + ")";
}
TF1* MakeInvPt2(const std::string& name, double p0)
{
    auto* f = new TF1(name.c_str(), InvPt2Formula(p0).c_str(), p0, kPtMax);
    f->SetParLimits(0, 0.3, 1.2); f->SetParLimits(1, 0.0, 10.0); f->SetParLimits(2, 0.01, 10.0);
    f->SetParLimits(3, -1.0, 1.0); f->SetParLimits(4, -1.0, 1.0);
    return f;
}
// start grid: as the D41 twists' grid without the extra parameters (P x x0 x w x b, d = 0)
int FitInvPt2(TGraphAsymmErrors* g, TF1* f)
{
    const std::string opt = Mu4FineQEta::FitOption();
    double best = 1e300, best_any = 1e300; std::vector<double> bp, ap; int any_st = -1;
    for (double P : {0.6, 0.75, 0.9, 1.0})
        for (double x0 : {4.5, 3., 4., 5.})
            for (double w : {0.3, 0.7})
                for (double b : {0.0, -0.05}) {
                    f->SetParameters(P, x0, w, b, 0.);
                    const int st = g->Fit(f, (opt + "N").c_str());
                    const double c2 = f->GetChisquare();
                    if (st == 0 && c2 < best) { best = c2; bp.assign(f->GetParameters(), f->GetParameters() + 5); }
                    if (c2 < best_any) { best_any = c2; any_st = st; ap.assign(f->GetParameters(), f->GetParameters() + 5); }
                }
    const bool ok = !bp.empty();
    const std::vector<double>& par = ok ? bp : ap;
    f->SetParameters(par.data());
    if (g->Fit(f, opt.c_str()) != 0) { f->SetParameters(par.data()); f->SetChisquare(ok ? best : best_any); }
    g->GetListOfFunctions()->Clear();
    return ok ? 0 : any_st;
}
const Split::FitForm& InvPt2Form()
{
    static const Split::FitForm f{{"#varepsilon(p_{T}) = P / [1 + exp((x_{0}-p_{T})/w)]", "    #times [1 + b u + d u^{2}],  u = %g/p_{T}"},
                                  [](const TF1* t) { return std::string(t->GetTitle()) == InvPt2Formula(t->GetXmin()); }, "fermi_invpt2"};
    return f;
}

// ---- the form list ----
struct FormDef { std::string tag; bool twist; AltForms::Kind kind; };
const std::vector<FormDef>& Forms()
{
    using K = AltForms::Kind;
    static const std::vector<FormDef> v = {
        {"fermi_invpt2", false, K::FermiLin},                 // first: the twists start from it
        {"fermi_linlog", false, K::FermiLin},
        {"fermi_poly2log", false, K::FermiLin},
        {"fermi_logquad_monotone", false, K::FermiLogQuad},
        {"fermi_invpt2_shift", true, K::Shift},
        {"fermi_invpt2_shift_pow", true, K::ShiftPow},
        {"fermi_invpt2_pow", true, K::Pow},
        {"fermi_invpt3", true, K::Cubic},
        {"fermi_expu_wmin0p2_lmax15", true, K::ExpUWL},
    };
    return v;
}
TF1* MakeForm(const FormDef& d, const std::string& name)
{
    if (d.tag == "fermi_invpt2") return MakeInvPt2(name, kP0);
    if (d.tag == "fermi_poly2log") return FermiP2::MakeTF1(name, kP0);
    return AltForms::MakeTF1(d.kind, name, kP0);
}
int FitForm(const FormDef& d, TGraphAsymmErrors* g, TF1* f, const TF1* finv)
{
    if (d.tag == "fermi_invpt2") return FitInvPt2(g, f);
    if (d.tag == "fermi_poly2log") return FermiP2::FitBest5(g, f);
    if (d.twist) return AltForms::FitBestTwist(d.kind, g, f, finv);
    return AltForms::FitBestK(d.kind, g, f, kP0);
}
const Split::FitForm& DrawForm(const FormDef& d)
{
    if (d.tag == "fermi_invpt2") return InvPt2Form();
    if (d.tag == "fermi_poly2log") return FermiP2::Form5();
    if (d.kind == AltForms::Kind::ExpUWL) return Split::DefaultForm();
    return AltForms::FormOf(d.kind);
}

// ---- D42 slope audit (as the pp kink audit R15) ----
struct Audit { bool step, cap, hold; double fmax, slope60; };
Audit SlopeAudit(const TF1* f, const TGraph* g)
{
    Audit a{false, false, false, 0., 0.};
    const int iw = 2;   // Fermi width w is parameter 2 in every form
    a.step = f->GetParameter(iw) < 0.05;
    const double x1 = Mu4FineQEta::FitEvalMin(f, g);
    for (double x = x1; x <= kPtMax; x += 0.05) a.fmax = std::max(a.fmax, f->Eval(x));
    a.cap = a.fmax > 1.0;
    const double h = 0.01, F60 = f->Eval(kPtMax);
    a.slope60 = F60 > 0 ? (f->Eval(kPtMax) - f->Eval(kPtMax - h)) / h * kPtMax / F60 : 0.;
    a.hold = std::fabs(a.slope60) > 0.05;
    return a;
}

struct SampleSpec {
    std::string key;          // data23..data26 | data24_25_26 (= combined baseline) | overlay
    bool data = true;
    int year = 24;
    std::vector<int> years;   // data: the years whose T&P num / den histograms are summed (one year, or the combined baseline)
    std::string out_dir;      // fit files + summaries
    std::string hist_suffix;  // data: T&P histogram file variant
    std::string plot_sub;     // plot subdirectory (sample)
    std::string leg_pts;      // legend of the points
};
SampleSpec GetSample(const std::string& key)
{
    SampleSpec s; s.key = key;
    if (key.rfind("data", 0) == 0 && key.size() == 6) {
        s.data = true; s.year = std::stoi(key.substr(4));
        if (s.year < 23 || s.year > 26) throw std::runtime_error("fit_pbpb_mu4_forms: unknown year " + key);
        s.years = {s.year};
        s.out_dir = kDA + "dimuon_data/pbpb_20" + key.substr(4) + "/trig_eff_fit_form_study_0p1_q_eta/";
        s.plot_sub = "data_pbpb" + key.substr(4);
        s.leg_pts = "#splitline{Pb+Pb 20" + key.substr(4) + " data,}{P(2mu4 | mu4, #DeltaR > 0.8)}";
    } else if (key == "data24_25_26") {   // combined baseline (docs/tracking/pbpb_mu4_year_combined_baseline.md)
        s.data = true; s.years = {24, 25, 26};
        s.hist_suffix = "_unrebinned_q_eta";   // q*eta axis aligned with the 0.1 bins in EVERY centrality class (R1)
        s.out_dir = kDA + "dimuon_data/pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/";
        s.plot_sub = "data_pbpb24_25_26";
        s.leg_pts = "#splitline{Pb+Pb 2024+2025+2026 data,}{P(2mu4 | mu4, #DeltaR > 0.8)}";
    } else if (key == "overlay") {
        s.data = false; s.year = 24;
        s.out_dir = FullSimMCTrigEffSinglesFitDir(FullSimSampleInputDir(FullSimSampleType::hijing, false, 24)) + "form_study_0p1_q_eta/";
        s.plot_sub = "mc_hijing_overlay_pbpb24_full";
        s.leg_pts = "MC, P(mu4 | reconstructed #mu)";
    } else throw std::runtime_error("fit_pbpb_mu4_forms: unknown sample " + key + " (data23..data26 | data24_25_26 | overlay)");
    return s;
}

TFile* OpenR(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("fit_pbpb_mu4_forms: cannot open " + p);
    return f;
}
template <class T> T* G(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("fit_pbpb_mu4_forms: missing " + n + " in " + f->GetName());
    return o;
}

}  // namespace PbPbMu4

// sample: data23 | data24 | data25 | data26 | data24_25_26 | overlay
// only:   "" = every form, else one form tag
// plot:   draw the split PNGs (6 per charge x centrality) for the fitted forms
// mc_input: overlay only -- the Step-1 hist file with "%s" standing for the centrality product suffix
//           (DrCorrSample::ctr_file_suffix of that bin)
void fit_pbpb_mu4_forms(const std::string& sample, const std::string& only = "", bool plot = false,
                        const std::string& mc_input = "")
{
    using namespace PbPbMu4;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::kXhi = kPtMax;
    const SampleSpec S = GetSample(sample);
    gSystem->mkdir(S.out_dir.c_str(), kTRUE);
    if (!S.data && mc_input.find("%s") == std::string::npos)
        throw std::runtime_error("fit_pbpb_mu4_forms: overlay needs mc_input with %s for the centrality suffix");

    const char* chg[2] = {"muplus", "muminus"};
    const char* sg[2]  = {"sign1", "sign2"};
    const auto& qr = Mu4FineQEta::Ranges();
    const int nctr = 6;   // PbPbBaseClass "default": 0-5, 5-10, 10-20, 20-30, 30-50, 50-80 (GetDrCorrCtrBin throws beyond)

    // inputs, opened once per centrality
    std::vector<DrCorrCtrBin> cbs;
    std::vector<std::vector<TFile*>> fin;   // [centrality][year] (MC: one file)
    auto sumH = [](const std::vector<TFile*>& fs, const std::string& n) {
        TH2* h = G<TH2>(fs.at(0), n);
        if (fs.size() == 1) return h;
        h = (TH2*)h->Clone((n + "_sum").c_str()); h->SetDirectory(nullptr);
        for (size_t i = 1; i < fs.size(); ++i)
            if (!h->Add(G<TH2>(fs[i], n))) throw std::runtime_error("fit_pbpb_mu4_forms: cannot add " + n);
        return h;
    };
    for (int ib = 0; ib < nctr; ++ib) {
        cbs.push_back(GetDrCorrCtrBin(ib, 24));
        if (S.data) {
            if (ib == 0) {
                fin.emplace_back();
                for (int y : S.years) fin[0].push_back(OpenR(kDA + "dimuon_data/pbpb_20" + std::to_string(y) + "/histograms_real_pairs_pbpb_20"
                                                            + std::to_string(y) + "_single_mu4_coarse_q_eta_bin_qeta_fid"
                                                            + S.hist_suffix + ".root"));
            } else fin.push_back(fin[0]);
        } else {
            const std::string sfx = GetDrCorrSample("overlay", true, 24, ib).ctr_file_suffix;   // the product suffix of that bin
            const std::string p = Form(mc_input.c_str(), sfx.c_str());
            TFile* f = OpenR(p);
            Mu4FineQEta::RequireMCSingleMinPt(f, Mu4FineQEta::kMCMinPt, "fit_pbpb_mu4_forms");
            fin.push_back({f});
        }
    }

    // the fermi_invpt2 fits of this sample are the twists' start points: keep them per unit
    std::map<std::string, TF1*> invpt2_fit;
    for (const auto& d : Forms()) {
        const bool want = only.empty() || only == d.tag;
        const bool need_inv = d.tag == "fermi_invpt2" && (only.empty() || std::any_of(Forms().begin(), Forms().end(),
                                   [&](const FormDef& x) { return x.twist && x.tag == only; }));
        if (!want && !need_inv) continue;
        const std::string fitout = S.out_dir + "single_mu_effcy_pT_fit_" + d.tag + ".root";
        const std::string sump = S.out_dir + d.tag + "_summary.txt";
        TFile fout(fitout.c_str(), "RECREATE");
        if (fout.IsZombie()) throw std::runtime_error("fit_pbpb_mu4_forms: cannot write " + fitout);
        Mu4FineQEta::WriteStamp(&fout);
        if (!S.data) Mu4FineQEta::WriteExclusion(&fout, Mu4FineQEta::ExclusionToken(true));
        TF1* proto = MakeForm(d, "proto");
        TNamed("fit_form", proto->GetTitle()).Write();
        TNamed("sample", sample.c_str()).Write();
        delete proto;
        FILE* sum = fopen(sump.c_str(), "w");
        if (!sum) throw std::runtime_error("fit_pbpb_mu4_forms: cannot write " + sump);
        fprintf(sum, "# %s  form %s  (n_abn: |F/y-1|>1%% & >2.5 sigma; n_fail3: >3 sigma; F as applied)\n", sample.c_str(), d.tag.c_str());
        fprintf(sum, "# ctr charge qeta_lo qeta_hi npts chi2 ndf status n_abn n_fail3 at_limit step cap hold fmax slope60\n");
        int nbad = 0, nunits = 0;
        for (int ib = 0; ib < nctr; ++ib) {
            const std::string ctr = cbs[ib].tag;   // "_ctr<lo>_<hi>"
            for (int ic = 0; ic < 2; ++ic) {
                TH2* hn = S.data ? sumH(fin[ib], "h_pt2nd_vs_q_eta2nd" + ctr + "_" + sg[ic] + "_2mu4_sepr")
                                 : sumH(fin[ib], std::string("h_mc_pt_vs_q_eta_num_") + chg[ic]);
                TH2* hd = S.data ? sumH(fin[ib], "h_pt2nd_vs_q_eta2nd" + ctr + "_" + sg[ic] + "_mu4_sepr")
                                 : sumH(fin[ib], std::string("h_mc_pt_vs_q_eta_denom_") + chg[ic]);
                if (S.years.size() > 1) for (TH2* h : {hn, hd}) Mu4FineQEta::RequireAlignedQEta(h, "fit_pbpb_mu4_forms");
                std::vector<Split::Item> all;
                for (const auto& r : qr) {
                    const std::string base = S.data
                        ? "pt2nd_vs_q_eta2nd" + ctr + "_" + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided"
                        : "mc_pt_vs_q_eta" + ctr + "_" + chg[ic] + "_" + pairToSuffix(r);
                    TGraphAsymmErrors* g = Mu4FineQEta::MakeGraph(hn, hd, r, Mu4FineQEta::PtEdges(S.data), "g_" + base);
                    TGraphAsymmErrors* gx = S.data ? nullptr : Mu4FineQEta::SplitMCExcluded(g, r);   // D8: pp D28 list
                    TF1* f = MakeForm(d, "f_" + base);
                    const TF1* finv = d.twist ? invpt2_fit.at(base) : nullptr;
                    const int st = (g->GetN() >= f->GetNpar() + 1) ? FitForm(d, g, f, finv) : -99;   // fewer points than parameters + 1: not fitted
                    if (st != 0) ++nbad;
                    ++nunits;
                    if (d.tag == "fermi_invpt2") invpt2_fit[base] = f;
                    fout.cd(); g->Write(); f->Write();
                    if (gx && gx->GetN() > 0) gx->Write();
                    const Audit a = SlopeAudit(f, g);
                    const std::string lim = AltForms::AtLimit(f);
                    fprintf(sum, "%s %s %5.2f %5.2f %2d %9.3f %3d %4d %2d %2d %-14s %d %d %d %.4f %+.4f\n", ctr.substr(1).c_str(), chg[ic],
                            r.first, r.second, g->GetN(), f->GetChisquare(), f->GetNDF(), st,
                            st == -99 ? -1 : AltForms::NFail(f, g, 2.5), st == -99 ? -1 : AltForms::NFail(f, g, 3.0),
                            lim.c_str(), a.step, a.cap, a.hold, a.fmax, a.slope60);
                    all.push_back({r, g, nullptr, f, gx});
                }
                if (plot && want) {
                    const std::string pdir = kPlotBase + S.plot_sub + "/" + d.tag + "/" + ctr.substr(1) + "/";
                    Split::RequireDataArea(pdir);
                    const Split::SetStyle st = S.data
                        ? Split::SetStyle{Split::RatioKind::FitOverPts, Split::kDataColor, kBlue + 1, 20, "efficiency", "fit / data",
                                          S.leg_pts + "", "", "fit", Split::kChargeTex[ic], &DrawForm(d)}
                        : Split::SetStyle{Split::RatioKind::FitOverPts, Split::kMCColor, Split::kMCColor, 21, "#varepsilon_{MC}(mu4)", "fit / MC",
                                          S.leg_pts, "", "fit", Split::kChargeTex[ic], &DrawForm(d)};
                    Split::DrawSplitSet(pdir, std::string("eff_pt_in_q_eta_bins_") + chg[ic], sample + d.tag + ctr + chg[ic], qr, all, st);
                }
            }
        }
        fclose(sum);
        fout.Close();
        std::cout << "[pbpb_mu4] " << sample << " " << d.tag << ": " << nunits << " units, " << nbad << " not converged/not fitted -> " << fitout << std::endl;
    }
}
