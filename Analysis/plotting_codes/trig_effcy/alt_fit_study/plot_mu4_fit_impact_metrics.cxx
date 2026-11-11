// =================================================================================================
// plot_mu4_fit_impact_metrics.cxx -- per 0.1 q*eta slice, how much each single-muon mu4 fit form
// would bias what the analysis applies, weighted by where the SIGNAL muons are
// (docs/tracking/mu4_fine_q_eta_no_dr_scale.md D24).
//
//   w_i  = fraction of signal-leg muons of this (charge, q*eta slice) in the pT range of point i
//          (closure SIGNAL denominator, per-leg, MC weight: FillMCTrigEffClosure with
//          MCTRIGEFF_CLOSURE_LEG_SPECTRA=1), normalised over the points of the slice
//   d_i  = F(x_i) / y_i - 1, F = the fit AS APPLIED (Split::AppliedFit: held below the first point,
//          clamped to the fit range, capped at 1); y_i, sigma_i = the point and its mean y error
//   b    = sum_i w_i d_i                                   signed, pT-integrated bias
//   r^2  = sum_i w_i [d_i^2 - (sigma_i / y_i)^2]           mismodelling spread above the statistical floor
//   sigma_b = sqrt(sum_i w_i^2 (sigma_i / y_i)^2)          (point errors only, fit correlations ignored)
// The same w_i are used for data and MC (the crossx data are corrected for the same signal muons).
// TWO VARIANTS (argument `high_pt`):
//   false: w_i = signal-leg weights over ALL points  -> the pT-integrated impact (low-pT dominated)
//   true : only the points with lower edge >= 8 GeV (the 4 high-pT bins), EQUAL weights w_i = 1/4 -> is the
//          high-pT SHAPE, which propagates into the pair-pT dependence of crossx / R_AA, mismodelled?
//
// Forms: nominal erf x [1 + c L]; D21 Fermi x [1 + c1 L + c2 L^2]; D22 erf x [1 + b u + d u^2];
// D22 erf x monotonic quadratic in L. Inputs: the existing fit files; nothing is refitted.
// Outputs (diagnosis, PNG only):
//   plots/pp_trigger_efficiency/mu4/fit_form_impact_metrics/overlay_<chg>.png  (2x2: {b, r^2} x {data, MC}, forms overlaid)
//   .../per_form/<metric>_<sample>_<chg>.png                                    (4 subplots, one per form, one y range)
//   pp_2024/trig_eff_alt_fit_study/fit_impact_metrics.txt
// Usage: root -l -b -q 'plot_mu4_fit_impact_metrics.cxx+'   (from Analysis/plotting_codes/trig_effcy/alt_fit_study/)
// =================================================================================================
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

#include <array>
#include <TArrow.h>
#include <TGraphErrors.h>
#include <TH2D.h>

namespace Impact {

const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/";
const std::string kMCFit = kDA + "pythia_fullsim_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full";
const std::string kDataNom = kDA + "dimuon_data/pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit.root";
const std::string kDataAlt = kDA + "dimuon_data/pp_2024/trig_eff_alt_fit_study/single_mu_effcy_pT_fit_";
const std::string kSpectra = kDA + "pythia_fullsim_full_sample/mc_trig_eff/closure/mc_trig_eff_closure_pp24_full_signal_leg_spectra.root";
const std::string kPlotsBase = kDA + "dimuon_data/plots/pp_trigger_efficiency/mu4/fit_form_impact_metrics/";
const std::string kTableBase = kDA + "dimuon_data/pp_2024/trig_eff_alt_fit_study/fit_impact_metrics";
constexpr double kHighPtMin = 8.0;   // = the first of the 4 log high-pT edges (Mu4FineQEta, D13)
bool gHighPt = false;

struct FormDef { std::string tag, label; Color_t col; Style_t mk; };
// D27 (user 2026-11-10): the comparison's reference ("nominal") is Fermi x [1 + c L]; erf x [1 + c L] (the form the
// analysis currently APPLIES, tag "" = the analysis fit files) is alternative 1.
const std::vector<FormDef> kForms = {
    {"fermi_linlog",     "nominal: Fermi #times [1 + c L]",                       kBlack,      20},
    {"",                 "alt. 1: erf #times [1 + c L]",                          kOrange + 7, 34},
    {"fermi_poly2log",   "alt. 2: Fermi #times [1 + c_{1}L + c_{2}L^{2}]",        kBlue + 1,   21},
    {"invpt2",           "alt. 3: erf #times [1 + b u + d u^{2}], u = p_{0}/p_{T}", kRed + 1,  22},
    {"logquad_monotone", "alt. 4: erf #times monotonic quadratic in L",           kGreen + 2,  33},
    // D30 (user 2026-11-10): Fermi versions of alt. 3 / alt. 4, for the pairwise erf-vs-Fermi comparison
    {"fermi_invpt2",           "alt. 5: Fermi #times [1 + b u + d u^{2}]",         kMagenta + 1, 23},
    {"fermi_logquad_monotone", "alt. 6: Fermi #times monotonic quadratic in L",    kAzure + 1,   29},
};
// erf vs Fermi pairs (index into kForms): same plateau term, different turn-on
const std::vector<std::array<int, 2>> kErfFermiPairs = {{1, 0}, {3, 5}, {4, 6}};
const std::vector<std::string> kPairTitle = {"[1 + c L]", "[1 + b u + d u^{2}], u = p_{0}/p_{T}", "monotonic quadratic in L"};
const char* kChg[2] = {"muplus", "muminus"};
const char* kSign[2] = {"sign1", "sign2"};
const char* kChgTex[2] = {"#mu^{+}", "#mu^{-}"};

TFile* Open(const std::string& p) { return Split::Open(p); }
std::vector<int> AllForms() { std::vector<int> v; for (size_t i = 0; i < kForms.size(); ++i) v.push_back((int)i); return v; }

std::string FitFile(bool data, const FormDef& f)
{
    if (data) return f.tag.empty() ? kDataNom : kDataAlt + f.tag + ".root";
    return kMCFit + (f.tag.empty() ? "" : "_" + f.tag) + ".root";
}
std::string Base(bool data, int ic, const std::pair<float, float>& r)
{
    return data ? std::string("pt2nd_vs_q_eta2nd_") + kSign[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided"
                : std::string("mc_pt_vs_q_eta_") + kChg[ic] + "_" + pairToSuffix(r);
}

struct Val { double b = 0, eb = 0, r2 = 0, chi2ndf = 0; int nA = 0, nB = 0; };   // problematic points (Split::ProblemType, D29), all pT: nA = type 1 (>1%, >3 sigma), nB = type 2 (>1%, 2.5-3 sigma)
// [sample 0=data 1=MC][charge][form][slice]
using Table = std::vector<std::vector<std::vector<std::vector<Val>>>>;

Val Metrics(const TGraphAsymmErrors* g, const TF1* f, const TH2D* spec, const std::pair<float, float>& r, const std::string& what)
{
    const int jy0 = spec->GetYaxis()->FindFixBin(r.first + 1e-4), jy1 = spec->GetYaxis()->FindFixBin(r.second - 1e-4);
    std::vector<double> w(g->GetN(), 0.);
    double sw = 0.;
    for (int i = 0; i < g->GetN(); ++i) {
        const double lo = g->GetX()[i] - g->GetErrorXlow(i), hi = g->GetX()[i] + g->GetErrorXhigh(i);
        if (i > 0) {
            const double plo = g->GetX()[i - 1] + g->GetErrorXhigh(i - 1);
            if (std::fabs(plo - lo) > 1e-3) throw std::runtime_error(what + ": graph x ranges are not contiguous");
        }
        // spectrum bins are much finer than any point; a bin is assigned by its centre
        for (int ix = 1; ix <= spec->GetNbinsX(); ++ix) {
            const double c = spec->GetXaxis()->GetBinCenter(ix);
            if (c < lo || c >= hi) continue;
            for (int jy = jy0; jy <= jy1; ++jy) w[i] += spec->GetBinContent(ix, jy);
        }
        if (gHighPt) w[i] = lo >= kHighPtMin - 1e-6 ? 1.0 : 0.0;
        sw += w[i];
    }
    if (sw <= 0.) throw std::runtime_error(what + ": no signal muons in this slice");
    Val v;
    v.chi2ndf = f->GetNDF() > 0 ? f->GetChisquare() / f->GetNDF() : 0.;
    for (int i = 0; i < g->GetN(); ++i) { const int t = Split::ProblemType(f, g, i); v.nA += t == 1; v.nB += t == 2; }
    double vb = 0.;
    for (int i = 0; i < g->GetN(); ++i) {
        const double y = g->GetY()[i];
        if (w[i] <= 0.) continue;
        if (y <= 0.) throw std::runtime_error(what + ": signal-weighted point with y <= 0");
        const double wi = w[i] / sw, d = Split::AppliedFit(f, g, g->GetX()[i]) / y - 1.;
        const double e = 0.5 * (g->GetErrorYlow(i) + g->GetErrorYhigh(i)) / y;
        v.b += wi * d; v.r2 += wi * (d * d - e * e); vb += wi * wi * e * e;
    }
    v.eb = std::sqrt(vb);
    return v;
}

// y range that holds most values: [5th, 95th] percentile over all forms and both charges (zero kept in view),
// padded; the rest (<= ~10 %) are drawn as arrows at the edge with their value
void RobustRange(std::vector<double> v, double& lo, double& hi)
{
    std::sort(v.begin(), v.end());
    auto q = [&](double p) { return v[(size_t)std::lround(p * (v.size() - 1))]; };
    lo = std::min(0., q(0.05)); hi = std::max(0., q(0.95));
    const double s = hi - lo; lo -= 0.12 * s; hi += 0.12 * s;
}

// one panel: metric vs q*eta for the given forms; x offsets separate overlaid forms
void DrawPanel(const Table& T, int is, int ic, int metric, const std::vector<int>& forms, const std::vector<std::pair<float, float>>& qr,
               double ylo, double yhi, const char* ytitle, std::vector<TObject*>& keep, TLegend* leg)
{
    TH1F* fr = gPad->DrawFrame(-2.45, ylo, 2.25, yhi);
    fr->GetXaxis()->SetTitle("q#upoint#eta"); fr->GetYaxis()->SetTitle(ytitle);
    for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(20); a->SetTitleSize(23); }
    fr->GetYaxis()->SetTitleOffset(1.9); fr->GetXaxis()->SetTitleOffset(1.2);
    const double yref = metric == 2 ? 1. : 0.;
    auto* z = new TLine(-2.45, yref, 2.25, yref); z->SetLineStyle(2); z->SetLineColor(kGray + 2); z->Draw(); keep.push_back(z);
    const double dx = forms.size() > 1 ? 0.018 : 0.;
    for (size_t kf = 0; kf < forms.size(); ++kf) {
        const int f = forms[kf];
        auto* g = new TGraphErrors();
        for (size_t k = 0; k < qr.size(); ++k) {
            const Val& v = T[is][ic][f][k];
            const double x = 0.5 * (qr[k].first + qr[k].second) + (kf - 0.5 * (forms.size() - 1)) * dx;
            const double y = metric == 0 ? 100. * v.b : metric == 1 ? 1e4 * v.r2 : v.chi2ndf;
            const double ey = metric == 0 ? 100. * v.eb : 0.;
            if (y > yhi || y < ylo) {   // outlier: arrow at the edge, value printed beside it
                const bool up = y > yhi;
                const double y0 = up ? yhi - 0.16 * (yhi - ylo) : ylo + 0.16 * (yhi - ylo), y1 = up ? yhi - 0.01 * (yhi - ylo) : ylo + 0.01 * (yhi - ylo);
                auto* a = new TArrow(x, y0, x, y1, 0.008, "|>"); a->SetLineColor(kForms[f].col); a->SetFillColor(kForms[f].col); a->SetLineWidth(2); a->Draw();
                TLatex t; t.SetTextFont(43); t.SetTextSize(14); t.SetTextColor(kForms[f].col); t.SetTextAngle(90); t.SetTextAlign(up ? 32 : 12);
                t.DrawLatex(x + 0.012, y0, Form("%.3g", y));
                keep.push_back(a);
                continue;
            }
            const int n = g->GetN(); g->SetPoint(n, x, y); g->SetPointError(n, 0., ey);
        }
        g->SetMarkerStyle(kForms[f].mk); g->SetMarkerColor(kForms[f].col); g->SetLineColor(kForms[f].col);
        g->SetMarkerSize(kForms[f].mk == 33 ? 1.3 : 0.9);
        g->Draw("PZ same"); keep.push_back(g);
        if (leg) leg->AddEntry(g, kForms[f].label.c_str(), "P");
    }
}

}  // namespace Impact

void plot_mu4_fit_impact_metrics(bool high_pt = false)
{
    using namespace Impact;
    gHighPt = high_pt;
    const std::string kPlots = kPlotsBase + (high_pt ? "high_pt_gt8_equal_weight/" : "signal_weighted_all_pt/");
    const std::string kTable = kTableBase + (high_pt ? "_high_pt_gt8_equal_weight.txt" : "_signal_weighted_all_pt.txt");
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::RequireDataArea(kPlots);

    TFile* fs = Open(kSpectra);
    MCTrigEffBinning::CheckStamp(fs, "impact metrics (signal-leg spectra)");
    if (MCTrigEffBinning::IsTruth()) throw std::runtime_error("impact metrics: reco binning space only");
    std::cout << "  " << Split::Get<TNamed>(fs, "provenance")->GetTitle() << std::endl;
    const TH2D* spec[2] = {Split::Get<TH2D>(fs, "h_signal_leg_pt_vs_q_eta_muplus"), Split::Get<TH2D>(fs, "h_signal_leg_pt_vs_q_eta_muminus")};

    const auto& qr = Mu4FineQEta::Ranges();
    Table T(2, std::vector<std::vector<std::vector<Val>>>(2, std::vector<std::vector<Val>>(kForms.size())));
    for (int is = 0; is < 2; ++is) {
        const bool data = is == 0;
        std::vector<TFile*> ff;
        for (const auto& F : kForms) {
            TFile* f = Open(FitFile(data, F));
            if (!Mu4FineQEta::IsStamped(f)) throw std::runtime_error(std::string("not 0.1 q*eta stamped: ") + f->GetName());
            ff.push_back(f);
        }
        for (int ic = 0; ic < 2; ++ic)
            for (size_t f = 0; f < kForms.size(); ++f)
                for (const auto& r : qr) {
                    const std::string b = Base(data, ic, r);
                    auto* g = Split::Get<TGraphAsymmErrors>(ff[f], "g_" + b);
                    auto* fn = Split::Get<TF1>(ff[f], "f_" + b);
                    // every form must be judged on the SAME points
                    auto* g0 = Split::Get<TGraphAsymmErrors>(ff[0], "g_" + b);
                    if (g->GetN() != g0->GetN()) throw std::runtime_error("points differ between forms: " + b);
                    for (int i = 0; i < g->GetN(); ++i)
                        if (std::fabs(g->GetY()[i] - g0->GetY()[i]) > 1e-9 || std::fabs(g->GetX()[i] - g0->GetX()[i]) > 1e-6)
                            throw std::runtime_error("points differ between forms: " + b);
                    T[is][ic][f].push_back(Metrics(g, fn, spec[ic], r, b));
                }
    }

    // ---- table
    FILE* out = fopen(kTable.c_str(), "w");
    if (!out) throw std::runtime_error("cannot write " + kTable);
    if (high_pt) fprintf(out, "# per 0.1 q*eta slice: b [%%] +- sigma_b [%%], r^2 [%%^2]; points with pT >= %g GeV only, equal weights\n", kHighPtMin);
    else fprintf(out, "# per 0.1 q*eta slice: b [%%] +- sigma_b [%%], r^2 [%%^2]; w_i = signal-leg pT spectrum (%s)\n", kSpectra.c_str());
    fprintf(out, "# forms: 0 nominal Fermi x [1+cL] | 1 erf x [1+cL] (applied by the analysis) | 2 Fermi x [1+c1L+c2L^2] | 3 erf x [1+bu+du^2] | 4 erf x monotone quad(L) | 5 Fermi x [1+bu+du^2] | 6 Fermi x monotone quad(L)\n");
    for (int is = 0; is < 2; ++is)
        for (int ic = 0; ic < 2; ++ic) {
            fprintf(out, "\n## %s %s\n%-12s", is == 0 ? "data" : "MC", kChg[ic], "q*eta");
            for (size_t f = 0; f < kForms.size(); ++f) fprintf(out, "   b%zu [%%]          r2_%zu", f, f);
            fprintf(out, "\n");
            for (size_t k = 0; k < qr.size(); ++k) {
                fprintf(out, "[%5.1f,%5.1f]", qr[k].first, qr[k].second);
                for (size_t f = 0; f < kForms.size(); ++f) { const Val& v = T[is][ic][f][k]; fprintf(out, " %7.2f +- %5.2f %8.2f", 100 * v.b, 100 * v.eb, 1e4 * v.r2); }
                fprintf(out, "\n");
            }
            fprintf(out, "%-12s", "sum|b|,sumr2");
            for (size_t f = 0; f < kForms.size(); ++f) {
                double sb = 0, sr = 0;
                for (const auto& v : T[is][ic][f]) { sb += std::fabs(v.b); sr += std::max(0., v.r2); }
                fprintf(out, " %7.2f          %8.2f", 100 * sb, 1e4 * sr);
            }
            fprintf(out, "\n");
        }
    fclose(out);
    std::cout << "  table -> " << kTable << std::endl;

    // ---- y ranges: one per (metric, sample), shared by both charges, all forms, both layouts
    double ylo[2][2], yhi[2][2];
    for (int m = 0; m < 2; ++m)
        for (int is = 0; is < 2; ++is) {
            std::vector<double> v;
            for (int ic = 0; ic < 2; ++ic)
                for (size_t f = 0; f < kForms.size(); ++f)
                    for (const auto& x : T[is][ic][f]) v.push_back(m == 0 ? 100. * x.b : 1e4 * x.r2);
            RobustRange(v, ylo[m][is], yhi[m][is]);
        }
    const char* mt[2] = {"b = #Sigma_{i} w_{i} (F/y_{i} #minus 1)  [%]", "r^{2} = #Sigma_{i} w_{i} [(F/y_{i} #minus 1)^{2} #minus (#sigma_{i}/y_{i})^{2}]  [%^{2}]"};
    const char* mtag[2] = {"b", "r2"};
    const char* stex[2] = {"pp 2024 data (tag-and-probe)", "Pythia 8 full simulation"};
    const char* stag[2] = {"data", "mc"};
    const char* wtex = high_pt ? "p_{T} > 8 GeV points, w_{i} = 1/4" : "w_{i} = signal-muon p_{T} spectrum";
    gSystem->mkdir((kPlots + "per_form/").c_str(), kTRUE);

    for (int ic = 0; ic < 2; ++ic) {
        // (1) overlay: 2x2 {b, r^2} x {data, MC}
        {
            std::vector<TObject*> keep;
            TCanvas c(Form("ov_%d", ic), "", 2000, 1300);
            c.Divide(2, 2, 0.002, 0.002);
            for (int m = 0; m < 2; ++m)
                for (int is = 0; is < 2; ++is) {
                    c.cd(1 + 2 * m + is);
                    gPad->SetMargin(0.12, 0.03, 0.13, 0.10);
                    TLegend* leg = nullptr;
                    if (m == 0 && is == 1) {
                        leg = new TLegend(0.14, 0.70, 0.97, 0.89); leg->SetNColumns(2);
                        leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite); leg->SetTextFont(43); leg->SetTextSize(17);
                    }
                    double hi = yhi[m][is];
                    if (leg) hi = ylo[m][is] + (hi - ylo[m][is]) / 0.72;   // room for the legend above the points
                    DrawPanel(T, is, ic, m, AllForms(), qr, ylo[m][is], hi, mt[m], keep, leg);
                    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(20);
                    t.DrawLatex(0.12, 0.93, Form("%s, %s, Tight muons, %s", stex[is], kChgTex[ic], wtex));
                    if (leg) { leg->Draw(); keep.push_back(leg); }
                }
            c.SaveAs((kPlots + "overlay_" + kChg[ic] + ".png").c_str());
            for (auto* o : keep) delete o;
        }
        // (2) per form: one PNG per (metric, sample), 4 subplots, one y range
        for (int m = 0; m < 2; ++m)
            for (int is = 0; is < 2; ++is) {
                std::vector<TObject*> keep;
                TCanvas c(Form("pf_%d_%d_%d", ic, m, is), "", 2700, 1950);
                c.Divide(3, 3, 0.002, 0.002);   // 7 forms: ncols = ceil(sqrt 7) = 3
                for (size_t f = 0; f < kForms.size(); ++f) {
                    c.cd(1 + f);
                    gPad->SetMargin(0.12, 0.03, 0.13, 0.10);
                    DrawPanel(T, is, ic, m, {(int)f}, qr, ylo[m][is], yhi[m][is], mt[m], keep, nullptr);
                    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(20);
                    t.DrawLatex(0.12, 0.93, Form("%s, %s, %s:  %s", stex[is], kChgTex[ic], wtex, kForms[f].label.c_str()));
                }
                c.SaveAs((kPlots + "per_form/" + mtag[m] + "_" + stag[is] + "_" + kChg[ic] + ".png").c_str());
                for (auto* o : keep) delete o;
            }
    }

    // ---- chi^2/ndf vs q*eta (weighting-independent: written once, from the all-pT run) and the D25 counts
    if (!high_pt) {
        const std::string dch = kPlotsBase + "chi2_ndf/";
        gSystem->mkdir((dch + "per_form/").c_str(), kTRUE);
        double clo[2], chi[2];
        for (int is = 0; is < 2; ++is) {
            std::vector<double> v;
            for (int ic = 0; ic < 2; ++ic) for (size_t f = 0; f < kForms.size(); ++f) for (const auto& x : T[is][ic][f]) v.push_back(x.chi2ndf);
            RobustRange(v, clo[is], chi[is]);
            clo[is] = 0.;   // chi^2/ndf >= 0
        }
        const char* ct = "#chi^{2}/ndf of the fit";
        for (int ic = 0; ic < 2; ++ic) {
            {
                std::vector<TObject*> keep;
                TCanvas c(Form("ch_%d", ic), "", 2000, 700);
                c.Divide(2, 1, 0.002, 0.002);
                for (int is = 0; is < 2; ++is) {
                    c.cd(1 + is); gPad->SetMargin(0.10, 0.03, 0.13, 0.10);
                    TLegend* leg = nullptr;
                    if (is == 1) {
                        leg = new TLegend(0.12, 0.70, 0.97, 0.89); leg->SetNColumns(2);
                        leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite); leg->SetTextFont(43); leg->SetTextSize(17);
                    }
                    const double hi = leg ? clo[is] + (chi[is] - clo[is]) / 0.72 : chi[is];
                    DrawPanel(T, is, ic, 2, AllForms(), qr, clo[is], hi, ct, keep, leg);
                    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(20);
                    t.DrawLatex(0.10, 0.93, Form("%s, %s, Tight muons", stex[is], kChgTex[ic]));
                    if (leg) { leg->Draw(); keep.push_back(leg); }
                }
                c.SaveAs((dch + "overlay_" + kChg[ic] + ".png").c_str());
                for (auto* o : keep) delete o;
            }
            for (int is = 0; is < 2; ++is) {
                std::vector<TObject*> keep;
                TCanvas c(Form("chp_%d_%d", ic, is), "", 2700, 1950);
                c.Divide(3, 3, 0.002, 0.002);
                for (size_t f = 0; f < kForms.size(); ++f) {
                    c.cd(1 + f); gPad->SetMargin(0.12, 0.03, 0.13, 0.10);
                    DrawPanel(T, is, ic, 2, {(int)f}, qr, clo[is], chi[is], ct, keep, nullptr);
                    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(20);
                    t.DrawLatex(0.12, 0.93, Form("%s, %s:  %s", stex[is], kChgTex[ic], kForms[f].label.c_str()));
                }
                c.SaveAs((dch + "per_form/chi2_" + stag[is] + "_" + kChg[ic] + ".png").c_str());
                for (auto* o : keep) delete o;
            }
        }
        // PAIRWISE erf vs Fermi (D30): per charge, 3 columns (plateau term) x 2 rows (data, MC), chi^2/ndf vs q*eta, the two
        // turn-ons overlaid; the slice counts of problematic points in each panel's legend
        auto slices = [&](int is, int ic, int f, int& s1, int& s2, int& p1, int& p2) {
            s1 = s2 = p1 = p2 = 0;
            for (const auto& v : T[is][ic][f]) { s1 += v.nA > 0; s2 += (v.nA + v.nB) > 0; p1 += v.nA; p2 += v.nB; }
        };
        for (int ic = 0; ic < 2; ++ic) {
            std::vector<TObject*> keep;
            TCanvas c(Form("pw_%d", ic), "", 2700, 1300);
            c.Divide(3, 2, 0.002, 0.002);
            for (int is = 0; is < 2; ++is)
                for (size_t kp = 0; kp < kErfFermiPairs.size(); ++kp) {
                    c.cd(1 + kp + 3 * is); gPad->SetMargin(0.12, 0.03, 0.13, 0.10);
                    const auto& pr = kErfFermiPairs[kp];
                    std::vector<double> v;
                    for (int jc = 0; jc < 2; ++jc) for (int f : pr) for (const auto& x : T[is][jc][f]) v.push_back(x.chi2ndf);
                    double lo, hi; RobustRange(v, lo, hi); lo = 0.;
                    hi = lo + (hi - lo) / 0.70;   // room for the legend
                    auto* leg = new TLegend(0.14, 0.72, 0.97, 0.89);
                    leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite); leg->SetTextFont(43); leg->SetTextSize(17);
                    DrawPanel(T, is, ic, 2, {pr[0], pr[1]}, qr, lo, hi, ct, keep, nullptr);
                    // legend: turn-on, then slices with >= 1 type-1 point / points of type 1 + type 2
                    for (int f : pr) {
                        int s1, s2, p1, p2; slices(is, ic, f, s1, s2, p1, p2);
                        auto* gm = new TGraph(); gm->SetMarkerStyle(kForms[f].mk); gm->SetMarkerColor(kForms[f].col); gm->SetMarkerSize(1.1); keep.push_back(gm);
                        leg->AddEntry(gm, Form("%s:  type-1 pts %d in %d slices, + 2.5#minus3#sigma pts %d", f == pr[0] ? "erf" : "Fermi", p1, s1, p2), "P");
                    }
                    leg->Draw(); keep.push_back(leg);
                    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(19);
                    t.DrawLatex(0.12, 0.93, Form("%s, %s:  turn-on #times %s", stex[is], kChgTex[ic], kPairTitle[kp].c_str()));
                }
            c.SaveAs((dch + "pairwise_erf_vs_fermi_" + kChg[ic] + ".png").c_str());
            for (auto* o : keep) delete o;
        }
        // counts: slices (of 44 per charge) with >= 1 problematic point
        const std::string tc = kTableBase + "_problem_points.txt";
        FILE* o2 = fopen(tc.c_str(), "w");
        if (!o2) throw std::runtime_error("cannot write " + tc);
        fprintf(o2, "# D29 problematic points (MC points excluded as mis-simulation, D28, are not fitted and not counted):\n");
        fprintf(o2, "#   type 1 = |F/y-1| > 1%% and > 3 sigma; type 2 = |F/y-1| > 1%% and 2.5 < n_sigma <= 3 (added by a 2.5 sigma threshold)\n");
        fprintf(o2, "# per form and charge: slices (of 44) with >= 1 type-1 point | with >= 1 type-1 or type-2 point (2.5 sigma); total type-1, type-2 points\n");
        for (int is = 0; is < 2; ++is)
            for (size_t f = 0; f < kForms.size(); ++f) {
                fprintf(o2, "%-5s %-23s", is == 0 ? "data" : "MC", kForms[f].tag.empty() ? "erf_linlog" : kForms[f].tag.c_str());
                for (int ic = 0; ic < 2; ++ic) {
                    int s1, s2, p1, p2; slices(is, (int)ic, (int)f, s1, s2, p1, p2);
                    fprintf(o2, "  %s: slices >3sig %2d >2.5sig %2d | points type1 %3d type2 %3d", kChg[ic], s1, s2, p1, p2);
                }
                fprintf(o2, "\n");
            }
        fprintf(o2, "\n# erf vs Fermi pairs (D30), both charges summed: type-1 points / slices with type 1 | chi2/ndf median, sum\n");
        for (int is = 0; is < 2; ++is)
            for (size_t kp = 0; kp < kErfFermiPairs.size(); ++kp)
                for (int f : kErfFermiPairs[kp]) {
                    int P1 = 0, S1 = 0, P2 = 0, S2 = 0; std::vector<double> c2;
                    for (int ic = 0; ic < 2; ++ic) {
                        int s1, s2, p1, p2; slices(is, ic, f, s1, s2, p1, p2); P1 += p1; S1 += s1; P2 += p2; S2 += s2;
                        for (const auto& v : T[is][ic][f]) c2.push_back(v.chi2ndf);
                    }
                    std::sort(c2.begin(), c2.end());
                    double s = 0; for (int ic = 0; ic < 2; ++ic) for (const auto& v : T[is][ic][f]) s += v.chi2ndf;
                    int better = 0;
                    const int other = f == kErfFermiPairs[kp][0] ? kErfFermiPairs[kp][1] : kErfFermiPairs[kp][0];
                    for (int ic = 0; ic < 2; ++ic) for (size_t k = 0; k < qr.size(); ++k) better += T[is][ic][f][k].chi2ndf < T[is][ic][other][k].chi2ndf;
                    fprintf(o2, "%-5s %-25s %-6s type1 %3d in %2d slices | +type2 %3d (slices >2.5sig %2d) | chi2/ndf median %6.2f mean %6.2f | lower chi2/ndf in %2d/88\n",
                            is == 0 ? "data" : "MC", kPairTitle[kp].c_str(), f == kErfFermiPairs[kp][0] ? "erf" : "Fermi", P1, S1, P2, S2,
                            c2[c2.size() / 2], s / c2.size(), better);
                }
        fprintf(o2, "\n# per slice (n1,n2) per form 0..6 (Fermi-lin, erf-lin, Fermi-quad, erf-invpt2, erf-logquad, Fermi-invpt2, Fermi-logquad), mu+ | mu-\n");
        for (int is = 0; is < 2; ++is) {
            fprintf(o2, "## %s\n", is == 0 ? "data" : "MC");
            for (size_t k = 0; k < qr.size(); ++k) {
                fprintf(o2, "[%5.1f,%5.1f]", qr[k].first, qr[k].second);
                for (int ic = 0; ic < 2; ++ic) {
                    fprintf(o2, "  ");
                    for (size_t f = 0; f < kForms.size(); ++f) fprintf(o2, " (%d,%d)", T[is][ic][f][k].nA, T[is][ic][f][k].nB);
                    if (ic == 0) fprintf(o2, "  |");
                }
                fprintf(o2, "\n");
            }
        }
        fclose(o2);
        std::cout << "  problem-point table -> " << tc << std::endl;
    }
}
