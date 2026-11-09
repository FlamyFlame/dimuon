// =================================================================================================
// fit_plot_mu4_alt_forms.cxx -- two more ALTERNATIVE turn-on forms for the pp24 single-muon mu4 efficiency
// (doc mu4_fine_q_eta_no_dr_scale.md D22, user 2026-11-09), data + MC, plots full + 6-PNG split:
//
//   invpt2 : eps = 0.5 P [1 + erf((pT-m)/(sqrt2 s))] * [1 + b u + d u^2],        u = p0/pT
//            (the plateau saturates to P as pT -> inf; the kappa/pT edge shift of R4 is linear in 1/pT)
//   logquad: eps = 0.5 P [1 + erf((pT-m)/(sqrt2 s))] * [1 + a (L - L_v)^2],      L = ln(1 + (pT-p0)/p0)
//            with the vertex L_v OUTSIDE [0, L(pT_max)]: monotonic over the fitted range. The allowed set
//            is two disjoint intervals, so each graph is fitted twice (vertex below / above the range) and
//            the lower chi2 is kept.
// As nominal: the same num/den 2D hists, 0.1 q*eta bins and live pT grouping (Mu4FineQEta), fit range
// [p0, 60] with p0 = data 4 GeV / MC 4.5 GeV (D8/D9/D11), option EX0, multi-start (lowest chi2 among
// converged), the fit drawn and compared as applied (Split::AppliedFit). Erf limits as nominal
// (m [0,10], s [0.01,50], P [0.5,1.2]); b, d in [-1, 1]; a in [-0.5, 0.5]; L_v within 5 units of the range.
// Outputs: fits  pp_2024/trig_eff_alt_fit_study/single_mu_effcy_pT_fit_<form>.root,
//                mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full_<form>.root
//          plots plots/pp_trigger_efficiency/mu4/alt_fit_erf_<invpt2|logquad_monotone>/{data_pp24,mc_pp24_full}/ (+ split/)
//          summaries pp_2024/trig_eff_alt_fit_study/<form>_vs_nominal_summary.txt
// Usage  : root -l -b -q 'fit_plot_mu4_alt_forms.cxx+'   (from Analysis/plotting_codes/trig_effcy/alt_fit_study/)
// =================================================================================================
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace AltForms {

const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/";
const std::string kDataIn  = kDA + "dimuon_data/pp_2024/histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid.root";
const std::string kMCIn    = kDA + "pythia_fullsim_full_sample/mc_trig_eff/hists/mc_trig_eff_hists_pp24_full.root";
const std::string kDataNomFit = kDA + "dimuon_data/pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit.root";
const std::string kMCNomFit   = kDA + "pythia_fullsim_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full.root";
const std::string kStudyDir   = kDA + "dimuon_data/pp_2024/trig_eff_alt_fit_study/";
const std::string kMCFitDir   = kDA + "pythia_fullsim_full_sample/mc_trig_eff/singles_fits/";
const std::string kPlotBase   = kDA + "dimuon_data/plots/pp_trigger_efficiency/mu4/";
const double kPtMax = 60.0;

const std::string kErf = "[2]*0.5*(1.0+TMath::Erf((x-[0])/(sqrt(2.0)*[1])))";
std::string Lexpr(double p0) { return Form("TMath::Log(1.0+(x-%g)/%g)", p0, p0); }

enum class Kind { InvPt2, LogQuad };
std::string Tag(Kind k) { return k == Kind::InvPt2 ? "invpt2" : "logquad_monotone"; }
std::string Formula(Kind k, double p0)
{
    if (k == Kind::InvPt2) return kErf + Form("*(1.0+[3]*(%g/x)+[4]*(%g/x)*(%g/x))", p0, p0, p0);
    const std::string L = Lexpr(p0);
    return kErf + "*(1.0+[3]*(" + L + "-[4])*(" + L + "-[4]))";
}
const Split::FitForm& FormOf(Kind k)
{
    static const Split::FitForm inv{
        {"#varepsilon(p_{T}) = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))]", "    #times [1 + b u + d u^{2}],  u = %g / p_{T}"},
        [](const TF1* t) {
            if (std::string(t->GetTitle()) != Formula(Kind::InvPt2, t->GetXmin())) throw std::runtime_error(std::string("alt_forms: ") + t->GetName() + " is not invpt2");
        },
        {{"P", 2, "%.3f"}, {"m [GeV]", 0, "%.2f"}, {"s [GeV]", 1, "%.2f"}, {"b", 3, "%.3f"}, {"d", 4, "%.3f"}}};
    static const Split::FitForm lq{
        {"#varepsilon(p_{T}) = 0.5 P [1 + erf((p_{T}-m)/(#sqrt{2}s))]", "    #times [1 + a (L - L_{v})^{2}],  L = ln(1 + (p_{T}-%g)/%g)",
         "    L_{v} outside the fitted L range (monotonic)"},
        [](const TF1* t) {
            if (std::string(t->GetTitle()) != Formula(Kind::LogQuad, t->GetXmin())) throw std::runtime_error(std::string("alt_forms: ") + t->GetName() + " is not logquad");
        },
        {{"P", 2, "%.3f"}, {"m [GeV]", 0, "%.2f"}, {"s [GeV]", 1, "%.2f"}, {"a", 3, "%.3f"}, {"L_{v}", 4, "%.2f"}}};
    return k == Kind::InvPt2 ? inv : lq;
}

TF1* MakeTF1(Kind k, const std::string& name, double p0)
{
    auto* f = new TF1(name.c_str(), Formula(k, p0).c_str(), p0, kPtMax);
    f->SetParLimits(0, 0, 10);
    f->SetParLimits(1, 0.01, 50);
    f->SetParLimits(2, 0.5, 1.2);
    if (k == Kind::InvPt2) { f->SetParLimits(3, -1, 1); f->SetParLimits(4, -1, 1); }
    else                   { f->SetParLimits(3, -0.5, 0.5); }   // L_v limits set per branch in FitBestK
    return f;
}

// multi-start (as Mu4FineQEta::FitBest): erf starts x shape starts; logquad: both vertex branches
int FitBestK(Kind k, TGraphAsymmErrors* g, TF1* f, double p0)
{
    const std::string opt = Mu4FineQEta::FitOption();
    const double Lmax = std::log(1.0 + (kPtMax - p0) / p0);
    std::vector<std::pair<double, double>> lv_ranges = {{0., 0.}};
    if (k == Kind::LogQuad) lv_ranges = {{-5.0, 0.0}, {Lmax, Lmax + 5.0}};
    double best = 1e300, best_any = 1e300;
    std::vector<double> bp, ap; std::pair<double, double> blv{0, 0}, alv{0, 0}; int any_st = -1;
    for (const auto& lv : lv_ranges) {
        if (k == Kind::LogQuad) f->SetParLimits(4, lv.first, lv.second);
        for (double P : {0.6, 0.75, 0.9, 1.0})
            for (double m : {1., 3., 4., 5.})
                for (double sg : {0.5, 1., 2.5})
                    for (double sh : {0.0, 0.05}) {
                        if (k == Kind::InvPt2) f->SetParameters(m, sg, P, -sh, 0.);
                        else f->SetParameters(m, sg, P, sh, lv.first < 0 ? -1.0 : Lmax + 1.0);
                        const int st = g->Fit(f, (opt + "N").c_str());
                        const double c2 = f->GetChisquare();
                        if (st == 0 && c2 < best) { best = c2; bp.assign(f->GetParameters(), f->GetParameters() + 5); blv = lv; }
                        if (c2 < best_any) { best_any = c2; any_st = st; ap.assign(f->GetParameters(), f->GetParameters() + 5); alv = lv; }
                    }
    }
    const bool ok = !bp.empty();
    const std::vector<double>& par = ok ? bp : ap;
    if (k == Kind::LogQuad) { const auto& lv = ok ? blv : alv; f->SetParLimits(4, lv.first, lv.second); }
    f->SetParameters(par.data());
    if (g->Fit(f, opt.c_str()) != 0) { f->SetParameters(par.data()); f->SetChisquare(ok ? best : best_any); }
    g->GetListOfFunctions()->Clear();
    return ok ? 0 : any_st;
}

int NFail(const TF1* f, const TGraphAsymmErrors* g)   // D18 test: |F/p - 1| > 1 % and > 3 sigma, F as applied
{
    int n = 0;
    for (int i = 0; i < g->GetN(); ++i) {
        const double y = g->GetY()[i];
        if (y <= 0) continue;
        const double F = Split::AppliedFit(f, g, g->GetX()[i]);
        const double e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
        n += std::fabs(F / y - 1) > 0.01 && std::fabs(F - y) / e > 3;
    }
    return n;
}
TFile* OpenR(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("alt_forms: cannot open " + p);
    return f;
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
    if (!Mu4FineQEta::IsStamped(fnom)) throw std::runtime_error("alt_forms: nominal fit file is not a 0.1 q*eta file");
    const std::string fitout = data ? kStudyDir + "single_mu_effcy_pT_fit_" + tag + ".root"
                                    : kMCFitDir + "single_mu_effcy_pT_fit_mc_pp24_full_" + tag + ".root";
    const std::string plotdir = kPlotBase + "alt_fit_erf_" + tag + "/" + (data ? "data_pp24/" : "mc_pp24_full/");
    Split::RequireDataArea(plotdir);
    const double p0 = data ? 4.0 : Mu4FineQEta::kAnalysisMinPt;
    const char* chg[2] = {"muplus", "muminus"};
    const char* sg[2]  = {"sign1", "sign2"};
    TFile fout(fitout.c_str(), "RECREATE");
    if (fout.IsZombie()) throw std::runtime_error("alt_forms: cannot write " + fitout);
    Mu4FineQEta::WriteStamp(&fout);
    TNamed("fit_form", Formula(k, p0).c_str()).Write();
    const auto& qr = Mu4FineQEta::Ranges();
    const auto grp = Mu4FineQEta::SplitGroups(qr);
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
            TF1* f = MakeTF1(k, "f_" + base, p0);
            if (FitBestK(k, g, f, p0) != 0) { ++nbad; std::cerr << "WARNING alt_forms " << tag << ": no start converged for " << f->GetName() << std::endl; }
            fout.cd(); g->Write(); f->Write();
            all.push_back({r, g, nullptr, f});
            auto* gn = G<TGraphAsymmErrors>(fnom, "g_" + base);
            auto* fnm = G<TF1>(fnom, "f_" + base);
            fprintf(sum, "%-4s %-7s [%5.2f,%5.2f]  chi2/ndf nominal %7.2f  new %7.2f  | n_fail nominal %d new %d\n", lab.c_str(), chg[ic],
                    r.first, r.second, fnm->GetChisquare() / std::max(1, fnm->GetNDF()), f->GetChisquare() / std::max(1, f->GetNDF()),
                    NFail(fnm, gn), NFail(f, g));
        }
        std::cout << "[alt_forms] " << tag << " " << lab << " " << chg[ic] << ": " << all.size() << " fits, " << nbad << " unconverged" << std::endl;
        const std::string fitline = k == Kind::InvPt2 ? "fit: erf #times [1 + b u + d u^{2}], u = p_{0}/p_{T}"
                                                      : "fit: erf #times monotonic quadratic in L";
        Split::SetStyle st = data
            ? Split::SetStyle{Split::RatioKind::FitOverPts, Split::kDataColor, kBlue + 1, 20, "efficiency", "fit / data", "data fit",
                              Split::kDataLeg, "", "fit", {"pp 2024 data, Tight muons, " + Split::kChargeTex[ic], fitline}}
            : Split::SetStyle{Split::RatioKind::FitOverPts, Split::kMCColor, Split::kMCColor, 21, "#varepsilon_{MC}(mu4)", "fit / MC", "MC fit",
                              "MC, P(mu4 | reconstructed #mu)", "", "fit",
                              {"Pythia8 pp, #sqrt{s} = 5.36 TeV (2024 conditions)", "Tight muons, " + Split::kChargeTex[ic], fitline}};
        st.charge = Split::kChargeTex[ic];
        st.form = &FormOf(k);
        const std::string stem = std::string("eff_pt_in_q_eta_bins_") + chg[ic];
        Split::DrawSet(Split::OutPath(plotdir, stem + ".png"), tag + lab + chg[ic], all, st);
        for (const auto& gr : grp) {
            std::vector<Split::Item> sub;
            for (int i : gr.idx) sub.push_back(all[i]);
            Split::DrawSet(Split::OutPath(plotdir + "split/", stem + "_q_eta_" + gr.tag + ".png"), tag + "s" + lab + chg[ic] + gr.tag, sub, st, true);
        }
    }
    fout.Close();
}

}  // namespace AltForms

void fit_plot_mu4_alt_forms()
{
    using namespace AltForms;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::kXhi = kPtMax;
    gSystem->mkdir(kStudyDir.c_str(), kTRUE);
    for (Kind k : {Kind::InvPt2, Kind::LogQuad}) {
        const std::string sp = kStudyDir + Tag(k) + "_vs_nominal_summary.txt";
        FILE* sum = fopen(sp.c_str(), "w");
        if (!sum) throw std::runtime_error("alt_forms: cannot write " + sp);
        fprintf(sum, "# %s vs nominal (erf x [1+cL]); n_fail = points with |F/p-1| > 1%% and > 3 sigma (D18), F as applied\n", Tag(k).c_str());
        Run(k, true, sum);
        Run(k, false, sum);
        fclose(sum);
        std::cout << "[alt_forms] " << Tag(k) << " summary -> " << sp << std::endl;
    }
}
