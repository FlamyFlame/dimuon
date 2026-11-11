// =================================================================================================
// fit_plot_mu4_fermi_poly2log.cxx -- ALTERNATIVE turn-on form for the pp24 single-muon mu4 efficiency
// (doc mu4_fine_q_eta_no_dr_scale.md D21, user 2026-11-08), data + MC, plots full + 6-PNG split:
//
//   eps(pT) = P / [1 + exp((x0 - pT)/w)] * [1 + c1 L + c2 L^2],   L = ln(1 + (pT - p0)/p0)
//
// i.e. the Fermi turn-on with a 2nd-order polynomial in the nominal log variable (nominal: erf x
// [1 + c L]). Everything else as nominal: the same num/den 2D hists (nominal data T&P file, nominal MC
// Step 1), 0.1 q*eta bins and live pT grouping (Mu4FineQEta::Ranges / PtEdges / MakeGraph), fit range
// and pivot p0 = 4 GeV for data and (since D33) MC, option EX0 and a multi-start grid (lowest chi2
// among converged), as Mu4FineQEta::FitBest. Limits (agent, D21): P [0.3, 1.2], x0 [0, 10] GeV,
// w [0.01, 10] GeV, c1 and c2 [-0.5, 0.5].
// Outputs: fits  pp_2024/trig_eff_alt_fit_study/single_mu_effcy_pT_fit_fermi_poly2log.root,
//                mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full_fermi_poly2log.root
//          plots plots/pp_trigger_efficiency/mu4/alt_fit_fermi_poly2log/{data_pp24,mc_pp24_full}/ (+ split/)
//          summary (chi2/ndf nominal vs this form, D18-criterion flags) printed and written next to the fits.
// Usage  : root -l -b -q 'fit_plot_mu4_fermi_poly2log.cxx+'   (from Analysis/plotting_codes/trig_effcy/alt_fit_study/)
// =================================================================================================
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace FermiP2 {

const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/";
const std::string kDataIn  = kDA + "dimuon_data/pp_2024/histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid.root";
const std::string kMCIn    = kDA + "pythia_fullsim_full_sample/mc_trig_eff/hists/mc_trig_eff_hists_pp24_full.root";
const std::string kDataNomFit = kDA + "dimuon_data/pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit.root";
const std::string kMCNomFit   = kDA + "pythia_fullsim_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full.root";
const std::string kDataFit = kDA + "dimuon_data/pp_2024/trig_eff_alt_fit_study/single_mu_effcy_pT_fit_fermi_poly2log.root";
const std::string kMCFit   = kDA + "pythia_fullsim_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full_fermi_poly2log.root";
const std::string kPlots   = kDA + "dimuon_data/plots/pp_trigger_efficiency/mu4/alt_fit_fermi_poly2log/";
const double kPtMax = 60.0;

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
        [](const TF1* t) {
            if (std::string(t->GetTitle()) != Formula(t->GetXmin()))
                throw std::runtime_error(std::string("fermi_poly2log: TF1 ") + t->GetName() + " is not the Fermi x poly2(L) form");
        },
        {{"P", 0, "%.3f"}, {"x_{0} [GeV]", 1, "%.2f"}, {"w [GeV]", 2, "%.2f"}, {"c_{1}", 3, "%.3f"}, {"c_{2}", 4, "%.3f"}}};
    return f;
}

TF1* MakeTF1(const std::string& name, double p0)
{
    auto* f = new TF1(name.c_str(), Formula(p0).c_str(), p0, kPtMax);
    f->SetParNames("P", "x0", "w", "c1", "c2");
    f->SetParLimits(0, 0.3, 1.2);
    f->SetParLimits(1, 0.0, 10.0);
    f->SetParLimits(2, 0.01, 10.0);
    f->SetParLimits(3, -0.5, 0.5);
    f->SetParLimits(4, -0.5, 0.5);
    return f;
}

// multi-start as Mu4FineQEta::FitBest: lowest chi2 among converged starts, then one refit on it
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

// D18 criterion on one graph: points with |F/p - 1| > 1 % and > 3 sigma (F as applied)
int NFail(const TF1* f, const TGraphAsymmErrors* g)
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
    if (!f || f->IsZombie()) throw std::runtime_error("fermi_poly2log: cannot open " + p);
    return f;
}
template <class T> T* G(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("fermi_poly2log: missing " + n + " in " + f->GetName());
    return o;
}

struct Sample { bool data; std::string in, nomfit, fitout, plotdir, label; };

void Run(const Sample& S, FILE* sum)
{
    TFile* fin = OpenR(S.in);
    TFile* fnom = OpenR(S.nomfit);
    if (!Mu4FineQEta::IsStamped(fnom)) throw std::runtime_error("fermi_poly2log: nominal fit file is not a 0.1 q*eta file");
    const char* chg[2] = {"muplus", "muminus"};
    const char* sg[2]  = {"sign1", "sign2"};
    gSystem->mkdir(gSystem->DirName(S.fitout.c_str()), kTRUE);
    TFile fout(S.fitout.c_str(), "RECREATE");
    if (fout.IsZombie()) throw std::runtime_error("fermi_poly2log: cannot write " + S.fitout);
    Mu4FineQEta::WriteStamp(&fout);
    TNamed("fit_form", ("Fermi x [1 + c1 L + c2 L^2], L = ln(1+(pT-p0)/p0); " + Formula(S.data ? 4.0 : Mu4FineQEta::kMCMinPt)).c_str()).Write();
    const auto& qr = Mu4FineQEta::Ranges();
    const auto grp = Mu4FineQEta::SplitGroups(qr);
    const double p0 = S.data ? 4.0 : Mu4FineQEta::kMCMinPt;   // MC inputs checked in the preflight (D33)
    fprintf(sum, "\n# %s: per q*eta bin and charge -- chi2/ndf nominal (erf x [1+cL]) vs this form; n points failing the D18 test (|F/p-1|>1%% & >3 sigma)\n", S.label.c_str());
    int nflag_nom = 0, nflag_new = 0;
    for (int ic = 0; ic < 2; ++ic) {
        TH2* hn = G<TH2>(fin, S.data ? std::string("h_pt2nd_vs_q_eta2nd_") + sg[ic] + "_2mu4_sepr" : std::string("h_mc_pt_vs_q_eta_num_") + chg[ic]);
        TH2* hd = G<TH2>(fin, S.data ? std::string("h_pt2nd_vs_q_eta2nd_") + sg[ic] + "_mu4_sepr"  : std::string("h_mc_pt_vs_q_eta_denom_") + chg[ic]);
        std::vector<Split::Item> all;
        int nbad = 0;
        for (const auto& r : qr) {
            const std::string base = S.data ? std::string("pt2nd_vs_q_eta2nd_") + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided"
                                            : std::string("mc_pt_vs_q_eta_") + chg[ic] + "_" + pairToSuffix(r);
            TGraphAsymmErrors* g = Mu4FineQEta::MakeGraph(hn, hd, r, Mu4FineQEta::PtEdges(S.data), "g_" + base);
            TGraphAsymmErrors* gx = S.data ? nullptr : Mu4FineQEta::SplitMCExcluded(g, r);   // MC mis-simulation points (doc D28): not fitted
            TF1* f = MakeTF1("f_" + base, p0);
            if (FitBest5(g, f) != 0) { ++nbad; std::cerr << "WARNING fermi_poly2log: no start converged for " << f->GetName() << std::endl; }
            fout.cd(); g->Write(); f->Write();
            if (gx && gx->GetN() > 0) gx->Write();
            all.push_back({r, g, nullptr, f, gx});
            // nominal comparison on the nominal fit file's own graph and TF1 (same points)
            auto* gn = G<TGraphAsymmErrors>(fnom, "g_" + base);
            auto* fnm = G<TF1>(fnom, "f_" + base);
            const int nf_nom = NFail(fnm, gn), nf_new = NFail(f, g);
            fprintf(sum, "%-4s %-7s [%5.2f,%5.2f]  chi2/ndf nominal %7.2f  new %7.2f  | n_fail nominal %d new %d\n", S.label.c_str(), chg[ic],
                    r.first, r.second, fnm->GetChisquare() / std::max(1, fnm->GetNDF()), f->GetChisquare() / std::max(1, f->GetNDF()), nf_nom, nf_new);
        }
        std::cout << "[fermi_poly2log] " << S.label << " " << chg[ic] << ": " << all.size() << " fits, " << nbad << " unconverged" << std::endl;
        Split::SetStyle st = S.data
            ? Split::SetStyle{Split::RatioKind::FitOverPts, Split::kDataColor, kBlue + 1, 20, "efficiency", "fit / data", "data fit",
                              Split::kDataLeg, "", "fit", {"pp 2024 data, Tight muons, " + Split::kChargeTex[ic], "fit: Fermi #times 2nd-order polynomial in L"}}
            : Split::SetStyle{Split::RatioKind::FitOverPts, Split::kMCColor, Split::kMCColor, 21, "#varepsilon_{MC}(mu4)", "fit / MC", "MC fit",
                              "MC, P(mu4 | reconstructed #mu)", "", "fit",
                              {"Pythia8 pp, #sqrt{s} = 5.36 TeV (2024 conditions)", "Tight muons, " + Split::kChargeTex[ic],
                               "fit: Fermi #times 2nd-order polynomial in L"}};
        st.charge = Split::kChargeTex[ic];
        st.form = &Form5();
        const std::string stem = std::string("eff_pt_in_q_eta_bins_") + chg[ic];
        Split::DrawSet(Split::OutPath(S.plotdir, stem + ".png"), "FP2" + S.label + chg[ic], all, st);
        for (const auto& gr : grp) {
            std::vector<Split::Item> sub;
            for (int i : gr.idx) sub.push_back(all[i]);
            Split::DrawSet(Split::OutPath(S.plotdir + "split/", stem + "_q_eta_" + gr.tag + ".png"), "FP2s" + S.label + chg[ic] + gr.tag, sub, st, true);
        }
    }
    // D18 flags per q*eta bin (either charge, >= 3 failing points), nominal vs this form
    fout.Close();
}

}  // namespace FermiP2

void fit_plot_mu4_fermi_poly2log()
{
    using namespace FermiP2;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::RequireDataArea(kPlots);
    Split::kXhi = kPtMax;
    gSystem->mkdir(gSystem->DirName(kDataFit.c_str()), kTRUE);
    const std::string sumpath = gSystem->DirName(kDataFit.c_str()) + std::string("/fermi_poly2log_vs_nominal_summary.txt");
    // PREFLIGHT before any output is touched (D33): MC Step 1 filled from kMCMinPt, nominal MC fits start there
    {
        TFile* fi = OpenR(kMCIn);  Mu4FineQEta::RequireMCSingleMinPt(fi, Mu4FineQEta::kMCMinPt, "fermi_poly2log");
        TFile* fn = OpenR(kMCNomFit); Mu4FineQEta::RequireMCFitLowEdge(fn, Mu4FineQEta::kMCMinPt, "fermi_poly2log");
    }
    FILE* sum = fopen(sumpath.c_str(), "w");
    if (!sum) throw std::runtime_error("fermi_poly2log: cannot write " + sumpath);
    Run({true,  kDataIn, kDataNomFit, kDataFit, kPlots + "data_pp24/", "data"}, sum);
    Run({false, kMCIn,   kMCNomFit,   kMCFit,   kPlots + "mc_pp24_full/", "mc"}, sum);
    fclose(sum);
    std::cout << "[fermi_poly2log] summary -> " << sumpath << "\n[fermi_poly2log] done -> " << kPlots << std::endl;
}
