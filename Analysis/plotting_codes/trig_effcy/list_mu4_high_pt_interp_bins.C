// Derives Mu4FineQEta::InterpAllPtRanges(sample) (doc D14/D18): the 0.1 q*eta bins where the erf+log
// turn-on mismodels the measured points, judged PER SAMPLE (data T&P, MC) on ALL points with the fit
// as applied (held below the first point, clamped to its range, capped at 1):
//   >= kMinPoints points with |F/p - 1| > kRelDev AND |F - p| > kNSigma sigma, in either charge.
// Prints the derived lists and MATCH/MISMATCH against the header. Reads the live Tight fit files only.
#include "../../Utilities/Mu4FineQEta.h"
#include <TFile.h>
#include <cstdio>

void list_mu4_high_pt_interp_bins(int kMinPoints = 3, double kRelDev = 0.01, double kNSigma = 3.0)
{
    const char* files[2] = {
        "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit.root",
        "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full.root"};
    const char* chg[2] = {"muplus", "muminus"};
    const char* sg[2] = {"sign1", "sign2"};
    for (int is = 0; is < 2; ++is) {
        const Mu4FineQEta::Sample smp = is ? Mu4FineQEta::Sample::kMC : Mu4FineQEta::Sample::kData;
        TFile* f = TFile::Open(files[is]);
        if (!f || f->IsZombie()) throw std::runtime_error(std::string("list_mu4_high_pt_interp_bins: cannot open ") + files[is]);
        if (!Mu4FineQEta::IsStamped(f)) throw std::runtime_error(std::string("not a 0.1 q*eta fit file: ") + files[is]);
        QEtaBinning flagged;
        for (const auto& r : Mu4FineQEta::Ranges()) {
            const std::string sfx = pairToSuffix(r);
            std::string why;
            for (int ic = 0; ic < 2; ++ic) {
                const std::string g = is ? "g_mc_pt_vs_q_eta_" + std::string(chg[ic]) + "_" + sfx
                                         : "g_pt2nd_vs_q_eta2nd_" + std::string(sg[ic]) + "_2mu4_sepr_py_" + sfx + "_divided";
                auto* gr = dynamic_cast<TGraphAsymmErrors*>(f->Get(g.c_str()));
                auto* fn = dynamic_cast<TF1*>(f->Get(("f_" + g.substr(2)).c_str()));
                if (!gr || !fn) throw std::runtime_error("list_mu4_high_pt_interp_bins: missing " + g);
                const double x0 = Mu4FineQEta::FitEvalMin(fn, gr);
                int n = 0;
                std::string pts;
                for (int i = 0; i < gr->GetN(); ++i) {
                    const double x = gr->GetX()[i], y = gr->GetY()[i];
                    const double F = std::min(fn->Eval(std::min(std::max(x, x0), fn->GetXmax())), 1.0);
                    const double e = std::max(F > y ? gr->GetErrorYhigh(i) : gr->GetErrorYlow(i), 1e-4);
                    if (y > 0 && std::fabs(F / y - 1) > kRelDev && std::fabs(F - y) / e > kNSigma) {
                        ++n; pts += Form(" %.1f:%+.3f", x, F / y - 1);
                    }
                }
                if (n >= kMinPoints) why += Form("  %s %d pts [%s ]", ic ? "mu-" : "mu+", n, pts.c_str());
            }
            if (!why.empty()) { flagged.push_back(r); printf("%s FLAG [%5.2f,%5.2f]%s\n", Mu4FineQEta::SampleName(smp), r.first, r.second, why.c_str()); }
        }
        const auto& hdr = Mu4FineQEta::InterpAllPtRanges(smp);
        bool same = flagged.size() == hdr.size();
        for (size_t i = 0; same && i < flagged.size(); ++i)
            same = std::fabs(flagged[i].first - hdr[i].first) < 1e-4f && std::fabs(flagged[i].second - hdr[i].second) < 1e-4f;
        printf("%s: %zu of %zu bins flagged (>= %d points with |F/p-1| > %.3f and > %.1f sigma, either charge); %s vs Mu4FineQEta::InterpAllPtRanges(%s)\n",
               Mu4FineQEta::SampleName(smp), flagged.size(), Mu4FineQEta::Ranges().size(), kMinPoints, kRelDev, kNSigma,
               same ? "MATCH" : "MISMATCH", Mu4FineQEta::SampleName(smp));
        f->Close();
    }
}
