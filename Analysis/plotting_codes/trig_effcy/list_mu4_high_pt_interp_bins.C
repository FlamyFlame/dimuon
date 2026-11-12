// D36-ARCHIVE TOOL (since 2026-11-12, doc D45, the live Mu4FineQEta::InterpUnits() is EMPTY, so MISMATCH is expected and means
// nothing; kept to quantify how many units the D36 criterion would flag for a given fit).
// Derives Mu4FineQEta::InterpUnits() (doc mu4_fine_q_eta_no_dr_scale.md D36, user 2026-11-11, TEMPORARY): the
// (sample, charge, 0.1 q*eta bin) units where the applied eps is the interpolation of the measured points.
// A unit qualifies with >= kMinPoints points |F/y - 1| > kRelDev AND |F - y| > kNSigma sigma (F = the DEFAULT-form
// fit AS APPLIED, held below the first point, clamped, capped at 1; sigma = the point's error on the side of F).
// Range: below 8 GeV if all such points lie below Mu4FineQEta::kInterpSplitPt, above if all lie above, else full.
// DATA is listed for information only: D36 applies no interpolation to data (no statistics in 0.1 bins).
// Prints the derived list and MATCH / MISMATCH against the live Mu4FineQEta::InterpUnits(). Writes nothing.
// Usage: root -l -b -q 'list_mu4_high_pt_interp_bins.C+'
#include <cstdio>
#include <string>
#include <TFile.h>
#include <TF1.h>
#include <TGraphAsymmErrors.h>
#include "../../Utilities/Mu4FineQEta.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"

void list_mu4_high_pt_interp_bins(int kMinPoints = 3, double kRelDev = 0.01, double kNSigma = 2.5)
{
    using namespace Mu4FineQEta;
    const std::string mc_file = FullSimMCSinglesFitFile(FullSimSampleInputDir(FullSimSampleType::pp, false), "pp24_full", "", "");
    struct Src { Sample s; std::string file; const char* chg[2]; const char* fmt; };
    const Src srcs[2] = {{Sample::kData, PPDataFitFile(""), {"sign1", "sign2"}, "pt2nd_vs_q_eta2nd_%s_2mu4_sepr_py_%s_divided"},
                         {Sample::kMC, mc_file, {"muplus", "muminus"}, "mc_pt_vs_q_eta_%s_%s"}};
    std::vector<InterpUnit> derived;
    for (const auto& S : srcs) {
        TFile* f = TFile::Open(S.file.c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + S.file);
        if (!IsStamped(f)) throw std::runtime_error(std::string("not a 0.1 q*eta fit file: ") + S.file);
        for (int ic = 0; ic < 2; ++ic)
            for (const auto& r : Ranges()) {
                const std::string base = Form(S.fmt, S.chg[ic], pairToSuffix(r).c_str());
                auto* g = dynamic_cast<TGraphAsymmErrors*>(f->Get(("g_" + base).c_str()));
                auto* fn = dynamic_cast<TF1*>(f->Get(("f_" + base).c_str()));
                if (!g || !fn) throw std::runtime_error("missing " + base + " in " + S.file);
                if (!IsDefaultForm(fn)) throw std::runtime_error("not the default form: " + base);
                const double x0 = FitEvalMin(fn, g);
                int n = 0; bool lo = false, hi = false; std::string pts;
                for (int i = 0; i < g->GetN(); ++i) {
                    const double x = g->GetX()[i], y = g->GetY()[i];
                    if (y <= 0) continue;
                    const double F = std::min(fn->Eval(std::min(std::max(x, x0), fn->GetXmax())), 1.0);
                    const double e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
                    if (std::fabs(F / y - 1) > kRelDev && std::fabs(F - y) / e > kNSigma) {
                        ++n; (x < kInterpSplitPt ? lo : hi) = true; pts += Form(" %.1f:%+.3f", x, F / y - 1);
                    }
                }
                if (n < kMinPoints) continue;
                const InterpRange rg = lo && hi ? InterpRange::kFull : lo ? InterpRange::kBelow : InterpRange::kAbove;
                derived.push_back({S.s, ic == 0 ? +1 : -1, r, rg});
                printf("%-4s %s [%5.2f,%5.2f) %d pts -> %-6s |%s\n", SampleName(S.s), ic == 0 ? "mu+" : "mu-", r.first, r.second, n,
                       InterpRangeName(rg), pts.c_str());
            }
    }
    bool match = true;
    std::vector<InterpUnit> derived_mc;
    for (const auto& u : derived) if (u.sample == Sample::kMC) derived_mc.push_back(u);   // D36: data is never interpolated
    if (derived_mc.size() != InterpUnits().size()) match = false;
    for (const auto& u : derived_mc) if (InterpRangeOf(u.sample, u.charge, pairToSuffix(u.r)) != u.range) match = false;
    printf("MC: %zu units derived (>= %d points, > %.1f %%, > %.1f sigma); live Mu4FineQEta::InterpUnits() has %zu -> %s\n",
           derived_mc.size(), kMinPoints, 100 * kRelDev, kNSigma, InterpUnits().size(), match ? "MATCH" : "MISMATCH");
}
