// dr_fit_statistics_study.C -- READ-ONLY statistics census of the pp24 FULL Step-3 Delta R fits (Tight), per cell
// (pair-pT coarse bin x eta^pair cell, sign, grouping, fit form). Written for
// docs/tracking/pp24_mc_effs_rerun_additional_samples.md (Physics Procedure 3a/3b): does the extended sample (803336-803342)
// support eps_dR fits for (i) OS pairs with pair pT > 74.24 GeV and (ii) SS pairs at all pair pT, in the 9 signed and the
// 3 |eta^pair| groupings? Evidence only -- it changes no product and no routing.
//
// Per cell it writes one CSV row:
//   Neff_lo / Neff_hi = (Sum w)^2 / Sum w^2 of the Step-3 DENOMINATOR (h_mc_dr_<s>_zoom_vs_pt_eta_denom, Sumw2) in
//                       Delta R < 0.2 and 0.2 <= Delta R < 1 (the denominator carries the event weight x eps1 eps2, so this
//                       is a precision proxy, not a pair count); cells grouped with the SAME MakeDrEtaGroups as the fitter.
//                       Split at 0.2: above ~74 GeV the signal-window pairs (m < 2.9 GeV) sit at Delta R <~ 2m/pT < 0.1-0.2, the
//                       steep close-by region; 0.2-1 is the approach to the baseline C that a free-baseline fit is anchored by.
// Scope: Tight WP, default (reco) binning, coarse pair-pT chain only -- the file names below are those of that chain
//        (DrCorrHistFile / DrCorrFitFile for pp_full Tight); te_dir may be the live mc_trig_eff/ or a backup copy of it.
//   npts / nempty     = points of the fitted graph / points that carry no information (y <= 0 or ey >= y).
//   fit_ok, chi2, ndf = flag + stored TF1 chi2/NDF; p = DrCorrFitPValue(f, g) (pp has NO GoF acceptance; reported only).
//   C, eC             = baseline: LAST TF1 parameter (expo, polyu_fixedRp); interp: knots graph at kDrMax, eC = 0.
//   plat, eplat       = measured plateau written by the fitter (h_step3_plateau).
//   folded            = AXIS-level flag of the eta grouping (DrAxisGroups::folded: 1 for the whole nocorr grouping), not per cell.
//   accepted          = the CURRENT DrCorrectionEvaluator acceptance of a curve (dr_correction_apply.h), same helper calls.
// Usage (from this directory):
//   root -l -b -q 'dr_fit_statistics_study.C+("<mc_trig_eff dir>", "<version label>")'   (CSV -> data-area study dir; an explicit
//   out_csv must be absolute and under /usatlas/u/yuhanguo/usatlasdata/)
#include "dr_correction_sample_cfg.h"
#include "dr_correction_cell_groups.h"
#include "dr_correction_apply.h"   // DrCorrectionEvaluator::kDrMax (interp flat branch)
#include <TFile.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TMath.h>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace {
template <class T> T* Need(TFile* f, const std::string& k) {
    T* o = dynamic_cast<T*>(f->Get(k.c_str()));
    if (!o) throw std::runtime_error("dr_fit_statistics_study: missing " + k + " in " + f->GetName());
    return o;
}
// (Sum w)^2 / Sum w^2 over Delta R bins [ix_lo, ix_hi] and the group's (pt, eta) source sub-ranges
double Neff(TH3D* h, int ix_lo, int ix_hi, const DrAxisGroups& Gpt, int iy, const DrAxisGroups& Geta, int iz) {
    double s = 0., s2 = 0.;
    for (const auto& ry : Gpt.ranges[iy - 1])
        for (const auto& rz : Geta.ranges[iz - 1])
            for (int x = ix_lo; x <= ix_hi; ++x)
                for (int y = ry.first; y <= ry.second; ++y)
                    for (int z = rz.first; z <= rz.second; ++z) {
                        s  += h->GetBinContent(x, y, z);
                        s2 += std::pow(h->GetBinError(x, y, z), 2);
                    }
    return s2 > 0. ? s * s / s2 : 0.;
}
}  // namespace

void dr_fit_statistics_study(const std::string& te_dir, const std::string& version, std::string out_csv = "")
{
    // Results go to the DATA area only (CLAUDE.md output-location rule); relative paths would land in the workarea.
    const std::string kDataArea = "/usatlas/u/yuhanguo/usatlasdata/";
    if (out_csv.empty())
        out_csv = kDataArea + "dimuon_data/plots/pp_trigger_efficiency/mc_based/dr_fit_statistics_study/dr_fit_stats_" + version + ".csv";
    if (out_csv.rfind(kDataArea, 0) != 0 || out_csv.find("/../") != std::string::npos)
        throw std::runtime_error("dr_fit_statistics_study: out_csv must be an absolute path under " + kDataArea + " (got " + out_csv + ")");
    TFile* fh = TFile::Open((te_dir + "/hists/mc_trig_eff_hists_pp24_full_step3.root").c_str(), "READ");
    if (!fh || fh->IsZombie()) throw std::runtime_error("dr_fit_statistics_study: cannot open the Step-3 hist file in " + te_dir);
    FILE* out = std::fopen(out_csv.c_str(), "w");
    if (!out) throw std::runtime_error("dr_fit_statistics_study: cannot write " + out_csv);
    std::fprintf(out, "version,grouping,sign,form,ipt,pt_lo,pt_hi,ieta,eta_lo,eta_hi,folded,Neff_lo,Neff_hi,npts,nempty,"
                      "fit_ok,chi2,ndf,p,C,eC,plat,eplat,accepted\n");
    const std::string key = "pp_full";
    const bool pp_skip    = DrCorrBaselineImpreciseSkip(key);
    const bool screen_off = DrCorrBaselineScreenOff(key);
    for (const std::string g : {"nocorr_9eta", "nocorr"})
    for (const std::string s : {"os", "ss"}) {
        TH3D* hd = Need<TH3D>(fh, "h_mc_dr_" + s + "_zoom_vs_pt_eta_denom");
        if (hd->GetSumw2N() == 0) throw std::runtime_error("dr_fit_statistics_study: denominator has no Sumw2");
        const DrAxisGroups Gpt  = MakeDrIdentityGroups(hd->GetYaxis());
        const DrAxisGroups Geta = MakeDrEtaGroups(hd->GetZaxis(), g == "nocorr", "nocorr");
        const int ix02 = hd->GetXaxis()->FindFixBin(0.2 - 1e-9);   // last Delta R bin below 0.2
        const int ixN  = hd->GetXaxis()->GetNbins();
        for (const std::string m : {"expo", "polyu_fixedRp", "interp"}) {
            const std::string fn = te_dir + "/dr_correction/dr_correction_fits_pp24_full_step3_" + m + "_" + s + "_" + g + ".root";
            TFile* ff = TFile::Open(fn.c_str(), "READ");
            if (!ff || ff->IsZombie()) throw std::runtime_error("dr_fit_statistics_study: cannot open " + fn);
            TH2D* hok = Need<TH2D>(ff, "h_step3_fit_ok");
            TH2D* hpl = Need<TH2D>(ff, "h_step3_plateau");
            if (hok->GetNbinsX() != Gpt.n || hok->GetNbinsY() != Geta.n)
                throw std::runtime_error("dr_fit_statistics_study: cell grid of " + fn + " differs from the hist grouping");
            for (int i = 0; i <= Gpt.n; ++i)
                if (std::fabs(hok->GetXaxis()->GetBinUpEdge(i) - Gpt.edges[i]) > 1e-6 * std::fabs(Gpt.edges[i]) + 1e-9)
                    throw std::runtime_error("dr_fit_statistics_study: pair-pT edges of " + fn + " differ from the hist grouping");
            for (int i = 0; i <= Geta.n; ++i)
                if (std::fabs(hok->GetYaxis()->GetBinUpEdge(i) - Geta.edges[i]) > 1e-6 * std::fabs(Geta.edges[i]) + 1e-9)
                    throw std::runtime_error("dr_fit_statistics_study: eta^pair edges of " + fn + " differ from the hist grouping");
            for (int iy = 1; iy <= Gpt.n; ++iy)
            for (int iz = 1; iz <= Geta.n; ++iz) {
                const std::string cell = Form("pt%d_eta%d", iy, iz);
                TF1* f = dynamic_cast<TF1*>(ff->Get(("f_step3_" + cell).c_str()));
                auto* gr = dynamic_cast<TGraphErrors*>(ff->Get(("g_step3_" + cell).c_str()));
                int npts = gr ? gr->GetN() : 0, nempty = 0;
                for (int i = 0; i < npts; ++i) if (gr->GetY()[i] <= 0. || gr->GetEY()[i] >= gr->GetY()[i]) ++nempty;
                const bool ok = hok->GetBinContent(iy, iz) > 0.5;
                double chi2 = -1, p = -1, C = -1, eC = -1; int ndf = -1;
                const double pl = hpl->GetBinContent(iy, iz), epl = hpl->GetBinError(iy, iz);
                // Acceptance = DrCorrectionEvaluator (dr_correction_apply.h) line by line:
                //   parametric: C = LAST parameter, gof_ok (D16; true for pp) && DrCorrPlateauUsable(C, eC) && (screen_off || consistent)
                //   interp    : C = knots graph at kDrMax (flat branch), DrCorrPlateauUsable(C, 0) && (screen_off || consistent)
                bool acc = false;
                if (m == "interp") {
                    auto* gk = dynamic_cast<TGraph*>(ff->Get(("gknots_step3_" + cell).c_str()));
                    if (ok && gk && gk->GetN() > 1) {
                        C = gk->Eval(DrCorrectionEvaluator::kDrMax); eC = 0.;
                        acc = DrCorrPlateauUsable(C, 0.) && (screen_off || DrCorrBaselineConsistent(C, pl, epl, pp_skip));
                    }
                } else if (f && f->GetNpar() > 0) {
                    chi2 = f->GetChisquare(); ndf = f->GetNDF();
                    p = DrCorrFitPValue(f, gr);   // the codebase's p-value definition (the one the D16 gate uses)
                    C = f->GetParameter(f->GetNpar() - 1); eC = f->GetParError(f->GetNpar() - 1);
                    acc = ok && DrCorrGoFAccepted(key, f, gr) && DrCorrPlateauUsable(C, eC)
                             && (screen_off || DrCorrBaselineConsistent(C, pl, epl, pp_skip));
                }
                std::fprintf(out, "%s,%s,%s,%s,%d,%.4f,%.4f,%d,%.2f,%.2f,%d,%.1f,%.1f,%d,%d,%d,%.4g,%d,%.4g,%.5g,%.3g,%.5g,%.3g,%d\n",
                    version.c_str(), g.c_str(), s.c_str(), m.c_str(), iy, Gpt.edges[iy - 1], Gpt.edges[iy], iz,
                    Geta.edges[iz - 1], Geta.edges[iz], (int)Geta.folded,
                    Neff(hd, 1, ix02, Gpt, iy, Geta, iz), Neff(hd, ix02 + 1, ixN, Gpt, iy, Geta, iz),
                    npts, nempty, (int)ok, chi2, ndf, p, C, eC, pl, epl, (int)acc);
            }
            ff->Close();
        }
    }
    std::fclose(out);
    fh->Close();
    std::printf("dr_fit_statistics_study: wrote %s\n", out_csv.c_str());
}
