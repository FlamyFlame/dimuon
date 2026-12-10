#ifndef PP_JET_TRIG_CONFIG_H
#define PP_JET_TRIG_CONFIG_H

#include <cstdlib>
#include <stdexcept>
#include <string>

// =================================================================================================
// pp24 JET-TRIGGERED sample: the ONE place naming its I/O and its open conventions
// (docs/tracking/pp24_jettrig_mu4_dr_data_check.md). Read by the NTuple jet mode (DimuonDataAlgCoreT/PPExtras),
// RDFBasedHistFillingPP (jettrig_sample), FillPPJetTrigEffHists.cxx and the jettrig plot macros; the pipeline
// pipelines/pipeline_pp_jettrig_trig_eff.sh mirrors the file names (it only validates them).
//
// Directory: <data>/pp_2024_jettrig/ (skim doc D3), NEVER pp_2024/. Env JETTRIG_DIR overrides it (development /
// stand-in tests ONLY; must be an absolute directory under the data area, ending in '/'), and every stage reads the same
// variable, so a test chain can never mix with the real one.
// =================================================================================================
namespace JetTrigCfg {

inline const char* DataArea() { return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/"; }

inline std::string Dir()
{
    const char* e = std::getenv("JETTRIG_DIR");
    if (!e || !*e) return std::string(DataArea()) + "pp_2024_jettrig/";
    const std::string d = e, area = DataArea(), nominal = area + "pp_2024/";
    if (d.rfind(area, 0) != 0 || d.size() <= area.size() || d.back() != '/' || d.rfind(nominal, 0) == 0)
        throw std::runtime_error("JETTRIG_DIR must be a subdirectory of " + area
                                 + " ending in '/', and not pp_2024/ or below it: " + d);
    return d;
}
inline bool IsDevDir() { const char* e = std::getenv("JETTRIG_DIR"); return e && *e; }

// NTuple outputs (hadded over parts by the pipeline): <Dir()>/<kind>_pp_2024_jettrig_<trig><mindR>_res_cut_v2.root
inline std::string NtpFile(const std::string& kind /* muon_pairs | single_muon_trees */, const std::string& trig /* _notrig | _single_mu4 */)
{
    return Dir() + kind + "_pp_2024_jettrig" + trig + "_mindR_0_02_res_cut_v2.root";
}
// Muon working point (docs/muon_wp_registry.md): NOMINAL = Tight (unsuffixed, as the nominal trig-eff products);
// Medium = the WP-systematic variant, suffix "_medium_wp" exactly as RDFBasedHistFillingData / the nominal fit files.
inline std::string WpSuffix(bool use_tight_wp) { return use_tight_wp ? "" : "_medium_wp"; }
// FillPPJetTrigEffHists output (method-1 singles + data Step-3 eps_dR inputs)
inline std::string EffHistFile(bool use_tight_wp) { return Dir() + "jettrig_trig_eff_hists_" + (use_tight_wp ? "tight" : "medium") + ".root"; }
// RDFBasedHistFillingPP (jettrig_sample, trigger_mode 1) output: method-2 tag-and-probe num/den
inline std::string TagProbeHistFile(bool use_tight_wp)
{
    return Dir() + "histograms_real_pairs_pp_2024_jettrig_single_mu4_coarse_q_eta_bin_qeta_fid" + WpSuffix(use_tight_wp) + ".root";
}
// The NOMINAL-sample counterpart (read only): the input of the nominal mu4 fitter (SingleMuEffcyPtTurnOnFitterPP
// configureIO) and of RDFBasedHistFillingPP::OpenEffcyPtFitFile -- same name construction.
inline std::string NominalTagProbeHistFile(bool use_tight_wp)
{
    return std::string(DataArea()) + "pp_2024/histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid" + WpSuffix(use_tight_wp) + ".root";
}

// Plots: the data area; a dev chain writes to a dev subtree so it can never overwrite the real plot set.
inline std::string PlotDir(bool use_tight_wp)
{
    return std::string(DataArea()) + "plots/pp_trigger_efficiency/jettrig_check" + (IsDevDir() ? "_devtest" : "")
         + (use_tight_wp ? "" : "_medium_wp") + "/";
}

// P2 (doc), RESOLVED 2026-12-09 (skim doc R2): the skim's f_HLT_mu4_L1MU3V_prescale = getPrescale(TrigDefs::Physics) is
// the TOTAL chain prescale PS_L1(L1_MU3V) x PS_HLT (run 488589 LB 300: 12 = 4 x 3, trigger DB). Kept as a guard: if a
// future skim changes the convention, set false -- FillPPJetTrigEffHists then refuses to run.
constexpr bool kMu4PrescaleIsTotal = true;

}  // namespace JetTrigCfg

#endif  // PP_JET_TRIG_CONFIG_H
