// =================================================================================================
// plot_pbpb_dr_fits_presentation.cxx -- PRESENTATION set of the Pb+Pb HIJING-overlay FULL opposite-sign Delta R fits
// (docs/tracking/pbpb_overlay_full_efficiencies.md D31 (2), user 2026-12-10). Same content as plot_pbpb_dr_fits_d18.cxx "os"
// (points = the fit stage's own input re-projected with DrCoarseCellGraph, curves = the stored TF1s incl. the D27 cap), condensed to
// ONE PNG per (step, coarse pair-pT bin = ParamsSet::pair_pt_coarse_bins):
//   2 x 2 panels: columns = barrel | endcap |eta^pair| cell (the fit files' own folded axis, D31 edge 1.05);
//                 rows    = top: the units containing the 0-5 / 5-10 / 10-20 % classes, bottom: 20-30 / 30-50 / 50-80 %.
// Each panel overlays every centrality UNIT the D20 rule fits that (pT, |eta|) cell in (DrCorrD20CellRules): the individual classes
// below 36.7 GeV; where the rule MERGES centrality only the merged unit is drawn (user 2026-12-10); a unit spanning both rows (0-80 %)
// is drawn in the top row and the bottom panel is left empty. A cell without a D20 unit (no correction) shows its 0-80 % fit product.
// A fit is drawn only if accepted (DrCorrFitOnlyCellAccepted); a rejected / failed fit leaves the points only (legend says so).
// What is APPLIED (backups, D21 option) is NOT this figure's content -- see plot_pbpb_dr_fits_d18.cxx / plot_pbpb_dr_fit_applied.cxx.
// Output: <plots>/pbpb_trigger_efficiency/mc_based/opposite_sign/presentation/<step fit dir>/<form>/pair_pt_<lo>_<hi>.png
// Usage (from plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_pbpb_dr_fits_presentation.cxx+(3, "nominal")'     // step 3|4, form or D22 role
// MU4-SINGLES COMPARISON (opt-in, docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md step 6, USER 2026-12-10): run with
//   MCTRIGEFF_MU4_SINGLES_VARIANT=<v> and compare_original = true: every unit is drawn TWICE -- the nominal-chain fits (production
//   per-class MC mu4 fits; solid line, filled markers) and the variant-chain fits (MC mu4 = <v>; dashed line, open markers, a lighter
//   shade of the same colour). One line per series (fit status, chi2/ndf, C). Output in the VARIANT tree:
//   <plots>/pbpb_trigger_efficiency/mu4_singles_<v>/mc_based/opposite_sign/presentation_vs_original/<step fit dir>/<form>/
// =================================================================================================
#include "plot_pbpb_dr_fits_d18.cxx"   // D18Plot::Load / GetCell / Extend / FinalRange (one source for points + fits)
#include <TMarker.h>

namespace D31Pres {
// one colour / marker per position inside a row (3 classes per row at most)
const Color_t kCol[3] = {kRed + 1, kBlue + 1, kGreen + 3};
const Style_t kMk[3]  = {20, 21, 33};
const double kRowSplitCtr = 20.;   // first percentile of the bottom row: the 20-30 % class (PbPbBaseClass default classes)

// A parameter is drawn as "at limit" only if it sits ON a bound (|p - bound| < 1e-4). ParAtLimit's tolerance scales with the
// limit range (1e-3 x 50 = 0.05 for A), which flags real fitted values such as A = 0.04 +- 0.06 (reference_paratlimit_tolerance_scales).
inline bool ParOnBound(TF1* f, int k)
{
    double lo = 0., hi = 0.;
    f->GetParLimits(k, lo, hi);
    if (!(hi > lo)) return false;
    const double p = f->GetParameter(k);
    return std::fabs(p - lo) < 1e-4 || std::fabs(p - hi) < 1e-4;
}
const Color_t kColV[3] = {kRed - 7, kAzure + 6, kGreen - 3};   // the variant: lighter shade of kCol (comparison mode)
const Style_t kMkV[3]  = {24, 25, 27};
struct PresSeries { std::string label; D18Plot::Cell cell; Color_t col; Style_t mk; bool dashed = false; };
}  // namespace D31Pres

void plot_pbpb_dr_fits_presentation(int step = 3, std::string form = "nominal", bool use_tight_wp = true, bool compare_original = false)
{
    using namespace D18Plot;
    using namespace D31Pres;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
    if (step != 3 && step != 4) throw std::invalid_argument("step must be 3 or 4");
    form = DrCorrPbPbResolveForm(form);
    if (form != "expo_enh" && form != "polyu_enh_rp05") throw std::invalid_argument("form must be expo_enh | polyu_enh_rp05 | nominal | form_syst");
    const std::string role = DrCorrPbPbFormRoleText(form);

    // the row split must fall on a class edge of the default binning (checked, never assumed)
    const int nc = DrCorrNCtrClasses(24);
    bool split_ok = false;
    for (int k = 0; k < nc; ++k) split_ok = split_ok || (GetDrCorrCtrBin(k, 24).lo == (int)kRowSplitCtr);
    if (!split_ok) throw std::runtime_error("plot_pbpb_dr_fits_presentation: 20 % is not a centrality class edge");

    const std::string mu4v = DrCorrMu4SinglesVariant();
    if (compare_original && mu4v.empty()) throw std::invalid_argument("compare_original needs MCTRIGEFF_MU4_SINGLES_VARIANT (the variant chain)");
    const DrCorrSample c0 = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, 24, 0);
    const std::string wp_text = use_tight_wp ? "Tight muons" : "Medium muons";
    const std::string base = DrCorrD18PlotBase(c0, use_tight_wp) + "opposite_sign/" + (compare_original ? "presentation_vs_original/" : "presentation/")
                           + DrCorrFitDir(c0.key, step) + "/" + form + "/";
    if (base.rfind("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/", 0) != 0) throw std::runtime_error("output outside the data area: " + base);
    gSystem->mkdir(base.c_str(), kTRUE);
    const std::string qtex = step == 3 ? c0.eps_dr_text : std::string("#varepsilon_{#DeltaR}^{single}");
    const std::string def_line = step == 3
        ? qtex + "(#DeltaR) #equiv P(both muons mu4-matched | #DeltaR) / (#varepsilon_{1}#varepsilon_{2}),   #varepsilon_{i} = #varepsilon^{mu4}(p_{T}^{i}, q^{i}#eta^{i})"
        : qtex + "(#DeltaR) #equiv P(leg fires the full mu4 chain | leg of a reco pair at #DeltaR) / #varepsilon^{mu4}(p_{T}, q#eta)";
    static const ParamsSet pms{};
    const auto& pte = pms.pair_pt_coarse_bins;
    if ((int)pte.size() - 1 != kDrCorrD20NPtBins) throw std::runtime_error("plot_pbpb_dr_fits_presentation: pair-pT axis != the D20 rule's");
    const int U8 = DrCorrD18IntegratedUnit();

    for (int iy = 1; iy <= kDrCorrD20NPtBins; ++iy) {
        std::map<std::pair<int, bool>, std::unique_ptr<Src>> srcs;   // (unit, original chain?)
        auto src = [&](int u, bool orig = false) -> Src& {
            const auto key = std::make_pair(u, orig);
            if (!srcs.count(key)) {
                DrCorrMu4VariantEnvGuard env(orig);
                srcs[key] = Load(u, step, form, "os", DrCorrD18Mode(), use_tight_wp);
                if (std::fabs(srcs[key]->Gpt.edges[iy - 1] - pte[iy - 1]) > 1e-6 * pte[iy - 1]) throw std::runtime_error("pair-pT edge mismatch");
                if (srcs[key]->Geta.n != kDrCorrD20NEtaCells) throw std::runtime_error("fit cells are not barrel / endcap");
            }
            return *srcs[key];
        };
        // panels[row][col]
        std::vector<PresSeries> panels[2][kDrCorrD20NEtaCells];
        std::string eta_title[kDrCorrD20NEtaCells];
        double lo = 1e9, hi = -1e9, rp = -1.;
        for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
            std::vector<int> units = DrCorrD20Rule(iy, iz).units;
            if (units.empty()) units = {U8};   // no correction in this cell: its 0-80 % fit product is shown
            int nrow[2] = {0, 0};
            for (int u : units) {
                Src& s = src(u);
                if (rp > 0. && s.rp > 0. && std::fabs(rp - s.rp) > 1e-9) throw std::runtime_error("plot_pbpb_dr_fits_presentation: R_p differs between units");
                if (s.rp > 0.) rp = s.rp;
                if (eta_title[iz - 1].empty()) eta_title[iz - 1] = EtaText(s.Geta, iz);
                Cell c = GetCell(s, step, iy, iz);
                Extend(lo, hi, c);
                const int row = (s.cfg.ctr_lo < kRowSplitCtr) ? 0 : 1;
                if (nrow[row] >= 3) throw std::runtime_error("plot_pbpb_dr_fits_presentation: more than 3 units in one row");
                const int k = nrow[row]++;
                if (!compare_original) { panels[row][iz - 1].push_back({Form("%d-%d%%", s.cfg.ctr_lo, s.cfg.ctr_hi), c, kCol[k], kMk[k]}); continue; }
                Src& so = src(u, true);
                if (std::fabs(so.Geta.edges[1] - s.Geta.edges[1]) > 1e-9) throw std::runtime_error("barrel edge differs between the two chains");
                Cell co = GetCell(so, step, iy, iz);
                Extend(lo, hi, co);
                panels[row][iz - 1].push_back({Form("%d-%d%% original #varepsilon_{mu4}^{MC}", s.cfg.ctr_lo, s.cfg.ctr_hi), co, kCol[k], kMk[k]});
                panels[row][iz - 1].push_back({Form("%d-%d%% #varepsilon_{mu4}^{MC} %s", s.cfg.ctr_lo, s.cfg.ctr_hi, mu4v.c_str()), c, kColV[k], kMkV[k], true});
            }
        }
        FinalRange(lo, hi);

        // ---- canvas: header + 2 x 2 panels
        const double W = 1700., H = 1640., head = 150.;
        TCanvas cv("cv_pres", "", (int)W, (int)H);
        TLatex t; t.SetNDC(); t.SetTextFont(42);
        auto ny = [&](double px) { return 1.0 - px / H; };
        const std::string head1 = std::string("Pythia8 + HIJING overlay, Pb+Pb #sqrt{s_{NN}} = 5.36 TeV (2024 conditions), ") + wp_text
                                + ", opposite-sign pairs" + Form(",   %.4g < p_{T}^{pair} < %.4g GeV", pte[iy - 1], pte[iy]);
        const auto eq = MethodFormulaTex(form, true, form == "expo_enh" ? rp : -1.);
        std::string eq2 = eq.second;
        if (form == "polyu_enh_rp05" && rp > 0.) eq2 += Form(",   R_{p} = %.2g", rp);
        eq2 += ";   #DeltaR < #DeltaR_{1} (first point): min[f(#DeltaR), f(#DeltaR_{1})]";
        t.SetTextSize(24. / H); t.DrawLatex(0.012, ny(32), head1.c_str());
        t.SetTextSize(20. / H); t.DrawLatex(0.012, ny(62), (def_line + "   [" + role + " form]").c_str());
        t.DrawLatex(0.012, ny(90), eq.first.c_str());
        t.DrawLatex(0.012, ny(118), eq2.c_str());
        const double ytop = ny(head);
        std::vector<std::string> offscale;
        for (int row = 0; row < 2; ++row)
            for (int col = 0; col < kDrCorrD20NEtaCells; ++col) {
                cv.cd();
                const double x0 = 0.5 * col, x1 = 0.5 * (col + 1);
                const double y1 = ytop - row * ytop / 2., y0 = ytop - (row + 1) * ytop / 2.;
                auto* pad = new TPad(Form("p_%d_%d", row, col), "", x0, y0, x1, y1);
                pad->SetLeftMargin(0.13); pad->SetRightMargin(0.03); pad->SetTopMargin(0.36); pad->SetBottomMargin(0.12);
                const auto& ser = panels[row][col];
                if (ser.empty()) {   // a row without a unit in this cell (merged centrality spans the top row): no frame
                    cv.cd();
                    continue;
                }
                pad->Draw(); pad->cd();
                auto* fr = pad->DrawFrame(kDrLo, lo, kDrHi, hi);
                fr->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})"); fr->GetYaxis()->SetTitle(qtex.c_str());
                for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetLabelFont(43); ax->SetTitleFont(43); ax->SetLabelSize(22); ax->SetTitleSize(26); }
                fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.5);
                auto* l1 = new TLine(kDrLo, 1., kDrHi, 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
                TLatex q; q.SetNDC(); q.SetTextFont(43);
                q.SetTextSize(26); q.DrawLatex(0.13, 0.935, eta_title[col].c_str());
                double ty = compare_original ? 0.89 : 0.885;
                for (const auto& s : ser) {
                    const Cell& cl = s.cell;
                    auto* gin = new TGraphErrors();
                    gin->SetMarkerStyle(s.mk); gin->SetMarkerColor(s.col); gin->SetLineColor(s.col); gin->SetMarkerSize(compare_original ? 1.2 : 1.4);
                    for (int i = 0; i < cl.g->GetN(); ++i) {
                        const double x = cl.g->GetX()[i], y = cl.g->GetY()[i], e = cl.g->GetEY()[i];
                        if (y >= lo && y <= hi) { const int k = gin->GetN(); gin->SetPoint(k, x, y); gin->SetPointError(k, 0., e); continue; }
                        const bool up = y > hi;
                        auto* ar = new TArrow(x, up ? hi - 0.08 * (hi - lo) : lo + 0.08 * (hi - lo), x, up ? hi : lo, 0.012, "|>");
                        ar->SetLineColor(s.col); ar->SetFillColor(s.col); ar->SetLineWidth(2); ar->Draw();
                        offscale.push_back(Form("%s, %s, #DeltaR = %.2f: %.2f #pm %.2f", eta_title[col].c_str(), s.label.c_str(), x, y, e));
                    }
                    if (gin->GetN()) gin->Draw("P same");
                    if (cl.accepted) {
                        auto* fc = new TGraph();   // the stored TF1 evaluated (D27 cap is inside the stored function)
                        for (int k = 0; k <= 400; ++k) { const double x = kDrLo + (kDrHi - kDrLo) * k / 400.; fc->SetPoint(k, x, cl.f->Eval(x)); }
                        fc->SetLineColor(s.col); fc->SetLineWidth(3); if (s.dashed) fc->SetLineStyle(2); fc->Draw("L same");
                    }
                    // per-series line: marker + label, then the fit parameters (or why there is no curve)
                    auto* mk = new TMarker(0.145, ty + 0.012, s.mk); mk->SetNDC(); mk->SetMarkerColor(s.col); mk->SetMarkerSize(1.5); mk->Draw();
                    std::string txt = s.label + ": ", par;   // line 1: class, fit status / quality; line 2: the fitted parameters
                    if (!cl.accepted) txt += (cl.f && cl.why != "fit_ok = 0") ? "fit rejected" : "no fit";
                    else {
                        txt += "fit";
                        TF1* f = cl.f;
                        bool first = true;
                        for (int k = 0; k < f->GetNpar(); ++k) {
                            if (ParIsFixed(f, k)) continue;
                            const bool isC = std::string(f->GetParName(k)) == "C";
                            par += std::string(first ? "" : ",  ") + (ParOnBound(f, k) ? Form(isC ? "%s = %.3f (lim.)" : "%s = %.3g (lim.)", f->GetParName(k), f->GetParameter(k))
                                                                                    : Form(isC ? "%s = %.3f #pm %.3f" : "%s = %.3g #pm %.2g", f->GetParName(k), f->GetParameter(k), f->GetParError(k)));
                            first = false;
                        }
                        if (cl.chi2ndf >= 0.) txt += Form(",  #chi^{2}/ndf = %.2f", cl.chi2ndf);
                        if (cl.cap_x1 > 0.) txt += Form(",  capped below #DeltaR_{1} = %.3f", cl.cap_x1);
                        if (compare_original) {   // one line per series: the plateau C only (all parameters would not fit 6 series)
                            for (int k = 0; k < f->GetNpar(); ++k)
                                if (std::string(f->GetParName(k)) == "C") txt += Form(",  C = %.3f #pm %.3f", f->GetParameter(k), f->GetParError(k));
                            par.clear();
                        }
                    }
                    q.SetTextSize(compare_original ? 16 : 18); q.SetTextColor(s.col); q.DrawLatex(0.165, ty, txt.c_str());
                    if (!par.empty()) { q.SetTextSize(16); q.DrawLatex(0.165, ty - 0.04, par.c_str()); }
                    q.SetTextColor(kBlack);
                    ty -= compare_original ? 0.046 : 0.085;   // compare: 6 one-line series fit above the frame (top margin 0.36)
                }
                pad->RedrawAxis();
            }
        if (!offscale.empty()) {
            cv.cd();
            std::string sub = "off scale: ";
            for (size_t i = 0; i < offscale.size() && i < 4; ++i) sub += offscale[i] + (i + 1 < offscale.size() && i < 3 ? ";  " : "");
            if (offscale.size() > 4) sub += Form(";  ... (%zu total)", offscale.size());
            TLatex o; o.SetNDC(); o.SetTextFont(42); o.SetTextSize(17. / H); o.SetTextColor(kGray + 3);
            o.DrawLatex(0.012, ny(142), sub.c_str());
        }
        const std::string png = base + Form("pair_pt_%.1f_%.1f.png", pte[iy - 1], pte[iy]);
        cv.SaveAs(png.c_str());
    }
}
