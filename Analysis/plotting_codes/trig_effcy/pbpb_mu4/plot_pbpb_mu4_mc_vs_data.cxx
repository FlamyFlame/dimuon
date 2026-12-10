// =================================================================================================
// plot_pbpb_mu4_mc_vs_data.cxx -- Pb+Pb 2024 single-muon mu4 efficiency vs pT in the 0.1 q*eta bins, overlay MC vs
// Pb+Pb data, ONE centrality class per call (docs/tracking/pbpb_overlay_full_efficiencies.md, step 4 products).
// Split PNGs (Mu4FineQEta::SplitGroups: 8 bins per PNG -> 6 PNGs per charge for the 44 bins), panel = ratio plot:
//   top:   data points (black), MC points (kRed), data fit (kGray+2, width 2), MC fit (kRed+2, width 2)
//   ratio: MC / data of the points (markers; MC averaged inside each data pT bin, as plot_mu4_singles_qeta_split.cxx B)
//          and MC fit / data fit (continuous line)
// Both fits are drawn AS APPLIED (Split::AppliedFit: from the first measured point, capped at 1); the fit ratio is drawn
// where both are applied fits (x >= max of the two first points). The MC points excluded from the MC fit (pp D28 forward
// low-pT list, applied to the overlay by D8; stored as <g>_excluded) are NOT drawn (user 2026-11-13).
// Inputs (nothing refitted; centrality-binned graphs + fits of both):
//   MC    DrCorrSinglesFitFile(overlay FULL, Tight, ctr_bin) = FitMCSinglesEffcy production (free per-centrality fits, D11 reversed)
//   data  pbpb_2024/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_<default form>.root (R3: the data product),
//         objects tagged with the centrality (g_/f_pt2nd_vs_q_eta2nd_ctr<lo>_<hi>_sign{1,2}_2mu4_sepr_py_<qeta>_divided)
// Output: plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_ctr<lo>_<hi>/step1_single_mu4/mc_vs_data/
//         step1_eff_pt_{muplus,muminus}_q_eta_<group>.png
// Usage: root -l -b -q 'plot_pbpb_mu4_mc_vs_data.cxx+(0)'      // ctr_bin 0 = 0-5 %
// FULL-pT MONOTONIC variant (docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md): variant = "fp_<method>", data sample data24 | data24_25_26:
//   MC = <overlay>/mc_trig_eff/singles_fits/fullpt_mono/single_mu_effcy_pT_fit_iso_<variant>.root, data = <sample dir>/..._iso_<variant>.root
//   (both joint-fitted with the same form + ordering; object names = the data fine-class names in both files)
//   -> plots/pbpb_trigger_efficiency/mu4_fine_q_eta/centrality_dependence_fullpt_mono/<variant>/mc_vs_<sample>/ctr<lo>_<hi>/
//        root -l -b -q 'plot_pbpb_mu4_mc_vs_data.cxx+(0, "fp_D_l8_d03", "data24")'

// =================================================================================================
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace PbPbMcVsData {

using namespace Split;

std::string gDataTex = "Pb+Pb 2024 data";   // legend label of the data sample
std::vector<std::string> gEqOverride;       // full-pT variant: equation lines of the fitted form (replace F.eq)
const Color_t kDataPtsCol = kBlack, kMCPtsCol = kRed, kDataFitCol = kGray + 2, kMCFitCol = kRed + 2, kRatioFitCol = kBlue + 1;

void CheckForm(TFile* f, const TF1* t)
{
    if (!Mu4FineQEta::IsDefaultForm(t))
        throw std::runtime_error(std::string("plot_pbpb_mu4_mc_vs_data: not the default form: ") + t->GetName() + " in " + f->GetName());
}

// applied-fit curve on [x0, kXhi], log-spaced
TGraph* Curve(const TF1* f, const TGraph* g, double x0, Color_t col, double& lo, double& hi)
{
    auto* c = new TGraph(300);
    for (int i = 0; i < 300; ++i) {
        const double x = x0 * std::pow(kXhi / x0, i / 299.0), y = AppliedFit(f, g, x);
        c->SetPoint(i, x, y); lo = std::min(lo, y); hi = std::max(hi, y);
    }
    c->SetLineColor(col); c->SetLineWidth(2);
    return c;
}

struct Unit { std::pair<float, float> r; TGraphAsymmErrors *gd, *gm; TF1 *fd, *fm; };

void DrawPNG(const std::string& path, const std::string& tag, const std::vector<Unit>& us, const std::string& chgTex,
             const std::string& ctrTex)
{
    const int n = (int)us.size();
    const Grid g = SplitGridFor(n);
    TCanvas c(("c_" + tag).c_str(), "", g.W, g.H);
    const double piv = us.at(0).fm->GetXmin();
    const FitForm& F = DefaultForm();
    for (int ip = 0; ip < n; ++ip) {
        const Unit& u = us[ip];
        if (u.fd->GetXmin() != piv || u.fm->GetXmin() != piv) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: fit pivot differs");
        StyleG(u.gd, kDataPtsCol, 20); StyleG(u.gm, kMCPtsCol, 21);
        const double x0d = Mu4FineQEta::FitEvalMin(u.fd, u.gd), x0m = Mu4FineQEta::FitEvalMin(u.fm, u.gm);
        double lo = 1e9, hi = -1e9; Extent(u.gd, lo, hi); Extent(u.gm, lo, hi);
        TGraph* cd = Curve(u.fd, u.gd, x0d, kDataFitCol, lo, hi);
        TGraph* cm = Curve(u.fm, u.gm, x0m, kMCFitCol, lo, hi);
        Pad10(lo, hi);
        // ratio: points (MC averaged in the data bins) and fit / fit
        TGraphAsymmErrors* rp = RatioInDataBins(u.gm, u.gd);
        StyleG(rp, kBlack, 20, 0.9);
        const double xr = std::max(x0d, x0m);
        auto* rf = new TGraph(300);
        double rlo = 1e9, rhi = -1e9; Extent(rp, rlo, rhi);
        for (int i = 0; i < 300; ++i) {
            const double x = xr * std::pow(kXhi / xr, i / 299.0), y = AppliedFit(u.fm, u.gm, x) / AppliedFit(u.fd, u.gd, x);
            rf->SetPoint(i, x, y); rlo = std::min(rlo, y); rhi = std::max(rhi, y);
        }
        rf->SetLineColor(kRatioFitCol); rf->SetLineWidth(2);
        const bool last = ip == n - 1;
        Pad10(rlo, rhi);
        if (last) rhi = rlo + (rhi - rlo) / 0.62;   // room for the ratio-pad legend row
        NiceRange(rlo, rhi);

        std::vector<LegEnt> le;
        if (last) {
            le.push_back({u.gd, "#splitline{" + gDataTex + ", " + ctrTex + ",}{P(2mu4 | mu4, #DeltaR > 0.8)}", "PE"});
            le.push_back({u.gm, "#splitline{Pythia8 + HIJING MC, " + ctrTex + " occupancy,}{P(mu4 | reconstructed #mu)}", "PE"});
            le.push_back({cd, "data fit", "L"});
            le.push_back({cm, "MC fit", "L"});
            if (gEqOverride.empty()) for (const auto& e : F.eq) le.push_back({nullptr, Form(e.c_str(), piv, piv), ""});
            else for (const auto& e : gEqOverride) le.push_back({nullptr, e, ""});
            le.push_back({nullptr, "efficiency = min(#varepsilon(p_{T}), 1)", ""});
            MakeRoom(le, lo, hi);
        }
        TPad* cell = CellPad(c, ip, g, tag);
        Sub s = MakeSub(cell, Form("%s_%d", tag.c_str(), ip));
        s.top->cd();
        TH1F* f1 = s.top->DrawFrame(kXlo, lo, kXhi, hi); StyleAxes(f1, false, "efficiency");
        UnitLine(lo, hi);
        cd->Draw("L same"); cm->Draw("L same");
        u.gd->Draw("PZ same"); u.gm->Draw("PZ same");
        Label(s.top, chgTex + ",  " + QLabel(u.r));
        if (last) DrawLeg(le);
        s.bot->cd();
        TH1F* f2 = s.bot->DrawFrame(kXlo, rlo, kXhi, rhi); StyleAxes(f2, true, "MC / data", "p_{T} [GeV]");
        UnitLine(rlo, rhi);
        rf->Draw("L same");
        rp->Draw("PZ same");
        if (last) {   // the ratio pad's own entries (the top-pad legend is full)
            auto* lr = new TLegend(0.21, 0.70, 0.95, 0.92);
            lr->SetNColumns(2); lr->SetBorderSize(0); lr->SetFillStyle(0);
            lr->SetTextFont(43); lr->SetTextSize(kLegFont); lr->SetMargin(0.15);
            lr->AddEntry(rp, "MC / data", "PE"); lr->AddEntry(rf, "MC fit / data fit", "L");
            lr->Draw();
        }
    }
    RequireDataArea(path);
    c.SaveAs(path.c_str());
}

}  // namespace PbPbMcVsData

void plot_pbpb_mu4_mc_vs_data(int ctr_bin = 0, std::string variant = "", std::string dsample = "data24")
{
    using namespace PbPbMcVsData;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::kXhi = 60.0;
    const DrCorrSample id = GetDrCorrSample("overlay", true, 24, ctr_bin);
    const bool fp = !variant.empty();
    if (fp && variant.rfind("fp_", 0) != 0) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: variant = fp_<method>");
    if (fp && dsample != "data24" && dsample != "data24_25_26") throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: data sample = data24 | data24_25_26");
    if (!fp && dsample != "data24") throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: the default-form comparison is data24 only");
    const std::string kDAT = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
    DrCorrRequireNoMu4Variant("plot_pbpb_mu4_mc_vs_data");   // nominal MC singles, fixed output path
    TFile* fm = Split::Open(fp ? "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/mc_trig_eff/singles_fits/fullpt_mono/single_mu_effcy_pT_fit_iso_" + variant + ".root"
                               : DrCorrSinglesFitFile(id, true));
    if (!fp) MCTrigEffBinning::CheckStamp(fm, "plot_pbpb_mu4_mc_vs_data (MC)");
    if (!Mu4FineQEta::IsStamped(fm)) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: MC fit file not Mu4FineQEta-stamped");
    // (the D11 shared-shape guard was dropped 2026-11-15: that variant and Mu4FineQEta::SharedShapeKey were removed, d26c9b5)
    const std::string dpath = kDAT + (dsample == "data24" ? "pbpb_2024" : "pbpb_2024_2025_2026") + "/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_"
                            + (fp ? "iso_" + variant : std::string(Mu4FineQEta::DefaultFormName())) + ".root";
    TFile* fd = Split::Open(dpath);
    if (!Mu4FineQEta::IsStamped(fd)) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: data fit file not Mu4FineQEta-stamped");
    auto* smp = dynamic_cast<TNamed*>(fd->Get("sample"));
    if (!smp || std::string(smp->GetTitle()) != dsample) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: data file is not " + dsample);
    gDataTex = dsample == "data24" ? "Pb+Pb 2024 data" : "Pb+Pb 2024+25+26 data";
    std::string formula;
    if (fp) {
        auto* ms = dynamic_cast<TNamed*>(fm->Get("sample"));
        if (!ms || std::string(ms->GetTitle()) != "mc") throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: MC file sample is not mc");
        for (TFile* f : {fm, fd}) {
            auto* mt = dynamic_cast<TNamed*>(f->Get("iso_method"));
            if (!mt || std::string(mt->GetTitle()) != variant) throw std::runtime_error(std::string("plot_pbpb_mu4_mc_vs_data: method is not ") + variant + " in " + f->GetName());
        }
        formula = Get<TNamed>(fd, "iso_formula")->GetTitle();
        // equation lines: only the D form (the fitted candidate) is drawn here; limits/ordering from the file
        if (formula != "[0]/(1.0+TMath::Exp(([1]-x)/[2]))*(1.0+[3]*TMath::Exp(-(x-4)/[5])+[4]*TMath::Exp(-(x-4)/[5])*TMath::Exp(-(x-4)/[5]))")
            throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: full-pT equation text implemented for the D form only");
        double slo = 0, shi = 0, glo = 0, ghi = 0; int gn = 0;
        if (sscanf(Get<TNamed>(fd, "iso_scale_limits")->GetTitle(), "%lf %lf", &slo, &shi) != 2) throw std::runtime_error("bad iso_scale_limits");
        if (sscanf(Get<TNamed>(fd, "iso_grid")->GetTitle(), "%lf %lf %d", &glo, &ghi, &gn) != 3) throw std::runtime_error("bad iso_grid");
        const double wmax = std::stod(Get<TNamed>(fd, "iso_width_max")->GetTitle()), delta = std::stod(Get<TNamed>(fd, "iso_delta")->GetTitle());
        for (TFile* f : {fm}) if (std::string(Get<TNamed>(f, "iso_scale_limits")->GetTitle()) != Get<TNamed>(fd, "iso_scale_limits")->GetTitle()
                                 || std::string(Get<TNamed>(f, "iso_width_max")->GetTitle()) != Get<TNamed>(fd, "iso_width_max")->GetTitle())
            throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: MC and data limits differ");
        gEqOverride = {"#varepsilon_{c} = A / [1 + exp((x_{0}-p_{T})/w)] #times [1 + b u + d u^{2}]",
                       Form("u = exp(-(p_{T}-4 GeV)/#lambda),  #lambda #leq %g GeV,  0.2 #leq w #leq %g GeV", shi, wmax),
                       delta < 0 ? std::string("6 classes fitted independently")
                                 : Form("6 classes joint: #varepsilon_{j} #geq #varepsilon_{i} - %.2f, j more peripheral, %g-%g GeV", delta, glo, ghi)};
        if (formula != Get<TNamed>(fm, "iso_formula")->GetTitle()) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: MC and data formulas differ");
    }

    const auto& qr = Mu4FineQEta::RangesOf(fm);
    if (&qr != &Mu4FineQEta::RangesOf(fd)) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: q*eta binning differs");
    const std::string ctrTex = Form("%d-%d%%", id.ctr_lo, id.ctr_hi);
    const std::string dir = fp ? kDAT + "plots/pbpb_trigger_efficiency/mu4_fine_q_eta/centrality_dependence_fullpt_mono/" + variant + "/mc_vs_" + dsample
                                   + Form("/ctr%d_%d/", id.ctr_lo, id.ctr_hi)
                               : id.singles_base + DrCorrStepDir(id.key, "step1") + "/mc_vs_data/";
    for (size_t ic = 0; ic < 2; ++ic) {
        std::vector<Unit> all;
        for (const auto& r : qr) {
            const std::string sfx = pairToSuffix(r);
            const std::string dn0 = "pt2nd_vs_q_eta2nd" + id.ctr_tag + "_" + kDataSign[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
            const std::string mn = fp ? dn0 : "mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx;
            const std::string dn = "pt2nd_vs_q_eta2nd" + id.ctr_tag + "_" + kDataSign[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
            Unit u{r, CloneG(Get<TGraphAsymmErrors>(fd, "g_" + dn)), CloneG(Get<TGraphAsymmErrors>(fm, "g_" + mn)),
                   Get<TF1>(fd, "f_" + dn), Get<TF1>(fm, "f_" + mn)};
            if (fp) {
                if (std::string(u.fd->GetTitle()) != formula || std::string(u.fm->GetTitle()) != formula) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: TF1 is not the file formula: " + dn);
            } else { CheckForm(fd, u.fd); CheckForm(fm, u.fm); }
            all.push_back(u);
        }
        for (const auto& gr : Mu4FineQEta::SplitGroups(qr)) {
            std::vector<Unit> sub;
            for (int i : gr.idx) sub.push_back(all[i]);
            DrawPNG(OutPath(dir, SplitName(kCharges[ic], gr.tag.c_str())), "mvd_" + kCharges[ic] + "_" + gr.tag, sub, kChargeTex[ic], ctrTex);
        }
    }
}
