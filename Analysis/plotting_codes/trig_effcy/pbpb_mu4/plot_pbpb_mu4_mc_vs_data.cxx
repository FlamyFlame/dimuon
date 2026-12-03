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
// =================================================================================================
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace PbPbMcVsData {

using namespace Split;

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
            le.push_back({u.gd, "#splitline{Pb+Pb 2024 data, " + ctrTex + ",}{P(2mu4 | mu4, #DeltaR > 0.8)}", "PE"});
            le.push_back({u.gm, "#splitline{Pythia8 + HIJING MC, " + ctrTex + " occupancy,}{P(mu4 | reconstructed #mu)}", "PE"});
            le.push_back({cd, "data fit", "L"});
            le.push_back({cm, "MC fit", "L"});
            for (const auto& e : F.eq) le.push_back({nullptr, Form(e.c_str(), piv, piv), ""});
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

void plot_pbpb_mu4_mc_vs_data(int ctr_bin = 0)
{
    using namespace PbPbMcVsData;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::kXhi = 60.0;
    const DrCorrSample id = GetDrCorrSample("overlay", true, 24, ctr_bin);
    TFile* fm = Split::Open(DrCorrSinglesFitFile(id, true));
    MCTrigEffBinning::CheckStamp(fm, "plot_pbpb_mu4_mc_vs_data (MC)");
    if (!Mu4FineQEta::IsStamped(fm)) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: MC fit file not Mu4FineQEta-stamped");
    // (the D11 shared-shape guard was dropped 2026-11-15: that variant and Mu4FineQEta::SharedShapeKey were removed, d26c9b5)
    const std::string dpath = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_2024/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_"
                            + std::string(Mu4FineQEta::DefaultFormName()) + ".root";
    TFile* fd = Split::Open(dpath);
    if (!Mu4FineQEta::IsStamped(fd)) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: data fit file not Mu4FineQEta-stamped");
    auto* smp = dynamic_cast<TNamed*>(fd->Get("sample"));
    if (!smp || std::string(smp->GetTitle()) != "data24") throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: data file is not data24");

    const auto& qr = Mu4FineQEta::RangesOf(fm);
    if (&qr != &Mu4FineQEta::RangesOf(fd)) throw std::runtime_error("plot_pbpb_mu4_mc_vs_data: q*eta binning differs");
    const std::string ctrTex = Form("%d-%d%%", id.ctr_lo, id.ctr_hi);
    const std::string dir = id.singles_base + DrCorrStepDir(id.key, "step1") + "/mc_vs_data/";
    for (size_t ic = 0; ic < 2; ++ic) {
        std::vector<Unit> all;
        for (const auto& r : qr) {
            const std::string sfx = pairToSuffix(r);
            const std::string mn = "mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx;
            const std::string dn = "pt2nd_vs_q_eta2nd" + id.ctr_tag + "_" + kDataSign[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
            Unit u{r, CloneG(Get<TGraphAsymmErrors>(fd, "g_" + dn)), CloneG(Get<TGraphAsymmErrors>(fm, "g_" + mn)),
                   Get<TF1>(fd, "f_" + dn), Get<TF1>(fm, "f_" + mn)};
            CheckForm(fd, u.fd); CheckForm(fm, u.fm);
            all.push_back(u);
        }
        for (const auto& gr : Mu4FineQEta::SplitGroups(qr)) {
            std::vector<Unit> sub;
            for (int i : gr.idx) sub.push_back(all[i]);
            DrawPNG(OutPath(dir, SplitName(kCharges[ic], gr.tag.c_str())), "mvd_" + kCharges[ic] + "_" + gr.tag, sub, kChargeTex[ic], ctrTex);
        }
    }
}
