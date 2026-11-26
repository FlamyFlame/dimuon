// Pb+Pb single-muon mu4 efficiency (Step 1): CENTRALITY SHAPE COMPARISON of the fitted functions as applied.
// Tracking doc: docs/tracking/pbpb_overlay_full_efficiencies.md (D11 centrality-binned fits; 2026-11-16 plan).
// Purpose: show whether the centrality dependence is an overall normalization only (flat ratio below) or also
// changes the pT shape -- the assumption behind a "centrality-integrated fit x centrality factor" (reversed, D11).
//
// Per 0.1 q*eta subplot: the default-form fit of each of the 6 crossx centrality classes (AppliedFit = evaluated
// from the first measured point, capped at 1), overlaid; ratio pad = eps(class) / eps(10-20 %). Nothing refitted.
// Inputs (single sources, as plot_pbpb_mu4_mc_vs_data.cxx):
//   mc     DrCorrSinglesFitFile(overlay FULL, Tight, ctr_bin) = FitMCSinglesEffcy production (free per-centrality fits)
//   dataYY pbpb_20YY/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_<default form>.root, `_ctr<lo>_<hi>` objects
// Output: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/centrality_dependence/<sample>/  (was mc_based/pbpb24_full_centrality_dependence/step1_single_mu4/ until 2026-11-26)
//         step1_eff_pt_{muplus,muminus}_q_eta_<group>.png  (one PNG per Mu4FineQEta::SplitGroups chunk)
// Usage: root -l -b -q 'plot_pbpb_mu4_centrality_shapes.cxx+("mc")'   // or "data23" | "data24" | "data25" | "data26" | "data24_25_26" (combined baseline)
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace PbPbCtrShapes {
using namespace Split;

const std::string kOutRoot = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mu4_fine_q_eta/"
                             "centrality_dependence/";
const int kNCtr = 6, kRefCtr = 2;   // crossx classes 0-5,5-10,10-20,20-30,30-50,50-80; reference 10-20 %
const std::vector<Color_t> kCtrCol = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 1, kBlue + 2, kViolet + 1};
const std::vector<Style_t> kCtrMk  = {20, 21, 22, 23, 33, 34};
// classes whose measured points are drawn (most central, reference, most peripheral): lets the reader judge whether a
// difference between curves is significant (review it.1)
const std::vector<int> kPtsCtr = {0, 2, 5};
bool HasPts(int k) { return std::find(kPtsCtr.begin(), kPtsCtr.end(), k) != kPtsCtr.end(); }

struct Unit { std::pair<float, float> r; TGraphAsymmErrors* g[kNCtr]; TF1* f[kNCtr]; };

TGraph* Curve(const TF1* f, const TGraph* g, const TF1* fref, const TGraph* gref, Color_t col, double& lo, double& hi,
              TGraph** ratio, double& rlo, double& rhi)
{
    const double x0 = Mu4FineQEta::FitEvalMin(f, g);
    auto* c = new TGraph(300);
    for (int i = 0; i < 300; ++i) {
        const double x = x0 * std::pow(kXhi / x0, i / 299.0), y = AppliedFit(f, g, x);
        c->SetPoint(i, x, y); lo = std::min(lo, y); hi = std::max(hi, y);
    }
    c->SetLineColor(col); c->SetLineWidth(2);
    // ratio on the common range of the two curves
    const double xr = std::max(x0, Mu4FineQEta::FitEvalMin(fref, gref));
    *ratio = new TGraph(300);
    for (int i = 0; i < 300; ++i) {
        const double x = xr * std::pow(kXhi / xr, i / 299.0), y = AppliedFit(f, g, x) / AppliedFit(fref, gref, x);
        (*ratio)->SetPoint(i, x, y); rlo = std::min(rlo, y); rhi = std::max(rhi, y);
    }
    (*ratio)->SetLineColor(col); (*ratio)->SetLineWidth(2);
    return c;
}

void DrawPNG(const std::string& path, const std::string& tag, const std::vector<Unit>& us, const std::string& chgTex,
             const std::string& sampleTex, const std::vector<std::string>& ctrTex)
{
    const int n = (int)us.size();
    const Grid gr = SplitGridFor(n);
    TCanvas c(("c_" + tag).c_str(), "", gr.W, gr.H);
    const double piv = us.at(0).f[0]->GetXmin();
    const FitForm& F = DefaultForm();
    for (int ip = 0; ip < n; ++ip) {
        const Unit& u = us[ip];
        double lo = 1e9, hi = -1e9, rlo = 1e9, rhi = -1e9;
        std::vector<TGraph*> cv(kNCtr), rv(kNCtr);
        for (int k = 0; k < kNCtr; ++k) {
            if (u.f[k]->GetXmin() != piv) throw std::runtime_error("plot_pbpb_mu4_centrality_shapes: fit pivot differs");
            cv[k] = Curve(u.f[k], u.g[k], u.f[kRefCtr], u.g[kRefCtr], kCtrCol[k], lo, hi, &rv[k], rlo, rhi);
        }
        // measured points of the kPtsCtr classes (+ their ratio to the reference FIT, as applied)
        std::vector<TGraphAsymmErrors*> rp(kNCtr, nullptr);
        for (int k : kPtsCtr) {
            StyleG(u.g[k], kCtrCol[k], kCtrMk[k], 0.8);
            Extent(u.g[k], lo, hi);
            if (k == kRefCtr) continue;
            auto* r = new TGraphAsymmErrors();
            for (int i = 0; i < u.g[k]->GetN(); ++i) {
                const double x = u.g[k]->GetX()[i], ref = AppliedFit(u.f[kRefCtr], u.g[kRefCtr], x);
                if (ref <= 0.) continue;
                const int j = r->GetN();
                r->SetPoint(j, x, u.g[k]->GetY()[i] / ref);
                r->SetPointError(j, 0., 0., u.g[k]->GetErrorYlow(i) / ref, u.g[k]->GetErrorYhigh(i) / ref);
                if (u.g[k]->GetErrorYhigh(i) / ref < 0.3) { rlo = std::min(rlo, r->GetY()[j]); rhi = std::max(rhi, r->GetY()[j]); }
            }
            StyleG(r, kCtrCol[k], kCtrMk[k], 0.7);
            rp[k] = r;
        }
        Pad10(lo, hi); Pad10(rlo, rhi); NiceRange(rlo, rhi);
        std::vector<LegEnt> le;
        if (ip == 0) {
            le.push_back({nullptr, sampleTex, ""});
            for (int k = 0; k < kNCtr; ++k) {
                if (HasPts(k)) { cv[k]->SetMarkerStyle(kCtrMk[k]); cv[k]->SetMarkerColor(kCtrCol[k]); }
                le.push_back({cv[k], ctrTex[k] + (HasPts(k) ? " points, fit" : " fit"), HasPts(k) ? "LP" : "L"});
            }
            MakeRoom(le, lo, hi);
        } else if (ip == n - 1) {
            for (const auto& e : F.eq) le.push_back({nullptr, Form(e.c_str(), piv, piv), ""});
            le.push_back({nullptr, "efficiency = min(#varepsilon(p_{T}), 1)", ""});
            MakeRoom(le, lo, hi);
        }
        TPad* cell = CellPad(c, ip, gr, tag);
        Sub s = MakeSub(cell, Form("%s_%d", tag.c_str(), ip));
        s.top->cd();
        TH1F* f1 = s.top->DrawFrame(kXlo, lo, kXhi, hi); StyleAxes(f1, false, "efficiency");
        UnitLine(lo, hi);
        for (auto* g : cv) g->Draw("L same");
        for (int k : kPtsCtr) u.g[k]->Draw("PZ same");
        Label(s.top, chgTex + ",  " + QLabel(u.r));
        if (!le.empty()) DrawLeg(le);
        s.bot->cd();
        TH1F* f2 = s.bot->DrawFrame(kXlo, rlo, kXhi, rhi);
        StyleAxes(f2, true, ("ratio to " + ctrTex[kRefCtr]).c_str(), "p_{T} [GeV]");
        UnitLine(rlo, rhi);
        for (auto* g : rv) g->Draw("L same");
        for (auto* r : rp) if (r) r->Draw("PZ same");
    }
    RequireDataArea(path);
    c.SaveAs(path.c_str());
}
}  // namespace PbPbCtrShapes

void plot_pbpb_mu4_centrality_shapes(std::string sample = "mc")
{
    using namespace PbPbCtrShapes;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::kXhi = 60.0;
    const bool is_mc = (sample == "mc");
    const bool is_comb = (sample == "data24_25_26");
    int year = 0;
    if (!is_mc && !is_comb) {
        if (sample.rfind("data", 0) != 0 || sample.size() != 6) throw std::runtime_error("sample = mc | data23 | data24 | data25 | data26 | data24_25_26");
        year = std::stoi(sample.substr(4));
        if (year < 23 || year > 26) throw std::runtime_error("data year must be 23-26");
    }
    TFile* fd = nullptr;
    if (!is_mc) {
        const std::string ydir = is_comb ? "pbpb_2024_2025_2026" : Form("pbpb_20%d", year);
        const std::string dpath = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/" + ydir + "/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_"
                                + std::string(Mu4FineQEta::DefaultFormName()) + ".root";
        fd = Split::Open(dpath);
        if (!Mu4FineQEta::IsStamped(fd)) throw std::runtime_error("data fit file not Mu4FineQEta-stamped: " + dpath);
        auto* smp = dynamic_cast<TNamed*>(fd->Get("sample"));
        if (!smp || std::string(smp->GetTitle()) != sample) throw std::runtime_error("data fit file sample is not " + sample);
    }
    std::vector<TFile*> fm(kNCtr, nullptr);
    std::vector<DrCorrSample> ids;
    std::vector<std::string> ctrTex;
    for (int k = 0; k < kNCtr; ++k) {
        ids.push_back(GetDrCorrSample("overlay", true, 24, k));
        ctrTex.push_back(Form("%d-%d%%", ids[k].ctr_lo, ids[k].ctr_hi));
        if (is_mc) {
            fm[k] = Split::Open(DrCorrSinglesFitFile(ids[k], true));
            MCTrigEffBinning::CheckStamp(fm[k], "plot_pbpb_mu4_centrality_shapes (MC)");
            if (!Mu4FineQEta::IsStamped(fm[k])) throw std::runtime_error("MC fit file not Mu4FineQEta-stamped");
        }
    }
    const auto& qr = Mu4FineQEta::RangesOf(is_mc ? fm[0] : fd);
    for (int k = 1; is_mc && k < kNCtr; ++k)
        if (&Mu4FineQEta::RangesOf(fm[k]) != &qr) throw std::runtime_error("q*eta binning differs between centrality files");
    const std::string sampleTex = is_mc ? "Pythia8 + HIJING overlay MC, P(mu4 | reco #mu)"
                                        : "Pb+Pb " + std::string(is_comb ? "2024+25+26" : Form("20%d", year)) + " data, P(2mu4 | mu4, #DeltaR > 0.8)";
    const std::string dir = kOutRoot + sample + "/";
    for (size_t ic = 0; ic < 2; ++ic) {
        std::vector<Unit> all;
        for (const auto& r : qr) {
            const std::string sfx = pairToSuffix(r);
            Unit u; u.r = r;
            for (int k = 0; k < kNCtr; ++k) {
                TFile* f = is_mc ? fm[k] : fd;
                const std::string nm = is_mc ? "mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx
                                             : "pt2nd_vs_q_eta2nd" + ids[k].ctr_tag + "_" + kDataSign[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                u.g[k] = CloneG(Get<TGraphAsymmErrors>(f, "g_" + nm));
                u.f[k] = Get<TF1>(f, "f_" + nm);
                if (!Mu4FineQEta::IsDefaultForm(u.f[k])) throw std::runtime_error("not the default form: " + nm);
            }
            all.push_back(u);
        }
        for (const auto& gr : Mu4FineQEta::SplitGroups(qr)) {
            std::vector<Unit> sub;
            for (int i : gr.idx) sub.push_back(all[i]);
            DrawPNG(OutPath(dir, SplitName(kCharges[ic], gr.tag.c_str())), "cs_" + sample + kCharges[ic] + "_" + gr.tag, sub,
                    kChargeTex[ic], sampleTex, ctrTex);
        }
    }
}
