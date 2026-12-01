// Pb+Pb DATA mu4 efficiency: the COARSE-centrality high-pT fits H_C of the 10 GeV stitch (docs/tracking/pbpb_mu4_highpt_coarse_ctr_stitch.md §3a-b).
// Per 0.1 q*eta panel: the coarse-class T&P points (>= 9.79 GeV), both high-pT forms (hi_invpt1 solid, hi_expu1 dashed) and, for a
// single year, the 2024+25+26 hi_invpt1 fit (benchmark, grey). Ratio pad: everything / this sample's hi_invpt1 fit.
// Curves drawn on the applied range [10, 60] GeV, capped at 1. Nothing refitted (fit_pbpb_mu4_highpt_stitch.cxx products).
// Output: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/centrality_dependence/<sample>/high_pt_coarse_ctr_fit/
//         eff_pt_<charge>_ctr<C>_q_eta_<group>.png
// Usage: root -l -b -q 'plot_pbpb_mu4_highpt_fits.cxx+("data24")'
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace PbPbHighPt {
using namespace Split;
const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
const std::string kOut = kDA + "plots/pbpb_trigger_efficiency/mu4_fine_q_eta/centrality_dependence/";
const double kXl = 9.0, kPs = 10.0;
std::string Dir(const std::string& s)
{
    if (s == "data24_25_26") return kDA + "pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/";
    return kDA + "pbpb_20" + s.substr(4) + "/trig_eff_fit_form_study_0p1_q_eta/";
}
TFile* OpenFit(const std::string& s, const std::string& form)
{
    TFile* f = Open(Dir(s) + "single_mu_effcy_pT_fit_stitch10_" + form + ".root");
    auto* n = dynamic_cast<TNamed*>(f->Get("sample"));
    if (!n || std::string(n->GetTitle()) != s) throw std::runtime_error("plot_pbpb_mu4_highpt_fits: file sample is not " + s);
    return f;
}
// the hi_expu1 failure mode (doc R1): b -> -1 with a small lambda puts a cliff between the first point (x ~ 11 GeV) and the anchor 10 GeV
// (either direction: |H(10)/H(x_first) - 1| > 5 % over ~1 GeV is a cliff, not a plateau slope)
bool Cliff(const TF1* f, const TGraph* g) { return g->GetN() > 0 && std::fabs(std::min(f->Eval(kPs), 1.0) / std::min(f->Eval(g->GetX()[0]), 1.0) - 1.0) > 0.05; }
TGraph* Curve(const TF1* f, Color_t col, Style_t ls, const TF1* ref, TGraph** rat, double& lo, double& hi, double& rlo, double& rhi)
{
    auto* c = new TGraph(200); *rat = new TGraph(200);
    for (int i = 0; i < 200; ++i) {
        const double x = kPs * std::pow(kXhi / kPs, i / 199.0), y = std::min(f->Eval(x), 1.0);
        c->SetPoint(i, x, y); lo = std::min(lo, y); hi = std::max(hi, y);
        const double r = y / std::min(ref->Eval(x), 1.0);
        (*rat)->SetPoint(i, x, r); rlo = std::min(rlo, r); rhi = std::max(rhi, r);
    }
    for (TGraph* g : {c, *rat}) { g->SetLineColor(col); g->SetLineStyle(ls); g->SetLineWidth(2); }
    return c;
}
}  // namespace PbPbHighPt

void plot_pbpb_mu4_highpt_fits(std::string sample)
{
    using namespace PbPbHighPt;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    kXhi = 60.0;
    const bool comb = sample == "data24_25_26";
    TFile* fi = OpenFit(sample, "hi_invpt1");
    TFile* fe = OpenFit(sample, "hi_expu1");
    TFile* fc = comb ? nullptr : OpenFit("data24_25_26", "hi_invpt1");
    const auto& qr = Mu4FineQEta::Ranges();
    const std::string yTex = comb ? "2024+25+26" : "20" + sample.substr(4);
    const std::vector<std::string> ctag = {"_ctr0_10", "_ctr10_80"}, ctex = {"0-10%", "10-80%"};
    for (int ic = 0; ic < 2; ++ic)
        for (int k = 0; k < 2; ++k)
            for (const auto& grp : Mu4FineQEta::SplitGroups(qr)) {
                const int n = (int)grp.idx.size();
                const Grid gr = SplitGridFor(n);
                const std::string tag = "hp_" + sample + kCharges[ic] + ctag[k] + grp.tag;
                TCanvas c(("c_" + tag).c_str(), "", gr.W, gr.H);
                bool anyCliff = false;   // legend note only in PNGs that show a "*"
                for (int ip = 0; ip < n; ++ip) {
                    const auto& r = qr[grp.idx[ip]];
                    const std::string b0 = "pt2nd_vs_q_eta2nd" + ctag[k] + "_" + kDataSign[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                    anyCliff |= Cliff(Get<TF1>(fe, "fH_" + b0), Get<TGraphAsymmErrors>(fi, "gH_" + b0));
                }
                for (int ip = 0; ip < n; ++ip) {
                    const auto& r = qr[grp.idx[ip]];
                    const std::string base = "pt2nd_vs_q_eta2nd" + ctag[k] + "_" + kDataSign[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                    auto* g = CloneG(Get<TGraphAsymmErrors>(fi, "gH_" + base));
                    TF1* hi_ = Get<TF1>(fi, "fH_" + base);
                    TF1* he = Get<TF1>(fe, "fH_" + base);
                    double lo = 1e9, hi = -1e9, rlo = 1e9, rhi = -1e9;
                    TGraph *ri, *re, *rc = nullptr;
                    TGraph* ci = Curve(hi_, kBlue + 1, 1, hi_, &ri, lo, hi, rlo, rhi);
                    TGraph* ce = Curve(he, kRed + 1, 2, hi_, &re, lo, hi, rlo, rhi);
                    TGraph* cc = fc ? Curve(Get<TF1>(fc, "fH_" + base), kGray + 2, 1, hi_, &rc, lo, hi, rlo, rhi) : nullptr;
                    StyleG(g, kBlack, 20, 0.9);
                    Extent(g, lo, hi);
                    auto* rp = new TGraphAsymmErrors();
                    for (int i = 0; i < g->GetN(); ++i) {
                        const double ref = std::min(hi_->Eval(g->GetX()[i]), 1.0);
                        const int j = rp->GetN();
                        rp->SetPoint(j, g->GetX()[i], g->GetY()[i] / ref);
                        rp->SetPointError(j, 0, 0, g->GetErrorYlow(i) / ref, g->GetErrorYhigh(i) / ref);
                        if (g->GetErrorYhigh(i) / ref < 0.3) { rlo = std::min(rlo, rp->GetY()[j]); rhi = std::max(rhi, rp->GetY()[j]); }
                    }
                    StyleG(rp, kBlack, 20, 0.8);
                    rlo = std::max(rlo, 0.0); rhi = std::min(rhi, 3.0);
                    Pad10(lo, hi); Pad10(rlo, rhi); NiceRange(rlo, rhi);
                    lo = std::max(lo, 0.0);
                    std::vector<LegEnt> le;
                    if (ip == 0) {
                        le.push_back({g, "Pb+Pb " + yTex + " data, " + ctex[k] + ", P(2mu4 | mu4, #DeltaR > 0.8)", "PE"});
                        le.push_back({ci, "fit: P [1 + b (10 GeV / p_{T})]", "L"});
                        le.push_back({ce, "fit: P [1 + b exp(-(p_{T}-10 GeV)/#lambda)]", "L"});
                        if (cc) le.push_back({cc, "fit: P [1 + b (10 GeV / p_{T})], 2024+25+26", "L"});
                        le.push_back({nullptr, "efficiency = min(fit, 1)", ""});
                        if (anyCliff) le.push_back({nullptr, "* : dashed fit changes by > 5% between the first point and 10 GeV", ""});
                        MakeRoom(le, lo, hi);
                    }
                    TPad* cell = CellPad(c, ip, gr, tag);
                    Sub s = MakeSub(cell, Form("%s_%d", tag.c_str(), ip));
                    s.top->cd();
                    TH1F* f1 = s.top->DrawFrame(kXl, lo, kXhi, hi); StyleAxes(f1, false, "efficiency");
                    if (1.0 > lo && 1.0 < hi) { auto* l = new TLine(kXl, 1, kXhi, 1); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); }
                    if (cc) cc->Draw("L same");
                    ce->Draw("L same"); ci->Draw("L same"); g->Draw("PZ same");
                    Label(s.top, kChargeTex[ic] + ",  " + QLabel(r) + (Cliff(he, g) ? "  *" : ""));
                    if (!le.empty()) DrawLeg(le);
                    s.bot->cd();
                    TH1F* f2 = s.bot->DrawFrame(kXl, rlo, kXhi, rhi); StyleAxes(f2, true, "ratio to solid blue", "p_{T} [GeV]");
                    if (1.0 > rlo && 1.0 < rhi) { auto* l = new TLine(kXl, 1, kXhi, 1); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); }
                    if (rc) rc->Draw("L same");
                    re->Draw("L same"); rp->Draw("PZ same");
                }
                const std::string path = OutPath(kOut + sample + "/high_pt_coarse_ctr_fit/",
                                                 "eff_pt_" + kCharges[ic] + ctag[k] + "_q_eta_" + grp.tag + ".png");
                RequireDataArea(path);
                gSystem->mkdir(gSystem->DirName(path.c_str()), kTRUE);
                c.SaveAs(path.c_str());
            }
}
