// Pb+Pb single-muon mu4 efficiency (Step 1): CENTRALITY SHAPE COMPARISON of the fitted functions as applied.
// Tracking doc: docs/tracking/pbpb_overlay_full_efficiencies.md (D11 centrality-binned fits; 2026-11-16 plan).
// Purpose: show whether the centrality dependence is an overall normalization only (flat ratio below) or also
// changes the pT shape -- the assumption behind a "centrality-integrated fit x centrality factor" (reversed, D11).
//
// Per 0.1 q*eta subplot: the default-form fit + measured points of each of the 6 crossx centrality classes (AppliedFit = evaluated
// from the first measured point, capped at 1), overlaid; ratio pad = eps(class) / eps(10-20 %). Nothing refitted.
// Inputs (single sources, as plot_pbpb_mu4_mc_vs_data.cxx):
//   mc     DrCorrSinglesFitFile(overlay FULL, Tight, ctr_bin) = FitMCSinglesEffcy production (free per-centrality fits)
//   dataYY pbpb_20YY/trig_eff_fit_form_study_0p1_q_eta/single_mu_effcy_pT_fit_<default form>.root, `_ctr<lo>_<hi>` objects
// STITCHED variant (variant = "stitch10_<hform>", data only; docs/tracking/pbpb_mu4_highpt_coarse_ctr_stitch.md): the curves are the
//   per-class low-pT fit below 10 GeV stitched (anchor k_c) to the coarse-centrality (0-10 / 10-80 %) high-pT fit
//   (fit_pbpb_mu4_highpt_stitch.cxx, file single_mu_effcy_pT_fit_<variant>.root); points = the per-class measured points as before.
// Output: original (variant ""): plots/pbpb_trigger_efficiency/mu4_fine_q_eta/centrality_dependence_ctr_binned_original/<sample>/
//           (was centrality_dependence/ until 2026-11-30, USER: that name now holds the stitched procedure)
//         stitched: .../mu4_fine_q_eta/centrality_dependence/<sample>/
//         step1_eff_pt_{muplus,muminus}_q_eta_<group>.png  (one PNG per Mu4FineQEta::SplitGroups chunk)
// Usage: root -l -b -q 'plot_pbpb_mu4_centrality_shapes.cxx+("mc")'   // or "data23" | "data24" | "data25" | "data26" | "data24_25_26" (combined baseline)
//        root -l -b -q 'plot_pbpb_mu4_centrality_shapes.cxx+("data24", "stitch10_hi_invpt1")'
// SMOOTHED variant (variant = "smooth10_<hform>", procedure B, doc D6; fit_pbpb_mu4_highpt_stitch_smooth.cxx): (1-t) L_c + t s_c H_C,
//   C^1 blend in ln pT over the file's blend window (dotted lines) -> .../mu4_fine_q_eta/centrality_dependence_smooth/<sample>/
//        root -l -b -q 'plot_pbpb_mu4_centrality_shapes.cxx+("data24", "smooth10_hi_invpt1")'
// ISOTONIC variant (variant = "iso_<method>", docs/tracking/pbpb_mu4_ctr_isotonic_fit.md; fit_pbpb_mu4_ctr_isotonic.cxx): the 6 classes
//   fitted JOINTLY with the high-pT ordering penalty -> .../mu4_fine_q_eta/centrality_dependence_isotonic/<method>/<sample>/
//        root -l -b -q 'plot_pbpb_mu4_centrality_shapes.cxx+("data24", "iso_split_inv_d03")'

#include "../mc_based/plot_mu4_singles_qeta_split.cxx"

namespace PbPbCtrShapes {
using namespace Split;

const std::string kPlotMu4 = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mu4_fine_q_eta/";
const std::string kOutRootOrig = kPlotMu4 + "centrality_dependence_ctr_binned_original/";
const std::string kOutRootStitch = kPlotMu4 + "centrality_dependence/";
const std::string kOutRootSmooth = kPlotMu4 + "centrality_dependence_smooth/";
const std::string kOutRootIso = kPlotMu4 + "centrality_dependence_isotonic/";
const std::string kOutRootFullPt = kPlotMu4 + "centrality_dependence_fullpt_mono/";   // iso_fp_* (pbpb_mu4_fullpt_monotonic_fit.md)
const std::string kMCFullPtDir = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/mc_trig_eff/singles_fits/fullpt_mono/";
const double kStitchPt = 10.0;   // = fit_pbpb_mu4_highpt_stitch.cxx kPs (checked against the file's stitch_pt)
// drawn equation of the stitched curves (%g = the low-pT pivot, as the default form)
const std::vector<std::string>& StitchEq(const std::string& hform)
{
    static const std::vector<std::string> inv = {
        "#varepsilon_{c} = L_{c}(p_{T}),  p_{T} < 10 GeV",
        "#varepsilon_{c} = L_{c}(10) H_{C}(p_{T}) / H_{C}(10),  p_{T} #geq 10 GeV",
        "L_{c} = P / [1 + exp((x_{0}-p_{T})/w)],  w #geq 0.2 GeV",
        "    #times [1 + b u + d u^{2}],  u = exp(-(p_{T}-%g)/#lambda),  #lambda #leq 15 GeV",
        "H_{C} = P' [1 + b' (10 GeV / p_{T})]",
        "c = centrality class;  C = 0-10%%, 10-80%%"};
    static const std::vector<std::string> ex = {inv[0], inv[1], inv[2], inv[3], "H_{C} = P' [1 + b' exp(-(p_{T}-10)/#lambda')]", inv[5]};
    if (hform == "hi_invpt1") return inv;
    if (hform == "hi_expu1") return ex;
    throw std::runtime_error("plot_pbpb_mu4_centrality_shapes: unknown high-pT form " + hform);
}
// procedure B (D6): blend window [pa, pb] from the file
std::vector<std::string> SmoothEq(const std::string& hform, double pa, double pb, double smin)
{
    if (hform != "hi_invpt1") throw std::runtime_error("plot_pbpb_mu4_centrality_shapes: smoothed variant only for hi_invpt1");
    const auto& in = StitchEq(hform);
    // empty strings = spacer rows: the superscripts of the t line otherwise overprint the L_c subscript of the line above
    return {"#varepsilon_{c} = [1 - t] L_{c}(p_{T}) + t s_{c} H_{C}(p_{T})", "",
            Form("t = 3v^{2} - 2v^{3},  v = clamp(ln(p_{T}/%.4g GeV) / ln(%.4g/%.4g), 0, 1)", pa, pb, pa), "",
            in[2], in[3], in[4],
            Form("s_{c} H_{C} fitted to the class-c points with p_{T} #geq %.3g GeV", smin),
            in[5]};
}
// isotonic variant: equation lines from the file's iso_kind / iso_delta / iso_grid / blend_window
std::vector<std::string> IsoEq(TFile* fd)
{
    auto rd = [&](const char* k) {
        auto* n = dynamic_cast<TNamed*>(fd->Get(k));
        if (!n) throw std::runtime_error(std::string("isotonic fit file has no ") + k);
        return std::string(n->GetTitle());
    };
    const std::string kind = rd("iso_kind");
    const double delta = std::stod(rd("iso_delta"));
    double glo = 0, ghi = 0; int gn = 0;
    if (sscanf(rd("iso_grid").c_str(), "%lf %lf %d", &glo, &ghi, &gn) != 3) throw std::runtime_error("bad iso_grid");
    if (kind.rfind("fullpt_", 0) == 0) {   // docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md: one full-range form per class
        const std::string fm = kind.substr(7);
        const bool sh = fm.size() > 3 && fm.substr(fm.size() - 3) == "_sh";
        const std::string f = sh ? fm.substr(0, fm.size() - 3) : fm;
        double slo = 0, shi = 0;
        if (sscanf(rd("iso_scale_limits").c_str(), "%lf %lf", &slo, &shi) != 2) throw std::runtime_error("bad iso_scale_limits");
        double wmax = 10.0;   // default-form limit; files of the w-bounded variants carry iso_width_max
        if (auto* wm = dynamic_cast<TNamed*>(fd->Get("iso_width_max"))) wmax = std::stod(wm->GetTitle());
        std::vector<std::string> v = {"#varepsilon_{c} = A / [1 + exp((x_{0}-p_{T})/w)] #times S(p_{T})", Form("0.2 #leq w #leq %g GeV", wmax)};
        if (f == "D") { v.push_back("S = 1 + b u + d u^{2},  u = exp(-(p_{T}-4 GeV)/#lambda)"); v.push_back(Form("#lambda #leq %g GeV", shi)); }
        else if (f == "E") { v.push_back("S = 1 + b [1 - exp(-(p_{T}-4 GeV)/#lambda)]"); v.push_back(Form("#lambda #leq %g GeV", shi)); }
        else if (f == "H") { v.push_back("S = 1 + b p_{T}^{n} / (p_{T}^{n} + c^{n})"); v.push_back(Form("%g #leq c #leq %g GeV", slo, shi)); }
        else if (f == "U") { v.push_back("S = 1 + b [p_{T} / (p_{T} + c)]^{a}"); v.push_back(Form("%g #leq c #leq %g GeV", slo, shi)); }
        else if (f == "R") { v.push_back("S = 1 + b v + d v^{2},  v = c / (p_{T} - 4 GeV + c)"); v.push_back(Form("c #leq %g GeV", shi)); }
        else throw std::runtime_error("unknown full-pT form " + f);
        if (sh) v.push_back("shape parameters common to the 6 classes");
        v.push_back(delta < 0 ? std::string("6 classes fitted independently (no ordering)")
                              : Form("joint fit: #varepsilon_{j} #geq #varepsilon_{i} - %.2f for j more peripheral, %g-%g GeV", delta, glo, ghi));
        return v;
    }
    const std::string L1 = "L_{c} = P / [1 + exp((x_{0}-p_{T})/w)],  w #geq 0.2 GeV";
    const std::string L2 = "    #times [1 + b u + d u^{2}],  u = exp(-(p_{T}-%g)/#lambda),  #lambda #leq 15 GeV";
    std::vector<std::string> v;
    if (kind == "full") v = {"#varepsilon_{c} = L_{c}(p_{T})", L1, L2};
    else {
        double pa = 0, pb = 0;
        if (sscanf(rd("blend_window").c_str(), "%lf %lf", &pa, &pb) != 2 || !(pa > 0 && pb > pa)) throw std::runtime_error("bad blend_window");
        const std::string H = kind == "inv" ? "H_{c} = A_{c} [1 + #beta_{c} (10 GeV / p_{T})]" : kind == "sb" ? "H_{c} = A_{c} [1 + #beta (10 GeV / p_{T})],  #beta common"
                            : kind == "const" ? "H_{c} = A_{c}" : "";
        if (H.empty()) throw std::runtime_error("unknown iso_kind " + kind);
        v = {"#varepsilon_{c} = [1 - t] L_{c}(p_{T}) + t H_{c}(p_{T})", "",
             Form("t = 3v^{2} - 2v^{3},  v = clamp(ln(p_{T}/%.4g GeV) / ln(%.4g/%.4g), 0, 1)", pa, pb, pa), "", L1, L2, H};
    }
    v.push_back(delta < 0 ? std::string("6 classes fitted independently (no ordering)")
                          : Form("joint fit: %s_{j} #geq %s_{i} - %.2f for j more peripheral, %g-%g GeV", kind == "full" ? "#varepsilon" : "H", kind == "full" ? "#varepsilon" : "H",
                                 delta, glo, ghi));
    return v;
}
const int kNCtr = 6, kRefCtr = 2;   // crossx classes 0-5,5-10,10-20,20-30,30-50,50-80; reference 10-20 %
const std::vector<Color_t> kCtrCol = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 1, kBlue + 2, kViolet + 1};
const std::vector<Style_t> kCtrMk  = {20, 21, 22, 23, 33, 34};
// classes whose measured points are drawn: ALL 6 (USER 2026-11-30; was 0-5 %, 10-20 %, 50-80 % only): lets the reader
// judge whether a difference between curves is significant (review it.1)
const std::vector<int> kPtsCtr = {0, 1, 2, 3, 4, 5};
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
             const std::string& sampleTex, const std::vector<std::string>& ctrTex, const std::vector<std::string>* eq = nullptr,
             const std::vector<double>& vlines = {})
{
    const int n = (int)us.size();
    const Grid gr = SplitGridFor(n);
    TCanvas c(("c_" + tag).c_str(), "", gr.W, gr.H);
    const double piv = us.at(0).f[0]->GetXmin();
    const std::vector<std::string>& EQ = eq ? *eq : DefaultForm().eq;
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
            for (const auto& e : EQ) le.push_back({nullptr, Form(e.c_str(), piv, piv), ""});
            le.push_back({nullptr, "efficiency = min(#varepsilon(p_{T}), 1)", ""});
            MakeRoom(le, lo, hi);
        }
        TPad* cell = CellPad(c, ip, gr, tag);
        Sub s = MakeSub(cell, Form("%s_%d", tag.c_str(), ip));
        s.top->cd();
        TH1F* f1 = s.top->DrawFrame(kXlo, lo, kXhi, hi); StyleAxes(f1, false, "efficiency");
        UnitLine(lo, hi);
        for (double xv : vlines) { auto* l = new TLine(xv, lo, xv, hi); l->SetLineStyle(3); l->SetLineColor(kGray + 1); l->Draw(); }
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

void plot_pbpb_mu4_centrality_shapes(std::string sample = "mc", std::string variant = "")
{
    using namespace PbPbCtrShapes;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::kXhi = 60.0;
    const bool is_mc = (sample == "mc");
    const bool is_comb = (sample == "data24_25_26");
    const bool stitched = !variant.empty();
    const bool smooth = variant.rfind("smooth10_", 0) == 0;
    const bool iso = variant.rfind("iso_", 0) == 0;
    const bool fullpt = variant.rfind("iso_fp_", 0) == 0;   // full-pT monotonic fits: data AND mc
    if (stitched && ((is_mc && !fullpt) || (!smooth && !iso && variant.rfind("stitch10_", 0) != 0)))
        throw std::runtime_error("variant = stitch10_<hform> | smooth10_<hform> | iso_<method> (data), iso_fp_<method> (data, mc)");
    const std::string hform = stitched ? variant.substr(9) : "";
    std::vector<std::string> eqv;
    std::vector<double> vlines;
    int year = 0;
    if (!is_mc && !is_comb) {
        if (sample.rfind("data", 0) != 0 || sample.size() != 6) throw std::runtime_error("sample = mc | data23 | data24 | data25 | data26 | data24_25_26");
        year = std::stoi(sample.substr(4));
        if (year < 23 || year > 26) throw std::runtime_error("data year must be 23-26");
    }
    TFile* fd = nullptr;
    if (!is_mc || fullpt) {
        const std::string ydir = is_comb ? "pbpb_2024_2025_2026" : Form("pbpb_20%d", year);
        const std::string dpath = (is_mc ? kMCFullPtDir : "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/" + ydir + "/trig_eff_fit_form_study_0p1_q_eta/")
                                + "single_mu_effcy_pT_fit_" + (stitched ? variant : std::string(Mu4FineQEta::DefaultFormName())) + ".root";
        fd = Split::Open(dpath);
        if (!Mu4FineQEta::IsStamped(fd)) throw std::runtime_error("data fit file not Mu4FineQEta-stamped: " + dpath);
        auto* smp = dynamic_cast<TNamed*>(fd->Get("sample"));
        if (!smp || std::string(smp->GetTitle()) != sample) throw std::runtime_error("data fit file sample is not " + sample);
        if (iso) {
            auto* mt = dynamic_cast<TNamed*>(fd->Get("iso_method"));
            if (!mt || "iso_" + std::string(mt->GetTitle()) != variant) throw std::runtime_error("isotonic fit file method is not " + variant);
            eqv = IsoEq(fd);
            if (auto* bw = dynamic_cast<TNamed*>(fd->Get("blend_window"))) { double pa = 0, pb = 0; sscanf(bw->GetTitle(), "%lf %lf", &pa, &pb); vlines = {pa, pb}; }
        }
        if (stitched && !smooth && !iso) {
            auto* sp = dynamic_cast<TNamed*>(fd->Get("stitch_pt"));
            if (!sp || std::fabs(std::stod(sp->GetTitle()) - kStitchPt) > 1e-9) throw std::runtime_error("stitch point of the file is not 10 GeV");
            eqv = StitchEq(hform); vlines = {kStitchPt};
        }
        if (smooth) {
            auto* bw = dynamic_cast<TNamed*>(fd->Get("blend_window"));
            if (!bw) throw std::runtime_error("smoothed fit file has no blend_window");
            double pa = 0, pb = 0;
            if (sscanf(bw->GetTitle(), "%lf %lf", &pa, &pb) != 2 || !(pa > 0 && pb > pa)) throw std::runtime_error("bad blend_window");
            auto* sm = dynamic_cast<TNamed*>(fd->Get("s_fit_min_pt"));
            if (!sm) throw std::runtime_error("smoothed fit file has no s_fit_min_pt");
            eqv = SmoothEq(hform, pa, pb, std::stod(sm->GetTitle())); vlines = {pa, pb};
        }
    }
    std::vector<TFile*> fm(kNCtr, nullptr);
    std::vector<DrCorrSample> ids;
    std::vector<std::string> ctrTex;
    for (int k = 0; k < kNCtr; ++k) {
        ids.push_back(GetDrCorrSample("overlay", true, 24, k));
        ctrTex.push_back(Form("%d-%d%%", ids[k].ctr_lo, ids[k].ctr_hi));
        if (is_mc && !fullpt) {
            DrCorrRequireNoMu4Variant("plot_pbpb_mu4_centrality_shapes (MC)");   // nominal MC singles, fixed output path
            fm[k] = Split::Open(DrCorrSinglesFitFile(ids[k], true));
            MCTrigEffBinning::CheckStamp(fm[k], "plot_pbpb_mu4_centrality_shapes (MC)");
            if (!Mu4FineQEta::IsStamped(fm[k])) throw std::runtime_error("MC fit file not Mu4FineQEta-stamped");
        }
    }
    const bool mcprod = is_mc && !fullpt;   // the MC production files (one per class)
    const auto& qr = Mu4FineQEta::RangesOf(mcprod ? fm[0] : fd);
    for (int k = 1; mcprod && k < kNCtr; ++k)
        if (&Mu4FineQEta::RangesOf(fm[k]) != &qr) throw std::runtime_error("q*eta binning differs between centrality files");
    const std::string sampleTex = is_mc ? "Pythia8 + HIJING overlay MC, P(mu4 | reco #mu)"
                                        : "Pb+Pb " + std::string(is_comb ? "2024+25+26" : Form("20%d", year)) + " data, P(2mu4 | mu4, #DeltaR > 0.8)";
    const std::string dir = (fullpt ? kOutRootFullPt + variant.substr(4) + "/" : iso ? kOutRootIso + variant.substr(4) + "/" : smooth ? kOutRootSmooth : stitched ? kOutRootStitch : kOutRootOrig) + sample + "/";
    for (size_t ic = 0; ic < 2; ++ic) {
        std::vector<Unit> all;
        for (const auto& r : qr) {
            const std::string sfx = pairToSuffix(r);
            Unit u; u.r = r;
            for (int k = 0; k < kNCtr; ++k) {
                TFile* f = mcprod ? fm[k] : fd;
                const std::string nm = mcprod ? "mc_pt_vs_q_eta_" + kCharges[ic] + "_" + sfx
                                             : "pt2nd_vs_q_eta2nd" + ids[k].ctr_tag + "_" + kDataSign[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                u.g[k] = CloneG(Get<TGraphAsymmErrors>(f, "g_" + nm));
                u.f[k] = Get<TF1>(f, "f_" + nm);
                if (!stitched && !Mu4FineQEta::IsDefaultForm(u.f[k])) throw std::runtime_error("not the default form: " + nm);
                if (fullpt && std::string(u.f[k]->GetTitle()) != Get<TNamed>(fd, "iso_formula")->GetTitle())
                    throw std::runtime_error("TF1 is not the file's full-pT formula: " + nm);
                if (iso && !fullpt && !(Mu4FineQEta::IsDefaultForm(u.f[k]) || std::string(u.f[k]->GetTitle()).find(")*(" + Mu4FineQEta::DefaultFormula(u.f[k]->GetXmin()) + ")+") != std::string::npos))
                    throw std::runtime_error("not an isotonic default-form / blended TF1: " + nm);
                if (stitched && !smooth && !iso && std::string(u.f[k]->GetTitle()).rfind("(x<10)*(" + Mu4FineQEta::DefaultFormula(u.f[k]->GetXmin()) + ")", 0) != 0)
                    throw std::runtime_error("not a stitched default-form TF1: " + nm);
                if (smooth && std::string(u.f[k]->GetTitle()).find(")*(" + Mu4FineQEta::DefaultFormula(u.f[k]->GetXmin()) + ")+") == std::string::npos)
                    throw std::runtime_error("not a procedure-B default-form TF1: " + nm);
            }
            all.push_back(u);
        }
        for (const auto& gr : Mu4FineQEta::SplitGroups(qr)) {
            std::vector<Unit> sub;
            for (int i : gr.idx) sub.push_back(all[i]);
            DrawPNG(OutPath(dir, SplitName(kCharges[ic], gr.tag.c_str())), "cs_" + sample + kCharges[ic] + "_" + gr.tag, sub,
                    kChargeTex[ic], sampleTex, ctrTex, stitched ? &eqv : nullptr, vlines);
        }
    }
}
