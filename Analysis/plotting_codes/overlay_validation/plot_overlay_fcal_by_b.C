// plot_overlay_fcal_by_b.C — DIAGNOSIS plot (exempt from /review-plot): FCal SumEt of the HIJING-overlay
// skimmed NTUPs per HIJING impact-parameter interval, normalized to unit area. Purpose: check the
// "b > 12 fm" HIJING sample 860253 (tracking doc hijing_overlay_pbpb24_full_sample_skim.md R3), whose
// generator record shows b = 0 fm. b is NOT stored in the NTUP; FCal_Et (MeV, as PbPbExtras.c reads it,
// converted to TeV here) is the event-activity proxy. Event-level quantity -> no muon/pair selection.
//
// Input: text file, one line per NTUP file: <cfg tag>\t<sample>\t<path or root:// url>
// Usage: root -l -b -q 'plot_overlay_fcal_by_b.C("filelist.txt")'
#include <TChain.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

static const std::string kPlotBase = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";

void plot_overlay_fcal_by_b(const char* filelist,
                            const char* outdir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa")
{
    if (std::string(outdir).rfind(kPlotBase, 0) != 0)
        throw std::runtime_error("outdir must be under " + kPlotBase);
    gSystem->mkdir(outdir, true);
    gStyle->SetOptStat(0);

    std::map<std::string, TChain*> chains;
    std::ifstream in(filelist);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::string cfg, sample, path;
        std::getline(ss, cfg, '\t'); std::getline(ss, sample, '\t'); std::getline(ss, path, '\t');
        if (!chains.count(cfg)) chains[cfg] = new TChain("HeavyIonD3PD");
        chains[cfg]->Add(path.c_str());
    }

    // panel definitions: {cfg tag, legend label, colour}
    struct Entry { std::string cfg, label; int col; };
    const std::vector<std::vector<Entry>> panels = {
        {{"TEST_vtxz-71_2mm_b0_5fm", "b 0-5 fm (r17913 test)", kBlack},
         {"vtxz-71_2mm_b5_9fm", "b 5-9 fm", kBlue},
         {"vtxz-71_2mm_b9_12fm", "b 9-12 fm", kGreen + 2},
         {"vtxz-71_2mm_b12pfm", "b > 12 fm (860253)", kRed}},
        {{"vtxz-28_5mm_b0_5fm", "b 0-5 fm, z = -28.5 mm", kBlack},
         {"vtxz-4_8mm_b0_5fm", "b 0-5 fm, z = -4.8 mm", kGray + 2},
         {"vtxz-28_5mm_b5_9fm", "b 5-9 fm, z = -28.5 mm", kBlue},
         {"vtxz-28_5mm_b9_12fm", "b 9-12 fm, z = -28.5 mm", kGreen + 2},
         {"vtxz-71_2mm_b12pfm", "b > 12 fm, z = -71.2 mm", kRed}}};
    const std::vector<std::string> titles = {"vertex z = -71.2 mm", "all available vertex z"};

    TCanvas c("c", "", 1600, 650);
    c.Divide(2, 1);
    std::vector<TH1D*> keep;
    for (size_t ip = 0; ip < panels.size(); ++ip) {
        c.cd(ip + 1);
        gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03);
        TLegend* leg = new TLegend(0.40, 0.62, 0.96, 0.90);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.035);
        double ymax = 0;
        std::vector<TH1D*> hs;
        for (auto& e : panels[ip]) {
            if (!chains.count(e.cfg)) { printf("missing %s\n", e.cfg.c_str()); continue; }
            TChain* ch = chains[e.cfg];
            ch->SetBranchStatus("*", 0); ch->SetBranchStatus("FCal_Et", 1);
            std::string hn = Form("h_%zu_%s", ip, e.cfg.c_str());
            TH1D* h = new TH1D(hn.c_str(), "", 144, -0.2, 7.0);
            ch->Draw(Form("FCal_Et*1e-6>>%s", hn.c_str()), "", "goff");
            printf("%-26s N=%8.0f  mean=%.3f TeV  rms=%.3f TeV  under=%g over=%g\n", e.cfg.c_str(),
                   h->GetEntries(), h->GetMean(), h->GetRMS(), h->GetBinContent(0), h->GetBinContent(145));
            if (h->Integral() > 0) h->Scale(1.0 / h->Integral());
            h->SetLineColor(e.col); h->SetLineWidth(2);
            ymax = std::max(ymax, h->GetBinContent(h->GetMaximumBin()));
            leg->AddEntry(h, Form("%s (N = %.0f)", e.label.c_str(), h->GetEntries()), "l");
            hs.push_back(h); keep.push_back(h);
        }
        for (size_t i = 0; i < hs.size(); ++i) {
            hs[i]->SetMaximum(1.75 * ymax);
            hs[i]->GetXaxis()->SetTitle("FCal #Sigma#it{E}_{T} [TeV]");
            hs[i]->GetYaxis()->SetTitle("normalized to unit area");
            hs[i]->Draw(i ? "hist same" : "hist");
        }
        leg->Draw();
        TLatex t; t.SetNDC(); t.SetTextSize(0.04);
        t.DrawLatex(0.15, 0.92, Form("HIJING overlay Pb+Pb 2024, %s", titles[ip].c_str()));
    }
    std::string out = std::string(outdir) + "/fcal_et_by_impact_parameter.png";
    c.SaveAs(out.c_str());
}
