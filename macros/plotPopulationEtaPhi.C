// USAGE
//
// Binary:
//
// ./build/bin/plotPopulationEtaPhi -input out.root -label 2024ppRef_MC
//   -json data/json/jetvetomaps_Summer24Prompt24_RunBCDEFGHI_V1.json
//   # needs a runJetHealth -population 1 output
//   # -map jetvetomap|jetvetomap_all (default jetvetomap_all)
//   # -collection ak4PF|akCs4PF (default the first in the file)
//   # -dataset name (pad title, default = label)
//   # -output dir   (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotPopulationEtaPhi.C("out.root", "2024ppRef_MC",
//   "data/json/jetvetomaps_X.json")'
//
// 2 x 2 of PF jets passing the jet ID in (eta, phi): every jet, jets outside
// the veto map, their difference, and the veto map itself. Per centrality
// class, <label>/<collection>/<cent>/population/etaphi/

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TCanvas.h"
#include "TFile.h"
#include "TH2D.h"
#include "THnSparse.h"
#include "TLatex.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

#include "nsbsw/fitting/GaussFits.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "plotting/Population.h"
#include "plotting/VetoMap.h"

#include <algorithm>
#include <exception>
#include <iostream>
#include <string>

using namespace nsbsw::plotting;

namespace {

void StylePopEtaPhi(TH2 *h) {
  h->SetTitle("");
  h->GetXaxis()->SetTitle("#eta_{jet}");
  h->GetYaxis()->SetTitle("#phi_{jet}");
  h->GetXaxis()->CenterTitle();
  h->GetYaxis()->CenterTitle();
  h->GetXaxis()->SetTitleSize(0.05);
  h->GetYaxis()->SetTitleSize(0.05);
  h->GetXaxis()->SetTitleOffset(1.0);
  h->GetYaxis()->SetTitleOffset(0.9);
  h->GetXaxis()->SetLabelSize(0.04);
  h->GetYaxis()->SetLabelSize(0.04);
  h->GetZaxis()->SetLabelSize(0.035);
}

// left above right when both are given (a dataset path takes most of the
// pad width)
void PopPadTitle(const TString &left, const TString &right = "",
                 double size = 0.030) {
  TLatex tex;
  tex.SetNDC();
  tex.SetTextFont(42);
  tex.SetTextSize(size);
  tex.SetTextAlign(11);
  const bool both = !left.IsNull() && !right.IsNull();
  tex.DrawLatex(0.12, both ? 0.957 : 0.925, left);
  tex.SetTextAlign(31);
  tex.DrawLatex(0.86, 0.925, right);
}

// one centrality class
void DrawEtaPhi(const PlotInput &in, const Region &cent, const TString &label,
                const TString &jsonPath, const TString &type, TString dataset,
                const TString &base) {
  using P = PopulationHists;
  if (dataset.IsNull()) {
    dataset = label;
  }
  if (!in.IsPP()) {
    dataset += ", " + cent.title;
  }

  THnSparse *hs = in.Sparse("hs_population_PF");
  const int mapAxis = P::kPopOutside + MapIndex(type);
  TH2D *hMap = LoadVetoMapHist(jsonPath, type);
  SetRegion(hs->GetAxis(P::kPopHiBin), cent);

  // jets passing the jet ID only (not said on the plot): all, then outside
  // the veto map
  hs->GetAxis(P::kPopID)->SetRange(2, 2);
  TH2D *hAll = hs->Projection(P::kPopPhi, P::kPopEta);
  hAll->SetName("pop_etaphi_all");
  hAll->SetDirectory(nullptr);
  hs->GetAxis(mapAxis)->SetRange(2, 2);
  TH2D *hPass = hs->Projection(P::kPopPhi, P::kPopEta);
  hPass->SetName("pop_etaphi_pass");
  hPass->SetDirectory(nullptr);
  for (int a : {mapAxis, (int)P::kPopID, (int)P::kPopHiBin}) {
    hs->GetAxis(a)->SetRange();
  }
  TH2D *hDiff = (TH2D *)hAll->Clone("pop_etaphi_diff");
  hDiff->SetDirectory(nullptr);
  hDiff->Add(hPass, -1.0);

  // same z range before and after
  double zMin = 0.0;
  for (int b = 0; b < hAll->GetNcells(); b++) {
    const double v = hAll->GetBinContent(b);
    if (v > 0 && (zMin == 0.0 || v < zMin)) {
      zMin = v;
    }
  }
  const double zMax = hAll->GetMaximum();

  TCanvas *c = new TCanvas("c_pop_etaphi_" + label, "", 1600, 1600);
  c->Divide(2, 2, 0.001, 0.001);
  for (int i = 1; i <= 4; i++) {
    c->cd(i);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.14);
    gPad->SetTopMargin(0.09);
    gPad->SetBottomMargin(0.12);
  }

  c->cd(1);
  gPad->SetLogz();
  StylePopEtaPhi(hAll);
  hAll->SetMinimum(0.999 * zMin);
  hAll->SetMaximum(zMax);
  hAll->Draw("colz");
  PopPadTitle(dataset + ", " + in.collection, "all jets");

  c->cd(2);
  gPad->SetLogz();
  StylePopEtaPhi(hPass);
  hPass->SetMinimum(0.999 * zMin);
  hPass->SetMaximum(zMax);
  hPass->Draw("colz");
  PopPadTitle("", "outside veto map");

  c->cd(3);
  gPad->SetLogz();
  StylePopEtaPhi(hDiff);
  // cells with nothing removed left blank (a leftover bin error would get
  // them painted)
  double dMin = 0.0;
  for (int b = 0; b < hDiff->GetNcells(); b++) {
    const double v = hDiff->GetBinContent(b);
    if (v <= 1e-9 * hAll->GetBinContent(b)) {
      hDiff->SetBinContent(b, 0.0);
      hDiff->SetBinError(b, 0.0);
    } else if (dMin == 0.0 || v < dMin) {
      dMin = v;
    }
  }
  hDiff->SetMinimum(0.999 * dMin);
  hDiff->Draw("colz");
  PopPadTitle("", "all jets #minus outside veto map");

  // vetoed cells as filled boxes, leaves the palette to the other pads
  c->cd(4);
  StylePopEtaPhi(hMap);
  hMap->SetFillColor(HiroshigeNightBlue());
  hMap->SetLineColor(HiroshigeNightBlue());
  hMap->Draw("box");
  gPad->RedrawAxis();
  PopPadTitle(gSystem->BaseName(jsonPath), type, 0.025);

  const TString outDir = PlotDir(base, label, in, cent) + "/population/etaphi";
  gSystem->mkdir(outDir, true);
  c->SaveAs(Form("%s/population_etaphi_%s_%s_%s.png", outDir.Data(),
                 label.Data(), type.Data(), cent.key.Data()));
  delete c;
}

} // namespace

void plotPopulationEtaPhi(TString input, TString label, TString jsonPath,
                          TString type = "jetvetomap_all", TString dataset = "",
                          TString outDir = "", TString collection = "") {
  SetupPlotStyle();
  gStyle->SetPalette(kBird);
  gStyle->SetNumberContours(255);
  const PlotInput in = OpenOutput(input, collection);
  for (const Region &cent : CentRegions(in.IsPP())) {
    DrawEtaPhi(in, cent, label, jsonPath, type, dataset, outDir);
  }
  std::cout << "Plots in " << PlotDir(outDir, label, in, {0, 0, "", ""})
            << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotPopulationEtaPhi -input out.root -label name -json maps.json"
      " [-map jetvetomap|jetvetomap_all] [-collection ak4PF] [-dataset name]"
      " [-output dir]\n";

  const std::string input = GetFlag(argc, argv, "-input");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string json = GetFlag(argc, argv, "-json");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string dataset = GetFlag(argc, argv, "-dataset");
  const std::string map = GetFlag(argc, argv, "-map", "jetvetomap_all");
  const std::string collection = GetFlag(argc, argv, "-collection");
  if (input.empty() || label.empty() || json.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotPopulationEtaPhi(input, label, json, map, dataset, output, collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
