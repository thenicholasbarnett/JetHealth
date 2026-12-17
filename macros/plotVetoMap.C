// USAGE
//
// Binary:
//
// ./build/bin/plotVetoMap -json data/json/jetvetomaps_X.json
//   # -map name     (default jetvetomap)
//   # -output dir   (default plots/vetomap)
//
// Interpreted:
//
// root -l -b -q 'macros/plotVetoMap.C("data/json/jetvetomaps_X.json")'
//
// eta-phi cells vetoed by one map type of a JME jet veto map JSON
// (correctionlib format), on the map's own binning.

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TCanvas.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

#include "nsbsw/fitting/GaussFits.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "plotting/Population.h"
#include "plotting/VetoMap.h"

#include <exception>
#include <iostream>
#include <string>

using namespace nsbsw::plotting;

void plotVetoMap(TString jsonPath, TString type = "jetvetomap",
                 TString outDir = "plots/vetomap") {

  SetupPlotStyle();

  TH2D *h = LoadVetoMapHist(jsonPath, type);
  const int nVetoed = (int)h->Integral();

  TCanvas *c = new TCanvas("c_vetomap", "", 800, 800);
  c->SetLeftMargin(0.12);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.08);
  c->SetBottomMargin(0.12);

  // one color, vetoed cells only
  Int_t color = HiroshigeNightBlue();
  gStyle->SetPalette(1, &color);
  h->SetMinimum(0.5);
  h->SetMaximum(1.0);
  h->GetXaxis()->SetTitle("#eta_{jet}");
  h->GetYaxis()->SetTitle("#phi_{jet}");
  h->GetXaxis()->CenterTitle();
  h->GetYaxis()->CenterTitle();
  h->GetXaxis()->SetTitleSize(0.05);
  h->GetYaxis()->SetTitleSize(0.05);
  h->GetXaxis()->SetTitleOffset(1.0);
  h->GetYaxis()->SetTitleOffset(1.0);
  h->GetXaxis()->SetLabelSize(0.04);
  h->GetYaxis()->SetLabelSize(0.04);
  h->Draw("col");
  gPad->RedrawAxis();

  // file name and map type above the frame
  TLatex tex;
  tex.SetNDC();
  tex.SetTextFont(42);
  tex.SetTextSize(0.026);
  tex.SetTextAlign(11);
  tex.DrawLatex(0.12, 0.93, gSystem->BaseName(jsonPath));
  tex.SetTextAlign(31);
  tex.DrawLatex(0.95, 0.93, type);

  gSystem->mkdir(outDir, true);
  TString base = gSystem->BaseName(jsonPath);
  base.ReplaceAll(".json", "");
  const TString out =
      Form("%s/%s_%s.png", outDir.Data(), base.Data(), type.Data());
  c->SaveAs(out);
  std::cout << type << ": " << nVetoed << " of "
            << h->GetNbinsX() * h->GetNbinsY() << " cells vetoed -> " << out
            << "\n";
  delete c;
  delete h;
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  const std::string json = GetFlag(argc, argv, "-json");
  const std::string map = GetFlag(argc, argv, "-map", "jetvetomap");
  const std::string output = GetFlag(argc, argv, "-output", "plots/vetomap");
  if (json.empty()) {
    std::cerr << "Usage: plotVetoMap -json vetomaps.json [-map name] [-output "
                 "dir]\n";
    return 1;
  }
  try {
    plotVetoMap(json, map, output);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
