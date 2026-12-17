// USAGE
//
// Binary:
//
// ./build/bin/plotVetoPt -input HP.root,ZB.root,MC.root -label HP,ZB,MC
//   # needs runJetHealth -population 1 outputs, all of one system
//   # -dataset "name1|name2|name3" (legend per input, ";" splits lines;
//   #    default the MC generator or the HLT path)
//   # -ptmin x       (only jets above x GeV)
//   # -collection ak4PF|akCs4PF (default the first in the file)
//   # -output dir    (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotVetoPt.C("ZB.root", "ZB")'
//
// Retained population against the event veto threshold, from the p_T^veto
// axes of hs_population_PF. p_T^veto of an event is the highest corrected pT
// among its jets that would veto it (jet ID, EMF < 0.9, inside the veto
// map), so the event survives a threshold T when p_T^veto <= T (JME: T = 15
// GeV). Only jets passing the jet ID enter (not said on the plots);
// fractions are of those jets (events: leading jets), weighted. Per
// centrality class:
//   <label>/<collection>/<cent>/vetopt/  per input: both maps, event veto
//                              alone and map + event veto; per |eta^reco|
//                              region, jets and events
//   .../vetopt/leadpt/         per input and map: events in slices of the
//                              leading jet pT
//   vetopt_compare/<collection>/<cent>/  every input on one plot, per map
//                              (two or more inputs)

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include "TSystem.h"

#include "nsbsw/fitting/GaussFits.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "plotting/Population.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <exception>
#include <string>
#include <vector>

using namespace nsbsw::plotting;
using namespace nsbsw::fitting;

namespace {

// x range of the threshold scans, from the forests' raw jet pT cut (10 GeV,
// corrected jets start near 11): below it the curves are flat
constexpr double kVpTMin = 10.0;
constexpr double kVpTMax = 500.0;
// thresholds printed per input
const std::vector<double> &VpPrintT() {
  static const std::vector<double> t = {10, 15, 20, 30, 50, 100};
  return t;
}

struct VpRegion {
  double absEtaMax;
  TString key;
};

const std::vector<VpRegion> &VpRegions() {
  static const std::vector<VpRegion> r = {
      {1.6, "eta1p6"}, {2.1, "eta2p1"}, {2.5, "eta2p5"}, {5.2, "eta5p2"}};
  return r;
}

// leading jet pT slices (events)
const std::vector<double> &VpLeadEdges() {
  static const std::vector<double> e = {0, 30, 50, 100, 200, 1000};
  return e;
}

// [map][kind][region][selection]: p_T^veto spectra (underflow = no vetoing
// jet), kind 0 every jet, 1 leading jet; selection 0 none, 1 outside the map;
// jets passing the jet ID only
using VpSpectra = std::vector<std::vector<std::vector<std::vector<TH1D *>>>>;
// [map][lead slice]: leading jets, every |eta|
using VpLead = std::vector<std::vector<TH1D *>>;

struct VpInput {
  TString label;
  std::vector<TString> sample;
  TString dir;
  VpSpectra spec;
  VpLead lead;
};

TH1D *VpHist(const TString &name, const TAxis *a) {
  TH1D *h = new TH1D(name, "", a->GetNbins(), a->GetXbins()->GetArray());
  h->SetDirectory(nullptr);
  h->Sumw2();
  return h;
}

void VpAdd(TH1D *h, int bin, double w, double e2) {
  h->SetBinContent(bin, h->GetBinContent(bin) + w);
  h->GetSumw2()->AddAt(h->GetSumw2()->At(bin) + e2, bin);
}

// ptMin > 0: only jets in corrected pT bins starting at or above it
void VpLoad(const PlotInput &pin, const Region &cent, VpInput &in,
            double ptMin) {
  using P = PopulationHists;
  const THnSparse *hs = pin.Sparse("hs_population_PF");
  const auto &regions = VpRegions();
  const auto &leadEdges = VpLeadEdges();
  const TAxis *vAxis = hs->GetAxis(P::kPopVetoPt);
  in.spec.assign(2, {});
  in.lead.assign(2, {});
  for (int m = 0; m < 2; m++) {
    in.spec[m].assign(2, std::vector<std::vector<TH1D *>>(
                             regions.size(), std::vector<TH1D *>(2)));
    for (int k = 0; k < 2; k++) {
      for (size_t r = 0; r < regions.size(); r++) {
        for (int s = 0; s < 2; s++) {
          in.spec[m][k][r][s] = VpHist(
              Form("vp_%s_%d_%d_%zu_%d", in.label.Data(), m, k, r, s), vAxis);
        }
      }
    }
    for (size_t p = 0; p + 1 < leadEdges.size(); p++) {
      in.lead[m].push_back(
          VpHist(Form("vpl_%s_%d_%zu", in.label.Data(), m, p), vAxis));
    }
  }

  std::vector<Int_t> x(hs->GetNdimensions());
  for (Long64_t i = 0; i < hs->GetNbins(); i++) {
    const double w = hs->GetBinContent(i, x.data());
    const double e2 = hs->GetBinError2(i);
    if (!InCent(hs, P::kPopHiBin, x.data(), cent)) {
      continue;
    }
    const double absEta =
        TMath::Abs(hs->GetAxis(P::kPopEta)->GetBinCenter(x[P::kPopEta]));
    const double pt = hs->GetAxis(P::kPopPt)->GetBinCenter(x[P::kPopPt]);
    if (x[P::kPopID] != 2 ||
        hs->GetAxis(P::kPopPt)->GetBinLowEdge(x[P::kPopPt]) < ptMin - 1e-9) {
      continue;
    }
    const bool lead = x[P::kPopLead] == 2;
    for (int m = 0; m < 2; m++) {
      const int vb = x[P::kPopVetoPt + m];
      const bool sel = x[P::kPopOutside + m] == 2;
      for (size_t r = 0; r < regions.size(); r++) {
        if (absEta > regions[r].absEtaMax) {
          continue;
        }
        for (int k = 0; k < (lead ? 2 : 1); k++) {
          VpAdd(in.spec[m][k][r][0], vb, w, e2);
          if (sel) {
            VpAdd(in.spec[m][k][r][1], vb, w, e2);
          }
        }
      }
      if (!lead) {
        continue;
      }
      for (size_t p = 0; p + 1 < leadEdges.size(); p++) {
        if (pt >= leadEdges[p] && pt < leadEdges[p + 1]) {
          VpAdd(in.lead[m][p], vb, w, e2);
        }
      }
    }
  }
}

// retained fraction against T: h's content at p_T^veto <= T over total
// (overflow included, it never passes); one point per bin edge, the first
// at the axis low edge (no vetoing jet at all). Error: binomial with
// weights, sqrt((1-f)^2 w2_pass + f^2 w2_fail) / total
TGraph *VpSurvival(const TH1D *h, double total) {
  TGraphErrors *g = new TGraphErrors();
  if (total <= 0) {
    return g;
  }
  const int nb = h->GetNbinsX();
  double w2All = 0.0;
  for (int b = 0; b <= nb + 1; b++) {
    w2All += h->GetSumw2()->At(b);
  }
  double sum = 0.0, w2 = 0.0;
  for (int b = 0; b <= nb; b++) {
    sum += h->GetBinContent(b);
    w2 += h->GetSumw2()->At(b);
    const double f = sum / total;
    const double err =
        std::sqrt((1 - f) * (1 - f) * w2 + f * f * std::max(0.0, w2All - w2)) /
        total;
    const int n = g->GetN();
    g->SetPoint(
        n, b == 0 ? h->GetXaxis()->GetXmin() : h->GetXaxis()->GetBinUpEdge(b),
        f);
    g->SetPointError(n, 0.0, err);
  }
  return g;
}

// a survival curve with its uncertainty band (same color, translucent)
void VpDraw(TGraph *g) {
  TGraph *band = (TGraph *)g->Clone();
  band->SetFillColorAlpha(g->GetLineColor(), 0.30);
  band->SetLineWidth(0);
  band->Draw("3 SAME");
  g->Draw("LX SAME");
}

double VpTotal(const TH1D *h) { return h->Integral(0, h->GetNbinsX() + 1); }

// retained fraction at T from a survival graph (T on a bin edge)
double VpAt(const TGraph *g, double T) {
  for (int i = 0; i < g->GetN(); i++) {
    if (g->GetX()[i] >= T * (1 - 1e-9)) {
      return g->GetY()[i];
    }
  }
  return g->GetN() ? g->GetY()[g->GetN() - 1] : 0.0;
}

void VpStyle(TGraph *g, Color_t c, int style) {
  g->SetLineColor(c);
  g->SetLineWidth(3);
  g->SetLineStyle(style);
}

TCanvas *VpCanvas(const TString &name) {
  TCanvas *c = new TCanvas(name, "", 800, 800);
  c->SetMargin(0.14, 0.06, 0.12, 0.08);
  c->SetLogx();
  return c;
}

// frame from kVpTMin to kVpTMax, y from just below the lowest curve to just
// above 1, plus the 15 GeV line; the legend sits bottom right. yMin > 0: the
// bottom of the frame instead, lower only when a curve goes below it (the
// legend then has to fit beside the curves)
void VpFrame(const TString &name, const std::vector<TGraph *> &g,
             const TString &yTitle, double yMin = 0.0) {
  double lo = 1.0;
  for (const TGraph *gr : g) {
    for (int i = 0; i < gr->GetN(); i++) {
      if (gr->GetX()[i] <= kVpTMax) {
        lo = std::min(lo, gr->GetY()[i]);
      }
    }
  }
  // room below the curves for the legend
  const double span = std::max(1.0 - lo, 0.01);
  const double yLo =
      yMin > 0 ? std::min(yMin, lo - 0.05 * span) : lo - 1.1 * span;
  const double yHi = 1.0 + 0.08 * span;
  TH1D *frame = new TH1D(name + "_frame", "", 1, kVpTMin, kVpTMax);
  frame->SetDirectory(nullptr);
  frame->GetYaxis()->SetRangeUser(yLo, yHi);
  frame->GetXaxis()->SetTitle("p_{T}^{veto} [GeV]");
  frame->GetYaxis()->SetTitle(yTitle);
  for (TAxis *a : {frame->GetXaxis(), frame->GetYaxis()}) {
    a->CenterTitle();
    a->SetTitleSize(0.04);
    a->SetLabelSize(0.035);
  }
  frame->GetXaxis()->SetMoreLogLabels();
  frame->GetXaxis()->SetNoExponent();
  frame->GetXaxis()->SetTitleOffset(1.3);
  frame->GetYaxis()->SetTitleOffset(1.7);
  frame->Draw("AXIS");
  TLine l;
  l.SetLineStyle(3);
  l.SetLineWidth(3);
  l.SetLineColor(kGray + 2);
  l.DrawLine(kPopVetoPt, yLo, kPopVetoPt, yHi);
  l.SetLineStyle(2);
  l.SetLineWidth(1);
  l.DrawLine(kVpTMin, 1.0, kVpTMax, 1.0);
}

TLegend *VpLegend(std::vector<TString> info, int nEntries, double x0 = 0.30) {
  const double row = 0.034;
  const TString path = TakePathLine(info);
  const double top = 0.15 + row * (info.size() + nEntries);
  TLegend *leg = new TLegend(x0, 0.15, 0.93, top);
  // a dataset path on one line of its own, right-aligned above the legend
  if (!path.IsNull()) {
    TLatex *t = new TLatex(0.92, top + 0.5 * row, path);
    t->SetNDC();
    t->SetTextFont(42);
    t->SetTextAlign(32);
    t->SetTextSize(0.028);
    t->Draw();
  }
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.028);
  for (const auto &line : info) {
    leg->AddEntry((TObject *)nullptr, line, "");
  }
  return leg;
}

// the same color for a sample whichever inputs are on the plot: HP black, ZB
// blue, MC red, anything else by position
Color_t VpInColor(const TString &label, size_t i,
                  const std::vector<Color_t> &colors) {
  if (label.BeginsWith("HP")) {
    return kBlack;
  }
  if (label.BeginsWith("ZB")) {
    return KlimtBlue();
  }
  if (label.BeginsWith("MC")) {
    return KlimtRed();
  }
  return colors[i % colors.size()];
}

// kind 0 jets, 1 events (counted by their leading jet, so the map applies to
// the leading jet); selection 0 event veto, 1 event veto + map
TString VpSelTitle(int k, int s) {
  if (!s) {
    return "event veto";
  }
  return k ? "event veto + leading jet outside map" : "event veto + map";
}

// jet collection line (plus suffix), then the jet pT cut on a line of its own
void VpJetLines(std::vector<TString> &info, const TString &collection,
                double ptMin, const TString &suffix = "") {
  info.push_back(collection + suffix);
  if (ptMin > 0) {
    info.push_back(Form("p_{T}^{jet} > %.0f GeV", ptMin));
  }
}

const char *VpMap(int m) { return VetoMapTypes[m]; }

TString VpEtaTitle(double absEtaMax) {
  return Form("|#eta^{reco}| < %.1f", absEtaMax);
}

const Color_t kVpMapColor[2] = {KlimtBlue(), KlimtRed()};

// one centrality class, every input
void DrawVetoPt(const std::vector<PlotInput> &pins, const Region &cent,
                const std::vector<TString> &labs,
                const std::vector<TString> &sets, const TString &base,
                double ptMin) {
  const TString collection = pins[0].collection, header = pins[0].header;
  std::vector<VpInput> in(pins.size());
  for (size_t i = 0; i < pins.size(); i++) {
    in[i].label = labs[i];
    in[i].sample =
        SampleLines(sets.empty() ? TString("") : sets[i], pins[i], cent);
    in[i].dir = PlotDir(base, labs[i], pins[i], cent) + "/vetopt";
    VpLoad(pins[i], cent, in[i], ptMin);
  }

  const auto &regions = VpRegions();
  const char *kindKey[2] = {"jets", "events"};
  const char *kindY[2] = {"Retained Jet Fraction", "Retained Event Fraction"};

  for (const VpInput &d : in) {
    const TString &dir = d.dir;
    gSystem->mkdir(dir + "/leadpt", true);

    // both maps, event veto alone (solid) and map + event veto (dashed)
    for (int k = 0; k < 2; k++) {
      for (size_t r = 0; r < regions.size(); r++) {
        std::vector<TGraph *> g;
        std::vector<TString> titles;
        for (int m = 0; m < 2; m++) {
          const double total = VpTotal(d.spec[m][k][r][0]);
          for (int s = 0; s < 2; s++) {
            TGraph *gr = VpSurvival(d.spec[m][k][r][s], total);
            VpStyle(gr, kVpMapColor[m], s ? 2 : 1);
            g.push_back(gr);
            titles.push_back(Form("%s, %s", VpMap(m), VpSelTitle(k, s).Data()));
          }
        }
        const TString name = Form("vetopt_%s_%s_%s", kindKey[k], d.label.Data(),
                                  regions[r].key.Data());
        TCanvas *c = VpCanvas(name);
        VpFrame(name, g, kindY[k]);
        for (TGraph *gr : g) {
          VpDraw(gr);
        }
        std::vector<TString> info = d.sample;
        VpJetLines(info, collection, ptMin);
        info.push_back(k ? VpEtaTitle(regions[r].absEtaMax) + " (leading jet)"
                         : VpEtaTitle(regions[r].absEtaMax));
        TLegend *leg = VpLegend(info, g.size(), k ? 0.17 : 0.30);
        for (size_t i = 0; i < g.size(); i++) {
          leg->AddEntry(g[i], titles[i], "l");
        }
        leg->Draw();
        DrawHeader(c, header, 0.035, 0.935);
        c->SaveAs(Form("%s/%s.png", dir.Data(), name.Data()));
        delete c;
      }
    }

    // events per leading jet pT slice, per map
    const auto &edges = VpLeadEdges();
    const std::vector<Color_t> sliceColors = {kBlack, KlimtGreen(), KlimtBlue(),
                                              KlimtPurple(), KlimtRed()};
    for (int m = 0; m < 2; m++) {
      std::vector<TGraph *> g;
      std::vector<TString> titles;
      for (size_t p = 0; p + 1 < edges.size(); p++) {
        const double total = VpTotal(d.lead[m][p]);
        if (total <= 0) {
          continue;
        }
        TGraph *gr = VpSurvival(d.lead[m][p], total);
        VpStyle(gr, sliceColors[p % sliceColors.size()], 1);
        g.push_back(gr);
        titles.push_back(
            p == 0 ? TString(Form("p_{T,leading} < %.0f GeV", edges[1]))
                   : TString(Form("%.0f < p_{T,leading} < %.0f GeV", edges[p],
                                  edges[p + 1])));
      }
      if (g.empty()) {
        continue;
      }
      const TString name =
          Form("vetopt_leadpt_%s_%s", d.label.Data(), VpMap(m));
      TCanvas *c = VpCanvas(name);
      VpFrame(name, g, kindY[1]);
      for (TGraph *gr : g) {
        VpDraw(gr);
      }
      std::vector<TString> info = d.sample;
      VpJetLines(info, collection, ptMin, ", event veto");
      info.push_back(VpMap(m));
      TLegend *leg = VpLegend(info, g.size());
      for (size_t i = 0; i < g.size(); i++) {
        leg->AddEntry(g[i], titles[i], "l");
      }
      leg->Draw();
      DrawHeader(c, header, 0.035, 0.935);
      c->SaveAs(Form("%s/leadpt/%s.png", dir.Data(), name.Data()));
      delete c;
    }

    // summary: retained events (every |eta|) at a few thresholds
    std::cout << d.label << (cent.title.IsNull() ? "" : ", ") << cent.title
              << ": retained events (all |eta|), event veto alone"
              << " / map + event veto\n";
    printf("  %8s %24s %24s\n", "T (GeV)", VpMap(0), VpMap(1));
    const size_t rAll = regions.size() - 1;
    for (double T : VpPrintT()) {
      printf("  %8.0f", T);
      for (int m = 0; m < 2; m++) {
        const double total = VpTotal(d.spec[m][1][rAll][0]);
        TGraph *g0 = VpSurvival(d.spec[m][1][rAll][0], total);
        TGraph *g1 = VpSurvival(d.spec[m][1][rAll][1], total);
        printf("        %7.4f / %7.4f", VpAt(g0, T), VpAt(g1, T));
        delete g0;
        delete g1;
      }
      printf("\n");
    }
  }

  // every input on one plot, per map
  if (in.size() < 2) {
    return;
  }
  const TString dir = (base.IsNull() ? TString("plots") : base) +
                      "/vetopt_compare/" + collection + "/" + cent.key;
  gSystem->mkdir(dir, true);
  const std::vector<Color_t> inColors = {kBlack, KlimtBlue(), KlimtRed(),
                                         HiroshigeOrange(), KlimtGreen()};
  for (int m = 0; m < 2; m++) {
    for (int k = 0; k < 2; k++) {
      for (size_t r = 0; r < regions.size(); r++) {
        std::vector<TGraph *> g;
        std::vector<TString> titles;
        for (size_t i = 0; i < in.size(); i++) {
          const double total = VpTotal(in[i].spec[m][k][r][0]);
          for (int s = 0; s < 2; s++) {
            TGraph *gr = VpSurvival(in[i].spec[m][k][r][s], total);
            VpStyle(gr, VpInColor(in[i].label, i, inColors), s ? 2 : 1);
            g.push_back(gr);
            titles.push_back(in[i].label + ", " + VpSelTitle(k, s));
          }
        }
        const TString name = Form("vetopt_compare_%s_%s_%s", kindKey[k],
                                  VpMap(m), regions[r].key.Data());
        TCanvas *c = VpCanvas(name);
        // y from 0.75, legend bottom right beside the curves
        VpFrame(name, g, kindY[k], 0.75);
        for (TGraph *gr : g) {
          VpDraw(gr);
        }
        std::vector<TString> info;
        if (!pins[0].IsPP()) {
          info.push_back("Centrality " + cent.title);
        }
        VpJetLines(info, collection, ptMin);
        info.push_back(VpMap(m));
        info.push_back(k ? VpEtaTitle(regions[r].absEtaMax) + " (leading jet)"
                         : VpEtaTitle(regions[r].absEtaMax));
        TLegend *leg = VpLegend(info, g.size(), k ? 0.33 : 0.55);
        for (size_t i = 0; i < g.size(); i++) {
          leg->AddEntry(g[i], titles[i], "l");
        }
        leg->Draw();
        DrawHeader(c, header, 0.035, 0.935);
        c->SaveAs(Form("%s/%s.png", dir.Data(), name.Data()));
        delete c;
      }
    }
  }
}

} // namespace

void plotVetoPt(TString inputs, TString labels, TString outDir = "",
                TString datasets = "", double ptMin = 0.0,
                TString collection = "") {
  SetupPlotStyle();
  const std::vector<TString> files = SplitLines(inputs, ",");
  const std::vector<TString> labs = SplitLines(labels, ",");
  const std::vector<TString> sets = SplitLines(datasets, "|");
  if (files.empty() || files.size() != labs.size() ||
      (!sets.empty() && sets.size() != files.size())) {
    throw std::invalid_argument(
        "ERROR: -input, -label (and -dataset) need one entry per input");
  }
  std::vector<PlotInput> in;
  for (const TString &f : files) {
    in.push_back(OpenOutput(f, collection));
    if (in.back().system != in[0].system ||
        in.back().collection != in[0].collection) {
      throw std::invalid_argument(
          "ERROR: outputs of different systems or collections");
    }
  }
  for (const Region &cent : CentRegions(in[0].IsPP())) {
    DrawVetoPt(in, cent, labs, sets, outDir, ptMin);
  }
  std::cout << "Plots in " << (outDir.IsNull() ? "plots" : outDir) << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotVetoPt -input a.root[,b.root,...] -label A[,B,...]"
      " [-dataset \"a|b|...\"] [-ptmin x] [-collection ak4PF] [-output dir]\n";

  const std::string input = GetFlag(argc, argv, "-input");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string dataset = GetFlag(argc, argv, "-dataset");
  const std::string ptMin = GetFlag(argc, argv, "-ptmin", "0");
  const std::string collection = GetFlag(argc, argv, "-collection");
  if (input.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotVetoPt(input, label, output, dataset, std::stod(ptMin), collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
