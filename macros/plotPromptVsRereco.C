// USAGE
//
// Binary:
//
// ./build/bin/plotPromptVsRereco -prompt prompt.root -rereco rereco.root
//   -label 2024PbPb
//   # without -rereco: prompt alone, no ratio pad (default name = label)
//   # -rereco a.root,b.root for more than one, -names prompt,a,b for the
//   #   legend (default prompt, rereco[ 1, 2, ...])
//   # -output dir (default plots)
//   # -fit gauss|dgauss (JES / JER, default gauss)
//   # -collection ak4PF|akCs4PF|... (default the first in the file)
//   # -only rawpt,rawpt_counts,response,jes,pf,hihf (default all; jes makes
//   #   JES and JER)
//
// Interpreted:
//
// root -l -b -q 'macros/plotPromptVsRereco.C("prompt.root", "rereco.root",
//   "2024PbPb")'
//
// runJetHealth outputs, prompt (black) vs one or more rereco (blue, ..., red),
// each / prompt below (any first sample works, e.g. 2023 vs 2024: the ratio
// label is the first -names entry). MC or data; data has no response, JES or JER.
// Per |eta^reco| region and centrality class:
//   <label>/rawpt/     raw pT per event
//   <label>/rawpt_counts/  raw pT, not normalized (weighted in MC)
//   <label>/response/  raw pT / pT^gen for a few pT^gen bins, unit area
//   <label>/jes[_dgauss]/  JES vs pT^gen
//   <label>/jer[_dgauss]/  JER vs pT^gen
//   <label>/pf_mean/   mean PF fraction (per type) vs raw pT
//   <label>/pf_dist/   PF fraction distributions, unit area, two raw pT ranges
//   <label>/hihf/      hiHF, unit area, centrality class edges of each
//                      sample's info/centrality table (not per eta / cent)
// each also as a 2 row x 3 column centrality grid in <quantity>/grid/
// pp outputs (info/system): one inclusive region, <quantity>/inclusive/, no
// grid; all files must be the same system
// JES = mean, JER = sigma / mean of a Gaussian fit to the response core
// (gauss) or of the double Gaussian mixture (dgauss), nsbsw/fitting/GaussFits.h

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
R__ADD_INCLUDE_PATH(src)
// clang-format on
#define ANALYSIS_DIR "."
#include "Centrality.cxx"
#endif

#include "TAxis.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "THnSparse.h"
#include "TLine.h"
#include "TMath.h"
#include "TNamed.h"
#include "TPRegexp.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include "TSystem.h"

#include "Centrality.h"
#include "JetHealthHists.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "nsbsw/plotting/Ranges.h"
#include "plotting/Regions.h"
#include "nsbsw/fitting/GaussFits.h"

#include <algorithm>
#include <iostream>
#include <vector>

using namespace nsbsw::fitting;
using namespace nsbsw::plotting;

namespace {

constexpr int kPrompt = 0;

// prompt black, last red, any in between blue
Color_t SampleColor(int s, int n) {
  if (s == kPrompt) {
    return kBlack;
  }
  return s == n - 1 ? KlimtRed() : KlimtBlue();
}

// legend left edge (frame fraction), further left for a long info line
double LegendX0(const std::vector<TString> &info, double x0) {
  for (const TString &line : info) {
    if (line.Length() > 26) {
      return 0.32;
    }
  }
  return x0;
}

struct SampleHists {
  bool isMC = false;
  TString system, collection;
  TString trigger; // info/trigger, "" if not there
  double nEvents = 0;
  TH1D *hiHF = nullptr;
  TString centTable; // info/centrality, "forest hiBin" if no table
  // [eta][cent]
  std::vector<std::vector<TH1D *>> rawpt;
  // [eta][cent][pT^gen bin]
  std::vector<std::vector<std::vector<TH1D *>>> resp;
  TAxis *respAxis = nullptr;
  // [eta][cent][PF type], raw pT vs fraction
  std::vector<std::vector<std::vector<TH2D *>>> pf;
};

SampleHists ReadSample(const TString &path, int s, const TString &collection) {
  TFile *fi = TFile::Open(path, "read");
  if (!fi || fi->IsZombie()) {
    throw std::runtime_error(Form("ERROR: cannot open %s", path.Data()));
  }
  TDirectory *dir = CollectionDir(fi, collection);
  if (!dir) {
    throw std::runtime_error(
        Form("ERROR: no %s jets in %s", collection.Data(), path.Data()));
  }
  THnSparse *kin = (THnSparse *)dir->Get("hs_kin");
  THnSparse *resp = (THnSparse *)dir->Get("hs_response");
  THnSparse *pfs = (THnSparse *)dir->Get("hs_pfFrac");
  TH1D *hvz = (TH1D *)dir->Get("hvz");
  if (!kin || !pfs || !hvz) {
    throw std::runtime_error(
        Form("ERROR: %s needs hs_kin, hs_pfFrac and hvz", path.Data()));
  }
  if (resp && resp->GetNdimensions() != JetHealthHists::kNResp) {
    throw std::runtime_error(
        Form("ERROR: hs_response in %s has no pT^gen axis, rerun runJetHealth",
             path.Data()));
  }

  SampleHists out;
  out.isMC = resp != nullptr;
  out.system = SystemOf(dir);
  out.collection = CollectionOf(dir);
  const auto &etas = EtaRegions();
  const auto &cents = CentRegions(out.system == "pp");
  const std::vector<double> &gEdges = GenPtEdges();
  const int nGen = (int)gEdges.size() - 1;
  TAxis genBins(nGen, gEdges.data());

  if (TNamed *tr = (TNamed *)dir->Get("info/trigger")) {
    out.trigger = tr->GetTitle();
  }
  out.nEvents = hvz->Integral(0, hvz->GetNbinsX() + 1);
  if (TH1D *hf = (TH1D *)dir->Get("hhiHF")) {
    out.hiHF = (TH1D *)hf->Clone(Form("hiHF_%d", s));
    out.hiHF->SetDirectory(nullptr);
  }
  if (TNamed *ct = (TNamed *)dir->Get("info/centrality")) {
    out.centTable = ct->GetTitle();
  }
  if (resp) {
    out.respAxis = (TAxis *)resp->GetAxis(JetHealthHists::kRespR)->Clone();
  }
  out.rawpt.assign(etas.size(), std::vector<TH1D *>(cents.size()));
  out.resp.assign(etas.size(), std::vector<std::vector<TH1D *>>(
                                   cents.size(), std::vector<TH1D *>(nGen)));
  out.pf.assign(etas.size(), std::vector<std::vector<TH2D *>>(
                                 cents.size(), std::vector<TH2D *>(kNPFTypes)));
  const TAxis *pfPt = pfs->GetAxis(JetHealthHists::kPFPt);
  const TAxis *pfV = pfs->GetAxis(JetHealthHists::kPFValue);
  for (size_t e = 0; e < etas.size(); e++) {
    for (size_t c = 0; c < cents.size(); c++) {
      for (int t = 0; t < kNPFTypes; t++) {
        TH2D *h2 = new TH2D(Form("pf_%d_%zu_%zu_%d", s, e, c, t), "",
                            pfPt->GetNbins(), pfPt->GetXbins()->GetArray(),
                            pfV->GetNbins(), pfV->GetXmin(), pfV->GetXmax());
        h2->SetDirectory(nullptr);
        h2->Sumw2();
        out.pf[e][c][t] = h2;
      }
      out.rawpt[e][c] = NewH(Form("rawpt_%d_%zu_%zu", s, e, c),
                             kin->GetAxis(JetHealthHists::kKinPt));
      for (int p = 0; p < nGen && resp; p++) {
        out.resp[e][c][p] =
            NewH(Form("resp_%d_%zu_%zu_%d", s, e, c, p), out.respAxis);
      }
    }
  }

  // one pass over each sparse's filled bins
  std::vector<Int_t> x(kin->GetNdimensions());
  for (Long64_t i = 0; i < kin->GetNbins(); i++) {
    const double w = kin->GetBinContent(i, x.data());
    const double e2 = kin->GetBinError2(i);
    const double absEta =
        TMath::Abs(kin->GetAxis(JetHealthHists::kKinEta)
                       ->GetBinCenter(x[JetHealthHists::kKinEta]));
    const double hiBin = kin->GetAxis(JetHealthHists::kKinHiBin)
                             ->GetBinCenter(x[JetHealthHists::kKinHiBin]);
    for (size_t e = 0; e < etas.size(); e++) {
      if (!InRegion(etas[e], absEta)) {
        continue;
      }
      for (size_t c = 0; c < cents.size(); c++) {
        if (InRegion(cents[c], hiBin)) {
          AddBin(out.rawpt[e][c], x[JetHealthHists::kKinPt], w, e2);
        }
      }
    }
  }

  x.assign(resp ? resp->GetNdimensions() : 0, 0);
  for (Long64_t i = 0; resp && i < resp->GetNbins(); i++) {
    const double w = resp->GetBinContent(i, x.data());
    const double e2 = resp->GetBinError2(i);
    const double genPt = resp->GetAxis(JetHealthHists::kRespGenPt)
                             ->GetBinCenter(x[JetHealthHists::kRespGenPt]);
    const int p = genBins.FindFixBin(genPt) - 1;
    if (p < 0 || p >= nGen) {
      continue;
    }
    const double absEta =
        TMath::Abs(resp->GetAxis(JetHealthHists::kRespEta)
                       ->GetBinCenter(x[JetHealthHists::kRespEta]));
    const double hiBin = resp->GetAxis(JetHealthHists::kRespHiBin)
                             ->GetBinCenter(x[JetHealthHists::kRespHiBin]);
    for (size_t e = 0; e < etas.size(); e++) {
      if (!InRegion(etas[e], absEta)) {
        continue;
      }
      for (size_t c = 0; c < cents.size(); c++) {
        if (InRegion(cents[c], hiBin)) {
          AddBin(out.resp[e][c][p], x[JetHealthHists::kRespR], w, e2);
        }
      }
    }
  }
  x.assign(pfs->GetNdimensions(), 0);
  for (Long64_t i = 0; i < pfs->GetNbins(); i++) {
    const double w = pfs->GetBinContent(i, x.data());
    const double e2 = pfs->GetBinError2(i);
    const double absEta =
        TMath::Abs(pfs->GetAxis(JetHealthHists::kPFEta)
                       ->GetBinCenter(x[JetHealthHists::kPFEta]));
    const double hiBin = pfs->GetAxis(JetHealthHists::kPFHiBin)
                             ->GetBinCenter(x[JetHealthHists::kPFHiBin]);
    const int t = x[JetHealthHists::kPFType] - 1;
    if (t < 0 || t >= kNPFTypes) {
      continue;
    }
    const int bx = x[JetHealthHists::kPFPt], by = x[JetHealthHists::kPFValue];
    for (size_t e = 0; e < etas.size(); e++) {
      if (!InRegion(etas[e], absEta)) {
        continue;
      }
      for (size_t c = 0; c < cents.size(); c++) {
        if (InRegion(cents[c], hiBin)) {
          TH2D *h2 = out.pf[e][c][t];
          const int g = h2->GetBin(bx, by);
          h2->SetBinContent(g, h2->GetBinContent(g) + w);
          h2->GetSumw2()->AddAt(h2->GetSumw2()->At(g) + e2, g);
        }
      }
    }
  }
  fi->Close();
  return out;
}

// "/ <first sample>", first word only for long names ("2023 rereco offline
// GT" -> "/ 2023") so it fits the ratio axis
TString RatioTitle(const TString &first) {
  if (first.Length() <= 12 || !first.Contains(" ")) {
    return "/ " + first;
  }
  return "/ " + first(0, first.First(' '));
}

// main + ratio pad, or one square pad for a single sample (ratio nullptr)
TwoPad MakePads(const TString &name, int ns) {
  if (ns > 1) {
    return MakeSquareTwoPad(name);
  }
  TwoPad cv;
  cv.c = MakeSquareCanvas(name);
  cv.main = cv.c;
  return cv;
}

// main pad axes, with the x axis if there's no ratio pad
void TuneTop(const TwoPad &cv, TH1 *h, const TString &xTitle,
             const TString &yTitle) {
  if (cv.ratio) {
    TuneMain(h, yTitle);
    return;
  }
  TuneSingle(h, xTitle, yTitle);
  if (cv.main->GetLogx()) {
    h->GetXaxis()->SetMoreLogLabels();
    h->GetXaxis()->SetNoExponent();
  }
}

void HeaderTop(const TwoPad &cv, const TString &right) {
  if (cv.ratio) {
    DrawHeader(cv.main, right, 0.045 * SquareMainTextScale());
  } else {
    DrawHeader(cv.main, right, 0.035, 0.935);
  }
}

// all samples' hists on top, each / prompt below, into cv's pads
bool DrawHistPanel(TwoPad &cv, const TString &name,
                   const std::vector<TH1D *> &hIn,
                   const std::vector<TString> &names, const TString &xTitle,
                   const TString &yTitle, bool logx, bool logy,
                   const std::vector<TString> &info, const TString &right,
                   double xLo, double xHi) {
  const double ts = SquareMainTextScale();
  const int ns = (int)hIn.size();
  std::vector<TH1D *> h(ns);
  for (int s = 0; s < ns; s++) {
    h[s] = (TH1D *)hIn[s]->Clone(name + Form("_h%d", s));
    h[s]->SetDirectory(nullptr);
  }

  cv.main->cd();
  cv.main->SetLogx(logx);
  cv.main->SetLogy(logy);
  double yMax = 0, yMin = 0;
  for (int s = 0; s < ns; s++) {
    StyleH(h[s], SampleColor(s, ns), 20);
    h[s]->GetXaxis()->SetRangeUser(xLo, xHi);
    for (int b = h[s]->FindBin(xLo); b <= h[s]->FindBin(xHi * 0.9999); b++) {
      const double v = h[s]->GetBinContent(b);
      if (v > 0) {
        yMax = std::max(yMax, v);
        yMin = (yMin == 0) ? v : std::min(yMin, v);
      }
    }
  }
  if (yMax <= 0) {
    return false;
  }
  TuneTop(cv, h[kPrompt], xTitle, yTitle);
  if (logy) {
    h[kPrompt]->GetYaxis()->SetRangeUser(0.5 * yMin, 50.0 * yMax);
  } else {
    h[kPrompt]->GetYaxis()->SetRangeUser(0, 1.6 * yMax);
  }
  h[kPrompt]->Draw("hist");
  for (int s = 1; s < ns; s++) {
    h[s]->Draw("hist same");
  }
  for (int s = 0; s < ns; s++) {
    DrawErrorBars(h[s]);
  }

  TLegend *leg =
      InfoLegend(FrameX(cv.main, LegendX0(info, 0.42)), 0.87,
                 FrameX(cv.main, 1.0), 0.042 * ts, 0.034 * ts, info, ns);
  // a single sample is named by the info lines
  for (int s = 0; s < ns && ns > 1; s++) {
    leg->AddEntry(h[s], names[s], "l");
  }
  leg->Draw();
  HeaderTop(cv, right);
  if (!cv.ratio) {
    return true;
  }

  cv.ratio->cd();
  cv.ratio->SetLogx(logx);
  cv.ratio->SetGridy();
  std::vector<TH1D *> r;
  std::vector<std::pair<double, double>> pts;
  for (int s = 1; s < ns; s++) {
    TH1D *rs = (TH1D *)h[s]->Clone(name + Form("_ratio%d", s));
    rs->SetDirectory(nullptr);
    rs->Divide(h[kPrompt]);
    for (int b = rs->FindBin(xLo); b <= rs->FindBin(xHi * 0.9999); b++) {
      pts.push_back({rs->GetBinContent(b), rs->GetBinError(b)});
    }
    StyleH(rs, SampleColor(s, ns), 1);
    r.push_back(rs);
  }
  const RatioRange rr = GetRatioRange(pts);
  cv.ratio->SetLogy(rr.log);
  TuneRatio(r[0], xTitle, RatioTitle(names[0]), rr.lo, rr.hi);
  if (rr.log) {
    r[0]->GetYaxis()->SetMoreLogLabels();
    r[0]->GetYaxis()->SetNoExponent();
  }
  r[0]->GetXaxis()->SetRangeUser(xLo, xHi);
  if (logx) {
    r[0]->GetXaxis()->SetMoreLogLabels();
    r[0]->GetXaxis()->SetNoExponent();
  }
  r[0]->Draw("hist");
  for (size_t k = 1; k < r.size(); k++) {
    r[k]->Draw("hist same");
  }
  for (TH1D *rs : r) {
    DrawErrorBars(rs);
  }
  TLine l;
  l.SetLineColor(SampleColor(kPrompt, ns));
  l.SetLineWidth(2);
  l.DrawLine(xLo, 1, xHi, 1);
  return true;
}

// all samples' graphs on top, each / prompt at matching x below
bool DrawGraphPanel(TwoPad &cv, const TString &name,
                    const std::vector<TGraphErrors *> &gIn,
                    const std::vector<TString> &names, const TString &xTitle,
                    const TString &yTitle, const std::vector<TString> &info,
                    const TString &right, double xLo, double xHi,
                    bool unitLine) {
  const int ns = (int)gIn.size();
  int nPts = 0;
  for (TGraphErrors *gs : gIn) {
    nPts += gs->GetN();
  }
  if (nPts == 0) {
    return false;
  }
  const double ts = SquareMainTextScale();
  std::vector<TGraphErrors *> g(ns);
  for (int s = 0; s < ns; s++) {
    g[s] = (TGraphErrors *)gIn[s]->Clone(name + Form("_g%d", s));
  }

  double lo = 1e9, hi = -1e9;
  for (int s = 0; s < ns; s++) {
    for (int i = 0; i < g[s]->GetN(); i++) {
      lo = std::min(lo, g[s]->GetY()[i] - g[s]->GetEY()[i]);
      hi = std::max(hi, g[s]->GetY()[i] + g[s]->GetEY()[i]);
    }
  }

  cv.main->cd();
  cv.main->SetLogx();
  TH1D *frame = new TH1D(name + "_frame", "", 1, xLo, xHi);
  frame->SetDirectory(nullptr);
  TuneTop(cv, frame, xTitle, yTitle);
  // room above for the legend
  const double span = std::max(hi - lo, 0.02);
  frame->GetYaxis()->SetRangeUser(lo - 0.1 * span, hi + 1.2 * span);
  frame->Draw("AXIS");
  if (unitLine) {
    TLine l;
    l.SetLineStyle(2);
    l.SetLineColor(kGray + 2);
    l.DrawLine(xLo, 1, xHi, 1);
  }
  const int markers[4] = {20, 24, 25, 26};
  for (int s = 0; s < ns; s++) {
    g[s]->SetMarkerStyle(markers[std::min(s, 3)]);
    g[s]->SetMarkerColor(SampleColor(s, ns));
    g[s]->SetLineColor(SampleColor(s, ns));
    g[s]->SetLineWidth(2);
    g[s]->SetMarkerSize(1.1);
    g[s]->Draw("P SAME");
  }
  TLegend *leg =
      InfoLegend(FrameX(cv.main, LegendX0(info, 0.40)), 0.87,
                 FrameX(cv.main, 1.0), 0.042 * ts, 0.034 * ts, info, ns);
  // a single sample is named by the info lines
  for (int s = 0; s < ns && ns > 1; s++) {
    leg->AddEntry(g[s], names[s], "p");
  }
  leg->Draw();
  HeaderTop(cv, right);
  if (!cv.ratio) {
    return true;
  }

  // ratio where both have a point at the same x
  std::vector<TGraphErrors *> r;
  std::vector<std::pair<double, double>> pts;
  for (int s = 1; s < ns; s++) {
    TGraphErrors *rs = new TGraphErrors();
    for (int i = 0; i < g[s]->GetN(); i++) {
      for (int k = 0; k < g[kPrompt]->GetN(); k++) {
        if (std::fabs(g[kPrompt]->GetX()[k] - g[s]->GetX()[i]) > 1e-6) {
          continue;
        }
        const double a = g[s]->GetY()[i], b = g[kPrompt]->GetY()[k];
        if (b == 0) {
          continue;
        }
        const double v = a / b;
        const double ev =
            a == 0 ? 0
                   : v * std::sqrt(std::pow(g[s]->GetEY()[i] / a, 2) +
                                   std::pow(g[kPrompt]->GetEY()[k] / b, 2));
        const int n = rs->GetN();
        rs->SetPoint(n, g[s]->GetX()[i], v);
        rs->SetPointError(n, 0, ev);
        pts.push_back({v, ev});
      }
    }
    rs->SetMarkerStyle(markers[std::min(s, 3)]);
    rs->SetMarkerColor(SampleColor(s, ns));
    rs->SetLineColor(SampleColor(s, ns));
    rs->SetMarkerSize(1.1);
    rs->SetLineWidth(2);
    r.push_back(rs);
  }
  const RatioRange rr = GetRatioRange(pts);
  cv.ratio->cd();
  cv.ratio->SetLogy(rr.log);
  cv.ratio->SetLogx();
  cv.ratio->SetGridy();
  TH1D *rFrame = new TH1D(name + "_rframe", "", 1, xLo, xHi);
  rFrame->SetDirectory(nullptr);
  TuneRatio(rFrame, xTitle, RatioTitle(names[0]), rr.lo, rr.hi);
  if (rr.log) {
    rFrame->GetYaxis()->SetMoreLogLabels();
    rFrame->GetYaxis()->SetNoExponent();
  }
  rFrame->GetXaxis()->SetMoreLogLabels();
  rFrame->GetXaxis()->SetNoExponent();
  rFrame->Draw("AXIS");
  TLine l;
  l.SetLineStyle(2);
  l.SetLineColor(kGray + 2);
  l.DrawLine(xLo, 1, xHi, 1);
  for (TGraphErrors *rs : r) {
    rs->Draw("P SAME");
  }
  return true;
}

// recorded table path -> data/centrality/<name> here, else the path as is,
// "" if neither exists (or forest hiBin)
TString LocalCentTable(const TString &recorded) {
  if (!recorded.EndsWith(".txt")) {
    return "";
  }
  const TString local =
      Form("%s/data/centrality/%s", ANALYSIS_DIR, gSystem->BaseName(recorded));
  if (!gSystem->AccessPathName(local)) {
    return local;
  }
  return gSystem->AccessPathName(recorded) ? TString("") : recorded;
}

// dashed line over p's frame at x, percent label at the bottom if given
void DrawCentEdge(TPad *p, double x, Color_t col, const TString &label) {
  p->cd();
  p->Update();
  double y0 = p->GetUymin(), y1 = p->GetUymax();
  if (p->GetLogy()) {
    y0 = TMath::Power(10, y0);
    y1 = TMath::Power(10, y1);
  }
  TLine l;
  l.SetLineColor(col);
  l.SetLineStyle(2);
  l.SetLineWidth(2);
  l.DrawLine(x, y0, x, y1);
  if (label.IsNull()) {
    return;
  }
  TLatex tx;
  tx.SetTextFont(42);
  tx.SetTextSize(0.03 * SquareMainTextScale());
  tx.SetTextColor(col);
  tx.SetTextAngle(90);
  tx.SetTextAlign(11);
  tx.DrawLatex(x, p->GetLogy() ? y0 * 3 : y0 + 0.05 * (y1 - y0), label);
}

// one plot as its own PNG and as cell c of a centrality grid (no grid in
// pp: one centrality region)
struct Out {
  TString dir;  // <outDir>/<quantity>
  TString stem; // file name without cent key
  Grid *grid;   // nullptr: no grid
  int ns;
};

template <typename F>
void DrawBoth(const Out &o, const TString &centKey, size_t c, F draw) {
  TwoPad cv = MakePads(o.stem + "_" + centKey, o.ns);
  if (draw(cv, o.stem + "_" + centKey)) {
    cv.c->SaveAs(Form("%s/%s/%s_%s.png", o.dir.Data(), centKey.Data(),
                      o.stem.Data(), centKey.Data()));
  }
  delete cv.c;
  if (o.grid) {
    draw(o.grid->cells[c], o.stem + "_" + centKey + "_grid");
  }
}

void SaveGrid(const Out &o) {
  if (!o.grid) {
    return;
  }
  o.grid->c->SaveAs(Form("%s/grid/%s_grid.png", o.dir.Data(), o.stem.Data()));
  delete o.grid->c;
  delete o.grid;
}

} // namespace

// rereco: one file or a comma-separated list; names: legend entries,
// prompt first, comma-separated ("" = prompt, rereco[ 1, 2, ...])
void plotPromptVsRereco(TString prompt, TString rereco, TString label,
                        TString outDir = "", TString fit = "gauss",
                        TString only = "", TString names = "",
                        TString collection = "") {
  if (fit != "gauss" && fit != "dgauss") {
    throw std::invalid_argument("ERROR: -fit is gauss or dgauss");
  }
  const TString fitTag = fit == "dgauss" ? "_dgauss" : "";
  // which quantities to make, "" = all
  std::vector<TString> onlyList;
  {
    TObjArray *tok = only.Tokenize(",");
    for (int i = 0; i < tok->GetEntries(); i++) {
      onlyList.push_back(((TObjString *)tok->At(i))->GetString());
    }
    delete tok;
  }
  auto want = [&](const char *q) {
    return onlyList.empty() || std::find(onlyList.begin(), onlyList.end(),
                                         TString(q)) != onlyList.end();
  };
  auto split = [](const TString &str) {
    std::vector<TString> out;
    TObjArray *tok = str.Tokenize(",");
    for (int i = 0; i < tok->GetEntries(); i++) {
      out.push_back(
          ((TObjString *)tok->At(i))->GetString().Strip(TString::kBoth));
    }
    delete tok;
    return out;
  };
  std::vector<TString> files = {prompt};
  for (const TString &f : split(rereco)) {
    files.push_back(f);
  }
  const int ns = (int)files.size();
  std::vector<TString> sampleNames = split(names);
  if (sampleNames.empty()) {
    sampleNames.push_back(ns > 1 ? "prompt" : label);
    for (int s = 1; s < ns; s++) {
      sampleNames.push_back(ns == 2 ? TString("rereco") : Form("rereco %d", s));
    }
  }
  if ((int)sampleNames.size() != ns) {
    throw std::invalid_argument(
        Form("ERROR: %d -names for %d files", (int)sampleNames.size(), ns));
  }
  SetupPlotStyle();

  std::vector<SampleHists> h;
  for (int s = 0; s < ns; s++) {
    h.push_back(ReadSample(files[s], s, collection));
  }
  const bool isMC = h[kPrompt].isMC;
  const TString system = h[kPrompt].system;
  const bool isPP = system == "pp";
  for (int s = 1; s < ns; s++) {
    if (h[s].isMC != isMC) {
      throw std::invalid_argument("ERROR: MC and data outputs mixed");
    }
    if (h[s].system != system) {
      throw std::invalid_argument("ERROR: outputs of different systems");
    }
  }
  // same path in another menu (_v1 vs _v4) -> the name without _vN
  auto noVersion = [](TString t) {
    TPRegexp("_v[0-9]+$").Substitute(t, "");
    return t;
  };
  TString trigger = h[kPrompt].trigger;
  for (int s = 1; s < ns; s++) {
    if (h[s].trigger == trigger) {
      continue;
    }
    if (noVersion(h[s].trigger) == noVersion(trigger)) {
      trigger = noVersion(trigger);
      continue;
    }
    std::cout << "plotPromptVsRereco: WARNING trigger " << h[s].trigger
              << " in " << files[s] << ", " << h[kPrompt].trigger
              << " in the prompt\n";
  }
  if (trigger == "" || trigger == "none") {
    trigger = "no trigger selection";
  }
  if (outDir.IsNull()) {
    outDir = "plots";
  }
  outDir += "/" + label;
  // "2024PbPb" -> "2024 PbPb (5.36 TeV)", "2024ppRef" -> "2024 pp (5.36
  // TeV)", other labels (e.g. a 2023 vs 2024 comparison) -> the system only
  const TString right = HeaderRight(label, system);

  const auto &etas = EtaRegions();
  const auto &cents = CentRegions(isPP);
  const bool grids = cents.size() > 1 && ns > 1;
  const std::vector<double> &gEdges = GenPtEdges();
  const int nGen = (int)gEdges.size() - 1;
  const std::vector<double> &pfEdges = PFPtEdges();
  const int nPF = (int)pfEdges.size() - 1;
  // 2 rows x 3 columns: inclusive, 0-10, 10-30 / 30-50, 50-70, 70-90
  const int nCol = 3, nRow = 2;

  std::vector<TString> dirs = {"rawpt", "rawpt_counts", "pf_mean", "pf_dist"};
  if (isMC) {
    dirs.insert(dirs.end(), {"response", "jes" + fitTag, "jer" + fitTag});
  }
  for (const TString &d : dirs) {
    if (grids) {
      gSystem->mkdir(outDir + "/" + d + "/grid", true);
    }
    for (const auto &c : cents) {
      gSystem->mkdir(outDir + "/" + d + "/" + c.key, true);
    }
  }
  auto newOut = [&](const TString &d, const TString &stem) {
    return Out{outDir + "/" + d, stem,
               grids ? new Grid(MakeGrid(stem + "_grid", nCol, nRow))
                     : nullptr,
               ns};
  };

  // hiHF, unit area (incl. overflow), dashed at the centrality class edges
  // of each distinct table, in the color of its first sample
  if (want("hihf") && !isPP) {
    gSystem->mkdir(outDir + "/hihf", true);
    std::vector<TH1D *> hf(ns);
    for (int s = 0; s < ns; s++) {
      if (!h[s].hiHF) {
        throw std::runtime_error(
            Form("ERROR: no hhiHF in %s", files[s].Data()));
      }
      hf[s] = (TH1D *)h[s].hiHF->Clone(Form("hiHF_n%d", s));
      hf[s]->SetDirectory(nullptr);
      const int nb = hf[s]->GetNbinsX();
      const double all = hf[s]->Integral(0, nb + 1);
      std::cout << "plotPromptVsRereco: " << sampleNames[s] << " hiHF mean "
                << hf[s]->GetMean() << ", overflow (> "
                << hf[s]->GetXaxis()->GetXmax() << ") "
                << (all > 0 ? 100.0 * hf[s]->GetBinContent(nb + 1) / all : 0)
                << "%, table " << h[s].centTable << "\n";
      if (all > 0) {
        hf[s]->Scale(1.0 / all, "width");
      }
    }
    std::vector<std::pair<int, CentralityTable>> tables;
    std::vector<TString> seen;
    for (int s = 0; s < ns; s++) {
      if (std::find(seen.begin(), seen.end(), h[s].centTable) != seen.end()) {
        continue;
      }
      seen.push_back(h[s].centTable);
      const TString path = LocalCentTable(h[s].centTable);
      if (path.IsNull()) {
        std::cout << "plotPromptVsRereco: WARNING no table for "
                  << sampleNames[s] << " (" << h[s].centTable << ")\n";
        continue;
      }
      tables.push_back({s, CentralityTable(path)});
    }
    std::vector<TString> info =
        isMC ? MCLines(system) : std::vector<TString>{trigger};
    info.push_back("|v_{z}| < 15 cm");
    // x up to the last filled bin of any sample
    double xHi = 0;
    for (TH1D *hs : hf) {
      for (int b = hs->GetNbinsX(); b > 0; b--) {
        if (hs->GetBinContent(b) > 0) {
          xHi = std::max(xHi, hs->GetXaxis()->GetBinUpEdge(b));
          break;
        }
      }
    }
    for (int v = 0; v < 4; v++) {
      const bool logx = v % 2, logy = v < 2;
      const TString stem = Form("hihf_%s%s%s", label.Data(),
                                logx ? "_logx" : "", logy ? "" : "_liny");
      TwoPad cv = MakePads(stem, ns);
      // linear y in 10^{-3} GeV^{-1}, so the labels clear the title
      std::vector<TH1D *> hy = hf;
      if (!logy) {
        for (int s = 0; s < ns; s++) {
          hy[s] = (TH1D *)hf[s]->Clone(Form("%s_liny%d", hf[s]->GetName(), v));
          hy[s]->SetDirectory(nullptr);
          hy[s]->Scale(1e3);
        }
      }
      if (DrawHistPanel(cv, stem, hy, sampleNames, "hiHF [GeV]",
                        logy ? "1/N dN/dhiHF [GeV^{-1}]"
                             : "1/N dN/dhiHF [10^{-3} GeV^{-1}]",
                        logx, logy, info, right, 20.0, xHi)) {
        for (size_t t = 0; t < tables.size(); t++) {
          const Color_t col = SampleColor(tables[t].first, ns);
          // class boundaries (hiBin lo of each class but the first, hi of the
          // last), percent labels for the first table, on linear x only
          // where they don't crowd the previous one
          std::vector<int> bounds;
          for (size_t c = 2; c < cents.size(); c++) {
            bounds.push_back((int)cents[c].lo);
          }
          bounds.push_back((int)cents.back().hi);
          double xLabeled = 1e9;
          for (int b : bounds) {
            const double x = tables[t].second.Edge(b - 1);
            const bool lab = t == 0 && (logx || xLabeled - x > 0.04 * xHi);
            if (lab) {
              xLabeled = x;
            }
            DrawCentEdge(cv.main, x, col, lab ? Form("%d%%", b / 2) : "");
            if (cv.ratio) {
              DrawCentEdge(cv.ratio, x, col, "");
            }
          }
        }
        cv.c->SaveAs(Form("%s/hihf/%s.png", outDir.Data(), stem.Data()));
      }
      delete cv.c;
    }
  }

  for (size_t e = 0; e < etas.size(); e++) {
    const TString &ek = etas[e].key;
    auto info = [&](size_t c) {
      return InfoLines(etas[e], cents[c], isMC, trigger, system,
                       h[kPrompt].collection);
    };

    // raw pT per event, and unnormalized (rawpt_counts)
    for (bool perEvt : {true, false}) {
      const TString d = perEvt ? "rawpt" : "rawpt_counts";
      if (!want(d)) {
        continue;
      }
      Out o = newOut(d, Form("%s_%s_%s", d.Data(), label.Data(), ek.Data()));
      for (size_t c = 0; c < cents.size(); c++) {
        std::vector<TH1D *> pt(ns);
        for (int s = 0; s < ns; s++) {
          pt[s] = (TH1D *)h[s].rawpt[e][c]->Clone(
              Form("%s_pt_%s", h[s].rawpt[e][c]->GetName(), d.Data()));
          pt[s]->SetDirectory(nullptr);
          if (!perEvt) {
            pt[s]->Scale(1.0, "width");
          } else if (h[s].nEvents > 0) {
            pt[s]->Scale(1.0 / h[s].nEvents, "width");
          }
        }
        const char *yTitle = perEvt ? "1/N_{evt} dN/dp_{T}^{raw} [GeV^{-1}]"
                                    : "dN/dp_{T}^{raw} [GeV^{-1}]";
        DrawBoth(o, cents[c].key, c, [&](TwoPad &cv, const TString &nm) {
          return DrawHistPanel(cv, nm, pt, sampleNames, "p_{T}^{raw} [GeV]",
                               yTitle, false, true, info(c), right, 15.0,
                               500.0);
        });
      }
      SaveGrid(o);
    }

    // response distributions
    for (double ptLo : DistGenPt()) {
      if (!want("response") || !isMC) {
        break;
      }
      const int p = (int)(std::lower_bound(gEdges.begin(), gEdges.end(), ptLo) -
                          gEdges.begin());
      if (p >= nGen) {
        continue;
      }
      Out o =
          newOut("response", Form("response_%s_%s_ptgen%.0f_%.0f", label.Data(),
                                  ek.Data(), gEdges[p], gEdges[p + 1]));
      for (size_t c = 0; c < cents.size(); c++) {
        std::vector<TH1D *> r(ns);
        for (int s = 0; s < ns; s++) {
          r[s] = (TH1D *)h[s].resp[e][c][p]->Clone(
              Form("%s_n", h[s].resp[e][c][p]->GetName()));
          r[s]->SetDirectory(nullptr);
          if (r[s]->Integral() > 0) {
            r[s]->Scale(1.0 / r[s]->Integral(), "width");
          }
        }
        std::vector<TString> rinfo = info(c);
        rinfo.push_back(
            Form("%.0f < p_{T}^{gen} < %.0f GeV", gEdges[p], gEdges[p + 1]));
        DrawBoth(o, cents[c].key, c, [&](TwoPad &cv, const TString &nm) {
          return DrawHistPanel(cv, nm, r, sampleNames,
                               "p_{T}^{raw} / p_{T}^{gen}",
                               "1/N dN/d(p_{T}^{raw} / p_{T}^{gen})", false,
                               false, rinfo, right, 0.0, 2.5);
        });
      }
      SaveGrid(o);
    }

    // JES / JER vs pT^gen
    if (isMC && (want("jes") || want("jer"))) {
      Out oJes = newOut("jes" + fitTag, Form("jes%s_%s_%s", fitTag.Data(),
                                             label.Data(), ek.Data()));
      Out oJer = newOut("jer" + fitTag, Form("jer%s_%s_%s", fitTag.Data(),
                                             label.Data(), ek.Data()));
      for (size_t c = 0; c < cents.size(); c++) {
        std::vector<TGraphErrors *> jes(ns), jer(ns);
        for (int s = 0; s < ns; s++) {
          jes[s] = new TGraphErrors();
          jer[s] = new TGraphErrors();
          for (int p = 0; p < nGen; p++) {
            const GaussFit f = fit == "dgauss"
                                   ? FitTruncDoubleGauss(h[s].resp[e][c][p]).mix
                                   : FitIterGauss(h[s].resp[e][c][p]);
            if (!f.ok) {
              continue;
            }
            const double x = TMath::Sqrt(gEdges[p] * gEdges[p + 1]);
            const int n = jes[s]->GetN();
            jes[s]->SetPoint(n, x, f.mean);
            jes[s]->SetPointError(n, 0, f.meanErr);
            jer[s]->SetPoint(n, x, f.Resolution());
            jer[s]->SetPointError(n, 0, f.ResolutionErr());
          }
        }
        std::vector<TString> fitInfo = info(c);
        fitInfo.push_back(fit == "dgauss" ? "double Gaussian fit"
                                          : "Gaussian core fit");
        DrawBoth(oJes, cents[c].key, c, [&](TwoPad &cv, const TString &nm) {
          return DrawGraphPanel(cv, nm, jes, sampleNames, "p_{T}^{gen} [GeV]",
                                "#LTp_{T}^{raw} / p_{T}^{gen}#GT", fitInfo,
                                right, gEdges.front(), gEdges.back(), true);
        });
        DrawBoth(oJer, cents[c].key, c, [&](TwoPad &cv, const TString &nm) {
          return DrawGraphPanel(cv, nm, jer, sampleNames, "p_{T}^{gen} [GeV]",
                                "#sigma / #LTp_{T}^{raw} / p_{T}^{gen}#GT",
                                fitInfo, right, gEdges.front(), gEdges.back(),
                                false);
        });
      }
      SaveGrid(oJes);
      SaveGrid(oJer);
    }

    // PF fractions: mean vs raw pT, distributions in raw pT ranges
    for (int t = 0; t < kNPFTypes && want("pf"); t++) {
      const TString tn = PFFracNames[t];
      Out oMean = newOut("pf_mean", Form("pfmean_%s_%s_%s", tn.Data(),
                                         label.Data(), ek.Data()));
      for (size_t c = 0; c < cents.size(); c++) {
        std::vector<TGraphErrors *> m(ns);
        for (int s = 0; s < ns; s++) {
          m[s] = new TGraphErrors();
          TH2D *h2 = h[s].pf[e][c][t];
          for (int p = 0; p < nPF; p++) {
            const int b0 = h2->GetXaxis()->FindBin(pfEdges[p] + 1e-3);
            const int b1 = h2->GetXaxis()->FindBin(pfEdges[p + 1] - 1e-3);
            TH1D *py =
                h2->ProjectionY(Form("%s_py%d", h2->GetName(), p), b0, b1, "e");
            if (py->GetEffectiveEntries() >= 20) {
              const int n = m[s]->GetN();
              m[s]->SetPoint(n, TMath::Sqrt(pfEdges[p] * pfEdges[p + 1]),
                             py->GetMean());
              m[s]->SetPointError(n, 0, py->GetMeanError());
            }
            delete py;
          }
        }
        DrawBoth(oMean, cents[c].key, c, [&](TwoPad &cv, const TString &nm) {
          return DrawGraphPanel(cv, nm, m, sampleNames, "p_{T}^{raw} [GeV]",
                                Form("#LT%s#GT", tn.Data()), info(c), right,
                                pfEdges.front(), pfEdges.back(), false);
        });
      }
      SaveGrid(oMean);

      for (const auto &pr : PFDistPt()) {
        Out oDist = newOut("pf_dist",
                           Form("pfdist_%s_%s_%s_pt%.0f_%.0f", tn.Data(),
                                label.Data(), ek.Data(), pr.first, pr.second));
        for (size_t c = 0; c < cents.size(); c++) {
          std::vector<TH1D *> d(ns);
          for (int s = 0; s < ns; s++) {
            TH2D *h2 = h[s].pf[e][c][t];
            d[s] =
                h2->ProjectionY(Form("%s_d%.0f", h2->GetName(), pr.first),
                                h2->GetXaxis()->FindBin(pr.first + 1e-3),
                                h2->GetXaxis()->FindBin(pr.second - 1e-3), "e");
            d[s]->SetDirectory(nullptr);
            if (d[s]->Integral() > 0) {
              d[s]->Scale(1.0 / d[s]->Integral(), "width");
            }
          }
          std::vector<TString> dinfo = info(c);
          dinfo.push_back(
              Form("%.0f < p_{T}^{raw} < %.0f GeV", pr.first, pr.second));
          DrawBoth(oDist, cents[c].key, c, [&](TwoPad &cv, const TString &nm) {
            return DrawHistPanel(cv, nm, d, sampleNames, tn, "1/N dN/d" + tn,
                                 false, true, dinfo, right, 0.0, 1.02);
          });
        }
        SaveGrid(oDist);
      }
    }
  }
  std::cout << "Plots in " << outDir << "\n";
}

#ifndef __CLING__
#include <exception>
#include <string>

namespace {
std::string getFlag(int argc, char *argv[], const std::string &flag,
                    const std::string &fallback = "") {
  for (int i = 1; i < argc - 1; ++i) {
    if (flag == argv[i]) {
      return argv[i + 1];
    }
  }
  return fallback;
}
} // namespace

int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotPromptVsRereco -prompt prompt.root [-rereco "
      "rereco.root[,b.root]]"
      " -label 2024PbPb [-names prompt,rereco[,b]] [-output dir]"
      " [-fit gauss|dgauss] [-only rawpt,rawpt_counts,response,jes,pf,hihf]"
      " [-collection ak4PF]\n";

  std::string prompt = getFlag(argc, argv, "-prompt");
  std::string rereco = getFlag(argc, argv, "-rereco");
  std::string label = getFlag(argc, argv, "-label");
  std::string output = getFlag(argc, argv, "-output");
  std::string fit = getFlag(argc, argv, "-fit", "gauss");
  std::string only = getFlag(argc, argv, "-only");
  std::string names = getFlag(argc, argv, "-names");
  std::string collection = getFlag(argc, argv, "-collection");
  if (prompt.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotPromptVsRereco(prompt, rereco, label, output, fit, only, names,
                       collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
