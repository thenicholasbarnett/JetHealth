#ifndef JETHEALTH_PLOTSTYLE_H
#define JETHEALTH_PLOTSTYLE_H

// plotting helpers, trimmed from HIN-L2Residuals-JER include/plotting/

#include "TCanvas.h"
#include "TF1.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TPad.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"

#include "Colors.h"

#include <cmath>
#include <vector>

inline void SetupPlotStyle() {
  gStyle->SetOptStat(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetGridColor(kGray + 1);
  gStyle->SetGridStyle(3);
  gStyle->SetGridWidth(1);
  gErrorIgnoreLevel = kWarning;
}

inline void StyleH(TH1D *h, Color_t col, int mstyle, float lw = 2.0f) {
  h->SetLineColor(col);
  h->SetMarkerColor(col);
  h->SetMarkerStyle(mstyle);
  h->SetMarkerSize(0.85f);
  h->SetLineWidth((Width_t)lw);
}

struct TwoPad {
  TCanvas *c = nullptr;
  TPad *main = nullptr;
  TPad *ratio = nullptr;
};

// square main frame + ratio pad below, same pixel layout as L2Res
constexpr double kSquareW = 800.0, kSquareRatioPx = 240.0, kSquareGapPx = 8.0;
constexpr double kSquareTop = 0.10, kSquareBottom = 0.025;
constexpr double kSquareLeft = 0.16, kSquareRight = 0.04;

inline double SquareMainPx() {
  return kSquareW * (1.0 - kSquareLeft - kSquareRight) /
         (1.0 - kSquareTop - kSquareBottom);
}

// text sizes tuned for a 0.69 x 800 px main pad
inline double SquareMainTextScale() { return 0.69 * 800.0 / SquareMainPx(); }

inline TwoPad MakeSquareTwoPad(const TString &name) {
  const double h = SquareMainPx() + kSquareGapPx + kSquareRatioPx;
  TwoPad cv;
  cv.c = new TCanvas(name, "", (int)kSquareW, (int)std::lround(h));
  cv.c->cd();

  cv.main = new TPad(name + "_m", "", 0.0, 1.0 - SquareMainPx() / h, 1.0, 1.0);
  cv.main->SetBottomMargin(kSquareBottom);
  cv.main->SetTopMargin(kSquareTop);
  cv.main->SetLeftMargin(kSquareLeft);
  cv.main->SetRightMargin(kSquareRight);
  cv.main->Draw();

  cv.ratio = new TPad(name + "_r", "", 0.0, 0.0, 1.0, kSquareRatioPx / h);
  cv.ratio->SetTopMargin(0.05);
  cv.ratio->SetBottomMargin(0.40);
  cv.ratio->SetLeftMargin(kSquareLeft);
  cv.ratio->SetRightMargin(kSquareRight);
  cv.ratio->Draw();
  return cv;
}

// main pad axis on a two-pad canvas, x labels hidden
inline void TuneMain(TH1 *h, const TString &yTitle) {
  const double ts = SquareMainTextScale();
  h->SetTitle("");
  h->GetXaxis()->SetLabelSize(0.0);
  h->GetYaxis()->SetTitle(yTitle);
  h->GetYaxis()->SetTitleSize(0.045 * ts);
  h->GetYaxis()->SetTitleOffset(1.6);
  h->GetYaxis()->SetLabelSize(0.045 * ts);
  h->GetYaxis()->CenterTitle();
}

inline void TuneRatio(TH1 *h, const TString &xTitle, const TString &yTitle,
                      double ylo, double yhi) {
  h->SetTitle("");
  h->GetXaxis()->SetTitle(xTitle);
  h->GetXaxis()->SetTitleSize(0.13);
  h->GetXaxis()->SetTitleOffset(1.25);
  h->GetXaxis()->SetLabelSize(0.120);
  h->GetXaxis()->CenterTitle();
  h->GetYaxis()->SetTitle(yTitle);
  h->GetYaxis()->SetTitleSize(0.100);
  h->GetYaxis()->SetTitleOffset(0.68);
  h->GetYaxis()->SetLabelSize(0.100);
  h->GetYaxis()->SetNdivisions(504);
  h->GetYaxis()->SetRangeUser(ylo, yhi);
  h->GetYaxis()->CenterTitle();
}

// vertical error bars over a "hist" line
inline void DrawErrorBars(const TH1 *h) {
  TH1 *e = (TH1 *)h->Clone(TString(h->GetName()) + "_errbars");
  e->SetDirectory(nullptr);
  e->SetLineStyle(1);
  e->SetMarkerSize(0);
  e->Draw("E X0 same");
}

// NDC x of the point a fraction f across pad p's frame
inline double FrameX(const TPad *p, double f) {
  const double l = p->GetLeftMargin(), r = p->GetRightMargin();
  return l + f * (1.0 - l - r);
}

inline void DrawHeader(const TPad *p, const TString &right, double size) {
  TLatex tx;
  tx.SetNDC();
  tx.SetTextFont(42);
  tx.SetTextSize(size);
  tx.DrawLatex(FrameX(p, 0.0), 0.915, "#bf{CMS} #it{Simulation Internal}");
  tx.SetTextAlign(31);
  tx.DrawLatex(FrameX(p, 1.0), 0.915, right);
}

inline TLegend *InfoLegend(double x0, double y1, double x1, double row,
                           double size, const std::vector<TString> &info,
                           int nEntries) {
  TLegend *leg = new TLegend(x0, y1 - row * (info.size() + nEntries), x1, y1);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(size);
  for (const auto &line : info) {
    leg->AddEntry((TObject *)nullptr, line, "");
  }
  return leg;
}

// Gaussian fit to the response core, mean +- 1.5 sigma, iterated from the
// histogram mean and RMS, needs 50 effective entries (L2Res plotResponseStages)
constexpr double kRespMinEff = 50.0;
constexpr double kRespFitSigma = 1.5;
constexpr int kRespNIter = 3;

struct RespFit {
  bool ok = false;
  double mean = 0, meanErr = 0, sigma = 0, sigmaErr = 0;

  double Jer() const { return sigma / mean; }
  double JerErr() const {
    return Jer() * std::sqrt(std::pow(sigmaErr / sigma, 2) +
                             std::pow(meanErr / mean, 2));
  }
};

inline RespFit FitResponseCore(TH1D *h) {
  RespFit r;
  const double sw = h->GetSumOfWeights();
  double sw2 = 0;
  for (int b = 1; b <= h->GetNbinsX(); b++) {
    sw2 += h->GetSumw2()->At(b);
  }
  if (sw <= 0 || sw2 <= 0 || sw * sw / sw2 < kRespMinEff) {
    return r;
  }
  double m = h->GetMean(), s = h->GetRMS();
  TF1 f("respfit", "gaus", 0, 3);
  for (int i = 0; i < kRespNIter; i++) {
    f.SetParameters(h->GetMaximum(), m, s);
    if (h->Fit(&f, "QNR0", "", m - kRespFitSigma * s, m + kRespFitSigma * s) !=
        0) {
      return r;
    }
    m = f.GetParameter(1);
    s = std::fabs(f.GetParameter(2));
  }
  r.ok = s > 0 && m > 0;
  r.mean = m;
  r.meanErr = f.GetParError(1);
  r.sigma = s;
  r.sigmaErr = f.GetParError(2);
  return r;
}

#endif
