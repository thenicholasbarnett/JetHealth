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

// single square pad, L2Res plotResponseStages margins
inline TCanvas *MakeSquareCanvas(const TString &name) {
  TCanvas *c = new TCanvas(name, "", 800, 800);
  c->SetMargin(0.14, 0.06, 0.12, 0.08);
  return c;
}

// single-pad axes
inline void TuneSingle(TH1 *h, const TString &xTitle, const TString &yTitle) {
  h->SetTitle("");
  h->GetXaxis()->SetTitle(xTitle);
  h->GetYaxis()->SetTitle(yTitle);
  for (TAxis *a : {h->GetXaxis(), h->GetYaxis()}) {
    a->CenterTitle();
    a->SetTitleSize(0.04);
    a->SetLabelSize(0.035);
  }
  h->GetXaxis()->SetTitleOffset(1.3);
  h->GetYaxis()->SetTitleOffset(1.6);
}

// nCol x nRow grid of MakeSquareTwoPad cells, each the single plot's pixel
// size, filled left to right then top to bottom
struct Grid {
  TCanvas *c = nullptr;
  std::vector<TwoPad> cells;
};

inline Grid MakeGrid(const TString &name, int nCol, int nRow) {
  const double cellH = SquareMainPx() + kSquareGapPx + kSquareRatioPx;
  const double W = kSquareW * nCol, H = cellH * nRow;
  Grid g;
  g.c = new TCanvas(name, "", (int)W, (int)std::lround(H));
  for (int row = 0; row < nRow; row++) {
    for (int col = 0; col < nCol; col++) {
      const double x0 = (double)col / nCol, x1 = (double)(col + 1) / nCol;
      const double yTop = 1.0 - (double)row / nRow;
      const double yBot = 1.0 - (double)(row + 1) / nRow;
      TwoPad cv;
      cv.c = g.c;
      g.c->cd();
      cv.main = new TPad(Form("%s_m%d_%d", name.Data(), row, col), "", x0,
                         yTop - SquareMainPx() / H, x1, yTop);
      cv.main->SetBottomMargin(kSquareBottom);
      cv.main->SetTopMargin(kSquareTop);
      cv.main->SetLeftMargin(kSquareLeft);
      cv.main->SetRightMargin(kSquareRight);
      cv.main->Draw();
      cv.ratio = new TPad(Form("%s_r%d_%d", name.Data(), row, col), "", x0,
                          yBot, x1, yBot + kSquareRatioPx / H);
      cv.ratio->SetTopMargin(0.05);
      cv.ratio->SetBottomMargin(0.40);
      cv.ratio->SetLeftMargin(kSquareLeft);
      cv.ratio->SetRightMargin(kSquareRight);
      cv.ratio->Draw();
      g.cells.push_back(cv);
    }
  }
  return g;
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

inline void DrawHeader(const TPad *p, const TString &right, double size,
                       double y = 0.915) {
  TLatex tx;
  tx.SetNDC();
  tx.SetTextFont(42);
  tx.SetTextSize(size);
  tx.DrawLatex(FrameX(p, 0.0), y, "#bf{CMS} #it{Internal}");
  tx.SetTextAlign(31);
  tx.DrawLatex(FrameX(p, 1.0), y, right);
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

#endif
