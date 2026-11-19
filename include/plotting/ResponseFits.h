#ifndef JETHEALTH_RESPONSEFITS_H
#define JETHEALTH_RESPONSEFITS_H

// response fits: Gaussian core (L2Res plotResponseStages) and double
// Gaussian (L2Res ResponseExtractor.cxx)

#include "TF1.h"
#include "TFitResult.h"
#include "TH1D.h"

#include <algorithm>
#include <cmath>
#include <utility>

// Gaussian fit to the response core, mean +- 1.5 sigma, iterated from the
// histogram mean and RMS, needs 50 effective entries (L2Res plotResponseStages)
constexpr double kRespMinEff = 50.0;
constexpr double kRespFitSigma = 1.5;
constexpr int kRespNIter = 3;

struct RespFit {
  bool ok = false;
  double amp = 0, mean = 0, meanErr = 0, sigma = 0, sigmaErr = 0;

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
  r.amp = f.GetParameter(0);
  r.mean = m;
  r.meanErr = f.GetParError(1);
  r.sigma = s;
  r.sigmaErr = f.GetParError(2);
  return r;
}

// central fraction of the integral as a bin range, half the rest cut off
// each side (L2Res include/Truncation.h FindTruncBins)
inline std::pair<int, int> TruncBins(const TH1D *h, double fraction) {
  const int n = h->GetNbinsX();
  const double tail = 0.5 * (1.0 - fraction) * h->Integral(1, n);
  int lo = 1, hi = n;
  double run = 0;
  for (int b = 1; b <= n; b++) {
    run += h->GetBinContent(b);
    if (run > tail) {
      lo = b;
      break;
    }
  }
  run = 0;
  for (int b = n; b >= 1; b--) {
    run += h->GetBinContent(b);
    if (run > tail) {
      hi = b;
      break;
    }
  }
  return {lo, hi};
}

// truncated double Gaussian, L2Res local/checks/PlotFinalResponseFit.C
// "dgauss": gaus(0) + gaus(3) over the trunc95 window (beat the full range on
// chi2 in every bin there), narrow one seeded at the peak (sigma 0.10), wide
// one at the mean (sigma 0.20). Mixture mean / sigma weighted by amplitude x
// sigma (runResponse's doubleGauss convention)
constexpr double kDGTruncFraction = 0.95;

// single Gaussian over the same trunc95 window, seeded at the peak
inline RespFit FitResponseTruncGauss(TH1D *h) {
  RespFit r;
  const double sw = h->GetSumOfWeights();
  double sw2 = 0;
  for (int b = 1; b <= h->GetNbinsX(); b++) {
    sw2 += h->GetSumw2()->At(b);
  }
  if (sw <= 0 || sw2 <= 0 || sw * sw / sw2 < kRespMinEff) {
    return r;
  }
  const auto [bLo, bHi] = TruncBins(h, kDGTruncFraction);
  if (bHi <= bLo) {
    return r;
  }
  TF1 f("resptg", "gaus", h->GetBinLowEdge(bLo), h->GetBinLowEdge(bHi + 1));
  f.SetParameters(h->GetMaximum(), h->GetBinCenter(h->GetMaximumBin()),
                  std::max(h->GetRMS(), 0.01));
  TFitResultPtr res = h->Fit(&f, "NQSR0");
  if (!res.Get() || !res->IsValid()) {
    return r;
  }
  r.amp = res->Parameter(0);
  r.mean = res->Parameter(1);
  r.meanErr = res->ParError(1);
  r.sigma = std::fabs(res->Parameter(2));
  r.sigmaErr = res->ParError(2);
  r.ok = r.mean > 0 && r.sigma > 0;
  return r;
}

struct DoubleGaussFit {
  bool ok = false;
  // component 1 = narrower
  double amp[2] = {0, 0}, mean[2] = {0, 0}, sigma[2] = {0, 0};
  double meanErr[2] = {0, 0}, sigmaErr[2] = {0, 0};
  // amplitude x sigma fraction
  double frac[2] = {0, 0};
  double lo = 0, hi = 0;
  // mixture, same JES / JER as the core fit
  RespFit mix;
};

inline DoubleGaussFit FitResponseDoubleGauss(TH1D *h) {
  DoubleGaussFit d;
  const double sw = h->GetSumOfWeights();
  double sw2 = 0;
  for (int b = 1; b <= h->GetNbinsX(); b++) {
    sw2 += h->GetSumw2()->At(b);
  }
  if (sw <= 0 || sw2 <= 0 || sw * sw / sw2 < kRespMinEff) {
    return d;
  }
  const auto [bLo, bHi] = TruncBins(h, kDGTruncFraction);
  if (bHi <= bLo) {
    return d;
  }
  d.lo = h->GetBinLowEdge(bLo);
  d.hi = h->GetBinLowEdge(bHi + 1);
  const double max = h->GetMaximum();
  TF1 f("respdg", "gaus(0)+gaus(3)", d.lo, d.hi);
  f.SetParameters(0.7 * max, h->GetBinCenter(h->GetMaximumBin()), 0.10,
                  0.3 * max, h->GetMean(), 0.20);
  f.SetParLimits(0, 0, 10 * max);
  f.SetParLimits(2, 0.01, 0.5);
  f.SetParLimits(3, 0, 10 * max);
  f.SetParLimits(5, 0.01, 1.0);
  TFitResultPtr res = h->Fit(&f, "NQSR0");
  if (!res.Get() || !res->IsValid()) {
    return d;
  }
  int k[2] = {0, 3};
  if (std::fabs(res->Parameter(5)) < std::fabs(res->Parameter(2))) {
    std::swap(k[0], k[1]);
  }
  double w[2];
  for (int c = 0; c < 2; c++) {
    d.amp[c] = res->Parameter(k[c]);
    d.mean[c] = res->Parameter(k[c] + 1);
    d.sigma[c] = std::fabs(res->Parameter(k[c] + 2));
    d.meanErr[c] = res->ParError(k[c] + 1);
    d.sigmaErr[c] = res->ParError(k[c] + 2);
    w[c] = std::fabs(d.amp[c] * d.sigma[c]);
  }
  // degenerate: a component outside the window or wider than it
  for (int c = 0; c < 2; c++) {
    if (d.mean[c] < d.lo || d.mean[c] > d.hi || d.sigma[c] > d.hi - d.lo) {
      return d;
    }
  }
  const double wsum = w[0] + w[1];
  if (wsum <= 0) {
    return d;
  }
  d.frac[0] = w[0] / wsum;
  d.frac[1] = w[1] / wsum;
  RespFit &m = d.mix;
  m.mean = d.frac[0] * d.mean[0] + d.frac[1] * d.mean[1];
  m.meanErr = std::sqrt(std::pow(d.frac[0] * d.meanErr[0], 2) +
                        std::pow(d.frac[1] * d.meanErr[1], 2));
  m.sigma = std::sqrt(std::max(
      0.0, d.frac[0] * (d.sigma[0] * d.sigma[0] + d.mean[0] * d.mean[0]) +
               d.frac[1] * (d.sigma[1] * d.sigma[1] + d.mean[1] * d.mean[1]) -
               m.mean * m.mean));
  m.sigmaErr = std::sqrt(std::pow(d.frac[0] * d.sigmaErr[0], 2) +
                         std::pow(d.frac[1] * d.sigmaErr[1], 2));
  m.ok = m.mean > 0 && m.sigma > 0;
  d.ok = m.ok;
  return d;
}

#endif
