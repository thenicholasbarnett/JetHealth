#ifndef JETHEALTH_VETOMAP_H
#define JETHEALTH_VETOMAP_H

#include "TH2D.h"
#include "TString.h"

#include "JetSelector.h"

#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

// one map type of a JME jet veto map JSON (correctionlib format) as a TH2D on
// the map's own (eta, phi) binning, 1 in vetoed cells
inline TH2D *LoadVetoMapHist(const TString &jsonPath, const TString &type,
                             const TString &name = "vetomap") {
  std::ifstream in(jsonPath.Data());
  if (!in) {
    throw std::runtime_error(Form("ERROR: cannot open %s", jsonPath.Data()));
  }
  const std::string text((std::istreambuf_iterator<char>(in)),
                         std::istreambuf_iterator<char>());
  const JetSelectorJSON::Value doc = JetSelectorJSON::Parser(text).Parse();

  // corrections[0].data is a category on the map type, each value a
  // multibinning in (eta, phi), eta the outer index
  const JetSelectorJSON::Value *map = nullptr;
  for (const auto &entry :
       doc.At("corrections").array.at(0).At("data").At("content").array) {
    if (entry.At("key").string == type.Data()) {
      map = &entry.At("value");
    }
  }
  if (!map) {
    throw std::runtime_error(
        Form("ERROR: no map type %s in %s", type.Data(), jsonPath.Data()));
  }
  auto numbers = [](const JetSelectorJSON::Value &v) {
    std::vector<double> out;
    for (const auto &n : v.array) {
      out.push_back(n.number);
    }
    return out;
  };
  const std::vector<double> etaEdges = numbers(map->At("edges").array.at(0));
  const std::vector<double> phiEdges = numbers(map->At("edges").array.at(1));
  const std::vector<double> content = numbers(map->At("content"));
  const int nEta = (int)etaEdges.size() - 1;
  const int nPhi = (int)phiEdges.size() - 1;

  TH2D *h = new TH2D(name, "", nEta, etaEdges.data(), nPhi, phiEdges.data());
  h->SetDirectory(nullptr);
  for (int ie = 0; ie < nEta; ie++) {
    for (int ip = 0; ip < nPhi; ip++) {
      if (content[ie * nPhi + ip] != 0.0) {
        h->SetBinContent(ie + 1, ip + 1, 1.0);
      }
    }
  }
  return h;
}

#endif
