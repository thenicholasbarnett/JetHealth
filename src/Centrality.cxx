#include "Centrality.h"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

CentralityTable::CentralityTable(const TString &path) : path_(path) {
  std::ifstream in(path.Data());
  if (!in) {
    throw std::runtime_error(
        Form("ERROR: cannot open centrality table %s", path.Data()));
  }
  std::string line;
  while (std::getline(in, line)) {
    if (line.rfind("# variable ", 0) == 0) {
      variable_ = TString(line.substr(11).c_str()).Strip(TString::kBoth);
      continue;
    }
    if (line.empty() || line[0] == '#') {
      continue;
    }
    std::istringstream ss(line);
    Double_t e;
    if (ss >> e) {
      edges_.push_back(e);
    }
  }
  if (edges_.size() != 200) {
    throw std::runtime_error(
        Form("ERROR: centrality table %s has %zu edges, expected 200",
             path.Data(), edges_.size()));
  }
  for (size_t i = 1; i < edges_.size(); i++) {
    if (edges_[i] > edges_[i - 1]) {
      throw std::runtime_error(
          Form("ERROR: centrality table %s edges not descending at line %zu",
               path.Data(), i + 1));
    }
  }
}

Int_t CentralityTable::Bin(Double_t hiHF) const {
  for (size_t i = 0; i < edges_.size(); i++) {
    if (hiHF >= edges_[i] && hiHF != 0) {
      return (Int_t)i;
    }
  }
  return (Int_t)edges_.size() - 1;
}
