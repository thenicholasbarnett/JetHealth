#ifndef CENTRALITY_H
#define CENTRALITY_H

#include "TString.h"
#include "Rtypes.h"

#include <vector>

// HF energy centrality table, bin_edge of each CentralityTable::CBin in the
// payload's order (bin 0 = most central, highest edge), one per line. A
// "# variable NAME" line names the HiTree branch it's for, default hiHF
class CentralityTable {
public:
  explicit CentralityTable(const TString &path);

  // same lookup as CMSSW CentralityBinProducer
  Int_t Bin(Double_t hiHF) const;
  Int_t NBins() const { return (Int_t)edges_.size(); }
  // lower hiHF edge of bin i
  Double_t Edge(Int_t i) const { return edges_[i]; }
  const TString &Path() const { return path_; }
  const TString &Variable() const { return variable_; }

private:
  TString path_;
  TString variable_ = "hiHF";
  std::vector<Double_t> edges_;
};

#endif
