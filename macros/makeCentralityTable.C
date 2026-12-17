// USAGE
//
// Binary:
//
// ./build/bin/makeCentralityTable -input forest.root|list.txt -output data/centrality/NAME.txt
//   # -comment "..." (goes in the file's header)
//
// Interpreted:
//
// root -l -b -q 'macros/makeCentralityTable.C("forest.root", "table.txt")'
//
// HFtowers-style centrality table from the hiHF percentiles of a sample, 200
// bins, most central first, for runJetHealth -centtable. Every event counts
// once (no weights), so the sample has to be minimum bias in impact
// parameter, e.g. PYTHIA embedded in minimum bias HIJING. No efficiency
// correction.

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TString.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"

#include "nsbsw/hin/Forest.h"
#include "nsbsw/io/Chain.h"
#include "nsbsw/io/Leaves.h"

#include <algorithm>
#include <exception>
#include <fstream>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

void makeCentralityTable(TString input, TString output, TString comment = "") {
  auto chain = nsbsw::io::OpenChain(nsbsw::hin::tree::kEvent, input);
  nsbsw::io::RequireLeaf(chain.get(), "hiHF", "Float_t");
  TTreeReader r(chain.get());
  TTreeReaderValue<Float_t> hiHF(r, "hiHF");
  std::vector<Float_t> v;
  while (r.Next()) {
    v.push_back(*hiHF);
  }
  const size_t nBins = 200;
  if (v.size() < 100 * nBins) {
    throw std::runtime_error(
        Form("ERROR: %zu events, too few for %zu bins", v.size(), nBins));
  }
  std::sort(v.begin(), v.end(), std::greater<Float_t>());

  std::ofstream out(output.Data());
  if (!out) {
    throw std::runtime_error(
        Form("ERROR: could not create %s", output.Data()));
  }
  out << "# hiHF percentiles of " << v.size() << " events, no weights, no "
      << "efficiency correction\n# " << input << "\n";
  if (!comment.IsNull()) {
    out << "# " << comment << "\n";
  }
  // lower edge of each bin, 0 for the last
  for (size_t i = 1; i < nBins; i++) {
    out << v[i * v.size() / nBins] << "\n";
  }
  out << 0 << "\n";
  std::cout << output << ": " << v.size() << " events\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  std::string input, output, comment;
  for (int i = 1; i < argc - 1; i++) {
    const std::string f = argv[i];
    if (f == "-input") {
      input = argv[i + 1];
    } else if (f == "-output") {
      output = argv[i + 1];
    } else if (f == "-comment") {
      comment = argv[i + 1];
    }
  }
  if (input.empty() || output.empty()) {
    std::cerr << "Usage: makeCentralityTable -input forest.root|list.txt "
                 "-output table.txt [-comment text]\n";
    return 1;
  }
  try {
    makeCentralityTable(input, output, comment);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
