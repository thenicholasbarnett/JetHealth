// USAGE
//
// Binary:
//
// ./build/bin/lumiCounts -input list.txt -output counts.txt
//
// Interpreted:
//
// root -l -b -q 'macros/lumiCounts.C("list.txt", "counts.txt")'
//
// One line per (run, lumi) in the forests' HiTree: run lumi nEvents
// evtSum evtXor. evtSum / evtXor don't depend on event order, so two samples
// with the same five columns for a lumi have the same events in it.

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TChain.h"
#include "TString.h"

#include "nsbsw/hin/Forest.h"
#include "nsbsw/io/Chain.h"

#include <cstdio>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>

struct LumiCount {
  Long64_t n = 0;
  ULong64_t sum = 0;
  ULong64_t xr = 0;
};

void lumiCounts(TString input, TString output) {
  auto ch = nsbsw::io::OpenChain(nsbsw::hin::tree::kEvent,
                                 nsbsw::io::ReadInputFiles(input));
  UInt_t run = 0, lumi = 0;
  ULong64_t evt = 0;
  ch->SetBranchStatus("*", 0);
  for (const char *b : {"run", "lumi", "evt"}) {
    ch->SetBranchStatus(b, 1);
  }
  ch->SetBranchAddress("run", &run);
  ch->SetBranchAddress("lumi", &lumi);
  ch->SetBranchAddress("evt", &evt);

  std::map<std::pair<UInt_t, UInt_t>, LumiCount> counts;
  const Long64_t n = ch->GetEntries();
  for (Long64_t i = 0; i < n; i++) {
    if (i % 1000000 == 0 && i > 0) {
      std::cout << "  event " << i << " / " << n << "\n";
    }
    ch->GetEntry(i);
    LumiCount &c = counts[{run, lumi}];
    c.n++;
    c.sum += evt;
    c.xr ^= evt;
  }

  FILE *fo = std::fopen(output.Data(), "w");
  if (!fo) {
    throw std::runtime_error(Form("ERROR: could not write %s", output.Data()));
  }
  std::fprintf(fo, "# run lumi nEvents evtSum evtXor, %s\n", input.Data());
  for (const auto &[k, c] : counts) {
    std::fprintf(fo, "%u %u %lld %llu %llu\n", k.first, k.second, c.n, c.sum,
                 c.xr);
  }
  std::fclose(fo);
  std::cout << "lumiCounts: " << n << " events, " << counts.size()
            << " lumis, wrote " << output << "\n";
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
  std::string input = getFlag(argc, argv, "-input");
  std::string output = getFlag(argc, argv, "-output");
  if (input.empty() || output.empty()) {
    std::cerr << "Usage: lumiCounts -input <forest.root|list.txt> -output "
                 "counts.txt\n";
    return 1;
  }
  try {
    lumiCounts(input, output);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
