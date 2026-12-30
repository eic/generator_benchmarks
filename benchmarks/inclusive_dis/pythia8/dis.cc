// Neutral-current DIS with Pythia 8, written to HepMC3.
//   dis <settings.cmnd> <events.hepmc> <info.json>
// The settings file holds everything (beams, process, cuts, PDF, number of events, seed).
// info.json gets the generated cross section (nb) with its error and the event counts.
#include <fstream>
#include <iostream>
#include <string>

#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC3.h"

int main(int argc, char* argv[]) {
  if (argc != 4) {
    std::cerr << "usage: " << argv[0] << " settings.cmnd events.hepmc info.json\n";
    return 2;
  }
  Pythia8::Pythia pythia;
  pythia.readFile(argv[1]);
  if (!pythia.init()) return 1;

  Pythia8::Pythia8ToHepMC to_hepmc(argv[2]);
  const int n_events = pythia.mode("Main:numberOfEvents");
  int generated = 0, failed = 0;
  while (generated < n_events) {
    if (!pythia.next()) {
      if (++failed > n_events) return 1;
      continue;
    }
    to_hepmc.writeNextEvent(pythia);
    ++generated;
  }
  pythia.stat();

  std::ofstream info(argv[3]);
  info.precision(10);
  // Pythia gives mb
  info << "{\n \"generator\": \"pythia8\",\n \"version\": \"" << PYTHIA_VERSION << "\",\n"
       << " \"cross_section_nb\": " << pythia.info.sigmaGen() * 1e6 << ",\n"
       << " \"cross_section_error_nb\": " << pythia.info.sigmaErr() * 1e6 << ",\n"
       << " \"events\": " << generated << ",\n \"events_failed\": " << failed << "\n}\n";
  return 0;
}
