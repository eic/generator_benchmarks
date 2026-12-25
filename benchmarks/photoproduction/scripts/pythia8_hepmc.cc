// Pythia8 to HepMC3: run a .cmnd file, write the events and a JSON summary of the cross sections.
//
//   pythia8_hepmc <steering.cmnd> <events.hepmc> <summary.json> [number of events] [seed]
//
// The event file can be a FIFO. Events that Pythia8 fails to generate are skipped; the run stops
// after Main:timesAllowErrors failures in a row.

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC3.h"

int main(int argc, char* argv[]) {
  if (argc < 4) {
    std::cerr << "usage: " << argv[0] << " <steering.cmnd> <events.hepmc> <summary.json> [events] [seed]\n";
    return 2;
  }
  Pythia8::Pythia pythia;
  if (!pythia.readFile(argv[1])) return 1;
  if (argc > 4) pythia.readString("Main:numberOfEvents = " + std::string(argv[4]));
  if (argc > 5) {
    pythia.readString("Random:setSeed = on");
    pythia.readString("Random:seed = " + std::string(argv[5]));
  }
  if (!pythia.init()) return 1;

  const long nEvents = pythia.mode("Main:numberOfEvents");
  const int nAbortMax = pythia.mode("Main:timesAllowErrors");
  Pythia8::Pythia8ToHepMC toHepMC(argv[2]);

  long nWritten = 0;
  int nAbort = 0;
  while (nWritten < nEvents) {
    if (!pythia.next()) {
      if (++nAbort >= nAbortMax) {
        std::cerr << "pythia8_hepmc: " << nAbort << " failed events in a row, stopping\n";
        return 1;
      }
      continue;
    }
    nAbort = 0;
    toHepMC.writeNextEvent(pythia);
    ++nWritten;
  }
  pythia.stat();

  Pythia8::Info info = pythia.info;  // a copy: Info::codesHard() is not const
  std::ofstream json(argv[3]);
  json << std::setprecision(8);
  json << "{\n"
       << "  \"generator\": \"Pythia8\",\n"
       << "  \"version\": \"" << std::fixed << std::setprecision(3) << PYTHIA_VERSION << "\",\n"
       << std::defaultfloat << std::setprecision(8)
       << "  \"events\": " << nWritten << ",\n"
       << "  \"tried\": " << info.nTried() << ",\n"
       << "  \"selected\": " << info.nSelected() << ",\n"
       << "  \"accepted\": " << info.nAccepted() << ",\n"
       << "  \"sigma_mb\": " << info.sigmaGen() << ",\n"
       << "  \"sigma_err_mb\": " << info.sigmaErr() << ",\n"
       << "  \"processes\": {";
  bool first = true;
  for (int code : info.codesHard()) {
    json << (first ? "\n" : ",\n") << "    \"" << code << "\": {\"name\": \"" << info.nameProc(code)
         << "\", \"accepted\": " << info.nAccepted(code) << ", \"sigma_mb\": " << info.sigmaGen(code)
         << ", \"sigma_err_mb\": " << info.sigmaErr(code) << "}";
    first = false;
  }
  json << "\n  }\n}\n";
  return 0;
}
