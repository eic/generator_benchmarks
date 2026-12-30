// pythiaeRHIC's text output to HepMC3 with eic-smear, in two steps so that the text file can be removed
// in between:
//   root -l -b -q 'convert.C("events.txt", ".", 1)'   events.txt  -> events.root (EICTree)
//   root -l -b -q 'convert.C("events.txt", ".", 2)'   events.root -> events.hepmc
#include <eicsmear/functions.h>

void convert(const std::string text, const std::string directory, const int step) {
  gSystem->Load("libeicsmear");
  const std::string tree = directory + "/" + text.substr(0, text.rfind('.')) + ".root";
  if (step == 1) BuildTree(text, directory, -1);
  if (step == 2) TreeToHepMC(tree, directory, -1, erhic::HepMC_outtype::HepMC3);
}
