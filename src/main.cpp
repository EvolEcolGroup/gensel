// gensel: EHH-based selection statistics (iHS, nSL, iHH12, XP-EHH, XP-nSL)
// from VCF files, computed with the C++ core of tidygensel.
//
// Copyright (C) 2026 Andrea Manica and the EvolEcolGroup
// Licensed under the GNU General Public License v3 (see LICENSE.md).
#include <iostream>
#include <new>

#include "options.h"
#include "scan.h"
#include "util.h"

int main(int argc, char** argv) {
  try {
    gensel::Options opt;
    if (!gensel::parse_options(argc, argv, opt)) return 0;
    gensel::run_analysis(opt);
  } catch (const gensel::Error& e) {
    std::cerr << "gensel: error: " << e.what() << "\n";
    return 1;
  } catch (const std::bad_alloc&) {
    std::cerr << "gensel: error: out of memory\n";
    return 1;
  } catch (const std::exception& e) {
    std::cerr << "gensel: error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
