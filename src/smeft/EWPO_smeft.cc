/*
  File: EWPO_smeft.cc
  Purpose: Compute the direct dimension-six corrections to FA and
           sin^2(theta_eff) from the tree-level Zff coupling shifts.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-30
*/

#include "griffin/smeft/EWPO_smeft.h"
#include "griffin/sm/ff0.h"
#include "griffin/smeft/ff0_smeft.h"

#include <cmath>
#include <stdexcept>

namespace griffin {

// The supplied input already contains the resolved W mass. These corrections
// are linear in the Wilson coefficients at those masses; no mass shift or
// additional SMEFT loop correction is introduced here.
double deltaFA_smeft(Fermion type, const SMEFTInput& input)
{
  // Match the fermion before the SM coupling indexes its charge/isospin tables.
  const double da = directZAxialShift(type,input,input);
  return 2.0*az0(type,input)*da;
}

double deltaSW_smeft(Fermion type, const SMEFTInput& input)
{
  if(isNeutrino(type))
    throw std::domain_error("SW is undefined for a neutral fermion");
  const double da = directZAxialShift(type,input,input);
  const double dv = directZVectorShift(type,input,input);
  const double a0 = az0(type,input);
  const double v0 = vz0(type,input);
  return -((dv/a0-v0*da/(a0*a0))/(4.0*std::fabs(Qf[index(type)])));
}

} // namespace griffin
