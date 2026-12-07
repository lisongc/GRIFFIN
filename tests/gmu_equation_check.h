// Independent checks of the finite Gmu equation at a supplied pole W mass.
// This evaluates one point; it neither solves the equation nor fixes a seed.
#ifndef GRIFFIN_TEST_GMU_EQUATION_CHECK_H
#define GRIFFIN_TEST_GMU_EQUATION_CHECK_H

#include "griffin/smeft/SMEFTInput.h"
#include "griffin/sm/deltar.h"

#include <cmath>
#include <stdexcept>

namespace smeft_test {
using namespace std;

template<class DeltaR = griffin::dr_SMNNLO>
double gmuEquationResidual(const griffin::SMEFTInput& input, double mass)
{
  using namespace griffin;
  inval point(input);
  point.set(MWc,mass);
  const double mz=point.get(MZc),gmu=point.get(Gmu);
  const double k=Pi*point.get(al)/(sqrt(2.0)*gmu*mz*mz);
  const double root=sqrt(1-4*k);
  const double cw2=(1+root)/2,sw2=(1-root)/2;
  const Generation one=Generation::first,two=Generation::second;
  const double matching=input.inverseLambdaSquaredGeV()/(sqrt(2.0)*gmu)
      *(2*sqrt(cw2/sw2)*input.get(SMEFTPar::CphiWB)+cw2/(2*sw2)*input.get(SMEFTPar::CphiD)
        +input.get(Wilson2::Cphil3, one,one)+input.get(Wilson2::Cphil3, two,two)
        -.5*input.get(Wilson4::Cll, one,two,two,one));
  const double candidate=mz*mz*((1+sqrt(1-4*k
      *(1+real(DeltaR(point).result()))))/2-k/root*matching);
  return candidate-mass*mass;
}

template<class DeltaR = griffin::dr_SMNNLO>
void checkGmuEquation(const griffin::SMEFTInput& input, const char* message)
{
  const double residual=gmuEquationResidual<DeltaR>(input,input.get(griffin::MWc));
  // The added allowance covers only rounding in this independent expression.
  if(!isfinite(residual) || abs(residual)>1e-4+5e-11)
    throw runtime_error(message);
}

inline double gmuPoleWidth(const griffin::inval& input, double mass)
{
  return .3376186*input.get(griffin::Gmu)*griffin::powint(mass,3)
      *(1+.2122066*input.get(griffin::als));
}

} // namespace smeft_test

#endif // GRIFFIN_TEST_GMU_EQUATION_CHECK_H
