// Test-only composition of the public input/form-factor/matrix templates.
// No mass equation or matching formula is implemented here. Each caller owns
// its resolved input and explicitly constructs any zero-coefficient comparison.
// Historical native/upstream benchmarks and mixed EW/QCD checks select
// mat_SMaas explicitly, independently of the public matsmeft<> default.
#ifndef GRIFFIN_TEST_TEMPLATE_OBSERVABLES_H
#define GRIFFIN_TEST_TEMPLATE_OBSERVABLES_H

#include "griffin/SMEFT.h"

#include <array>
#include <stdexcept>

namespace smeft_test {
using namespace std;
using namespace griffin;

using Amplitudes = array<Cplx,4>;

struct Kinematics {
  Fermion initial, final;
  double s, cosTheta, unitConversion;
  Kinematics(Fermion incoming, Fermion outgoing, double invariant,
             double cosine, double conversion = 1.0)
    : initial(incoming), final(outgoing), s(invariant), cosTheta(cosine),
      unitConversion(conversion) {}
};

enum class PoleQuantity { FA, SW, FV };

inline Cplx observable(PoleQuantity quantity, Fermion fermion,
                       const SMEFTInput& input)
{
  if(quantity == PoleQuantity::FA) return FA_smeft<>(fermion,input).result();
  if(quantity == PoleQuantity::SW) return SW_smeft<>(fermion,input).result();
  if(quantity == PoleQuantity::FV)
    return FV_smeft<>(fermion,input).result();
  throw invalid_argument("unsupported test pole quantity");
}

inline Amplitudes amplitudes(const SMEFTInput& input, const Kinematics& point)
{
  const FA_smeft<> fai(point.initial,input), faf(point.final,input);
  const SW_smeft<> swi(point.initial,input), swf(point.final,input);
  matsmeft<mat_SMaas> matrix(point.initial,point.final,Current::VEC,Current::VEC,
                            fai,faf,swi,swf,point.s,point.cosTheta,input);
  const Current ci[] = {Current::VEC,Current::AXV,Current::VEC,Current::AXV};
  const Current cf[] = {Current::VEC,Current::VEC,Current::AXV,Current::AXV};
  Amplitudes result;
  for(unsigned k=0;k<result.size();++k)
  {
    matrix.setform(ci[k],cf[k]);
    result[k] = matrix.result();
  }
  return result;
}

inline Amplitudes contacts(const SMEFTInput& input, const Kinematics& point)
{
  const Current ci[] = {Current::VEC,Current::AXV,Current::VEC,Current::AXV};
  const Current cf[] = {Current::VEC,Current::VEC,Current::AXV,Current::AXV};
  Amplitudes result;
  for(unsigned k=0;k<result.size();++k)
    result[k] = fourFermionContactAmplitude(point.initial,point.final,ci[k],cf[k],input);
  return result;
}

inline double crossSection(const SMEFTInput& input, const Kinematics& point)
{
  const FA_smeft<> fai(point.initial,input), faf(point.final,input);
  const SW_smeft<> swi(point.initial,input), swf(point.final,input);
  const matsmeft<mat_SMaas> matrix(point.initial,point.final,Current::VEC,Current::VEC,
                                  fai,faf,swi,swf,point.s,point.cosTheta,input);
  return DifferentialCrossSection<matsmeft<mat_SMaas> >(matrix,point.unitConversion).result();
}

} // namespace smeft_test

#endif // GRIFFIN_TEST_TEMPLATE_OBSERVABLES_H
