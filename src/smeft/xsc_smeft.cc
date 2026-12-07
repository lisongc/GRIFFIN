/*
  File: xsc_smeft.cc
  Purpose: Match four-fermion Wilson coefficients to local vector/axial contact
           amplitudes without repeating electroweak mass resolution.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-01
*/

/*
  Local dimension-six four-fermion contact amplitudes.

  These fixed-strength contributions are independent of electroweak mass
  resolution. matsmeft adds them once to its finite pole/background
  amplitude before taking the full square. No linearized vertex residue or
  W-mass response is implemented here.
*/

#include "griffin/smeft/xsc_smeft.h"

#include <stdexcept>

namespace griffin {

using namespace std;

struct ChiralContact {
  double ll;
  double lr;
  double rl;
  double rr;
  static ChiralContact forProcess(Fermion intype, Fermion outtype, const SMEFTInput& input);
};

ChiralContact ChiralContact::forProcess(
    Fermion intype, Fermion outtype, const SMEFTInput& input)
{
  const SMEFTInput::FermionInfo initial = SMEFTInput::lookupFermion(intype);
  const SMEFTInput::FermionInfo final = SMEFTInput::lookupFermion(outtype);
  if(intype == outtype)
    throw domain_error(
        "identical-species SMEFT contact terms require separate s/t-channel treatment");

  using Category = SMEFTInput::FermionCategory;
  const bool initialQuark = initial.category == Category::upQuark
      || initial.category == Category::downQuark;
  const bool finalQuark = final.category == Category::upQuark
      || final.category == Category::downQuark;
  if(initialQuark && finalQuark)
    throw domain_error("four-quark SMEFT contact operators are not implemented");

  // Match lepton-quark and charged-lepton-neutrino pairs in that order.
  // Reversing the external currents transposes the chiral coefficient matrix;
  // it does not reverse the Warsaw operator's lepton/quark flavor indices.
  if(initialQuark || (initial.category == Category::neutrino
                      && final.category == Category::chargedLepton))
  {
    const ChiralContact reverse = forProcess(outtype,intype,input);
    return {reverse.ll,reverse.rl,reverse.lr,reverse.rr};
  }

  const Generation i = initial.generation;
  const Generation j = final.generation;
  const bool initialNeutrino = initial.category == Category::neutrino;

  switch(final.category)
  {
    case Category::upQuark:
      return {
        input.get(Wilson4::Clq1,i,i,j,j)
            +(initialNeutrino ? 1.0 : -1.0)*input.get(Wilson4::Clq3,i,i,j,j),
        input.get(Wilson4::Clu,i,i,j,j),
        initialNeutrino ? 0.0 : input.get(Wilson4::Cqe,j,j,i,i),
        initialNeutrino ? 0.0 : input.get(Wilson4::Ceu,i,i,j,j)
      };

    case Category::downQuark:
      return {
        input.get(Wilson4::Clq1,i,i,j,j)
            +(initialNeutrino ? -1.0 : 1.0)*input.get(Wilson4::Clq3,i,i,j,j),
        input.get(Wilson4::Cld,i,i,j,j),
        initialNeutrino ? 0.0 : input.get(Wilson4::Cqe,j,j,i,i),
        initialNeutrino ? 0.0 : input.get(Wilson4::Ced,i,i,j,j)
      };

    case Category::chargedLepton:
      // Both particles are distinct charged leptons here. The two Cll
      // contractions are independent gauge-invariant inputs.
      // Each getter is already the total coefficient of its unique operator;
      // do not also add the equivalent reversed-current/Fierz spellings.
      return {
        input.get(Wilson4::Cll,i,i,j,j)+input.get(Wilson4::Cll,i,j,j,i),
        input.get(Wilson4::Cle,i,i,j,j),
        input.get(Wilson4::Cle,j,j,i,i),
        input.get(Wilson4::Cee,i,i,j,j)
      };

    case Category::neutrino:
      if(initialNeutrino)
      {
        // Distinct neutrino species: both doublet contractions contribute,
        // and there is no right-handed neutrino current.
        return {
          input.get(Wilson4::Cll,i,i,j,j)+input.get(Wilson4::Cll,i,j,j,i),0.0,0.0,0.0
        };
      }
      // Qll[iiii] contains two charged-lepton--neutrino components.
      // For different generations only the direct Cll contraction enters.
      return {
        (i == j ? 2.0 : 1.0)*input.get(Wilson4::Cll,i,i,j,j),
        0.0,
        input.get(Wilson4::Cle,j,j,i,i),
        0.0
      };
  }

  throw logic_error("unreachable SMEFT fermion category");
}

namespace {

void validateVectorAxialCurrents(Current inform, Current outform)
{
  if((inform != Current::VEC && inform != Current::AXV)
      || (outform != Current::VEC && outform != Current::AXV))
    throw invalid_argument(
        "SMEFT contact amplitudes support only vector and axial-vector currents");
}

double projectContact(const ChiralContact& coefficient,
                      Current inform, Current outform)
{
  if(inform == Current::VEC && outform == Current::VEC)
    return coefficient.ll+coefficient.lr+coefficient.rl+coefficient.rr;
  if(inform == Current::VEC && outform == Current::AXV)
    return coefficient.ll-coefficient.lr+coefficient.rl-coefficient.rr;
  if(inform == Current::AXV && outform == Current::VEC)
    return coefficient.ll+coefficient.lr-coefficient.rl-coefficient.rr;
  return coefficient.ll-coefficient.lr-coefficient.rl+coefficient.rr;
}

} // namespace

Cplx fourFermionContactAmplitude(Fermion intype, Fermion outtype, Current inform, Current outform,
                                const SMEFTInput& eftInput)
{
  validateVectorAxialCurrents(inform,outform);
  const ChiralContact coefficient =
      ChiralContact::forProcess(intype,outtype,eftInput);
  return 0.25*eftInput.inverseLambdaSquaredGeV()
      *projectContact(coefficient,inform,outform);
}

} // namespace griffin
