/*
  File: ff0_smeft.cc
  Purpose: Match fermion-specific Wilson coefficients to direct vector and
           axial Z-coupling shifts at the supplied electroweak input point.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-16
*/

/*
  ff0_smeft.cc: direct SMEFT changes to vector and axial-vector Z couplings

  Conventions follow L_SMEFT = L_SM + Sum_i C_i Q_i/Lambda^2 with
  dimensionless Wilson coefficients.  These are the explicit dimension-six
  tree vertex formulas at the supplied alpha, MW and MZ.  The finite input
  resolution belongs to SMEFTvalGmu; it is not repeated or linearized
  here. FA_smeft and SW_smeft use these shifts at their supplied input point.
*/

#include "griffin/smeft/ff0_smeft.h"

#include <cmath>
#include <stdexcept>

#include "griffin/sm/ff0.h"

namespace griffin {

using namespace std;

struct ChiralWilsonCoefficients {
  double right;
  double leftSinglet;
  double leftTriplet;
  static ChiralWilsonCoefficients forFermion(Fermion type, const SMEFTInput& input);
};

ChiralWilsonCoefficients ChiralWilsonCoefficients::forFermion(
    Fermion type, const SMEFTInput& input)
{
  const SMEFTInput::FermionInfo info = SMEFTInput::lookupFermion(type);
  const Generation i = info.generation;
  ChiralWilsonCoefficients coefficients;
  switch(info.category)
  {
    case SMEFTInput::FermionCategory::neutrino:
      coefficients.right = 0.0;
      coefficients.leftSinglet = input.get(Wilson2::Cphil1,i,i);
      coefficients.leftTriplet = input.get(Wilson2::Cphil3,i,i);
      return coefficients;
    case SMEFTInput::FermionCategory::chargedLepton:
      coefficients.right = input.get(Wilson2::Cphie,i,i);
      coefficients.leftSinglet = input.get(Wilson2::Cphil1,i,i);
      coefficients.leftTriplet = input.get(Wilson2::Cphil3,i,i);
      return coefficients;
    case SMEFTInput::FermionCategory::upQuark:
      coefficients.right = input.get(Wilson2::Cphiu,i,i);
      coefficients.leftSinglet = input.get(Wilson2::Cphiq1,i,i);
      coefficients.leftTriplet = input.get(Wilson2::Cphiq3,i,i);
      return coefficients;
    case SMEFTInput::FermionCategory::downQuark:
      coefficients.right = input.get(Wilson2::Cphid,i,i);
      coefficients.leftSinglet = input.get(Wilson2::Cphiq1,i,i);
      coefficients.leftTriplet = input.get(Wilson2::Cphiq3,i,i);
      return coefficients;
  }
  throw logic_error("unreachable fermion category");
}

/*
  Direct SMEFT correction with {alpha, MW, MZ} held fixed.  This is the signed,
  arbitrary-Lambda version of Jackson's z0SMEFT() chiral formula.  A Gmu
  calculation supplies the W mass already resolved by SMEFTvalGmu.
*/
ZVertexShift directZShift(Fermion type, const inval& smInput,
                         const SMEFTInput& eftInput)
{
  const ChiralWilsonCoefficients coefficients =
      ChiralWilsonCoefficients::forFermion(type,eftInput);

  const double alpha = smInput.get(InputPar::al);
  const double mw = smInput.get(InputPar::MWc);
  const double mz = smInput.get(InputPar::MZc);
  if(alpha <= 0.0 || mw <= 0.0 || mz <= 0.0)
    throw domain_error("electroweak vertex inputs must be positive");

  const double mw2 = mw*mw;
  const double mz2 = mz*mz;
  if(mw2 >= mz2)
    throw domain_error("MW/MZ does not define a physical weak angle");

  const double x = mw2/mz2;
  const double sw2 = 1.0-x;
  const double sw = sqrt(sw2);
  const double cw = sqrt(x);
  const double e = sqrt(4.0*Pi*alpha);
  const double invLambda2 = eftInput.inverseLambdaSquaredGeV();
  const double t3 = I3f[index(type)];
  const double charge = Qf[index(type)];

  const double deltaLeft =
      eftInput.get(SMEFTPar::CphiD)*invLambda2*mw2/(8.0*Pi*alpha)
          *(2.0*(t3-charge)-2.0*(2.0*t3-charge)*x)
      + coefficients.leftSinglet*invLambda2*sw2*mw2/(2.0*Pi*alpha)
      - t3*coefficients.leftTriplet*invLambda2*sw2*mw2/(Pi*alpha)
      - t3*eftInput.get(SMEFTPar::CphiWB)*invLambda2*mw2*mw
          *sqrt(mz2-mw2)/(Pi*alpha*mz2);
  const double deltaRight =
      coefficients.right*invLambda2*sw2*mw2/(2.0*Pi*alpha)
      - charge*eftInput.get(SMEFTPar::CphiD)*invLambda2*sw2*mw2/(4.0*Pi*alpha);

  const double normalization = -e/(2.0*sw*cw);
  ZVertexShift shift;
  shift.vector = normalization*(deltaLeft+deltaRight);
  shift.axial = normalization*(deltaLeft-deltaRight);
  return shift;
}

double directZAxialShift(Fermion type, const inval& smInput, const SMEFTInput& eftInput)
{
  return directZShift(type,smInput,eftInput).axial;
}

double directZVectorShift(Fermion type, const inval& smInput, const SMEFTInput& eftInput)
{
  return directZShift(type,smInput,eftInput).vector;
}

} // namespace griffin
