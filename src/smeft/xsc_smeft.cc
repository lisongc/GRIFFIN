/*
  File: xsc_smeft.cc
  Purpose: Compute the local four-fermion coefficient and the direct
           t-channel Z correction shared by the SMEFT matrices.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-15
*/

#include "smeft/xsc_smeft.h"
#include "smeft/ff0_smeft.h"
#include "sm/ff0.h"

#include <stdexcept>

namespace griffin {

using namespace std;

// Local four-fermion amplitude, independent of s and the scattering angle.
Cplx coeff4f(Fermion it, Fermion ot, Current iff, Current off,
             const SMEFTInput& input)
{
  const SMEFTInput::FermionInfo initial = SMEFTInput::lookupFermion(it);
  const Generation i = initial.generation;

  if(it == ot && (it == ELE || it == MUO || it == TAU))
  {
    // For identical charged leptons the projections include both direct and
    // exchanged contractions. Each [iiii] coefficient enters only once.
    const double ll = input.get(Cll,i,i,i,i);
    const double ee = input.get(Cee,i,i,i,i);
    const double le = input.get(Cle,i,i,i,i);
    const double invLambda2 = input.inverseLambdaSquaredGeV();

    if(iff == off)
    {
      switch(iff)
      {
        case VEC: return invLambda2*(ll+ee+le/2);  // VV
        case AXV: return invLambda2*(ll+ee-le/2);  // AA
        case SCA:
        case PSC: return invLambda2*le;            // SS, PP
      }
    }
    if((iff == VEC && off == AXV) || (iff == AXV && off == VEC))
      return invLambda2*(ll-ee);                   // VA, AV
    throw invalid_argument("Bhabha scattering requires VV, VA, AV, AA, SS or PP");
  }

  if((iff != Current::VEC && iff != Current::AXV)
      || (off != Current::VEC && off != Current::AXV))
    throw invalid_argument(
        "scalar and pseudoscalar contacts require identical charged leptons");
  if(it == ot)
    throw domain_error("only charged leptons support identical-species SMEFT contacts");

  const SMEFTInput::FermionInfo final = SMEFTInput::lookupFermion(ot);
  using Category = SMEFTInput::FermionCategory;
  const bool initialQuark = initial.category == Category::upQuark
      || initial.category == Category::downQuark;
  const bool finalQuark = final.category == Category::upQuark
      || final.category == Category::downQuark;
  if(initialQuark && finalQuark)
    throw domain_error("four-quark SMEFT contact operators are not implemented");

  // i and j always label the requested initial and final generations.
  // The first chirality is initial, the second is final. Coefficients without
  // a matching operator stay zero; in particular there is no RH neutrino.
  const Generation j = final.generation;
  double gLL = 0.0, gLR = 0.0, gRL = 0.0, gRR = 0.0;

  switch(initial.category)
  {
    case Category::chargedLepton:
      switch(final.category)
      {
        case Category::chargedLepton:
          // Distinct charged leptons: the two Cll contractions are independent.
          // Each getter is a canonical total strength; do not add its aliases.
          gLL = input.get(Cll,i,i,j,j)+input.get(Cll,i,j,j,i);
          gLR = input.get(Cle,i,i,j,j);
          gRL = input.get(Cle,j,j,i,i);
          gRR = input.get(Cee,i,i,j,j);
          break;
        case Category::neutrino:
          // Charged lepton -> neutrino. Qll[iiii] has two such components;
          // for different generations only the direct Cll contraction enters.
          gLL = (i == j ? 2.0 : 1.0)*input.get(Cll,i,i,j,j);
          gRL = input.get(Cle,j,j,i,i);
          break;
        case Category::upQuark:
          // Charged lepton -> up quark. Cqe always has quark indices first.
          gLL = input.get(Clq1,i,i,j,j)-input.get(Clq3,i,i,j,j);
          gLR = input.get(Clu,i,i,j,j);
          gRL = input.get(Cqe,j,j,i,i);
          gRR = input.get(Ceu,i,i,j,j);
          break;
        case Category::downQuark:
          // Charged lepton -> down quark.
          gLL = input.get(Clq1,i,i,j,j)+input.get(Clq3,i,i,j,j);
          gLR = input.get(Cld,i,i,j,j);
          gRL = input.get(Cqe,j,j,i,i);
          gRR = input.get(Ced,i,i,j,j);
          break;
        default:
          throw logic_error("unreachable SMEFT fermion category");
      }
      break;
    case Category::neutrino:
      switch(final.category)
      {
        case Category::chargedLepton:
          // Neutrino -> charged lepton, including the same-generation factor two.
          gLL = (i == j ? 2.0 : 1.0)*input.get(Cll,j,j,i,i);
          gLR = input.get(Cle,i,i,j,j);
          break;
        case Category::neutrino:
          // Distinct neutrinos: both doublet contractions contribute.
          gLL = input.get(Cll,i,i,j,j)+input.get(Cll,i,j,j,i);
          break;
        case Category::upQuark:
          // Neutrino -> up quark.
          gLL = input.get(Clq1,i,i,j,j)+input.get(Clq3,i,i,j,j);
          gLR = input.get(Clu,i,i,j,j);
          break;
        case Category::downQuark:
          // Neutrino -> down quark.
          gLL = input.get(Clq1,i,i,j,j)-input.get(Clq3,i,i,j,j);
          gLR = input.get(Cld,i,i,j,j);
          break;
        default:
          throw logic_error("unreachable SMEFT fermion category");
      }
      break;
    case Category::upQuark:
      switch(final.category)
      {
        case Category::chargedLepton:
          // Up quark -> charged lepton. Clq/Clu/Ceu keep lepton indices first.
          gLL = input.get(Clq1,j,j,i,i)-input.get(Clq3,j,j,i,i);
          gLR = input.get(Cqe,i,i,j,j);
          gRL = input.get(Clu,j,j,i,i);
          gRR = input.get(Ceu,j,j,i,i);
          break;
        case Category::neutrino:
          // Up quark -> neutrino.
          gLL = input.get(Clq1,j,j,i,i)+input.get(Clq3,j,j,i,i);
          gRL = input.get(Clu,j,j,i,i);
          break;
        default:
          throw logic_error("unreachable SMEFT fermion category");
      }
      break;
    case Category::downQuark:
      switch(final.category)
      {
        case Category::chargedLepton:
          // Down quark -> charged lepton. Clq/Cld/Ced keep lepton indices first.
          gLL = input.get(Clq1,j,j,i,i)+input.get(Clq3,j,j,i,i);
          gLR = input.get(Cqe,i,i,j,j);
          gRL = input.get(Cld,j,j,i,i);
          gRR = input.get(Ced,j,j,i,i);
          break;
        case Category::neutrino:
          // Down quark -> neutrino.
          gLL = input.get(Clq1,j,j,i,i)-input.get(Clq3,j,j,i,i);
          gRL = input.get(Cld,j,j,i,i);
          break;
        default:
          throw logic_error("unreachable SMEFT fermion category");
      }
      break;
    default:
      throw logic_error("unreachable SMEFT fermion category");
  }

  // Each chiral projector contributes 1/2. Keep the four V/A combinations
  // explicit, in the same initial-current/final-current order as the SM.
  const double normalization = 0.25*input.inverseLambdaSquaredGeV();
  switch(iff)
  {
    case Current::VEC:
      switch(off)
      {
        case Current::VEC: return normalization*(gLL+gLR+gRL+gRR); // VV
        case Current::AXV: return normalization*(gLL-gLR+gRL-gRR); // VA
        default: break;
      }
      break;
    case Current::AXV:
      switch(off)
      {
        case Current::VEC: return normalization*(gLL+gLR-gRL-gRR); // AV
        case Current::AXV: return normalization*(gLL-gLR-gRL+gRR); // AA
        default: break;
      }
      break;
    default: break;
  }
  throw logic_error("unreachable SMEFT contact current");
}

// Dimension-six background. The supplied FA/SW already shift the s-channel
// pole. The SM t-channel uses bare Z vertices, so vary each vertex once here.
Cplx resoffZ6(Fermion it, Fermion ot, Current iff, Current off,
              double s, double cost, const SMEFTInput& input)
{
  Cplx res = coeff4f(it,ot,iff,off,input);
  if(it == ot)
  {
    // coeff4f has already validated the charged lepton and current pair.
    const double t = -s/2*(1-cost);
    const double mz = input.get(InputPar::MZc);
    const double z0v = vz0(it,input), z0a = az0(it,input);
    const ZVertexShift dz = directZShift(it,input,input);
    const double z6v = dz.vector, z6a = dz.axial;

    if(iff == off)
    {
      if(iff == VEC || iff == AXV)                 // VV, AA
        res += (z0v*z6v+z0a*z6a)/(t-mz*mz);
      else                                         // SS, PP
        res += 2*(z0v*z6v-z0a*z6a)/(t-mz*mz);
    }
    else                                           // VA, AV
      res += (z0v*z6a+z6v*z0a)/(t-mz*mz);
  }
  return res;
}

} // namespace griffin
