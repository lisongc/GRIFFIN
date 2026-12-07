/*
  File: tools.cc
  Purpose: Implement decay-width utilities and the angular conversion of
           supplied amplitudes into a differential cross section.
  Original authors: Lisong Chen and Ayres Freitas
  Integration contributors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-05
  The original author/revision record is preserved below.
*/

/*-----------------------------------------------------------------------------
tools.cc
Lisong Chen (lic114@pitt.edu), Ayres Freitas (afreitas@pitt.edu)
last revision: 19 Sep 2022
-------------------------------------------------------------------------------
some useful functions for computing decay widths and cross-sections
-----------------------------------------------------------------------------*/

#include "griffin/core/tools.h"
#include "griffin/sm/ff0.h"

#include <cmath>
#include <stdexcept>

namespace griffin {

using namespace std;

static int numberOfColors(Fermion particle)
{
  switch(particle)
  {
    case ELE: case MUO: case TAU: case NUE: case NUM: case NUT:
      return 1;
    case UQU: case DQU: case SQU: case CQU: case BQU:
      return 3;
    default:
      throw invalid_argument(
          "unsupported fermion for the massless cross section");
  }
}

double detail::validateCrossSectionPoint(
    Fermion initial, Fermion final, double invariantMassSquared, double cosTheta)
{
  if(isNeutrino(initial))
    throw domain_error("neutrino beams require a dedicated initial-spin normalization");
  const int initialColors = numberOfColors(initial);
  const int finalColors = numberOfColors(final);
  if(initialColors == 3 && finalColors == 3)
    throw domain_error("four-quark cross sections are not supported");

  // Color-singlet q qbar -> l lbar: sum over 3 matching colors and average
  // over the 3*3 initial choices. The reversed process only sums final colors.
  if(!isfinite(invariantMassSquared) || !isfinite(cosTheta))
    throw invalid_argument("cross-section kinematics must be finite");
  if(invariantMassSquared <= 0.0 || cosTheta < -1.0 || cosTheta > 1.0)
    throw domain_error(
        "cross-section kinematics are outside the physical domain");
  return static_cast<double>(finalColors)/initialColors;
}

void detail::validateCrossSectionConversion(double conversion)
{
  if(!isfinite(conversion))
    throw invalid_argument("cross-section unit conversion must be finite");
  if(conversion <= 0.0)
    throw domain_error("cross-section unit conversion must be positive");
}

double detail::squareCrossSectionAmplitudes(
    const array<Cplx,6>& amplitudes, double invariantMassSquared, double cosTheta,
    double unitConversion, double color)
{
  const double even = 1.0+cosTheta*cosTheta;
  const double odd = 4.0*cosTheta;
  // SS and PP do not interfere with V/A or each other in the massless,
  // unpolarized spin sum. For Bhabha the supplied V/A coefficients also
  // include t-channel exchange.
  const Cplx squared = even*(
      amplitudes[0]*conj(amplitudes[0])
      + amplitudes[1]*conj(amplitudes[1])
      + amplitudes[2]*conj(amplitudes[2])
      + amplitudes[3]*conj(amplitudes[3]))
      + odd*(amplitudes[0]*conj(amplitudes[3])
             + amplitudes[2]*conj(amplitudes[1]))
      + norm(amplitudes[4]) + norm(amplitudes[5]);
  const double prefactor = color*invariantMassSquared/(32.0*Pi)*unitConversion;
  return prefactor*real(squared);
}

double differentialCrossSectionFromAmplitudes(
    const array<Cplx,6>& amplitudes, Fermion initial, Fermion final,
    double invariantMassSquared, double cosTheta, double unitConversion)
{
  const double color = detail::validateCrossSectionPoint(
      initial,final,invariantMassSquared,cosTheta);
  detail::validateCrossSectionConversion(unitConversion);
  return detail::squareCrossSectionAmplitudes(
      amplitudes,invariantMassSquared,cosTheta,unitConversion,color);
}

// Note: partzwidth will modify the FA and FV objects passed to it,
// by setting the fermion type and input
double partzwidth(FA_SMLO& fa, FV_SMLO& fv, const Fermion type,
                  const inval& input, int scheme)
{
  double alp = input.get(InputPar::al)/Pi * (1+ input.get(InputPar::Delal)),
         alsp = input.get(InputPar::als)/Pi;
  double x = sqr(input.get(InputPar::MZc)/input.get(InputPar::MT));
  double mf, fac, y, RV, RA;
  switch(type)
  {
    case Fermion::ELE: mf = input.get(InputPar::ME);  alsp = 0;  fac = 1;  break;
    case Fermion::MUO: mf = input.get(InputPar::MM);  alsp = 0;  fac = 1;  break;
    case Fermion::TAU: mf = input.get(InputPar::ML);  alsp = 0;  fac = 1;  break;
    case Fermion::NUE:
    case Fermion::NUM:
    case Fermion::NUT: mf = 0;  alsp = 0;  fac = 1;  break;
    case Fermion::UQU: mf = input.get(InputPar::MU);  fac = 3;  break;
    case Fermion::CQU: mf = input.get(InputPar::MC);  fac = 3;  break;
    case Fermion::DQU: mf = input.get(InputPar::MD);  fac = 3;  break;
    case Fermion::SQU: mf = input.get(InputPar::MS);  fac = 3;  break;
    case Fermion::BQU: mf = input.get(InputPar::MB);  fac = 3;  break;
    default: return(0);
  }
  // QCD+QED corrections from Phys.Rep.277,189; PRL 101,012002; PRL 108,222003;
  //  PLB 287,209
  y = sqr(mf/input.get(InputPar::MZc));
  RV = 1+ 0.75*sqr(Qf[index(type)])*alp + alsp
       + (-1.1529539789360381 + x*(0.13037037037037036
           - 0.02962962962962963*log(x)))*sqr(Qf[index(type)])*sqr(alp)
       - 0.25*sqr(Qf[index(type)])*alp*alsp
       + (1.409230409109778 + x*(0.06518518518518518
           - 0.014814814814814815*log(x)))*sqr(alsp)
       - 12.767064735769054*powint(alsp,3) - 80.0075*powint(alsp,4);
  RA = RV - 2*I3f[index(type)]*(
        (-3.083333 + 0.086420*x + 0.013167*x*x + log(x))*sqr(alsp)
	+ (-15.98773 + 3.72222*log(x) + 1.91667*sqr(log(x)))*powint(alsp,3)
	+ (49.0309 - 17.6637*log(x) + 14.6597*sqr(log(x))
	   + 3.6736*powint(log(x),3))*powint(alsp,4));
  RV += 12*y*alsp - 6*sqr(y);
  RA += -6*y - 22*y*alsp + 6*sqr(y);
  fa.setftype(type);
  fa.setinput(input);
  fv.setftype(type);
  fv.setinput(input);
  if(scheme == RUNWIDTHSCHEME)
    fac *= sqrt(1+sqr(input.get(InputPar::GamZc)/input.get(InputPar::MZc)));
  return(input.get(InputPar::MZc)*fac/(12*Pi)
  	 * (RA*real(fa.result()) + RV*real(fv.result())));
}

// Note: zwidth will modify the FA and FV objects passed to it,
// by setting the fermion type and input
double zwidth(FA_SMLO& fa, FV_SMLO& fv, const inval& input, int scheme)
{
  const Fermion leptons[] = {Fermion::ELE, Fermion::MUO, Fermion::TAU};
  const Fermion neutrinos[] = {Fermion::NUE, Fermion::NUM, Fermion::NUT};
  const Fermion upQuarks[] = {Fermion::UQU, Fermion::CQU};
  const Fermion downQuarks[] = {Fermion::DQU, Fermion::SQU, Fermion::BQU};
  double res=0;
  for(int gen=0; gen<=2; gen++)
    res += partzwidth(fa, fv, leptons[gen], input, scheme)
          + partzwidth(fa, fv, neutrinos[gen], input, scheme)
          + (gen < 2 ? partzwidth(fa, fv, upQuarks[gen], input, scheme) : 0.0)
          + partzwidth(fa, fv, downQuarks[gen], input, scheme);
  return(res);
}

} // namespace
