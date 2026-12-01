/*
  SMEFTvalG.cc: compute dependent SMEFT input values through inval::compute().
  Uses Jackson's finite Gmu equation; plain SMEFTInput retains supplied masses.
  Finite prescription adapted from E. Jackson Wallace's deltarSMEFT.cc and
  SMEFTvalG.h, jackson_smeft revision a25076d; typed-input implementation 2026.
*/

#include "griffin/smeft/SMEFTvalG.h"

#include <cmath>
#include <stdexcept>

namespace griffin {

SMEFTvalGmu::SMEFTvalGmu(const SMEFTInput& input)
  : SMEFTvalGmu(input,nullptr)
{}

SMEFTvalGmu::SMEFTvalGmu(const SMEFTInput& input, DeltaREvaluator evaluateDeltaR)
  : SMEFTInput(input), evaluateDeltaR_(evaluateDeltaR)
{
  compute();
  // Unlike staged default construction, a supplied point must resolve now.
  (void)get(MWc);
}

SMEFTvalGmu& SMEFTvalGmu::operator=(const SMEFTvalGmu& input)
{
  if(this != &input)
  {
    copyInputs(input);
    evaluateDeltaR_ = input.evaluateDeltaR_;
  }
  return *this;
}

void SMEFTvalGmu::compute()
{
  // Copies of smaller inval objects still need room for the derived values.
  if(data.size() <= GamZ) data.resize(GamZ+1,NAN);
  // Keep W values undefined until the whole calculation succeeds.
  for(InputPar parameter : {MWc,GamWc,MW,GamW})
    data[parameter] = NAN;

  // Select running-width Z inputs when present, otherwise retain pole inputs.
  if(!std::isnan(data[MZ]) || !std::isnan(data[GamZ]))
  {
    const double mass = data[MZ], width = data[GamZ];
    const double conversion = std::sqrt(1.0+sqr(width/mass));
    data[MZc] = mass/conversion;
    data[GamZc] = width/conversion;
  }

  // Like invalGmu, permit filling the object one input at a time.
  if(!hasLambdaGeV()) return;
  for(InputPar parameter : {al,MZc,Gmu,als,MH,MT,MB,Delal})
    if(std::isnan(data[parameter])) return;

  // Slicing is intentional: internal iterations cannot dispatch compute()
  // recursively or invoke an SM-only Gmu solver. Publish W slots on success.
  inval point(*this);
  const double alpha = point.get(al);
  const double mz = point.get(MZc);
  const double gmu = point.get(Gmu);
  const double alphaS = point.get(als);
  const double mzs = mz*mz;

  const double k = Pi*alpha/(std::sqrt(2.0)*gmu*mzs);
  const double root = std::sqrt(0.25-k);
  const double cw02 = 0.5+root;
  const double sw02 = 0.5-root;
  const double epsilon = inverseLambdaSquaredGeV()/(std::sqrt(2.0)*gmu);
  const Generation first = Generation::first, second = Generation::second;
  // Cll(1221) and Cll(2112) alias one total coefficient; count it only once.
  const double muonDecayShift = Cphil3(first,first) + Cphil3(second,second)
      - 0.5*Cll(first,second,second,first);
  const double bracket = 2.0*std::sqrt(cw02/sw02)*CphiWB()
      + cw02/(2.0*sw02)*CphiD() + muonDecayShift;
  const double matching = epsilon*bracket;
  const double additiveShift = -k/(2.0*root)*matching;

  // Start from the SM tree-level mass determined by Gmu, alpha and MZ.
  double mws = mzs*cw02;
  const double tolerance = 1.0e-4; // GeV^2
  const unsigned maxIterations = 1000;
  for(unsigned iteration = 0; iteration < maxIterations; ++iteration)
  {
    const double mass = std::sqrt(mws);
    point.set(MWc,mass);

    const double deltaR = real(evaluateDeltaR_ ? evaluateDeltaR_(point)
                                             : dr_SMNNLO(point).result());
    const double radicand = 0.25-k*(1.0+deltaR);
    // The SMEFT shift is outside the square root. This check also rejects
    // NaN/Inf from the matching, Delta r or a negative radicand.
    const double candidate = mzs*(0.5+std::sqrt(radicand)+additiveShift);
    if(!(candidate > 0.0 && candidate < mzs))
      throw std::domain_error("SMEFT derived W mass is outside 0 < MW < MZ");

    if(std::fabs(candidate-mws) <= tolerance)
    {
      // Do not store candidate: the legacy solver exits with the last
      // evaluated iterate in the pole W-mass slot, and derives its width from that mass.
      // Preserve Jackson's arithmetic and width prescription, including powint.
      const double width = 0.3376186*gmu*powint(mass,3)*(1.0+0.2122066*alphaS);
      const double conversion = std::sqrt(1.0+sqr(width/mass));
      const double runningMass = mass*conversion;
      const double runningWidth = width*conversion;
      if(!std::isfinite(runningMass) || !std::isfinite(runningWidth))
        throw std::domain_error("SMEFT W-width conversion is nonphysical");

      data[MWc] = mass;
      data[GamWc] = width;
      data[MW] = runningMass;
      data[GamW] = runningWidth;
      return;
    }
    mws = candidate;
  }
  throw std::runtime_error("SMEFT W-mass fixed point did not converge within 1000 iterations");
}

} // namespace griffin
