/*
  SMEFTvalG.cc: compute dependent SMEFT input values through inval::compute().
  Uses Jackson's finite Gmu equation; plain SMEFTInput retains supplied masses.
  Finite prescription adapted from E. Jackson Wallace's deltarSMEFT.cc and
  SMEFTvalG.h, jackson_smeft revision a25076d; typed-input implementation 2026.
*/

#include "smeft/SMEFTvalG.h"

#include <cmath>
#include <stdexcept>

namespace griffin {

using namespace std;

SMEFTvalGmu::SMEFTvalGmu(const SMEFTInput& input)
  : SMEFTvalGmu(input,&evaluateDefaultDeltaR)
{}

Cplx SMEFTvalGmu::evaluateDefaultDeltaR(const inval& input)
{
  return dr_SMNNLO(input).result();
}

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
  for(InputPar parameter : {MWc,GWc,MW,GamW})
    data[parameter] = NAN;

  // Select running-width Z inputs when present, otherwise retain pole inputs.
  if(!isnan(data[MZ]) || !isnan(data[GamZ]))
  {
    const double mass = data[MZ], width = data[GamZ];
    const double conversion = sqrt(1.0+sqr(width/mass));
    data[MZc] = mass/conversion;
    data[GZc] = width/conversion;
  }

  // Like invalGmu, permit filling the object one input at a time.
  if(!hasLambdaGeV()) return;
  for(InputPar parameter : {al,MZc,Gmu,als})
    if(isnan(data[parameter])) return;
  if(evaluateDeltaR_)
    for(InputPar parameter : {MH,MT,MB,Delal})
      if(isnan(data[parameter])) return;

  // Slicing is intentional: internal iterations cannot dispatch compute()
  // recursively or invoke an SM-only Gmu solver. Publish W slots on success.
  inval point(*this);
  const double alpha = point.get(al);
  const double mz = point.get(MZc);
  const double gmu = point.get(Gmu);
  const double alphaS = point.get(als);
  const double mzs = mz*mz;

  const double k = Pi*alpha/(sqrt(2.0)*gmu*mzs);
  const double root = sqrt(0.25-k);
  const double cw02 = 0.5+root;
  const double sw02 = 0.5-root;
  const double epsilon = inverseLambdaSquaredGeV()/(sqrt(2.0)*gmu);
  const Generation first = Generation::first, second = Generation::second;
  // Both orderings of the exchanged doublet currents enter muon decay.
  const double muonDecayShift = get(Wilson2::Cphil3,first,first)
      + get(Wilson2::Cphil3,second,second)
      - 0.5*(get(Wilson4::Cll,first,second,second,first)
             + get(Wilson4::Cll,second,first,first,second));
  const double bracket = 2.0*sqrt(cw02/sw02)*get(SMEFTPar::CphiWB)
      + cw02/(2.0*sw02)*get(SMEFTPar::CphiD) + muonDecayShift;
  const double matching = epsilon*bracket;
  const double additiveShift = -k/(2.0*root)*matching;

  // Both precision paths use the same legacy width and pole conversion.
  const auto publishW = [&](double mass) {
    const double width = 0.3376186*gmu*powint(mass,3)*(1.0+0.2122066*alphaS);
    const double conversion = sqrt(1.0+sqr(width/mass));
    const double runningMass = mass*conversion;
    const double runningWidth = width*conversion;
    if(!isfinite(runningMass) || !isfinite(runningWidth))
      throw domain_error("SMEFT W-width conversion is nonphysical");

    data[MWc] = mass;
    data[GWc] = width;
    data[MW] = runningMass;
    data[GamW] = runningWidth;
  };

  // Delta r vanishes at tree level: there is no mass-dependent fixed point.
  if(!evaluateDeltaR_)
  {
    const double candidate = mzs*(cw02+additiveShift);
    if(!(candidate > 0.0 && candidate < mzs))
      throw domain_error("SMEFT derived W mass is outside 0 < MW < MZ");
    publishW(sqrt(candidate));
    return;
  }

  // Start from the SM tree-level mass determined by Gmu, alpha and MZ.
  double mws = mzs*cw02;
  const double tolerance = 1.0e-4; // GeV^2
  const unsigned maxIterations = 1000;
  for(unsigned iteration = 0; iteration < maxIterations; ++iteration)
  {
    const double mass = sqrt(mws);
    point.set(MWc,mass);

    const double deltaR = real(evaluateDeltaR_(point));
    const double radicand = 0.25-k*(1.0+deltaR);
    // The SMEFT shift is outside the square root. This check also rejects
    // NaN/Inf from the matching, Delta r or a negative radicand.
    const double candidate = mzs*(0.5+sqrt(radicand)+additiveShift);
    if(!(candidate > 0.0 && candidate < mzs))
      throw domain_error("SMEFT derived W mass is outside 0 < MW < MZ");

    if(fabs(candidate-mws) <= tolerance)
    {
      // Do not store candidate: the legacy solver exits with the last
      // evaluated iterate in the pole W-mass slot, and derives its width from that mass.
      publishW(mass);
      return;
    }
    mws = candidate;
  }
  throw runtime_error("SMEFT W-mass fixed point did not converge within 1000 iterations");
}

} // namespace griffin
