// Public zero-Wilson SMEFT predictions and resolved inputs for comparison
// with a separately built, frozen upstream v1.1.1 library.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "template_observables.h"
#include "gmu_equation_check.h"
#include "griffin/sm/SMvalG.h"

using namespace griffin;
using namespace smeft_test;

namespace {
// Preserve the frozen fixture's column order; mass conventions are explicit.
const InputPar rawParameters[] = {
  InputPar::al,InputPar::MZ,InputPar::MW,
  InputPar::GamZ,InputPar::GamW,InputPar::MH,
  InputPar::MT,InputPar::MB,InputPar::MC,
  InputPar::MS,InputPar::MU,InputPar::MD,InputPar::ML,
  InputPar::MM,InputPar::ME,InputPar::Delal,
  InputPar::als,InputPar::Gmu
};
const InputPar resolvedParameters[] = {
  InputPar::MWc,InputPar::MZc,InputPar::MH,
  InputPar::ME,InputPar::MM,InputPar::ML,InputPar::MD,
  InputPar::MS,InputPar::MB,InputPar::MU,InputPar::MC,
  InputPar::MT,InputPar::al,InputPar::als,InputPar::Delal,
  InputPar::Gmu,InputPar::GamWc,InputPar::GamZc,
  InputPar::MW,InputPar::MZ,
  InputPar::GamW,InputPar::GamZ
};

std::vector<std::string> split(const std::string& line)
{
  std::stringstream stream(line);
  std::string value;
  std::vector<std::string> result;
  while(std::getline(stream,value,',')) result.push_back(value);
  return result;
}

void number(double value)
{
  if(!std::isfinite(value)) throw std::runtime_error("nonfinite prediction");
  std::cout << value;
}

void emitInputs(const inval& input)
{
  std::cout << '[';
  for(unsigned k=0;k<sizeof(resolvedParameters)/sizeof(resolvedParameters[0]);++k)
  {
    if(k) std::cout << ',';
    number(input.get(resolvedParameters[k]));
  }
  std::cout << ']';
}

void emitAmplitudes(const Amplitudes& amplitudes)
{
  std::cout << '[';
  for(unsigned k=0;k<amplitudes.size();++k)
  {
    if(k) std::cout << ',';
    std::cout << '['; number(real(amplitudes[k]));
    std::cout << ','; number(imag(amplitudes[k])); std::cout << ']';
  }
  std::cout << ']';
}

template<class Input> void evaluate(const std::vector<std::string>& row,
                                    EWInputScheme scheme)
{
  Input input;
  for(unsigned k=0;k<sizeof(rawParameters)/sizeof(rawParameters[0]);++k)
    input.set(rawParameters[k],std::stod(row[6+k]));
  SMEFTInput zero;
  zero.setLambdaGeV(1000.0);
  // Keep the historical scattering inputs fixed. The current Gmu solve is
  // reported separately because changing the iteration seed shifts the last
  // accepted iterate within the solver's existing MW^2 tolerance.
  const SMEFTInput solved=smeft_test::resolveInput<>(SMEFTInput(input,zero),scheme);
  const SMEFTInput resolved(input,zero), smResolved(input,zero);
  if(scheme==EWInputScheme::GmuAlphaMZ)
  {
    checkGmuEquation(solved,"current Gmu point violates the mass equation");
    checkGmuEquation(resolved,"historical Gmu point violates the mass equation");
  }
  const double coordinate=std::stod(row[4]);
  double s;
  if(row[3]=="energy") s=coordinate*coordinate;
  else if(row[3]=="delta_s")
  {
    const double mz=smResolved.smInput().get(InputPar::MZc);
    s=mz*mz+coordinate;
  }
  else throw std::invalid_argument("unknown kinematic mode");
  const Fermion final=static_cast<Fermion>(std::stoi(row[2]));
  const Kinematics point(Fermion::ELE,final,s,std::stod(row[5]),0.38937966e9);
  const auto total=amplitudes(resolved,point);
  const auto sm=amplitudes(smResolved,point);
  const double totalSigma=crossSection(resolved,point);
  const double smSigma=crossSection(smResolved,point);
  std::cout << "{\"id\":\"" << row[0] << "\",\"s_GeV2\":"; number(s);
  std::cout << ",\"resolved_inputs\":"; emitInputs(resolved.smInput());
  std::cout << ",\"solved_inputs\":"; emitInputs(solved.smInput());
  std::cout << ",\"sm_inputs\":"; emitInputs(smResolved.smInput());
  std::cout << ",\"total_amplitudes\":"; emitAmplitudes(total);
  std::cout << ",\"sm_amplitudes\":"; emitAmplitudes(sm);
  std::cout << ",\"total_sigma_pb\":"; number(totalSigma);
  std::cout << ",\"sm_sigma_pb\":"; number(smSigma);
  std::cout << ",\"model_correction_pb\":"; number(totalSigma-smSigma);
  std::cout << "}\n";
}
} // namespace

int main()
{
  try {
    std::cout << std::setprecision(17);
    std::string line;
    const std::string header="id,scheme,final,mode,coordinate,cos_theta,alpha,MZ_running,MW_running,GammaZ_running,GammaW_running,MH,MT,MB,MC,MS,MU,MD,ML,MM,ME,DeltaAlpha,alphaS,Gmu";
    if(!std::getline(std::cin,line) || line!=header)
      throw std::invalid_argument("unexpected CSV header");
    while(std::getline(std::cin,line))
    {
      if(line.empty()) continue;
      const auto row=split(line);
      if(row.size()!=24) throw std::invalid_argument("expected 24 CSV fields");
      if(row[0].empty() || row[0].find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos)
        throw std::invalid_argument("invalid case id");
      if(row[1]=="alpha") evaluate<SMval>(row,EWInputScheme::AlphaMWMZ);
      else if(row[1]=="gmu") evaluate<SMvalGmu>(row,EWInputScheme::GmuAlphaMZ);
      else throw std::invalid_argument("unknown input scheme");
    }
    return 0;
  } catch(const std::exception& error) {
    std::cerr << "upstream regression runner: " << error.what() << '\n';
    return 1;
  }
}
