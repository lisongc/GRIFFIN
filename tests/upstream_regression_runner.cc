// Public zero-Wilson SMEFT predictions and resolved inputs for comparison
// with a separately built, frozen upstream v1.1.1 library.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "template_observables.h"
#include "gmu_equation_check.h"
#include "griffin/sm/SMvalG.h"

using namespace std;

using namespace griffin;
using namespace smeft_test;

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
  InputPar::Gmu,InputPar::GWc,InputPar::GZc,
  InputPar::MW,InputPar::MZ,
  InputPar::GamW,InputPar::GamZ
};

static vector<string> split(const string& line)
{
  stringstream stream(line);
  string value;
  vector<string> result;
  while(getline(stream,value,',')) result.push_back(value);
  return result;
}

static void number(double value)
{
  if(!isfinite(value)) throw runtime_error("nonfinite prediction");
  cout << value;
}

static void emitInputs(const inval& input)
{
  cout << '[';
  for(unsigned k=0;k<sizeof(resolvedParameters)/sizeof(resolvedParameters[0]);++k)
  {
    if(k) cout << ',';
    number(input.get(resolvedParameters[k]));
  }
  cout << ']';
}

static void emitAmplitudes(const Amplitudes& amplitudes)
{
  cout << '[';
  for(unsigned k=0;k<amplitudes.size();++k)
  {
    if(k) cout << ',';
    cout << '['; number(real(amplitudes[k]));
    cout << ','; number(imag(amplitudes[k])); cout << ']';
  }
  cout << ']';
}

template<class SMInput, class Input>
static void evaluate(const vector<string>& row)
{
  SMInput input;
  for(unsigned k=0;k<sizeof(rawParameters)/sizeof(rawParameters[0]);++k)
    input.set(rawParameters[k],stod(row[6+k]));
  SMEFTInput zero;
  zero.setLambdaGeV(1000.0);
  // Keep the historical scattering inputs fixed. The current Gmu solve is
  // reported separately because changing the iteration seed shifts the last
  // accepted iterate within the solver's existing MW^2 tolerance.
  const SMEFTInput solved=Input(SMEFTInput(input,zero));
  const SMEFTInput resolved(input,zero), smResolved(input,zero);
  if(is_base_of<SMEFTvalGmu,Input>::value)
  {
    checkGmuEquation(solved,"current Gmu point violates the mass equation");
    checkGmuEquation(resolved,"historical Gmu point violates the mass equation");
  }
  const double coordinate=stod(row[4]);
  double s;
  if(row[3]=="energy") s=coordinate*coordinate;
  else if(row[3]=="delta_s")
  {
    const double mz=smResolved.smInput().get(InputPar::MZc);
    s=mz*mz+coordinate;
  }
  else throw invalid_argument("unknown kinematic mode");
  const Fermion final=static_cast<Fermion>(stoi(row[2]));
  const Kinematics point(Fermion::ELE,final,s,stod(row[5]),0.38937966e9);
  const auto total=amplitudes(resolved,point);
  const auto sm=amplitudes(smResolved,point);
  const double totalSigma=crossSection(resolved,point);
  const double smSigma=crossSection(smResolved,point);
  cout << "{\"id\":\"" << row[0] << "\",\"s_GeV2\":"; number(s);
  cout << ",\"resolved_inputs\":"; emitInputs(resolved.smInput());
  cout << ",\"solved_inputs\":"; emitInputs(solved.smInput());
  cout << ",\"sm_inputs\":"; emitInputs(smResolved.smInput());
  cout << ",\"total_amplitudes\":"; emitAmplitudes(total);
  cout << ",\"sm_amplitudes\":"; emitAmplitudes(sm);
  cout << ",\"total_sigma_pb\":"; number(totalSigma);
  cout << ",\"sm_sigma_pb\":"; number(smSigma);
  cout << ",\"model_correction_pb\":"; number(totalSigma-smSigma);
  cout << "}\n";
}

int main()
{
  try {
    cout << setprecision(17);
    string line;
    const string header="id,scheme,final,mode,coordinate,cos_theta,alpha,MZ_running,MW_running,GammaZ_running,GammaW_running,MH,MT,MB,MC,MS,MU,MD,ML,MM,ME,DeltaAlpha,alphaS,Gmu";
    if(!getline(cin,line) || line!=header)
      throw invalid_argument("unexpected CSV header");
    while(getline(cin,line))
    {
      if(line.empty()) continue;
      const auto row=split(line);
      if(row.size()!=24) throw invalid_argument("expected 24 CSV fields");
      if(row[0].empty() || row[0].find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=string::npos)
        throw invalid_argument("invalid case id");
      if(row[1]=="alpha") evaluate<SMval,SMEFTval>(row);
      else if(row[1]=="gmu") evaluate<SMvalGmu,SMEFTvalGmu>(row);
      else throw invalid_argument("unknown input scheme");
    }
    return 0;
  } catch(const exception& error) {
    cerr << "upstream regression runner: " << error.what() << '\n';
    return 1;
  }
}
