/*
  File: native_fixture_runner.cc
  Purpose: Run archived inputs through the public templates or test-only
           reference assemblies and emit numerical records for regression checks.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-16
*/

// Default: archived fixture inputs through the PUBLIC merged API.
// Explicit --reference-* modes are test-only low-level scattering assemblies,
// not installed options or derivative projections.
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "template_observables.h"
#include "reference_scattering.h"
#include "gmu_equation_check.h"
#include "griffin/sm/SMvalG.h"

using namespace std;

using namespace griffin;
using namespace smeft_test;
using griffin::Generation;

namespace {
enum class Evaluation { Public, ReferenceSMNNLO, ReferenceSMaas };

template<class T> void initialize(T& input)
{
  input.set(InputPar::al,1.0/137.03599976);
  input.set(InputPar::MZ,91.1876);
  input.set(InputPar::MW,80.377);
  input.set(InputPar::GamZ,2.4952);
  input.set(InputPar::GamW,2.085);
  input.set(InputPar::MH,125.1);
  input.set(InputPar::MT,172.5);
  input.set(InputPar::MB,2.87);
  input.set(InputPar::MC,0.652);
  input.set(InputPar::MS,0.0);
  input.set(InputPar::MU,0.0);
  input.set(InputPar::MD,0.0);
  input.set(InputPar::ML,1.777);
  input.set(InputPar::MM,0.0);
  input.set(InputPar::ME,0.0);
  input.set(InputPar::Delal,0.059);
  input.set(InputPar::als,0.1179);
  input.set(InputPar::Gmu,1.166379e-5);
}

vector<string> split(const string& line)
{
  stringstream stream(line);
  string field;
  vector<string> fields;
  while(getline(stream,field,',')) fields.push_back(field);
  return fields;
}

void emitArray(const Amplitudes& values)
{
  cout << '[';
  for(unsigned k=0;k<values.size();++k)
  {
    if(k) cout << ',';
    cout << '[' << real(values[k]) << ',' << imag(values[k]) << ']';
  }
  cout << ']';
}

template<class Input>
void evaluate(const vector<string>& row, const inval& input,
              Evaluation evaluation)
{
  if(row.size()!=19) throw invalid_argument("expected 19 CSV columns");
  if(row[0].find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-.")
      !=string::npos) throw invalid_argument("unsafe fixture id");
  const Generation one=Generation::first, two=Generation::second;
  SMEFTInput eft;
  eft.setLambdaGeV(stod(row[4]));
  eft.set(SMEFTPar::CphiD, stod(row[5]));
  eft.set(SMEFTPar::CphiWB, stod(row[6]));
  eft.set(Wilson2::Cphil1, one,one,stod(row[7]));
  eft.set(Wilson2::Cphil1, two,two,stod(row[8]));
  eft.set(Wilson2::Cphil3, one,one,stod(row[9]));
  eft.set(Wilson2::Cphil3, two,two,stod(row[10]));
  eft.set(Wilson2::Cphie, one,one,stod(row[11]));
  eft.set(Wilson2::Cphie, two,two,stod(row[12]));
  eft.set(Wilson4::Cll, one,one,two,two,stod(row[13]));
  eft.set(Wilson4::Cll, one,two,two,one,stod(row[14]));
  eft.set(Wilson4::Cee, one,one,two,two,stod(row[15]));
  eft.set(Wilson4::Cle, one,one,two,two,stod(row[16]));
  eft.set(Wilson4::Cle, two,two,one,one,stod(row[17]));
  SMEFTInput prediction=Input(SMEFTInput(input,eft));
  const double solvedMW=prediction.get(InputPar::MWc);
  if(is_base_of<SMEFTvalGmu,Input>::value)
  {
    checkGmuEquation(prediction,"current Gmu point violates the mass equation");
    // Freeze the archived scattering point; check the current solver mass
    // separately so its changed seed does not weaken observable tolerances.
    const double mass=stod(row[18]);
    const double width=gmuPoleWidth(prediction,mass);
    const double conversion=sqrt(1.0+sqr(width/mass));
    prediction.set(InputPar::MWc,mass);
    prediction.set(InputPar::GamWc,width);
    prediction.set(InputPar::MW,mass*conversion);
    prediction.set(InputPar::GamW,width*conversion);
    checkGmuEquation(prediction,"archived Gmu point violates the mass equation");
  }
  SMEFTInput zero=eft;
  zero.clearWilsonCoefficients();
  const SMEFTInput smPrediction(input,zero); // Historical SMvalGmu baseline.
  const double energy=stod(row[2]);
  const Kinematics point(Fermion::ELE,Fermion::MUO,
      energy*energy,stod(row[3]),0.38937966e9);
  const inval& resolved=prediction.smInput();
  Amplitudes fullAmplitude,contactAmplitude;
  double fullSigma,smSigma;
  if(evaluation==Evaluation::Public)
  {
    fullSigma=crossSection(prediction,point);
    smSigma=crossSection(smPrediction,point);
    fullAmplitude=amplitudes(prediction,point);
    contactAmplitude=contacts(prediction,point);
  }
  else
  {
    const auto content=evaluation==Evaluation::ReferenceSMNNLO
        ? regression_reference::ScatteringContent::ArchivedSMNNLO
        : regression_reference::ScatteringContent::ExtendedSMaas;
    fullAmplitude=regression_reference::amplitudes(point,resolved,eft,content);
    const auto smAmplitude=regression_reference::amplitudes(
        point,smPrediction.smInput(),zero,content);
    fullSigma=regression_reference::crossSection(point,fullAmplitude);
    smSigma=regression_reference::crossSection(point,smAmplitude);
    contactAmplitude=regression_reference::contacts(point,eft);
  }
  cout << "{\"id\":\"" << row[0] << "\",\"sigma_pb\":" << fullSigma
            << ",\"sm_baseline_pb\":" << smSigma
            << ",\"delta_sigma_pb\":" << fullSigma-smSigma
            << ",\"solved_MW_pole_GeV\":" << solvedMW
            << ",\"MW_pole_GeV\":" << resolved.get(InputPar::MWc)
            << ",\"MZ_pole_GeV\":" << resolved.get(InputPar::MZc)
            << ",\"MW_running_GeV\":" << resolved.get(InputPar::MW)
            << ",\"GW_pole_GeV\":" << resolved.get(InputPar::GamWc)
            << ",\"GW_running_GeV\":" << resolved.get(InputPar::GamW);
  const PoleQuantity observables[]={PoleQuantity::FA,PoleQuantity::SW,
                                      PoleQuantity::FV};
  const char* names[]={"FA","SW","FV"};
  for(unsigned k=0;k<3;++k)
    for(unsigned f=0;f<2;++f)
    {
      const Fermion flavor=f==0?Fermion::ELE:Fermion::MUO;
      const Cplx value=evaluation==Evaluation::Public
          ? observable(observables[k],flavor,prediction)
          : regression_reference::observable(observables[k],flavor,resolved,eft);
      cout << ",\"" << names[k] << (f==0?"_e":"_mu") << "\":" << real(value);
    }
  cout << ",\"amplitudes\":";
  emitArray(fullAmplitude);
  cout << ",\"contact_amplitudes\":";
  emitArray(contactAmplitude);
  cout << "}\n";
}
} // namespace

int main(int argc,char** argv)
{
  try {
    Evaluation evaluation=Evaluation::Public;
    if(argc==2 && string(argv[1])=="--reference-smnnlo")
      evaluation=Evaluation::ReferenceSMNNLO;
    else if(argc==2 && string(argv[1])=="--reference-aas")
      evaluation=Evaluation::ReferenceSMaas;
    else if(argc!=1)
      throw invalid_argument("usage: native_fixture_runner [--reference-smnnlo|--reference-aas]");
    SMval alpha; initialize(alpha);
    SMvalGmu gmu; initialize(gmu);
    cout << setprecision(17);
    string line;
    const string header="id,scheme,energy_GeV,cos_theta,Lambda_GeV,CphiD,CphiWB,Cphil1_11,Cphil1_22,Cphil3_11,Cphil3_22,Cphie_11,Cphie_22,Cll1122,Cll1221,Cee1122,Cle1122,Cle2211,archived_MW_pole_GeV";
    if(!getline(cin,line) || line!=header)
      throw invalid_argument("unexpected fixture CSV header");
    while(getline(cin,line)) {
      if(line.empty()) continue;
      const auto row=split(line);
      if(row.size()!=19) throw invalid_argument("wrong fixture column count");
      if(row[1]=="alpha") evaluate<SMEFTval>(row,alpha,evaluation);
      else if(row[1]=="gmu") evaluate<SMEFTvalGmu>(row,gmu,evaluation);
      else throw invalid_argument("unknown fixture input scheme");
    }
    return 0;
  } catch(const exception& error) {
    cerr << "native fixture runner: " << error.what() << '\n';
    return 1;
  }
}
