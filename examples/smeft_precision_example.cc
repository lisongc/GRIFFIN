/*
  Compare explicit SM class selections in the same SMEFT workflow:
  resolved input -> FA/SW objects -> matrix element -> cross section.
  Each row chooses its Delta-r, form-factor and matrix-element classes.
*/

#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <griffin/SMEFT.h>
#include <griffin/core/tools.h>

using namespace std;
using namespace griffin;

const double energyGeV = 90.0;
const double cosine = 0.5;
const double toPicobarns = 0.38937966e9;

static void setCommonInputs(inval& input)
{
  input.set(InputPar::al,1.0/137.03599976);
  input.set(InputPar::MZ,91.1876);
  input.set(InputPar::GamZ,2.4952);
  input.set(InputPar::MH,125.1);
  input.set(InputPar::MT,172.5);
  input.set(InputPar::MB,2.87);
  input.set(InputPar::MC,0.652);
  input.set(InputPar::ML,1.777);
  input.set(InputPar::ME,0.0);
  input.set(InputPar::MM,0.0);
  input.set(InputPar::MU,0.0);
  input.set(InputPar::MD,0.0);
  input.set(InputPar::MS,0.0);
  input.set(InputPar::als,0.1179);
  input.set(InputPar::Delal,0.059);
  input.set(InputPar::Gmu,1.166379e-5);
}

template<typename SMFA, typename SMSW, typename SMMatrix>
static void printResolved(const char* label, const SMEFTInput& point)
{
  // Keep the input and four form factors alive while the matrix and cross
  // section borrow them. SMEFTval already supplies the converted alpha point.
  const FA_smeft<SMFA> fai(Fermion::ELE,point), faf(Fermion::MUO,point);
  const SW_smeft<SMSW> swi(Fermion::ELE,point), swf(Fermion::MUO,point);
  matsmeft<SMMatrix> matrix(Fermion::ELE,Fermion::MUO,
      Current::VEC,Current::VEC,fai,faf,swi,swf,
      energyGeV*energyGeV,cosine,point);
  const DifferentialCrossSection<decltype(matrix)> crossSection(matrix,toPicobarns);
  cout << left << setw(37) << label << right
            << setw(18) << point.get(InputPar::MWc)
            << setw(18) << real(fai.result())
            << setw(18) << real(swi.result())
            << setw(20) << crossSection.result() << '\n';
}

template<typename SMDeltaR, typename SMFA, typename SMSW, typename SMMatrix>
static void printSelection(const char* label, const SMEFTval& input)
{
  // Supplied MW stays fixed for every precision choice.
  printResolved<SMFA,SMSW,SMMatrix>(label,input);
}

template<typename SMDeltaR, typename SMFA, typename SMSW, typename SMMatrix>
static void printSelection(const char* label, const SMEFTvalGmu& input)
{
  // Each Gmu row resolves MW with its selected SM Delta-r evaluator.
  const InputPoint<SMDeltaR> point(input);
  printResolved<SMFA,SMSW,SMMatrix>(label,point);
}

template<typename Input>
static void printScheme(const char* name, const Input& input)
{
  cout << '\n' << name << '\n'
            << left << setw(37) << "SM selection" << right
            << setw(18) << "pole MW [GeV]" << setw(18) << "electron FA"
            << setw(18) << "electron SW" << setw(20) << "dsigma/dcos [pb]" << '\n';

  printSelection<dr_SMLO,FA_SMLO,SW_SMLO,matel>("LO",input);
  // mat_SMNLO is an alias of matel: NLO form factors improve the pole inputs,
  // while this matrix retains its tree-level regular background.
  printSelection<dr_SMNLO,FA_SMNLO,SW_SMNLO,mat_SMNLO>(
      "NLO pole / tree background",input);
  printSelection<dr_SMNNLO,FA_SMNNLO,SW_SMNNLO,mat_SMNNLO>(
      "NNLO+ pole / NLO background (default)",input);
  printSelection<dr_SMNNLO,FA_SMNNLO,SW_SMNNLO,mat_SMaas>(
      "NNLO+ + selected mixed",input);
}

int main()
{
  try
  {
    SMEFTval alphaInputs; // supplied MW, with automatic running-to-pole conversion
    setCommonInputs(alphaInputs);
    alphaInputs.set(InputPar::MW,80.377);
    alphaInputs.set(InputPar::GamW,2.085);

    SMEFTvalGmu gmuInputs; // same inval interface, with a derived SMEFT MW
    setCommonInputs(gmuInputs);
    for(SMEFTInput* input : {static_cast<SMEFTInput*>(&alphaInputs),
                             static_cast<SMEFTInput*>(&gmuInputs)})
    {
      input->setLambdaGeV(1000.0);
      input->set(SMEFTPar::CphiWB,0.01); // dimensionless; C/Lambda^2 = 0.01 TeV^-2
    }

    cout << setprecision(12)
              << "e+e- -> mu+mu-, sqrt(s) = " << energyGeV
              << " GeV, cos(theta) = " << cosine << '\n'
              << "CphiWB = 0.01, Lambda = 1000 GeV; all other coefficients zero.\n"
              << "NNLO+ denotes the selected higher-order SM pole inputs; "
                 "it is not uniform NNLO off-pole accuracy.\n"
              << "In Gmu, each row also selects Delta r for its finite MW solution; "
                 "alpha keeps the supplied MW.\n";
    printScheme("{alpha, MW, MZ}",alphaInputs);
    printScheme("{Gmu, alpha, MZ}",gmuInputs);
    return 0;
  }
  catch(const exception& error)
  {
    cerr << error.what() << '\n';
    return 1;
  }
}
