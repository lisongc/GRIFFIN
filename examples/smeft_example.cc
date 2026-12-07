/*
  File: smeft_example.cc
  Purpose: Demonstrate public SMEFT form factors, matrix elements and the
           separate cross-section object using the familiar result() interface.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-16
*/

// Default template choices: NNLO+ SM form factors and Delta r, mat_SMNNLO
// residue/background, and the existing finite SMEFT prescription.
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <griffin/SMEFT.h>

using namespace std;

int main()
{
  using namespace griffin;
  try {
    SMEFTvalGmu inputs;
    inputs.set(InputPar::al,1.0/137.03599976);
    inputs.set(InputPar::MZ,91.1876);
    inputs.set(InputPar::GamZ,2.4952);
    inputs.set(InputPar::MH,125.1);
    inputs.set(InputPar::MT,172.5);
    inputs.set(InputPar::MB,2.87);
    inputs.set(InputPar::MC,0.652);
    inputs.set(InputPar::ML,1.777);
    inputs.set(InputPar::ME,0.0);
    inputs.set(InputPar::MM,0.0);
    inputs.set(InputPar::MU,0.0);
    inputs.set(InputPar::MD,0.0);
    inputs.set(InputPar::MS,0.0);
    inputs.set(InputPar::als,0.1179);
    inputs.set(InputPar::Delal,0.059);
    inputs.set(InputPar::Gmu,1.166379e-5);

    // The same inval-derived object owns SM parameters, Lambda and Wilson
    // coefficients. Its compute() hook updates MW after each input change.
    inputs.setLambdaGeV(1000.0);
    inputs.set(SMEFTPar::CphiWB,0.01); // dimensionless; C/Lambda^2 = 0.01 TeV^-2
    const Fermion initialFermion = Fermion::ELE;
    const Fermion finalFermion = Fermion::MUO;
    const double toPicobarns = 0.38937966e9; // convert GeV^-2 to pb
    // The input point and form factors must outlive the objects borrowing them.
    const FA_smeft<FA_SMNNLO> fai(initialFermion,inputs), faf(finalFermion,inputs);
    const SW_smeft<SW_SMNNLO> swi(initialFermion,inputs), swf(finalFermion,inputs);
    matsmeft<> matrix(initialFermion,finalFermion,
        Current::VEC,Current::VEC,fai,faf,swi,swf,90.0*90.0,0.5,inputs);
    DifferentialCrossSection<matsmeft<>> sigma(matrix,toPicobarns);
    cout << setprecision(15)
      << "Finite Gmu pole MW [GeV]: "
      << inputs.get(InputPar::MWc) << '\n'
      << "Electron FA: " << fai.result() << '\n'
      << "Electron sin^2(theta_eff): " << swi.result() << '\n'
      << "M_VV [GeV^-2]: " << matrix.result() << '\n'
      << "Full SMEFT d sigma/d cos(theta) [pb]: " << sigma.result() << '\n';

    // Each object has its own kinematics. sigma stores a matrix copy, so a
    // subsequent matrix.setkinvar() does not change sigma's energy or angle.
    sigma.setkinvar(95.0*95.0,0.5);
    cout << "At sqrt(s)=95 GeV, d sigma/d cos(theta) [pb]: "
              << sigma.result() << '\n';
    return 0;
  } catch(const exception& error) {
    cerr << error.what() << '\n';
    return 1;
  }
}
