// Compare SM precision choices in e+e- -> mu+mu- reduced SMEFT amplitudes.
// The input point is fixed; each row explicitly selects its FA, SW and matrix.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <griffin/sm/SMval.h>
#include <griffin/smeft/EWPO_smeft.h>
#include <griffin/smeft/xsc_smeft.h>

namespace {
using namespace griffin;
using Amplitudes = std::array<Cplx,4>;

const double energyGeV = 120.0;
const double cosine = 0.2;
const Current initialCurrents[] = {
  Current::vector,Current::axial,Current::vector,Current::axial
};
const Current finalCurrents[] = {
  Current::vector,Current::vector,Current::axial,Current::axial
};
const char* channels[] = {"VV","AV","VA","AA"};

void checkClose(Cplx actual, Cplx expected, const char* message)
{
  if(!std::isfinite(real(actual)) || !std::isfinite(imag(actual))
      || !std::isfinite(real(expected)) || !std::isfinite(imag(expected))
      || std::abs(actual-expected)
          > 2e-15+3e-12*std::max(std::abs(actual),std::abs(expected)))
    throw std::runtime_error(message);
}

template<class SMFA, class SMSW, class SMMatrix>
Amplitudes printSelection(const char* label, const SMEFTInput& point)
{
  const FA_smeft<SMFA> fai(Fermion::ELE,point),faf(Fermion::MUO,point);
  const SW_smeft<SMSW> swi(Fermion::ELE,point),swf(Fermion::MUO,point);
  matsmeft<SMMatrix> matrix(Fermion::ELE,Fermion::MUO,
      Current::vector,Current::vector,fai,faf,swi,swf,
      energyGeV*energyGeV,cosine,point);

  // Check the selected SM formula using the same shifted pole inputs.
  SMMatrix smPart(Fermion::ELE,Fermion::MUO,
      Current::vector,Current::vector,fai,faf,swi,swf,
      energyGeV*energyGeV,cosine,point);
  Amplitudes amplitudes;
  for(unsigned k=0;k<amplitudes.size();++k)
  {
    matrix.setform(initialCurrents[k],finalCurrents[k]);
    smPart.setform(initialCurrents[k],finalCurrents[k]);
    amplitudes[k]=matrix.result();
    const Cplx contact=fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
        initialCurrents[k],finalCurrents[k],point);
    checkClose(amplitudes[k],smPart.result()+contact,
               "matrix must equal the selected SM result plus one contact");
    std::cout << std::left << std::setw(34) << label << std::setw(9) << channels[k]
              << std::right << std::setw(23) << real(amplitudes[k])
              << std::setw(23) << imag(amplitudes[k]) << '\n';
  }
  return amplitudes;
}
} // namespace

int main()
{
  try
  {
    using namespace griffin;

    // 1. Supply one direct-MW input point for every precision choice.
    SMval sm;
    sm.set(InputPar::al,1.0/137.03599976);
    sm.set(InputPar::MW,80.377);
    sm.set(InputPar::MZ,91.1876);
    sm.set(InputPar::GamW,2.085);
    sm.set(InputPar::GamZ,2.4952);
    sm.set(InputPar::MH,125.1);
    sm.set(InputPar::MT,172.5);
    sm.set(InputPar::MB,2.87);
    sm.set(InputPar::MC,1.27);
    sm.set(InputPar::ML,1.777);
    // NNLO2 loop functions require positive charged-fermion masses even
    // though the external scattering kinematics are massless.
    sm.set(InputPar::ME,0.000511);
    sm.set(InputPar::MM,0.1057);
    sm.set(InputPar::MU,0.246);
    sm.set(InputPar::MD,0.246);
    sm.set(InputPar::MS,0.342);
    sm.set(InputPar::als,0.1179);
    sm.set(InputPar::Delal,0.059);
    SMEFTInput point(sm);
    point.setLambdaGeV(1000.0);
    point.setCphiWB(0.01);
    point.setCll(Generation::first,Generation::first,
                 Generation::second,Generation::second,0.01);

    std::cout << "e+e- -> mu+mu-, sqrt(s) = " << energyGeV
              << " GeV, cos(theta) = " << cosine << '\n'
              << "CphiWB = Cll[1122] = 0.01, Lambda = 1000 GeV.\n"
              << "Reduced amplitudes in GeV^-2; the first current labels the initial state.\n"
              << "NLO uses mat_SMNLO (= matel) with NLO FA/SW and a tree background.\n"
              << "NNLO uses NNLO+ FA/SW and an NLO background. SMaas and NNLO2 add\n"
                 "selected SM terms; these are not complete loop-level SMEFT predictions.\n\n"
              << std::left << std::setw(34) << "SM selection"
              << std::setw(9) << "Channel" << std::right
              << std::setw(23) << "Re M" << std::setw(23) << "Im M" << '\n'
              << std::scientific << std::setprecision(12);

    // 2. Select both pole-input and matrix precision explicitly.
    const Amplitudes selections[] = {
      printSelection<FA_SMLO,SW_SMLO,matel>("matel: LO",point),
      printSelection<FA_SMNLO,SW_SMNLO,mat_SMNLO>("mat_SMNLO: NLO pole / tree bg",point),
      printSelection<FA_SMNNLO,SW_SMNNLO,mat_SMNNLO>("mat_SMNNLO (default)",point),
      printSelection<FA_SMNNLO,SW_SMNNLO,mat_SMaas>("mat_SMaas: selected mixed",point),
      printSelection<FA_SMNNLO,SW_SMNNLO,mat_SMNNLO2>("mat_SMNNLO2: selected off-peak",point)
    };

    // 3. Empty template arguments must reproduce the explicit NNLO selection.
    const FA_smeft<> fai(Fermion::ELE,point),faf(Fermion::MUO,point);
    const SW_smeft<> swi(Fermion::ELE,point),swf(Fermion::MUO,point);
    matsmeft<> defaultMatrix(Fermion::ELE,Fermion::MUO,
        Current::vector,Current::vector,fai,faf,swi,swf,
        energyGeV*energyGeV,cosine,point);
    for(unsigned k=0;k<4;++k)
    {
      defaultMatrix.setform(initialCurrents[k],finalCurrents[k]);
      checkClose(defaultMatrix.result(),selections[2][k],
                 "default matrix selection differs from explicit mat_SMNNLO");
    }

    // Each successive precision choice changes at least one channel here.
    for(unsigned row=1;row<5;++row)
    {
      double largestDifference=0.0;
      for(unsigned k=0;k<4;++k)
        largestDifference=std::max(largestDifference,
            std::abs(selections[row][k]-selections[row-1][k]));
      if(largestDifference<=1e-15)
        throw std::runtime_error("precision selections unexpectedly give identical amplitudes");
    }
    std::cout << "\nMatrix precision comparisons: PASS\n";
    return 0;
  }
  catch(const std::exception& error)
  {
    std::cerr << "Matrix precision comparisons: FAIL: " << error.what() << '\n';
    return 1;
  }
}
