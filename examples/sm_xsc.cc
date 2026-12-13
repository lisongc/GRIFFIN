// Unpolarized SM scattering with the highest available corrections per channel.
#include <array>
#include <iomanip>
#include <iostream>

#include <sm/SMval.h>
#include <sm/EWPOZ2.h>
#include <sm/xscnnlo2.h>
#include <core/tools.h>

using namespace std;
using namespace griffin;

int main()
{
  SMval myinput;
  myinput.set(al, 1/137.03599976);
  myinput.set(als, 0.1179);
  myinput.set(Delal, 0.059);
  myinput.set(MZ, 91.1876);
  myinput.set(MW, 80.377);
  myinput.set(GamZ, 2.4952);
  myinput.set(GamW, 2.085);
  myinput.set(MH, 125.1);
  myinput.set(MT, 172.5);
  myinput.set(MB, 2.87);
  // NNLO2 needs positive loop masses even for massless external kinematics.
  myinput.set(MC, 1.27);
  myinput.set(MS, 0.342);
  myinput.set(MU, 0.246);
  myinput.set(MD, 0.246);
  myinput.set(ML, 1.777);
  myinput.set(MM, 0.1057);
  myinput.set(ME, 0.000511);

  const double energy = 120.0, s = energy*energy, cost = 0.2;
  const double toPB = 0.38937966e9;
  const FA_SMNNLO fae(ELE,myinput), fam(MUO,myinput), fau(UQU,myinput);
  const SW_SMNNLO swe(ELE,myinput), swm(MUO,myinput), swu(UQU,myinput);

  // NNLO2 includes the mixed and selected two-loop off-peak contributions.
  // Bhabha uses mat_SMNNLO, which includes both s- and t-channel exchange.
  mat_SMNNLO2 muons(ELE,MUO,VEC,VEC,fae,fam,swe,swm,s,cost,myinput);
  mat_SMNNLO bhabha(ELE,ELE,VEC,VEC,fae,fae,swe,swe,s,cost,myinput);
  mat_SMNNLO2 drellYan(UQU,MUO,VEC,VEC,fau,fam,swu,swm,s,cost,myinput);

  matel* processes[] = {&muons, &bhabha, &drellYan};
  const char* names[] = {"e+e- -> mu+mu-  (mat_SMNNLO2)",
                         "e+e- -> e+e-    (mat_SMNNLO)",
                         "u ubar -> mu+mu- (mat_SMNNLO2, partonic)"};
  const Current in[]  = {VEC, AXV, VEC, AXV, SCA, PSC};
  const Current out[] = {VEC, VEC, AXV, AXV, SCA, PSC};
  const char* currents[] = {"VV", "AV", "VA", "AA", "SS", "PP"};

  cout << "SM at sqrt(s) = " << energy << " GeV, cos(theta) = " << cost
       << "\nMatrix elements in GeV^-2 (real, imaginary)\n" << scientific << setprecision(9);
  for(int p = 0; p < 3; ++p)
  {
    matel& M = *processes[p];
    const Fermion ini = M.initialFermion(), fin = M.finalFermion();
    cout << '\n' << names[p] << '\n';

    // Only Bhabha needs SS and PP. Leave both entries zero for annihilation.
    array<Cplx,6> amplitudes = {};
    for(int k = 0; k < (ini == fin ? 6 : 4); ++k)
    {
      M.setform(in[k],out[k]);
      amplitudes[k] = M.result();
      cout << "  " << currents[k] << " = " << amplitudes[k] << '\n';
    }
    const double xsec = differentialCrossSectionFromAmplitudes(amplitudes,ini,fin,s,cost,toPB);
    cout << "  d sigma / d cos(theta) = " << xsec << " pb\n";
  }
  return 0;
}
