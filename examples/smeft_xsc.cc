// Vary the SM precision while keeping the tree-level SMEFT corrections fixed.
#include <array>
#include <iomanip>
#include <iostream>

#include <SMEFT.h>

using namespace std;
using namespace griffin;

int main()
{
  SMEFTval myinput;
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
  // Positive charged-fermion masses for the NNLO2 loop functions.
  myinput.set(MC, 1.27);
  myinput.set(MS, 0.342);
  myinput.set(MU, 0.246);
  myinput.set(MD, 0.246);
  myinput.set(ML, 1.777);
  myinput.set(MM, 0.1057);
  myinput.set(ME, 0.000511);
  myinput.setLambdaGeV(1000.0);

  // Use the same four coefficients for every process. The value comes last.
  // For Clq1 and Clq3 the lepton indices come first, even for quark beams.
  SMEFTval eft(myinput);
  eft.set(Clq1,  1,1, 3,3, 0.01);  // electron and bottom currents
  eft.set(Cle,   1,1, 1,1, 0.02);  // four-electron contact
  eft.set(Cphie, 1,1,      0.01);  // Z-electron coupling in both e+e- processes
  eft.set(Clq3,  2,2, 1,1, 0.01);  // muon and up-quark currents

  // First evaluate the SM (all Wilson coefficients zero), then the SMEFT.
  const SMEFTval* points[] = {&myinput, &eft};
  const double energy = 120.0, s = energy*energy, cost = 0.2;
  const double toPB = 0.38937966e9;
  const Fermion initial[] = {ELE, ELE, UQU};
  const Fermion final[]   = {BQU, ELE, MUO};
  const Current in[]  = {VEC, AXV, VEC, AXV, SCA, PSC};
  const Current out[] = {VEC, VEC, AXV, AXV, SCA, PSC};
  const char* currents[] = {"VV", "AV", "VA", "AA", "SS", "PP"};
  const char* orders[] = {"LO", "NLO pole / tree background", "mat_SMNNLO",
                          "mat_SMaas", "mat_SMNNLO2"};

  cout << "sqrt(s) = " << energy << " GeV, cos(theta) = " << cost
       << ", Lambda = " << eft.lambdaGeV() << " GeV\n"
       << "Clq1[1133] = " << eft.get(Clq1,1,1,3,3)
       << "    Cle[1111] = " << eft.get(Cle,1,1,1,1)
       << "    Cphie[11] = " << eft.get(Cphie,1,1)
       << "    Clq3[2211] = " << eft.get(Clq3,2,2,1,1) << '\n'
       << "SMEFT amplitudes in GeV^-2 (real, imaginary)\n"
       << "d sigma / d cos(theta) in pb\n" << scientific << setprecision(9);

  for(int p = 0; p < 3; ++p)
  {
    const Fermion ini = initial[p], fin = final[p];
    int nOrders;
    if(fin == BQU)
    {
      cout << "\ne+e- -> b bbar\n";
      nOrders = 4;  // NNLO2 excludes bottom quarks.
    }
    else if(fin == ELE)
    {
      cout << "\ne+e- -> e+e-\n";
      nOrders = 3;  // Bhabha stops at mat_SMNNLO and needs all six currents.
    }
    else
    {
      cout << "\nu ubar -> mu+mu- (partonic)\n";
      nOrders = 5;
    }

    const int nCurrents = (ini == fin ? 6 : 4);
    double rates[2][5] = {};
    for(int model = 0; model < 2; ++model)
    {
      const SMEFTval& point = *points[model];
      const FA_smeft<FA_SMLO>   ai0(ini,point), af0(fin,point);
      const SW_smeft<SW_SMLO>   wi0(ini,point), wf0(fin,point);
      const FA_smeft<FA_SMNLO>  ai1(ini,point), af1(fin,point);
      const SW_smeft<SW_SMNLO>  wi1(ini,point), wf1(fin,point);
      const FA_smeft<FA_SMNNLO> ai2(ini,point), af2(fin,point);
      const SW_smeft<SW_SMNNLO> wi2(ini,point), wf2(fin,point);

      // result() includes the contact and, for Bhabha, the crossed Z shift.
      array<Cplx,6> amplitudes[5] = {};
      for(int k = 0; k < nCurrents; ++k)
      {
        const Current a = in[k], b = out[k];
        amplitudes[0][k] = matsmeft<matel>(ini,fin,a,b,ai0,af0,wi0,wf0,s,cost,point).result();
        amplitudes[1][k] = matsmeft<mat_SMNLO>(ini,fin,a,b,ai1,af1,wi1,wf1,s,cost,point).result();
        amplitudes[2][k] = matsmeft<mat_SMNNLO>(ini,fin,a,b,ai2,af2,wi2,wf2,s,cost,point).result();
        if(nOrders >= 4)
          amplitudes[3][k] = matsmeft<mat_SMaas>(ini,fin,a,b,ai2,af2,wi2,wf2,s,cost,point).result();
        if(nOrders == 5)
          amplitudes[4][k] = matsmeft<mat_SMNNLO2>(ini,fin,a,b,ai2,af2,wi2,wf2,s,cost,point).result();
      }

      for(int j = 0; j < nOrders; ++j)
      {
        rates[model][j] = differentialCrossSectionFromAmplitudes(amplitudes[j],ini,fin,s,cost,toPB);
        if(model == 1)
        {
          cout << orders[j] << '\n';
          for(int k = 0; k < nCurrents; ++k)
            cout << "  " << currents[k] << " = " << amplitudes[j][k] << '\n';
        }
      }
    }

    cout << left << setw(31) << "SM selection" << setw(20) << "SM [pb]" << "SMEFT [pb]\n";
    for(int j = 0; j < nOrders; ++j)
      cout << setw(31) << orders[j] << setw(20) << rates[0][j] << rates[1][j] << '\n';
  }
  return 0;
}
