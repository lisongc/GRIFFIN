// Enter the same four-lepton interaction using two Wilson coefficient conventions.
#include <iomanip>
#include <iostream>

#include <SMEFT.h>

using namespace std;
using namespace griffin;

int main()
{
  SMEFTInput independent, tensor;
  independent.setLambdaGeV(1000.);
  tensor.setLambdaGeV(1000.);

  // A. Supply one total per operator. The two Cll contractions are independent.
  independent.setIndependent(Cll, 1,1,2,2,  0.020);  // direct
  independent.setIndependent(Cll, 1,2,2,1, -0.008);  // exchanged
  independent.setIndependent(Cee, 1,1,2,2,  0.040);

  // B. Supply the individual entries of the redundant flavor tensor.
  // Cll has two equivalent orderings for each contraction.
  tensor.set(Cll, 1,1,2,2,  0.010);
  tensor.set(Cll, 2,2,1,1,  0.010);
  tensor.set(Cll, 1,2,2,1, -0.004);
  tensor.set(Cll, 2,1,1,2, -0.004);

  // For Cee the Fierz identity relates all four orderings.
  tensor.set(Cee, 1,1,2,2, 0.010);
  tensor.set(Cee, 2,2,1,1, 0.010);
  tensor.set(Cee, 1,2,2,1, 0.010);
  tensor.set(Cee, 2,1,1,2, 0.010);

  cout << "Four-lepton inputs at Lambda = " << independent.lambdaGeV() << " GeV\n"
       << "Generation 1 = electron, generation 2 = muon\n\n"
       << "A. setIndependent() takes one total per operator.\n"
       << "B. set() takes one entry of the redundant flavor tensor at a time.\n\n"
       << left << setw(35) << "Readback" << right << setw(20) << "A. setIndependent()"
       << setw(15) << "B. set()" << '\n' << fixed << setprecision(3);

  // Both methods above produce the same stored entries, so exact equality
  // is expected for every row of this example.
  bool match = true;
  const auto row = [&](const char* label, double a, double b) {
    cout << left << setw(35) << label << right << setw(20) << a << setw(15) << b;
    if(a != b)
    {
      match = false;
      cout << "  mismatch";
    }
    cout << '\n';
  };

  cout << "\nget() reads one stored entry\n";
  row("  Cll[1122]", independent.get(Cll,1,1,2,2), tensor.get(Cll,1,1,2,2));
  row("  Cll[2211]", independent.get(Cll,2,2,1,1), tensor.get(Cll,2,2,1,1));
  row("  Cll[1221]", independent.get(Cll,1,2,2,1), tensor.get(Cll,1,2,2,1));
  row("  Cll[2112]", independent.get(Cll,2,1,1,2), tensor.get(Cll,2,1,1,2));
  row("  Cee[1122]", independent.get(Cee,1,1,2,2), tensor.get(Cee,1,1,2,2));
  row("  Cee[2211]", independent.get(Cee,2,2,1,1), tensor.get(Cee,2,2,1,1));
  row("  Cee[1221]", independent.get(Cee,1,2,2,1), tensor.get(Cee,1,2,2,1));
  row("  Cee[2112]", independent.get(Cee,2,1,1,2), tensor.get(Cee,2,1,1,2));

  cout << "\ngetIndependent() sums equivalent entries\n";
  row("  Cll direct     (1122 + 2211)",
      independent.getIndependent(Cll,1,1,2,2), tensor.getIndependent(Cll,1,1,2,2));
  row("  Cll exchanged  (1221 + 2112)",
      independent.getIndependent(Cll,1,2,2,1), tensor.getIndependent(Cll,1,2,2,1));
  row("  Cee (1122 + 2211 + 1221 + 2112)",
      independent.getIndependent(Cee,1,1,2,2), tensor.getIndependent(Cee,1,1,2,2));

  cout << "\nVV contact amplitudes in GeV^-2\n" << scientific;
  row("  e+e- -> mu+mu-",
      real(coeff4f(ELE,MUO,VEC,VEC,independent)), real(coeff4f(ELE,MUO,VEC,VEC,tensor)));
  row("  e+e- -> nu_mu anti-nu_mu",
      real(coeff4f(ELE,NUM,VEC,VEC,independent)), real(coeff4f(ELE,NUM,VEC,VEC,tensor)));
  cout << "Both Cll contractions enter the muon pair. Only direct Cll enters\n"
       << "the neutrino pair for these inputs.\n";

  if(!match) return 1;
  cout << "\nBoth input methods give the same entries, totals and amplitudes.\n";
  return 0;
}
