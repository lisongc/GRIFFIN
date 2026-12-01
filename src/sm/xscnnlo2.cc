/*-----------------------------------------------------------------------------
xscnnlo2.cc
Ayres Freitas (afreitas@pitt.edu)
last revision: 23 Nov 2026
-------------------------------------------------------------------------------
matrix element class needed for description of cross-section at O(Nf^2 al^2)
and O(Nf al^2) precision away from Z pole
-----------------------------------------------------------------------------*/

#include "griffin/sm/xscnnlo2.h"
#include "griffin/sm/ff0.h"
#include "griffin/sm/ff.h"
#include "griffin/numerics/oneloop.h"
#include "griffin/numerics/linex.h"

#include <stdexcept>

namespace griffin {

namespace {
bool supportsFermionBosonSpecies(Fermion fermion)
{
  switch(fermion)
  {
    case Fermion::ELE: case Fermion::MUO: case Fermion::TAU:
    case Fermion::UQU: case Fermion::CQU: case Fermion::DQU: case Fermion::SQU:
      return true;
    default:
      return false;
  }
}
} // namespace



#include "expressions/aa2foffz.in"

// compoffZ2f: contributions with two closed fermion loops
// ztie2, ztjf2 correspond to the \tilde{Z} factors in the paper, whereas
// szt2 corresponds to the \tilde{\Sigma} term

Cplx mat_SMNNLO2::compoffZ2f(double sval) const
{
  double mz = ival->get(InputPar::MZc);
  double gie0 = g0(it,iff,*ival), gjf0 = g0(ot,off,*ival),
         zie0 = z0(it,iff,*ival), zjf0 = z0(ot,off,*ival);
  Cplx zie1 = Cplx(rz1fs(it,iff,sval,*ival), iz1fs(it,iff,sval,*ival)),
       zjf1 = Cplx(rz1fs(ot,off,sval,*ival), iz1fs(ot,off,sval,*ival)),
       zie1z = Cplx(rz1f(it,iff,*ival), iz1f(it,iff,*ival)),
       zjf1z = Cplx(rz1f(ot,off,*ival), iz1f(ot,off,*ival)),
       gie1 = Cplx(rg1fs(it,iff,sval,*ival), ig1fs(it,iff,sval,*ival)),
       gjf1 = Cplx(rg1fs(ot,off,sval,*ival), ig1fs(ot,off,sval,*ival)),
       sa1 = Cplx(rsg1fs(sval,*ival), isg1fs(sval,*ival)),
       ztie2 = zt2f(it,iff,sval,*ival),
       ztjf2 = zt2f(ot,off,sval,*ival),
       gie2 = g2f(it,iff,sval,*ival),
       gjf2 = g2f(ot,off,sval,*ival),
       sa2 = sg2f(sval,*ival),
       szt2 = szt2f(sval,*ival);
  Cplx mats1 = (zie0*ztjf2 + ztie2*zjf0 + zie1*zjf1 - zie1z*zjf1z
                - zie0*zjf0*szt2/(sval-mz*mz))/(sval-mz*mz)
               + (gie0*gjf2 + gie2*gjf0 - gie0*gjf0*sa2/sval
                  + (gie1-gie0*sa1/sval)*(gjf1-gjf0*sa1/sval))/sval;
  return(mats1);
}

Cplx mat_SMNNLO2::resoffZ2f(void) const
{
  if(it==ot)
    throw std::domain_error(
        "mat_SMNNLO2::resoffZ2f does not implement identical initial and final flavors");
  double mz = ival->get(InputPar::MZc);
  if(abs(1-s/(mz*mz)) < 4e-4)  // circumvent numerical instabilities near Z pole
  {
    double del = s/(mz*mz)-1;
    Cplx mats1a= compoffZ2f(mz*mz*(1-4.1e-4));
    Cplx mats1b= compoffZ2f(mz*mz*(1+4.1e-4));
    return((mats1b*(del+4.1e-4) - mats1a*(del-4.1e-4))/(2*4.1e-4));
  }
  return compoffZ2f(s);
}


#include "grids/aafboffz.grid"

// perform linear interpolation for complex quantities
Cplx linex3dc(double *axis1, int len1,
              double *axis2, int len2,
              double *axis3, int len3,
              double pnt1, double pnt2, double pnt3,
              double *datar, double *datai)
{
  return(Cplx(
    linex3d(axis1, len1, axis2, len2, axis3, len3, pnt1, pnt2, pnt3, datar),
    linex3d(axis1, len1, axis2, len2, axis3, len3, pnt1, pnt2, pnt3, datai)));
}


// compoffZfb: contributions with one closed fermion loops from self-energy and
// vertex corrections
// ztie2, ztjf2 are the combination
//  \tilde{Z}_2/Z_{Born} - 1/2 \tilde{\Sigma_{Z2}}/(s-MZ^2)
// gie2, gjf2 are the combination G_2/G_Born - 1/2 \Sigma_{\gamma 2}

Cplx mat_SMNNLO2::compoffZfb(double sval) const
{
  if(!supportsFermionBosonSpecies(it) || !supportsFermionBosonSpecies(ot))
    throw std::domain_error(
        "mat_SMNNLO2::compoffZfb does not implement neutrino, bottom-quark or unsupported fermion channels");
  double mz = ival->get(InputPar::MZc);
  double MZs = sqr(mz),
         MTs = sqr(ival->get(InputPar::MT)),
         MHs = sqr(ival->get(InputPar::MH)),
         AL2 = sqr(ival->get(InputPar::al)),
         deltaAlpha = ival->get(InputPar::Delal);
  double gie0 = g0(it,iff,*ival), gjf0 = g0(ot,off,*ival),
         zie0 = z0(it,iff,*ival), zjf0 = z0(ot,off,*ival);
  Cplx zie1f = Cplx(rz1fs(it,iff,sval,*ival), iz1fs(it,iff,sval,*ival)),
       zjf1f = Cplx(rz1fs(ot,off,sval,*ival), iz1fs(ot,off,sval,*ival)),
       zie1b = Cplx(rz1bs(it,iff,sval,*ival), iz1bs(it,iff,sval,*ival)),
       zjf1b = Cplx(rz1bs(ot,off,sval,*ival), iz1bs(ot,off,sval,*ival)),
       zie1fz = Cplx(rz1f(it,iff,*ival), iz1f(it,iff,*ival)),
       zjf1fz = Cplx(rz1f(ot,off,*ival), iz1f(ot,off,*ival)),
       zie1bz = Cplx(rz1b(it,iff,*ival), iz1b(it,iff,*ival)),
       zjf1bz = Cplx(rz1b(ot,off,*ival), iz1b(ot,off,*ival)),
       gie1f = Cplx(rg1fs(it,iff,sval,*ival), ig1fs(it,iff,sval,*ival)),
       gjf1f = Cplx(rg1fs(ot,off,sval,*ival), ig1fs(ot,off,sval,*ival)),
       gie1b = Cplx(rg1bs(it,iff,sval,*ival), ig1bs(it,iff,sval,*ival)),
       gjf1b = Cplx(rg1bs(ot,off,sval,*ival), ig1bs(ot,off,sval,*ival)),
       sa1f = Cplx(rsg1fs(sval,*ival), isg1fs(sval,*ival)),
       sa1b = Cplx(rsg1bs(sval,*ival), isg1bs(sval,*ival)),
       sz1b = Cplx(rsz1bs(sval,*ival), isz1bs(sval,*ival)),
       sz1bz = Cplx(rsz1b(*ival), isz1b(*ival)),
       szp1bz = Cplx(rsz1bp(*ival), isz1bp(*ival)),
       ztie2, ztjf2, gie2, gjf2, sa2, szt2;
  double *zdatar, *zdatai, *gdatar, *gdatai;
  switch(it) {
   case Fermion::ELE:
   case Fermion::MUO:
   case Fermion::TAU:
    if(iff==Current::vector)
    {
      zdatar = &dataraafbVZl[0][0][0];  zdatai = &dataiaafbVZl[0][0][0];
      gdatar = &dataraafbVAl[0][0][0];  gdatai = &dataiaafbVAl[0][0][0];
    }
    else
    {
      zdatar = &dataraafbAZl[0][0][0];  zdatai = &dataiaafbAZl[0][0][0];
      gdatar = &dataraafbAAl[0][0][0];  gdatai = &dataiaafbAAl[0][0][0];
    }
    break;
   case Fermion::UQU:
   case Fermion::CQU:
    if(iff==Current::vector)
    {
      zdatar = &dataraafbVZu[0][0][0];  zdatai = &dataiaafbVZu[0][0][0];
      gdatar = &dataraafbVAu[0][0][0];  gdatai = &dataiaafbVAu[0][0][0];
    }
    else
    {
      zdatar = &dataraafbAZu[0][0][0];  zdatai = &dataiaafbAZu[0][0][0];
      gdatar = &dataraafbAAu[0][0][0];  gdatai = &dataiaafbAAu[0][0][0];
    }
    break;
   case Fermion::DQU:
   case Fermion::SQU:
    if(iff==Current::vector)
    {
      zdatar = &dataraafbVZd[0][0][0];  zdatai = &dataiaafbVZd[0][0][0];
      gdatar = &dataraafbVAd[0][0][0];  gdatai = &dataiaafbVAd[0][0][0];
    }
    else
    {
      zdatar = &dataraafbAZd[0][0][0];  zdatai = &dataiaafbAZd[0][0][0];
      gdatar = &dataraafbAAd[0][0][0];  gdatai = &dataiaafbAAd[0][0][0];
    }
    break;
   default: throw std::domain_error(
        "mat_SMNNLO2::compoffZfb does not implement this initial fermion");
  }
  ztie2= linex3dc(axis1aafb, sizeof(axis1aafb)/sizeof(double),
                  axis2aafb, sizeof(axis2aafb)/sizeof(double),
                  axis3aafb, sizeof(axis3aafb)/sizeof(double),
                  sval/MZs, sqr(log10(MHs)/2), MTs/MZs, zdatar, zdatai);
  gie2 = linex3dc(axis1aafb, sizeof(axis1aafb)/sizeof(double),
                  axis2aafb, sizeof(axis2aafb)/sizeof(double),
                  axis3aafb, sizeof(axis3aafb)/sizeof(double),
                  sval/MZs, sqr(log10(MHs)/2), MTs/MZs, gdatar, gdatai);
  switch(ot) {
   case Fermion::ELE:
   case Fermion::MUO:
   case Fermion::TAU:
    if(off==Current::vector)
    {
      zdatar = &dataraafbVZl[0][0][0];  zdatai = &dataiaafbVZl[0][0][0];
      gdatar = &dataraafbVAl[0][0][0];  gdatai = &dataiaafbVAl[0][0][0];
    }
    else
    {
      zdatar = &dataraafbAZl[0][0][0];  zdatai = &dataiaafbAZl[0][0][0];
      gdatar = &dataraafbAAl[0][0][0];  gdatai = &dataiaafbAAl[0][0][0];
    }
    break;
   case Fermion::UQU:
   case Fermion::CQU:
    if(off==Current::vector)
    {
      zdatar = &dataraafbVZu[0][0][0];  zdatai = &dataiaafbVZu[0][0][0];
      gdatar = &dataraafbVAu[0][0][0];  gdatai = &dataiaafbVAu[0][0][0];
    }
    else
    {
      zdatar = &dataraafbAZu[0][0][0];  zdatai = &dataiaafbAZu[0][0][0];
      gdatar = &dataraafbAAu[0][0][0];  gdatai = &dataiaafbAAu[0][0][0];
    }
    break;
   case Fermion::DQU:
   case Fermion::SQU:
    if(off==Current::vector)
    {
      zdatar = &dataraafbVZd[0][0][0];  zdatai = &dataiaafbVZd[0][0][0];
      gdatar = &dataraafbVAd[0][0][0];  gdatai = &dataiaafbVAd[0][0][0];
    }
    else
    {
      zdatar = &dataraafbAZd[0][0][0];  zdatai = &dataiaafbAZd[0][0][0];
      gdatar = &dataraafbAAd[0][0][0];  gdatai = &dataiaafbAAd[0][0][0];
    }
    break;
   default: throw std::domain_error(
        "mat_SMNNLO2::compoffZfb does not implement this final fermion");
  }
  ztjf2= linex3dc(axis1aafb, sizeof(axis1aafb)/sizeof(double),
                  axis2aafb, sizeof(axis2aafb)/sizeof(double),
                  axis3aafb, sizeof(axis3aafb)/sizeof(double),
                  sval/MZs, sqr(log10(MHs)/2), MTs/MZs, zdatar, zdatai);
  gjf2 = linex3dc(axis1aafb, sizeof(axis1aafb)/sizeof(double),
                  axis2aafb, sizeof(axis2aafb)/sizeof(double),
                  axis3aafb, sizeof(axis3aafb)/sizeof(double),
                  sval/MZs, sqr(log10(MHs)/2), MTs/MZs, gdatar, gdatai);
  Cplx mats1 = zie0*AL2*ztjf2*zjf0 + AL2*ztie2*zie0*zjf0
                + (zie1f*zjf1b + zie1b*zjf1f
                - zie1fz*zjf1bz- zie1bz*zjf1fz)/(sval-MZs)
               + (gie0*(AL2*gjf2*g0(ot,Current::vector,*ival))
                  + (AL2*gie2*g0(it,Current::vector,*ival))*gjf0
                  + (gie1f-gie0*sa1f/sval)*(gjf1b-gjf0*sa1b/sval)
                  + (gie1b-gie0*sa1b/sval)*(gjf1f-gjf0*sa1f/sval))/sval;
// add deltalpha contribution not contained in grids:
  mats1 += deltaAlpha*((1.5*(zie0*(zjf1b-zjf1bz) + (zie1b-zie1bz)*zjf0)
                        - 2*zie0*zjf0*((sz1b-sz1bz)/(sval-MZs) - szp1bz))/
                       (sval-MZs)
                       + (gie0*gjf1b + gie1b*gjf0)/sval);
  return(mats1);
}


// perform linear interpolation *after* adding two grids with cos(theta)
// dependent weight factors
double linex3d2(double *axis1, int len1, double *axis2, int len2,
                double *axis3, int len3, double x, double y, double z,
                double *dataa, double *datab,
                double coeffa0, double coeffa1, double coeffa2,
                double coeffb0, double coeffb1, double coeffb2)
{
  double x0, x1, y0, y1, z0, z1, coeffay0, coeffay1, coeffby0, coeffby1, cost;
  int i, j, k;

  for(i = 1; i < len1-1 && x > axis1[i]; i++);
  x0 = axis1[i-1];
  x1 = axis1[i];
  for(j = 1; j < len2-1 && y > axis2[j]; j++);
  y0 = axis2[j-1];
  y1 = axis2[j];
  for(k = 1; k < len3-1 && z > axis3[k]; k++);
  z0 = axis3[k-1];
  z1 = axis3[k];

  cost = cos(y0);
  coeffay0 = (coeffa0 + coeffa1*cost + coeffa2*sqr(cost))/
                (sqr(-1 + cost)*sqr(1 + cost));
  coeffby0 = (coeffb0 + coeffb1*cost + coeffb2*sqr(cost))/
                (sqr(-1 + cost)*sqr(1 + cost));
  cost = cos(y1);
  coeffay1 = (coeffa0 + coeffa1*cost + coeffa2*sqr(cost))/
                (sqr(-1 + cost)*sqr(1 + cost));
  coeffby1 = (coeffb0 + coeffb1*cost + coeffb2*sqr(cost))/
                (sqr(-1 + cost)*sqr(1 + cost));

  return ( (x1-x)*(y1-y)*(z1-z)*(coeffay0*dataa[(i-1)*len2*len3+(j-1)*len3+(k-1)]
                                +coeffby0*datab[(i-1)*len2*len3+(j-1)*len3+(k-1)])
          +(x1-x)*(y1-y)*(z-z0)*(coeffay0*dataa[(i-1)*len2*len3+(j-1)*len3+k]
                                +coeffby0*datab[(i-1)*len2*len3+(j-1)*len3+k])
          +(x1-x)*(y-y0)*(z1-z)*(coeffay1*dataa[(i-1)*len2*len3+j*len3+(k-1)]
                                +coeffby1*datab[(i-1)*len2*len3+j*len3+(k-1)])
          +(x1-x)*(y-y0)*(z-z0)*(coeffay1*dataa[(i-1)*len2*len3+j*len3+k]
                                +coeffby1*datab[(i-1)*len2*len3+j*len3+k])
          +(x-x0)*(y1-y)*(z1-z)*(coeffay0*dataa[i*len2*len3+(j-1)*len3+(k-1)]
                                +coeffby0*datab[i*len2*len3+(j-1)*len3+(k-1)])
          +(x-x0)*(y1-y)*(z-z0)*(coeffay0*dataa[i*len2*len3+(j-1)*len3+k]
                                +coeffby0*datab[i*len2*len3+(j-1)*len3+k])
          +(x-x0)*(y-y0)*(z1-z)*(coeffay1*dataa[i*len2*len3+j*len3+(k-1)]
                                +coeffby1*datab[i*len2*len3+j*len3+(k-1)])
          +(x-x0)*(y-y0)*(z-z0)*(coeffay1*dataa[i*len2*len3+j*len3+k]
                                +coeffby1*datab[i*len2*len3+j*len3+k]) )/
         ((x1-x0)*(y1-y0)*(z1-z0));
}

// as linex3d2, but for complex numbers
Cplx linex3dc2(double *axis1, int len1,
               double *axis2, int len2,
               double *axis3, int len3,
               double pnt1, double pnt2, double pnt3,
               double *dataar, double *dataai, double *databr, double *databi,
               double coeffa0, double coeffa1, double coeffa2,
               double coeffb0, double coeffb1, double coeffb2)
{
  return(Cplx(
    linex3d2(axis1, len1, axis2, len2, axis3, len3, pnt1, pnt2, pnt3,
             dataar, databr, coeffa0, coeffa1, coeffa2,
             coeffb0, coeffb1, coeffb2),
    linex3d2(axis1, len1, axis2, len2, axis3, len3, pnt1, pnt2, pnt3,
             dataai, databi, coeffa0, coeffa1, coeffa2,
             coeffb0, coeffb1, coeffb2)));
}

// as linex3d2, but with a different normalization of the cos(theta) dependent
// factors
double linex3d3(double *axis1, int len1, double *axis2, int len2,
                double *axis3, int len3, double x, double y, double z,
                double *dataa, double *datab,
                double coeffa0, double coeffa1, double coeffa2,
                double coeffb0, double coeffb1, double coeffb2)
{
  double x0, x1, y0, y1, z0, z1, coeffay0, coeffay1, coeffby0, coeffby1, cost;
  int i, j, k;

  for(i = 1; i < len1-1 && x > axis1[i]; i++);
  x0 = axis1[i-1];
  x1 = axis1[i];
  for(j = 1; j < len2-1 && y > axis2[j]; j++);
  y0 = axis2[j-1];
  y1 = axis2[j];
  for(k = 1; k < len3-1 && z > axis3[k]; k++);
  z0 = axis3[k-1];
  z1 = axis3[k];

  cost = cos(y0);
  coeffay0 = (coeffa0 + coeffa1*cost + coeffa2*sqr(cost))/
                ((-1 + cost)*sqr(1 + cost));
  coeffby0 = (coeffb0 + coeffb1*cost + coeffb2*sqr(cost))/
                ((-1 + cost)*sqr(1 + cost));
  cost = cos(y1);
  coeffay1 = (coeffa0 + coeffa1*cost + coeffa2*sqr(cost))/
                ((-1 + cost)*sqr(1 + cost));
  coeffby1 = (coeffb0 + coeffb1*cost + coeffb2*sqr(cost))/
                ((-1 + cost)*sqr(1 + cost));

  return ( (x1-x)*(y1-y)*(z1-z)*(coeffay0*dataa[(i-1)*len2*len3+(j-1)*len3+(k-1)]
                                +coeffby0*datab[(i-1)*len2*len3+(j-1)*len3+(k-1)])
          +(x1-x)*(y1-y)*(z-z0)*(coeffay0*dataa[(i-1)*len2*len3+(j-1)*len3+k]
                                +coeffby0*datab[(i-1)*len2*len3+(j-1)*len3+k])
          +(x1-x)*(y-y0)*(z1-z)*(coeffay1*dataa[(i-1)*len2*len3+j*len3+(k-1)]
                                +coeffby1*datab[(i-1)*len2*len3+j*len3+(k-1)])
          +(x1-x)*(y-y0)*(z-z0)*(coeffay1*dataa[(i-1)*len2*len3+j*len3+k]
                                +coeffby1*datab[(i-1)*len2*len3+j*len3+k])
          +(x-x0)*(y1-y)*(z1-z)*(coeffay0*dataa[i*len2*len3+(j-1)*len3+(k-1)]
                                +coeffby0*datab[i*len2*len3+(j-1)*len3+(k-1)])
          +(x-x0)*(y1-y)*(z-z0)*(coeffay0*dataa[i*len2*len3+(j-1)*len3+k]
                                +coeffby0*datab[i*len2*len3+(j-1)*len3+k])
          +(x-x0)*(y-y0)*(z1-z)*(coeffay1*dataa[i*len2*len3+j*len3+(k-1)]
                                +coeffby1*datab[i*len2*len3+j*len3+(k-1)])
          +(x-x0)*(y-y0)*(z-z0)*(coeffay1*dataa[i*len2*len3+j*len3+k]
                                +coeffby1*datab[i*len2*len3+j*len3+k]) )/
         ((x1-x0)*(y1-y0)*(z1-z0));
}

// as linex3d3, but for complex numbers
Cplx linex3dc3(double *axis1, int len1,
               double *axis2, int len2,
               double *axis3, int len3,
               double pnt1, double pnt2, double pnt3,
               double *dataar, double *dataai, double *databr, double *databi,
               double coeffa0, double coeffa1, double coeffa2,
               double coeffb0, double coeffb1, double coeffb2)
{
  return(Cplx(
    linex3d3(axis1, len1, axis2, len2, axis3, len3, pnt1, pnt2, pnt3,
             dataar, databr, coeffa0, coeffa1, coeffa2,
             coeffb0, coeffb1, coeffb2),
    linex3d3(axis1, len1, axis2, len2, axis3, len3, pnt1, pnt2, pnt3,
             dataai, databi, coeffa0, coeffa1, coeffa2,
             coeffb0, coeffb1, coeffb2)));
}

#include "grids/aafbbox.grid"
#include "expressions/ffw1.in"
#include "expressions/aafbboxs0.in"

// compboxfb: contributions with one closed fermion loops from box diagrams
// (without photon self-energy sub-loops)

Cplx mat_SMNNLO2::compboxfb(double sval) const
{
  double MZs = sqr(ival->get(InputPar::MZc)),
         MWs = sqr(ival->get(InputPar::MWc)),
         MTs = sqr(ival->get(InputPar::MT)),
         AL = ival->get(InputPar::al);
  double SWsq = 1-MWs/MZs, CWsq = MWs/MZs;
  Cplx reszzz, reswww, resazz, resaza, reszza, resctv,
       laza0, laza1, lzza0, lzza1;

  double ziv0 = vz0(it,*ival), zia0 = az0(it,*ival),
         zov0 = vz0(ot,*ival), zoa0 = az0(ot,*ival);
  Cplx vvbzz = B1s(it,ot,Current::vector,Current::vector,s,-s/2*(1-cost),*ival,0,0,1,1,0),
       avbzz = B1s(it,ot,Current::vector,Current::axial,s,-s/2*(1-cost),*ival,0,0,1,1,0),
       vabzz = B1s(it,ot,Current::axial,Current::vector,s,-s/2*(1-cost),*ival,0,0,1,1,0),
       aabzz = B1s(it,ot,Current::axial,Current::axial,s,-s/2*(1-cost),*ival,0,0,1,1,0),
       vvbww = B1s(it,ot,Current::vector,Current::vector,s,-s/2*(1-cost),*ival,0,0,1,0,1),
       avbww = B1s(it,ot,Current::vector,Current::axial,s,-s/2*(1-cost),*ival,0,0,1,0,1),
       vabww = B1s(it,ot,Current::axial,Current::vector,s,-s/2*(1-cost),*ival,0,0,1,0,1),
       aabww = B1s(it,ot,Current::axial,Current::axial,s,-s/2*(1-cost),*ival,0,0,1,0,1),
       vvbaz = B1s(it,ot,Current::vector,Current::vector,s,-s/2*(1-cost),*ival,0,1,1,0,0)
                - bRaz1(it,ot,cost,*ival)*ziv0*zov0/(s-MZs)
                + B1s0(it,ot,Current::vector,Current::vector,s,cost,*ival),
       avbaz = B1s(it,ot,Current::vector,Current::axial,s,-s/2*(1-cost),*ival,0,1,1,0,0)
                - bRaz1(it,ot,cost,*ival)*ziv0*zoa0/(s-MZs)
                + B1s0(it,ot,Current::vector,Current::axial,s,cost,*ival),
       vabaz = B1s(it,ot,Current::axial,Current::vector,s,-s/2*(1-cost),*ival,0,1,1,0,0)
                - bRaz1(it,ot,cost,*ival)*zia0*zov0/(s-MZs)
                + B1s0(it,ot,Current::axial,Current::vector,s,cost,*ival),
       aabaz = B1s(it,ot,Current::axial,Current::axial,s,-s/2*(1-cost),*ival,0,1,1,0,0)
                - bRaz1(it,ot,cost,*ival)*zia0*zoa0/(s-MZs)
                + B1s0(it,ot,Current::axial,Current::axial,s,cost,*ival);
  inval ival2(*ival);
  ival2.set(InputPar::MB, 0);
  double ziv1 = rz1f(it,Current::vector,ival2),
         zia1 = rz1f(it,Current::axial,ival2),
         zov1 = rz1f(ot,Current::vector,ival2),
         zoa1 = rz1f(ot,Current::axial,ival2),
         w1 = w1f(ival2);
  Cplx llctv = (vvbzz+avbzz+vabzz+aabzz)
                *2*((ziv1+zia1)/(ziv0+zia0) + (zov1+zoa1)/(zov0+zoa0))
             + (vvbaz+avbaz+vabaz+aabaz)
                *((ziv1+zia1)/(ziv0+zia0) + (zov1+zoa1)/(zov0+zoa0))
             + (vvbww+avbww+vabww+aabww) * 4*w1,
       lrctv = (vvbzz+avbzz-vabzz-aabzz)
                *2*((ziv1-zia1)/(ziv0-zia0) + (zov1+zoa1)/(zov0+zoa0))
             + (vvbaz+avbaz-vabaz-aabaz)
                *((ziv1-zia1)/(ziv0-zia0) + (zov1+zoa1)/(zov0+zoa0)),
       rlctv = (vvbzz-avbzz+vabzz-aabzz)
                *2*((ziv1+zia1)/(ziv0+zia0) + (zov1-zoa1)/(zov0-zoa0))
             + (vvbaz-avbaz+vabaz-aabaz)
                *((ziv1+zia1)/(ziv0+zia0) + (zov1-zoa1)/(zov0-zoa0)),
       rrctv = (vvbzz-avbzz-vabzz+aabzz)
                *2*((ziv1-zia1)/(ziv0-zia0) + (zov1-zoa1)/(zov0-zoa0))
             + (vvbaz-avbaz-vabaz+aabaz)
                *((ziv1-zia1)/(ziv0-zia0) + (zov1-zoa1)/(zov0-zoa0));

  // contributions proportional to log(1-s/s0):
  Baafbs0(s, cost, *ival, lzza0, lzza1, laza0, laza1);

  if(iff==Current::vector)
  {
    if(off==Current::vector)
    {
      resctv = (llctv + lrctv + rlctv + rrctv)/4.;
      reszzz = linex3dc2(axis1aafbzzz, sizeof(axis1aafbzzz)/sizeof(double),
              axis2aafbzzz, sizeof(axis2aafbzzz)/sizeof(double),
              axis3aafbzzz, sizeof(axis3aafbzzz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzzz0[0][0][0], &dataiaafbzzz0[0][0][0],
              &dataraafbzzz1[0][0][0], &dataiaafbzzz1[0][0][0],
     (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)]))*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     -2*I3f[index(it)]*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)]))*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*(-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)]))*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]));
      resazz = linex3dc2(axis1aafbazz, sizeof(axis1aafbazz)/sizeof(double),
              axis2aafbazz, sizeof(axis2aafbazz)/sizeof(double),
              axis3aafbazz, sizeof(axis3aafbazz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbazz0[0][0][0], &dataiaafbazz0[0][0][0],
              &dataraafbazz1[0][0][0], &dataiaafbazz1[0][0][0],
     6*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)])*sqr(SWsq) +
      I3f[index(ot)]*Qf[index(ot)]*sqr(I3f[index(it)]) + I3f[index(it)]*Qf[index(it)]*sqr(I3f[index(ot)]) -
      2*SWsq*sqr(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)]) -
      8*sqr(Qf[index(it)])*sqr(Qf[index(ot)])*trip(SWsq),
     -2*I3f[index(it)]*I3f[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]),
     6*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)])*sqr(SWsq) +
      I3f[index(ot)]*Qf[index(ot)]*sqr(I3f[index(it)]) + I3f[index(it)]*Qf[index(it)]*sqr(I3f[index(ot)]) -
      2*SWsq*sqr(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)]) -
      8*sqr(Qf[index(it)])*sqr(Qf[index(ot)])*trip(SWsq),
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]),
     -2*(6*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)])*sqr(SWsq) +
        I3f[index(ot)]*Qf[index(ot)]*sqr(I3f[index(it)]) + I3f[index(it)]*Qf[index(it)]*sqr(I3f[index(ot)]) -
        2*SWsq*sqr(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)]) -
        8*sqr(Qf[index(it)])*sqr(Qf[index(ot)])*trip(SWsq)),
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]));
      reszza = linex3dc3(axis1aafbzza, sizeof(axis1aafbzza)/sizeof(double),
              axis2aafbzza, sizeof(axis2aafbzza)/sizeof(double),
              axis3aafbzza, sizeof(axis3aafbzza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzza0[0][0][0], &dataiaafbzza0[0][0][0],
              &dataraafbzza1[0][0][0], &dataiaafbzza1[0][0][0],
     Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*I3f[index(it)]*I3f[index(ot)]*Qf[index(it)]*Qf[index(ot)],
     Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(it)]*I3f[index(ot)]*Qf[index(it)]*Qf[index(ot)],
     -2*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(it)]*I3f[index(ot)]*Qf[index(it)]*Qf[index(ot)]);
      reszza += (Qf[index(it)]*Qf[index(ot)]*(-2*SWsq*Qf[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
          (lzza0 - 2*cost*lzza1 + lzza0*sqr(cost)) +
         I3f[index(it)]*((lzza0 + lzza1)*I3f[index(ot)]*sqr(-1 + cost) -
            2*SWsq*Qf[index(ot)]*(lzza0 - 2*cost*lzza1 + lzza0*sqr(cost)))))/
     ((-1 + cost)*sqr(1 + cost));
      resaza = linex3dc3(axis1aafbaza, sizeof(axis1aafbaza)/sizeof(double),
              axis2aafbaza, sizeof(axis2aafbaza)/sizeof(double),
              axis3aafbaza, sizeof(axis3aafbaza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbaza0[0][0][0], &dataiaafbaza0[0][0][0],
              &dataraafbaza1[0][0][0], &dataiaafbaza1[0][0][0],
     -(Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] +
          (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)])),0,
     -(Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)])),0,
     2*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]),0);
      resaza += -((Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)])*
         (laza0 - 2*cost*laza1 + laza0*sqr(cost)))/((-1 + cost)*sqr(1 + cost)));
    }
    else
    {
      resctv = (llctv + lrctv - rlctv - rrctv)/4.;
      reszzz = linex3dc2(axis1aafbzzz, sizeof(axis1aafbzzz)/sizeof(double),
              axis2aafbzzz, sizeof(axis2aafbzzz)/sizeof(double),
              axis3aafbzzz, sizeof(axis3aafbzzz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzzz0[0][0][0], &dataiaafbzzz0[0][0][0],
              &dataraafbzzz1[0][0][0], &dataiaafbzzz1[0][0][0],
     I3f[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
      (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)])),
     -2*I3f[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     I3f[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
      (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)])),
     I3f[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     -2*I3f[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
      (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)])),
     I3f[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])));
      resazz = linex3dc2(axis1aafbazz, sizeof(axis1aafbazz)/sizeof(double),
              axis2aafbazz, sizeof(axis2aafbazz)/sizeof(double),
              axis3aafbazz, sizeof(axis3aafbazz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbazz0[0][0][0], &dataiaafbazz0[0][0][0],
              &dataraafbazz1[0][0][0], &dataiaafbazz1[0][0][0],
      I3f[index(ot)]*(I3f[index(it)]*Qf[index(it)]*(I3f[index(ot)] - 4*SWsq*Qf[index(ot)]) +
        Qf[index(ot)]*sqr(I3f[index(it)]) + 2*SWsq*(-I3f[index(ot)] + 3*SWsq*Qf[index(ot)])*sqr(Qf[index(it)])),
     -2*I3f[index(it)]*(I3f[index(ot)]*(I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)] +
        Qf[index(it)]*sqr(I3f[index(ot)]) + 2*SWsq*(-I3f[index(it)] + 3*SWsq*Qf[index(it)])*sqr(Qf[index(ot)])),
     I3f[index(ot)]*(I3f[index(it)]*Qf[index(it)]*(I3f[index(ot)] - 4*SWsq*Qf[index(ot)]) + Qf[index(ot)]*sqr(I3f[index(it)]) +
        2*SWsq*(-I3f[index(ot)] + 3*SWsq*Qf[index(ot)])*sqr(Qf[index(it)])),
     I3f[index(it)]*(I3f[index(ot)]*(I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)] + Qf[index(it)]*sqr(I3f[index(ot)]) +
        2*SWsq*(-I3f[index(it)] + 3*SWsq*Qf[index(it)])*sqr(Qf[index(ot)])),
     -2*I3f[index(ot)]*(I3f[index(it)]*Qf[index(it)]*(I3f[index(ot)] - 4*SWsq*Qf[index(ot)]) +
        Qf[index(ot)]*sqr(I3f[index(it)]) + 2*SWsq*(-I3f[index(ot)] + 3*SWsq*Qf[index(ot)])*sqr(Qf[index(it)])),
     I3f[index(it)]*(I3f[index(ot)]*(I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)] + Qf[index(it)]*sqr(I3f[index(ot)]) +
        2*SWsq*(-I3f[index(it)] + 3*SWsq*Qf[index(it)])*sqr(Qf[index(ot)])));
      reszza = linex3dc3(axis1aafbzza, sizeof(axis1aafbzza)/sizeof(double),
              axis2aafbzza, sizeof(axis2aafbzza)/sizeof(double),
              axis3aafbzza, sizeof(axis3aafbzza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzza0[0][0][0], &dataiaafbzza0[0][0][0],
              &dataraafbzza1[0][0][0], &dataiaafbzza1[0][0][0],
     I3f[index(ot)]*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)],
     -2*I3f[index(it)]*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(ot)]*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)],
     I3f[index(it)]*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*I3f[index(ot)]*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)],
     I3f[index(it)]*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]));
      reszza += (Qf[index(it)]*Qf[index(ot)]*(-2*SWsq*I3f[index(ot)]*Qf[index(it)]*
          (lzza0 - 2*cost*lzza1 + lzza0*sqr(cost)) +
         I3f[index(it)]*((lzza0 + lzza1)*I3f[index(ot)]*sqr(-1 + cost) -
            2*SWsq*Qf[index(ot)]*(-2*cost*lzza0 + lzza1 + lzza1*sqr(cost)))))/
     ((-1 + cost)*sqr(1 + cost));
      resaza = linex3dc3(axis1aafbaza, sizeof(axis1aafbaza)/sizeof(double),
              axis2aafbaza, sizeof(axis2aafbaza)/sizeof(double),
              axis3aafbaza, sizeof(axis3aafbaza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbaza0[0][0][0], &dataiaafbaza0[0][0][0],
              &dataraafbaza1[0][0][0], &dataiaafbaza1[0][0][0],
     -(I3f[index(ot)]*Qf[index(ot)]*sqr(Qf[index(it)])),2*I3f[index(it)]*Qf[index(it)]*sqr(Qf[index(ot)]),
     -(I3f[index(ot)]*Qf[index(ot)]*sqr(Qf[index(it)])),-(I3f[index(it)]*Qf[index(it)]*sqr(Qf[index(ot)])),
     2*I3f[index(ot)]*Qf[index(ot)]*sqr(Qf[index(it)]),-(I3f[index(it)]*Qf[index(it)]*sqr(Qf[index(ot)])));
      resaza += -((Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)]*
            (laza0 - 2*cost*laza1 + laza0*sqr(cost)) +
           I3f[index(it)]*Qf[index(ot)]*(-2*cost*laza0 + laza1 + laza1*sqr(cost))))/
       ((-1 + cost)*sqr(1 + cost)));
    }
  }
  else
  {
    if(off==Current::vector)
    {
      resctv = (llctv - lrctv + rlctv - rrctv)/4.;
      reszzz = linex3dc2(axis1aafbzzz, sizeof(axis1aafbzzz)/sizeof(double),
              axis2aafbzzz, sizeof(axis2aafbzzz)/sizeof(double),
              axis3aafbzzz, sizeof(axis3aafbzzz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzzz0[0][0][0], &dataiaafbzzz0[0][0][0],
              &dataraafbzzz1[0][0][0], &dataiaafbzzz1[0][0][0],
     I3f[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     -2*I3f[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
      (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)])),
     I3f[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     I3f[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
      (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)])),
     -2*I3f[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     I3f[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
      (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)])));
      resazz = linex3dc2(axis1aafbazz, sizeof(axis1aafbazz)/sizeof(double),
              axis2aafbazz, sizeof(axis2aafbazz)/sizeof(double),
              axis3aafbazz, sizeof(axis3aafbazz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbazz0[0][0][0], &dataiaafbazz0[0][0][0],
              &dataraafbazz1[0][0][0], &dataiaafbazz1[0][0][0],
     I3f[index(it)]*(I3f[index(ot)]*(I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)] +
        Qf[index(it)]*sqr(I3f[index(ot)]) + 2*SWsq*(-I3f[index(it)] + 3*SWsq*Qf[index(it)])*sqr(Qf[index(ot)])),
     -2*I3f[index(ot)]*(I3f[index(it)]*Qf[index(it)]*(I3f[index(ot)] - 4*SWsq*Qf[index(ot)]) +
        Qf[index(ot)]*sqr(I3f[index(it)]) + 2*SWsq*(-I3f[index(ot)] + 3*SWsq*Qf[index(ot)])*sqr(Qf[index(it)])),
     I3f[index(it)]*(I3f[index(ot)]*(I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)] + Qf[index(it)]*sqr(I3f[index(ot)]) +
        2*SWsq*(-I3f[index(it)] + 3*SWsq*Qf[index(it)])*sqr(Qf[index(ot)])),
     I3f[index(ot)]*(I3f[index(it)]*Qf[index(it)]*(I3f[index(ot)] - 4*SWsq*Qf[index(ot)]) + Qf[index(ot)]*sqr(I3f[index(it)]) +
        2*SWsq*(-I3f[index(ot)] + 3*SWsq*Qf[index(ot)])*sqr(Qf[index(it)])),
     -2*I3f[index(it)]*(I3f[index(ot)]*(I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)] +
        Qf[index(it)]*sqr(I3f[index(ot)]) + 2*SWsq*(-I3f[index(it)] + 3*SWsq*Qf[index(it)])*sqr(Qf[index(ot)])),
     I3f[index(ot)]*(I3f[index(it)]*Qf[index(it)]*(I3f[index(ot)] - 4*SWsq*Qf[index(ot)]) + Qf[index(ot)]*sqr(I3f[index(it)]) +
        2*SWsq*(-I3f[index(ot)] + 3*SWsq*Qf[index(ot)])*sqr(Qf[index(it)])));
      reszza = linex3dc3(axis1aafbzza, sizeof(axis1aafbzza)/sizeof(double),
              axis2aafbzza, sizeof(axis2aafbzza)/sizeof(double),
              axis3aafbzza, sizeof(axis3aafbzza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzza0[0][0][0], &dataiaafbzza0[0][0][0],
              &dataraafbzza1[0][0][0], &dataiaafbzza1[0][0][0],
     I3f[index(it)]*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*I3f[index(ot)]*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)],
     I3f[index(it)]*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(ot)]*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)],
     -2*I3f[index(it)]*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(ot)]*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)]);
      reszza += (Qf[index(it)]*Qf[index(ot)]*(-2*SWsq*I3f[index(ot)]*Qf[index(it)]*
          (-2*cost*lzza0 + lzza1 + lzza1*sqr(cost)) +
         I3f[index(it)]*((lzza0 + lzza1)*I3f[index(ot)]*sqr(-1 + cost) -
            2*SWsq*Qf[index(ot)]*(lzza0 - 2*cost*lzza1 + lzza0*sqr(cost)))))/
     ((-1 + cost)*sqr(1 + cost));
      resaza = linex3dc3(axis1aafbaza, sizeof(axis1aafbaza)/sizeof(double),
              axis2aafbaza, sizeof(axis2aafbaza)/sizeof(double),
              axis3aafbaza, sizeof(axis3aafbaza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbaza0[0][0][0], &dataiaafbaza0[0][0][0],
              &dataraafbaza1[0][0][0], &dataiaafbaza1[0][0][0],
     -(I3f[index(it)]*Qf[index(it)]*sqr(Qf[index(ot)])),2*I3f[index(ot)]*Qf[index(ot)]*sqr(Qf[index(it)]),
     -(I3f[index(it)]*Qf[index(it)]*sqr(Qf[index(ot)])),-(I3f[index(ot)]*Qf[index(ot)]*sqr(Qf[index(it)])),
     2*I3f[index(it)]*Qf[index(it)]*sqr(Qf[index(ot)]),-(I3f[index(ot)]*Qf[index(ot)]*sqr(Qf[index(it)])));
      resaza += -((Qf[index(it)]*Qf[index(ot)]*(I3f[index(it)]*Qf[index(ot)]*
            (laza0 - 2*cost*laza1 + laza0*sqr(cost)) +
           I3f[index(ot)]*Qf[index(it)]*(-2*cost*laza0 + laza1 + laza1*sqr(cost))))/
       ((-1 + cost)*sqr(1 + cost)));
    }
    else
    {
      resctv = (llctv - lrctv - rlctv + rrctv)/4.;
      reszzz = linex3dc2(axis1aafbzzz, sizeof(axis1aafbzzz)/sizeof(double),
              axis2aafbzzz, sizeof(axis2aafbzzz)/sizeof(double),
              axis3aafbzzz, sizeof(axis3aafbzzz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzzz0[0][0][0], &dataiaafbzzz0[0][0][0],
              &dataraafbzzz1[0][0][0], &dataiaafbzzz1[0][0][0],
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*(-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)]))*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)]))*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])),
     -2*I3f[index(it)]*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     (-2*SWsq*I3f[index(it)]*Qf[index(it)] + sqr(I3f[index(it)]) + 2*sqr(SWsq)*sqr(Qf[index(it)]))*
      (-2*SWsq*I3f[index(ot)]*Qf[index(ot)] + sqr(I3f[index(ot)]) + 2*sqr(SWsq)*sqr(Qf[index(ot)])));
      resazz = linex3dc2(axis1aafbazz, sizeof(axis1aafbazz)/sizeof(double),
              axis2aafbazz, sizeof(axis2aafbazz)/sizeof(double),
              axis3aafbazz, sizeof(axis3aafbazz)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbazz0[0][0][0], &dataiaafbazz0[0][0][0],
              &dataraafbazz1[0][0][0], &dataiaafbazz1[0][0][0],
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]),
     -2*(6*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)])*sqr(SWsq) +
        I3f[index(ot)]*Qf[index(ot)]*sqr(I3f[index(it)]) + I3f[index(it)]*Qf[index(it)]*sqr(I3f[index(ot)]) -
        2*SWsq*sqr(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)]) -
        8*sqr(Qf[index(it)])*sqr(Qf[index(ot)])*trip(SWsq)),
     I3f[index(it)]*I3f[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]),
     6*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)])*sqr(SWsq) +
      I3f[index(ot)]*Qf[index(ot)]*sqr(I3f[index(it)]) + I3f[index(it)]*Qf[index(it)]*sqr(I3f[index(ot)]) -
      2*SWsq*sqr(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)]) -
      8*sqr(Qf[index(it)])*sqr(Qf[index(ot)])*trip(SWsq),
     -2*I3f[index(it)]*I3f[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]),
     6*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)])*sqr(SWsq) +
      I3f[index(ot)]*Qf[index(ot)]*sqr(I3f[index(it)]) + I3f[index(it)]*Qf[index(it)]*sqr(I3f[index(ot)]) -
      2*SWsq*sqr(I3f[index(ot)]*Qf[index(it)] + I3f[index(it)]*Qf[index(ot)]) -
      8*sqr(Qf[index(it)])*sqr(Qf[index(ot)])*trip(SWsq));
      reszza = linex3dc3(axis1aafbzza, sizeof(axis1aafbzza)/sizeof(double),
              axis2aafbzza, sizeof(axis2aafbzza)/sizeof(double),
              axis3aafbzza, sizeof(axis3aafbzza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbzza0[0][0][0], &dataiaafbzza0[0][0][0],
              &dataraafbzza1[0][0][0], &dataiaafbzza1[0][0][0],
     I3f[index(it)]*I3f[index(ot)]*Qf[index(it)]*Qf[index(ot)],
     -2*Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(it)]*I3f[index(ot)]*Qf[index(it)]*Qf[index(ot)],
     Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*I3f[index(it)]*I3f[index(ot)]*Qf[index(it)]*Qf[index(ot)],
     Qf[index(it)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*Qf[index(ot)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]));
      reszza += (Qf[index(it)]*Qf[index(ot)]*(-2*SWsq*Qf[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])*
          (-2*cost*lzza0 + lzza1 + lzza1*sqr(cost)) +
         I3f[index(it)]*((lzza0 + lzza1)*I3f[index(ot)]*sqr(-1 + cost) -
            2*SWsq*Qf[index(ot)]*(-2*cost*lzza0 + lzza1 + lzza1*sqr(cost)))))/
     ((-1 + cost)*sqr(1 + cost));
      resaza = linex3dc3(axis1aafbaza, sizeof(axis1aafbaza)/sizeof(double),
              axis2aafbaza, sizeof(axis2aafbaza)/sizeof(double),
              axis3aafbaza, sizeof(axis3aafbaza)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbaza0[0][0][0], &dataiaafbaza0[0][0][0],
              &dataraafbaza1[0][0][0], &dataiaafbaza1[0][0][0],
     0,2*Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)]),
     0,-(Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)])),0,
     -(Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)])));
      resaza += -((Qf[index(it)]*Qf[index(ot)]*(I3f[index(ot)]*Qf[index(it)] + (I3f[index(it)] - 4*SWsq*Qf[index(it)])*Qf[index(ot)])*
         (-2*cost*laza0 + laza1 + laza1*sqr(cost)))/((-1 + cost)*sqr(1 + cost)));
    }
  }
  reszzz *= (powint(CWsq,-3)*powint(SWsq,-3)*trip(AL))/(72.*Pi*sqr(MZs)*sqr(s));
  resazz *= -1/18.*((-5 + 8*CWsq)*trip(AL))/(Pi*sqr(CWsq)*sqr(s)*sqr(SWsq));
  reszza *= trip(AL)/(144.*Pi*s*sqr(CWsq)*sqr(MZs)*sqr(SWsq));
  resaza *= ((-5 + 8*CWsq)*trip(AL))/(18.*CWsq*Pi*s*SWsq);
  if(I3f[index(it)]==I3f[index(ot)])
    reswww = linex3dc3(axis1aafbwww, sizeof(axis1aafbwww)/sizeof(double),
              axis2aafbwww, sizeof(axis2aafbwww)/sizeof(double),
              axis3aafbwww, sizeof(axis3aafbwww)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbwww0[0][0][0], &dataiaafbwww0[0][0][0],
              &dataraafbwww0[0][0][0], &dataiaafbwww0[0][0][0],
              -1,1,0,0,0,0);
  else
    reswww = linex3dc3(axis1aafbwww, sizeof(axis1aafbwww)/sizeof(double),
              axis2aafbwww, sizeof(axis2aafbwww)/sizeof(double),
              axis3aafbwww, sizeof(axis3aafbwww)/sizeof(double),
              s/MZs, acos(cost), MTs/MZs,
              &dataraafbwww1[0][0][0], &dataiaafbwww1[0][0][0],
              &dataraafbwww1[0][0][0], &dataiaafbwww1[0][0][0],
              -1,1,0,0,0,0);
  reswww *= (powint(MWs - MZs,-3)*trip(AL)*trip(MZs))/(16.*Pi*sqr(s));
  return resctv+resaza+reszza+resazz+reszzz+reswww;
}

// resvpol: contributions with one closed fermion loops from box diagrams
// with photon self-energy sub-loops; these depend on all charged fermion
// masses

Cplx mat_SMNNLO2::resvpol(void) const
{
  double MZs = sqr(ival->get(InputPar::MZc)),
         MWs = sqr(ival->get(InputPar::MWc)),
         MTs = sqr(ival->get(InputPar::MT)),
         AL = ival->get(InputPar::al);
  double SWsq = 1-MWs/MZs, CWsq = MWs/MZs, LMF, fac;
  Cplx aaa0, aaa1, resaaa, aaz0, aaz1, resaaz;
  struct LoopFermion { InputPar mass; double factor; };
  const LoopFermion fermions[] = {
    {InputPar::ME, 1},
    {InputPar::MM, 1},
    {InputPar::ML, 1},
    {InputPar::MD, 3*(1/3.)*(1/3.)},
    {InputPar::MS, 3*(1/3.)*(1/3.)},
    {InputPar::MB, 3*(1/3.)*(1/3.)},
    {InputPar::MU, 3*(2/3.)*(2/3.)},
    {InputPar::MC, 3*(2/3.)*(2/3.)},
    {InputPar::MT, 3*(2/3.)*(2/3.)}
  };

  aaa0 = aaa1 = aaz0 = aaz1 = 0;
  resaaa = resaaz = 0;

  // loop over all fermions in photon self-energy and apply charge and color
  // factors:
  for(const LoopFermion& fermion : fermions)
  {
    LMF = log(ival->get(fermion.mass)/ival->get(InputPar::MZc));
    fac = fermion.factor;
    if(iff==Current::vector)
    {
      if(off==Current::vector)
      {
        resaaa += linex3dc2(axis1aafbaaa, sizeof(axis1aafbaaa)/sizeof(double),
                            axis2aafbaaa, sizeof(axis2aafbaaa)/sizeof(double),
                            axis3aafbaaa, sizeof(axis3aafbaaa)/sizeof(double),
                            s/MZs, acos(cost), LMF,
                            &dataraafbaaa0[0][0][0], &dataiaafbaaa0[0][0][0],
                            &dataraafbaaa1[0][0][0], &dataiaafbaaa1[0][0][0],
                            1,0,1,0,-2,0) * fac;
        resaaz += linex3dc2(axis1aafbaaz, sizeof(axis1aafbaaz)/sizeof(double),
                            axis2aafbaaz, sizeof(axis2aafbaaz)/sizeof(double),
                            axis3aafbaaz, sizeof(axis3aafbaaz)/sizeof(double),
                            s/MZs, acos(cost), LMF,
                            &dataraafbaaz0[0][0][0], &dataiaafbaaz0[0][0][0],
                            &dataraafbaaz1[0][0][0], &dataiaafbaaz1[0][0][0],
     (I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*I3f[index(it)]*I3f[index(ot)],(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(it)]*I3f[index(ot)],-2*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(it)]*I3f[index(ot)]) * fac;
      }
      else
      {
        resaaa = 0;
        resaaz += linex3dc2(axis1aafbaaz, sizeof(axis1aafbaaz)/sizeof(double),
                            axis2aafbaaz, sizeof(axis2aafbaaz)/sizeof(double),
                            axis3aafbaaz, sizeof(axis3aafbaaz)/sizeof(double),
                            s/MZs, acos(cost), LMF,
                            &dataraafbaaz0[0][0][0], &dataiaafbaaz0[0][0][0],
                            &dataraafbaaz1[0][0][0], &dataiaafbaaz1[0][0][0],
     I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)]),
     -2*I3f[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)]),
     I3f[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),-2*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)]),
     I3f[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])) * fac;
      }
    }
    else
    {
      if(off==Current::vector)
      {
        resaaa = 0;
        resaaz += linex3dc2(axis1aafbaaz, sizeof(axis1aafbaaz)/sizeof(double),
                            axis2aafbaaz, sizeof(axis2aafbaaz)/sizeof(double),
                            axis3aafbaaz, sizeof(axis3aafbaaz)/sizeof(double),
                            s/MZs, acos(cost), LMF,
                            &dataraafbaaz0[0][0][0], &dataiaafbaaz0[0][0][0],
                            &dataraafbaaz1[0][0][0], &dataiaafbaaz1[0][0][0],
     I3f[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     -2*I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)]),I3f[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)]),-2*I3f[index(it)]*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),
     I3f[index(ot)]*(I3f[index(it)] - 2*SWsq*Qf[index(it)])) * fac;
      }
      else
      {
        resaaa += linex3dc2(axis1aafbaaa, sizeof(axis1aafbaaa)/sizeof(double),
                            axis2aafbaaa, sizeof(axis2aafbaaa)/sizeof(double),
                            axis3aafbaaa, sizeof(axis3aafbaaa)/sizeof(double),
                            s/MZs, acos(cost), LMF,
                            &dataraafbaaa0[0][0][0], &dataiaafbaaa0[0][0][0],
                            &dataraafbaaa1[0][0][0], &dataiaafbaaa1[0][0][0],
                            0,-2,0,1,0,1) * fac;
        resaaz += linex3dc2(axis1aafbaaz, sizeof(axis1aafbaaz)/sizeof(double),
                            axis2aafbaaz, sizeof(axis2aafbaaz)/sizeof(double),
                            axis3aafbaaz, sizeof(axis3aafbaaz)/sizeof(double),
                            s/MZs, acos(cost), LMF,
                            &dataraafbaaz0[0][0][0], &dataiaafbaaz0[0][0][0],
                            &dataraafbaaz1[0][0][0], &dataiaafbaaz1[0][0][0],
     I3f[index(it)]*I3f[index(ot)],-2*(I3f[index(it)] - 2*SWsq*Qf[index(it)])*
      (I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),I3f[index(it)]*I3f[index(ot)],
     (I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)]),-2*I3f[index(it)]*I3f[index(ot)],
     (I3f[index(it)] - 2*SWsq*Qf[index(it)])*(I3f[index(ot)] - 2*SWsq*Qf[index(ot)])) * fac;
      }
    }
  }

  resaaa *= (8*sqr(Qf[index(it)])*sqr(Qf[index(ot)])*trip(AL))/(9.*Pi*s);
  resaaz *= (4*Qf[index(it)]*Qf[index(ot)]*trip(AL))/(9.*CWsq*Pi*s*SWsq);
  return resaaa+resaaz;
}

Cplx mat_SMNNLO2::resoffZfb(void) const
{
  if(it==ot)
    throw std::domain_error(
        "mat_SMNNLO2::resoffZfb does not implement identical initial and final flavors");
  if(!supportsFermionBosonSpecies(it) || !supportsFermionBosonSpecies(ot))
    throw std::domain_error(
        "mat_SMNNLO2::resoffZfb does not implement neutrino, bottom-quark or unsupported fermion channels");
  double mz = ival->get(InputPar::MZc);
  if(abs(1-s/(mz*mz)) < 1e-5)  // circumvent numerical instabilities near Z pole
  {
    double del = s/(mz*mz)-1;
    Cplx mats1a= compboxfb(mz*mz*(1-1.1e-5)) + compoffZfb(mz*mz*(1-1.1e-5));
    Cplx mats1b= compboxfb(mz*mz*(1+1.1e-5)) + compoffZfb(mz*mz*(1+1.1e-5));
    return((mats1b*(del+1.1e-5) - mats1a*(del-1.1e-5))/(2*1.1e-5));
  }
  else
    return compboxfb(s)+compoffZfb(s);
}

Cplx mat_SMNNLO2::result(void) const
{
  double mz = ival->get(InputPar::MZc),
         gz = ival->get(InputPar::GamZc);
  Cplx sminuss0(s - mz*mz, mz*gz);
  return(coeffR()/sminuss0 + resoffZ() + resvpol());
}

} // namespace
