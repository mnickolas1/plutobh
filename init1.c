/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Contains basic functions for problem initialization.

  The init.c file collects most of the user-supplied functions useful 
  for problem configuration.
  It is automatically searched for by the makefile.

  \author A. Mignone (mignone@ph.unito.it)
  \date   March 5, 2017
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Init (double *v, double x1, double x2, double x3)
/*
 *
 *
 *
 *********************************************************************** */
{
 //Initial conditions for jet

  srand((unsigned int)time(NULL));
  
  double beta  = 0.38;
  double rc    = 10;
  double rho_0 = pow(10,-25) / UNIT_DENSITY;
  
  double r, dx, dy, dz;
  
  dx = x1 - g_domEnd[0]/2;
  dy = x2 - g_domEnd[1]/2;
  dz = x3 - g_domEnd[2]/2;
  
  r = sqrt(dx*dx + dy*dy + dz*dz);
 
  v[RHO] = rho_0 * pow(1 + (r/rc)*(r/rc),-3*beta/2);
  
  v[VX1] = 0.0;
  v[VX2] = 0.0;
  v[VX3] = 0.0;

  double T = 1.e7;
  double utherm_0  = T * CONST_kB / (g_gamma - 1) / CONST_mp / 0.6; 
  utherm_0 /= (UNIT_VELOCITY * UNIT_VELOCITY);
  
  v[PRS] = v[RHO]*utherm_0*(g_gamma - 1);

  v[TRC] = 0;
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*! 
 * Assign initial condition by looping over the computational domain.
 * Called after the usual Init() function to assign initial conditions
 * on primitive variables.
 * Value assigned here will overwrite those prescribed during Init().
 *
 *
 *********************************************************************** */
{
}

/* ********************************************************************* */
void Analysis (const Data *d, Grid *grid)
/* 
 *
 *
 *********************************************************************** */
{
}

/* ********************************************************************* */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid) 
/*
 *
 *
 *********************************************************************** */
{ 
}

#if BODY_FORCE != NO
/* ********************************************************************* */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*!
 * Prescribe the acceleration vector as a function of the coordinates
 * and the vector of primitive variables *v.
 *
 * \param [in] v  pointer to a cell-centered vector of primitive 
 *                variables
 * \param [out] g acceleration vector
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 *
 *********************************************************************** */
{
  double beta = 0.38;
  double rc   = 10;
  
  double u  = pow(10,7) * CONST_kB / (g_gamma - 1) / CONST_mp / 0.6 /
    (UNIT_VELOCITY * UNIT_VELOCITY); 
  
  double r, dx, dy, dz;
  
  dx = x1 - g_domEnd[0]/2;
  dy = x2 - g_domEnd[1]/2;
  dz = x3 - g_domEnd[2]/2;
  
  r = sqrt(dx*dx + dy*dy + dz*dz);

  g[IDIR] = -3 * beta * u * (g_gamma - 1) / (r*r + rc*rc) * dx;
  g[JDIR] = -3 * beta * u * (g_gamma - 1) / (r*r + rc*rc) * dy;
  g[KDIR] = -3 * beta * u * (g_gamma - 1) / (r*r + rc*rc) * dz;
}
#endif
