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

  v[RHO] = 2.5e-26 / UNIT_DENSITY;
  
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
