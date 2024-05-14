/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief File containing functions for doing jet feedback
  
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_JET_ConservativeFeedback(Data_Arr U, Data_Arr Fcr,
                                       double dt, RBox *box)
/*!
 *  Add source term to the right hand side of the conservative HD
 *  equations.
 *
 * \param [out]  U   An array of conserved quantities, U[k][j][i][nv]
 * \param [in]  Fcr  An array containing the CR feedback, Fcr[4][k][j][i]
 * \param [in]  dt   The time step increment
 * \param [in] box   A pointer to a RBox structure.
 * 
 *********************************************************************** */
{
#if PARTICLES_JET_FEEDBACK == YES
  int    i,j,k;

  BOX_LOOP(box,k,j,i){
    U[k][j][i][MX1] -= dt*Fcr[IDIR][k][j][i];
    U[k][j][i][MX2] -= dt*Fcr[JDIR][k][j][i];
    U[k][j][i][MX3] -= dt*Fcr[KDIR][k][j][i];
    #if HAVE_ENERGY
    U[k][j][i][ENG] -= dt*Fcr[3][k][j][i];
    #endif
  }
#endif  /* PARTICLES_JET_FEEDBACK == YES */
}
