/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief File containing functions for doing jet feedback
  
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_JETS_Feedback(Data_Arr U, RBox *box)
/*!
 *  Add source term to the right hand side of the conservative HD
 *  equations.
 *
 * \param [out]  U   An array of conserved quantities, U[k][j][i][nv]
 * \param [in] box   A pointer to an RBox structure.
 * 
 *********************************************************************** */
{
  int    i,j,k;
  particleNode *CurNode;
  Particle *p;
  
  double T = 1.e7;
  double utherm_0  = T * CONST_kB / (g_gamma - 1) / CONST_mp / 0.6; 
  utherm_0 /= (UNIT_VELOCITY * UNIT_VELOCITY);

  PARTICLES_LOOP(CurNode, data->PHead){
    p = &(CurNode->p);
    
    if(p->color == 1){

      BOX_LOOP(box,k,j,i){
      U[k][j][i][MX1] += p->speed[IDIR];
      U[k][j][i][MX2] += p->speed[JDIR];
      U[k][j][i][MX3] += p->speed[KDIR];
      U[k][j][i][ENG] += utherm_0;
      }
    }
  }
}