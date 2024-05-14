/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief File containing functions for updating jet particles.
  
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_JET_Update(Data *data)
/*!
 *  Add source term to the right hand side of the conservative HD
 *  equations.
 * \param [in]  dt   The time step increment
 * \param [in] box   A pointer to a RBox structure.
 * 
 *********************************************************************** */
{
#if PARTICLES_JET_FEEDBACK == YES
  int i,j,k;
  double x, y, z, r2;
  double Radius = 10;
  particleNode *CurNode;
  Particle *p;
  
  PARTICLES_LOOP(CurNode, data->PHead){
    p = &(CurNode->p);
    
    if(p->color < 0){
      x = p->coord[IDIR] - 150;
      y = p->coord[JDIR] - 150;
      z = p->coord[KDIR] - 300;

      r2 = x*x + y*y + z*z;

      if(r2 > Radius*Radius){
        p->color = 1;
        printf("\nJETS: Destroying Particles\n");
        }
    } 

    else
      p->color = 2;
  }

#endif  /* PARTICLES_JET_FEEDBACK == YES */
}