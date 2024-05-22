/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief File containing functions for doing jet feedback
  
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_JETS_Feedback(Data_Arr U, Data *data, Grid *grid)
/*!
 *  Add source term to the right hand side of the conservative HD
 *  equations.
 *
 * \param [out]  U   An array of conserved quantities, U[k][j][i][nv]
 * \param [in] box   A pointer to an RBox structure.
 * 
 *********************************************************************** */
{
  int i,j,k;
  double x1,x2,x3,r2,radius2;
  particleNode *CurNode;
  Particle *p;
  
  //momentum jets -no thermal injection
  double T = 1.e7;
  double utherm_0  = 0;//T * CONST_kB / (g_gamma - 1) / CONST_mp / 0.6; 
  utherm_0 /= (UNIT_VELOCITY * UNIT_VELOCITY);

  PARTICLES_LOOP(CurNode, data->PHead){
    p = &(CurNode->p);
    
    if(p->color == 1){

    DOM_LOOP(k,j,i){
      x1 = grid->x[IDIR][i] - p->coord[IDIR];
      x2 = grid->x[JDIR][j] - p->coord[JDIR];
      x3 = grid->x[KDIR][k] - p->coord[KDIR];
      
      r2 = x1*x1 + x2*x2 + x3*x3;
      radius2 = grid->dx[IDIR][i]*grid->dx[IDIR][i] + 
        grid->dx[JDIR][j]*grid->dx[JDIR][j] + 
          grid->dx[KDIR][k]*grid->dx[KDIR][k];
      
      if(r2 < radius2){
        double rho = U[k][j][i][RHO];
        double p2  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
          U[k][j][i][MX2]*U[k][j][i][MX2] + 
            U[k][j][i][MX3]*U[k][j][i][MX3];
        double rho_e =  U[k][j][i][ENG] - p2 / 2 / rho;
        double e = rho_e / rho;

        U[k][j][i][RHO] += p->mass / grid->dV[k][j][i];
        U[k][j][i][MX1] += p->mass * p->speed[IDIR] / grid->dV[k][j][i];
        U[k][j][i][MX2] += p->mass * p->speed[JDIR] / grid->dV[k][j][i];
        U[k][j][i][MX3] += p->mass * p->speed[KDIR] / grid->dV[k][j][i];
        
        double rhonew = U[k][j][i][RHO];
        double p2new  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
          U[k][j][i][MX2]*U[k][j][i][MX2] + 
            U[k][j][i][MX3]*U[k][j][i][MX3];

        U[k][j][i][ENG] +=  rhonew * e + utherm_0 * p->mass / grid->dV[k][j][i] + p2new / 2 / rhonew;
        }
      }
    }
  }
}