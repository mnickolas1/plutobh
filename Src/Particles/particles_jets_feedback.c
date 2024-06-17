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
  double xl1,xl2,xl3,xr1,xr2,xr3,p1,p2,p3;
  particleNode *CurNode;
  Particle *p;
  
  /*energy jets*/
  double Mj = g_inputParam[MJET]; // code units
  double Vj = g_inputParam[VJET]; // code units
  double Fkin = 1. / 2. * Mj * Vj * Vj; 
  double u    = pow(10,7) * CONST_kB / (g_gamma - 1) / CONST_mp / 0.6 / 
    (UNIT_VELOCITY * UNIT_VELOCITY);

  PARTICLES_LOOP(CurNode, data->PHead){
    p = &(CurNode->p);
    
    if(p->color == 1){

      TOT_LOOP(k,j,i){
        xl1 = grid->xl[IDIR][i];   
        xl2 = grid->xl[JDIR][j];  
        xl3 = grid->xl[KDIR][k];

        xr1 = grid->xr[IDIR][i];   
        xr2 = grid->xr[JDIR][j];  
        xr3 = grid->xr[KDIR][k];

        p1 = p->coord[IDIR];
        p2 = p->coord[JDIR];
        p3 = p->coord[KDIR];
      
        if((p1 > xl1) && (p1 <= xr1) && (p2 > xl2) && (p2 <= xr2) && (p3 > xl3) && (p3 <= xr3)){
          double rho = U[k][j][i][RHO];
          double p2  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
            U[k][j][i][MX2]*U[k][j][i][MX2] + 
              U[k][j][i][MX3]*U[k][j][i][MX3];
          double rho_e =  U[k][j][i][ENG] - p2 / 2 / rho;
          double e = rho_e / rho;

          /*update mass*/
          U[k][j][i][RHO] += p->mass / grid->dV[k][j][i];
          double rhonew = U[k][j][i][RHO];
          /*update energy*/
          U[k][j][i][ENG] += (rhonew - rho) * u  + Fkin / grid->dV[k][j][i];
          /*update momentum*/
          double kick_vector[3], s2, pj;
          s2 = sqrt(p->speed[IDIR]*p->speed[IDIR] + 
            p->speed[JDIR]*p->speed[JDIR] + 
              p->speed[KDIR]*p->speed[KDIR]);
          kick_vector[0] = p->speed[IDIR]/s2;
          kick_vector[1] = p->speed[JDIR]/s2;
          kick_vector[2] = p->speed[KDIR]/s2;
        
          pj = sqrt(2 * rhonew * (U[k][j][i][ENG] - rho_e - (rhonew-rho) * u)) - sqrt(p2); 

          U[k][j][i][MX1] += kick_vector[0] * pj;
          U[k][j][i][MX2] += kick_vector[1] * pj;
          U[k][j][i][MX3] += kick_vector[2] * pj;

          /*momentum jets*/
          /*U[k][j][i][MX1] += p->mass * p->speed[IDIR] / grid->dV[k][j][i];
          U[k][j][i][MX2] += p->mass * p->speed[JDIR] / grid->dV[k][j][i];
          U[k][j][i][MX3] += p->mass * p->speed[KDIR] / grid->dV[k][j][i];
        
          double rhonew = U[k][j][i][RHO];
          double p2new  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
            U[k][j][i][MX2]*U[k][j][i][MX2] + 
              U[k][j][i][MX3]*U[k][j][i][MX3];

          U[k][j][i][ENG]  = rhonew * e  + p2new / 2 / rhonew;*/
        }
      }
    }
  }
}
