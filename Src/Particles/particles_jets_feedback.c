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
  int count1 = 0,count2 = 0,count_all1 = 0,count_all2 = 0;
  double nmass1 = 0,nmass2 = 0,nmass_all1 = 0,nmass_all2 = 0;
  double *x1,*x2,*x3,vx,vy,vz,r,p1[3],p2[3],p1_all[3],p2_all[3];
  particleNode *CurNode;
  Particle *p;
  /*energy jets*/
  double r0 = 2;
  double Mj = g_inputParam[MJET]; // code units
  double Vj = g_inputParam[VJET]; // code units
  double Fkin = 1. / 2. * Mj * Vj * Vj; 

  p1[0] = p1[1] = p1[2] = p2[0] = p2[1] = p2[2] = 0;

  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];

  PARTICLES_LOOP(CurNode, data->PHead){
    p = &(CurNode->p);
    
    if(p->color == 1){ 
      if(p->coord[KDIR] > 300){
        p1[0] = p->coord[IDIR];
        p1[1] = p->coord[JDIR];
        p1[2] = p->coord[KDIR];
      }

      if(p->coord[KDIR] < 300){      
        p2[0] = p->coord[IDIR];
        p2[1] = p->coord[JDIR];
        p2[2] = p->coord[KDIR];
      }
    }
  }

  MPI_Allreduce(p1, p1_all, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(p2, p2_all, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

  DOM_LOOP(k,j,i){
    vx = x1[i] - p1_all[0];
    vy = x2[j] - p1_all[1];
    vz = x3[k] - p1_all[2];
        
    r = sqrt(vx*vx + vy*vy + vz*vz);
      
    if(r < r0){
      count1++;
      nmass1 += U[k][j][i][RHO];
    }

    vx = x1[i] - p2_all[0];
    vy = x2[j] - p2_all[1];
    vz = x3[k] - p2_all[2];
        
    r = sqrt(vx*vx + vy*vy + vz*vz);
      
    if(r < r0){
      count2++;
      nmass2 += U[k][j][i][RHO];
    }
  }

  MPI_Allreduce(&count1, &count_all1, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&count2, &count_all2, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  MPI_Allreduce(&nmass1, &nmass_all1, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&nmass2, &nmass_all2, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
       
  DOM_LOOP(k,j,i){ 
    vx = x1[i] - p1_all[0];
    vy = x2[j] - p1_all[1];
    vz = x3[k] - p1_all[2];
        
    r = sqrt(vx*vx + vy*vy + vz*vz);
      
    if(r < r0){
      double rho = U[k][j][i][RHO];
      double p2  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
        U[k][j][i][MX2]*U[k][j][i][MX2] + 
          U[k][j][i][MX3]*U[k][j][i][MX3];
      double rho_e =  U[k][j][i][ENG] - p2 / 2 / rho;
      double e = rho_e / rho;

      /*update mass*/
      U[k][j][i][RHO] += Mj / grid->dV[k][j][i] * rho / nmass_all1;
      double rhonew = U[k][j][i][RHO];
      /*update energy*/
      U[k][j][i][ENG] += /*(rhonew - rho) * u  +*/ Fkin / grid->dV[k][j][i] * rho / nmass_all1;
      /*update momentum*/
      double pcoord[3], kick_vector[3], r0, pj;
      pcoord[0] = p1_all[0] - 150;
      pcoord[1] = p1_all[1] - 150;
      pcoord[2] = p1_all[2] - 300;
      
      r0 = sqrt(pcoord[0]*pcoord[0]+pcoord[1]*pcoord[1]+pcoord[2]*pcoord[2]);
      
      kick_vector[0] = pcoord[0] / r0;
      kick_vector[1] = pcoord[1] / r0;
      kick_vector[2] = pcoord[2] / r0;
        
      pj = sqrt(2 * rhonew * (U[k][j][i][ENG] - rho_e /*- (rhonew-rho) * u*/)) - sqrt(p2); 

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

    vx = x1[i] - p2_all[0];
    vy = x2[j] - p2_all[1];
    vz = x3[k] - p2_all[2];
        
    r = sqrt(vx*vx + vy*vy + vz*vz);
      
    if(r < r0){
      double rho = U[k][j][i][RHO];
      double p2  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
        U[k][j][i][MX2]*U[k][j][i][MX2] + 
          U[k][j][i][MX3]*U[k][j][i][MX3];
      double rho_e =  U[k][j][i][ENG] - p2 / 2 / rho;
      double e = rho_e / rho;

      /*update mass*/
      U[k][j][i][RHO] += Mj / grid->dV[k][j][i] * rho / nmass_all2;
      double rhonew = U[k][j][i][RHO];
      /*update energy*/
      U[k][j][i][ENG] += /*(rhonew - rho) * u  +*/ Fkin / grid->dV[k][j][i] * rho / nmass_all2;
      /*update momentum*/
      double pcoord[3], kick_vector[3], r0, pj;
      pcoord[0] = p2_all[0] - 150;
      pcoord[1] = p2_all[1] - 150;
      pcoord[2] = p2_all[2] - 300;
      
      r0 = sqrt(pcoord[0]*pcoord[0]+pcoord[1]*pcoord[1]+pcoord[2]*pcoord[2]);
      
      kick_vector[0] = pcoord[0] / r0;
      kick_vector[1] = pcoord[1] / r0;
      kick_vector[2] = pcoord[2] / r0;
        
      pj = sqrt(2 * rhonew * (U[k][j][i][ENG] - rho_e /*- (rhonew-rho) * u*/)) - sqrt(p2); 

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
