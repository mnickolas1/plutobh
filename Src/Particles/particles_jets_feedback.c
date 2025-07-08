/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief File containing functions for doing jet feedback
  
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */

static void Particles_JETS_DensityEvaluate(const Data *data, int a, double r0, Grid *grid);

void Particles_JETS_Density(const Data *data, Grid *grid)

{ 
  for(int a = 0; a<2; a++) {

    int count = 0, iter = 0;
    double Left = 0, Right = 0;
   
    do {

      Particles_JETS_DensityEvaluate(data, a, p_r0[a], grid);

      if(p_feedback_flag > 1)
        break;
    
      print("BH_DENSITY: ngb iteration %d: %d.-> Hsml: %f, NumNgb: %d, Nmass: %f\n", iter, a, p_r0[a], p_count[a], p_nmass[a]);

      if(p_count[a] < (g_inputParam[BH_DES_NGB_MASS] - g_inputParam[BH_MAX_NGB_MASS_DEVIATION]) || 
        p_count[a] > (g_inputParam[BH_DES_NGB_MASS] + g_inputParam[BH_MAX_NGB_MASS_DEVIATION])) {
     
        count ++;

        //if(Left > 0 && Right > 0) {
        
        //  if(Right - Left < 1.0e-3 * Left)
        //    count = 0;
        //}

        if(p_count[a] < (g_inputParam[BH_DES_NGB_MASS] - g_inputParam[BH_MAX_NGB_MASS_DEVIATION]))
          Left = MAX(p_r0[a], Left);

        else {
        
          if(Right != 0) {
          
            if(p_r0[a] < Right)
              Right = p_r0[a];    
          }
      
          else
            Right = p_r0[a];
        }

        if(Right > 0 && Left > 0)
          p_r0[a] = pow(0.5 * (pow(Left, 3) + pow(Right, 3)), 1.0 / 3);
      
        else {
                
          if(Right == 0 && Left == 0){
            print("Right == Left == 0 !!\n");
            QUIT_PLUTO(1);
          }

          if(Right == 0 && Left > 0)
            p_r0[a] *= 1.26;
                  
          if(Right > 0 && Left == 0)
            p_r0[a] /= 1.26;
        }
      }

      else
        count = 0;
          
      iter ++;       

      if(iter > 48){
        print("Failed to converge in neighbour iteration in bh_density() !!\n");
        QUIT_PLUTO(1)
      }

    } while(count > 0);
  }
}

void Particles_JETS_DensityEvaluate (const Data *data, int a, double r0, Grid *grid)

{
  int i, j, k, count = 0, count_all = 0;
  double nmass = 0, nmass_all = 0;
  double *x1, *x2, *x3, vx, vy, vz, r, par[3], par_all[3];

  particleNode *CurNode;
  Particle *p;

  /*energy jets*/
  double Mj = g_inputParam[MJET]; // code units
  double Vj = g_inputParam[VJET]; // code units
  double Fkin = 1. / 2. * Mj * Vj * Vj; 

  par[0] = par[1] = par[2] = 0;

  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];

  Data_Arr U = data->Uc;

  PARTICLES_LOOP(CurNode, data->PHead){
    p = &(CurNode->p);
    
    if(p->color == 1){ 
      if(a == 0){
        if(p->coord[KDIR] > g_domEnd[2]/2){
          par[0] = p->coord[IDIR];
          par[1] = p->coord[JDIR];
          par[2] = p->coord[KDIR];
        }
      }
      else if(a == 1){
        if(p->coord[KDIR] < g_domEnd[2]/2){
          par[0] = p->coord[IDIR];
          par[1] = p->coord[JDIR];
          par[2] = p->coord[KDIR];
        }
      }
    }
  }

  MPI_Allreduce(par, par_all, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

  DOM_LOOP(k,j,i){
    vx = x1[i] - par_all[0];
    vy = x2[j] - par_all[1];
    vz = x3[k] - par_all[2];
        
    r = sqrt(vx*vx + vy*vy + vz*vz);
      
    if(r < r0){
      count++;
      nmass += U[k][j][i][RHO] * grid->dV[k][j][i];
    }
  }

  MPI_Allreduce(&count, &count_all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&nmass, &nmass_all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

  p_count[a] = count_all;
  p_nmass[a] = nmass_all;
  p_x[0][a]  = par_all[0];
  p_x[1][a]  = par_all[1];
  p_x[2][a]  = par_all[2];
}

void Particles_JETS_Feedback (const Data *data, double *p_r0, double (*p_x)[2], Grid *grid)

{ 
  int i,j,k;
  double *x1,*x2,*x3,vx,vy,vz,r;
  /*energy jets*/
  double Pj = g_inputParam[PJET] / (UNIT_DENSITY*pow(UNIT_LENGTH,2)*pow(UNIT_VELOCITY,3)); 
  double Mj = g_inputParam[MJET]; // code units
  double Vj = g_inputParam[VJET]; // code units
  double Fkin = 1. / 2. * Mj * Vj * Vj; 

  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];
  
  Data_Arr U = data->Uc;
  Data_Arr V = data->Vc;

  for(int a = 0; a<2; a++){
  
    DOM_LOOP(k,j,i){ 
      vx = x1[i] - p_x[0][a];
      vy = x2[j] - p_x[1][a];
      vz = x3[k] - p_x[2][a];
        
      r = sqrt(vx*vx + vy*vy + vz*vz);
      
      if(r < p_r0[a]){
        double rho = U[k][j][i][RHO];
        double p2  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
          U[k][j][i][MX2]*U[k][j][i][MX2] + 
            U[k][j][i][MX3]*U[k][j][i][MX3];
        double rho_e =  U[k][j][i][ENG] - p2 / 2 / rho;
        double e = rho_e / rho;

        /*update mass*/
        U[k][j][i][RHO] += Mj * rho / p_nmass[a];
        double rhonew = U[k][j][i][RHO];
        p_energy_exchange[0] += Mj * rho / p_nmass[a] * grid->dV[k][j][i];
        /*update energy*/
        U[k][j][i][ENG] += /*(rhonew - rho) * u  +*/ Fkin * rho / p_nmass[a];
        p_energy_exchange[1] += /*(rhonew - rho) * u  +*/ Fkin * rho / p_nmass[a] * grid->dV[k][j][i];
        /*update momentum*/
        double pcoord[3], kick_vector[3], rvec, pj;
        pcoord[0] = p_x[0][a] - g_domEnd[0]/2;
        pcoord[1] = p_x[1][a] - g_domEnd[1]/2;
        pcoord[2] = p_x[2][a] - g_domEnd[2]/2;
      
        rvec = sqrt(pcoord[0]*pcoord[0]+pcoord[1]*pcoord[1]+pcoord[2]*pcoord[2]);
      
        kick_vector[0] = pcoord[0] / rvec;
        kick_vector[1] = pcoord[1] / rvec;
        kick_vector[2] = pcoord[2] / rvec;
        
        pj = sqrt(2 * rhonew * (U[k][j][i][ENG] - rho_e /*- (rhonew-rho) * u*/)) - sqrt(p2); 

        U[k][j][i][MX1] += kick_vector[0] * pj;
        U[k][j][i][MX2] += kick_vector[1] * pj;
        U[k][j][i][MX3] += kick_vector[2] * pj;

        /*update tracer*/
        V[TRC][k][j][i] = 1;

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
  MPI_Allreduce(p_energy_exchange, p_energy_exchangeAll, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if(p_feedback_flag > 1)
    print("JETS: Mass given by jets = %e, Energy given by jets = %e\n", p_energy_exchangeAll[0] / 2.,  p_energy_exchangeAll[1] / 2.);
}
