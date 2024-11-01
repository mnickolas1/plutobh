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
#define DEG_TO_RAD(deg) ((deg) * M_PI / 180.0)

/* ********************************************************************* */
void Init (double *v, double x1, double x2, double x3)
/*
 *
 *
 *
 *********************************************************************** */
{
 //Initial conditions for jet
  
  v[RHO] = 3.e-26 / UNIT_DENSITY;
  
  v[VX1] = 0.0;
  v[VX2] = 0.0;
  v[VX3] = 0.0;

  double T = 1.e7;
  double utherm_0  = T * CONST_kB / (g_gamma - 1) / CONST_mp / 0.6; 
  utherm_0 /= (UNIT_VELOCITY * UNIT_VELOCITY);
  
  v[PRS] = v[RHO]*utherm_0*(g_gamma - 1);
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

#ifdef JET

static void BhDensityEvaluate(const Data *, double r0, Grid *);

void BhDensity(const Data *d, Grid *grid)

{
  int count = 0, iter = 0;
  double Left = 0, Right = 0;
  
  do {

    BhDensityEvaluate(d, g_r0, grid);

    if(g_intStage > 1)
        break;
    
    print("BH_DENSITY: ngb iteration %d:-> Hsml: %f, NumNgb: %d, Nmass: %f\n", iter, g_r0, g_count, g_nmass);

    if(g_nmass < (g_inputParam[BH_DES_NGB_MASS] - g_inputParam[BH_MAX_NGB_MASS_DEVIATION]) || 
      g_nmass > (g_inputParam[BH_DES_NGB_MASS] + g_inputParam[BH_MAX_NGB_MASS_DEVIATION])) {
     
      count ++;

      //if(Left > 0 && Right > 0) {
        
      //  if(Right - Left < 1.0e-3 * Left)
      //    count = 0;
      //}

      if(g_nmass < (g_inputParam[BH_DES_NGB_MASS] - g_inputParam[BH_MAX_NGB_MASS_DEVIATION]))
        Left = MAX(g_r0, Left);

      else {
        
        if(Right != 0) {
          
          if(g_r0 < Right)
            Right = g_r0;    
        }
      
        else
          Right = g_r0;
      }

      if(Right > 0 && Left > 0)
        g_r0 = pow(0.5 * (pow(Left, 3) + pow(Right, 3)), 1.0 / 3);

      else {
        
        if(Right == 0 && Left == 0){
        print("Right == Left == 0 !!\n");
        QUIT_PLUTO(1);
        }

        if(Right == 0 && Left > 0)
          g_r0 *= 1.26;
                  
        if(Right > 0 && Left == 0)
          g_r0 /= 1.26;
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

void BhDensityEvaluate (const Data *d, double r0, Grid *grid)

{
  int i, j, k, count = 0, count_all = 0;
  double nmass = 0, nmass_all = 0;
  double nnorm = 0, nnorm_all = 0;
  double *x1, *x2, *x3, r;
  
  /*jet axis and opening angle*/    

  /*positive and negative jet axes (no need to be normalized) */
  double pos_z_axis[3] = {0, 0, 1};
  double neg_z_axis[3] = {0, 0, -1};      
  /*jet angle*/
  double theta = DEG_TO_RAD(10);
  double vx, vy, vz, pos_z_angle, neg_z_angle;
  
  Data_Arr U = d->Uc;
  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];
  
  DOM_LOOP(k,j,i){
    vx = x1[i] - g_domEnd[0]/2;
    vy = x2[j] - g_domEnd[1]/2;
    vz = x3[k] - g_domEnd[2]/2;
    r = sqrt(vx*vx + vy*vy + vz*vz);
    if (r <= r0){
      
      pos_z_angle = acos((vx*pos_z_axis[0] + vy*pos_z_axis[1] + vz*pos_z_axis[2]) / 
                (sqrt(pow(vx, 2) + pow(vy, 2) + pow(vz, 2)) * sqrt(pow(pos_z_axis[0], 2) + pow(pos_z_axis[1], 2) + pow(pos_z_axis[2], 2))));
      neg_z_angle = acos((vx*neg_z_axis[0] + vy*neg_z_axis[1] + vz*neg_z_axis[2]) / 
                (sqrt(pow(vx, 2) + pow(vy, 2) + pow(vz, 2)) * sqrt(pow(neg_z_axis[0], 2) + pow(neg_z_axis[1], 2) + pow(neg_z_axis[2], 2))));
                  
      if((pos_z_angle < theta) || (neg_z_angle < theta)){
        count ++;
        nmass += U[k][j][i][RHO] * grid->dV[k][j][i];
        nnorm += U[k][j][i][RHO] * grid->dV[k][j][i] * abs(vz);
      }
    }
  }
    
  MPI_Allreduce(&count, &count_all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&nmass, &nmass_all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&nnorm, &nnorm_all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

  g_count = count_all;
  g_nmass = nmass_all;
  g_nnorm = nnorm_all;
}

void BhFeedback (const Data *d, double r0, Grid *grid)

{
  int i, j, k;
  double *x1, *x2, *x3, r;
  
  /*jet axis and opening angle*/    

  /*positive and negative jet axes (no need to be normalized) */
  double pos_z_axis[3] = {0, 0, 1};
  double neg_z_axis[3] = {0, 0, -1};      
  /*jet angle*/
  double theta = DEG_TO_RAD(10);
  double vx, vy, vz, pos_z_angle, neg_z_angle;
  /*jet parameters*/
  double Pj = g_inputParam[PJET] / (UNIT_DENSITY*pow(UNIT_LENGTH,2)*pow(UNIT_VELOCITY,3));
  double Vj = g_inputParam[VJET]; // code units 
  double Mj = 2 * Pj * g_dt / (Vj*Vj);
  double Fkin = Pj * g_dt;
  
  Data_Arr U = d->Uc;
  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];
    
  DOM_LOOP(k,j,i){
    vx = x1[i] - g_domEnd[0]/2;
    vy = x2[j] - g_domEnd[1]/2;
    vz = x3[k] - g_domEnd[2]/2;
    r = sqrt(vx*vx + vy*vy + vz*vz);
    if (r <= r0){
      
      pos_z_angle = acos((vx*pos_z_axis[0] + vy*pos_z_axis[1] + vz*pos_z_axis[2]) / 
                (sqrt(pow(vx, 2) + pow(vy, 2) + pow(vz, 2)) * sqrt(pow(pos_z_axis[0], 2) + pow(pos_z_axis[1], 2) + pow(pos_z_axis[2], 2))));
      neg_z_angle = acos((vx*neg_z_axis[0] + vy*neg_z_axis[1] + vz*neg_z_axis[2]) / 
                (sqrt(pow(vx, 2) + pow(vy, 2) + pow(vz, 2)) * sqrt(pow(neg_z_axis[0], 2) + pow(neg_z_axis[1], 2) + pow(neg_z_axis[2], 2))));
                  
      if((pos_z_angle < theta) || (neg_z_angle < theta)){
        
        double rho = U[k][j][i][RHO];
        double p2  = U[k][j][i][MX1]*U[k][j][i][MX1] + 
          U[k][j][i][MX2]*U[k][j][i][MX2] + 
            U[k][j][i][MX3]*U[k][j][i][MX3];
        double rho_e =  U[k][j][i][ENG] - p2 / 2 / rho;
        
        /*update mass*/
        U[k][j][i][RHO] += Mj * rho / g_nnorm * abs(vz);
        double rhonew = U[k][j][i][RHO];
        g_energy_exchange[0] += Mj * rho / g_nnorm * abs(vz) * grid->dV[k][j][i];
        /*update energy*/
        U[k][j][i][ENG] += Fkin * rho / g_nnorm * abs(vz);
        g_energy_exchange[1] += Fkin * rho / g_nnorm * abs(vz) * grid->dV[k][j][i];
        /*update momentum*/
        double kick_vector[3], pj;
        
        kick_vector[0] = vx/r;
        kick_vector[1] = vy/r;
        kick_vector[2] = vz/r;
        
        pj = sqrt(2 * rhonew * (U[k][j][i][ENG] - rho_e)) - sqrt(p2); 

        U[k][j][i][MX1] += kick_vector[0] * pj;
        U[k][j][i][MX2] += kick_vector[1] * pj;
        U[k][j][i][MX3] += kick_vector[2] * pj;
          
        //d->Vc[RHO][k][j][i] += Mj / grid->dV[k][j][i] / count_all;
        //d->Vc[VX1][k][j][i] += Mj / grid->dV[k][j][i] / count_all * vx / r * Vj;
        //d->Vc[VX2][k][j][i] += Mj / grid->dV[k][j][i] / count_all * vy / r * Vj;
        //d->Vc[VX3][k][j][i] += Mj / grid->dV[k][j][i] / count_all * vz / r * Vj;
        //d->Vc[PRS][k][j][i] += 0;
        //d->flag[k][j][i] |= FLAG_INTERNAL_BOUNDARY;
      }
    }
  }
  MPI_Allreduce(g_energy_exchange, g_energy_exchangeAll, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if(g_intStage > 1)
    print("JETS: Mass given by jets = %e, Energy given by jets = %e\n", g_energy_exchangeAll[0] / 4. / (Pj*g_time/Vj/Vj),  g_energy_exchangeAll[1] / 2. / (Pj*g_time));
}

#endif