/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief File containing functions for updating jet particles.
  
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

int Particles_JETS_Zone(double *x, Grid *grid)
{
  int nd;
  DIM_LOOP(nd) {  
      if (x[nd] < grid->xbeg[nd] || x[nd] >= grid->xend[nd])
    return 0;
  }
  
  return 1;
}

/* ********************************************************************* */
void Particles_JETS_Update(Data *data, double dt, Grid *grid)

/* *********************************************************************** */
{
  particleNode *CurNode;
  Particle *p;
  
  PARTICLES_LOOP(CurNode, data->PHead){
    p = &(CurNode->p);
    
    if(p->color > 0) continue;

    p->coord[IDIR] += p->speed[IDIR] * dt;
    p->coord[JDIR] += p->speed[JDIR] * dt;
    p->coord[KDIR] += p->speed[KDIR] * dt;
    } 

  Particles_Boundary(data, grid);
  Particles_BoundaryExchange(data, grid);
}

/* ********************************************************************* */
void Particles_JETS_Color(Data *data)

/* *********************************************************************** */
{
  int prank_feed = 0;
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
        p_feedback_flag = 1;
        prank_feed = prank; 
        printLog("\n(step:%d || t = %10.4e) JETS: Destroying Particles\n\n", g_stepNumber, g_time);
        }
    } 

    else
      p->color = 2;
  }

  MPI_Bcast(p_feedback_flag, 1, MPI_INT, prank_feed, MPI_COMM_WORLD);
}

void Particles_JETS_Destroy(Data *data, Grid *grid)
{
  particleNode *curr = data->PHead, *next;
  Particle *p;

  while (curr != NULL){
      p    = &(curr->p);  
      next = curr->next; 
      if (p->color == 2) Particles_Destroy (curr,data);
      curr = next;
  }
}