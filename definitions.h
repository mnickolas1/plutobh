#define  PHYSICS                        HD
#define  DIMENSIONS                     3
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     NO
#define  COOLING                        NO
#define  RECONSTRUCTION                 LINEAR
#define  TIME_STEPPING                  RK2
#define  NTRACER                        1
#define  PARTICLES                      PARTICLES_JETS
#define  USER_DEF_PARAMETERS            5

/* -- physics dependent declarations -- */

#define  EOS                            IDEAL
#define  ENTROPY_SWITCH                 NO
#define  RADIATION                      NO
#define  DIVB_CONTROL                   NO

/* -- user-defined parameters (labels) -- */

#define  PJET                           0
#define  MJET                           1
#define  VJET                           2
#define  BH_DES_NGB_MASS                3  
#define  BH_MAX_NGB_MASS_DEVIATION      4

/* [Beg] user-defined constants (do not change this line) */

#define  UNIT_DENSITY                   6.768e-26
#define  UNIT_LENGTH                    3.086e21 
#define  UNIT_VELOCITY                  1.e5
#define  SHOCK_FLATTENING               MULTID

/* [End] user-defined constants (do not change this line) */
