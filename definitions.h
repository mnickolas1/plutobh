#define  PHYSICS                        HD
#define  DIMENSIONS                     3
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     NO
#define  COOLING                        NO
#define  RECONSTRUCTION                 LINEAR
#define  TIME_STEPPING                  RK2
#define  NTRACER                        0
#define  PARTICLES                      NO
#define  USER_DEF_PARAMETERS            3

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            IDEAL
#define  ENTROPY_SWITCH                 NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      NO
#define  ROTATING_FRAME                 NO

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
#define  INTERNAL_BOUNDARY              YES

/* [End] user-defined constants (do not change this line) */
