import numpy as np
from pylab import *
from scipy.spatial import cKDTree
from matplotlib import colors

#Used to read snap files
import h5py

UnitMass = 1.989e39
UnitLength = 3.086e21
UnitVel = 1.e5
UnitTime = UnitLength/UnitVel
UnitDensity = UnitMass/UnitLength**3.
UnitEnergy = UnitMass*UnitVel**2.
UnitPressure = UnitEnergy / UnitLength**3.

Grav = 6.6742e-8
CLIGHT = 3.e10
PROTONMASS = 1.6726e-24
BOLTZMANN = 1.38065e-16
THOMPSON = 6.65e-25
PI = np.pi
HYDROGEN_MASSFRAC = 0.6
GAMMA_MINUS1 = 5./3. - 1.
KPC = 3.086e21 

Nsnap = 20
snap = "./output/data.00" + str(Nsnap) + ".dbl.h5" # snapshot location
dim = 600 # x and y dimension of slice 

def getParticlesInSlice(pos, width, height, Xpixels, Ypixels, unique=True):
    xa, ya, za = pos.T
    Xmin = -width/2
    Xmax = width/2 
    Ymin = -height/2
    Ymax = height/2
    dx = (Xmax-Xmin)/float(Xpixels)
    dy = (Ymax-Ymin)/float(Ypixels)
    x = np.linspace(Xmin+dx/2., Xmax-dx/2., Xpixels)
    y = np.linspace(Ymin+dy/2., Ymax-dy/2., Ypixels)
    grid_particles = np.dstack((xa.ravel(), ya.ravel(), za.ravel()))[0]
    gas_tree = cKDTree(grid_particles)
    X,Y,Z = np.meshgrid(x,y,0)
    grid_points = np.dstack((X.ravel(),Y.ravel(),Z.ravel()))[0]
    rp, loc = gas_tree.query(list(grid_points), k=1)
       
    return np.unique(loc) if unique == True else loc

def generateSlice(quant, pos, width, height, Xpixels, Ypixels):
    loc = getParticlesInSlice(pos, width, height, Xpixels, Ypixels, False)
    image = np.reshape(quant[loc], [Xpixels, Ypixels])
    
    return image

##############################################
# READ IN DETAILS FROM SNAPSHOT
# REPLACE WITH OWN READ ROUTINES
f = h5py.File(snap, 'r+')

x_coord    = np.array(f["cell_coords"]["X"], dtype = float) - 150
y_coord    = np.array(f["cell_coords"]["Y"], dtype = float) - 150
z_coord    = np.array(f["cell_coords"]["Z"], dtype = float) - 300
#velocity_x = np.array(f["Timestep_"+str(Nsnap)]["vars"]["vx1"], dtype = float)
#velocity_y = np.array(f["Timestep_"+str(Nsnap)]["vars"]["vx2"], dtype = float)
#velocity_z = np.array(f["Timestep_"+str(Nsnap)]["vars"]["vx3"], dtype = float)
rho        = np.array(f["Timestep_"+str(Nsnap)]["vars"]["rho"], dtype = float)
prs        = np.array(f["Timestep_"+str(Nsnap)]["vars"]["prs"], dtype = float)

x        = x_coord.flatten()
y        = y_coord.flatten()
z        = z_coord.flatten()
#vx       = velocity_x.flatten()
#vy       = velocity_y.flatten()
#vz       = velocity_z.flatten()
rhog     = rho.flatten()
prsg     = prs.flatten()
u        = prsg / rhog / GAMMA_MINUS1

del x_coord, y_coord, z_coord, rho, prs

##############################################
rhog *= UnitDensity
u    *= UnitEnergy / UnitMass
T     = GAMMA_MINUS1 * u * PROTONMASS * 0.6 / BOLTZMANN


r  = np.sqrt(x**2 + y**2 + z**2)
#vr = (x*vx + y*vy + z*vz)/r


hdim = dim / 2
#x, y, z = posg.T
posg1 = np.array([y, z, x]).T

sliceRho = generateSlice(T, posg1, dim/2, dim, 1024, 1024)

norm=colors.TwoSlopeNorm(vcenter=0.)

#imshow(sliceRho, origin='lower', extent=[-hdim, hdim, -hdim, hdim])
imshow(log10(sliceRho), origin='lower', extent=[-hdim/2, hdim/2, -hdim, hdim], cmap="plasma", vmin=7, vmax=10)
plt.ylabel('x (kpc)', fontsize=28)
plt.xlabel('y (kpc)', fontsize=28)
plt.xticks(fontsize=18)
plt.yticks(fontsize=20)
ax = plt.gca()

#hide x-axis
ax.get_xaxis().set_visible(False)

cbar = plt.colorbar()
cbar.set_label(label='log[T (K)]',size=20,weight='bold')
ticklabs = cbar.ax.get_yticklabels()
cbar.ax.set_yticklabels(ticklabs, fontsize=20)
#plt.colorbar(label='log[Density= (g/cm^3)]')
show()
