import numpy as np
from matplotlib import pyplot as plt
from matplotlib import cm
from matplotlib import ticker
import h5py
from scipy.optimize import curve_fit, newton
from scipy.signal import find_peaks
from scipy.integrate import cumulative_trapezoid


### Load HDF File
Output_1 = h5py.File('../HDF_Files/BMTest_N64_K0p2_nparam5p0_eps1e-2.hdf5', 'r')

# Load solution data
soln = Output_1['Patch_1/Solution_Array'][:,:,:,:].transpose(0, 1, 3, 2)

### Load auxiliary variables
aux = Output_1['Aux'][:]
K = aux[0]
n = aux[1]

print(f"K = {K}")
print(f'n = {n}')

### Load time data and computational coordinates 
t = Output_1['Time'][:]
x_coords = Output_1['x_coordinates'][:,:].T
y_coords = Output_1['y_coordinates'][:,:].T

Nx = np.shape(x_coords)[0]
Ny = np.shape(x_coords)[1]


### Compute spatial step
dx = np.abs(x_coords[2,1]-x_coords[1,1])
dy = np.abs(y_coords[1,2]-y_coords[1,1])

print(np.shape(soln))
        
#------------------------------------------
# Load Variables
#------------------------------------------
e11 = soln[:,0,:,:]
e12 = soln[:,1,:,:]
e13 = soln[:,2,:,:]
e21 = soln[:,3,:,:]
e22 = soln[:,4,:,:]
e23 = soln[:,5,:,:]
e33 = soln[:,6,:,:]
sigma_plus = soln[:,7,:,:]
sigma_minus = soln[:,8,:,:]
sigma_times = soln[:,9,:,:]
sigma2 = soln[:,10,:,:]
sigma3 = soln[:,11,:,:]
ahat1 = soln[:,12,:,:]
ahat2 = soln[:,13,:,:]
H = soln[:,14,:,:]
nhat = soln[:,15,:,:]
n_plus = soln[:,16,:,:]
n_times = soln[:,17,:,:]
T_00 = soln[:,18,:,:]
T_01 = soln[:,19,:,:]
T_02 = soln[:,20,:,:]
T_03 = soln[:,21,:,:]
alpha = soln[:,22,:,:]
udot1 = soln[:,23,:,:]
udot2 = soln[:,24,:,:]

# H value if CMC slicing used:
# tau = np.exp(-3/4*t)
# tau = 1/(t**2)
# for i in range(np.shape(t)[0]):
#     H[i,:,:] = 1/3*tau[i]


#--------------------------------------------
# Plotting Commands
#-------------------------------------------
# plt.rcParams.update({"text.usetex": True,
#     "font.family": "serif",
#     "font.serif": "Computer Modern",
#     "savefig.bbox": "tight",
#     "savefig.format": "pdf"})
# plt.rc('font', size=15)


#-----------------------------------------
# Compute norms
#-----------------------------------------
def Dx(f,dx,direc):
    """ This function calculates the first derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    if direc == 1:
        # Interior points
        df[2:n-2,:] = (1/12*f[0:n-4,:]-2/3*f[1:n-3,:]+2/3*f[3:n-1,:]-1/12*f[4:n,:])/(h)
        
        # One-sided difference at boundaries
        df[0,:] = (-25/12*f[0,:] + 4*f[1,:] - 3*f[2,:] + 4/3*f[3,:] -1/4*f[4,:])/(h)
        df[1,:] = (-25/12*f[1,:] + 4*f[2,:] - 3*f[3,:] + 4/3*f[4,:] -1/4*f[5,:])/(h)

        df[-1,:] = (25/12*f[-1,:] - 4*f[-2,:] + 3*f[-3,:] - 4/3*f[-4,:] +1/4*f[-5,:])/(h)
        df[-2,:] = (25/12*f[-2,:] - 4*f[-3,:] + 3*f[-4,:] - 4/3*f[-5,:] +1/4*f[-6,:])/(h)

    elif direc == 2:
        # Interior points
        df[:,2:n-2] = (1/12*f[:,0:n-4]-2/3*f[:,1:n-3]+2/3*f[:,3:n-1]-1/12*f[:,4:n])/(h)
        
        # One-sided difference at boundaries
        df[:,0] = (-25/12*f[:,0] + 4*f[:,1] - 3*f[:,2] + 4/3*f[:,3] -1/4*f[:,4])/(h)
        df[:,1] = (-25/12*f[:,1] + 4*f[:,2] - 3*f[:,3] + 4/3*f[:,4] -1/4*f[:,5])/(h)

        df[:,-1] = (25/12*f[:,-1] - 4*f[:,-2] + 3*f[:,-3] - 4/3*f[:,-4] +1/4*f[:,-5])/(h)
        df[:,-2] = (25/12*f[:,-2] - 4*f[:,-3] + 3*f[:,-4] - 4/3*f[:,-5] +1/4*f[:,-6])/(h)

    
    return df

def Dx2(f,dx,direc):
    """ This function calculates the second derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    if direc == 1:
        # Interior points
        df[2:n-2,:] = (-1/12*f[0:n-4,:]+4/3*f[1:n-3,:]-5/2*f[2:n-2]+4/3*f[3:n-1,:]-1/12*f[4:n,:])/(h**2)
        
        # One-sided difference at boundaries
        df[0,:] = (15/4*f[0,:] -77/6*f[1,:] +107/6*f[2,:] -13*f[3,:] +61/12*f[4,:] -5/6*f[5,:])/(h**2)
        df[1,:] = (15/4*f[1,:] -77/6*f[2,:] +107/6*f[3,:] -13*f[4,:] +61/12*f[5,:] -5/6*f[6,:])/(h**2)

        df[-1,:] = (15/4*f[-1,:] -77/6*f[-2,:] +107/6*f[-3,:] -13*f[-4,:] +61/12*f[-5,:] -5/6*f[-6,:])/(h**2)
        df[-2,:] = (15/4*f[-2,:] -77/6*f[-3,:] +107/6*f[-4,:] -13*f[-5,:] +61/12*f[-6,:] -5/6*f[-7,:])/(h**2)

    elif direc == 2:
        # Interior points
        df[:,2:n-2] = (-1/12*f[:,0:n-4]+4/3*f[:,1:n-3]-5/2*f[:,2:n-2]+4/3*f[:,3:n-1]-1/12*f[:,4:n])/(h**2)
        
        # One-sided difference at boundaries
        df[:,0] = (15/4*f[:,0] -77/6*f[:,1] +107/6*f[:,2] -13*f[:,3] +61/12*f[:,4] -5/6*f[:,5])/(h**2)
        df[:,1] = (15/4*f[:,1] -77/6*f[:,2] +107/6*f[:,3] -13*f[:,4] +61/12*f[:,5] -5/6*f[:,6])/(h**2)

        df[:,-1] = (15/4*f[:,-1] -77/6*f[:,-2] +107/6*f[:,-3] -13*f[:,-4] +61/12*f[:,-5] -5/6*f[:,-6])/(h**2)
        df[:,-2] = (15/4*f[:,-2] -77/6*f[:,-3] +107/6*f[:,-4] -13*f[:,-5] +61/12*f[:,-6] -5/6*f[:,-7])/(h**2)

    
    return df

def Dx3(f,dx,direc):
    """ This function calculates the third derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    if direc == 1:
        # Interior points
        df[3:n-3,:] = (1/8*f[0:n-6,:]-1*f[1:n-5,:]+13/8*f[2:n-4,:]\
                    -13/8*f[4:n-2,:]+1*f[5:n-1,:]-1/8*f[6:n,:])/(h**3)
        
        # One-sided difference at boundaries
        df[0,:] = (-49/8*f[0,:] + 29*f[1,:] - 461/8*f[2,:] + 62*f[3,:] -307/8*f[4,:] + 13*f[5,:] - 15/8*f[6,:])/(h**3)
        df[1,:] = (-49/8*f[1,:] + 29*f[2,:] - 461/8*f[3,:] + 62*f[4,:] -307/8*f[5,:] + 13*f[6,:] - 15/8*f[7,:])/(h**3)
        df[2,:] = (-49/8*f[2,:] + 29*f[3,:] - 461/8*f[4,:] + 62*f[5,:] -307/8*f[6,:] + 13*f[7,:] - 15/8*f[8,:])/(h**3)

        df[-1,:] = (49/8*f[-1,:] - 29*f[-2,:] + 461/8*f[-3,:] - 62*f[-4,:] + 307/8*f[-5,:] - 13*f[-6,:] + 15/8*f[-7,:])/(h**3)
        df[-2,:] = (49/8*f[-2,:] - 29*f[-3,:] + 461/8*f[-4,:] - 62*f[-5,:] + 307/8*f[-6,:] - 13*f[-7,:] + 15/8*f[-8,:])/(h**3)
        df[-3,:] = (49/8*f[-3,:] - 29*f[-4,:] + 461/8*f[-5,:] - 62*f[-6,:] + 307/8*f[-7,:] - 13*f[-8,:] + 15/8*f[-9,:])/(h**3)

    elif direc == 2:
        # Interior points
        df[:,3:n-3] = (1/8*f[:,0:n-6]-1*f[:,1:n-5]+13/8*f[:,2:n-4]\
                    -13/8*f[:,4:n-2]+1*f[:,5:n-1]-1/8*f[:,6:n])/(h**3)
        
        # One-sided difference at boundaries
        df[:,0] = (-49/8*f[:,0] + 29*f[:,1] - 461/8*f[:,2] + 62*f[:,3] -307/8*f[:,4] + 13*f[:,5] - 15/8*f[:,6])/(h**3)
        df[:,1] = (-49/8*f[:,1] + 29*f[:,2] - 461/8*f[:,3] + 62*f[:,4] -307/8*f[:,5] + 13*f[:,6] - 15/8*f[:,7])/(h**3)
        df[:,2] = (-49/8*f[:,2] + 29*f[:,3] - 461/8*f[:,4] + 62*f[:,5] -307/8*f[:,6] + 13*f[:,7] - 15/8*f[:,8])/(h**3)

        df[:,-1] = (49/8*f[:,-1] - 29*f[:,-2] + 461/8*f[:,-3] - 62*f[:,-4] + 307/8*f[:,-5] - 13*f[:,-6] + 15/8*f[:,-7])/(h**3)
        df[:,-2] = (49/8*f[:,-2] - 29*f[:,-3] + 461/8*f[:,-4] - 62*f[:,-5] + 307/8*f[:,-6] - 13*f[:,-7] + 15/8*f[:,-8])/(h**3)
        df[:,-3] = (49/8*f[:,-3] - 29*f[:,-4] + 461/8*f[:,-5] - 62*f[:,-6] + 307/8*f[:,-7] - 13*f[:,-8] + 15/8*f[:,-9])/(h**3)

    
    return df

def e1(f,e11,e12,dx):

    df = np.zeros_like(f)

    df = e11*Dx(f,dx,1) + e12*Dx(f,dx,2)

    return df

def e2(f,e21,e22,dx):

    df = np.zeros_like(f)

    df = e21*Dx(f,dx,1) + e22*Dx(f,dx,2)

    return df

def compute_integral_abs(f,dx):
    int_norm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        int_norm[i]= np.abs(dx**2*np.sum(f[i,:,:]))
    return int_norm

def computel2norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        l2norm[i]= np.sqrt(dx**2*np.sum(f[i,:,:]**2))
    return l2norm

def computel1norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L1 norm at timestep i"""
    l1norm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        l1norm[i] = dx**2*np.sum(np.abs(f[i,:,:]))
    return l1norm

def computelinfnorm(f):
    """This function outputs a vector whose 
    ith entry is the L infinity norm at timestep i"""
    linfnorm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        linfnorm[i] = np.max(np.abs(f[i,:,:]))
    return linfnorm


def computeH1norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        l2norm[i]= np.sqrt(dx**2*np.sum(Dx(f[i,:,:],dx,1)**2 + Dx(f[i,:,:],dx,2)**2))
    return l2norm

def computeH2norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        l2norm[i]= np.sqrt(dx**2*np.sum(Dx2(f[i,:,:],dx,1)**2 + Dx2(f[i,:,:],dx,2)**2))
    return l2norm


def computeH3norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        l2norm[i]= np.sqrt(dx**2*np.sum(Dx3(f[i,:,:],dx,1)**2 + Dx3(f[i,:,:],dx,2)**2))
    return l2norm


#------------------------------------------------------
# Recover Primitive Fluid Variables, Compute T_{AB}
#------------------------------------------------------

nu1 = np.zeros_like(T_00)
nu2 = np.zeros_like(T_00)
nu3 = np.zeros_like(T_00)
rho = np.zeros_like(T_00)
Gamma2 = np.zeros_like(T_00)
p_init = np.ones_like(rho[0,:,:])
for i in range(np.shape(t)[0]):

    Gamma2_star = lambda p: 1/(1 - (T_01[i,:,:]**2 + T_02[i,:,:]**2 + T_03[i,:,:]**2)/(T_00[i,:,:] + p)**2)
    mu_star = lambda p: (T_00[i,:,:]+p*(1-Gamma2_star(p)))/Gamma2_star(p)

    p_func = lambda p: p - K*mu_star(p)**((n+1)/n)

    Dp_func = lambda p: 1 - (K*(n +1.0)/(n)*mu_star(p)**(1.0/n)*(T_01[i,:,:]**2 + T_02[i,:,:]**2 + T_03[i,:,:]**2))/((T_00[i,:,:] + p)**(2.0))

        
    p = newton(p_func,p_init,Dp_func)

    nu1[i,:] = T_01[i,:]/(T_00[i,:] + p)
    nu2[i,:] = T_02[i,:]/(T_00[i,:] + p)
    nu3[i,:] = T_03[i,:]/(T_00[i,:] + p)

    Gamma2[i,:] = 1/(1-nu1[i,:]**2 - nu2[i,:,:]**2 - nu3[i,:,:]**2)

    rho[i,:] = (T_00[i,:,:] +p*(1-Gamma2[i,:,:]))/Gamma2[i,:,:]

    p_init = K*rho[i,:]**((n+1)/n)


pressure = K*rho**((n+1)/n)
T_11 = (rho + pressure)*Gamma2*nu1**2 + pressure
T_12 = (rho + pressure)*Gamma2*nu1*nu2
T_13 = (rho + pressure)*Gamma2*nu1*nu3 
T_22 = (rho + pressure)*Gamma2*nu2**2 + pressure
T_23 = (rho + pressure)*Gamma2*nu2*nu3 
T_33 = (rho + pressure)*Gamma2*nu3**2 + pressure


#---------------------------------------------------------
# Compute Spatial Ricci Scalar and Sigma_{AB}Sigma^{AB}
#--------------------------------------------------------
sigma_scalar = 0.5*(6*(sigma_plus**2 + sigma_minus**2 \
                  + sigma_times**2 + sigma2**2 + sigma3**2)) 

ricci_scalar_3 = np.zeros_like(soln[:,0,:,:])
max_frame_comp = np.zeros_like(soln[:,0,:,:])
S_11 = np.zeros_like(soln[:,0,:,:])
S_12 = np.zeros_like(soln[:,0,:,:])
S_13 = np.zeros_like(soln[:,0,:,:])
S_22 = np.zeros_like(soln[:,0,:,:])
S_23 = np.zeros_like(soln[:,0,:,:])
S_33 = np.zeros_like(soln[:,0,:,:])
E_11 = np.zeros_like(soln[:,0,:,:])
E_12 = np.zeros_like(soln[:,0,:,:])
E_13 = np.zeros_like(soln[:,0,:,:])
E_22 = np.zeros_like(soln[:,0,:,:])
E_23 = np.zeros_like(soln[:,0,:,:])
E_33 = np.zeros_like(soln[:,0,:,:])
H_11 = np.zeros_like(soln[:,0,:,:])
H_12 = np.zeros_like(soln[:,0,:,:])
H_13 = np.zeros_like(soln[:,0,:,:])
H_22 = np.zeros_like(soln[:,0,:,:])
H_23 = np.zeros_like(soln[:,0,:,:])
H_33 = np.zeros_like(soln[:,0,:,:])
kretschmann_scalar_3 = np.zeros_like(soln[:,0,:,:])
kretschmann_scalar_3_normalised = np.zeros_like(soln[:,0,:,:])
C_H = np.zeros_like(soln[:,0,:,:])
spatial_det = np.zeros_like(soln[:,0,:,:])
H_EW_norm = np.zeros_like(soln[:,0,:,:])
T_00_EW_norm = np.zeros_like(soln[:,0,:,:])
for i in range(np.shape(t)[0]):


    #------------------------- Spatial Curvature Components -------------------------------
    ricci_scalar_3[i,:,:] = 4*np.sqrt(3)*(e11[i,:,:]*Dx(ahat1[i,:,:],dx,1) + e12[i,:,:]*Dx(ahat1[i,:,:],dx,2)) \
                            + 4*np.sqrt(3)*(e21[i,:,:]*Dx(ahat2[i,:,:],dx,1) + e22[i,:,:]*Dx(ahat2[i,:,:],dx,2)) \
                            - 18*(ahat1[i,:,:]**2 + ahat2[i,:,:]**2) - 6*(nhat[i,:,:]**2 + n_plus[i,:,:]**2 + n_times[i,:,:]**2)

    S_11[i,:,:] = 2*np.sqrt(3)/3*(e11[i,:,:]*Dx(ahat1[i,:,:],dx,1) + e12[i,:,:]*Dx(ahat1[i,:,:],dx,2)) \
                - np.sqrt(3)/3*(e21[i,:,:]*Dx(ahat2[i,:,:],dx,1) + e22[i,:,:]*Dx(ahat2[i,:,:],dx,2)) \
                -np.sqrt(3)*(e21[i,:,:]*Dx(nhat[i,:,:],dx,1) + e22[i,:,:]*Dx(nhat[i,:,:],dx,2) )\
                +6*ahat2[i,:,:]*nhat[i,:,:] - 4*(n_times[i,:,:]**2 + n_plus[i,:,:]**2) + 2*nhat[i,:,:]**2

    S_12[i,:,:] = np.sqrt(3)/2*(e11[i,:,:]*Dx(ahat2[i,:,:],dx,1) + e12[i,:,:]*Dx(ahat2[i,:,:],dx,2) + \
                                e21[i,:,:]*Dx(ahat1[i,:,:],dx,1) + e22[i,:,:]*Dx(ahat1[i,:,:],dx,2) + \
                                e11[i,:,:]*Dx(nhat[i,:,:],dx,1) + e12[i,:,:]*Dx(nhat[i,:,:],dx,2) - \
                                e21[i,:,:]*Dx(n_times[i,:,:],dx,1) - e22[i,:,:]*Dx(n_times[i,:,:],dx,2)) \
                -3*ahat1[i,:,:]*nhat[i,:,:] + 3*ahat2[i,:,:]*n_times[i,:,:] + 6*nhat[i,:,:]*n_times[i,:,:]

    S_13[i,:,:] = -np.sqrt(3)*(e21[i,:,:]*Dx(n_plus[i,:,:],dx,1) + e22[i,:,:]*Dx(n_plus[i,:,:],dx,2)) \
                + 6*ahat2[i,:,:]*n_plus[i,:,:] + 6*nhat[i,:,:]*n_plus[i,:,:]

    S_22[i,:,:] = 2*np.sqrt(3)/3*(e21[i,:,:]*Dx(ahat2[i,:,:],dx,1) + e22[i,:,:]*Dx(ahat2[i,:,:],dx,2)) \
                - np.sqrt(3)/3*(e11[i,:,:]*Dx(ahat1[i,:,:],dx,1) + e12[i,:,:]*Dx(ahat1[i,:,:],dx,2)) \
                +np.sqrt(3)*(e11[i,:,:]*Dx(n_times[i,:,:],dx,1) + e12[i,:,:]*Dx(n_times[i,:,:],dx,2)) \
                -6*ahat1[i,:,:]*n_times[i,:,:] - 4*(n_plus[i,:,:]**2 + nhat[i,:,:]**2) + 2*n_times[i,:,:]**2

    S_23[i,:,:] = np.sqrt(3)*(e11[i,:,:]*Dx(n_plus[i,:,:],dx,1) + e12[i,:,:]*Dx(n_plus[i,:,:],dx,2)) \
                - 6*ahat1[i,:,:]*n_plus[i,:,:] + 6*n_times[i,:,:]*n_plus[i,:,:]

    S_33[i,:,:] = -np.sqrt(3)/3*(e11[i,:,:]*Dx(ahat1[i,:,:],dx,1) + e12[i,:,:]*Dx(ahat1[i,:,:],dx,2) \
                                + e21[i,:,:]*Dx(ahat2[i,:,:],dx,1) + e22[i,:,:]*Dx(ahat2[i,:,:],dx,2))\
                + np.sqrt(3)*(-e11[i,:,:]*Dx(n_times[i,:,:],dx,1) - e12[i,:,:]*Dx(n_times[i,:,:],dx,2) \
                          +  e21[i,:,:]*Dx(nhat[i,:,:],dx,1) + e22[i,:,:]*Dx(nhat[i,:,:],dx,2)) \
                + 6*ahat1[i,:,:]*n_times[i,:,:] - 6*ahat2[i,:,:]*nhat[i,:,:] \
                + 8*n_plus[i,:,:]**2 + 2*(nhat[i,:,:]**2 + n_times[i,:,:]**2)



    #------------------------- Electric Weyl Tensor Components -------------------------------


    E_11[i,:,:] = -2*H[i,:,:]*sigma_plus[i,:,:] - (4*sigma_plus[i,:,:]**2 + 3*sigma3[i,:,:]**2 + 3*sigma2[i,:,:]**2 - 2/3*sigma_scalar[i,:,:])\
                    + S_11[i,:,:] - 0.5*(2/3*T_11[i,:,:] - 1/3*T_22[i,:,:] - 1/3*T_33[i,:,:])

    E_12[i,:,:] = np.sqrt(3)*H[i,:,:]*sigma3[i,:,:] - (-2*np.sqrt(3)*sigma_plus[i,:,:]*sigma3[i,:,:] \
                + np.sqrt(3)*sigma3[i,:,:]*(sigma_plus[i,:,:] + np.sqrt(3)*sigma_minus[i,:,:]) + 3*sigma2[i,:,:]*sigma_times[i,:,:]) + S_12[i,:,:] - 0.5*T_12[i,:,:]

    E_13[i,:,:] = np.sqrt(3)*H[i,:,:]*sigma2[i,:,:] - ( -2*np.sqrt(3)*sigma_plus[i,:,:]*sigma2[i,:,:] + 3*sigma3[i,:,:]*sigma_times[i,:,:] \
                    +np.sqrt(3)*sigma2[i,:,:]*(sigma_plus[i,:,:] - np.sqrt(3)*sigma_minus[i,:,:])) + S_13[i,:,:] - 0.5*T_13[i,:,:]

    E_22[i,:,:] = H[i,:,:]*(sigma_plus[i,:,:] + np.sqrt(3)*sigma_minus[i,:,:]) - (3*sigma3[i,:,:]**2 \
                    + (sigma_plus[i,:,:] + np.sqrt(3)*sigma_minus[i,:,:])**2 + 3*sigma_times[i,:,:]**2  -2/3*sigma_scalar[i,:,:]) \
                    + S_22[i,:,:] - 0.5*(2/3*T_22[i,:,:] - 1/3*T_11[i,:,:] - 1/3*T_33[i,:,:])

    E_23[i,:,:] = np.sqrt(3)*H[i,:,:]*sigma_times[i,:,:] - (3*sigma2[i,:,:]*sigma3[i,:,:] + 2*np.sqrt(3)*sigma_plus[i,:,:]*sigma_times[i,:,:])\
                    +S_23[i,:,:] - 0.5*T_23[i,:,:]

    E_33[i,:,:] = H[i,:,:]*(sigma_plus[i,:,:] - np.sqrt(3)*sigma_minus[i,:,:]) - (3*sigma2[i,:,:]**2 + 3*sigma_times[i,:,:]**2 \
                   + (sigma_plus[i,:,:] - np.sqrt(3)*sigma_minus[i,:,:])**2 - 2/3*sigma_scalar[i,:,:]) + S_33[i,:,:] \
                    - 0.5*(2/3*T_33[i,:,:] - 1/3*T_11[i,:,:] - 1/3*T_22[i,:,:])


     #------------------------- Magnetic Weyl Tensor Components -------------------------------

    H_11[i,:,:] = np.sqrt(3)*e2(sigma2[i,:,:],e21[i,:,:],e22[i,:,:],dx) - 3*ahat2[i,:,:]*sigma2[i,:,:] - 3*nhat[i,:,:]*sigma2[i,:,:] + 6*n_times[i,:,:]*sigma_times[i,:,:] \
                    -6*n_plus[i,:,:]*sigma_minus[i,:,:]

    H_12[i,:,:] = -np.sqrt(3)/2*e1(sigma2[i,:,:],e11[i,:,:],e12[i,:,:],dx) + np.sqrt(3)/2*e2(sigma_times[i,:,:],e21[i,:,:],e22[i,:,:],dx) + 3/2*ahat1[i,:,:]*sigma2[i,:,:] \
                    -3/2*ahat2[i,:,:]*sigma_times[i,:,:] - 9/2*sigma2[i,:,:]*n_times[i,:,:] - 9/2*sigma_times[i,:,:]*nhat[i,:,:] + 3*n_plus[i,:,:]*sigma3[i,:,:]

    H_13[i,:,:] = np.sqrt(3)/2*e1(sigma3[i,:,:],e11[i,:,:],e12[i,:,:],dx) + 3/2*e2(sigma_plus[i,:,:],e21[i,:,:],e22[i,:,:],dx) - np.sqrt(3)/2*e2(sigma_minus[i,:,:],e21[i,:,:],e22[i,:,:],dx)\
                -3/2*ahat1[i,:,:]*sigma3[i,:,:] - 3*np.sqrt(3)/2*ahat2[i,:,:]*sigma_plus[i,:,:] + 3/2*ahat2[i,:,:]*sigma_minus[i,:,:] + 3*np.sqrt(3)/2*sigma_plus[i,:,:]*nhat[i,:,:] \
                -9/2*sigma3[i,:,:]*n_times[i,:,:] - 6*sigma2[i,:,:]*n_plus[i,:,:] + 9/2*nhat[i,:,:]*sigma_minus[i,:,:]

    H_22[i,:,:] = -np.sqrt(3)*e1(sigma_times[i,:,:],e11[i,:,:],e12[i,:,:],dx) + 3*ahat1[i,:,:]*sigma_times[i,:,:] - 3*sigma_times[i,:,:]*n_times[i,:,:] + 6*nhat[i,:,:]*sigma2[i,:,:] \
                + 3*np.sqrt(3)*n_plus[i,:,:]*sigma_plus[i,:,:] - 3*n_plus[i,:,:]*sigma_minus[i,:,:]

    H_23[i,:,:] = np.sqrt(3)*e1(sigma_minus[i,:,:],e11[i,:,:],e12[i,:,:],dx) - np.sqrt(3)/2*e2(sigma3[i,:,:],e21[i,:,:],e22[i,:,:],dx) - 3*ahat1[i,:,:]*sigma_minus[i,:,:] + 3/2*ahat2[i,:,:]*sigma3[i,:,:] - 9/2*sigma3[i,:,:]*nhat[i,:,:] \
                    -3*np.sqrt(3)*n_times[i,:,:]*sigma_plus[i,:,:] - 6*n_plus[i,:,:]*sigma_times[i,:,:]

    H_33[i,:,:] = np.sqrt(3)*e1(sigma_times[i,:,:],e11[i,:,:],e12[i,:,:],dx) - np.sqrt(3)*e2(sigma2[i,:,:],e21[i,:,:],e22[i,:,:],dx) -3*ahat1[i,:,:]*sigma_times[i,:,:] \
                + 3*ahat2[i,:,:]*sigma2[i,:,:] - 3*sigma2[i,:,:]*nhat[i,:,:] - 3*sigma_times[i,:,:]*n_times[i,:,:] - 3*np.sqrt(3)*n_plus[i,:,:]*(sigma_plus[i,:,:] - np.sqrt(3)*sigma_minus[i,:,:])
    

    #------------------------- Hamiltonian Constraint -------------------------------

    C_H[i,:,:] = 4*np.sqrt(3)*e1(ahat1[i,:,:],e11[i,:,:],e12[i,:,:],dx) + 4*np.sqrt(3)*e2(ahat2[i,:,:],e21[i,:,:],e22[i,:,:],dx) + 6*H[i,:,:]**2 - 18*(ahat1[i,:,:]**2 + ahat2[i,:,:]**2) \
                        - 6*(nhat[i,:,:]**2 + n_times[i,:,:]**2 + n_plus[i,:,:]**2) - 6*(sigma_plus[i,:,:]**2 + sigma_minus[i,:,:]**2 + sigma2[i,:,:]**2 + sigma3[i,:,:]**2 + sigma_times[i,:,:]**2)\
                        - 2*T_00[i,:,:]


     #------------------------- Frame Components -------------------------------
    max_frame_comp[i,:,:] = np.maximum.reduce([np.abs(e11[i,:,:]),np.abs(e12[i,:,:]),np.abs(e13[i,:,:]),\
                                        np.abs(e21[i,:,:]),np.abs(e22[i,:,:]),np.abs(e23[i,:,:]),\
                                            np.abs(e33[i,:,:])])

     #------------------------- Spatial Determinant \sqrt{h} ------------------------------------------------------

    spatial_det[i,:,:] = 1/((e11[i,:,:]*e22[i,:,:]-e12[i,:,:]*e21[i,:,:])*e33[i,:,:])

     #------------------------- Ellis-Wainwright Close to FLRW Scalars (see eqn 2.58) -------------------------------

    H_EW_norm[i,:,:] = np.sqrt(e1(H[i,:,:],e11[i,:,:],e12[i,:,:],dx)**2 + e2(H[i,:,:],e21[i,:,:],e22[i,:,:],dx)**2)/H[i,:,:]**2

    T_00_EW_norm[i,:,:] = np.sqrt(e1(T_00[i,:,:],e11[i,:,:],e12[i,:,:],dx)**2 + e2(T_00[i,:,:],e21[i,:,:],e22[i,:,:],dx)**2)/(H[i,:,:]*T_00[i,:,:])


kretschmann_scalar_3 = 4*(S_11**2 + S_22**2 + S_33**2 + 2*S_12**2 + 2*S_13**2 + 2*S_23**2) + 1/3*ricci_scalar_3**2 

# E_EW_norm = np.sqrt(E_11**2 + 2*E_12**2 + 2*E_13**2 + E_22**2 + 2*E_23**2 + E_33**2)/H**2
E_weyl_norm = (E_11**2 + 2*E_12**2 + 2*E_13**2 + E_22**2 + 2*E_23**2 + E_33**2)/H**4
H_weyl_norm = (H_11**2 + 2*H_12**2 + 2*H_13**2 + H_22**2 + 2*H_23**2 + H_33**2)/H**4

Weyl_C_scalar = 8*(E_weyl_norm - H_weyl_norm)
Weyl_P_scalar = 16*(E_11*H_11 + 2*E_12*H_12 + 2*E_13*H_13 + E_22*H_22 + 2*E_23*H_23 + E_33*H_33)/H**4

kretschmann_scalar_3_normalised = kretschmann_scalar_3/(H**4)

# Hamiltonian_hubble = 1 + ricci_scalar_3/(6*H) - T_00/(3*H**2) - sigma_scalar/H

H_max = np.max(np.abs(H),axis=(1,2))[:]
H_max_int = cumulative_trapezoid(H_max,t,initial=0)
t_var = t


#-------------------------------------------------
#  Plot H1 norm decay of mu and nu
#--------------------------------------------------

#------- Least Squares Estimate for mu decay
# def model(t, log_a,b):
#     return log_a + b*t


# # # Initial guess for parameters
# x0 = [1,-2/3]
# H1_nu1 = computeH1norm(nu1,dx)
# H1_nu2 = computeH1norm(nu2,dx)
# H1_rho = computeH1norm(rho,dx)

# # # # Find peaks of mu norm decay
# # peaks_rho, properties = find_peaks(H1_rho, prominence=1e-6)

# # popt, pcov = curve_fit(model, t[peaks_rho[:]], (np.log(H1_rho))[peaks_rho[:]], p0=x0)
# # a_fit_rho, b_fit_rho = popt

# # # Find peaks of nu1 norm decay
# # peaks_nu1, properties = find_peaks(H1_nu1, prominence=1e-6)
# # popt, pcov = curve_fit(model, t[peaks_nu1[:]], (np.log(H1_nu1))[peaks_nu1[:]], p0=x0)
# # a_fit_nu1, b_fit_nu1 = popt

# # def sci_latex(x, decimals=2):
# #     """Format a number as LaTeX scientific notation, e.g. 2.34 \times 10^{-4}"""
# #     exp = int(np.floor(np.log10(abs(x))))
# #     coeff = x / 10**exp
# #     return rf'{coeff:.{decimals}f} \cdot 10^{{{exp}}}'

# plt.plot(t_var[:],H1_rho,color='tab:blue',label=r'$\|\rho\|_{\dot{H}^{s}}$')
# plt.plot(t_var[:],H1_nu1,color='tab:green',label=r'$\|\nu_{1}\|_{\dot{H}^{s}}$')
# plt.plot(t_var[:],H1_nu2,color='tab:orange',label=r'$\|\nu_{2}\|_{\dot{H}^{s}}$')
# # plt.plot(t_var[peaks_mu],H1_mu[peaks_mu],'x',color='tab:orange',label=r'Numerically Computed Peaks')
# # plt.plot(t_var[peaks_nu1],H1_nu1[peaks_nu1],'x',color='tab:orange')#,label=r'Numerically Computed Peaks')
# # plt.plot(t_var,np.exp(a_fit_mu + b_fit_mu*t_var),'-.',color='black',label=f'${sci_latex(np.exp(a_fit_mu))}e^{{{b_fit_mu:.3f} \\cdot t}}$')
# # plt.plot(t_var,np.exp(a_fit_nu1 + b_fit_nu1*t_var),'--',color='black',label=f'${sci_latex(np.exp(a_fit_nu1))}e^{{{b_fit_nu1:.3f} \\cdot t}}$')
# plt.legend()
# plt.yscale('log')
# plt.title(f'$N^{{2}}={Nx}^{{2}}, n = {n}, K = {K}$')
# plt.show()

    
# Compute max over domain
plt.figure(1)
plt.plot(t[:],np.max(np.abs(H),axis=(1,2))[:],label=r'$\max |H|$')
# plt.plot(t[:],np.min(np.abs(alpha),axis=(1,2))[:],'--',label=r'$\min |\alpha|$')
plt.plot(t_var[:],np.max(np.abs(2*sigma_scalar/(6*H**2)),axis=(1,2))[:],label=r'$\max |\sigma_{AB}\sigma^{AB}/(6H^2)|$')
# plt.plot(t_var[:],np.max(np.abs(H_EW_norm),axis=(1,2))[:],label=r'$\max |\nabla_{A}H|/H^{2}$')
# plt.plot(t_var[:],np.max(np.abs(T_00_EW_norm),axis=(1,2))[:],label=r'$\max |\nabla_{A}T_{00}|/(T_{00}*H)$')
plt.plot(t_var[:],np.max(np.abs(ricci_scalar_3/(6*H**2)),axis=(1,2))[:],label=r'$\max |{}^{(3)}R/(6H^2)|$')
plt.plot(t_var[:],np.max(np.abs(T_00/(3*H**2)),axis=(1,2))[:],label=r'$\max |T_{00}/(3H^2)|$')
# plt.plot(t_var[:],np.min(np.abs(T_00/(3*H**2)),axis=(1,2))[:],label=r'$\min |T_{00}/(3H^2)|$')
# plt.plot(t_var[:],np.max(np.abs(E_weyl_norm),axis=(1,2))[:],label=r'$\max |E_{AB}E^{AB}/(H^4)|$')
# plt.plot(t_var[:],np.max(np.abs(H_weyl_norm),axis=(1,2))[:],label=r'$\max |H_{AB}H^{AB}/(H^4)|$')
plt.plot(t_var[:],np.max(np.abs(Weyl_C_scalar),axis=(1,2))[:],label=r'$\max |\mathcal{C}/H^4|$')
plt.plot(t_var[:],np.max(np.abs(Weyl_P_scalar),axis=(1,2))[:],label=r'$\max |\mathcal{P}/(H^4)|$')
plt.plot(t_var[:],np.max(np.abs(kretschmann_scalar_3_normalised),axis=(1,2))[:],label=r'$\max |{}^{(3)}K/H^4|$')
# plt.plot(t[:],np.max(np.abs(-1 + T_00/(3*H**2) + 2*sigma_scalar/(6*H**2) - ricci_scalar_3/(6*H**2)),axis=(1,2))[:],label=r'$\max |C_{H}|$')
# plt.plot(t[:],np.max(np.abs(C_H/H**2),axis=(1,2))[:],label=r'$\max |C_{H}|$')
# plt.plot(t[:],np.max(np.abs(spatial_det),axis=(1,2))[:],label=r'$\max |\sqrt{h}|$')
plt.xlabel(r'$t$')
plt.yscale('log')
plt.legend()
plt.show()


# # Compute averages over domain
# plt.figure(2)
# plt.plot(t_var[:],compute_integral_abs(2*sigma_scalar/(6*H**2),dx)[:],label=r'$\max |\sigma_{AB}\sigma^{AB}/(6H^2)|$')
# plt.plot(t_var[:],compute_integral_abs(H_EW_norm,dx),label=r'$\max |\nabla_{A}H|/H^{2}$')
# plt.plot(t_var[:],compute_integral_abs(T_00_EW_norm,dx),label=r'$\max |\nabla_{A}T_{00}|/(T_{00}*H)$')
# plt.plot(t_var[:],compute_integral_abs(ricci_scalar_3/(6*H**2),dx),label=r'$\max |{}^{(3)}R/H^2|$')
# plt.plot(t_var[:],compute_integral_abs(T_00/(3*H**2),dx),label=r'$\max |T_{00}/(3H^2)|$')
# plt.plot(t_var[:],compute_integral_abs(E_weyl_norm,dx),label=r'$\max  |E_{AB}E^{AB}/(H^4)|$')
# plt.plot(t_var[:],compute_integral_abs(H_weyl_norm,dx),label=r'$\max |H_{AB}H^{AB}/(H^4)|$')
# plt.plot(t_var[:],compute_integral_abs(Weyl_C_scalar,dx),label=r'$\max |\mathcal{C}/H^4|$')
# plt.plot(t_var[:],compute_integral_abs(Weyl_P_scalar,dx),label=r'$\max |\mathcal{P}/(H^4)|$')
# # plt.plot(t[:],compute_integral_abs(kretschmann_scalar_3,dx),label=r'$\max |{}^{(3)}K|$')
# plt.plot(t_var[:],compute_integral_abs(kretschmann_scalar_3_normalised,dx),label=r'$\max |{}^{(3)}K/H^4|$')
# plt.xlabel(r'$t$')
# plt.yscale('log')
# plt.legend()


# # # Compute averages incuding spatial determinant over domain
# plt.figure(3)
# plt.plot(t_var[:],compute_integral_abs(2*sigma_scalar/(6*H**2)*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\sigma_{AB}\sigma^{AB}/(6H^2)|$')
# plt.plot(t_var[:],compute_integral_abs(H_EW_norm*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\nabla_{A}H|/H^{2}$')
# plt.plot(t_var[:],compute_integral_abs(T_00_EW_norm*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\nabla_{A}T_{00}|/(T_{00}*H)$')
# plt.plot(t_var[:],compute_integral_abs(ricci_scalar_3/(6*H**2)*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |{}^{(3)}R/H^2|$')
# plt.plot(t_var[:],compute_integral_abs(T_00/(3*H**2)*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |T_{00}/(3H^2)|$')
# plt.plot(t_var[:],compute_integral_abs(E_weyl_norm*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max  |E_{AB}E^{AB}/(H^4)|$')
# plt.plot(t_var[:],compute_integral_abs(H_weyl_norm*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |H_{AB}H^{AB}/(H^4)|$')
# plt.plot(t_var[:],compute_integral_abs(Weyl_C_scalar*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\mathcal{C}/H^4|$')
# plt.plot(t_var[:],compute_integral_abs(Weyl_P_scalar*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\mathcal{P}/(H^4)|$')
# # plt.plot(t[:],compute_integral_abs(kretschmann_scalar_3*spatial_det,dx),label=r'$\max |{}^{(3)}K|$')
# plt.plot(t_var[:],compute_integral_abs(kretschmann_scalar_3_normalised*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |{}^{(3)}K/H^4|$')
# plt.xlabel(r'$t$')
# plt.yscale('log')
# plt.legend()
# plt.show()




#------------------------------------------
# Contour Plot Animation
#------------------------------------------

# Calculate global min and max across all solutions and timesteps
# vmin = soln[:,:,var,:,:].min()
# vmax = soln[:,:,var,:,:].max()

# vmin = density_grad[:,:,:].min()
# vmax = density_grad[:,:,:].max()

# Create contour levels
# levels = np.linspace(vmin, vmax, 50)

# Create figure and axis
# fig, ax = plt.subplots()


# j = 0
# var = 19


# vmin = soln[:,var,:,:].min()
# vmax = soln[:,var,:,:].max()
# for i in range(0,np.shape(t)[0],1):
   
    
#     # Clear previous contour collections
#     # for coll in ax.collections:
#     #     coll.remove()

#     # vmin = soln[:,i,var,:,:].min()
#     # vmax = soln[:,i,var,:,:].max()

#     # vmin = prims[:,i,var,:,:].min()
#     # vmax = prims[:,i,var,:,:].max()

#     # vmin = density_grad[:,i,:,:].min()
#     # vmax = density_grad[:,i,:,:].max()    

#     # vmin = u_norm[:,i,:,:].min()
#     # vmax = u_norm[:,i,:,:].max()   
    

#     # Create contour levels
#     # levels = np.linspace(vmin, vmax, 120)
#     # levels = np.linspace(0.2, 3.0, 80)
#     # levels = np.linspace(-1, 1, 100)
#     # levels = np.linspace(0.0, 1.0, 200)

#     # "Conserved" Variables
#     plt.contour(x_coords,y_coords,T_00[i,:,:], levels=100)
#     # plt.contourf(x_coords,y_coords,nu_norm[i,:,:], levels=100)
#     # plt.contourf(x_coords,y_coords,nu1[i,:,:], levels=100)
#     # plt.contourf(x_coords,y_coords,nu2[i,:,:], levels=100)
#     # plt.contourf(x_coords,y_coords,density_grad[i,:,:], levels=100)
#     # plt.contourf(x_coords,y_coords,zeta[i,:,:], levels=300)


#     plt.title("t = " +str(t[i]))
#     plt.colorbar()
#     plt.draw()
#     plt.pause(0.01)
#     plt.cla()
#     plt.clf()



#------------------------------------------
# Contour Plot at Fixed timestep
#------------------------------------------

i = -1
# print(t[i])
# # var = 16
# fig, ax = plt.subplots()
# print(np.max(np.abs(soln[i,:,:,:])))


# Create contour levels
# vmin = soln[i,var,:,:].min()
# vmax = soln[i,var,:,:].max()
# vmin = density_grad[i,:,:].min()
# vmax = density_grad[i,:,:].max()
# levels = np.linspace(vmin, vmax, 350)
# levels = np.linspace(0.0, 1e4, 100)
# levels = np.linspace(-1.0, 1.0, 100)


# "Conserved" Variables
# plt.figure(1)
# plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[i,:,:]),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(sigma_scalar[i,:,:]),levels=100)
# # cnt = plt.contourf(x_coords,y_coords,rho[i,:,:]/np.max(rho[i,:,:]), levels=200)#,label='Zeta Density Grad')
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(r'Plot of ${}^{(3)}K/H^4$')
# # cnt.set_edgecolor("face")
# # plt.savefig(f'rho_t{t[i]:.2f}_GaussData.png', dpi=300)
# # plt.legend()

# plt.figure(2)
# plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[1000,:,:]),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[i,:,:]/np.max(kretschmann_scalar_3_normalised[0,:,:])),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(T_00_EW_norm[i,:,:]),levels=100)
# plt.colorbar()
# plt.title(r'Plot of $|\nabla_{a}T_{00}|/(H*T_{00})$')
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')

# plt.figure(3)
# plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[500,:,:]),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[i,:,:]/np.max(kretschmann_scalar_3_normalised[i,:,:])),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(H_EW_norm[i,:,:]),levels=100)
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(r'Plot of $|\nabla_{a}H|/H^2$')

# plt.figure(4)
# plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[0,:,:]),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[i,:,:]/np.max(kretschmann_scalar_3_normalised[i,:,:])),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(np.sqrt(sigma_scalar[i,:,:])/H[i,:,:]),levels=100)
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(r'Plot of $\sigma/H$')



# plt.show()




#-----------------------------------
# 3D Plot Animation
#-----------------------------------
var = 14
fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
skip = 2
for i in range(0,np.shape(t)[0],1):
    
        # CS = ax.plot_surface(x_coords[::skip,::skip],y_coords[::skip,::skip],e21[42,::skip,::skip]*Dx(alpha[42,::skip,::skip],dx,1)+e22[42,::skip,::skip]*Dx(alpha[42,::skip,::skip],dy,2), cmap=cm.coolwarm)
        CS = ax.plot_surface(x_coords[::skip,::skip],y_coords[::skip,::skip],T_01[i,::skip,::skip],cmap=cm.coolwarm)
        # ax.plot_surface(x_coords[::skip,::skip],y_coords[::skip,::skip],1.0/np.sqrt(1.0 - 0.2*np.sin(x_coords[::skip,::skip] - t[i])))
        # plt.colorbar()
        # ax.set_zlim(-0.1,0.1)
        plt.draw()
        plt.title(t[i])
        plt.pause(0.1)
        ax.cla()



#-----------------------------------
# 3D Plot Fixed Timestep
#-----------------------------------
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# i = -1
# var = 20
# # vmin = soln[i,var,:,:].min()
# # vmax = soln[i,var,:,:].max()
# # CS = ax.plot_surface(x_coords,y_coords,soln[0,i,var,:,:], cmap=cm.coolwarm)

# # CS = ax.plot_surface(x_coords,y_coords,prims[0,i,var,:,:], cmap=cm.coolwarm)

# # plt.figure(1)
# # CS = ax.plot_surface(x_coords,y_coords,density_grad[0,i,:,:], cmap=cm.coolwarm)

# # CS = ax.plot_surface(x_coords,y_coords,density_grad[i,:,:], cmap=cm.coolwarm)
# CS = ax.plot_surface(x_coords,y_coords,T_01[i,:,:], cmap=cm.coolwarm)


# # plt.colorbar()
# # ax.set_zlim(-1.1,1.1)
# plt.title(t[i])
# plt.show()



#-----------------------------------
# 1D Plot 
# -----------------------------------
# fig, ax = plt.subplots()
# # for i in range(np.shape(t)[0]):

    
# #         CS = ax.plot(x_coords[25,:],density_grad[i,25,:])
# #         # plt.colorbar()
# #         # ax.set_xlim(-0.5,0.5)
# #         plt.draw()
# #         plt.title(t[i])
# #         plt.pause(0.01)
# #         ax.cla()

# i = -1
# fig, ax = plt.subplots()
# CS = ax.plot(y_coords[:,50],density_grad[i,:,50])
# # CS = ax.plot(y_coords[:,25]+2*y_coords[-1,-1]+dx,density_grad[i,0,:,25],'x')
# # CS = ax.plot(y_coords[:,25]-2*y_coords[-1,-1]-dx,density_grad[i,0,:,25],'x')
# # plt.colorbar()
# # ax.set_xlim(-0.5,0.5)
# plt.title(t[i])
# plt.show()



#---------------------------------------------
# Fourier Analysis
#---------------------------------------------

# Compute the H^{s} norm using the Fourier Transform
def Hs_norm(u,Nx,dx,s):

     # Compute frequency - Assumes Square Output!
    freq = np.fft.fftfreq(Nx,dx)

    # Compute wavenumbers (2\pi*frequency) (For a 2\pi periodic domain, these are just integers...)
    k = 2*np.pi*freq

    k_x_mesh,k_y_mesh = np.meshgrid(k,k,indexing='xy')
    k_mag = k_x_mesh**2 + k_y_mesh**2 # := |k|^{2}

    u_norm = np.zeros_like(u[:,0,0])

    for i in range(np.shape(u)[0]):
        u_fft = np.fft.fft2(u[i,:,:]) # In 1D, u_fft[k] gives the value of \hat{u}(k).

        # u_norm[i] = np.sqrt((dx/Nx)**2*np.sum((1+k_mag)**s*np.abs(u_fft)**2)) # This is H^{s} norm in terms of the Fourier transform

        u_norm[i] = np.sqrt((dx/Nx)**2*np.sum((k_mag)**s*np.abs(u_fft)**2)) # This is \bar{H}^{s} (zero average) norm in terms of the Fourier transform

    return u_norm

# zeta_H1 = Hs_norm(zeta,Nx,dx,1)
# zeta_H2 = Hs_norm(zeta,Nx,dx,2)
# zeta_H3 = Hs_norm(zeta,Nx,dx,3)
# zeta_H4 = Hs_norm(zeta,Nx,dx,4)
# zeta_H5 = Hs_norm(zeta,Nx,dx,5)

# plt.plot(t,zeta_H1,label='H1')
# # plt.plot(t,0*t + np.min(zeta_H1[0])**(-1),label='H1 eps**-1')
# plt.plot(t,zeta_H2,label='H2')
# # plt.plot(t,0*t + np.min(zeta_H2[0])**(-1),label='H2 eps**-1')
# plt.plot(t,zeta_H3,label='H3')
# # plt.plot(t,0*t + np.min(zeta_H3[0])**(-1),label='H3 eps**-1')
# plt.plot(t,zeta_H4,label='H4')
# # plt.plot(t,0*t + np.min(zeta_H4[0])**(-1),label='H4 eps**-1')
# plt.plot(t,zeta_H5,label='H5')
# # plt.plot(t,0*t + np.min(zeta_H5[0])**(-1),label='H5 eps**-1')
# # plt.plot(t,zeta_H7/zeta_H7[0],label='H7')
# plt.yscale('log')
# plt.legend()
# plt.title(f'N={Nx},K={K}')
# plt.show()



# Compute the "Power Spectrum" type quantity in the vein of 
# Carrasco et al "Turbulent flows for relativistic conformal fluids in 2+1 dimensions", 2012
def compute_power_spectrum(u,Nx,dx):

    # Compute index arrays - the Fourier index K = (K_{1},K_{2}) with K_{i} \in [0,N-1]
    k = 2*np.pi*np.fft.fftfreq(Nx,dx) # Gives 0,1,...,N/2,-N/2+1,...,-1 
    
    k_x_mesh,k_y_mesh = np.meshgrid(k,k,indexing='xy')
    k_mag = np.sqrt(k_x_mesh**2 + k_y_mesh**2) # := |k|

    k_max = int(np.ceil(np.max(k_mag))) # Upper bound for the index norm

    power_spec = np.zeros((np.shape(u)[0],k_max))

    for i in range(np.shape(u)[0]):
        u_fft = np.fft.fft2(u[i,:,:]) # In 1D, u_fft[k] gives the value of \hat{u}(k).

        for l in range(k_max):
            
            mask = (k_mag >= l) & (k_mag < l+1)

            power_spec[i,l] = np.sum(np.abs(u_fft[mask])**2)


    return power_spec

# power_spec = compute_power_spectrum(zeta,Nx,dx)
# k_grid = np.arange(np.shape(power_spec)[1])
# total_power = np.sum(power_spec[:,1:],axis=1)
# Sigma = np.zeros_like(power_spec)
# for i in range(np.shape(t)[0]):

# #     plt.loglog(k_grid[:],power_spec[i,:])
# #     plt.xlabel('Wavenumber ($|k|$)')
# #     plt.ylabel('Power Spectrum ($E(k)$)')
# #     plt.title(f't = {t[i]}')
# #     plt.draw()
# #     plt.pause(0.01)
# #     plt.cla()

#     for l in range(np.shape(power_spec)[1]):
#         Sigma[i,l] = np.sum(power_spec[i,1:l+1])/total_power[i]

# i = 100
# plt.loglog(k_grid[1:],power_spec[0,1:],label=f'$t=$ {t[0]:.2f}')
# plt.loglog(k_grid[1:],power_spec[50,1:],label=f'$t=$ {t[50]:.2f}')
# plt.loglog(k_grid[1:],power_spec[75,1:],label=f'$t=$ {t[75]:.2f}')
# plt.loglog(k_grid[1:],power_spec[100,1:],label=f'$t=$ {t[100]:.2f}')
# plt.loglog(k_grid[1:],power_spec[125,1:],label=f'$t=$ {t[125]:.2f}')
# plt.loglog(k_grid[1:],power_spec[-1,1:],label=f'$t=$ {t[-1]:.2f}')
# # plt.loglog(k_grid[1:],10**8*k_grid[1:]**(-5/3))
# plt.xlabel(r'$\tilde{k}$')
# plt.ylabel(r'$P(\tilde{k})$')
# plt.legend(loc='lower left', bbox_to_anchor=(0.1, 0.0))
# # plt.ylim([10**(-15),10**9])
# plt.legend()
# # plt.title(f't = {t[i]}')
# plt.show()      


# plt.plot(t,Sigma[:,1],label='K=1')
# plt.plot(t,Sigma[:,2],label='K=2')
# plt.plot(t,Sigma[:,4],label='K=4')
# plt.plot(t,Sigma[:,8],label='K=8')
# plt.plot(t,Sigma[:,16],label='K=16')
# plt.plot(t,Sigma[:,32],label='K=32')
# plt.plot(t,Sigma[:,64],label='K=64')
# plt.legend()
# plt.title(f'N={Nx},K={K}')
# plt.show()

