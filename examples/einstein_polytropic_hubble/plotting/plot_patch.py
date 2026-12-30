import numpy as np
from matplotlib import pyplot as plt
from matplotlib import cm, colors
from matplotlib.colors import Normalize
import h5py
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import curve_fit, newton
from scipy.signal import find_peaks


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

        # # #4th Order Central Finite Difference
        # df[2:n-2,:] = (f[0:n-4,:]-8*f[1:n-3,:]+8*f[3:n-1,:]-f[4:n,:])/(12*h)
    
        # # #Periodic Boundary Condition
        # df[1,:] = (f[n-1,:]-8*f[0,:]+8*f[2,:]-f[3,:])/(12*h)
        # df[0,:] = (f[n-2,:]-8*f[n-1]+8*f[1,:]-f[2,:])/(12*h)
        # df[n-2,:] = (f[n-4,:]-8*f[n-3,:]+8*f[n-1,:]-f[0,:])/(12*h)
        # df[n-1,:] = (f[n-3,:]-8*f[n-2,:]+8*f[0,:]-f[1,:])/(12*h)

    elif direc == 2:
        # Interior points
        df[:,2:n-2] = (1/12*f[:,0:n-4]-2/3*f[:,1:n-3]+2/3*f[:,3:n-1]-1/12*f[:,4:n])/(h)
        
        # One-sided difference at boundaries
        df[:,0] = (-25/12*f[:,0] + 4*f[:,1] - 3*f[:,2] + 4/3*f[:,3] -1/4*f[:,4])/(h)
        df[:,1] = (-25/12*f[:,1] + 4*f[:,2] - 3*f[:,3] + 4/3*f[:,4] -1/4*f[:,5])/(h)

        df[:,-1] = (25/12*f[:,-1] - 4*f[:,-2] + 3*f[:,-3] - 4/3*f[:,-4] +1/4*f[:,-5])/(h)
        df[:,-2] = (25/12*f[:,-2] - 4*f[:,-3] + 3*f[:,-4] - 4/3*f[:,-5] +1/4*f[:,-6])/(h)


        # #4th Order Central Finite Difference
        # df[:,2:n-2] = (f[:,0:n-4]-8*f[:,1:n-3]+8*f[:,3:n-1]-f[:,4:n])/(12*h)
    
        # # #Periodic Boundary Condition
        # df[:,1] = (f[:,n-1]-8*f[:,0]+8*f[:,2]-f[:,3])/(12*h)
        # df[:,0] = (f[:,n-2]-8*f[:,n-1]+8*f[:,1]-f[:,2])/(12*h)
        # df[:,n-2] = (f[:,n-4]-8*f[:,n-3]+8*f[:,n-1]-f[0])/(12*h)
        # df[:,n-1] = (f[:,n-3]-8*f[:,n-2]+8*f[:,0]-f[:,1])/(12*h)


    


    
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

def e1(f,E11,E12,dx):

    df = np.zeros_like(f)

    df = E11*Dx(f,dx,1) + E12*Dx(f,dx,2)

    return df

def e2(f,E21,E22,dx):

    df = np.zeros_like(f)

    df = E21*Dx(f,dx,1) + E22*Dx(f,dx,2)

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


#--------------------------------------------
# Plotting Commands
#-------------------------------------------
# plt.rcParams.update({"text.usetex": True,
#     "font.family": "serif",
#     "font.serif": "Computer Modern",
#     "savefig.bbox": "tight",
#     "savefig.format": "pdf"})
# plt.rc('font', size=15)


#-------------------------------------------------
# Load file and plot solution
#-------------------------------------------------

### Load HDF File
Output_1 = h5py.File('../HDF_Files/Dust_Test_N256_K0p0_eps1e-2.hdf5', 'r')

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
E11 = soln[:,0,:,:]
E12 = soln[:,1,:,:]
E13 = soln[:,2,:,:]
E21 = soln[:,3,:,:]
E22 = soln[:,4,:,:]
E23 = soln[:,5,:,:]
E33 = soln[:,6,:,:]
Sigma_plus = soln[:,7,:,:]
Sigma_minus = soln[:,8,:,:]
Sigma_times = soln[:,9,:,:]
Sigma2 = soln[:,10,:,:]
Sigma3 = soln[:,11,:,:]
Ahat1 = soln[:,12,:,:]
Ahat2 = soln[:,13,:,:]
Nhat = soln[:,14,:,:]
N_plus = soln[:,15,:,:]
N_times = soln[:,16,:,:]
T_00_tilde = soln[:,17,:,:]
T_01_tilde = soln[:,18,:,:]
T_02_tilde = soln[:,19,:,:]
T_03_tilde = soln[:,20,:,:]
alpha = soln[:,21,:,:]

# H value from CMC slicing
H = np.zeros_like(E11)
for i in range(np.shape(t)[0]):
    H[i,:,:] = 1/3*np.exp(-t[i])


#------------------------------------------------------
# Recover Primitive Fluid Variables, Compute T_{AB}
#------------------------------------------------------

nu1 = np.zeros_like(T_00_tilde)
nu2 = np.zeros_like(T_00_tilde)
nu3 = np.zeros_like(T_00_tilde)
mu = np.zeros_like(T_00_tilde)
Gamma2 = np.zeros_like(T_00_tilde)
p_init = np.ones_like(mu[0,:,:])
for i in range(np.shape(t)[0]):

    Gamma2_star = lambda p: 1/(1 - (T_01_tilde[i,:,:]**2 + T_02_tilde[i,:,:]**2 + T_03_tilde[i,:,:]**2)/(T_00_tilde[i,:,:] + p)**2)
    mu_star = lambda p: (T_00_tilde[i,:,:]+p*(1-Gamma2_star(p)))/Gamma2_star(p)

    p_func = lambda p: p - K*(3*H[i,:,:]**2)**(1/n)*mu_star(p)**((n+1)/n)

    Dp_func = lambda p: 1 - (K*(3*H[i,:,:]**2)**(1/n)*(n +1.0)/(n)*mu_star(p)**(1.0/n)*(T_01_tilde[i,:,:]**2 + T_02_tilde[i,:,:]**2 + T_03_tilde[i,:,:]**2))/((T_00_tilde[i,:,:] + p)**(2.0))

        
    p = newton(p_func,p_init,Dp_func)

    nu1[i,:] = T_01_tilde[i,:]/(T_00_tilde[i,:] + p)
    nu2[i,:] = T_02_tilde[i,:]/(T_00_tilde[i,:] + p)
    nu3[i,:] = T_03_tilde[i,:]/(T_00_tilde[i,:] + p)

    Gamma2[i,:] = 1/(1-nu1[i,:]**2 - nu2[i,:,:]**2 - nu3[i,:,:]**2)

    mu[i,:] = (T_00_tilde[i,:,:] +p*(1-Gamma2[i,:,:]))/Gamma2[i,:,:]


    p_init = K*(3*H[i,:,:]**2)**(1/n)*mu[i,:]**((n+1)/n)

nu_norm = nu1**2 + nu2**2 + nu3**2
pressure = K*(3*H**2)**(1/n)*mu**((n+1)/n)
T_11_tilde = (mu + pressure)*Gamma2*nu1**2 + pressure
T_12_tilde = (mu + pressure)*Gamma2*nu1*nu2
T_13_tilde = (mu + pressure)*Gamma2*nu1*nu3 
T_22_tilde = (mu + pressure)*Gamma2*nu2**2 + pressure
T_23_tilde = (mu + pressure)*Gamma2*nu2*nu3 
T_33_tilde = (mu + pressure)*Gamma2*nu3**2 + pressure

### Vacuum
# T_11_tilde = 0*T_00_tilde
# T_12_tilde = 0*T_00_tilde
# T_13_tilde = 0*T_00_tilde
# T_22_tilde = 0*T_00_tilde
# T_23_tilde = 0*T_00_tilde
# T_33_tilde = 0*T_00_tilde



#---------------------------------------------------------
# Compute Spatial Ricci Scalar and Sigma_{AB}Sigma^{AB}
#--------------------------------------------------------
Sigma_scalar = 6*(Sigma_plus**2 + Sigma_minus**2 \
                  + Sigma_times**2 + Sigma2**2 + Sigma3**2)

ricci_scalar_3 = np.zeros_like(soln[:,0,:,:])
max_frame_comp = np.zeros_like(soln[:,0,:,:])
max_frame_comp_phys = np.zeros_like(soln[:,0,:,:])
min_frame_comp_phys = np.zeros_like(soln[:,0,:,:])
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
udot_norm = np.zeros_like(soln[:,0,:,:])
density_grad = np.zeros_like(soln[:,0,:,:])


for i in range(np.shape(t)[0]):

    #------------------------- Spatial Determinant \sqrt{h} ------------------------------------------------------
    
    spatial_det[i,:,:] = 1/(H[i,:,:]**3*(E11[i,:,:]*E22[i,:,:]-E12[i,:,:]*E21[i,:,:])*E33[i,:,:])

    #--------------------------- Density Gradient + contrast -------------------------------

    ### T_00 Density Gradient
    # DG_1 = Dx(zeta[i,:,:],dx,1)
    # DG_2 = Dx(zeta[i,:,:],dx,2)

    ### rho Density Gradient
    DG_1 = Dx(mu[i,:,:],dx,1)/mu[i,:,:]
    DG_2 = Dx(mu[i,:,:],dx,2)/mu[i,:,:]

    density_grad[i,:,:] = np.sqrt(DG_1**2 + DG_2**2)


    #------------------------- Spatial Curvature Components -------------------------------
    ricci_scalar_3[i,:,:] = 4*np.sqrt(3)*(E11[i,:,:]*Dx(Ahat1[i,:,:],dx,1) + E12[i,:,:]*Dx(Ahat1[i,:,:],dx,2)) \
                            + 4*np.sqrt(3)*(E21[i,:,:]*Dx(Ahat2[i,:,:],dx,1) + E22[i,:,:]*Dx(Ahat2[i,:,:],dx,2)) \
                            - 18*(Ahat1[i,:,:]**2 + Ahat2[i,:,:]**2) - 6*(Nhat[i,:,:]**2 + N_plus[i,:,:]**2 + N_times[i,:,:]**2)
                              

    S_11[i,:,:] = 2*np.sqrt(3)/3*(E11[i,:,:]*Dx(Ahat1[i,:,:],dx,1) + E12[i,:,:]*Dx(Ahat1[i,:,:],dx,2)) \
                - np.sqrt(3)/3*(E21[i,:,:]*Dx(Ahat2[i,:,:],dx,1) + E22[i,:,:]*Dx(Ahat2[i,:,:],dx,2)) \
                -np.sqrt(3)*(E21[i,:,:]*Dx(Nhat[i,:,:],dx,1) + E22[i,:,:]*Dx(Nhat[i,:,:],dx,2) )\
                +6*Ahat2[i,:,:]*Nhat[i,:,:] - 4*(N_times[i,:,:]**2 + N_plus[i,:,:]**2) + 2*Nhat[i,:,:]**2

    S_12[i,:,:] = np.sqrt(3)/2*(E11[i,:,:]*Dx(Ahat2[i,:,:],dx,1) + E12[i,:,:]*Dx(Ahat2[i,:,:],dx,2) + \
                                E21[i,:,:]*Dx(Ahat1[i,:,:],dx,1) + E22[i,:,:]*Dx(Ahat1[i,:,:],dx,2) + \
                                E11[i,:,:]*Dx(Nhat[i,:,:],dx,1) + E12[i,:,:]*Dx(Nhat[i,:,:],dx,2) - \
                                E21[i,:,:]*Dx(N_times[i,:,:],dx,1) - E22[i,:,:]*Dx(N_times[i,:,:],dx,2)) \
                -3*Ahat1[i,:,:]*Nhat[i,:,:] + 3*Ahat2[i,:,:]*N_times[i,:,:] + 6*Nhat[i,:,:]*N_times[i,:,:]

    S_13[i,:,:] = -np.sqrt(3)*(E21[i,:,:]*Dx(N_plus[i,:,:],dx,1) + E22[i,:,:]*Dx(N_plus[i,:,:],dx,2)) \
                + 6*Ahat2[i,:,:]*N_plus[i,:,:] + 6*Nhat[i,:,:]*N_plus[i,:,:]

    S_22[i,:,:] = 2*np.sqrt(3)/3*(E21[i,:,:]*Dx(Ahat2[i,:,:],dx,1) + E22[i,:,:]*Dx(Ahat2[i,:,:],dx,2)) \
                - np.sqrt(3)/3*(E11[i,:,:]*Dx(Ahat1[i,:,:],dx,1) + E12[i,:,:]*Dx(Ahat1[i,:,:],dx,2)) \
                +np.sqrt(3)*(E11[i,:,:]*Dx(N_times[i,:,:],dx,1) + E12[i,:,:]*Dx(N_times[i,:,:],dx,2)) \
                -6*Ahat1[i,:,:]*N_times[i,:,:] - 4*(N_plus[i,:,:]**2 + Nhat[i,:,:]**2) + 2*N_times[i,:,:]**2

    S_23[i,:,:] = np.sqrt(3)*(E11[i,:,:]*Dx(N_plus[i,:,:],dx,1) + E12[i,:,:]*Dx(N_plus[i,:,:],dx,2)) \
                - 6*Ahat1[i,:,:]*N_plus[i,:,:] + 6*N_times[i,:,:]*N_plus[i,:,:]

    S_33[i,:,:] = -np.sqrt(3)/3*(E11[i,:,:]*Dx(Ahat1[i,:,:],dx,1) + E12[i,:,:]*Dx(Ahat1[i,:,:],dx,2) \
                                + E21[i,:,:]*Dx(Ahat2[i,:,:],dx,1) + E22[i,:,:]*Dx(Ahat2[i,:,:],dx,2))\
                + np.sqrt(3)*(-E11[i,:,:]*Dx(N_times[i,:,:],dx,1) - E12[i,:,:]*Dx(N_times[i,:,:],dx,2) \
                          +  E21[i,:,:]*Dx(Nhat[i,:,:],dx,1) + E22[i,:,:]*Dx(Nhat[i,:,:],dx,2)) \
                + 6*Ahat1[i,:,:]*N_times[i,:,:] - 6*Ahat2[i,:,:]*Nhat[i,:,:] \
                + 8*N_plus[i,:,:]**2 + 2*(Nhat[i,:,:]**2 + N_times[i,:,:]**2)



    #------------------------- Electric Weyl Tensor Components -------------------------------


    E_11[i,:,:] = -2*Sigma_plus[i,:,:] - (4*Sigma_plus[i,:,:]**2 + 3*Sigma3[i,:,:]**2 + 3*Sigma2[i,:,:]**2 - 1/3*Sigma_scalar[i,:,:])\
                    + S_11[i,:,:] - 1.5*(2/3*T_11_tilde[i,:,:] - 1/3*T_22_tilde[i,:,:] - 1/3*T_33_tilde[i,:,:])

    E_12[i,:,:] = np.sqrt(3)*Sigma3[i,:,:] - (-2*np.sqrt(3)*Sigma_plus[i,:,:]*Sigma3[i,:,:] \
                + np.sqrt(3)*Sigma3[i,:,:]*(Sigma_plus[i,:,:] + np.sqrt(3)*Sigma_minus[i,:,:]) + 3*Sigma2[i,:,:]*Sigma_times[i,:,:]) + S_12[i,:,:] - 1.5*T_12_tilde[i,:,:]

    E_13[i,:,:] = np.sqrt(3)*Sigma2[i,:,:] - ( -2*np.sqrt(3)*Sigma_plus[i,:,:]*Sigma2[i,:,:] + 3*Sigma3[i,:,:]*Sigma_times[i,:,:] \
                    +np.sqrt(3)*Sigma2[i,:,:]*(Sigma_plus[i,:,:] - np.sqrt(3)*Sigma_minus[i,:,:])) + S_13[i,:,:] - 1.5*T_13_tilde[i,:,:]

    E_22[i,:,:] = (Sigma_plus[i,:,:] + np.sqrt(3)*Sigma_minus[i,:,:]) - (3*Sigma3[i,:,:]**2 \
                    + (Sigma_plus[i,:,:] + np.sqrt(3)*Sigma_minus[i,:,:])**2 + 3*Sigma_times[i,:,:]**2  -1/3*Sigma_scalar[i,:,:]) \
                    + S_22[i,:,:] - 1.5*(2/3*T_22_tilde[i,:,:] - 1/3*T_11_tilde[i,:,:] - 1/3*T_33_tilde[i,:,:])

    E_23[i,:,:] = np.sqrt(3)*Sigma_times[i,:,:] - (3*Sigma2[i,:,:]*Sigma3[i,:,:] + 2*np.sqrt(3)*Sigma_plus[i,:,:]*Sigma_times[i,:,:])\
                    +S_23[i,:,:] - 1.5*T_23_tilde[i,:,:]

    E_33[i,:,:] = (Sigma_plus[i,:,:] - np.sqrt(3)*Sigma_minus[i,:,:]) - (3*Sigma2[i,:,:]**2 + 3*Sigma_times[i,:,:]**2 \
                   + (Sigma_plus[i,:,:] - np.sqrt(3)*Sigma_minus[i,:,:])**2 - 1/3*Sigma_scalar[i,:,:]) + S_33[i,:,:] \
                    - 1.5*(2/3*T_33_tilde[i,:,:] - 1/3*T_11_tilde[i,:,:] - 1/3*T_22_tilde[i,:,:])


     #------------------------- Magnetic Weyl Tensor Components -------------------------------

    H_11[i,:,:] = np.sqrt(3)*e2(Sigma2[i,:,:],E21[i,:,:],E22[i,:,:],dx) - 3*Ahat2[i,:,:]*Sigma2[i,:,:] - 3*Nhat[i,:,:]*Sigma2[i,:,:] + 6*N_times[i,:,:]*Sigma_times[i,:,:] \
                    -6*N_plus[i,:,:]*Sigma_minus[i,:,:]

    H_12[i,:,:] = -np.sqrt(3)/2*e1(Sigma2[i,:,:],E11[i,:,:],E12[i,:,:],dx) + np.sqrt(3)/2*e2(Sigma_times[i,:,:],E21[i,:,:],E22[i,:,:],dx) + 3/2*Ahat1[i,:,:]*Sigma2[i,:,:] \
                    -3/2*Ahat2[i,:,:]*Sigma_times[i,:,:] - 9/2*Sigma2[i,:,:]*N_times[i,:,:] - 9/2*Sigma_times[i,:,:]*Nhat[i,:,:] + 3*N_plus[i,:,:]*Sigma3[i,:,:]

    H_13[i,:,:] = np.sqrt(3)/2*e1(Sigma3[i,:,:],E11[i,:,:],E12[i,:,:],dx) + 3/2*e2(Sigma_plus[i,:,:],E21[i,:,:],E22[i,:,:],dx) - np.sqrt(3)/2*e2(Sigma_minus[i,:,:],E21[i,:,:],E22[i,:,:],dx)\
                -3/2*Ahat1[i,:,:]*Sigma3[i,:,:] - 3*np.sqrt(3)/2*Ahat2[i,:,:]*Sigma_plus[i,:,:] + 3/2*Ahat2[i,:,:]*Sigma_minus[i,:,:] + 3*np.sqrt(3)/2*Sigma_plus[i,:,:]*Nhat[i,:,:] \
                -9/2*Sigma3[i,:,:]*N_times[i,:,:] - 6*Sigma2[i,:,:]*N_plus[i,:,:] + 9/2*Nhat[i,:,:]*Sigma_minus[i,:,:]

    H_22[i,:,:] = -np.sqrt(3)*e1(Sigma_times[i,:,:],E11[i,:,:],E12[i,:,:],dx) + 3*Ahat1[i,:,:]*Sigma_times[i,:,:] - 3*Sigma_times[i,:,:]*N_times[i,:,:] + 6*Nhat[i,:,:]*Sigma2[i,:,:] \
                + 3*np.sqrt(3)*N_plus[i,:,:]*Sigma_plus[i,:,:] - 3*N_plus[i,:,:]*Sigma_minus[i,:,:]

    H_23[i,:,:] = np.sqrt(3)*e1(Sigma_minus[i,:,:],E11[i,:,:],E12[i,:,:],dx) - np.sqrt(3)/2*e2(Sigma3[i,:,:],E21[i,:,:],E22[i,:,:],dx) - 3*Ahat1[i,:,:]*Sigma_minus[i,:,:] + 3/2*Ahat2[i,:,:]*Sigma3[i,:,:] - 9/2*Sigma3[i,:,:]*Nhat[i,:,:] \
                    -3*np.sqrt(3)*N_times[i,:,:]*Sigma_plus[i,:,:] - 6*N_plus[i,:,:]*Sigma_times[i,:,:]

    H_33[i,:,:] = np.sqrt(3)*e1(Sigma_times[i,:,:],E11[i,:,:],E12[i,:,:],dx) - np.sqrt(3)*e2(Sigma2[i,:,:],E21[i,:,:],E22[i,:,:],dx) -3*Ahat1[i,:,:]*Sigma_times[i,:,:] \
                + 3*Ahat2[i,:,:]*Sigma2[i,:,:] - 3*Sigma2[i,:,:]*Nhat[i,:,:] - 3*Sigma_times[i,:,:]*N_times[i,:,:] - 3*np.sqrt(3)*N_plus[i,:,:]*(Sigma_plus[i,:,:] - np.sqrt(3)*Sigma_minus[i,:,:])
    

    # #------------------------- Hamiltonian Constraint -------------------------------

    # C_H[i,:,:] = 4*np.sqrt(3)*e1(Ahat1[i,:,:],E11[i,:,:],E12[i,:,:],dx) + 4*np.sqrt(3)*e2(Ahat2[i,:,:],E21[i,:,:],E22[i,:,:],dx) + 6*H[i,:,:]**2 - 18*(Ahat1[i,:,:]**2 + Ahat2[i,:,:]**2) \
    #                     - 6*(Nhat[i,:,:]**2 + N_times[i,:,:]**2 + N_plus[i,:,:]**2) - 6*(Sigma_plus[i,:,:]**2 + Sigma_minus[i,:,:]**2 + Sigma2[i,:,:]**2 + Sigma3[i,:,:]**2 + Sigma_times[i,:,:]**2)\
    #                     - 2*T_00[i,:,:]


     #------------------------- Frame Components -------------------------------
    max_frame_comp[i,:,:] = np.maximum.reduce([np.abs(E11[i,:,:]),np.abs(E12[i,:,:]),np.abs(E13[i,:,:]),\
                                        np.abs(E21[i,:,:]),np.abs(E22[i,:,:]),np.abs(E23[i,:,:]),\
                                            np.abs(E33[i,:,:])])

    max_frame_comp_phys[i,:,:] = np.maximum.reduce([np.abs(H[i,:,:]*E11[i,:,:]),np.abs(H[i,:,:]*E12[i,:,:]),np.abs(H[i,:,:]*E13[i,:,:]),\
                                            np.abs(H[i,:,:]*E21[i,:,:]),np.abs(H[i,:,:]*E22[i,:,:]),np.abs(H[i,:,:]*E23[i,:,:]),\
                                                np.abs(H[i,:,:]*E33[i,:,:])])

    min_frame_comp_phys[i,:,:] = np.minimum.reduce([np.abs(H[i,:,:]*E11[i,:,:]),np.abs(H[i,:,:]*E12[i,:,:]),np.abs(H[i,:,:]*E13[i,:,:]),\
                                                np.abs(H[i,:,:]*E21[i,:,:]),np.abs(H[i,:,:]*E22[i,:,:]),np.abs(H[i,:,:]*E23[i,:,:]),\
                                                    np.abs(H[i,:,:]*E33[i,:,:])])


    #------------------------- udot norm ------------------------------------------------------
    udot_norm[i,:,:] = alpha[i,:,:]**(-2)*(e1(alpha[i,:,:],E11[i,:,:],E12[i,:,:],dx)**2 + e2(alpha[i,:,:],E21[i,:,:],E22[i,:,:],dx)**2)

     #------------------------- Ellis-Wainwright Close to FLRW Scalars (see eqn 2.58) -------------------------------

    # H_EW_norm[i,:,:] = np.sqrt(e1(H[i,:,:],E11[i,:,:],E12[i,:,:],dx)**2 + e2(H[i,:,:],E21[i,:,:],E22[i,:,:],dx)**2)/H[i,:,:]**2

    T_00_EW_norm[i,:,:] = np.sqrt(e1(T_00_tilde[i,:,:],E11[i,:,:],E12[i,:,:],dx)**2 + e2(T_00_tilde[i,:,:],E21[i,:,:],E22[i,:,:],dx)**2)/(T_00_tilde[i,:,:])


kretschmann_scalar_3 = 4*(S_11**2 + S_22**2 + S_33**2 + 2*S_12**2 + 2*S_13**2 + 2*S_23**2) + 1/3*ricci_scalar_3**2 
Ricci_trace_free = (S_11**2 + S_22**2 + S_33**2 + 2*S_12**2 + 2*S_13**2 + 2*S_23**2) 

# E_EW_norm = np.sqrt(E_11**2 + 2*E_12**2 + 2*E_13**2 + E_22**2 + 2*E_23**2 + E_33**2)/H**2
E_weyl_norm = (E_11**2 + 2*E_12**2 + 2*E_13**2 + E_22**2 + 2*E_23**2 + E_33**2)
H_weyl_norm = (H_11**2 + 2*H_12**2 + 2*H_13**2 + H_22**2 + 2*H_23**2 + H_33**2)
S_ricci_norm = (S_11**2 + S_22**2 + S_33**2 + 2*S_12**2 + 2*S_13**2 + 2*S_23**2) 

Weyl_C_scalar = 8*(E_weyl_norm - H_weyl_norm)
Weyl_P_scalar = 16*(E_11*H_11 + 2*E_12*H_12 + 2*E_13*H_13 + E_22*H_22 + 2*E_23*H_23 + E_33*H_33)

Kretschmann_Scalar_4D = Weyl_C_scalar + 18.0*(T_00_tilde**2 - 2*T_01_tilde**2 - 2*T_02_tilde**2 - 2*T_03_tilde**2 \
                                                 + T_11_tilde**2 + 2*T_12_tilde**2 + 2*T_13_tilde**2 + T_22_tilde**2 + 2*T_23_tilde**2 + T_33_tilde**2) \
                        - 3.0*(-T_00_tilde + T_11_tilde + T_22_tilde + T_33_tilde)**2

R_0A_Contracted = 9.0*(T_01_tilde**2 + T_02_tilde**2 + T_03_tilde**2)
R_AB_Contracted = 9.0*(T_11_tilde**2 + T_22_tilde**2 + T_33_tilde**2 + 2.0*(T_12_tilde**2 + T_13_tilde**2 + T_23_tilde**2))
# R_anisotropic_AB = R_AB_Contracted - 3.0*(T_11_tilde + T_22_tilde + T_33_tilde)**2
R_anisotropic_AB = 6.0*((mu + pressure)**2)*(Gamma2**2)*(nu_norm**2)

R_ab_Contracted = 9.0*(T_00_tilde**2 - 2*T_01_tilde**2 - 2*T_02_tilde**2 - 2*T_03_tilde**2 \
                                 + T_11_tilde**2 + 2*T_12_tilde**2 + 2*T_13_tilde**2 + T_22_tilde**2 + 2*T_23_tilde**2 + T_33_tilde**2)

Weyl_Ricci_Ratio = Weyl_C_scalar/(9.0*(T_00_tilde**2 - 2*T_01_tilde**2 - 2*T_02_tilde**2 - 2*T_03_tilde**2 \
                                 + T_11_tilde**2 + 2*T_12_tilde**2 + 2*T_13_tilde**2 + T_22_tilde**2 + 2*T_23_tilde**2 + T_33_tilde**2))

Kretschmann_Scalar_4D_Physical = np.zeros_like(Kretschmann_Scalar_4D)
R_ab_Contracted_Physical = np.zeros_like(Kretschmann_Scalar_4D)
for i in range(np.shape(t)[0]):
    Kretschmann_Scalar_4D_Physical[i,:,:] = Kretschmann_Scalar_4D[i,:,:]*H[i,:,:]**4 
    R_ab_Contracted_Physical[i,:,:] = R_ab_Contracted[i,:,:]*H[i,:,:]**4 



#----------------------- Compute Density Contrast ------------------------
density_contrast = np.zeros_like(soln[:,0,:,:])
hypersurface_volume = compute_integral_abs(spatial_det, dx)  # one value per time
mu_average = compute_integral_abs(mu[:,:,:]*spatial_det[:,:,:],dx)/hypersurface_volume

for i in range(np.shape(t)[0]):
    density_contrast[i,:,:] = (np.abs(mu[i,:,:] - mu_average[i]))/mu_average[i]


# Hamiltonian_hubble = 1 + ricci_scalar_3/(6*H) - T_00/(3*H**2) - Sigma_scalar/H

H_max = np.max(np.abs(H),axis=(1,2))[:]
H_max_int = cumulative_trapezoid(H_max,t,initial=0)
t_var = t


V = compute_integral_abs(spatial_det, dx)          # one value per time
a = (V / V[0])**(1/3)
aH = a * H[:, 0, 0]                                # H is spatially constant (CMC)

E_weyl_comoving = np.max(E_weyl_norm, axis=(1,2)) * aH**4   # (a^2 E_ab)(a^2 E^ab)
H_weyl_comoving = np.max(H_weyl_norm, axis=(1,2)) * aH**4
C_comoving      = np.max(np.abs(Weyl_C_scalar), axis=(1,2)) * aH**4
R3_comoving     = np.max(np.abs(ricci_scalar_3), axis=(1,2)) * aH**2  


#-------------------------------------------------
#  Plot H1 norm decay of mu and nu
#--------------------------------------------------

#------- Least Squares Estimate for mu decay
def model(t, log_a,b):
    return log_a + b*t


# # Initial guess for parameters
# x0 = [1,-2/3]
H1_nu1 = computeH1norm(nu1,dx)
H1_nu2 = computeH1norm(nu2,dx)
H1_mu = computeH1norm(mu,dx)

# # # # # Find peaks of mu norm decay
# peaks_mu, properties = find_peaks(H1_mu, prominence=1e-10)

# popt, pcov = curve_fit(model, t[peaks_mu[:]], (np.log(H1_mu))[peaks_mu[:]], p0=x0)
# a_fit_mu, b_fit_mu = popt

# # Find peaks of nu1 norm decay
# peaks_nu1, properties = find_peaks(H1_nu1, prominence=1e-10)
# popt, pcov = curve_fit(model, t[peaks_nu1[:]], (np.log(H1_nu1))[peaks_nu1[:]], p0=x0)
# a_fit_nu1, b_fit_nu1 = popt

# def sci_latex(x, decimals=2):
#     """Format a number as LaTeX scientific notation, e.g. 2.34 \times 10^{-4}"""
#     exp = int(np.floor(np.log10(abs(x))))
#     coeff = x / 10**exp
#     return rf'{coeff:.{decimals}f} \cdot 10^{{{exp}}}'


plt.plot(t_var[:],H1_mu,color='tab:blue',label=r'$\|\mu\|_{\dot{H}^{1}}$')
plt.plot(t_var[:],H1_nu1,color='tab:green',label=r'$\|\nu_{1}\|_{\dot{H}^{1}}$')
plt.plot(t_var[:],H1_nu2,color='tab:orange',label=r'$\|\nu_{2}\|_{\dot{H}^{1}}$')
# # plt.plot(t_var[:],computeH1norm(T_01_tilde,dx),color='tab:red',label=r'$\|T^{00}\|_{\dot{H}^{s}}$')
# plt.plot(t_var[peaks_mu],H1_mu[peaks_mu],'x',color='tab:orange',label=r'Numerically Computed Peaks')
# plt.plot(t_var[peaks_nu1],H1_nu1[peaks_nu1],'x',color='tab:orange')#,label=r'Numerically Computed Peaks')
# plt.plot(t_var,np.exp(a_fit_mu + b_fit_mu*t_var),'-.',color='black',label=f'${sci_latex(np.exp(a_fit_mu))}e^{{{b_fit_mu:.3f} \\cdot t}}$')
# plt.plot(t_var,np.exp(a_fit_nu1 + b_fit_nu1*t_var),'--',color='black',label=f'${sci_latex(np.exp(a_fit_nu1))}e^{{{b_fit_nu1:.3f} \\cdot t}}$')
plt.legend()
plt.yscale('log')
plt.grid(alpha=0.8)
plt.xlabel(r'$t$')
# # # plt.title(f'$N^{{2}}={Nx}^{{2}}, n = {n}, K = {K}$')
plt.show()


    
# Compute max over domain
plt.figure(1)
plt.grid(alpha=0.8)
# plt.plot(t_var,np.max(mu,axis=(1,2)),label=r'$\max|\mu|$')
# plt.plot(t_var,np.max(K*mu**((n+1)/n),axis=(1,2)),label=r'$\max|K\mu^{\frac{n+1}{n}}|$')
# plt.plot(t_var,np.max(nu_norm,axis=(1,2)),label=r'$\max(\nu_{A}\nu^{A})$')
# plt.plot(t_var[:],compute_integral_abs(spatial_det,dx),label=r'$\int_{\Sigma_{t}}\sqrt{h} \; dx^{1}dx^{2}$')
# plt.plot(t_var[:],np.max(np.abs(udot_norm),axis=(1,2))[:],label=r'$\max |\dot{U}_{A}\dot{U}^{A}|$')
# plt.plot(t_var[:],np.min(np.abs(Sigma_scalar),axis=(1,2))[:]/np.min(np.abs(Sigma_scalar),axis=(1,2))[0],label=r'$\min |\Sigma_{AB}\Sigma^{AB}|$')
# plt.plot(t_var[:],np.max(np.abs(T_00_tilde),axis=(1,2))[:],label=r'$\max |T_{00}/(3H^2)|$')
# plt.plot(t_var[:],np.min(np.abs(T_00_tilde),axis=(1,2))[:]/np.min(np.abs(T_00_tilde),axis=(1,2))[0],label=r'$\min |T_{00}/(3H^2)|$')
# plt.plot(t_var[:],np.max(np.abs(E_weyl_norm),axis=(1,2))[:],label=r'$\max |E_{AB}E^{AB}/(H^4)|$')
# plt.plot(t_var[:],np.max(np.abs(H_weyl_norm),axis=(1,2))[:],label=r'$\max |H_{AB}H^{AB}/(H^4)|$')
# plt.plot(t_var[:],np.max(np.abs(E_weyl_norm - H_weyl_norm),axis=(1,2))[:],label=r'$\max |E_{AB}E^{AB}/(H^4)-H_{AB}H^{AB}/(H^4)|$')
# plt.plot(t_var[:],np.max(np.abs(Weyl_C_scalar),axis=(1,2))[:],label=r'$\max |\mathcal{C}/H^4|$')
# plt.plot(t_var[:],np.max(np.abs(Weyl_P_scalar),axis=(1,2))[:],label=r'$\max |\mathcal{P}/H^4|$')
# plt.plot(t_var[:],np.min(np.abs(Weyl_C_scalar),axis=(1,2))[:]/np.min(np.abs(Weyl_C_scalar),axis=(1,2))[0],label=r'$\min |\mathcal{C}/H^4|$')
# plt.plot(t_var[:],np.min(np.abs(Weyl_P_scalar),axis=(1,2))[:]/np.min(np.abs(Weyl_C_scalar),axis=(1,2))[0],label=r'$\min |\mathcal{P}/H^4|$')
# plt.plot(t_var[:],np.max(np.abs(R_ab_Contracted),axis=(1,2))[:],label=r'$\max |R_{ab}R^{ab}/H^4|$')
# plt.plot(t_var[:],np.min(np.abs(kretschmann_scalar_3),axis=(1,2))[:]/np.min(np.abs(kretschmann_scalar_3),axis=(1,2))[0],label=r'$\min |{}^{(3)}K/H^4|$')
# plt.plot(t_var[:],np.max(np.abs(Kretschmann_Scalar_4D),axis=(1,2))[:],'-',label=r'$\max |\mathcal{K}/H^4|$')
# plt.plot(t_var[:],np.min(np.abs(Kretschmann_Scalar_4D),axis=(1,2))[:]/np.min(np.abs(Kretschmann_Scalar_4D),axis=(1,2))[0],'-',label=r'$\min |\mathcal{K}/H^4|$')
# plt.plot(t_var[:],np.min(np.abs(ricci_scalar_3),axis=(1,2))[:]/np.min(np.abs(ricci_scalar_3),axis=(1,2))[0],'-',label=r'$\min |{}^{(3)}R/H^4|$')
# plt.plot(t_var[:],np.max(np.abs(Kretschmann_Scalar_4D_Physical),axis=(1,2))[:],'-',label=r'$\max |\mathcal{K}|$')
plt.plot(t_var,E_weyl_comoving,'-',label=r'$Comoving \max |E^2|$')
plt.plot(t_var,H_weyl_comoving,'-',label=r'$Comoving \max |H^2|$')
plt.plot(t_var,C_comoving,'-',label=r'$Comoving \max |\mathcal{C}|$')
plt.plot(t_var,R3_comoving,'-',label=r'$Comoving \max |{}^{(3)}R|$')
# plt.plot(t_var[:],np.min(np.abs(Kretschmann_Scalar_4D_Physical),axis=(1,2))[:],'-.',label=r'$\min |\mathcal{K}|$')
# plt.plot(t_var[:],np.max(max_frame_comp,axis=(1,2))[:],label=r'$\max |E_{A}^{\Omega}|$')
# plt.plot(t_var[:],np.max(max_frame_comp_phys,axis=(1,2))[:],label=r'$\max |e_{A}^{\Omega}|$')
# plt.plot(t_var[:],np.min(min_frame_comp_phys,axis=(1,2))[:],label=r'$\min |e_{A}^{\Omega}|$')
# plt.plot(t_var[:],np.max(np.abs(R_0A_Contracted),axis=(1,2))[:],label=r'$\max |R^{0}_{A}R^{0A}|$')
# plt.plot(t_var[:],np.max(np.abs(R_AB_Contracted),axis=(1,2))[:],label=r'$\max |R_{AB}R^{AB}|$')
# plt.plot(t_var[:],np.max(np.abs(Weyl_Ricci_Ratio),axis=(1,2))[:],'--',label=r'$\max |\mathcal{C}/(R_{ab}R^{ab})|$')
# plt.plot(t_var[:],np.min(np.abs(R_ab_Contracted),axis=(1,2))[:],label=r'$\min |R_{ab}R^{ab}/H^{4}|$')
# plt.plot(t_var[:],np.min(np.abs(R_ab_Contracted_Physical),axis=(1,2))[:],label=r'$\min |R_{ab}R^{ab}|$')
# plt.plot(t_var[:],np.max(np.abs(R_anisotropic_AB),axis=(1,2))[:],label=r'$\max |\bar{R}_{AB}\bar{R}^{AB}|$')
# plt.plot(t[:],np.max(np.abs(spatial_det),axis=(1,2))[:],label=r'$\max |\sqrt{h}|$')
plt.xlabel(r'$t$')
plt.yscale('log')
# plt.ylim([1e-15,10])
plt.legend()
plt.title(f"$N^{2}={Nx}^{2}, K={K}, n={n}$")
plt.show()


# Compute averages over domain
# plt.figure(2)
# plt.plot(t_var[:],compute_integral_abs(Sigma_scalar,dx)[:],label=r'$\max |\Sigma_{AB}\sigma^{AB}/(6H^2)|$')
# # plt.plot(t_var[:],compute_integral_abs(H_EW_norm,dx),label=r'$\max |\nabla_{A}H|/H^{2}$')
# plt.plot(t_var[:],compute_integral_abs(T_00_EW_norm,dx),label=r'$\max |\nabla_{A}T_{00}|/(T_{00})$')
# plt.plot(t_var[:],compute_integral_abs(ricci_scalar_3,dx),label=r'$\max |{}^{(3)}R/H^2|$')
# plt.plot(t_var[:],compute_integral_abs(T_00_tilde,dx),label=r'$\max |T_{00}/(3H^2)|$')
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
# plt.plot(t_var[:],compute_integral_abs(2*Sigma_scalar*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\Sigma_{AB}\sigma^{AB}/(6H^2)|$')
# plt.plot(t_var[:],compute_integral_abs(H_EW_norm*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\nabla_{A}H|/H^{2}$')
# plt.plot(t_var[:],compute_integral_abs(T_00_EW_norm*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |\nabla_{A}T_{00}|/(T_{00})$')
# plt.plot(t_var[:],compute_integral_abs(ricci_scalar_3*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |{}^{(3)}R/H^2|$')
# plt.plot(t_var[:],compute_integral_abs(T_00_tilde*spatial_det,dx)/compute_integral_abs(spatial_det,dx),label=r'$\max |T_{00}/(3H^2)|$')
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


# x = np.linspace(-1,1,200) ### For plotting Kasner circle
# plt.plot(Sigma_plus[:,12,13],Sigma_minus[:,12,13])
# plt.plot(x,np.sqrt(1-x**2),color='orange')
# plt.plot(x,-np.sqrt(1-x**2),color='orange') 
# plt.show()




#------------------------------------------
# Contour Plot Animation
#------------------------------------------

# Calculate global min and max across all solutions and timesteps
# vmin = soln[:,:,var,:,:].min()
# vmax = soln[:,:,var,:,:].max()

# vmin = Weyl_Ricci_Ratio[:,:,:].min()
# vmax = Weyl_Ricci_Ratio[:,:,:].max()

# # Create contour levels
# levels = np.linspace(vmin, vmax, 50)

# Create figure and axis
# fig, ax = plt.subplots()


# j = 0
# var = 19


# # vmin = soln[:,var,:,:].min()
# # vmax = soln[:,var,:,:].max()
# for i in range(0,np.shape(t)[0],1):
   
    
#     # Clear previous contour collections
#     # for coll in ax.collections:
#     #     coll.remove()

#     # vmin = soln[:,i,var,:,:].min()
#     # vmax = soln[:,i,var,:,:].max()

#     # vmin = prims[:,i,var,:,:].min()
#     # vmax = prims[:,i,var,:,:].max()

#     # vmin = Weyl_Ricci_Ratio[i,:,:].min()
#     # vmax = Weyl_Ricci_Ratio[i,:,:].max()    


#     # vmin = density_grad[i,:,:].min()
#     # vmax = density_grad[i,:,:].max()  

#     # vmin = u_norm[:,i,:,:].min()
#     # vmax = u_norm[:,i,:,:].max()   
    

#     # Create contour levels
#     # levels = np.linspace(vmin, vmax, 120)
#     # levels = np.linspace(0.2, 3.0, 80)
#     # levels = np.linspace(-1, 1, 100)
#     # levels = np.linspace(0.0, 1.0, 200)

#     # "Conserved" Variables
#     # plt.contourf(x_coords,y_coords,Weyl_Ricci_Ratio[i,:,:], levels=levels)
#     # plt.contourf(x_coords,y_coords,nu_norm[i,:,:], levels=100)
#     # plt.contourf(x_coords,y_coords,nu1[i,:,:], levels=100)
#     # plt.contourf(x_coords,y_coords,nu2[i,:,:], levels=100)
#     plt.contourf(x_coords,y_coords,density_grad[i,:,:], levels=200)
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

# i = -1
# print(t[i])
# # var = 16
# fig, ax = plt.subplots()
# print(np.max(np.abs(soln[i,:,:,:])))


# # Create contour levels
# # vmin = soln[i,var,:,:].min()
# # vmax = soln[i,var,:,:].max()
# vmin = density_contrast[0,:,:].min()
# vmax = density_contrast[0,:,:].max()
# levels = np.linspace(vmin, vmax, 350)
# # levels = np.linspace(1e-6, 0.25, 350)
# # levels = np.linspace(0.0, 1e4, 100)
# # levels = np.linspace(-1.0, 1.0, 100)


# "Conserved" Variables
# plt.subplot()


# plt.figure(1)
# cnt = plt.contourf(x_coords,y_coords,density_contrast[0,:,:],levels=levels)
# # plt.contourf(x_coords,y_coords,np.log10(Sigma_scalar[i,:,:]),levels=100)
# # cnt = plt.contourf(x_coords,y_coords,mu[i,:,:]/np.max(mu[i,:,:]), levels=200)#,label='Zeta Density Grad')
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# # plt.title(f'$\\mathcal{{C}}/(R_{{ab}}R^{{ab}}), t={t[0]:.2f}$')
# plt.title(f'$t={t[0]:.2f}$')
# cnt.set_edgecolor("face")
# # plt.savefig(f'WeylRatio_t{t[0]:.2f}.png', dpi=200)
# # plt.legend()

# plt.figure(2)
# cnt = plt.contourf(x_coords,y_coords,density_contrast[-200,:,:],levels=levels)
# # plt.contourf(x_coords,y_coords,np.log10(Sigma_scalar[i,:,:]),levels=100)
# # cnt = plt.contourf(x_coords,y_coords,mu[i,:,:]/np.max(mu[i,:,:]), levels=200)#,label='Zeta Density Grad')
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(f'$t={t[-200]:.2f}$')
# # plt.title(f'$\\mathcal{{C}}/(R_{{ab}}R^{{ab}}), t={t[0]:.2f}$')
# cnt.set_edgecolor("face")

# plt.figure(3)
# cnt = plt.contourf(x_coords,y_coords,density_contrast[-100,:,:],levels=levels)
# # plt.contourf(x_coords,y_coords,np.log10(Sigma_scalar[i,:,:]),levels=100)
# # cnt = plt.contourf(x_coords,y_coords,mu[i,:,:]/np.max(mu[i,:,:]), levels=200)#,label='Zeta Density Grad')
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(f'$t={t[-100]:.2f}$')
# # plt.title(f'$\\mathcal{{C}}/(R_{{ab}}R^{{ab}}), t={t[0]:.2f}$')
# cnt.set_edgecolor("face")


# plt.figure(4)
# cnt = plt.contourf(x_coords,y_coords,density_contrast[-1,:,:],levels=levels)
# # plt.contourf(x_coords,y_coords,np.log10(Sigma_scalar[i,:,:]),levels=100)
# # cnt = plt.contourf(x_coords,y_coords,mu[i,:,:]/np.max(mu[i,:,:]), levels=200)#,label='Zeta Density Grad')
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(f'$t={t[-1]:.2f}$')
# # plt.title(f'$\\mathcal{{C}}/(R_{{ab}}R^{{ab}}), t={t[0]:.2f}$')
# cnt.set_edgecolor("face")



# plt.figure(2)
# cnt = plt.contourf(x_coords,y_coords,Weyl_Ricci_Ratio[50,:,:],levels=200)
# # plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[i,:,:]/np.max(kretschmann_scalar_3_normalised[0,:,:])),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(T_00_EW_norm[i,:,:]),levels=100)
# plt.colorbar()
# plt.title(f'$\\mathcal{{C}}/(R_{{ab}}R^{{ab}}), t={t[100]:.2f}$')
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# cnt.set_edgecolor("face")
# plt.savefig(f'WeylRatio_t{t[50]:.2f}.png', dpi=200)

# plt.figure(3)
# cnt = plt.contourf(x_coords,y_coords,Weyl_Ricci_Ratio[200,:,:],levels=200)
# # plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[i,:,:]/np.max(kretschmann_scalar_3_normalised[i,:,:])),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(H_EW_norm[i,:,:]),levels=100)
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(f'$\\mathcal{{C}}/(R_{{ab}}R^{{ab}}), t={t[200]:.2f}$')
# cnt.set_edgecolor("face")
# plt.savefig(f'WeylRatio_t{t[200]:.2f}.png', dpi=200)

# plt.figure(4)
# plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[0,:,:]),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(kretschmann_scalar_3_normalised[i,:,:]/np.max(kretschmann_scalar_3_normalised[i,:,:])),levels=100)
# # plt.contourf(x_coords,y_coords,np.log10(np.sqrt(Sigma_scalar[i,:,:])/H[i,:,:]),levels=100)
# plt.colorbar()
# plt.xlabel(r'$x^{1}$')
# plt.ylabel(r'$x^{2}$')
# plt.title(r'Plot of $\sigma/H$')




plt.show()




#-----------------------------------
# 3D Plot Animation
#-----------------------------------
# var = 14
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# skip = 1
# for i in range(0,np.shape(t)[0],3):

    
#         CS = ax.plot_surface(x_coords[::skip,::skip],y_coords[::skip,::skip],Weyl_Ricci_Ratio[i,::skip,::skip], cmap=cm.coolwarm)
#         # plt.colorbar()
#         ax.set_zlim(0,np.max(Weyl_Ricci_Ratio[i,::skip,::skip]))
#         plt.draw()
#         plt.title(t[i])
#         plt.pause(0.01)
#         ax.cla()



#-----------------------------------
# 3D Plot Fixed Timestep
#-----------------------------------
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# i = 0
# var = 1


# # xt_T_mesh, xt_X_mesh = np.meshgrid(t,x_coords[:,0],indexing='ij')

# # fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# # CS = ax.plot_surface(xt_T_mesh,xt_X_mesh,np.log(np.abs(Weyl_Ricci_Ratio[:,:,10])), cmap=cm.coolwarm)
# # ax.set_xlabel('$t$')
# # ax.set_ylabel('$x$')
# # ax.xaxis.pane.fill = False 
# # ax.yaxis.pane.fill = False 
# # ax.grid(False)
# # ax.set_zlim(-0.06,0.04)


# # vmin = soln[i,var,:,:].min()
# # vmax = soln[i,var,:,:].max()
# # CS = ax.plot_surface(x_coords,y_coords,soln[0,i,var,:,:], cmap=cm.coolwarm)


# plt.figure(1)
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# CS = ax.plot_surface(x_coords,y_coords,mu[0,:,:], cmap=cm.coolwarm)
# # ax.set_zlim(-0.06,0.04)
# ax.set_xlabel('$x$')
# ax.set_ylabel('$y$')
# # ax.set_zlabel(r'$\mathcal{C}/(R_{ab}R^{ab})$')
# # ax.zaxis.labelpad=10
# # plt.title(f"$t={t[0]},N^{2}={Nx}^{2}$")

# plt.figure(2)
# fig, ax2 = plt.subplots(subplot_kw={"projection": "3d"})
# CS = ax2.plot_surface(x_coords,y_coords,mu[10,:,:], cmap=cm.coolwarm)
# # ax2.set_zlim(-0.06,0.04)
# ax2.set_xlabel('$x$')
# ax2.set_ylabel('$y$')
# # ax2.set_zlabel(r'$\mathcal{C}/(R_{ab}R^{ab})$')
# # ax2.zaxis.labelpad=10
# # plt.title(f"$t={t[i]},N^{2}={Nx}^{2}$")


# plt.figure(3)
# fig, ax3 = plt.subplots(subplot_kw={"projection": "3d"})
# CS = ax3.plot_surface(x_coords,y_coords,mu[40,:,:], cmap=cm.coolwarm)
# # ax3.set_zlim(-0.06,0.04)
# ax3.set_xlabel('$x$')
# ax3.set_ylabel('$y$')
# # ax3.set_zlabel(r'$\mathcal{C}/(R_{ab}R^{ab})$')
# # ax3.zaxis.labelpad=10
# # plt.title(f"$t={t[i]},N^{2}={Nx}^{2}$")

# print(t[0],t[10],t[40])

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



# plt.plot(t,np.max(np.abs(nu1[:,:,:]),axis=(1,2)))
# for i in range(Nx):
#     plt.plot(t,np.abs(Sigma_plus[:,i,0]))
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

