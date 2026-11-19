import numpy as np
from matplotlib import pyplot as plt
from matplotlib import cm
from matplotlib import ticker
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
plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=15)



#--------------------------------------------
# Load Files
#-------------------------------------------

files = ['Test_N256_K0p20_nparam1p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam2p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam3p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam4p000e+00_eps1e-2.hdf5',\
        'Test_N256_K0p20_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam6p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam7p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam8p000e+00_eps1e-2.hdf5',\
        'Test_N256_K0p20_nparam9p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam1p000e+01_eps1e-2.hdf5']

# files = ['Test_N256_K0p05_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p10_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p20_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p30_nparam5p000e+00_eps1e-2.hdf5',\
#         'Test_N256_K0p40_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p50_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p60_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p70_nparam5p000e+00_eps1e-2.hdf5',\
#         'Test_N256_K0p80_nparam5p000e+00_eps1e-2.hdf5','Test_N256_K0p90_nparam5p000e+00_eps1e-2.hdf5']
for file in files:

    ### Load HDF File
    Output_1 = h5py.File(f'../HDF_Files/{file}', 'r')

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


        p_init = K*(3*H[i,:,:]**2)*(1/n)*mu[i,:]**((n+1)/n)

    nu_norm = nu1**2 + nu2**2 + nu3**2
    pressure = K**(3*H**2)**(1/n)*mu**((n+1)/n)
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

    for i in range(np.shape(t)[0]):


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


        E_11[i,:,:] = -2*Sigma_plus[i,:,:] - (4*Sigma_plus[i,:,:]**2 + 3*Sigma3[i,:,:]**2 + 3*Sigma2[i,:,:]**2 - 2/3*Sigma_scalar[i,:,:])\
                        + S_11[i,:,:] - 1.5*(2/3*T_11_tilde[i,:,:] - 1/3*T_22_tilde[i,:,:] - 1/3*T_33_tilde[i,:,:])

        E_12[i,:,:] = np.sqrt(3)*Sigma3[i,:,:] - (-2*np.sqrt(3)*Sigma_plus[i,:,:]*Sigma3[i,:,:] \
                    + np.sqrt(3)*Sigma3[i,:,:]*(Sigma_plus[i,:,:] + np.sqrt(3)*Sigma_minus[i,:,:]) + 3*Sigma2[i,:,:]*Sigma_times[i,:,:]) + S_12[i,:,:] - 1.5*T_12_tilde[i,:,:]

        E_13[i,:,:] = np.sqrt(3)*Sigma2[i,:,:] - ( -2*np.sqrt(3)*Sigma_plus[i,:,:]*Sigma2[i,:,:] + 3*Sigma3[i,:,:]*Sigma_times[i,:,:] \
                        +np.sqrt(3)*Sigma2[i,:,:]*(Sigma_plus[i,:,:] - np.sqrt(3)*Sigma_minus[i,:,:])) + S_13[i,:,:] - 1.5*T_13_tilde[i,:,:]

        E_22[i,:,:] = (Sigma_plus[i,:,:] + np.sqrt(3)*Sigma_minus[i,:,:]) - (3*Sigma3[i,:,:]**2 \
                        + (Sigma_plus[i,:,:] + np.sqrt(3)*Sigma_minus[i,:,:])**2 + 3*Sigma_times[i,:,:]**2  -2/3*Sigma_scalar[i,:,:]) \
                        + S_22[i,:,:] - 1.5*(2/3*T_22_tilde[i,:,:] - 1/3*T_11_tilde[i,:,:] - 1/3*T_33_tilde[i,:,:])

        E_23[i,:,:] = np.sqrt(3)*Sigma_times[i,:,:] - (3*Sigma2[i,:,:]*Sigma3[i,:,:] + 2*np.sqrt(3)*Sigma_plus[i,:,:]*Sigma_times[i,:,:])\
                        +S_23[i,:,:] - 1.5*T_23_tilde[i,:,:]

        E_33[i,:,:] = (Sigma_plus[i,:,:] - np.sqrt(3)*Sigma_minus[i,:,:]) - (3*Sigma2[i,:,:]**2 + 3*Sigma_times[i,:,:]**2 \
                    + (Sigma_plus[i,:,:] - np.sqrt(3)*Sigma_minus[i,:,:])**2 - 2/3*Sigma_scalar[i,:,:]) + S_33[i,:,:] \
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

        #------------------------- Spatial Determinant \sqrt{h} ------------------------------------------------------

        spatial_det[i,:,:] = 1/(H[i,:,:]**3*(E11[i,:,:]*E22[i,:,:]-E12[i,:,:]*E21[i,:,:])*E33[i,:,:])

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

    Kretschmann_Scalar_4D_Physical = np.zeros_like(Kretschmann_Scalar_4D)
    for i in range(np.shape(t)[0]):
        Kretschmann_Scalar_4D_Physical[i,:,:] = Kretschmann_Scalar_4D[i,:,:]*H[i,:,:] 

    R_0A_Contracted = 9.0*(-T_01_tilde**2 - T_02_tilde**2 - T_03_tilde**2)
    R_AB_Contracted = 9.0*(T_11_tilde**2 + T_22_tilde**2 + T_33_tilde**2 + 2.0*(T_12_tilde**2 + T_13_tilde**2 + T_23_tilde**2))
    R_anisotropic_AB = R_AB_Contracted - 3.0*(T_11_tilde + T_22_tilde + T_33_tilde)**2

    Weyl_Ricci_Ratio = Weyl_C_scalar/(9.0*(T_00_tilde**2 - 2*T_01_tilde**2 - 2*T_02_tilde**2 - 2*T_03_tilde**2 \
                                    + T_11_tilde**2 + 2*T_12_tilde**2 + 2*T_13_tilde**2 + T_22_tilde**2 + 2*T_23_tilde**2 + T_33_tilde**2))


    # Hamiltonian_hubble = 1 + ricci_scalar_3/(6*H) - T_00/(3*H**2) - Sigma_scalar/H

    H_max = np.max(np.abs(H),axis=(1,2))[:]
    H_max_int = cumulative_trapezoid(H_max,t,initial=0)
    t_var = t


    # plt.plot(t,np.max(np.abs(Sigma_scalar),axis=(1,2)),label=f'$n=$ {n}',color = plt.cm.viridis(n/10))
    # plt.plot(t,np.max(np.abs(max_frame_comp),axis=(1,2)),label=f'$n=$ {n}',color = plt.cm.viridis(n/10))
    plt.plot(t,np.max(np.abs(Weyl_Ricci_Ratio),axis=(1,2)),label=f'$n=$ {n}',color = plt.cm.viridis(n/10))

# plt.ylabel(r'$\max|\Sigma_{AB}\Sigma^{AB}|$')
# plt.ylabel(r'$\max|E^{\Omega}_{A}|$')
plt.ylabel(r'$\max|\frac{\mathcal{C}}{R_{ab}R^{ab}}|$')
plt.xlabel(r'$t$')
plt.grid(alpha=0.8)
plt.yscale('log')
# plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))   
plt.show()