import numpy as np
from matplotlib import pyplot as plt
import h5py

import numpy as np
import h5py
from scipy import integrate
import matplotlib.pyplot as plt
from scipy.optimize import newton
from scipy.interpolate import CubicSpline

#-----------------------------------------
# Finite Difference Functions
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




############################################################################
# Norm Functions
############################################################################

def computel2norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        l2norm[i] = np.sqrt(dx**2*np.sum(f[i,:,:]**2))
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




def computel2norm_single(f,dx):    
    return np.sqrt(dx**2*np.sum(f[:,:]**2))

def computel1norm_single(f,dx):    
    return dx**2*np.sum(np.abs(f[:,:]))

def computelinfnorm_single(f):    
    return np.max(np.abs(f[:,:]))

def compute_integral_abs(f,dx):
    """This function outputs a vector whose 
    ith entry is the absolute value of spatial integral at timestep i"""
    int_eval = np.zeros_like(f[:,1,1])
    for i in range(0,np.shape(f)[0]):
        int_eval[i] = np.abs(dx**2*np.sum(f[i,:,:]))
    return int_eval

# def computeH3norm(f,dx):
#     """This function outputs a vector whose 
#     ith entry is the H3 norm at timestep i"""
#     l2norm = np.zeros_like(f[:,1])
#     for i in range(0,np.shape(f)[0]):
#         l2norm[i] = np.sqrt(dx**2*np.sum(Dx3(f[i,:],dx)**2))
#     return l2norm

def restrict_grid(soln,num_grids):
    """ In a cell-centred scheme, the cell centres will not be aligned
        for different resolutions. Thus, we must average/restrict the cell-centred values from
         high resolution runs to align with the low resolution cells. 
         
         For a *finite volume* code (i.e. evolving cell averages), then we can just use the arithmetic mean of
         the cell averages contained in the coarse cell. 
         
         For a finite difference code, we need to use interpolation of at least the same order accuracy as the scheme itself,
         i.e. 2nd order interpolation for a 2nd order code, 4th order interpolation for a 4th order code etc."""
    

    # 4th Order Lagrange Interpolation Weights Matrix 
    W = np.array([
        [1,  -9,  -9, 1],
        [-9, 81,  81, -9],
        [-9, 81,  81, -9],
        [1,  -9,  -9, 1]]) / 256.0
    
    n = soln.shape[0] # Number of grid points for high res run
    averaged_runs = []

    averaged_runs.append(soln)


    for k in range(1,num_grids+1):

        n_coarse = int(n/(2**(k)))
        n_fine = int(2*n_coarse)
        averaged_runs.append(np.zeros((n_coarse,n_coarse)))

        for parent_index_x in range(n_coarse):
            child_index_x = 2 * parent_index_x
            for parent_index_y in range(n_coarse):
                child_index_y = 2 * parent_index_y

                ### FV Conservative update
                # averaged_runs[k][parent_index_x,parent_index_y] = 0.25*(averaged_runs[k-1][child_index_x,child_index_y] + averaged_runs[k-1][child_index_x+1,child_index_y]\
                #                                     + averaged_runs[k-1][child_index_x,child_index_y+1] + averaged_runs[k-1][child_index_x+1,child_index_y+1])
                

                          
                # FD 4th Order Interpolation
                fine_stencil = W[0,0]*averaged_runs[k-1][child_index_x-1,child_index_y-1] + W[0,1]*averaged_runs[k-1][child_index_x-1,child_index_y] \
                            + W[0,2]*averaged_runs[k-1][child_index_x-1,(child_index_y+1)%n_fine] + W[0,3]*averaged_runs[k-1][child_index_x-1,(child_index_y+2)%n_fine] \
                            + W[1,0]*averaged_runs[k-1][child_index_x,child_index_y-1] + W[1,1]*averaged_runs[k-1][child_index_x,child_index_y] \
                            + W[1,2]*averaged_runs[k-1][child_index_x,(child_index_y+1)%n_fine] + W[1,3]*averaged_runs[k-1][child_index_x,(child_index_y+2)%n_fine] \
                            + W[2,0]*averaged_runs[k-1][(child_index_x+1)%n_fine,child_index_y-1] + W[2,1]*averaged_runs[k-1][(child_index_x+1)%n_fine,child_index_y] \
                            + W[2,2]*averaged_runs[k-1][(child_index_x+1)%n_fine,(child_index_y+1)%n_fine] + W[2,3]*averaged_runs[k-1][(child_index_x+1)%n_fine,(child_index_y+2)%n_fine] \
                            + W[3,0]*averaged_runs[k-1][(child_index_x+2)%n_fine,child_index_y-1] + W[3,1]*averaged_runs[k-1][(child_index_x+2)%n_fine,child_index_y] \
                            + W[3,2]*averaged_runs[k-1][(child_index_x+2)%n_fine,(child_index_y+1)%n_fine] + W[3,3]*averaged_runs[k-1][(child_index_x+2)%n_fine,(child_index_y+2)%n_fine] 
                
                averaged_runs[k][parent_index_x, parent_index_y] = fine_stencil

    return averaged_runs


###########################################################################
# Compute Constraints
###########################################################################

def constraint_eval(soln,lmbda,K,dx,t):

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
    T_00 = soln[:,18,:,:] # Matter with both indices down!
    T_01 = -soln[:,19,:,:]
    T_02 = -soln[:,20,:,:]
    T_03 = -soln[:,21,:,:]
    alpha = soln[:,22,:,:]
    udot1 = soln[:,23,:,:]
    udot2 = soln[:,24,:,:]

    # nu_norm = nu1**2 + nu2**2 + nu3**2
    # T_00_Fluid = np.exp(zeta)
    # T_00 = T_00_Fluid + lmbda
    # T_01 = -((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu1
    # T_02 = -((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu2
    # T_03 = -((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu3
    # T_11 = ((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu1*nu1 + ((K*(1.0- nu_norm)*T_00_Fluid))/(1.0+ K*nu_norm) - lmbda
    # T_12 = ((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu1*nu2 
    # T_13 = ((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu1*nu3
    # T_22 = ((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu2*nu2 + ((K*(1.0- nu_norm)*T_00_Fluid))/(1.0+ K*nu_norm) - lmbda
    # T_23 = ((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu2*nu3
    # T_33 = ((1.0+ K)*T_00_Fluid )/(1.0+ K*nu_norm)*nu3*nu3 + ((K*(1.0- nu_norm)*T_00_Fluid))/(1.0+ K*nu_norm) - lmbda


    ### Vacuum Test with Cosmological Constant
    # T_00 = lmbda + 0.0*e11
    # T_01 = 0.0*e11
    # T_02 = 0.0*e11
    # T_03 = 0.0*e11



    C_M1 = np.zeros_like(e11)
    C_M2 = np.zeros_like(e11)
    C_M3 = np.zeros_like(e11)
    C_H = np.zeros_like(e11)
    C1_112 = np.zeros_like(e11)
    C1_122 = np.zeros_like(e11)
    C1_132 = np.zeros_like(e11)
    C1_133 = np.zeros_like(e11)
    C1_233 = np.zeros_like(e11)
    C4 = np.zeros_like(e11)
    C3_1 = np.zeros_like(e11)
    C3_2 = np.zeros_like(e11)


    for i in range(np.shape(t)[0]):

        C1_112[i,:,:] = e1(e21[i,:,:],e11[i,:,:],e12[i,:,:],dx) - e2(e11[i,:,:],e21[i,:,:],e22[i,:,:],dx) - np.sqrt(3)*ahat1[i,:,:]*e21[i,:,:] + np.sqrt(3)*ahat2[i,:,:]*e11[i,:,:] \
                        - np.sqrt(3)*(nhat[i,:,:]*e11[i,:,:] + n_times[i,:,:]*e21[i,:,:])

        C1_122[i,:,:] = e1(e22[i,:,:],e11[i,:,:],e12[i,:,:],dx) - e2(e12[i,:,:],e21[i,:,:],e22[i,:,:],dx) - np.sqrt(3)*ahat1[i,:,:]*e22[i,:,:] + np.sqrt(3)*ahat2[i,:,:]*e12[i,:,:] \
                        - np.sqrt(3)*(nhat[i,:,:]*e12[i,:,:] + n_times[i,:,:]*e22[i,:,:])

        C1_132[i,:,:] = e1(e23[i,:,:],e11[i,:,:],e12[i,:,:],dx) - e2(e13[i,:,:],e21[i,:,:],e22[i,:,:],dx) - np.sqrt(3)*ahat1[i,:,:]*e23[i,:,:] + np.sqrt(3)*ahat2[i,:,:]*e13[i,:,:] \
                        - np.sqrt(3)*(nhat[i,:,:]*e13[i,:,:] + n_times[i,:,:]*e23[i,:,:] + 2*n_plus[i,:,:]*e33[i,:,:])

        C1_133[i,:,:] = e1(e33[i,:,:],e11[i,:,:],e12[i,:,:],dx) - np.sqrt(3)*ahat1[i,:,:]*e33[i,:,:] + np.sqrt(3)*n_times[i,:,:]*e33[i,:,:]

        C1_233[i,:,:] = e2(e33[i,:,:],e21[i,:,:],e22[i,:,:],dx) - np.sqrt(3)*ahat2[i,:,:]*e33[i,:,:] - np.sqrt(3)*nhat[i,:,:]*e33[i,:,:]

        C3_1[i,:,:] = udot1[i,:,:] - alpha[i,:,:]**(-1)*e1(alpha[i,:,:],e11[i,:,:],e12[i,:,:],dx)

        C3_2[i,:,:] = udot2[i,:,:] - alpha[i,:,:]**(-1)*e1(alpha[i,:,:],e21[i,:,:],e22[i,:,:],dx)

        C4[i,:,:] = (-2*np.sqrt(3)*n_plus[i,:,:]*e33[i,:,:])/(e11[i,:,:]*e22[i,:,:] - e12[i,:,:]*e21[i,:,:])
        
        C_M1[i,:,:] = -2*e1(sigma_plus[i,:,:],e11[i,:,:],e12[i,:,:],dx) + np.sqrt(3)*e2(sigma3[i,:,:],e21[i,:,:],e22[i,:,:],dx) - 2*e1(H[i,:,:],e11[i,:,:],e12[i,:,:],dx) \
                        + 6*np.sqrt(3)*sigma_plus[i,:,:]*ahat1[i,:,:] - 9*sigma3[i,:,:]*ahat2[i,:,:] \
                        + 6*n_times[i,:,:]*sigma_minus[i,:,:] + 3*nhat[i,:,:]*sigma3[i,:,:] + 6*n_plus[i,:,:]*sigma_times[i,:,:] - T_01[i,:,:]

        C_M2[i,:,:] = np.sqrt(3)*e1(sigma3[i,:,:],e11[i,:,:],e12[i,:,:],dx) + e2(sigma_plus[i,:,:],e21[i,:,:],e22[i,:,:],dx) + np.sqrt(3)*e2(sigma_minus[i,:,:],e21[i,:,:],e22[i,:,:],dx) \
                        - 2*e2(H[i,:,:],e21[i,:,:],e22[i,:,:],dx) - 9*sigma3[i,:,:]*ahat1[i,:,:] \
                        - 3*np.sqrt(3)*(sigma_plus[i,:,:]+np.sqrt(3)*sigma_minus[i,:,:])*ahat2[i,:,:] + np.sqrt(3)*nhat[i,:,:]*(3*sigma_plus[i,:,:] - np.sqrt(3)*sigma_minus[i,:,:]) \
                        - 3*n_times[i,:,:]*sigma3[i,:,:] - 6*n_plus[i,:,:]*sigma2[i,:,:] - T_02[i,:,:]

        C_M3[i,:,:] = np.sqrt(3)*e1(sigma2[i,:,:],e11[i,:,:],e12[i,:,:],dx) + np.sqrt(3)*e2(sigma_times[i,:,:],e21[i,:,:],e22[i,:,:],dx) - 9*sigma2[i,:,:]*ahat1[i,:,:] - 9*sigma_times[i,:,:]*ahat2[i,:,:] \
                        -3*nhat[i,:,:]*sigma_times[i,:,:] + 3*n_times[i,:,:]*sigma2[i,:,:] - T_03[i,:,:]

        C_H[i,:,:] = 4*np.sqrt(3)*e1(ahat1[i,:,:],e11[i,:,:],e12[i,:,:],dx) + 4*np.sqrt(3)*e2(ahat2[i,:,:],e21[i,:,:],e22[i,:,:],dx) + 6*H[i,:,:]**2 - 18*(ahat1[i,:,:]**2 + ahat2[i,:,:]**2) \
                    - 6*(nhat[i,:,:]**2 + n_times[i,:,:]**2 + n_plus[i,:,:]**2) - 6*(sigma_plus[i,:,:]**2 + sigma_minus[i,:,:]**2 + sigma2[i,:,:]**2 + sigma3[i,:,:]**2 + sigma_times[i,:,:]**2)\
                    - 2*T_00[i,:,:]


    return C_M1, C_M2, C_M3, C_H, C1_112, C1_122, C1_132, C1_133, C1_233, C3_1, C3_2, C4
    




############################################################################
# Recover Primitive Variables
############################################################################
grid_list = []
convergence_list = []
convergence_arrays = []
norm_list = []
t_list = []
dx_list = []
N_list = []


# file_names = ['N32_Test.hdf5','N64_Test.hdf5','N128_Test.hdf5','N256_Test.hdf5','N512_Test.hdf5']
# file_names = ['N50_GaugeWaveTest.hdf5','N100_GaugeWaveTest.hdf5','N200_GaugeWaveTest.hdf5']#,'N256_GaugeWaveTest.hdf5']
file_names = ['N32_FLRW_Test.hdf5','N64_FLRW_Test.hdf5','N128_FLRW_Test.hdf5']#,'N256_GaugeWaveTest.hdf5']

for k in range(len(file_names)):
    Output = h5py.File('../HDF_Files/'+file_names[k], 'r')

    time = -1
    Var = 14

    # Load solution data
    soln = Output['Patch_1/Solution_Array'][:,:,:,:].transpose(0, 1, 3, 2)

    print(soln.shape)

    ### Load auxiliary variables
    aux = Output['Aux'][:]
    K = aux[0]
    lmbda = aux[1]
    
    t = Output['Time'][:]
    x_coords = Output['x_coordinates'][:,:].T
    y_coords = Output['y_coordinates'][:,:].T
 
    Nx = np.shape(x_coords)[0]
    Ny = np.shape(x_coords)[1]

    ### Compute spatial step
    dx = np.abs(x_coords[2,1]-x_coords[1,1])
    dy = np.abs(y_coords[1,2]-y_coords[1,1])

    print(t[time])

    C_M1, C_M2, C_M3, C_H, C1_112, C1_122,\
          C1_132, C1_133, C1_233, C3_1, C3_2, C4 = constraint_eval(soln,lmbda,K,dx,t)
    l2norm = computel2norm(C_H,dx)
    # l2norm = compute_integral_abs(C4,dx)

    t_list.append(t)
    norm_list.append(l2norm)
    # grid_list.append(grid)
    convergence_list.append(soln[time,Var,:,:])
    convergence_arrays.append(soln[:,Var,:,:])
    print(soln[time,Var,:,:].shape)
    dx_list.append(dx)
    N_list.append(Nx)


### Compute restricted high resolution run
avg_high_res = restrict_grid(convergence_list[2],2)


plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)





plt.figure(1)
plt.plot(t_list[0],np.log2(norm_list[0]),label=r'$32$')
plt.plot(t_list[1],np.log2(norm_list[1]),label=r'$64$')
plt.plot(t_list[2],np.log2(norm_list[2]),label=r'$128$')
# plt.plot(t_list[3],np.log2(norm_list[3]),label=r'$256$')
# plt.plot(t_list[4],np.log2(norm_list[4]),label=r'$512$')
# plt.plot(t_list[0],norm_list[0],label=r'$50$')
# plt.plot(t_list[1],norm_list[1],label=r'$100$')
# plt.plot(t_list[2],norm_list[2],label=r'$200$')
# plt.plot(t_list[3],norm_list[3],label=r'$400$')
# plt.plot(t_list[5],np.log2(norm_list[5]),label=r'$6400$')
# plt.plot(t_list[3],np.max(np.log(np.abs(E11)),axis=1),label='E11')
# plt.plot(t_list[3],np.max(tau_log,axis=1),label='T^00')
# plt.plot(t_list[4],np.log2(norm_list[4]),label=r'$3200$')
plt.xlabel(r'$t$')
plt.ylabel(r'$\log_{2}\|C_{H}\|_{2}$')
# plt.ylabel(r'$| C_{4}|$')
# plt.ylim(-1e-14,1e-14)
# plt.yscale('log')
plt.legend()
# plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0)
plt.tight_layout()
# plt.yscale("log")
# plt.ylim([10**(-15),1])
# print(t_original[time])
plt.show()


plt.figure(2)
plt.plot(t_list[0],np.log2(computel2norm(convergence_arrays[0][:]-avg_high_res[-1][:],dx_list[0])),label=r'$50$')
plt.plot(t_list[1],np.log2(computel2norm(convergence_arrays[1][:]-avg_high_res[-2][:],dx_list[0])),label=r'$100$')
# plt.plot(t_list[2],np.log2(computel2norm(convergence_arrays[2][:]-avg_high_res[-3][:],dx_list[0])),label=r'$200$')
plt.xlabel(r'$t$')
plt.ylabel(r'$\log_{2}\|\Delta\|_{2}$')
plt.legend()
# plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0)
plt.tight_layout()
# plt.yscale("log")
# plt.ylim([10**(-15),1])
# print(t_original[time])
plt.show()




# norm1_L2 = computel2norm_single(convergence_list[0][:]-avg_high_res[-1][:],dx_list[0])
# norm2_L2 = computel2norm_single(convergence_list[1][:]-avg_high_res[-2][:],dx_list[1])
# norm3_L2 = computel2norm_single(convergence_list[2][:]-avg_high_res[-3][:],dx_list[2])
# norm4_L2 = computel2norm_single(convergence_list[3][:]-avg_high_res[-4][:],dx_list[3])
# L2_errors = [norm1_L2,norm2_L2,norm3_L2,norm4_L2]
# L2_order = np.log2([0.0, L2_errors[0]/L2_errors[1], L2_errors[1]/L2_errors[2], L2_errors[2]/L2_errors[3]])
# L2_order[0] = 0.0


# norm1_L1 = computel1norm_single(convergence_list[0][:]-avg_high_res[-1][:],dx_list[0])
# norm2_L1 = computel1norm_single(convergence_list[1][:]-avg_high_res[-2][:],dx_list[1])
# norm3_L1 = computel1norm_single(convergence_list[2][:]-avg_high_res[-3][:],dx_list[2])
# norm4_L1 = computel1norm_single(convergence_list[3][:]-avg_high_res[-4][:],dx_list[3])
# L1_errors = [norm1_L1,norm2_L1,norm3_L1,norm4_L1]
# L1_order = np.log2([0.0, L1_errors[0]/L1_errors[1], L1_errors[1]/L1_errors[2], L1_errors[2]/L1_errors[3]])
# L1_order[0] = 0.0

# norm1_Linf = computelinfnorm_single(convergence_list[0][:]-avg_high_res[-1][:])
# norm2_Linf = computelinfnorm_single(convergence_list[1][:]-avg_high_res[-2][:])
# norm3_Linf = computelinfnorm_single(convergence_list[2][:]-avg_high_res[-3][:])
# norm4_Linf = computelinfnorm_single(convergence_list[3][:]-avg_high_res[-4][:])
# Linf_errors = [norm1_Linf,norm2_Linf,norm3_Linf,norm4_Linf]
# Linf_order = np.log2([0.0, Linf_errors[0]/Linf_errors[1], Linf_errors[1]/Linf_errors[2], Linf_errors[2]/Linf_errors[3]])
# Linf_order[0] = 0.0

# # Print error table 
# print('===============================================================================')
# print('  N     L_2 Error     Order     L_1 Error     Order       L_Inf Error    Order ')
# print('===============================================================================')
# for k in range(len(file_names)-1):
#     print('{:6d}   {:.4e}  {:.4e}   {:.4e}  {:.4e}   {:.4e}  {:.4e} '.format(N_list[k], L2_errors[k], L2_order[k], L1_errors[k], L1_order[k], Linf_errors[k], Linf_order[k]))
# print('===============================================================================')



