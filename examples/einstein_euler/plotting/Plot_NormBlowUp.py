import numpy as np
from matplotlib import pyplot as plt
import h5py


#--------------------------------------------
# Plotting Commands
#-------------------------------------------
plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)


#---------------------------------------------
# Norm Function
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


#--------------------------------------------
# Finite Difference Stencils
#-------------------------------------------
def Dx(f,dx):
    """ This function calculates the first derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))

    # Interior points
    df[2:n-2] = (1/12*f[0:n-4]-2/3*f[1:n-3]+2/3*f[3:n-1]-1/12*f[4:n])/(h)
    
    # One-sided difference at boundaries
    df[0] = (-25/12*f[0] + 4*f[1] - 3*f[2] + 4/3*f[3] -1/4*f[4])/(h)
    df[1] = (-25/12*f[1] + 4*f[2] - 3*f[3] + 4/3*f[4] -1/4*f[5])/(h)

    df[-1] = (25/12*f[-1] - 4*f[-2] + 3*f[-3] - 4/3*f[-4] +1/4*f[-5])/(h)
    df[-2] = (25/12*f[-2] - 4*f[-3] + 3*f[-4] - 4/3*f[-5] +1/4*f[-6])/(h)

    
    return df


def Dx2(f,dx):
    """ This function calculates the second derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    # Interior points
    df[2:n-2] = (-1/12*f[0:n-4]+4/3*f[1:n-3]-5/2*f[2:n-2]+4/3*f[3:n-1]-1/12*f[4:n])/(h**2)
    
    # One-sided difference at boundaries
    df[0] = (15/4*f[0] -77/6*f[1] +107/6*f[2] -13*f[3] +61/12*f[4] -5/6*f[5])/(h**2)
    df[1] = (15/4*f[1] -77/6*f[2] +107/6*f[3] -13*f[4] +61/12*f[5] -5/6*f[6])/(h**2)

    df[-1] = (15/4*f[-1] -77/6*f[-2] +107/6*f[-3] -13*f[-4] +61/12*f[-5] -5/6*f[-6])/(h**2)
    df[-2] = (15/4*f[-2] -77/6*f[-3] +107/6*f[-4] -13*f[-5] +61/12*f[-6] -5/6*f[-7])/(h**2)

    
    return df


#--------------------------------------------
# Finite Difference Stencils
#-------------------------------------------
def Dx(f,dx):
    """ This function calculates the first derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))

    # Interior points
    df[2:n-2] = (1/12*f[0:n-4]-2/3*f[1:n-3]+2/3*f[3:n-1]-1/12*f[4:n])/(h)
    
    # One-sided difference at boundaries
    df[0] = (-25/12*f[0] + 4*f[1] - 3*f[2] + 4/3*f[3] -1/4*f[4])/(h)
    df[1] = (-25/12*f[1] + 4*f[2] - 3*f[3] + 4/3*f[4] -1/4*f[5])/(h)

    df[-1] = (25/12*f[-1] - 4*f[-2] + 3*f[-3] - 4/3*f[-4] +1/4*f[-5])/(h)
    df[-2] = (25/12*f[-2] - 4*f[-3] + 3*f[-4] - 4/3*f[-5] +1/4*f[-6])/(h)

    
    return df


def Dx2(f,dx):
    """ This function calculates the second derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    # Interior points
    df[2:n-2] = (-1/12*f[0:n-4]+4/3*f[1:n-3]-5/2*f[2:n-2]+4/3*f[3:n-1]-1/12*f[4:n])/(h**2)
    
    # One-sided difference at boundaries
    df[0] = (15/4*f[0] -77/6*f[1] +107/6*f[2] -13*f[3] +61/12*f[4] -5/6*f[5])/(h**2)
    df[1] = (15/4*f[1] -77/6*f[2] +107/6*f[3] -13*f[4] +61/12*f[5] -5/6*f[6])/(h**2)

    df[-1] = (15/4*f[-1] -77/6*f[-2] +107/6*f[-3] -13*f[-4] +61/12*f[-5] -5/6*f[-6])/(h**2)
    df[-2] = (15/4*f[-2] -77/6*f[-3] +107/6*f[-4] -13*f[-5] +61/12*f[-6] -5/6*f[-7])/(h**2)

    
    return df

#--------------------------------------------
# Formatting Commands
#-------------------------------------------

def sci_latex(x, sig=3):
    """Format a float as a LaTeX \\times 10^{power} string."""
    exp = int(np.floor(np.log10(abs(x))))
    coeff = x / 10**exp
    return f"{coeff:.{sig-1}f} \\times 10^{{{exp}}}"

def fmt(x):
    """Format a float for use in a filename, e.g. 1.5 -> 1p5"""
    return f"{x:.3e}".replace(".", "p")

def fmt2(x):
    """Format a float for use in a filename, e.g. 1.5 -> 1p5"""
    return f"{x:.2f}".replace(".", "p")


#--------------------------------------------
# Load Files, Plot Norms
#-------------------------------------------


# file_names = ['Run_N400_K0p40_eps1e-5.hdf5','Run_N400_K0p45_eps1e-5.hdf5','Run_N400_K0p50_eps1e-5.hdf5','Run_N400_K0p55_eps1e-5.hdf5']
# file_names = ['Run_N400_K0p45_eps1e-5.hdf5','Run_N400_K0p50_eps1e-5.hdf5','Run_N400_K0p55_eps1e-5.hdf5']

file_names = ['Run_N100_K0p9_eps1e-5.hdf5','Run_N200_K0p9_eps1e-5.hdf5']#,'Run_N400_K0p55_eps1e-5.hdf5']

for k in range(len(file_names)):
    Output = h5py.File('../HDF_Files/'+file_names[k], 'r')

    # Load solution data
    soln = Output['Patch_1/Solution_Array'][:,:,:,:].transpose(0, 1, 3, 2)

    ### Load auxiliary variables
    aux = Output['Aux'][:]
    K = aux[0]
    lmbda = aux[1]

    print(f"K = {K}")
    print(f'Lambda = {lmbda}')

    ### Load time data and computational coordinates 
    t = Output['Time'][:]
    x_coords = Output['x_coordinates'][:,:].T
    y_coords = Output['y_coordinates'][:,:].T

    Nx = np.shape(x_coords)[0]
    Ny = np.shape(x_coords)[1]


    ### Compute spatial step
    dx = np.abs(x_coords[2,1]-x_coords[1,1])
    dy = np.abs(y_coords[1,2]-y_coords[1,1])

    print(np.shape(soln))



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
    zeta = soln[:,18,:,:]
    nu1 = soln[:,19,:,:]
    nu2 = soln[:,20,:,:]
    nu3 = soln[:,21,:,:]


    zeta_Hs = Hs_norm(zeta,Nx,dx,2)

    max_dt_norm = np.argmax(Dx(zeta_Hs,0.25))

    plt.plot(t[:],zeta_Hs[:]/zeta_Hs[0],label=f'K = {K}')#,color = plt.cm.viridis(K))
    # plt.plot(t[:],zeta_H3[:]/zeta_H3[0],label=f'K = {K}',color = plt.cm.viridis(K))

eps_param_array = np.logspace(-5.0,-2.0,32)
K_param_array = [0.9]
# K_param_array = [0.45]
H1_norms = [[] for _ in range(len(K_param_array))]
H2_norms = [[] for _ in range(len(K_param_array))]
H3_norms = [[] for _ in range(len(K_param_array))]
H4_norms = [[] for _ in range(len(K_param_array))]
H5_norms = [[] for _ in range(len(K_param_array))]
t_array = [[] for _ in range(len(K_param_array))]
t_crit_array = [[] for _ in range(len(K_param_array))]


### Set up files to read:
file_names = []
for l in range(len(K_param_array)):
    file_names.append(f"Critical_Time_Data/Critical_Times_N400_K{fmt2(K_param_array[l])}.hdf5")


### Extract critical time data from each file
for k in range(len(file_names)):
    Output = h5py.File('../HDF_Files/'+file_names[k], 'r')

    # plt.plot(np.log(eps_param_array),Output['Critical_Times'][1][:],'x-',label=f'K={K_param_array[k]}')

    for i in range(5):
        t_crit_array[k].append(Output['Critical_Times'][i][:])
    for i in range(np.shape(eps_param_array)[0]):
        H1_norms[k].append(Output[f'Hs_norms/H1/Hs_eps{fmt(eps_param_array[i])}'])
        H2_norms[k].append(Output[f'Hs_norms/H2/Hs_eps{fmt(eps_param_array[i])}'])
        H3_norms[k].append(Output[f'Hs_norms/H3/Hs_eps{fmt(eps_param_array[i])}'])
        H4_norms[k].append(Output[f'Hs_norms/H4/Hs_eps{fmt(eps_param_array[i])}'])
        H5_norms[k].append(Output[f'Hs_norms/H5/Hs_eps{fmt(eps_param_array[i])}'])
        t_array[k].append(Output[f'Time_Arrays/t_eps{fmt(eps_param_array[i])}'])


    max_dt_norm = np.argmax(Dx(H3_norms[k][0][:],0.25))

    # plt.plot(t_array[k][0][:max_dt_norm+20],H3_norms[k][0][:max_dt_norm+20]/H3_norms[k][0][0],label=f'$K =$ {K_param_array[k]}',color = plt.cm.viridis(K_param_array[k]))
    plt.plot(t_array[k][0][:],H2_norms[k][0][:]/H2_norms[k][0][0],label=f'$K =$ {K_param_array[k]}')#,color = plt.cm.viridis(K_param_array[k]))


plt.yscale('log')
# # plt.plot(np.log(eps_param_array),t_dt_crit,'x-',label='t_dt_crit')
plt.xlabel('$t$')
plt.ylabel(r'$\frac{\|\zeta\|_{\bar{H}^{3}}(t)}{\|\zeta\|_{\bar{H}^{3}}(0)}$')
# plt.ylabel(r'$\partial_{t}\|\zeta\|_{\bar{H}^{3}}(t)$')
# plt.title(f'K = {K_param_array[K_idx]}')
plt.legend()
plt.show()