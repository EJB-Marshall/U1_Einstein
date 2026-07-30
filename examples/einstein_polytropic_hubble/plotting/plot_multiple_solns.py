import numpy as np
from matplotlib import pyplot as plt
import h5py


#--------------------------------------------
# Plotting Commands
#-------------------------------------------
# plt.rcParams.update({"text.usetex": True,
#     "font.family": "serif",
#     "font.serif": "Computer Modern",
#     "savefig.bbox": "tight",
#     "savefig.format": "pdf"})
# plt.rc('font', size=16)


#---------------------------------------------
# Fourier Analysis
#---------------------------------------------

# Compute the H^{s} norm using the Fourier Transform
def Hs_norm(u,Nx,dx,s):

     # Compute frequency - Assumes Square Output!
    freq = np.fft.fftfreq(Nx,dx)

    # Compute wavenumbers (2\pi*frequency)
    k = 2*np.pi*freq

    k_x_mesh,k_y_mesh = np.meshgrid(k,k,indexing='xy')
    k_mag = k_x_mesh**2 + k_y_mesh**2 # := |k|^{2}

    u_norm = np.zeros_like(u[:,0,0])

    for i in range(np.shape(u)[0]):
        u_fft = np.fft.fft2(u[i,:,:]) # In 1D, u_fft[k] gives the value of \hat{u}(k).

        # u_norm[i] = np.sqrt((dx/Nx)**2*np.sum((1+k_mag)**s*np.abs(u_fft)**2)) # This is H^{s} norm in terms of the Fourier transform

        u_norm[i] = np.sqrt((dx/Nx)**2*np.sum((k_mag)**s*np.abs(u_fft)**2)) # This is \bar{H}^{s} (zero average) norm in terms of the Fourier transform

    return u_norm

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



def fmt(x):
    """Format a float for use in a filename, e.g. 1.5 -> 1p5"""
    return f"{x:.3e}".replace(".", "p")


# file_names = ['Test_N100_K0p5_Lmbda1_eps0p05.hdf5','Test_N200_K0p5_Lmbda1_eps0p05.hdf5','Test_N400_K0p5_Lmbda1_eps0p05.hdf5','Test_N800_K0p5_Lmbda1_eps0p05.hdf5']

# file_names = ['Run_N100_K0p40_eps1e-5.hdf5','Run_N200_K0p40_eps1e-5.hdf5','Run_N400_K0p40_eps1e-5.hdf5']
# file_names = ['Run_N100_K0p40_eps1e-5.hdf5','Run_N400_K0p40_eps1e-5.hdf5']

file_names = []
eps_param_array = np.logspace(-5.0,-2.0,32)
# eps_param_array = [1e-5,1e-4,1e-3,1e-2]
for i in range(np.shape(eps_param_array)[0]):
    file_names.append(f"PSearch/PSearch_N400_K0p40_Lmbda1_eps{fmt(eps_param_array[i])}.hdf5")

ranges = [(0,7),(8,15),(16,23),(24,31)]
file_names = [item for start, end in ranges for item in file_names[start:end]]
eps_param_array = np.array([item for start, end in ranges for item in eps_param_array[start:end]])


print(len(file_names))
print(np.shape(eps_param_array))
t_crit = [[],[],[],[],[]] # List of lists, where t_crit[s-1] is the critical time for the H^{s} norm up to H^{5}
Hs_init = [[],[],[],[],[]] # List of lists, where Hs_init[s-1] is the initial value for the H^{s} norm up to H^{5}
Hs_norms = [[] for _ in range(5)]   # Hs_norms[s-1][k] = norm(t) array for sim k
t_arrays  = []                        # t_arrays[k] = time vector for sim k


colours = ['tab:red','tab:green','tab:orange','tab:blue']
for k in range(len(file_names)):
    Output = h5py.File('../HDF_Files/'+file_names[k], 'r')

    # Load solution data
    soln = Output['Patch_1/Solution_Array'][:,:,:,:].transpose(0, 1, 3, 2)

    ### Load auxiliary variables
    aux = Output['Aux'][:]
    K = aux[0]
    lmbda = aux[1]

    ### Load time data and computational coordinates 
    t = Output['Time'][:]
    x_coords = Output['x_coordinates'][:,:].T
    y_coords = Output['y_coordinates'][:,:].T

    Nx = np.shape(x_coords)[0]
    Ny = np.shape(x_coords)[1]


    ### Compute spatial step
    dx = np.abs(x_coords[2,1]-x_coords[1,1])
    dy = np.abs(y_coords[1,2]-y_coords[1,1])

    print(Nx)
    print(f"K = {K}")
    print(f'Lambda = {lmbda}')

    ### Extract Density Variable
    zeta = soln[:,18,:,:]
    nu_norm = np.zeros_like(soln[:,0,:,:])
    nu_norm = soln[:,19,:,:]**2 + soln[:,20,:,:]**2 + soln[:,21,:,:]**2
    rho = np.zeros_like(soln[:,0,:,:])
    T_00 =  np.zeros_like(soln[:,0,:,:])
    density_grad = np.zeros_like(soln[:,0,:,:])
    Gamma2 = np.zeros_like(soln[:,0,:,:])
    T_00 = np.exp(zeta)
    Gamma2 = 1/(1 - nu_norm)
    rho = T_00/(Gamma2*(K+1) - K)
    zeta_tilde = np.log(np.sqrt(Gamma2)*rho**(1/(1+K)))
    # sim_eps = eps_param_array[k]
    # Zeta_Hs = Hs_norm(zeta,Nx,dx,2)
    # # plt.figure(1)
    # plt.plot(t,Zeta_Hs,label=f'$N =$ {Nx}',color=colours[k])
    # plt.yscale('log')
    # # plt.ylabel(r'$\|\zeta\|_{\bar{H}^{3}}$')
    # # plt.xlabel(r'$t$')
    # plt.legend()

    ### Compute H^{s} Norms and Plot
    # gamma = 0.5
    for i in range(1,6):
        Zeta_Hs = Hs_norm(zeta,Nx,dx,i)
        Hs_norms[i-1].append(Zeta_Hs) # Store full norm for zeta
        Hs_init[i-1].append(Zeta_Hs[0]) # Store initial value of norm for computing \delta in norm inflation
        # plt.plot(t,Zeta_Hs,label=f'Nx = {Nx}')
        if np.shape(np.where(Zeta_Hs>Zeta_Hs[0]**(-1))[0])[0] == 0:
            t_crit[i-1].append(0.0)
        else:
            t_crit[i-1].append(t[Zeta_Hs>Zeta_Hs[0]**(-1)][0])
    
    t_arrays.append(t)

    # ----------- Plot Norms -----------------
    # zeta_H1 = Hs_norm(zeta,Nx,dx,1)
    # zeta_H2 = Hs_norm(zeta,Nx,dx,2)
    # zeta_H3 = Hs_norm(zeta,Nx,dx,3)
    # zeta_H4 = Hs_norm(zeta,Nx,dx,4)
    # zeta_H5 = Hs_norm(zeta,Nx,dx,5)

    # plt.plot(t,zeta_H1,label=f'H1, N={Nx}')
    # plt.plot(t,0*t + np.min(zeta_H1[0])**(-1),label='H1 eps**-1')
    # plt.plot(t,zeta_H2/zeta_H2[0],label=f'H2, N={Nx}')
    # plt.plot(t,0*t + np.min(zeta_H2[0])**(-1),label='H2 eps**-1')
    # plt.plot(t,zeta_H3,label=f'H3, eps = {eps_param_array[k]}')
    # plt.plot(t,0*t + np.min(zeta_H3[0])**(-1),label='H3 eps**-1')
    # plt.plot(t,zeta_H4,label=f'H4, N={Nx}')
    # # plt.plot(t,0*t + np.min(zeta_H4[0])**(-1),label='H4 eps**-1')
    # plt.plot(t,zeta_H5,label=f'H5, N={Nx}')
    # plt.plot(t,0*t + np.min(zeta_H5[0])**(-1),label='H5 eps**-1')
    # plt.plot(t,zeta_H7/zeta_H7[0],label='H7')
    # plt.yscale('log')
    # plt.legend()
    # plt.title(f'N={Nx},K={K}')
# plt.show()

    ### Compute Power Spectrum for 2D Fourier Transform
    # power_spec = compute_power_spectrum(zeta,Nx,dx)
    # k_grid = np.arange(np.shape(power_spec)[1])
    # plt.figure(2)
    # plt.figure(1)
    # plt.loglog(k_grid[1:],power_spec[0,1:],label=f'$N =$ {Nx}')
    # plt.ylabel(r'$P(\tilde{k})$')
    # plt.xlabel(r'$\tilde{k}$')  
    # plt.legend()
    # plt.figure(2)
    # plt.loglog(k_grid[1:],power_spec[75,1:],label=f'$N =$ {Nx}')
    # plt.ylabel(r'$P(\tilde{k})$')
    # plt.xlabel(r'$\tilde{k}$')  
    # plt.legend()
    # plt.figure(3)
    # plt.loglog(k_grid[1:],power_spec[100,1:],label=f'$N =$ {Nx}')
    # plt.ylabel(r'$P(\tilde{k})$')
    # plt.xlabel(r'$\tilde{k}$')  
    # plt.legend()
    # plt.figure(4)
    # plt.loglog(k_grid[1:],power_spec[-1,1:],label=f'$N =$ {Nx}')
    # plt.ylabel(r'$P(\tilde{k})$')
    # plt.xlabel(r'$\tilde{k}$')  
    # plt.yscale('log')
    # plt.legend()
    # total_power = np.sum(power_spec,axis=1)
    # Sigma = np.zeros_like(power_spec)
    # for i in range(np.shape(t)[0]):
    #     for l in range(np.shape(power_spec)[1]):
    #         Sigma[i,l] = np.sum(power_spec[i,:l+1])/total_power[i]

    # plt.plot(t,Sigma[:,1],label=f'K=1, N={Nx}')

# eps_param_array[x for start, end in ranges for x in eps_param_array[start:end]]


# plt.plot(np.log(eps_param_array),t_crit[0],'x-',label = r"$\bar{H}_{1}$")
# plt.plot(np.log(eps_param_array),t_crit[1],'x-',label = r"$\bar{H}_{2}$")
# plt.plot(np.log(eps_param_array),t_crit[2],'x-',label = r"$\bar{H}_{3}$")
# plt.plot(np.log(eps_param_array),t_crit[3],'x-',label = r"$\bar{H}_{4}$")
# plt.plot(np.log(eps_param_array),t_crit[4],'x-',label = r"$\bar{H}_{5}$")
# plt.legend()
# plt.ylabel(r'$t_{\mathrm{crit}}$')
# plt.xlabel(r'$\log_{10}(\epsilon)$')
# plt.title(f"t_crit vs eps, N = {Nx}, K = {K}, Lambda = {lmbda}")
# # plt.yscale('log')
# # plt.title(f"t={t[-1]}")
# print(t[-1])
# plt.show()



def fmt2(x):
    """Format a float for use in a filename, e.g. 1.5 -> 1p5"""
    return f"{x:.2f}".replace(".", "p")

### Save Critical Times etc. to new HDF File
output_path = f"../HDF_Files/Critical_Time_Data/Critical_Times_N{Nx}_K{fmt2(K)}.hdf5"

with h5py.File(output_path, 'w') as h5f:

    # ── Scalar parameters (fixed across the eps sweep) ──────────────────────
    params = h5f.create_group('Parameters')
    params.attrs['N']      = Nx
    params.attrs['K']      = K
    params.attrs['Lambda'] = lmbda
    params.create_dataset('eps_array', data=eps_param_array)

    # ── Summary statistics: shape (5, num_sims) ──────────────────────────────
    # Rows 0–4 correspond to H^1 – H^5.
    h5f.create_dataset('Critical_Times',
                       data=np.array(t_crit),    # (5, num_sims)
                       compression='gzip')
    h5f.create_dataset('Hs_init',
                       data=np.array(Hs_init),   # (5, num_sims)
                       compression='gzip')

    # ── Full norm time series ────────────────────────────────────────────────
    # Stored as one dataset per (s, sim) because different eps values may
    # produce runs of different lengths.  Layout: Hs_norms/H{s}/sim_{k:03d}
    norms_grp = h5f.create_group('Hs_norms')
    for s_idx in range(5):
        s_grp = norms_grp.create_group(f'H{s_idx + 1}')
        for k, arr in enumerate(Hs_norms[s_idx]):
            s_grp.create_dataset(f'Hs_eps{fmt(eps_param_array[k])}', data=arr, compression='gzip')

    # ── Time vectors (one per sim, may differ in length) ────────────────────
    t_grp = h5f.create_group('Time_Arrays')
    for k, t_vec in enumerate(t_arrays):
        t_grp.create_dataset(f't_eps{fmt(eps_param_array[k])}', data=t_vec, compression='gzip')

print(f"Saved to {output_path}")