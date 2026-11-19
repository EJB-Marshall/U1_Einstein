import subprocess
import numpy as np
import argparse
import sys
from matplotlib import pyplot as plt



#######################################
#Parser Settings
#######################################

# Initialise parser
parser = argparse.ArgumentParser(description=\
"""This program is used to initialise parameters and run simulations. """)

# Parse files
parser.add_argument('-N', type=int,help=\
"""The number of grid points.""")
parser.add_argument('-f','-file', help=\
"""The name of the hdf file to be produced.""")
parser.add_argument('-K', type=float,help=\
"""The sound speed parameter of the fluid.""")
parser.add_argument('-n_param', type=float, default = 1.0, help=\
"""The value of the polytropic index.""")
args = parser.parse_args()


#Check Inputs
if args.N is None:
    print("Error: argument -N is required.")
    sys.exit(1)
if args.f is None:
    print("Error: argument -f is required.")
    sys.exit(1)
if args.K is None:
    print("Error: argument -K is required.")
    sys.exit(1)
if args.n_param is None:
    print("Error: argument -n_param is required.")
    sys.exit(1)

### Define Grid/Simulation/Aux Parameters

nml_1 = "&Grid_Params"
Nx = args.N
Ny = args.N
Ngz = 3


nml_2 = "&Sim_Params"
t0 = 0.0
tend = 15.0
filename = args.f

nml_3 = "&Aux_Params"
aux1 = args.K
aux2 = args.n_param
aux3 = 0.0


###---------------------- Generate Gaussian Random Field Density Perturbation -------------
# Set grid domain
# interval_x = (0,2*np.pi) 
# interval_y = (0,2*np.pi)

# dx = (interval_x[1]-interval_x[0])/Nx
# dy = (interval_y[1]-interval_y[0])/Ny
# spatial_steps = np.array([dx,dy])

# # Create cell arrays
# x_start = interval_x[0] + (0.5 - Ngz)*dx
# x_end = interval_x[1] + (Ngz - 0.5)*dx

# y_start = interval_y[0] + (0.5 - Ngz)*dy
# y_end = interval_y[1] + (Ngz - 0.5)*dy

# coordinates_x = np.linspace(x_start, x_end, Nx + 2*Ngz)
# coordinates_y = np.linspace(y_start, y_end, Ny + 2*Ngz)

# # NB: These meshes include the ghost points
# x_cell_mesh, y_cell_mesh = np.meshgrid(coordinates_x,coordinates_y,indexing='ij')


# # Compute frequency - Assumes Square Output!
# freq = np.fft.fftfreq(Nx,dx)

# # Compute wavenumbers (2\pi*frequency) (For a 2\pi periodic domain, these are just integers...)
# k = 2*np.pi*freq

# k_x_mesh,k_y_mesh = np.meshgrid(k,k,indexing='xy')
# k_mag = k_x_mesh**2 + k_y_mesh**2 # := |k|^{2}

# ### Create Gaussian Noise
# np.random.seed(1)
# gauss_noise = np.random.normal(size=k_mag.shape) + 1j*np.random.normal(size=k_mag.shape)

# ### Multiply power spectrum by gaussian noise in frequency space
# ns = -5.0
# k_mag[0,0]=1
# delta_tilde = k_mag**(ns/4)*gauss_noise
# delta_tilde[0,0] = 0.0

# ### Inverse Fourier Transform
# delta_phys = np.fft.ifft2(delta_tilde).real
# delta_phys -= np.mean(delta_phys) # Zero mean
# delta_phys /= np.std(delta_phys) # Unit standard deviation


# ### Log Normal Density
# rho = 1.0*np.exp(0.05*delta_phys)
# rho = np.asfortranarray(rho)
# print(np.shape(rho))
# print(np.max(rho))
# print(np.min(rho))
# print(" ")

# plt.contourf(rho,levels=200)
# plt.colorbar()
# plt.show()

# ### Save initial density to file:
# rho.tofile("rho_init.bin")

#--------------------------- Create Namelist for Parameters -----------------------------------


### Create namelist file
f = open("params.nml","w")

f.write(nml_1+"\n")
f.write("Nx = " + str(Nx) + "\n")
f.write("Ny = " + str(Ny) + "\n")
f.write("Ngz = " + str(Ngz) + "\n")
f.write("/\n")
f.write("\n")
f.write(nml_2+"\n")
f.write(f"t0 = {t0:.15e}\n")
f.write(f"tend = {tend:.15e}\n")
f.write("filename = '" + str(filename) + "'" + "\n")
f.write("/\n")
f.write(nml_3+"\n")
f.write(f"aux1 = {aux1:.15e}\n")
f.write(f"aux2 = {aux2:.15e}\n")
f.write(f"aux3 = {aux3:.15e}\n")
f.write("/\n")
f.close() # Need to close namelist file before running Fortran!


### Run our Fortran script
subprocess.run("./main")
