import subprocess
import numpy as np
import argparse
import sys
from matplotlib import pyplot as plt



# eps Paramater array
K_param_array = np.array([0.05,0.1,0.3,0.4,0.5,0.6,0.7,0.8,0.9])
K_param_array = K_param_array[6:]
# n_param_array = np.array([1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0])
# n_param_array = n_param_array[6:]


# Fix value of K
# K = 0.2

# Fix the value of n
n = 5

print(K_param_array)

print("-"*30)
print("Starting parameter search!")
print("-"*30)

def fmt(x):
    """Format a float for use in a filename, e.g. 1.5 -> 1p5"""
    return f"{x:.2f}".replace(".", "p")


### Define Grid/Simulation/Aux Parameters
for i in range(np.shape(K_param_array)[0]):


    print("Starting sweep iteration " + str(i))

    nml_1 = "&Grid_Params"
    Nx = 256
    Ny = 256
    Ngz = 3


    nml_2 = "&Sim_Params"
    t0 = 0.0
    tend = -25.0
    filename = f"Test_N256_K{fmt(K_param_array[i])}_nparam5p000e+00_eps1e-2.hdf5"

    nml_3 = "&Aux_Params"
    aux1 = K_param_array[i]
    aux2 = n
    aux3 = 0.0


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

    print("Sweep iteration " + str(i) + " is complete!")
