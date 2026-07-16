import subprocess
import numpy as np
import argparse
import sys
from matplotlib import pyplot as plt



# eps Paramater array
eps_param_array = np.logspace(-5.0,-2.0,32)
# eps_param_array = np.array([0.05])
eps_param_array = eps_param_array[:8]


K = 0.40

print(eps_param_array)

print("-"*30)
print("Starting parameter search!")
print("-"*30)

def fmt(x):
    """Format a float for use in a filename, e.g. 1.5 -> 1p5"""
    return f"{x:.3e}".replace(".", "p")


### Define Grid/Simulation/Aux Parameters
for i in range(np.shape(eps_param_array)[0]):


    print("Starting sweep iteration " + str(i))

    nml_1 = "&Grid_Params"
    Nx = 400
    Ny = 400
    Ngz = 3


    nml_2 = "&Sim_Params"
    t0 = 0.0
    tend = 175.0
    filename = f"PSearch_N400_K0p40_Lmbda1_eps{fmt(eps_param_array[i])}.hdf5"

    nml_3 = "&Aux_Params"
    aux1 = K
    aux2 = 1.0
    aux3 = eps_param_array[i]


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
