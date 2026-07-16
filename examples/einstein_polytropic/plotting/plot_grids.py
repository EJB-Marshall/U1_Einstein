import numpy as np
from matplotlib import pyplot as plt


Nx = 10
Ny = 10

Nx_fine = 20
Ny_fine = 20

x_min = 0
x_max = 1
y_min = 0
y_max = 1

dx = (x_max-x_min)/Nx
dy = (x_max-x_min)/Ny

dx_fine = (x_max-x_min)/Nx_fine
dy_fine = (x_max-x_min)/Ny_fine


### Create Coarse Grid
Ngz = 0
x_start = x_min + (0.5 - Ngz)*dx
x_end = x_max + (Ngz - 0.5)*dx

y_start = y_min + (0.5 - Ngz)*dy
y_end = y_max + (Ngz - 0.5)*dy

coordinates_x = np.linspace(x_start, x_end, Nx + 2*Ngz)
coordinates_y = np.linspace(y_start, y_end, Ny + 2*Ngz)

x_cell_mesh, y_cell_mesh = np.meshgrid(coordinates_x,coordinates_y,indexing='ij')

### Create fine Grid
Ngz = 0
x_start = x_min + (0.5 - Ngz)*dx_fine
x_end = x_max + (Ngz - 0.5)*dx_fine

y_start = y_min + (0.5 - Ngz)*dy_fine
y_end = y_max + (Ngz - 0.5)*dy_fine

coordinates_x = np.linspace(x_start, x_end, Nx_fine + 2*Ngz)
coordinates_y = np.linspace(y_start, y_end, Ny_fine + 2*Ngz)

x_cell_mesh_fine, y_cell_mesh_fine = np.meshgrid(coordinates_x,coordinates_y,indexing='ij')


### Plot Grids

# My standard plotting parameters for papers
plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)

# Fine Grid
plt.plot(x_cell_mesh_fine[7:11,7:11],y_cell_mesh_fine[7:11,7:11],'.',color='tab:red',alpha=0.8)
plt.plot(x_cell_mesh_fine[7:12,7:12]-dx_fine/2,y_cell_mesh_fine[7:12,7:12]-dx_fine/2,color='grey',alpha=0.8)
plt.plot(y_cell_mesh_fine[7:12,7:12]-dx_fine/2,x_cell_mesh_fine[7:12,7:12]-dx_fine/2,color='grey',alpha=0.8)

# Coarse Grid
plt.plot(x_cell_mesh[3:6,3:6],y_cell_mesh[3:6,3:6],'.',color='black',alpha=0.8)
plt.plot(x_cell_mesh[4,4],y_cell_mesh[4,4],'.',color='tab:green',markersize=10)
plt.plot(x_cell_mesh[3:7,3:7]-dx/2,y_cell_mesh[3:7,3:7]-dx/2,color='black',alpha=0.8)
plt.plot(y_cell_mesh[3:7,3:7]-dx/2,x_cell_mesh[3:7,3:7]-dx/2,color='black',alpha=0.8)




plt.axis('off')
plt.show()
