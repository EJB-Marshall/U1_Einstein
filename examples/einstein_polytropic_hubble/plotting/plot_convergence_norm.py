import numpy as np
from matplotlib import pyplot as plt
import h5py


### Load HDF File
Output_1 = h5py.File('../HDF_Files/test_N50_K0p2_sigma0p9.hdf5', 'r')
t = Output_1['Time'][:]

l2_norms = np.fromfile("norms.bin", dtype=np.float64).reshape(3, len(t), 2, order='F')


# Plotting Parameters
plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)



# Plot L2 error norms over time
plt.figure(1)
plt.plot(t,np.log2(l2_norms[0,:,0]), label='N=200')
plt.plot(t,np.log2(l2_norms[1,:,0]), label='N=100')
plt.plot(t,np.log2(l2_norms[2,:,0]), label='N=50')
plt.xlabel(r'$t$')
plt.ylabel(r'$\log_{2}(\|\Delta\|_{2})$')
plt.legend()
# plt.show()

# Compute the error ratio
plt.figure(2)
plt.plot(t, np.log2(np.abs(l2_norms[1,:,0]/l2_norms[0,:,0])))
plt.axhline(y=2, color='k', linestyle='--')
plt.xlabel(r'$t$')
plt.ylabel(r'$\log_{2}(Q)$')
plt.ylim([0,4])
# plt.legend()


plt.show()