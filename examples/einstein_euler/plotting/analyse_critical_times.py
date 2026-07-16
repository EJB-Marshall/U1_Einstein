import numpy as np
from matplotlib import pyplot as plt
import h5py
from scipy.optimize import curve_fit
from scipy.signal import find_peaks
from scipy.stats import f as f_dist, chi2
from scipy.stats import linregress


#--------------------------------------------
# Plotting Commands
#-------------------------------------------
# plt.rcParams.update({"text.usetex": True,
#     "font.family": "serif",
#     "font.serif": "Computer Modern",
#     "savefig.bbox": "tight",
#     "savefig.format": "pdf"})
# plt.rc('font', size=16)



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
# Load Files
#-------------------------------------------

eps_param_array = np.logspace(-5.0,-2.0,32)
# ranges = [(0,7),(8,15),(16,23),(24,31)]
# ranges = [(0,4),(8,12),(16,20),(24,28)]
# eps_param_array = np.array([item for start, end in ranges for item in eps_param_array[start:end]])
# print(eps_param_array)
K_param_array = [0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95]
# K_param_array = [0.40]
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

    # print(Output[f'Parameters/eps_array'][:])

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


    # plt.plot(t_array[k][0][:],H3_norms[k][0][:]/H3_norms[k][0][0],label=f'$K =$ {K_param_array[k]}')
    # plt.plot(t_array[k][5][:],0*t_array[k][5][:] + H1_norms[k][5][0]**(-2))#,label=f'$K =$ {K_param_array[k]}')

    


t_array = np.array(t_array)
t_crit_array = np.array(t_crit_array)
Hs_norms = np.array([H1_norms,H2_norms,H3_norms,H4_norms,H5_norms]).transpose(1,0,2,3)

print(t_array.shape)
print(t_crit_array.shape)
print(Hs_norms.shape)
print(t_crit_array)


# Compute critical times for different threshold conditions:
gamma = 1.0
t_crit_gamma_array = [[] for _ in range(len(K_param_array))] 
# t_crit_gamma_array= np.zeros_like(t_crit_array)
t_crit_gamma_array= np.zeros((np.shape(K_param_array)[0],5,np.shape(eps_param_array)[0]))
for k in range(len(K_param_array)):
    for i in range(1,6):
        for j in range(np.shape(eps_param_array)[0]):
            # Hs_norms[i-1].append(Zeta_Hs) # Store full norm for zeta
            # Hs_init[i-1].append(Zeta_Hs[0]) # Store initial value of norm for computing \delta in norm inflation
            # plt.plot(t,Zeta_Hs,label=f'Nx = {Nx}')
            if np.shape(np.where(Hs_norms[k,i-1,j,:]>Hs_norms[k,i-1,j,0]**(-gamma))[0])[0] == 0:
                t_crit_gamma_array[k,i-1,j] = 0.0
            else:
                t_crit_gamma_array[k,i-1,j] = t_array[k,j,Hs_norms[k,i-1,j,:]>Hs_norms[k,i-1,j,0]**(-gamma)][0]

            # if np.shape(np.where(Hs_norms[k,i-1,j,:]>1e3*Hs_norms[k,i-1,j,0])[0])[0] == 0:
            #     t_crit_gamma_array[k,i-1,j] = 0.0
            # else:
            #     t_crit_gamma_array[k,i-1,j] = t_array[k,j,Hs_norms[k,i-1,j,:]>1e3*Hs_norms[k,i-1,j,0]][0]

t_crit_array = t_crit_gamma_array



# print(np.shape(t_crit_gamma_array))


# s = 3
# # K_idx = 0
# t_dt_crit = [[] for _ in range(len(K_param_array))]
# for l in range(len(K_param_array)):
#     t_accumulate = np.zeros_like(eps_param_array)
#     plt.plot(t_array[l,i,:],Hs_norms[l, s-1,0,:],label=f'K = {fmt2(K_param_array[l])}')
    # for i in range(0, 32):
        # plt.plot(t_array[l,i,:],Hs_norms[l, s-1,i,:],label=f'eps = {fmt(eps_param_array[i])}')
    #     plt.plot(t_array[K_idx,i,:][peaks],Dx(Hs_norms[K_idx, s-1,i,:],0.25)[peaks],'x',label=f'peak, eps = {fmt(eps_param_array[i])}')
    #     plt.plot(t_array[K_idx,i,:],0*t_array[K_idx,i,:]+Hs_norms[K_idx,s-1,i,0]**(-1))
    #     max_val = np.max(Dx(np.log(Hs_norms[l, s-1,i,:]),0.25))
    #     t_accumulate[i] = t_array[l,i,peaks[-1]]
    #     t_accumulate[i] = t_array[l,i,np.argmax(Dx(np.log(Hs_norms[l, s-1,i,:]),0.25))]
    # plt.plot(eps_param_array,t_accumulate,'x-',label=f'K = {K_param_array[l]}, t_dt_crit')


# K_idx = 0
# s = 3
# for i in range(0, 32,7):
#         plt.plot(t_array[K_idx,i,:],Dx(np.log(Hs_norms[l, s-1,i,:]),0.25),label=f'$\\epsilon = {sci_latex(eps_param_array[i],3)}$')
#         # plt.plot(t_array[K_idx,i,:],0*t_array[K_idx,i,:] + Hs_norms[l, s-1,i,0]**(-1),label=f'eps = {eps_param_array[i]}')
#         # peaks, _ = find_peaks(Dx(np.log(Hs_norms[l, s-1,i,:]),0.25), prominence=1e-2)
#         # plt.plot(t_array[K_idx,i,:],np.exp(t_array[K_idx,i,:]))



# # # # for i in range(5):
# # # #     plt.plot(np.log(eps_param_array),t_crit_array[i],'x-',label=f'H{i+1}')

# plt.yscale('log')
# # # plt.plot(np.log(eps_param_array),t_dt_crit,'x-',label='t_dt_crit')
# plt.xlabel('t')
# plt.ylabel(r'$\frac{\|\zeta\|_{\bar{H}^{3}}(t)}{\|\zeta\|_{\bar{H}^{3}}(0)}$')
# # plt.ylabel(r'$\partial_{t}\|\zeta\|_{\bar{H}^{3}}(t)$')
# # plt.title(f'K = {K_param_array[K_idx]}')
# plt.legend()
# plt.show()

########################################################################################################################################################################
#-------------------------------- Fitting Routines for Supercritical and Subcritical Models ----------------------------------------------------------------------------
########################################################################################################################################################################

def model(eps, eps_star, a, b):
    return a * np.log(eps-eps_star) + b

def model_zero_eps_star(eps, a, b):
    return a * np.log(eps) + b

def find_mask(t_crit_array,norms,t_array,s):
    """ Find critical values of t which are obtained before 
        the time derivative of the norm has peaked.
        This should (possibly conservatively) remove t_{crit} which are obtained
        while the norm is plateuaing due to limited resolution."""
    mask = []
    for i in range(np.shape(t_crit_array[s-1,:])[0]):
        if t_crit_array[s-1,i] == 0.0:
            mask.append(False)
            continue
        # mask.append(True)

        norm_grad = Dx(norms[s-1,i,:],0.25) # We exclusively output data at intervals of 0.25 for these simulatioms, so dt = 0.25


        peaks_dt_norm, properties = find_peaks(norm_grad, prominence=1e2) # Find the index where the time derivative peaks

        if len(peaks_dt_norm) == 0:
            peaks_dt_norm = np.argmax(norm_grad)
            t_dtnorm_max = np.max(t_array[i,peaks_dt_norm])
        else: 
            t_dtnorm_max = np.max(t_array[i,peaks_dt_norm])

        # # peak_max_dt_norm = np.argmax(norm_grad)
        # # t_dtnorm_max = np.max(t_array[i,peaks_dt_norm])

        # # plt.plot(t_array[i,:],norm_grad)
        # # plt.plot(t_array[i,peaks_dt_norm],norm_grad[peaks_dt_norm],'o')
        # # plt.plot(t_array[i,peak_max_dt_norm ],np.max(norm_grad),'x')
        # # plt.show()

        
        # # Only accept t_crits with t_crit <= t_dtnorm_max
        if t_crit_array[s-1,i] <= t_dtnorm_max:
            mask.append(True)
        else:
            mask.append(False)
        
    return mask


### Fit to the Supercritical Model, t^{*}_{s} = -a*log(\eps) + b
def fit_g_super(eps_array,t_crit_array):

    # We fit the data to a linear function of log(eps), using least sum of squares
    # linear regression.
    x = np.log(eps_array)

    a_fit, b_fit, _, _, _ = linregress(x,t_crit_array)

    # Compute the residual
    residual = t_crit_array - (a_fit*x + b_fit)

    # Compute the residual sum of squares
    RSS = np.sum(residual**2)

    return RSS, a_fit, b_fit


### Fit to the Subcritical Model, t^{*}_{s} = -a*log(\eps - eps^{*}) + b
def fit_g_sub(eps_array,t_crit_array):

    # We generate an array of eps^{*} values (including zero!) and then use linear regression on each value.
    # The final fit is the one which minimises the RSS
    eps_star_array = np.logspace(-15,np.log10(np.min(eps_array)*0.99),500)
    eps_star_array = np.concatenate(([0.0],eps_star_array)) 

    RSS_min = np.inf
    eps_star_fit_optimal = 0.0
    a_fit_optimal = 0.0
    b_fit_optimal = 0.0

    for i in range(np.shape(eps_star_array)[0]):
        x = np.log(eps_array - eps_star_array[i])
        a_fit, b_fit, _, _, _ = linregress(x,t_crit_array)

        # Compute the residual
        residual = t_crit_array - (a_fit*x + b_fit)

        # Compute the residual sum of squares
        RSS = np.sum(residual**2)

        # Update optimal parameters if RSS is smaller than previous best
        if RSS < RSS_min:
            RSS_min = RSS
            eps_star_fit_optimal = eps_star_array[i]
            a_fit_optimal = a_fit
            b_fit_optimal = b_fit

    return RSS_min, eps_star_fit_optimal, a_fit_optimal, b_fit_optimal
########################################################################################################################################################################
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------
########################################################################################################################################################################

s = 2
# lim = 0
colours = ['tab:blue','tab:orange','tab:green','tab:red','tab:purple','tab:brown','tab:pink','tab:gray','tab:olive','tab:cyan']
for i in range(np.shape(K_param_array)[0]):
    mask = find_mask(t_crit_array[i,:,:],Hs_norms[i,:,:,:],t_array[i,:,:],s)

    mask2 = t_crit_array[i,s-1,:]>0.0 # This mask uses *all* simulations for which a t_crit value was obtained


    #------------- Fitting with eps^{*} ----------------#
    # Initial guess for parameters
    n0 = [min(eps_param_array)-1e-5, -5, 20]

    # popt, pcov = curve_fit(model, eps_param_array[mask], t_crit_array[i,s-1,mask], p0=n0, 
    #                         bounds=([0.0, -np.inf, -np.inf], 
    #                                 [np.inf,  np.inf,       np.inf]))
    # eps_star_fit, a_fit, b_fit = popt
    # eps_star_err = np.sqrt(pcov[0, 0]) 
    # print(f"eps_star = {eps_star_fit} ± {eps_star_err}")
    # print(eps_star_fit,a_fit,b_fit)
    print(np.shape(mask))
    print(np.shape(eps_param_array))
    print(np.shape(t_crit_array))
    RSS_min, eps_star_fit, a_fit, b_fit = fit_g_sub(eps_param_array[mask],t_crit_array[i,s-1,mask])

    print(eps_star_fit,a_fit,b_fit)
    # print("With eps_star")
    # print(np.diag(pcov))
    # print(np.linalg.cond(pcov))
    # print(" ")

    msize = 3.5
    plt.figure(1)
    lob_eps = np.logspace(np.log10(eps_star_fit+1e-12),1e-1,1000)
    b_sign = "-" if b_fit < 0 else "+"
    # plt.plot(np.log(lob_eps-eps_star_fit)[:], a_fit*np.log(lob_eps-eps_star_fit)[:]+b_fit,label=f'K={K_param_array[i]}: {a_fit:.2f}$\\cdot \\log(\\epsilon-{sci_latex(eps_star_fit,3)})$ {b_sign} {np.abs(b_fit):.2f}',alpha=0.5,color = colours[i])
    plt.plot(np.log(lob_eps-eps_star_fit)[:], a_fit*np.log(lob_eps-eps_star_fit)[:]+b_fit,label=f'K={K_param_array[i]}: {a_fit:.2f}$\\cdot \\log(\\epsilon-{eps_star_fit:.3e})$ {b_sign} {np.abs(b_fit):.2f}',alpha=0.5,color = colours[i])
    plt.plot(np.log(eps_param_array-eps_star_fit)[mask], t_crit_array[i,s-1,mask],'o', color = colours[i],alpha=0.95,markersize=msize, linestyle = 'None')#,label='Critical time')
    # plt.plot(np.log(eps_param_array)[mask], t_crit_array[i,s-1,mask],'o', color = colours[i],alpha=0.95,markersize=msize, linestyle = 'None')
    # plt.plot(np.log(eps_param_array)[mask], t_crit_array[i,s,mask],'o', color = colours[i+1],alpha=0.95,markersize=msize, linestyle = 'None')
    # plt.plot(np.log(eps_param_array-eps_star_fit)[mask], t_crit_array[s-1][mask],'x', color = 'tab:green',alpha=0.9,markersize=msize, linestyle = 'None')#,label='Critical time')
    # plt.plot(np.log(eps_param_array-eps_star_fit)[mask][:lim], t_crit_array[s-1][mask][:lim],'x', color = 'tab:red',alpha=0.9,markersize=msize, linestyle = 'None')#,label='Critical time')
    plt.ylabel(r'$t^{*}_{2}$')
    plt.legend()
    plt.xlim([-11,-4])
    # plt.ylim([10,45])


    #------------- Fitting with eps^{*}=0 ----------------#
    # Initial guess for parameters
    n0 = [-5, 20]

    # popt, pcov = curve_fit(model_zero_eps_star, eps_param_array[mask], t_crit_array[i,s-1,mask], p0=n0, 
    #                         bounds=([-np.inf, -np.inf], 
    #                                 [np.inf, np.inf]),method='dogbox')
    # a_fit, b_fit = popt

    RSS, a_fit, b_fit = fit_g_super(eps_param_array[mask],t_crit_array[i,s-1,mask])

    # print(a_fit,b_fit)
    # print("Without eps_star")
    # print(np.diag(pcov))
    # print(np.linalg.cond(pcov))
    # print(" ")

    msize = 3.5
    plt.figure(2)
    lob_eps = np.logspace(np.log10(1e-12),1e-1,1000)
    b_sign = "-" if b_fit < 0 else "+"
    plt.plot(np.log(lob_eps)[:], a_fit*np.log(lob_eps)[:]+b_fit,label=f'K={K_param_array[i]}: {a_fit:.2f}$\\cdot \\log(\\epsilon)$ {b_sign} {np.abs(b_fit):.2f}',alpha=0.5,color = colours[i])
    # plt.plot(np.log(lob_eps)[:], a_fit*np.log(lob_eps)[:]+b_fit,label=f'K={K_param_array[i]}: {a_fit:.2f}$\\cdot \\log(\\epsilon)$ {b_sign} {np.abs(b_fit):.2f}',alpha=0.5)
    plt.plot(np.log(eps_param_array)[mask], t_crit_array[i,s-1,mask],'o', color = colours[i],alpha=0.95,markersize=msize, linestyle = 'None')#,label='Critical time')
    # plt.plot(np.log(eps_param_array)[mask], t_crit_array[s-1][mask],'x', color = 'tab:green',alpha=0.9,markersize=msize, linestyle = 'None')#,label='Critical time')
    # plt.plot(np.log(eps_param_array)[mask][:lim], t_crit_array[s-1][mask][:lim],'x', color = 'tab:red',alpha=0.9,markersize=msize, linestyle = 'None')#,label='Critical time')
    plt.ylabel(r'$t^{*}_{2}$')
    plt.legend()
    plt.xlim([-11,-4])
    # plt.ylim([4,50])

plt.xlabel(r'$\log(\epsilon-\epsilon^{*})$')
# plt.ylabel(r'$t^{*}_{2}$')
# plt.legend()
# plt.xlim([-12,-4])
# plt.ylim([5,40])
plt.show()



#---------------------------------------------------------------------------------
# Assess t^{*}_{s} using LRT and AIC 
# See Burnham-Anderson, "Model Selection and Multimodel Inference", 2002
# Sections 2.2 - 2.6 cover AIC, 6.9.3 compares AIC and LRT
# Page 12 shows the computation of the likelihood function 
# from the residual sum of squares (RSS)
#---------------------------------------------------------------------------------

### Compute the LRT and AIC for the subcritical and supercritical models
def compute_stats(eps_array,t_crit_array):

    """Inputs are eps_array, t_crit_array with plateau mask already applied"""

    ### Compute fits for each model
    RSS_super, a_fit_super, b_fit_super = fit_g_super(eps_array,t_crit_array)

    RSS_sub, eps_star_sub, a_fit_sub, b_fit_sub,  = fit_g_sub(eps_array,t_crit_array)


    # RSS_sub = np.min((RSS_sub,RSS_super))

    ### Compute AIC = n*Log(RSS/n) + 2*k, where k is the number of parameters
    n = np.shape(eps_array)[0] # Number of data points
    AIC_super = n*np.log(RSS_super/n) + 2*2 
    AIC_sub = n*np.log(RSS_sub/n) + 2*3

    ### Since the sample size is small, we compute AIC_{c} (see Section 2.4 of Burnham-Anderson)
    AIC_c_super = AIC_super + (2*2*(2+1))/(n-2-1)
    AIC_c_sub = AIC_sub + (2*3*(3+1))/(n-3-1)

    ### Compute AIC difference \Delta AIC_{i} = AIC_{i} - AIC_{min} (see Section 2.6 of Burnham-Anderson)
    AIC_diff = AIC_c_sub - np.min((AIC_c_sub,AIC_c_super))

    ### Compute LRT w/ 1 degree of freedom 
    LRT = n*np.log(RSS_super/RSS_sub)

    ### Compute the p-value (Multiply by 0.5, since eps^{*} >= 0)
    p_val = 0.5*chi2.sf(LRT,df=1)



    return {
        'n':           n,
        'LRT':      LRT,
        'p_value':     p_val,
        'AIC_diff':   AIC_diff,
        'eps_star':    eps_star_sub,
    }


### Compute model statistics for all K and 2<=s<=5:
for s in range(2,6):

    print("-"*70)
    print(f"s = {s} Statistics")
    print("-"*70)

    results = []
    print(f"{'K':>6} {'n':>4} {'LRT':>7} {'p_value':>8} {'ΔAIC':>7} {'eps*':>10}")
    print("-" * 70)
    for i in range(np.shape(K_param_array)[0]):

        # print(t_crit_gamma_array)
        mask = find_mask(t_crit_array[i,:,:],Hs_norms[i,:,:,:],t_array[i,:,:],s)
        eps_vals = eps_param_array[mask]
        t_crit_vals = t_crit_array[i,s-1,mask]

        

        stats = compute_stats(eps_vals,t_crit_vals)


        print(f"{K_param_array[i]:>6.2f} {stats['n']:>4d} {stats['LRT']:>7.2f} "
            f"{stats['p_value']:>8.4e} {stats['AIC_diff']:>7.2f} {stats['eps_star']:>10.2e}")

