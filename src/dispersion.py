# Author: Jonathan Cookmeyer, Daniel Told
# Summer 2015

from __future__ import division,absolute_import,print_function,unicode_literals #for Python 2.7

#from pylab import *
from scipy.special import wofz,jn,ive
from scipy.optimize import root

from numpy import tile,linspace,repeat,empty,sqrt,pi
from numpy.linalg import det
#from matplotlib.pyplot import contourf,colorbar,show
#import matplotlib.pyplot as plt
import numpy as np

#Define plasma dispersion function (scaling factor 1j*sqrt(pi) is multiplied separately
#for performance reasons)
def Z(zeta):
    return wofz(zeta)

#Initialize some variables only once
def init(params,outfile_obj):
    global first, first_info, sqrtpi1j, outfile, warned_Bessel
    #make outfile global for this module
    outfile=outfile_obj
    first=True
    first_info=[]

    sqrtpi1j=1j*sqrt(pi)
    warned_Bessel=0.

def _validate(beta, tau, ratio, x, z, gam, eta, nb):
    for name, value in (("beta", beta), ("tau", tau), ("Tpar_Tperp", ratio),
                        ("kperp", x), ("kpar", z), ("gam", gam)):
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")
    if not np.isfinite(eta) or eta < 0:
        raise ValueError("eta must be finite and nonnegative")
    if not isinstance(nb, (int, np.integer)) or nb < 1:
        raise ValueError("nb must be a positive integer")


def wavevector(params):
    if params[0] == 2:
        if not 0 < params[9] < 90:
            raise ValueError("HYDROS requires 0 < theta < 90 degrees")
        angle = params[9] * pi / 180
        return params[10] * np.sin(angle), params[10] * np.cos(angle)
    if params[0] != 1:
        raise ValueError("wavevector_mode must be 1 or 2")
    return params[1], params[2]


def internal_parameters(params, normalization):
    """Return a validated copy and the multiplier from internal to user frequency."""
    if normalization not in (1, 2):
        raise ValueError("normalization must be 1 or 2")
    p = list(params)
    x, z = wavevector(p)
    _validate(*p[3:6], x, z, *p[6:9])
    if normalization == 2:
        return p, 1.
    # rho_parallel / d_i = sqrt(beta_parallel). eta always uses thermal units.
    for index in ((1, 2) if p[0] == 1 else (10,)):
        p[index] *= np.sqrt(p[3])
    return p, wavevector(p)[1]


def init_params(params,silent=False):
    global kperp,kpar,beta,tau,Tpar_Tperp,gam,eta,nb,theta,k,first
    first=True
    wavevector_mode=params[0]
    kperp, kpar = wavevector(params)
    _validate(*params[3:6], kperp, kpar, *params[6:9])
    beta=params[3]
    tau=params[4]
    Tpar_Tperp=params[5]
    gam=params[6] #1 or 5/3
    eta=params[7]
    # discretization parameters
    nb=params[8] #how far to take sum
    theta=params[9]
    k=params[10]
    if wavevector_mode==2:
        if not silent: print('Running with k_par=%7.4g and k_perp=%7.4g.' %(kpar,kperp),file=outfile)


#Generate Bessel function array -- this is only done once, unless kperp or Tpar_Tperp change
def make_J_array(kperp,v,nb,Tpar_Tperp):
    global jn_arr, jnp1_arr, jnp2_arr
    jn_arr = np.empty((2*nb+3),dtype=np.float64)
    kv_t=kperp*v/sqrt(Tpar_Tperp)
    
    js=np.arange(0,2*nb+3)
    j_shift=js-nb
    for j in js:
        jn_arr[j] = jn(j_shift[j],kv_t)

#Generate Bessel function array -- this is only done once, unless kperp or Tpar_Tperp change
def make_Ive_array(kperp,nb,Tpar_Tperp):
    global ive_arr
    ive_arr = np.empty((2*nb+2),dtype=np.float64)
    b=0.5*kperp**2/Tpar_Tperp
    
    js=np.arange(0,2*nb+2)
    j_shift=js-nb-1
    for j in js:
        ive_arr[j] = ive(j_shift[j],b)

#Generate plasma dispersion function array -- this has to be done any time omega or kpar
#changes, i.e. also when the root finder moves
def make_Z_array(omega,kpar,nb):
    global zn_arr, znp1_arr, znm1_arr

    arg_Z=omega-np.arange(-nb-1,nb+2)/kpar
    zn_arr=Z(arg_Z)*sqrtpi1j

#This routine manages the generation of the Bessel and Z function arrays for analytical vperp integrals
def calc_bessel_Z_analytical(j, omega, kpar, kperp, Tpar_Tperp, nb):
    global first, first_info
    if first:
        make_Z_array(omega,kpar,nb)
        make_Ive_array(kperp,nb,Tpar_Tperp)
        first=False
        first_info=[kpar,kperp,Tpar_Tperp,omega]
    if first_info[0]!=kpar or first_info[3]!=omega:
        make_Z_array(omega,kpar,nb)
        first=False
        first_info=[kpar,kperp,Tpar_Tperp,omega]
    if first_info[1]!=kperp or first_info[2]!=Tpar_Tperp:
        make_Ive_array(kperp,nb,Tpar_Tperp)
        first=False
        first_info=[kpar,kperp,Tpar_Tperp,omega]
    j_shift=j+nb+1
    return zn_arr[j_shift+1],zn_arr[j_shift-1],zn_arr[j_shift],ive_arr[j_shift],ive_arr[j_shift-1]

#Compute the term with number "j" for all Bessel sums
def calc_sums_analytical(j, omega, kpar, kperp, znp1,znm1,zn,iveval,ivevalm1):
    b=0.5*kperp**2/Tpar_Tperp
#Define some abbreviations to reduce number of necessary operations
    inv_b=1./b
    inv_kpar=1./kpar
    gn=iveval 
    gnm1=ivevalm1
    gnpr=gnm1-(j*inv_b+1)*gn
    bgnpr1=b*gnm1
    bgnpr2=-gn*(j+b)
    bgnpr3=-gn*b
    gn_aux=gn+bgnpr1+bgnpr2

    omj_zn=(omega-float(j)*inv_kpar)*zn
    omjp1_znp1=(omega-(1.+j)*inv_kpar)*znp1
    omjm1_znm1=(omega-(-1.+j)*inv_kpar)*znm1

    summand=np.zeros(13,np.complex128)
    summand[0]=znm1*(bgnpr1+bgnpr3)                       #the m-1 half of I_1
    summand[1]=2*j*znp1*gn-znp1*(bgnpr1+bgnpr3)           #the m+1 half of I_1
    summand[2]=(1+omjm1_znm1)*(bgnpr1+bgnpr3)
    summand[3]=2*j*(1+omjp1_znp1)*gn-(1+omjp1_znp1)*(bgnpr1+bgnpr3)
    summand[4]=(1+omj_zn)*gn
    summand[5]=znm1*gn_aux
    summand[6]=znp1*gn_aux
    summand[7]=(1+omjm1_znm1)*gn_aux
    summand[8]=(1+omjp1_znp1)*gn_aux
    summand[9]=(j-1)*znm1*gnpr
    summand[10]=j*(j-1)*znm1*gn
    summand[11]=(j-1)*(1+omjm1_znm1)*gnpr
    summand[12]=j*(j-1)*(1+omjm1_znm1)*gn

    return summand

def get_sums_analytical(kperp, kpar, omega, Tpar_Tperp, nb):
    global warned_Bessel
    #minimum accuracy 
    acc=1e-12

    #zeroth term
    j=0
    znp1,znm1,zn,iveval,ivevalm1=calc_bessel_Z_analytical(j, omega, kpar, kperp, Tpar_Tperp, nb)
    totalsum=calc_sums_analytical(j, omega, kpar, kperp, znp1, znm1, zn,iveval,ivevalm1)
    for j in range(1,nb+1):
        #positive j
        znp1,znm1,zn,iveval,ivevalm1=calc_bessel_Z_analytical(j, omega, kpar, kperp, Tpar_Tperp, nb)
        psummand=calc_sums_analytical(j, omega, kpar, kperp, znp1, znm1, zn,iveval,ivevalm1)
        totalsum+=psummand

        #negative j
        znp1,znm1,zn,iveval,ivevalm1=calc_bessel_Z_analytical(-j, omega, kpar, kperp, Tpar_Tperp, nb)
        nsummand=calc_sums_analytical(-j, omega, kpar, kperp, znp1, znm1, zn,iveval,ivevalm1)
        totalsum+=nsummand

        if not np.all(np.isfinite(totalsum)):
            raise FloatingPointError("Non-finite Bessel sum at omega=%s" % omega)
        #if necessary accuracy has been reached, truncate at present i
        if all(abs(psummand+nsummand)/abs(totalsum)<acc) and j>2:
#            print ('Used %d terms in Bessel sums.' %j,file=outfile)
            break
        else:
            if j==nb-1 and warned_Bessel!=kperp:
                print ('Warning: Could not reach desired convergence accuracy in Bessel sums! Max. deviation: %g' %(max(abs(psummand+nsummand)/abs(totalsum))),file=outfile)
                warned_Bessel=kperp
    return list(totalsum)

#new version computation using analytically evaluated vperp integrals
def _dispersion_matrix(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k):
    k2=kperp**2+kpar**2
    b=0.5*kperp**2/Tpar_Tperp
    inv_kpar=1./kpar
    inv_kperp=1./kperp
    inv_b=1./b
    summand=get_sums_analytical(kperp,kpar,omega,Tpar_Tperp,nb)
    M = 1j*eta*k2*inv_kpar + omega - 0.5*inv_kpar*(1j*eta*kperp**2*inv_kpar+omega)*(summand[6]-summand[5]) + 0.5*(Tpar_Tperp-1.)/Tpar_Tperp*inv_kpar*(summand[8]-summand[7]) + 1j*eta*inv_kpar*(summand[2]-summand[3])
    N = 1j/beta*k2*inv_kperp + 1j*omega*inv_kperp*(summand[9]+inv_b*summand[10]-0.5*(summand[6]+3*summand[5])) - 1j*inv_kperp*(Tpar_Tperp-1.)/Tpar_Tperp*(summand[11]+inv_b*summand[12]-0.5*(summand[8]+3*summand[7]))
    O = 0.5j*gam/tau*(-inv_kperp*(summand[2]-summand[3]) + 0.5*kperp*inv_kpar*(summand[6]-summand[5]))
    
    P = 1j*kpar/beta - 1j*inv_kpar*(1j*eta*kperp**2*inv_kpar+omega)*(summand[9]+inv_b*summand[10]+0.5*(summand[6]-summand[5])) + 1j*inv_kpar*(Tpar_Tperp-1.)/Tpar_Tperp*(summand[11]+inv_b*summand[12]+0.5*(summand[8]-summand[7])) + eta*inv_kpar*(summand[2]+summand[3])
    Q = -(1j*eta*k2+omega*kpar)*inv_kperp + 0.5*omega*inv_kperp*(summand[6]-summand[5]) - 0.5*(Tpar_Tperp-1.)/Tpar_Tperp*inv_kperp*(summand[8]-summand[7])
    R = -0.5*gam/tau*(inv_kperp*(summand[2]+summand[3]) + kperp*inv_kpar*(summand[9] + inv_b*summand[10] + 0.5*(summand[6]-summand[5])))

    S = -(1j*eta*kperp**2*inv_kpar+omega)*1j*inv_kperp*inv_kpar*Tpar_Tperp*(summand[0]+summand[1]) + 1j*inv_kpar*inv_kperp*(Tpar_Tperp-1)*(summand[2]+summand[3]) + 2*eta*kperp*inv_kpar*summand[4]
    T = -Tpar_Tperp*omega*inv_kperp**2*(summand[0]-summand[1]) + inv_kperp**2*(Tpar_Tperp-1)*(summand[2]-summand[3])
    U = -1 - 0.5*gam/tau*(2*summand[4]+Tpar_Tperp*inv_kpar*(summand[0]+summand[1]))

    # Keep the unscaled matrix available to existing single-point callers.
    global mat
    mat = np.array([[M, N, O], [P, Q, R], [S, T, U]])
    return mat


def dispersion_relation_analytical(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k):
    _validate(beta, tau, Tpar_Tperp, kperp, kpar, gam, eta, nb)
    return det(_dispersion_matrix(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k))


def DR(*arg):
    return dispersion_relation_analytical(*arg)


def _normalized(omega):
    """Return the row-scaled determinant and the very same matrix for the SVD."""
    invalid = complex(np.nan, np.nan), None
    if not np.isfinite(omega) or omega.imag < -20:
        return invalid
    try:
        # Exploratory steps can overflow the plasma dispersion function.
        with np.errstate(all='ignore'):
            matrix = _dispersion_matrix(omega, beta, tau, Tpar_Tperp, kperp,
                                        kpar, gam, eta, nb, theta, k)
            norms = np.linalg.norm(matrix, axis=1)
            if not np.all(np.isfinite(norms)) or np.any(norms == 0):
                return invalid
            scaled = matrix / norms[:, None]
            return det(scaled), scaled
    except (FloatingPointError, OverflowError, ZeroDivisionError):
        return invalid


def DR_RF(x):
    residual, _ = _normalized(complex(*x))
    if not np.isfinite(residual):
        return [1e9, 1e9]
    return [residual.real, residual.imag]


def DR_1d(x):
	omega=x
	out=DR(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k)
	return out.real

def DR_point(params, x, normalized=False):
    """Magnitude of the raw determinant, or the scaled one for recovery probes."""
    init_params(params, True)
    omega = complex(*x)
    if normalized:
        residual, _ = _normalized(omega)
        return abs(residual) if np.isfinite(residual) else np.inf
    return abs(DR(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k))


def _local_zero(omega, value, norms, matrix_at):
    """Check that the raw determinant varies like a resolved simple zero.

    Freeze the row scales. Four samples must look like an affine image of
    a small square, with its zero near the candidate (not a flat trough).
    This is a numerical resolution check, not a proof of uniqueness.
    """
    step = 1e-6 * max(1., abs(omega))
    directions = np.array([1., 1j, -1., -1j])
    try:
        with np.errstate(all='ignore'):
            ring = np.array([det(matrix_at(omega + step*z) / norms[:, None])
                             for z in directions])
    except (FloatingPointError, OverflowError, ZeroDivisionError):
        return False
    if not np.all(np.isfinite(ring)):
        return False
    slope = np.mean(ring / directions)  # step * D'(omega)
    if not abs(slope) or abs(value) > 1e-3 * abs(slope):
        return False
    return np.max(abs(ring - value - slope * directions)) <= .1 * abs(slope)


def DR_Solve(params, start):
    """Solve for a complex frequency; the last return value is the scaled residual."""
    init_params(params)
    initial = np.asarray(start, dtype=float)
    if initial.shape != (2,) or not np.all(np.isfinite(initial)):
        raise ValueError("start must be a finite [frequency, growth rate] pair")
    scale = max(abs(complex(*initial)), 1.)
    for attempt in range(2):
        solution = root(lambda x: DR_RF(x * scale), initial / scale,
                        method='hybr', tol=1e-11)
        omega = complex(*solution.x) * scale
        residual, matrix = _normalized(omega)
        if solution.success and abs(residual) <= 1e-10:
            break
        if attempt or not np.isfinite(residual) or abs(residual) > 1e-6:
            break
        print("Retrying from nearby candidate", omega, file=outfile)
        initial = solution.x * scale
    failure = None, None, None, None, 0, residual
    print("Solver:", solution.message, "evaluations:", solution.nfev, file=outfile)
    print("Candidate:", omega, "row-normalized residual:", residual, file=outfile)
    if not solution.success or not np.isfinite(residual) or abs(residual) > 1e-10:
        print("Rejected: solver or normalized residual check failed", file=outfile)
        return failure

    def matrix_at(w):
        return _dispersion_matrix(w, beta, tau, Tpar_Tperp, kperp, kpar,
                                  gam, eta, nb, theta, k)

    global mat
    candidate = mat
    resolved = _local_zero(omega, residual, np.linalg.norm(candidate, axis=1), matrix_at)
    mat = candidate
    if not resolved:
        print("Rejected: no resolved local zero", file=outfile)
        return failure

    # Last row of V^H, conjugated, is the unit right singular vector for
    # the smallest singular value. Row scaling preserves the null space.
    try:
        _, singular_values, vh = np.linalg.svd(matrix)
    except np.linalg.LinAlgError:
        print("Could not resolve the mode polarization", file=outfile)
        return failure
    print("Smallest singular value:", singular_values[-1], file=outfile)
    # A small determinant can reflect two moderately small singular values.
    # Require the unit polarization itself to satisfy the scaled equations.
    if singular_values[-1] > 1e-10:
        print("Rejected: polarization residual too large", file=outfile)
        return failure
    by, bz, density = vh[-1].conj()
    if abs(bz) <= 1e-14:
        print("Cannot normalize the field ratios: dBz is too small", file=outfile)
        return failure
    return omega.real, omega.imag, by / bz, density / bz, 1, residual


def PlotDR2d(params,np=(100,100),cntr=[0,-1],raxis=3.,iaxis=3.,outfilename='output.log', normalization=2):
    global kperp,beta,nb,theta,first
    params, factor = internal_parameters(params, normalization)
    outfile=open(outfilename,'w')
    init(params,outfile)
    init_params(params)

    xmin = cntr[0] - raxis/2; xmax = cntr[0] + raxis/2
    ymin = cntr[1] - iaxis/2; ymax = cntr[1] + iaxis/2
    arr1 = tile(linspace(xmin, xmax, np[0]), np[1])
    arr2 = repeat(linspace(ymin, ymax, np[1]), np[0])
    omega_out = (arr1 + 1j * arr2).reshape(np[1], np[0])
    omega = (arr1 + 1j * arr2)

    
    DR2d=empty((np[0]*np[1]),dtype=float)
    for i in range((np[0]*np[1])):
        if (i % np[0])==0:
            print('Computing line ', int(i/np[0])+1, 'of', np[1],file=outfile)
            outfile.flush()
        DR2d[i] = abs(DR(omega[i]/factor,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k))
    outfile.close()
    DRout = DR2d.reshape(np[1], np[0])

    return omega_out,DRout


