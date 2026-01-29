'''
A series of tools to post-process the results of NucleoScope
'''

import numpy as np
import math
import numba
from numba import jit

#--------------------------------------------------------
def load_obs(out_dir, nchains=1, concatenate=True):
    '''
    Load a series of observables files produced by the sampler and
    concatenate it in an array.
    Return obs[nchains, nevents, nobservables]
    '''
    prefix = 'observables'
    obs_0 = np.genfromtxt(out_dir + '/'+prefix+'_0')
    obs = np.zeros( (nchains, obs_0.shape[0], obs_0.shape[1]) )
    obs[0,:,:] = obs_0

    for i in range(1, nchains):
        data = np.genfromtxt(out_dir + '/'+prefix+'_'+str(i))
        obs[i,:,:] = data

    if concatenate:
        obs = np.reshape(obs, (obs.shape[0]*obs.shape[1], obs.shape[2]) )

    return obs

#--------------------------------------------------------
def load_configs(out_dir, nchains=1, concatenate=True):
    '''
    Load a series of configurations produced by the sampler and
    concatenate it in a dictionary
    Examples: config['xn'][nchains, nevents, nneutrons]
    '''
    configs = {}

    for prefix in ['xn','yn','zn','sn', 'xp','yp','zp','sp']:
        var_0 = np.genfromtxt(out_dir + '/'+prefix+'_0')
        var   = np.zeros( (nchains, var_0.shape[0], var_0.shape[1]) )
        var[:,:,:] = var_0

        for i in range(1, nchains):
            data = np.genfromtxt(out_dir + '/'+prefix+'_'+str(i))
            var[i,:,:] = data

        if concatenate:
            var = np.reshape(var, (var.shape[0]*var.shape[1], var.shape[2]) )

        configs[prefix] = var

    return configs

#--------------------------------------------------------
def filter_obs(obs, index=0, box=[-1e10, 1e10]):
    '''
    Return a new obs array containing only events for which the 
    i'th observable takes values within the input range
    '''
    new_obs = []
    for i in range(obs.shape[0]):
        if obs[i,index] > box[0] and obs[i,index] < box[1]:
            new_obs.append(obs[i,:])
    new_obs = np.array(new_obs)

    return new_obs

#--------------------------------------------------------
def project_cm(obs, epsilon):
    '''
    Return a new obs array containing only events for which 
    |r_cm| < epsilon
    @param obs should be of shape obs[nchainsxnevents, nobservables]
    '''
    Z = obs[0,0]
    N = obs[0,1]
    xcmn = obs[:,6]
    ycmn = obs[:,7]
    zcmn = obs[:,8]
    xcmp = obs[:,9]
    ycmp = obs[:,10]
    zcmp = obs[:,11]

    xcm = (N*xcmn + Z*xcmp) / (N+Z)
    ycm = (N*ycmn + Z*ycmp) / (N+Z)
    zcm = (N*zcmn + Z*zcmp) / (N+Z)
    rcm = np.sqrt(xcm**2 + ycm**2 + zcm**2)

    new_obs = []
    for i in range(rcm.shape[0]):
        if rcm[i] < epsilon:
            # print(rcm[i], xcmp[i], ycmp[i], zcmp[i], xcmn[i], ycmn[i], zcmn[i], Z, N)
            new_obs.append(obs[i,:])
    new_obs = np.array(new_obs)

    return new_obs


#--------------------------------------------------------
def calc_z_yields(obs, zcompound=100, zmin=0, zmax=120):
    '''
    Compute fission yields based on the distribution of ZR
    Assumes a concateneated obs array (2D)
    '''
    zr    = obs[:, 3]
    pzr,_ = np.histogram(zr,
                       bins=zcompound + 1,
                       range=(-0.5, zcompound+0.5),
                       density=True,
                       weights=None)
    print(pzr)
    if not zcompound%2 == 0:
        raise 'Odd Z system not implemented'

    zsize = zmax - zmin + 1
    z  = np.arange(zmin, zmax+1)
    yz = np.zeros( (zsize,2) )
    yz[:,0] = z
    for i in range(zsize):
        yz[i,1] = 100 * (pzr[z[i]] + pzr[zcompound-z[i]])

    return yz


#--------------------------------------------------------
def calc_n_yields(obs, ncompound=100, nmin=0, nmax=120):
    '''
    Compute fission yields based on the distribution of ZR
    Assumes a concateneated obs array (2D)
    '''
    nr    = obs[:, 4]
    pnr,_ = np.histogram(nr,
                       bins=ncompound + 1,
                       range=(-0.5, ncompound+0.5),
                       density=True,
                       weights=None)
    if not ncompound%2 == 0:
        raise 'Odd N system not implemented'

    nsize = nmax - nmin + 1
    n  = np.arange(nmin, nmax+1)
    yn = np.zeros( (nsize,2) )
    yn[:,0] = n
    for i in range(nsize):
        yn[i,1] = 100 * (pnr[n[i]] + pnr[ncompound-n[i]])

    return yn


#--------------------------------------------------------
def calc_a_yields(obs, acompound=100, amin=0, amax=120):
    '''
    Compute fission yields based on the distribution of ZR
    Assumes a concateneated obs array (2D)
    '''
    ar    = obs[:, 5]
    par,_ = np.histogram(ar, 
                       bins=acompound + 1,
                       range=(-0.5, acompound+0.5), 
                       density=True, 
                       weights=None)
    print(par)
    if not acompound%2 == 0:
        raise 'Odd A system not implemented'
    
    asize = amax - amin + 1
    a  = np.arange(amin, amax+1)
    ya = np.zeros( (asize,2) )
    ya[:,0] = a
    for i in range(asize):
        ya[i,1] = 100 * (par[a[i]] + par[acompound-a[i]])

    return ya


#--------------------------------------------------------
def calc_convergence_diagnostic(obs):
    '''
    Compute 3 convergence diagnostics per observable.
    For each observable we compute V, W, Rc as described in Sec. 2.
    of P. Brooks and A. Gelman, Jour. Comp. Graph. Stat. 7, 434-455 (1998)

    For the convergence to be reached, V and W should stabilize and Rc
    tend toward 1.

    @param obs Should have the shape [nchains, nevents, nobservables]
    '''
    n_chains = obs.shape[0]
    n_half   = obs.shape[1]/2
    n_obs    = obs.shape[2]
    n_batch = 100
    b = int(n_half / n_batch)

    if n_chains < 2:
        raise('This function needs more than 1 chain to work')

    v = np.zeros((n_batch, n_obs))
    w = np.zeros((n_batch, n_obs))
    r = np.zeros((n_batch, n_obs))
    e = np.zeros((n_batch))
    for k in range(0,n_batch):
        sub_obs = obs[:, (k+1)*b:2*(k+1)*b, :] # latter half of the 2(k+1)b first events
        n_events = (k+1)*b;

        chain_mean = np.mean(sub_obs, axis=1)
        total_mean = np.mean(chain_mean, axis=0)
        BOverN = 1./(n_chains - 1) * np.power((chain_mean - total_mean),2).sum(axis=(0))

        broadcast_chain_mean = np.zeros((n_chains, n_events, n_obs))
        for i in range(n_events):
            broadcast_chain_mean[:,i,:] = chain_mean
        chain_var = 1./(n_events-1) * np.power((sub_obs - broadcast_chain_mean),2).sum(axis=(1))
        W = np.mean(chain_var, axis=0)

        sigma2 = (n_events-1)/n_events * W + BOverN
        V = sigma2 + BOverN/n_chains

        v[k,:]  = np.maximum(V, 1e-15*np.ones(V.shape))
        w[k,:]  = np.maximum(W, 1e-15*np.ones(W.shape))
        r[k,:]  = v[k,:] / np.maximum(sigma2, 1e-15*np.ones(sigma2.shape))
        e[k]    = 2*(k+1)*b

    # Estimated minimal burn-in
    burnin = np.ones((n_obs)) * -1
    for k in range(0,n_batch):
        for i in range(n_obs):
            is_r_below_threshold = r[k,i] < 1.005

            wsqrt_ref      = w[-1,i]**0.5
            max_wsqrt_diff = np.max( abs(w[k:,i]**0.5 - wsqrt_ref) )
            is_w_stable    = max_wsqrt_diff < 0.01 * wsqrt_ref

            if is_r_below_threshold and is_w_stable and burnin[i]<0:
                burnin[i] = e[k]/2

    return v,w,r,e,burnin


#--------------------------------------------------------
def calc_autocorrelation(obs, shift=1, jump=1):
    '''
    Compute the autocorrelation as given in Eq. 5.12
    of Koonin et al., Shell model Monte Carlo methods, Physics Reports (1997)
    The autocorrelation is computed on the first chain only.

    @param obs Should have the shape [nchains, nevents, nobservables]
    '''
    obs0 = obs[0,::jump,:]
    print('sample size = ',obs0.shape)
    OkOkpj = np.mean(obs0[:-shift,:] * obs0[shift:,:], axis=0)
    Ok2    = np.mean(obs0[:-shift,:]**2, axis=0)
    Ok     = np.mean(obs0[:-shift,:], axis=0)

    return (OkOkpj - Ok**2) / (Ok2 - Ok**2)


#--------------------------------------------------------
@numba.jit('f8[:](f8[:,:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_particles(z, z_neck=0., side='r'): #, z_neck=0., side='r'):
    '''
    Compute the number of particles beeing on the right/left of z_neck
    for each configuration.

    :z: the z coordinates of the particles
    :side: 'l'=left 'r'=right
    '''
    n_configs = z.shape[0]

    fragment_particles = np.zeros((n_configs))
    for ic in range(n_configs):
        for j1 in range(z.shape[1]):
            z1 = z[ic,j1]
            is_1_in_rhs = (z1 > z_neck)
            count = (is_1_in_rhs and side=='r') or (not is_1_in_rhs and side=='l')
            if count:
                fragment_particles[ic] += 1

    return fragment_particles

#--------------------------------------------------------
@numba.jit('f8[:,:](f8[:,:],f8[:,:],f8[:,:],f8[:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_cm(x, y, z, fragment_particles, z_neck=0., side='r'):
    '''
    Compute the center of mass of the particles on one side.

    :x: the x coordinates of the particles
    :y: the y coordinates of the particles
    :z: the z coordinates of the particles
    :fragment_particles: number of particles in the fragment
    :side: 'l'=left 'r'=right
    '''
    n_configs = z.shape[0]

    fragment_cm = np.zeros((n_configs,3))
    for ic in range(n_configs):
        for j1 in range(z.shape[1]):
            x1 = x[ic,j1]
            y1 = y[ic,j1]
            z1 = z[ic,j1]
            is_1_in_rhs = (z1 > z_neck)
            count = (is_1_in_rhs and side=='r') or (not is_1_in_rhs and side=='l')
            if count:
                fragment_cm[ic,:] += np.array([x1,y1,z1])
        fragment_cm[ic,:] /= fragment_particles[ic]

    return fragment_cm

#--------------------------------------------------------
@numba.jit('f8[:](f8[:,:],f8[:,:],f8[:,:],f8[:],f8[:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_beta20(x, 
                         y,
                         z,
                         fragment_particles,
                         mean_fragment_cm,
                         z_neck=0.,
                         side='r'):
    '''
    Compute the quadrupole moment of one fragment
    :side: 'l'=left 'r'=right
    '''
    r0 = 1.2
    n_configs = z.shape[0]

    fragment_beta20 = np.zeros((n_configs))
    for ic in range(n_configs):
        for j1 in range(z.shape[1]):
            # x1 = x[ic,j1] - fragment_cm[ic,0]
            # y1 = y[ic,j1] - fragment_cm[ic,1]
            # z1 = z[ic,j1] - fragment_cm[ic,2]
            x1 = x[ic,j1] - mean_fragment_cm[0]
            y1 = y[ic,j1] - mean_fragment_cm[1]
            z1 = z[ic,j1] - mean_fragment_cm[2]
            is_1_in_rhs = (z[ic,j1] > z_neck)
            count = (is_1_in_rhs and side=='r') or (not is_1_in_rhs and side=='l')
            if count:
                fragment_beta20[ic] += 1./4*math.sqrt(5/math.pi) * (2*z1*z1 -x1*x1 -y1*y1)
        fragment_beta20[ic] *= (4*math.pi/3/r0**2/fragment_particles[ic]**(2./3+1))

    return fragment_beta20


#--------------------------------------------------------
@numba.jit('f8[:](f8[:,:],f8[:,:],f8[:,:],f8[:],f8[:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_beta30(x, 
                         y,
                         z,
                         fragment_particles,
                         mean_fragment_cm,
                         z_neck=0.,
                         side='r'):
    '''
    Compute the quadrupole moment of one fragment
    :side: 'l'=left 'r'=right
    '''
    r0 = 1.2
    n_configs = z.shape[0]

    fragment_beta30 = np.zeros((n_configs))
    for ic in range(n_configs):
        for j1 in range(z.shape[1]):
            # x1 = x[ic,j1] - fragment_cm[ic,0]
            # y1 = y[ic,j1] - fragment_cm[ic,1]
            # z1 = z[ic,j1] - fragment_cm[ic,2]
            x1 = x[ic,j1] - mean_fragment_cm[0]
            y1 = y[ic,j1] - mean_fragment_cm[1]
            z1 = z[ic,j1] - mean_fragment_cm[2]
            r21 = x1*x1 + y1*y1
            is_1_in_rhs = (z[ic,j1] > z_neck)
            count = (is_1_in_rhs and side=='r') or (not is_1_in_rhs and side=='l')
            if count:
                fragment_beta30[ic] += 1./4*math.sqrt(7/math.pi) * (2*z1*z1*z1 - 3 * r21*z1)
        fragment_beta30[ic] *= (4*math.pi/3/r0**3/fragment_particles[ic]**(3./3+1))

    return fragment_beta30

#--------------------------------------------------------
@numba.jit('f8[:](f8[:,:],f8[:,:],f8[:,:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_nuclear_potential(xa, ya, za, z_neck=0., side='r'):
    '''
    '''
    # Interaction parameters
    v0 = 50.
    r0 = 1.4

    # n_configs = min(xa.shape[0], 100)
    n_configs = xa.shape[0]

    v_nuclear = np.zeros((n_configs))
    for ic in range(n_configs):
        # if ic%100 == 0:
        #     print('config',ic)

        for j1 in range(xa.shape[1]):
            x1 = xa[ic,j1]
            y1 = ya[ic,j1]
            z1 = za[ic,j1]
            is_1_in_rhs = (z1 > z_neck)

            for j2 in range(xa.shape[1]):
                x2 = xa[ic,j2]
                y2 = ya[ic,j2]
                z2 = za[ic,j2]
                is_2_in_rhs = (z2 > z_neck)

                count = False
                if side == 'r':
                    count = is_1_in_rhs and not is_2_in_rhs
                else:
                    count = not is_1_in_rhs and is_2_in_rhs

                if count:
                    dx = x1 - x2;
                    dy = y1 - y2;
                    dz = z1 - z2;
                    d = math.sqrt(dx*dx + dy*dy + dz*dz)
                    v_nuclear[ic] += 0.5 * (-v0) * math.exp(-d/r0) / (d/r0)

    return v_nuclear

#--------------------------------------------------------
@numba.jit('f8[:](f8[:,:],f8[:,:],f8[:,:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_coulomb_potential(xp, yp, zp, z_neck=0., side='r'):
    '''
    '''
    # Interaction parameters
    e2 = 1.44
    proton_radius = 0.88

    # n_configs = min(xa.shape[0], 100)
    n_configs = xp.shape[0]

    v_coulomb = np.zeros((n_configs))
    for ic in range(n_configs):
        # if ic%100 == 0:
        #     print('config',ic)

        for j1 in range(xp.shape[1]):
            x1 = xp[ic,j1]
            y1 = yp[ic,j1]
            z1 = zp[ic,j1]
            is_1_in_rhs = (z1 > z_neck)

            for j2 in range(xp.shape[1]):
                x2 = xp[ic,j2]
                y2 = yp[ic,j2]
                z2 = zp[ic,j2]
                is_2_in_rhs = (z2 > z_neck)

                count = False
                if side == 'r':
                    count = is_1_in_rhs and not is_2_in_rhs
                else:
                    count = not is_1_in_rhs and is_2_in_rhs

                if count:
                    dx = x1 - x2;
                    dy = y1 - y2;
                    dz = z1 - z2;
                    d = math.sqrt(dx*dx + dy*dy + dz*dz)
                    d = max(d, proton_radius)
                    v_coulomb[ic] += 0.5 * e2/d

    return v_coulomb

#--------------------------------------------------------
# @numba.jit('f8(f8[:])', nopython=True, nogil=True)
def calc_coulomb_force_right(configs, z_neck=0.):
    '''
    Compute the vector of the Coulomb force felt by the right fragment
    Assumes that the configs were concatenated.
    '''
    e2 = 1.
    n_configs = configs['xn'].shape[0]
    Z = configs['xp'].shape[1]
    force = np.zeros((n_configs,3))
    # for i in range(n_configs):
    for i in range(5000):
        if i%100 == 0:
            print('config ',i)

        for j1 in range(Z):
            x1 = configs['xp'][i,j1]
            y1 = configs['yp'][i,j1]
            z1 = configs['zp'][i,j1]
            is_1_in_rhs = (z1 > z_neck)
            for j2 in range(Z):
                x2 = configs['xp'][i,j2]
                y2 = configs['yp'][i,j2]
                z2 = configs['zp'][i,j2]
                is_2_in_rhs = (z2 > z_neck)
                if is_1_in_rhs and not is_2_in_rhs:
                    dx = x1 - x2;
                    dy = y1 - y2;
                    dz = z1 - z2;
                    d = math.sqrt(dx*dx + dy*dy + dz*dz)
                    # d = max(d, 0.88)
                    normal_vec = np.array([dx,dy,dz]) / d
                    d = max(d, 0.88)
                    force[i,:] += e2/d**2  * normal_vec
    return force

#--------------------------------------------------------
@numba.jit('f8[:,:](f8[:,:],f8[:,:],f8[:,:],f8[:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_coulomb_torque(xp, yp, zp, mean_fragment_com, z_neck=0., side='r'):
    '''
    Compute the vector of the Coulomb torque felt by a fragment
    '''
    e2 = 1.44
    proton_radius = 0.88
    # n_configs = min(xp.shape[0], 1000)
    n_configs = xp.shape[0]

    torque   = np.zeros((n_configs,3))
    for ic in range(n_configs):
        if ic%1000 == 0:
            print('config',ic)

        for j1 in range(xp.shape[1]):
            x1 = xp[ic,j1]
            y1 = yp[ic,j1]
            z1 = zp[ic,j1]
            om = np.array([x1,y1,z1]) - mean_fragment_com
            is_1_in_rhs = (z1 > z_neck)

            for j2 in range(xp.shape[1]):
                x2 = xp[ic,j2]
                y2 = yp[ic,j2]
                z2 = zp[ic,j2]
                is_2_in_rhs = (z2 > z_neck)

                count = False
                if side == 'r':
                    count = is_1_in_rhs and not is_2_in_rhs
                else:
                    count = not is_1_in_rhs and is_2_in_rhs

                if count:
                    dx = x1 - x2;
                    dy = y1 - y2;
                    dz = z1 - z2;
                    d = math.sqrt(dx*dx + dy*dy + dz*dz)
                    force_amplitude = 0.5 * e2/max(d, proton_radius)**2
                    force_vector    = force_amplitude * np.array([dx,dy,dz]) / d

                    vec_product = np.zeros(3)
                    vec_product[0] =  om[1]*force_vector[2] - om[2]*force_vector[1]
                    vec_product[1] = -om[0]*force_vector[2] + om[2]*force_vector[0]
                    vec_product[2] =  om[0]*force_vector[1] - om[1]*force_vector[0]

                    torque[ic,:] += vec_product

    return torque


#--------------------------------------------------------
@numba.jit('f8[:,:](f8[:,:],f8[:,:],f8[:,:],f8[:],f8,types.unicode_type)', nopython=True, nogil=True)
def calc_fragment_nuclear_torque(xa, ya, za, mean_fragment_com, z_neck=0., side='r'):
    '''
    Compute the vector of the Coulomb torque felt by a fragment
    '''
    # Interaction parameters
    v0 = 50.
    r0 = 1.4

    # n_configs = min(xa.shape[0], 1000)
    n_configs = xa.shape[0]

    torque   = np.zeros((n_configs,3))
    for ic in range(n_configs):
        if ic%1000 == 0:
            print('config',ic)

        for j1 in range(xa.shape[1]):
            x1 = xa[ic,j1]
            y1 = ya[ic,j1]
            z1 = za[ic,j1]
            om = np.array([x1,y1,z1]) - mean_fragment_com
            is_1_in_rhs = (z1 > z_neck)

            for j2 in range(xa.shape[1]):
                x2 = xa[ic,j2]
                y2 = ya[ic,j2]
                z2 = za[ic,j2]
                is_2_in_rhs = (z2 > z_neck)

                count = False
                if side == 'r':
                    count = is_1_in_rhs and not is_2_in_rhs
                else:
                    count = not is_1_in_rhs and is_2_in_rhs

                if count:
                    dx = x1 - x2;
                    dy = y1 - y2;
                    dz = z1 - z2;
                    d = math.sqrt(dx*dx + dy*dy + dz*dz)

                    force_vector = np.zeros(3)
                    force_vector[0] = 0.5 * (-v0) * math.exp(-d/r0) * dx*(d+r0)/d**3
                    force_vector[1] = 0.5 * (-v0) * math.exp(-d/r0) * dy*(d+r0)/d**3
                    force_vector[2] = 0.5 * (-v0) * math.exp(-d/r0) * dz*(d+r0)/d**3

                    vec_product = np.zeros(3)
                    vec_product[0] =  om[1]*force_vector[2] - om[2]*force_vector[1]
                    vec_product[1] = -om[0]*force_vector[2] + om[2]*force_vector[0]
                    vec_product[2] =  om[0]*force_vector[1] - om[1]*force_vector[0]

                    torque[ic,:] += vec_product

    return torque

#--------------------------------------------------------
def calc_fragment_obs(configs, z_neck=0., side='r'):
    '''
    Compute all fragments observables
    '''
    xp = configs['xp']
    yp = configs['yp']
    zp = configs['zp']
    zn = configs['zn']
    xa = np.concatenate((configs['xn'], configs['xp']), axis=1)
    ya = np.concatenate((configs['yn'], configs['yp']), axis=1)
    za = np.concatenate((configs['zn'], configs['zp']), axis=1)

    # Particle numbers
    print('calc_fragment_particles')
    z = calc_fragment_particles(zp, z_neck=z_neck, side=side)
    n = calc_fragment_particles(zn, z_neck=z_neck, side=side)
    a = z + n
    
    # Center of mass / charge
    print('calc_fragment_cm')
    com = calc_fragment_cm(xa, ya, za, a, z_neck=z_neck, side=side)
    coc = calc_fragment_cm(xp, yp, zp, z, z_neck=z_neck, side=side)
    
    # Quadrupole elongation
    print('calc_fragment_beta20')
    mean_fragment_com = np.mean(com, axis=0)
    mean_fragment_coc = np.mean(coc, axis=0)
    b20_a = calc_fragment_beta20(xa, ya, za, a, mean_fragment_com, z_neck=z_neck, side=side)
    b20_p = calc_fragment_beta20(xp, yp, zp, z, mean_fragment_coc, z_neck=z_neck, side=side)
    
    # Octupole moment
    print('calc_fragment_beta30')
    b30_a = calc_fragment_beta30(xa, ya, za, a, mean_fragment_com, z_neck=z_neck, side=side)
    b30_p = calc_fragment_beta30(xp, yp, zp, z, mean_fragment_coc, z_neck=z_neck, side=side)
    
    # Nuclear potential
    print('calc_fragment_nuclear_potential')
    v_nucl = calc_fragment_nuclear_potential(xa, ya, za, z_neck=z_neck, side=side)
    
    # Coulom potential
    print('calc_fragment_coulomb_potential')
    v_coul = calc_fragment_coulomb_potential(xp, yp, zp, z_neck=z_neck, side=side)

    # Torque
    print('calc torques')
    coulomb_torque = calc_fragment_coulomb_torque(xp, yp, zp, mean_fragment_com, z_neck=z_neck, side=side)
    nuclear_torque = calc_fragment_nuclear_torque(xa, ya, za, mean_fragment_com, z_neck=z_neck, side=side)

    # Store things in a dictionary
    fragment_obs = {}
    fragment_obs[side+'_z']     = z
    fragment_obs[side+'_n']     = n
    fragment_obs[side+'_a']     = a
    fragment_obs[side+'_com']   = com
    fragment_obs[side+'_coc']   = coc
    fragment_obs[side+'_b20_a'] = b20_a
    fragment_obs[side+'_b20_p'] = b20_p
    fragment_obs[side+'_b30_a'] = b30_a
    fragment_obs[side+'_b30_p'] = b30_p
    fragment_obs[side+'_v_nucl'] = v_nucl
    fragment_obs[side+'_v_coul'] = v_coul
    fragment_obs[side+'_coul_torque'] = coulomb_torque
    fragment_obs[side+'_nucl_torque'] = nuclear_torque

    return fragment_obs



    #
    #
    #
    # for (unsigned int i = 0; i < configs.size(); i++)
    # {
    #   // Protons
    #   for(unsigned int j1 = 0; j1 < configs.xp_.n_cols; j1++)
    #   {
    #     double x1 = configs.xp_(i,j1);
    #     double y1 = configs.yp_(i,j1);
    #     double z1 = configs.zp_(i,j1);
    #     for(unsigned int j2 = j1+1; j2 < configs.xp_.n_cols; j2++)
    #     {
    #       double x2 = configs.xp_(i,j2);
    #       double y2 = configs.yp_(i,j2);
    #       double z2 = configs.zp_(i,j2);
    #
    #       double dx = x1 - x2;
    #       double dy = y1 - y2;
    #       double dz = z1 - z2;
    #       double d = sqrt(dx*dx + dy*dy + dz*dz);
    #       if(d <= 0.88 ) d = 0.88 ;                                     // 0.88 fm is the proton's charge radius.        
    #       res(i) += 0.5 * 1./d * theta1_(x1,y1,z1) * theta2_(x2,y2,z2);
    #       res(i) += 0.5 * 1./d * theta1_(x2,y2,z2) * theta2_(x1,y1,z1);
    #     }
    #   }
    # }
    # res *= echarge2_;
    #
    # return res;
    



