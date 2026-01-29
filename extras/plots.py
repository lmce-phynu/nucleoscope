'''
An implementation of some basic plots with Matplotlib
'''

import itertools
from matplotlib import cm as cmx
import numpy as np
import itertools
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter

#--------------------------------------------------------
def plot_obs_iter(obs, obs_id, show=False, out='plot.pdf'):
    '''
    Plot the observables as a function of the Markov chain
    iterations
    '''
    obs_3d = obs
    if len(obs.shape) == 2:
        obs_3d = np.reshape(obs, (1, obs.shape[0], obs.shape[1]) )
        
    nchains = obs_3d.shape[0]

    fontsize = 15
    lines   = itertools.cycle(['-', '--', '-.',':'])
    markers = itertools.cycle(['o', 's', 'v', '^', '*'])
    colors  = itertools.cycle(['r','g','b','c', 'm'])
    
    # Figure
    fig = plt.figure(1, figsize=(6.,4.3))
    ax  = fig.add_subplot(111)

    # Data
    ymax = 0
    for i in range(nchains):
        y = obs_3d[i,:,obs_id]
        ymax = max(ymax, max(y))
      
        ax.plot(
                y, 
                zorder=i,
                markevery=1, 
                markersize=0,
                marker=next(markers),
                c=next(colors),
                ls='--',
                lw=1.)
    
    # ax.set_xlim(xmin, xmax)
    # ax.set_ylim(0., ymax*1.1)

    ax.set_xlabel('Event',      fontsize=fontsize)
    ax.set_ylabel('Observable', fontsize=fontsize)

    # # Ticks
    # tick_maj_length = 6.
    #
    # ax.xaxis.set_major_locator(MultipleLocator(5.))
    # ax.xaxis.set_minor_locator(MultipleLocator(1.))
    # ax.xaxis.set_tick_params(which='both', width=1.5)
    # ax.xaxis.set_tick_params(which='major', length=tick_maj_length, labelsize=fontsize)
    # ax.xaxis.set_tick_params(which='minor', length=tick_maj_length*0.66, labelsize=fontsize)
    # ax.xaxis.set_ticks_position('both')
    #
    # ax.yaxis.set_major_locator(MultipleLocator(5.))
    # ax.yaxis.set_minor_locator(MultipleLocator(1.))
    # ax.yaxis.set_tick_params(which='both', width=1.5)
    # ax.yaxis.set_tick_params(which='major', length=tick_maj_length, labelsize=fontsize)
    # ax.yaxis.set_tick_params(which='minor', length=tick_maj_length*0.66, labelsize=fontsize)
    # ax.yaxis.set_ticks_position('both')

    # # Legend
    # legend = ax.legend(loc='upper right', fontsize=fontsize, markerscale=1.0, handlelength=1.2, ncol=2)
    # legend.get_frame().set_alpha(0)

    # Output
    if show:
      plt.show()
    plt.savefig(out, bbox_inches='tight')
    plt.close()

