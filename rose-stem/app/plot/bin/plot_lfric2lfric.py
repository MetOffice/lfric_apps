#!/usr/bin/env python
##############################################################################
# (c) Crown copyright Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
''' Quick plot for lfric2lfric checkpoint file output '''

# Need to set a non-interactive backend for suites
from __future__ import absolute_import
from __future__ import print_function
import matplotlib
matplotlib.use('Agg')

# Note non-PEP8 collecting of imports as the backend needs to be
# set before we import iris.
import iris
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit
from netCDF4 import Dataset

# Index to the fields
varname=0
levels=1
colbar_min=2
colbar_max=3

# Fields which are available to plot
theta           = ['theta',    71,   292.,   296.]
rho             = ['rho',      70,   1.15,   1.17]
z0msea          = ['z0msea',    1,     0.,   600.]

def load_cube_by_varname(filename, var):
   variable_constraint = iris.Constraint(cube_func=(lambda c: c.var_name == var))
   return iris.load_cube(filename, constraint=variable_constraint)

def do_plot(datapath, plotfield, plotpath='.', plotlevel=0):
    ''' Do the plotting using data from datapath. Send output to plotpath '''

    lfric = load_cube_by_varname(datapath, plotfield[varname])

    # Process checkpoint-file style data
    lfric_array =  np.array(lfric.data)
    slice_level=lfric_array[plotlevel::plotfield[levels]]

    # Get the x and y co-ordinates
    try:
        x_coord = np.around(lfric.coord('longitude').points[plotlevel::plotfield[levels]], decimals=5)
        y_coord = np.around(lfric.coord('latitude').points[plotlevel::plotfield[levels]],  decimals=5)
    except iris.exceptions.CoordinateNotFoundError:
        ds = Dataset(datapath)
        x_coord = np.around(ds.variables['legacy_W3_node_x'][plotlevel::70], decimals=5)
        y_coord = np.around(ds.variables['legacy_W3_node_y'][plotlevel::70],  decimals=5)

    # Save the min and max of the data
    field_min = np.around(np.min(slice_level), decimals=7)
    field_max = np.around(np.max(slice_level), decimals=7)

    # Set up the colourbar
    plt.set_cmap(plt.cm.RdYlBu_r)

    plt.figure(figsize=(8, 5))
    markersize = 3
    plot = plt.scatter(x_coord, y_coord, c = slice_level,
                edgecolor = "none", s = markersize,
                vmin = plotfield[colbar_min],
                vmax = plotfield[colbar_max])
    plt.colorbar(plot,orientation='vertical')

    plt.title(plotfield[varname]+', min = '+str(field_min)
                                +', max = '+str(field_max) )
    plt.xlim([np.min(x_coord), np.max(x_coord)])
    plt.ylim([np.min(y_coord), np.max(y_coord)])
    if plotlevel != 0:
        plt.savefig(plotpath+'/'+plotfield[varname]+'_'+str(plotlevel)+'.png', bbox_inches='tight')
    else:
        plt.savefig(plotpath+'/'+plotfield[varname]+'.png', bbox_inches='tight')


if __name__ == "__main__":

    import sys
    try:
        opts = [opt for opt in sys.argv[1:] if opt.startswith('-')]
        args = [arg for arg in sys.argv[1:] if not arg.startswith('-')]
        datapath, plotpath = args[0:2]
        masked_plots = '-masked' in opts
    except ValueError:
        print("Usage: {0} <datapath> <plotpath>".format(sys.argv[0]))
        exit(1)
    do_plot(datapath, theta,           plotpath, plotlevel=2)
    do_plot(datapath, rho,             plotpath, plotlevel=2)
    if masked_plots:
        do_plot(datapath, z0msea,          plotpath)
