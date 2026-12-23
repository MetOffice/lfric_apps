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
import iris                      # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np               # noqa: E402
from netCDF4 import Dataset      # noqa: E402

# Index to the fields
varname = 0
levels = 1
array_style = 2
colbar_min = 3
colbar_max = 4

# Fields which are available to plot
u_in_w3 = ['u_in_w3', 70, 'standard_3d', -50.0, 50.0]
v_in_w3 = ['v_in_w3', 70, 'standard_3d', -50.0, 50.0]
w_in_w3 = ['w_in_w3', 70, 'standard_3d', -5.0, 5.0]
theta = ['theta', 71, 'standard_3d', 280., 284.]
rho = ['rho', 70, 'standard_3d', 1.22, 1.24]
zh = ['zh', 1, 'standard_1d', 270., 1180.]
z0msea = ['z0msea', 1, 'standard_1d', 0., 0.00011]
surface_conductance = ['surface_conductance',1,'standard_1d', 0.004,0.010]
surface_altitude = ['surface_altitude',1,'standard_1d', 0.,400.]
bulk_fraction = ['bulk_fraction',71,'multidata', 0.,1.]
tile_temperature = ['tile_temperature',11,'multidata',280.,300.]

def load_cube_by_varname(filename, var):
    ''' Read the data from file '''
    var_constraint = iris.Constraint(cube_func=(lambda c: c.var_name == var))
    return iris.load_cube(filename, constraint=var_constraint)


def get_coordinates(cube, filename, legacy_ckp, plotfield, plotlevel):
    ''' Get the x and y co-ordinates using the lfric_coord if
    available (depending on checkpoint file format), and extracting
    those corresponding to level=plotlevel '''
    try:
        longitude = cube.coord('longitude').points
        latitude = cube.coord('latitude').points
        if legacy_ckp:
            if plotfield[array_style]=='standard_3d':
                lon_level = longitude[plotlevel::plotfield[levels]]
                lat_level = latitude[plotlevel::plotfield[levels]]
            else:
                lon_level = longitude
                lat_level = latitude
        else:
            lon_level = longitude
            lat_level = latitude
    except iris.exceptions.CoordinateNotFoundError:
        ds = Dataset(filename)
        longitude = ds.variables['legacy_W3_node_x']
        latitude = ds.variables['legacy_W3_node_y']
        lon_level = longitude[plotlevel::70]
        lat_level = latitude[plotlevel::70]
    x_coord = np.around(lon_level, decimals=5)
    y_coord = np.around(lat_level, decimals=5)
    return x_coord, y_coord


def do_plot(datapath, legacy_ckp, plotfield, plotpath='.', plotlevel=0):
    ''' Do the plotting using data from datapath. Send output to plotpath '''

    lfric = load_cube_by_varname(datapath, plotfield[varname])

    # Extract level=plotlevel from checkpoint style data
    lfric_array = np.array(lfric.data)
    if legacy_ckp:
        if plotfield[array_style]=='standard_3d' or plotfield[array_style]=='standard_1d':
            slice_level = lfric_array[plotlevel::plotfield[levels]]
        else:
            slice_level = lfric_array[plotlevel,:]
    else:
        if plotfield[array_style]=='standard_3d':
            slice_level = lfric_array[plotlevel,:]
        else:
            slice_level = lfric_array[plotlevel::plotfield[levels]]

    # Save the min and max of the data
    field_min = np.around(np.min(slice_level), decimals=7)
    field_max = np.around(np.max(slice_level), decimals=7)

    # Get the coordinates
    x_coord, y_coord = get_coordinates(lfric, datapath, legacy_ckp, plotfield, plotlevel)

    # Set up the colourbar
    plt.set_cmap(plt.cm.RdYlBu_r)

    # Marker size for the seuk domain
    markersize = 15

    # Plot the data
    plt.figure(figsize=(8, 5))
    plot = plt.scatter(x_coord, y_coord, c=slice_level,
                       edgecolor="none", s=markersize,
                       vmin=plotfield[colbar_min],
                       vmax=plotfield[colbar_max])
    plt.colorbar(plot, orientation='vertical')

    plt.title(plotfield[varname] + ', min = '+str(field_min)
                                 + ', max = '+str(field_max))
    plt.xlim([np.min(x_coord), np.max(x_coord)])
    plt.ylim([np.min(y_coord), np.max(y_coord)])

    # Save the plot
    if plotlevel != 0:
        plt.savefig(plotpath+'/'+plotfield[varname]+'_'
                    + str(plotlevel)+'.png',
                    bbox_inches='tight')
    else:
        plt.savefig(plotpath+'/'+plotfield[varname]+'.png',
                    bbox_inches='tight')


if __name__ == "__main__":

    import sys
    try:
        opts = [opt for opt in sys.argv[1:] if opt.startswith('-')]
        args = [arg for arg in sys.argv[1:] if not arg.startswith('-')]
        datapath, plotpath = args[0:2]
        masked_plots = '-masked' in opts
        orog_plots = '-orog' in opts
        w2_plots = '-w2' in opts
        legacy_ckp = '-legacy_ckp' in opts
    except ValueError:
        print("Usage: {0} <datapath> <plotpath>".format(sys.argv[0]))
        exit(1)
    do_plot(datapath, legacy_ckp, theta, plotpath, plotlevel=2)
    do_plot(datapath, legacy_ckp, rho,   plotpath, plotlevel=2)
    do_plot(datapath, legacy_ckp, zh,    plotpath)
    if w2_plots:
        do_plot(datapath, legacy_ckp, u_in_w3, plotpath)
        do_plot(datapath, legacy_ckp, v_in_w3, plotpath)
        do_plot(datapath, legacy_ckp, w_in_w3, plotpath)
    if masked_plots:
        do_plot(datapath, legacy_ckp, z0msea, plotpath)
        do_plot(datapath, legacy_ckp, surface_conductance, plotpath)
        do_plot(datapath, legacy_ckp, tile_temperature, plotpath, plotlevel=1)
        do_plot(datapath, legacy_ckp, bulk_fraction, plotpath, plotlevel=2)
    if orog_plots:
        do_plot(datapath, legacy_ckp, surface_altitude, plotpath)

                
