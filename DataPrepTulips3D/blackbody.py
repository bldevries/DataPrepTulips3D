'''
From colorpy  Copyright (C) 2008 Mark Kness Author - Mark Kness - mkness@alumni.utexas.net, distributed under a
GNU Lesser General Public License version 3. Modified to python 3
blackbody.py - Color of thermal blackbodies.

Description:

Calculate the spectrum of a thermal blackbody at an arbitrary temperature.

Constants:

PLANCK_CONSTANT   - Planck's constant, in J-sec
SPEED_OF_LIGHT    - Speed of light, in m/sec
BOLTZMAN_CONSTANT - Boltzman's constant, in J/K
SUN_TEMPERATURE   - Surface temperature of the Sun, in K

Functions:

blackbody_specific_intensity (wl_nm, T_K) - 
    Get the monochromatic specific intensity for a blackbody -
        wl_nm = wavelength [nm]
        T_K   = temperature [K]
    This is the energy radiated per second per unit wavelength per unit solid angle.
    Reference - Shu, eq. 4.6, p. 78.

blackbody_spectrum (T_K) - 
    Get the spectrum of a blackbody, as a numpy array.

blackbody_color (T_K) - 
    Given a temperature (K), return the xyz color of a thermal blackbody.

Plots:

blackbody_patch_plot (T_list, title, filename) -
    Draw a patch plot of blackbody colors for the given temperature range.

blackbody_color_vs_temperature_plot (T_list, title, filename) -
    Draw a color vs temperature plot for the given temperature range.

blackbody_spectrum_plot (T_K) -
    Draw the spectrum of a blackbody at the given temperature.
    
References:

Frank H. Shu, The Physical Universe. An Introduction to Astronomy,
University Science Books, Mill Valley, California. 1982. ISBN 0-935702-05-9.

Charles Kittel and Herbert Kroemer, Thermal Physics, 2nd edition,
W. H. Freeman, New York, 1980. ISBN 0-7167-1088-9.

License:

Copyright (C) 2008 Mark Kness

Author - Mark Kness - mkness@alumni.utexas.net

This file is part of ColorPy.

ColorPy is free software: you can redistribute it and/or modify
it under the terms of the GNU Lesser General Public License as
published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

ColorPy is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public License
along with ColorPy.  If not, see <http://www.gnu.org/licenses/>.
'''
import math
from . import ciexyz

# Physical constants in mks units
PLANCK_CONSTANT = 6.6237e-34      # J-sec
SPEED_OF_LIGHT = 2.997925e+08    # m/sec
BOLTZMAN_CONSTANT = 1.3802e-23      # J/K
SUN_TEMPERATURE = 5778.0          # K


def blackbody_specific_intensity(wl_nm, T_K):
    '''Get the monochromatic specific intensity for a blackbody -
        wl_nm = wavelength [nm]
        T_K   = temperature [K]
    This is the energy radiated per second per unit wavelength per unit solid angle.
    Reference - Shu, eq. 4.6, p. 78.'''
    # precalculations that could be made global
    a = (PLANCK_CONSTANT * SPEED_OF_LIGHT) / (BOLTZMAN_CONSTANT)
    b = (2.0 * PLANCK_CONSTANT * SPEED_OF_LIGHT * SPEED_OF_LIGHT)
    wl_m = wl_nm * 1.0e-9
    try:
        exponent = a / (wl_m * T_K)
    except ZeroDivisionError:
        # treat same as large exponent
        return 0.0
    if exponent > 500.0:
        # so large that the final result is nearly zero - avoid the giant intermediate
        return 0.0
    specific_intensity = b / (math.pow(wl_m, 5) * (math.exp(exponent) - 1.0))
    return specific_intensity


def blackbody_spectrum(T_K):
    '''Get the spectrum of a blackbody, as a numpy array.'''
    spectrum = ciexyz.empty_spectrum()
    (num_rows, num_cols) = spectrum.shape
    for i in range(0, num_rows):
        specific_intensity = blackbody_specific_intensity(spectrum[i][0], T_K)
        # scale by size of wavelength interval
        spectrum[i][1] = specific_intensity * ciexyz.delta_wl_nm * 1.0e-9
    return spectrum


def blackbody_color(T_K):
    '''Given a temperature (K), return the xyz color of a thermal blackbody.'''
    spectrum = blackbody_spectrum(T_K)
    xyz = ciexyz.xyz_from_spectrum(spectrum)
    return xyz

# Note: the upstream colorpy library this file is ported from also included
# a "Figures" section here (blackbody_patch_plot/blackbody_color_vs_temperature_plot/
# blackbody_spectrum_plot/figures()) for drawing matplotlib debug plots. It
# referenced an undefined `plots` helper module and `pylab`, neither of
# which exist anywhere in this repo - every call would have raised
# NameError immediately - and nothing in DataPrepTulips3D's real pipeline
# ever called it (confirmed via grep). Removed as dead, already-broken
# scaffolding rather than fixed, since no plotting entry point is needed
# here; re-add properly (with real imports) if blackbody-curve plots are
# ever wanted again.
    blackbody_spectrum_plot(15000.0)