# herron_langway.py

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import sys

mpl.rcParams['font.size'] = 14

# What does the model do ?

# The Herron and Langway (1980) model calculates the density profile of firn and ice in a glacier or ice sheet based on various parameters such as temperature, accumulation rate, and initial snow density.



def density_profile(depth, ice_density, k0, k1, h055, accu_H2O, rho_init, lock_in_dens, rho_0):
    """
    Calculate the density profile using the Herron and Langway (1980) model.

    Parameters:
    depths (numpy array): Array of depths in meters.
    ice_density (float): Density of ice in g/cm^3.
    k0 (float): Constant for the upper layer.
    k1 (float): Constant for the lower layer.
    h0 (float): Depth at which the density is rho_0 g/cm^3.
    accu_H2O (float): Accumulation rate in m H2O/yr.
    rho_init (float): Initial snow density in g/cm^3.
    lock_in_dens (float): Lock-in density in g/cm^3.

    Returns:
    numpy array: Density profile in g/cm^3.
    """

    z0 = np.exp(ice_density * k0 * depth + np.log(rho_init / (ice_density - rho_init)))
    z1 = np.exp(ice_density * k1 * (depth - h055) / np.sqrt(accu_H2O) + np.log(rho_0 / (ice_density - rho_0)))

    density0 = ice_density * z0 / (1 + z0)
    density1 = ice_density * z1 / (1 + z1)

    density = np.where(depth < h055, density0, density1)
    density = np.where(density < lock_in_dens, density, np.nan)    
    return density

def herron_langway_model(temperature, accu_H2O, rho_init, rho_0, ice_density, lock_in_cond='COD'):
    """
    Calculate the density profile using the Herron and Langway model.

    Parameters:
    temperature (float): Temperature in degrees Celsius.
    accu_H2O (float): Accumulation rate in m H2O/yr.
    rho_init (float): Initial snow density in g/cm^3.
    rho_0 (float): Lock-in density in g/cm^3.
    ice_dens_Bader (float): Density of ice in g/cm^3 (Bader 1964).
    ice_density (float): Density of ice in g/cm^3.

    Returns:
    dict : Dictionary containing the ice equivalent thickness, thinning function, lock-in density, firn thickness, and density profile.
    numpy array: Density profile in g/cm^3.
    """
    # Other parameters
    ice_dens_Bader = (916.5 - 0.14438*temperature - 0.00015175*temperature**2) / 1000 # in g/cm^3 (Bader 1964
    accu_ice = accu_H2O / ice_dens_Bader # in m ice/yr (seems useless)
    k0 = 11*np.exp(-10160/(8.314*(temperature+273.15))) # in m/yr (Herron and Langway 1980)
    k1 = 575*np.exp(-21400/(8.314*(temperature+273.15))) # in m/yr (Herron and Langway 1980)
    h055 = 1/ice_density/k0 * (np.log(rho_0/(ice_density - rho_0)) - np.log(rho_init/(ice_density - rho_init))) # in m (Herron and Langway 1980)
    if lock_in_cond == 'COD':
        lock_in_dens = (1/ (1/(ice_dens_Bader*1000) + 6.95e-7*(temperature+273.15) -04.3e-5))/1000 # in g/cm^3 (Martinerie et al., 1994)
        close_off_dens = lock_in_dens
    else:
        close_off_dens = (1/ (1/(ice_dens_Bader*1000) + 6.95e-7*(temperature+273.15) -04.3e-5))/1000
        lock_in_dens = 1.43e-2*np.log(1/accu_H2O) + 0.783 # Witrant et al 2012
    firn_thk = np.log((ice_density - rho_0)/rho_0/(ice_density/lock_in_dens - 1)) * accu_H2O**0.5/ice_density/k1 + h055 # in m
    firn_thk_co = np.log((ice_density - rho_0)/rho_0/(ice_density/close_off_dens - 1)) * accu_H2O**0.5/ice_density/k1 + h055 # in m
    R = 8.314 # J/K/mol
    deltam = 1e-3 # kg/mol
    g = 9.81 # m/s²

    d15N = 1e3 * firn_thk * deltam * g / (R*(temperature+273.15))

    # Depth profile
    depths = np.linspace(0, 200, 201) # in m
    density = density_profile(depths, ice_density, k0, k1, h055, accu_H2O, rho_init, lock_in_dens, rho_0)

    ice_eq_thk = (np.nansum(density) + 0.5*density[0]) / ice_dens_Bader
    delta_depth = ice_eq_thk*0.732 # thinning function


    return {'k0': k0, 'k1': k1, 'h055': h055, 'ice_eq_thk': ice_eq_thk, 'delta_depth': delta_depth, 
            'lock_in_dens': lock_in_dens, 'close_off_dens': close_off_dens, 'accu_ice': accu_ice, 'firn_thk': firn_thk, 'firn_thk_co': firn_thk_co, 'ice_dens_Bader': ice_dens_Bader, 'depths': depths, 
            'density': density, 'd15N': d15N}

if __name__ == "__main__":

    # Input parameters
    temperature = -54.8 # in degrees Celsius

    site = sys.argv[1]

    if site == 'LDC':
        print(site)
        accu_H2O = 0.024 # m weq at LDC

    elif site == 'DC':
        print(site)
        accu_H2O = 0.025 # m w eq at DC 
    else:
        print('unknown site')
        sys.exit()




    # Constants
    ice_density = 0.917 # in g/cm^3
    rho_0 = 0.55 # in g/cm^3, critical density between the two densification stages
    rho_init = 0.350 #0.365 # in g/cm^3, surface density



    hl = herron_langway_model(temperature, accu_H2O, rho_init, rho_0, ice_density)

    print(site, 'Lock-in-depth = ', hl['firn_thk'])
    # Save the density profile in a csv file with a column for depths and column for density
    with open('present_density_profile_'+site+'.csv', 'w') as f:
        f.write('Depth (m),Density (kg/m^3)\n')
        for i in range(len(hl['depths'])):
            f.write(f'{hl['depths'][i]},{hl['density'][i]*1e3}\n')

