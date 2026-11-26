# hl_sensitivity_test.py

import herron_langway as hl
import matplotlib.pyplot as plt
import numpy as np
import matplotlib as mpl

mpl.rcParams['font.size']=14


# Constants
ice_density = 0.917 # g/cm^3
rho_0 = 0.55 # g/cm^3


# Reference values of the inputs parameters
accu_H2O = 0.0322 # m weq/yr
rho_init = 0.304 # g/cm^3
temperature = -54.8 # °C

# Range of tested input parameters
rho_inits = np.linspace(0.2, 0.4, 10) # in g/cm^3
accus_H2O = np.linspace(0.025, 0.040, 10) # in m H2O/yr
temperatures = np.linspace(-60, -50, 10) # in °C

density_profiles_DC = []
firn_thickness = []
firn_thickness_co = []
lid = []
cod = []

# Prepare the figure
fig, axes = plt.subplots(2,3,figsize=(16,11), sharey='row')
axes = axes.flatten()
colormap = plt.cm.autumn



#------------ TEMPERATURE ------------
for temperature in temperatures:
    hlt = hl.herron_langway_model(temperature, accu_H2O, rho_init, rho_0, ice_density, lock_in_cond='LID')
    density_profiles_DC.append(hlt['density'])
    firn_thickness.append(hlt['firn_thk'])
    firn_thickness_co.append(hlt['firn_thk_co'])
    lid.append(hlt['lock_in_dens'])
    cod.append(hlt['close_off_dens'])



# Normalize the surface density values to the range [0, 1]
norm = plt.Normalize(vmin=temperatures.min(), vmax=temperatures.max())
normalized_indices = norm(temperatures)

# Plot each density profile with a color from the colormap
for i, profile in enumerate(density_profiles_DC):
    color = colormap(normalized_indices[i])
    axes[0].plot(profile, hlt['depths'], color=color, label=f'Profile {i+1}', linewidth=.75, linestyle='-')
    axes[0].scatter(lid[i], firn_thickness[i], color=color)
    axes[0].scatter(cod[i], firn_thickness_co[i], color=color, marker='^')

# Add a colorbar
scalar_mappable = plt.cm.ScalarMappable(cmap=colormap, norm=norm)
scalar_mappable.set_array([])
cbar = fig.colorbar(scalar_mappable, ax=axes[0], fraction=0.036, pad=0.09, label=r'Temperature (°C)', location='top')

# Add labels and title
a,b = axes[0].get_xlim()
c3 = (a+b)/2
axes[0].text(c3, 150, '(a)', ha='center', va='center', fontsize=16, color='k', bbox=dict(facecolor='white', edgecolor='k'))

axes[0].invert_yaxis()  # Invert y-axis to show depth increasing downwards
axes[0].set_ylabel('Depth (m)')
axes[0].set_xlabel(r'Density (g/cm$^3$)')
axes[0].grid(True)

axes[3].plot(temperatures, firn_thickness, '-o', label='COD')
axes[3].plot(temperatures, firn_thickness_co, '-^', label='LID')
a,b = axes[3].get_xlim()
c3 = (a+b)/2
axes[3].text(c3, 154, '(b)', ha='center', va='center', fontsize=16, color='k', bbox=dict(facecolor='white', edgecolor='k'))

axes[3].set_xlabel('Temperature (°C)')
axes[3].set_ylabel('Firn thickness (m)')
axes[3].invert_yaxis()  # Invert y-axis to show depth increasing downwards
axes[3].grid()
axes[3].legend()

# Reset temperature for the next sensitivity test
temperature = -54.8 # in degrees Celsius

density_profiles_DC = []
firn_thickness = []
firn_thickness_co = []
lid=[]
cod = []

# ------------ DENSITY ------------
for rho_init in rho_inits:
    hlr = hl.herron_langway_model(temperature, accu_H2O, rho_init, rho_0, ice_density, lock_in_cond='LID')
    density_profiles_DC.append(hlr['density'])
    firn_thickness.append(hlr['firn_thk'])
    firn_thickness_co.append(hlr['firn_thk_co'])
    lid.append(hlr['lock_in_dens'])
    cod.append(hlr['close_off_dens'])


axes[5].plot(rho_inits*1e3, firn_thickness, '-o', label='Firn thickness')
axes[5].plot(rho_inits*1e3, firn_thickness_co, '-^', label='Firn thickness')
a,b = axes[5].get_xlim()
c3 = (a+b)/2
axes[5].text(c3, 154, '(f)', ha='center', va='center', fontsize=16, color='k', bbox=dict(facecolor='white', edgecolor='k'))

axes[5].set_xlabel('Surface density (kg/m³)')
axes[5].invert_yaxis()  # Invert y-axis to show depth increasing downwards
axes[5].grid()


# Normalize the surface density values to the range [0, 1]
norm = plt.Normalize(vmin=rho_inits.min()*1e3, vmax=rho_inits.max()*1e3)
normalized_indices = norm(rho_inits*1e3)

# Plot each density profile with a color from the colormap
for i, profile in enumerate(density_profiles_DC):
    color = colormap(normalized_indices[i])
    axes[2].plot(profile, hlr['depths'], color=color, label=f'Profile {i+1}', linewidth=.75, linestyle='-')
    axes[2].scatter(lid[i], firn_thickness[i], color=color)
    axes[2].scatter(cod[i], firn_thickness_co[i], color=color, marker='^')

# Add a colorbar
scalar_mappable = plt.cm.ScalarMappable(cmap=colormap, norm=norm)
scalar_mappable.set_array([])
cbar = fig.colorbar(scalar_mappable, ax=axes[2], fraction=0.036, pad=0.09, label=r'Surface density (kg/m³)', location='top')

# Add labels and title
a,b = axes[2].get_xlim()
c3 = (a+b)/2
axes[2].text(c3, 150, '(e)', ha='center', va='center', fontsize=16, color='k', bbox=dict(facecolor='white', edgecolor='k'))

axes[2].invert_yaxis()  # Invert y-axis to show depth increasing downwards
axes[2].set_xlabel(r'Density (g/cm$^3$)')
axes[2].grid(True)



# ------------ ACCU ------------
# Reset rho_init for the next sensitivity test
rho_init = 0.304 # in g/cm^3

density_profiles_DC = []
firn_thickness = []
firn_thickness_co = []
lid = []
cod = []
for accu_H2O in accus_H2O:
    hla = hl.herron_langway_model(temperature, accu_H2O, rho_init, rho_0, ice_density, lock_in_cond='LID')
    density_profiles_DC.append(hla['density'])
    firn_thickness.append(hla['firn_thk'])
    firn_thickness_co.append(hla['firn_thk_co'])
    lid.append(hla['lock_in_dens'])
    cod.append(hla['close_off_dens'])

# Plot firn_thk vs. rho_init

axes[4].plot(accus_H2O*1e3, firn_thickness, '-o', label='Firn thickness')
axes[4].plot(accus_H2O*1e3, firn_thickness_co, '-^')
a,b = axes[4].get_xlim()
c3 = (a+b)/2
axes[4].text(c3, 154, '(d)', ha='center', va='center', fontsize=16, color='k', bbox=dict(facecolor='white', edgecolor='k'))

axes[4].set_xlabel('Accumulation (kg/m²/yr)')
axes[4].invert_yaxis()  # Invert y-axis to show depth increasing downwards
axes[4].grid()


# Normalize the surface density values to the range [0, 1]
norm = plt.Normalize(vmin=accus_H2O.min()*1e3, vmax=accus_H2O.max()*1e3)
normalized_indices = norm(accus_H2O*1e3)

# Plot each density profile with a color from the colormap
for i, profile in enumerate(density_profiles_DC):
    color = colormap(normalized_indices[i])
    axes[1].plot(profile, hla['depths'], color=color, label=f'Profile {i+1}', linewidth=.75, linestyle='-')
    axes[1].scatter(lid[i], firn_thickness[i], color=color)
    axes[1].scatter(cod[i], firn_thickness_co[i], color=color)


# Add a colorbar
scalar_mappable = plt.cm.ScalarMappable(cmap=colormap, norm=norm)
scalar_mappable.set_array([])
cbar = fig.colorbar(scalar_mappable, ax=axes[1], fraction=0.036, pad=0.09, label=r'Accumulation (kg/m²/yr)', location='top')

# Add labels and title
a,b = axes[1].get_xlim()
c3 = (a+b)/2
axes[1].text(c3, 150, '(c)', ha='center', va='center', fontsize=16, color='k', bbox=dict(facecolor='white', edgecolor='k'))

axes[1].invert_yaxis()  # Invert y-axis to show depth increasing downwards
axes[1].set_xlabel(r'Density (g/cm$^3$)')
axes[1].grid(True)
plt.tight_layout()
plt.savefig('hl_sensitivity.pdf', bbox_inches='tight')
