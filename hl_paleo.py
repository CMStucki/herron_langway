# hl_paleo.py

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import herron_langway as hl
from zenodo_get import download

mpl.rcParams['font.size']=14


# download the input data files from zenodo 
download(
    record_or_doi="https://doi.org/10.5281/zenodo.23373244",
    file_glob="*_model_input.csv",
)


LDC_input = np.loadtxt('LDC_model_input.csv', delimiter=',')
LDC_age = LDC_input[:,1] * 1e-3 # Conversion yr to kyr
LDC_temp = LDC_input[:,2] - 54.8 # Temp difference to present day + present day temperature
LDC_accu = LDC_input[:,3] * 0.917e-2 # cm ice/yr to m w. eq/yr
LDC_rho_surf = 0.350 # g/cm³


DC_input = np.loadtxt('EDC_model_input.csv', delimiter=',')
DC_age = DC_input[:,1] * 1e-3 # Conversion yr to kyr
DC_temp = DC_input[:,2] - 54.8 # Temp difference to present day + present day temperature
DC_accu = DC_input[:,3] * 0.917e-2 # cm ice/yr to m w. eq/yr
DC_rho_surf = 0.350 # g/cm³


# Constants
ice_density = 0.917 # in g/cm^3
rho_0 = 0.55 # in g/cm^3


# Model runs : iterate coll to the herron_langway_model function for each point of the input scenario

# First temperature scenario with isotope reconstruction (Landais et al. 2021)

LDC12_LID_out = []
for i in range(len(LDC_age)):
    out = hl.herron_langway_model(LDC_temp[i], LDC_accu[i], LDC_rho_surf, rho_0, ice_density)
    LDC12_LID_out.append(out["firn_thk_li"])


DC12_LID_out = []
for i in range(len(DC_age)):
    out = hl.herron_langway_model(DC_temp[i], DC_accu[i], DC_rho_surf, rho_0, ice_density)
    DC12_LID_out.append(out["firn_thk_li"])

# Second temperature scenario with halved temperature diffence to present

LDC6_temp = LDC_input[:,2]/2 - 54.8
DC6_temp = DC_input[:,2]/2 - 54.8

LDC6_LID_out = []
for i in range(len(LDC_age)):
    out = hl.herron_langway_model(LDC6_temp[i], LDC_accu[i], LDC_rho_surf, rho_0, ice_density)
    LDC6_LID_out.append(out["firn_thk_li"])


DC6_LID_out = []
for i in range(len(DC_age)):
    out = hl.herron_langway_model(DC6_temp[i], DC_accu[i], DC_rho_surf, rho_0, ice_density)
    DC6_LID_out.append(out["firn_thk_li"])

# Save outputs

header = 'Age (yrBP), LID (m)'
LDC12 = np.column_stack((LDC_age*1e3, LDC12_LID_out))
np.savetxt('LDC_12degrees_LID.csv', LDC12, header=header, delimiter=',')
LDC6_LID = np.column_stack((LDC_age*1e3, LDC6_LID_out))
np.savetxt('LDC_6degrees_LID.csv', LDC6_LID, header=header, delimiter=',')

DC12 = np.column_stack((DC_age*1e3, DC12_LID_out))
np.savetxt('DC_12degrees_LID.csv', DC12, header=header, delimiter=',')
DC6_LID = np.column_stack((DC_age*1e3, DC6_LID_out))
np.savetxt('DC_6degrees_LID.csv', DC6_LID, header=header, delimiter=',')