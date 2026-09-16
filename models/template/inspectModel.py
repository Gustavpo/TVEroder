#!/usr/bin/env python
# coding: utf-8

# In[1]:

import matplotlib
matplotlib.use("Agg")

import os
import sys
from pathlib import Path

project_root = Path().resolve().parents[1]
sys.path.append(str(project_root / "src"))

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.colors import SymLogNorm
from cmcrameri import cm as cmcra
import yaml
import xarray as xr

from TVEroder import getSubglacialMeltwater, getHydraulicHead
from model_io import grid_geometry_from_dataarray


# In[2]:


def get_plot_array(dataset, variable, time_index=-1):
    data = dataset[variable]
    if "time" in data.dims:
        data = data.isel(time=time_index)
    return data.values


config_path = os.environ.get("TVERODER_CONFIG_FILE", "config.yaml")
with open(config_path, "r") as f:
    config = yaml.safe_load(f)

    # Extract scalars
    grid = config["grid"]
    numerics = config["numerics"]
    params_erosion = config["TunnelEroder"]
    params_melt = config["meltwater"]
    paths = config["paths"]

topography_da = xr.open_dataarray('input/input_topography.nc').load()
icethickness_da = xr.open_dataarray('input/input_icethickness.nc').load()
D15_da = xr.open_dataarray(Path("input") / paths["input_D15"]).load()
topography = topography_da.values
icethickness = icethickness_da.values
D15 = D15_da.values

# --- GRID PARAMETERS ---
geometry = grid_geometry_from_dataarray(topography_da)
dx = geometry.dx
dy = geometry.dy
Lx = geometry.Lx
Ly = geometry.Ly
nx = geometry.nx
ny = geometry.ny

# --- TUNNEL ERODER PHYSICS ---
K1      = params_erosion["K1"]
K2      = params_erosion["K2"]
rho_s   = params_erosion["rho_s"]
f_cc    = params_erosion["f_cc"]
k       = params_erosion["k"]
flow_router_tunnel = params_erosion["FlowRouter"]

# --- MELTWATER PHYSICS ---
basal_melt = xr.open_dataarray("input/input_bmeltrate.nc").values

# --- NUMERICAL PARAMETERS ---
nsteps = numerics["nsteps"]
dt = numerics["dt"]
output_dir = Path(paths.get("output_folder", "output"))
inspection_dir = output_dir / "inspection"
inspection_dir.mkdir(parents=True, exist_ok=True)

# --- GET INITIAL HYDRAULIC POTENTIAL ---
initial_phi, initial_hhead = getHydraulicHead(icethickness, topography, k)
s_hhead = np.gradient(initial_hhead, dy, dx)

# --- GET INITIAL SUBGLACIAL DISCHARGE ---

meltwater_input = xr.open_dataarray("input/input_smeltrate.nc").values

subglacial_water_flux, initial_subglacial_discharge = getSubglacialMeltwater(nx, ny, Lx, Ly, 
                                                          basal_melt, meltwater_input,
                                                          icethickness, initial_phi, 
                                                          flow_router_tunnel,
                                                          grid.get("mask_ice_free_cells", False))

printflag = True
if printflag == True:
    print('Grid settings:')
    print('X length (km) = ',Lx/1000)
    print('Y length (km) = ',Ly/1000)
    print('#X points, nx = ',nx)
    print('#Y points, ny = ',ny)
    print('X spacing, dx (m) = ',dx)
    print('Y spacing, dy (m) = ',dy)
    print('------------------------')
    print('Parameters:')
    print('D15 range (m) = ',np.nanmin(D15), 'to', np.nanmax(D15))
    print('Flow router = ',flow_router_tunnel)
    print('Basal melt rate range (m/s) = ',np.nanmin(basal_melt), 'to', np.nanmax(basal_melt))
    print('Surface input type = ',params_melt["surface_input_type"])
    print('------------------------')
    print('Number of time steps = ',nsteps)
    print('dt [s] = ',dt)


# In[3]:


fig, ax = plt.subplots(1, 4, figsize=(20, 10))

im = ax[0].imshow(topography, cmap=cmcra.batlowK, interpolation='none')
fig.colorbar(im, ax=ax[0], label='', fraction=0.15, pad=0.1)
ax[0].set_title('Input topography')
ax[0].set_xlabel('')
ax[0].set_ylabel('')
ax[0].axis('on')

im = ax[1].imshow(icethickness, cmap=cmcra.oslo, interpolation='none')
fig.colorbar(im, ax=ax[1], label='', fraction=0.15, pad=0.1)
ax[1].set_title('Ice thickness')
ax[1].set_xlabel('')
ax[1].set_ylabel('')
ax[1].axis('on')

#im = ax[2].imshow(s_hhead[0], cmap=cmcra.lipari, interpolation='none')
#im = ax[2].imshow(
#    s_hhead[0],
#    cmap=cmcra.lipari,
#    norm=LogNorm(vmin=s_hhead[0].min(), vmax=s_hhead[0].max()),
#    interpolation='none'
#)
vmax = np.nanmax(np.abs(s_hhead[0]))
im = ax[2].imshow(
    s_hhead[0],
    cmap=cmcra.lipari,
    norm=SymLogNorm(linthresh=1e-2, vmin=-vmax, vmax=vmax),
    interpolation='none'
)
fig.colorbar(im, ax=ax[2], label='', fraction=0.15, pad=0.1)
#contours = ax[2].contour(initial_phi, colors='white', linewidths=0.5)
ax[2].set_title('Initial slope of hydraulic head')
ax[2].set_xlabel('')
ax[2].set_ylabel('')
ax[2].axis('on')


im = ax[3].imshow(initial_subglacial_discharge, cmap=cmcra.glasgow, interpolation='none')
fig.colorbar(im, ax=ax[3], label='', fraction=0.15, pad=0.1)
ax[3].set_title('Initial subglacial discharge')
ax[3].set_xlabel('')
ax[3].set_ylabel('')
ax[3].axis('on')

plt.savefig(inspection_dir / "input_overview.png", dpi=300, bbox_inches="tight")
plt.close(fig)



# In[4]:


output = xr.open_dataset(output_dir / 'outputfile.nc')
if "time" in output.dims:
    print(f"Inspecting final output time step: {output.sizes['time'] - 1}")
erosion_rate           = get_plot_array(output, "erosion_rate")
deposition_rate        = get_plot_array(output, "deposition_rate")
net_change             = get_plot_array(output, "net_change")
erosion_depth          = get_plot_array(output, "erosion_depth")
subglacial_discharge   = get_plot_array(output, "subglacial_discharge")
slope                  = get_plot_array(output, "slope")
width                  = get_plot_array(output, "width")


fig, ax = plt.subplots(1, 5, figsize=(24, 4.8), constrained_layout=True)

plots = [
    (erosion_rate, "Erosion rate"),
    (deposition_rate, "Deposition rate"),
    (net_change, "Net erosion rate"),
    (width, "Width"),
    (erosion_depth, "Erosion depth"),
]

for a, (data, title) in zip(ax, plots):
    im = a.imshow(data, cmap=cmcra.batlowK, interpolation='none', aspect='equal')
    cbar = fig.colorbar(im, ax=a, shrink=0.8, pad=0.02)
    cbar.ax.tick_params(labelsize=8)

    a.set_title(title, fontsize=11)
    a.set_xticks([])
    a.set_yticks([])

plt.savefig(inspection_dir / "output_maps.png", dpi=300, bbox_inches="tight")
plt.close(fig)


# In[6]:


x = slope.ravel()
yE = erosion_rate.ravel()
yD = deposition_rate.ravel()
yN = net_change.ravel()

# Common mask: ensure valid values for all plots
mask = (
    (x > 0) &
    np.isfinite(x) &
    np.isfinite(yE) &
    np.isfinite(yD) &
    np.isfinite(yN) #&
#    (yD > 0)   # required for log-log plot
)

fig, ax = plt.subplots(1, 3, figsize=(20, 10))

# --- Plot 0: Erosion ---
ax[0].loglog(x[mask], yE[mask], 'o', markersize=3)
ax[0].set_title('Slope vs. Erosion rate')
ax[0].set_xlabel('S')
ax[0].set_ylabel('E')
ax[0].axis('on')

# --- Plot 1: Deposition ---
ax[1].loglog(x[mask], yD[mask], 'o', markersize=3)
ax[1].set_title('Slope vs. Deposition rate')
ax[1].set_xlabel('S')
ax[1].set_ylabel('D')
ax[1].axis('on')

# --- Plot 2: Net change ---
ax[2].plot(x[mask], yN[mask], 'o', markersize=3)
ax[2].set_xscale('log')
ax[2].set_yscale('symlog', linthresh=1e-6)
ax[2].set_title('Slope vs. Net erosion')
ax[2].set_xlabel('S')
ax[2].set_ylabel('Enet')

plt.savefig(inspection_dir / "slope_response.png", dpi=300, bbox_inches="tight")
plt.close(fig)


# In[ ]:
