import numpy as np

def getTopography(nx, ny, Type, mean=None, stdev=None):

    if Type == 'gaussian':
        if mean is None or stdev is None:
            raise ValueError("Gaussian topography requires grid.mean and grid.stdev")
        np.random.seed(0)
        #topography = np.random.normal(1,0.5,size=(ny, nx))
        topography = np.random.normal(mean, stdev, size=(ny, nx))
    elif Type == 'flat':
        topography = np.zeros((ny,nx))
    else:
        print('Error: topography can be Type *gaussian* or *flat*')

    return topography

def getIcethickness(dy, Ly, nx, ny, topography, rho_ice=920.0, rho_mantle=3300.0):

    if rho_ice <= 0.0:
        raise ValueError("rho_ice must be positive")
    if rho_mantle <= rho_ice:
        raise ValueError("rho_mantle must be greater than rho_ice")

    grid_y = np.arange(0, Ly + dy, dy)

    # Generate perfectly plastic ice-sheet profile
    sigma = 1
    isostatic_depression_ratio = rho_ice / rho_mantle
    ice_surface_factor = 1.0 - isostatic_depression_ratio
    # The two-step update below first computes unloaded thickness, then loads
    # the bed. This converts the final depression ratio into that preload factor.
    preload_factor = isostatic_depression_ratio / (1.0 - isostatic_depression_ratio)

    hv = np.sqrt(sigma * ice_surface_factor * grid_y)
    hm = np.zeros_like(topography) 
    for i in range(nx):
        hm[0:ny, i] = hv
    hm = hm[::-1,::-1]

    ice_thickness = hm - topography
    ice_thickness[hm == 0] = 0.0
    topography = topography - preload_factor * ice_thickness
    ice_thickness = ice_thickness * (1.0 + preload_factor)
    
    return ice_thickness, topography
