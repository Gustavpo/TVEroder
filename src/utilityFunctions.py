import numpy as np


def getTopography(nx, ny, Type, mean=None, stdev=None, dx=1.0, dy=1.0, config=None):

    if Type == 'gaussian':
        if mean is None or stdev is None:
            raise ValueError("Gaussian topography requires grid.mean and grid.stdev")
        np.random.seed(0)
        #topography = np.random.normal(1,0.5,size=(ny, nx))
        topography = np.random.normal(mean, stdev, size=(ny, nx))
    elif Type == 'flat':
        topography = np.zeros((ny,nx))
    elif Type == 'two_trough':
        topography = getTwoTroughTopography(nx, ny, dx, dy, config or {})
    else:
        raise ValueError('topography can be Type *gaussian*, *flat*, or *two_trough*')

    return topography


def getTwoTroughTopography(nx, ny, dx, dy, config):
    x = np.arange(nx) * dx
    y = np.arange(ny) * dy
    X, Y = np.meshgrid(x, y)

    center_x = config.get("trough_center_x", x[-1] / 2.0)
    start_y = config.get("trough_start_y", 0.0)
    spacing = config.get("trough_spacing", 3500.0)
    divergence_length = config.get("trough_divergence_length", 25000.0)
    width = config.get("trough_width", 700.0)
    depth_1 = config.get("trough_depth_1", 8.0)
    depth_2 = config.get("trough_depth_2", 7.0)
    roughness = config.get("trough_roughness", 0.0)
    seed = config.get("trough_seed", 0)

    downstream_distance = np.maximum(Y - start_y, 0.0)
    divergence = 1.0 - np.exp(-downstream_distance / divergence_length)
    amplitude_taper = 1.0 - np.exp(-downstream_distance / (0.25 * divergence_length))

    center_1 = center_x - 0.5 * spacing * divergence
    center_2 = center_x + 0.5 * spacing * divergence
    trough_1 = -depth_1 * amplitude_taper * np.exp(-((X - center_1) ** 2) / (2.0 * width ** 2))
    trough_2 = -depth_2 * amplitude_taper * np.exp(-((X - center_2) ** 2) / (2.0 * width ** 2))
    topography = trough_1 + trough_2

    if roughness > 0.0:
        rng = np.random.default_rng(seed)
        topography += rng.normal(0.0, roughness, size=(ny, nx))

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
