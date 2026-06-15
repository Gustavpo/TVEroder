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

def getIcethickness(dy, Ly, nx, ny, topography):

    grid_y = np.arange(0, Ly + dy, dy)

    # Generate perfectly plastic ice-sheet profile
    sigma = 1

    Hv = np.sqrt(sigma*(1+0.4)*grid_y)
    hv = np.sqrt(sigma/(1+0.4)*grid_y)
    H = np.zeros_like(topography) 
    hm = np.zeros_like(topography) 
    for i in range(nx):
        H[0:ny, i] = Hv
        hm[0:ny, i] = hv
    H = H[::-1,::-1]
    hm = hm[::-1,::-1]

    ice_thickness = hm-topography
    ice_thickness[hm==0] = 0.0
    ice_surface = ice_thickness+topography
    ice_surface[ice_thickness==0]=0
    topography = topography - 0.4*ice_thickness
    ice_thickness = ice_thickness*1.4
    
    return ice_thickness, topography
