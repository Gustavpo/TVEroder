import numpy as np
from scipy.spatial import Voronoi, KDTree
from scipy.ndimage import convolve, label, sum as nd_sum
from shapely.geometry import Polygon, Point
from rtree import index
import gc

import matplotlib.pyplot as plt
from cmcrameri import cm as cmcra

import networkx as netx
from scipy.ndimage import binary_dilation, generate_binary_structure
from skimage.morphology import medial_axis, skeletonize
from scipy.spatial import cKDTree
from scipy.interpolate import interp2d
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator
import cv2

from scipy.ndimage import distance_transform_edt
from scipy.ndimage import maximum_filter
from scipy.interpolate import RBFInterpolator
from scipy.interpolate import splprep, splrep, splev, BSpline
from scipy.integrate import quad
from scipy.interpolate import UnivariateSpline
from scipy.stats import mode

import fastscapelib as fs

import time

import warnings
warnings.filterwarnings('ignore')


def SubglacialMeltwater(bmr, smr, nx, ny, dx, dy, xmin, xmax, ymin, ymax, density, moulin_threshold, ice_thickness, phi, flow_graph):
    
    """
    Calculates the Subglacial Meltwater flux using a uniform basal melt rate and surface melt routed through moulins

    Args:
        bmr: basal melt rate [m/yr]
        smr: surface melt rate [m/yr]
        nx: number of grid points in x [m]
        ny: number of grid points in y [m]
        dx: grid spacing in x [m]
        dy: ngrid spacing in y [m]
        xmin: minimum x value [m]
        xmax: maximum x value [m]
        ymin: minimum y value [m]
        ymax: maximum y value [m]
        density: moulin density [moulins/km^2]
        moulin_threshold: ice thickness for which moulins will no longer be present [m]
        ice_thickness: ice thickness grid [m]
        flow_graph: flow graph from fastscape for flow routing

    Returns:
        subglacial_water_flux: water entering cells [m/yr]
        subglacial_discharge: subglacial water discharge [m^3/s]
    """
    
    # Calculate the total area of the grid in square kilometers
    Lx = xmax-xmin
    Ly = ymax-ymin
    total_area = Lx * Ly * 1e-6 
    
    input_grid_x = np.arange(xmin, xmax + dx, dx)
    input_grid_y = np.arange(ymin, ymax + dy, dy)
    grid_x, grid_y = np.meshgrid(input_grid_x, input_grid_y)
    grid_points = np.vstack([grid_x.ravel(), grid_y.ravel()]).T
    
    # Calculate the number of points based on the desired density
    num_points = int(total_area * density)  # Convert square meters to square kilometers
    
    np.random.seed(0) 
    # Randomly sample points within the grid area
    random_x = np.random.uniform(xmin, xmax, num_points)
    random_y = np.random.uniform(ymin, ymax, num_points)
    
    random_points = np.vstack([random_x, random_y]).T  # Random points (num_points, 2)

    # Build a k-d tree with the grid points
    tree = KDTree(grid_points)

    # Query the tree to find the closest grid point for each random point
    _, closest_indices = tree.query(random_points)

    # Extract the closest grid points using the found indices
    closest_grid_points = grid_points[closest_indices]

    # Use np.unique to remove duplicate grid points
    # axis=0 means we are checking for duplicates row-wise
    closest_grid_points = np.unique(closest_grid_points, axis=0)
    
    # Generate Voronoi diagram
    vor = Voronoi(closest_grid_points)

    # Filter out open Voronoi cells and calculate their areas
    voronoi_areas = []
    for region in vor.regions:
        if -1 not in region and len(region) > 0:
            vertices = vor.vertices[region]
            # Check if any vertex is outside the domain grid
            if (vertices[:, 0] < xmin).any() or (vertices[:, 0] > xmax).any() or \
                    (vertices[:, 1] < ymin).any() or (vertices[:, 1] > ymax).any():
                continue
            # Shoelace formula to calculate polygon area
            x = vertices[:, 0]
            y = vertices[:, 1]
            area = 0.5 * np.abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))
            voronoi_areas.append(area)
    
    # Assign area values to the target grid
    area_grid = np.zeros((ny, nx))
    for point, area in zip(random_points, voronoi_areas):
        grid_x = int((point[0] - xmin) / dx)
        grid_y = int((point[1] - ymin) / dy)
        if 0 <= grid_x < nx and 0 <= grid_y < ny:
            area_grid[grid_y, grid_x] = area / (dx*dy)
        
    voronoi_melt = area_grid*smr#*100
    voronoi_melt[ice_thickness==0] = 0.0
    voronoi_melt[ice_thickness>moulin_threshold] = 0.0
    
    #remove edges
    edge = 50
    voronoi_melt[:edge, :] = 0  # Set top 10 rows to zero
    voronoi_melt[-edge:, :] = 0  # Set bottom 10 rows to zero
    voronoi_melt[:, :edge] = 0  # Set left 10 columns to zero
    voronoi_melt[:, -edge:] = 0  # Set right 10 columns to zero
    subglacial_water_flux = voronoi_melt+bmr #should be L/T (m/yr)
    
    grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)
    #flow_graph = fs.FlowGraph(grid, [fs.MultiFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()]) #, fs.MultiFlowRouter()
    #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()]) #, fs.MultiFlowRouter()
    flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()]) #, fs.MultiFlowRouter()

    
    subglacial_flow = flow_graph.update_routes(phi)    
    discharge = flow_graph.accumulate(subglacial_water_flux)
    
    subglacial_discharge = discharge/(365.25*24*60*60)
    subglacial_discharge[ice_thickness==0] = 0.0
    #subglacial_discharge[subglacial_discharge<0.01] = 0.0
    subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0
    
    return subglacial_water_flux, subglacial_discharge    

def SubglacialMeltwaterSingleMoulin(bmr, nx, ny, dx, dy, xmin, xmax, ymin, ymax, moulin_melt, ice_thickness, phi, flow_graph):
    
    """
    Calculates the Subglacial Meltwater flux using a uniform basal melt rate and surface melt routed through moulins

    Args:
        nx: number of grid points in x [m]
        ny: number of grid points in y [m]
        dx: grid spacing in x [m]
        dy: ngrid spacing in y [m]
        xmin: minimum x value [m]
        xmax: maximum x value [m]
        ymin: minimum y value [m]
        ymax: maximum y value [m]
        moulin_melt: single moulin melt rate grid
        ice_thickness: ice thickness grid [m]
        flow_graph: flow graph from fastscape for flow routing

    Returns:
        subglacial_water_flux: water entering cells [m/yr]
        subglacial_discharge: subglacial water discharge [m^3/s]
    """
    Lx = xmax-xmin
    Ly = ymax-ymin

    subglacial_water_flux = moulin_melt+bmr #should be L/T (m/yr)
    
    grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)
    #flow_graph = fs.FlowGraph(grid, [fs.MultiFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()]) #, fs.MultiFlowRouter()
    flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()]) #, fs.MultiFlowRouter()
    #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()]) #, fs.MultiFlowRouter()

    
    subglacial_flow = flow_graph.update_routes(phi)    
    discharge = flow_graph.accumulate(subglacial_water_flux)
    
    subglacial_discharge = discharge/(365.25*24*60*60)
    subglacial_discharge[ice_thickness==0] = 0.0
    #subglacial_discharge[subglacial_discharge<0.01] = 0.0
    subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0
    
    return subglacial_water_flux, subglacial_discharge    

def mark_tunnel_cells(grid, min_discharge):
    
    """
    Finds canal cells

    Args:
        grid: discharge grid to ude for calculation
        min_discharge: threshold for discharge gradient to define canals

    Returns:
        canal_grid: grid with canals
    """ 
    
    # Define the kernel for convolution
    kernel = np.array([[1, 1, 1], [1, 0, 1], [1, 1, 1]])

    # Perform convolution on the grid to calculate the maximum neighbor value
    max_neighbors = convolve(grid, kernel, mode='constant', cval=0)

    # Create channel_grid using vectorized NumPy operations
    canal_grid = np.zeros_like(grid, dtype=int)
    canal_grid[1:-1, 1:-1] = np.where((grid[1:-1, 1:-1] > min_discharge) & (max_neighbors[1:-1, 1:-1] > 0), 1, 0)
    
    # Perform convolution to find cells where all neighbors are zero
    neighbor_sum = convolve((grid > 0).astype(int), kernel, mode='constant', cval=0)

    # Set canal cells to zero where all neighbors are zero (neighbor sum == 0)
    canal_grid[neighbor_sum == 0] = 0
    
    # Label connected components in the canal grid
    labeled_canal_grid, num_features = label(canal_grid, structure=np.ones((3, 3)))  # 8-connected components

    # Count the size of each connected component
    component_sizes = nd_sum(canal_grid, labeled_canal_grid, index=np.arange(1, num_features + 1))

    # Find components with fewer than 10 cells
    small_components = np.where(component_sizes < 10)[0] + 1  # +1 to match component labels

    # Remove components with fewer than 10 connected cells
    for component in small_components:
        canal_grid[labeled_canal_grid == component] = 0

    return canal_grid
    

def find_closest_points(X, XQ, Y, YQ, grid, multilayergrid):
    """
    Finds closest low-res (XQ, YQ) points for high-res points in (X, Y) where grid == 1.
    Also returns a low-res binary grid showing which (XQ, YQ) points were used.

    Parameters:
        X, Y     : High-res meshgrid arrays (same shape)
        XQ, YQ   : Low-res meshgrid arrays (same shape)
        grid     : Binary mask (same shape as X and Y)

    Returns:
        indices_grid : High-res grid (same shape as X/Y), where each value is the flat index
                       of the closest (XQ, YQ) point, or 0 where grid == 0.
        reverse_grid : Low-res binary grid (same shape as XQ/YQ), where 1 means this coarse
                       cell was used as a closest point to some fine grid point.
    """
    points = np.column_stack((X.ravel(), Y.ravel()))
    values = grid.ravel()
    grid_lo = griddata(points, values, (XQ, YQ), method='nearest')
    grid_lo[grid_lo>0] = 1
    
    # Flatten low-res meshgrid
    #XQ_flat = XQ.ravel()
    #YQ_flat = YQ.ravel()
    #coarse_points = np.column_stack((XQ_flat, YQ_flat))

    # Build spatial tree from low-res grid
    #tree = cKDTree(coarse_points)

    # Extract positions of interest from high-res grid
    #idx_interest = np.where(grid)
    #fine_points = np.column_stack((X[idx_interest], Y[idx_interest]))

    # Find closest coarse point for each fine point
    #_, closest_indices = tree.query(fine_points)

    # Build high-res output grid with flat indices (+1 to keep 0 as "unused")
    #indices_grid = np.zeros_like(X, dtype=int)
    #indices_grid[idx_interest] = closest_indices + 1

    # Build low-res binary mask: mark used coarse cells
    #reverse_grid = np.zeros_like(XQ, dtype=int)
    #reverse_grid.flat[np.unique(closest_indices)] = 1

    return indices_grid, reverse_grid

def get_active_layers(erosion_grid, indices_grid, multilayergrid):
    """
    Determines the active layer index for each high-res grid cell based on erosion depth.
    
    Parameters:
        erosion_grid  : High-res grid with erosion depth values.
        indices_grid  : High-res grid with flat indices (1-based) into low-res multilayergrid.
        multilayergrid: List or array of 2D low-res depth grids (shape: [38, H, W]).
    
    Returns:
        layer_grid : High-res grid of same shape as erosion_grid, containing active layer index.
                     0 where erosion depth is zero (i.e., not a point of interest).
    """
    # Prepare output grid
    layer_grid = np.zeros_like(erosion_grid, dtype=int)
    
    # Flatten multilayergrid into shape (n_layers, n_points)
    n_layers = len(multilayergrid)
    H, W = multilayergrid[0].shape
    n_total = H * W

    # Stack all layers into one array for fast access
    layer_stack = np.stack([layer.ravel() for layer in multilayergrid])  # shape: (n_layers, n_total)

    # Find indices where we have data
    idx_interest = np.where(indices_grid > 0)
    flat_indices = indices_grid[idx_interest] - 1  # Convert to 0-based flat index

    erosion_values = erosion_grid[idx_interest]

    # For each point of interest, find which layer contains the erosion depth
    for i, (flat_idx, erosion) in enumerate(zip(flat_indices, erosion_values)):
        depth_column = layer_stack[:, flat_idx]  # shape: (n_layers,)
        
        # Find first layer where erosion ≤ depth
        layer_idx = np.argmax(erosion <= depth_column)
        
        # If erosion > all depths, assign the bottom layer
        if erosion > depth_column[-1]:
            layer_idx = n_layers - 1
        
        layer_grid[idx_interest[0][i], idx_interest[1][i]] = layer_idx

    return layer_grid

def calculate_K1(erosion_depth, multilayergrid, potential_tunnels, erodibility_index, K1_types):
    
    """
    Finds the erosion coefficient K1 for the QUASI model given an erosion depth grid

    Args:
        grid: grid with potential tunnel valleys
        multilayergrid: grid with all hydrofacies

    Returns:
        K1: erosion coefficient
    """ 
    eroded_topography = multilayergrid[0]-erosion_depth
    mask = multilayergrid > eroded_topography

    eroded_layers = np.sum(mask, axis=0).astype(float)
    eroded_layers[potential_tunnels == 0] = 0.0
    eroded_layers[np.isnan(multilayergrid[0])] = np.nan
    valid_mask = np.isfinite(eroded_layers) 

    K1 = np.full(eroded_layers.shape, np.nan, dtype=float)
    int_indices = eroded_layers[valid_mask].astype(int)
    intermediate_index = erodibility_index[int_indices] - 1
    K1[valid_mask] = K1_types[intermediate_index]
    
    return K1

    

def TunnelEroder(min_discharge, canal_ratio, initial_depth, runtime, K1, K2, D15, rho_s, f_cc, phi, nx, ny, dx, dy, xmin, xmax, ymin, ymax, subglacial_water_flux, subglacial_discharge, topo, ice_thickness):
    
    """
    Itteratively calculates the canal depth using the steady state erosion equation from Walter & Fowler 1994 but doing so using less ram than CanalEroder2 

    Args:
        min_discharge: threshold for discharge gradient to define canals
        canal_ratio: ratio between depth and width (width/depth)
        initial_depth: initial depth [m]
        K1: erosion constant [m/s]
        K2: deposition constant [m/s]
        D15: 15th-percentile grain size distribution 
        rho_s: sediment density [kg/m^3]
        f_cc: channel roughness parameter
        phi: hydraulic potential [Pa]
        dx: grid spacing in x [m]
        dy: ngrid spacing in y [m]
        subglacial_water_flux: water entering cells [m/yr]
        subglacial_discharge: subglacial water discharge [m^3/s]
        topo: topography grid [m]
        ice_thickness: ice thickness grid [m]

    Returns:
        canal_depth: total erosion depth [m]
    """ 
    Lx = xmax-xmin
    Ly = ymax-ymin
    
    subglacial_canals = mark_tunnel_cells(subglacial_discharge,min_discharge)
    subglacial_canals = subglacial_canals.astype(float)
    canal_width = initial_depth*canal_ratio
    
    alpha_cc = (canal_width/initial_depth)**3 #channel geometry correction factor
    mu_water = 1.78*1e-3 #viscosity of water
    c_bar = 1500/1000000 # mass fraction
    m = 0.025
    rho_water = 1000
    g = 9.8
    k = 0.925
    rho_ice = 920
    s2day = 60*60*24
    
    canal_S = initial_depth*canal_width*np.pi/4
    phi_slope_x, phi_slope_y = np.gradient(phi, dx, dy)
    phi_slope = np.sqrt(phi_slope_x**2 + phi_slope_y**2)
    del phi_slope_x, phi_slope_y
    Qmax = 2*(np.pi/2)**(1/3)*canal_S**(4/3)*(1/m)*np.sqrt(phi_slope/(rho_water*g))
    del phi_slope

    subglacial_discharge_limited = np.clip(subglacial_discharge, None, Qmax)
    
    u_s = subglacial_discharge_limited/canal_S*subglacial_canals
    del subglacial_discharge_limited
    
    ss_cc = 1/8*f_cc*rho_water*u_s #channel bed shear stress
    ss_k = 0.025*D15*g*(rho_s-rho_water) #critical shear stress at base of channel
    v_s = D15**2*(2*g*(rho_s-rho_water)/(9*mu_water)) #mean settling sediment velocity
    
    ss_diff = np.maximum(ss_cc - ss_k, 0)
    
    # Calculate erosion_rate
    erosion_rate = K1 * (v_s / alpha_cc) * (ss_diff / (g * (rho_s - rho_water) * D15)) ** 1.5    
    deposition_rate = K2*v_s/alpha_cc*c_bar*np.sqrt(g*D15*(rho_s-rho_water)/ss_cc)
    
    erosion_rate[np.isnan(erosion_rate)] = 0
    erosion_rate[np.isinf(erosion_rate)] = 0
    deposition_rate[np.isnan(deposition_rate)] = 0
    deposition_rate[np.isinf(deposition_rate)] = 0
    canal_depth = subglacial_canals*(erosion_rate-deposition_rate)*s2day
    canal_width = subglacial_canals*5
    canal_S = canal_depth*canal_width*np.pi/2
    alpha_cc = np.zeros_like(topo)
    
    topo_ero = topo
    
    grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)
    #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter()]) #, fs.MultiFlowRouter()    
    #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()]) #, fs.MultiFlowRouter()    

    num = 0
    
    start = time.time()
    while num <= runtime:            
        
        if num > 0:
            canal_depth += ((erosion_rate-deposition_rate)*s2day)
        else:
            canal_depth = subglacial_canals*initial_depth
        canal_depth[canal_depth<0] = 0
        maximum_depth = dx/canal_ratio*dx*np.pi/(4*dx)
        canal_depth[canal_depth>=maximum_depth] = maximum_depth 
        if num > 30:
            topo_ero[canal_depth*canal_ratio<dx] = topo[canal_depth*canal_ratio<dx]-(canal_depth[canal_depth*canal_ratio<dx]*canal_depth[canal_depth*canal_ratio<dx]*canal_ratio*np.pi/(4*dx))
            topo_ero[canal_depth*canal_ratio>dx] = topo[canal_depth*canal_ratio>dx]-(canal_depth[canal_depth*canal_ratio>dx]*dx*np.pi/(4*dx))

                
        phi = rho_water*g*topo_ero + k*rho_ice*g*ice_thickness
        phi[ice_thickness==0] = 0.0
        phi_slope_x, phi_slope_y = np.gradient(phi, dx, dy)
        phi_slope = np.sqrt(phi_slope_x**2 + phi_slope_y**2)
        phi_slope_x = None
        phi_slope_y = None
        Qmax = 2*np.pi/2**(1/3)*(canal_depth*canal_depth*canal_ratio*np.pi/4)**(4/3)*(1/m)*np.sqrt(phi_slope/(rho_water*g))
        phi_slope = None
        
        #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()])
        #flow_graph = fs.FlowGraph(grid, [fs.MultiFlowRouter()])
        flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()])
        subglacial_flow = flow_graph.update_routes(phi)
        subglacial_flow = None
        discharge = flow_graph.accumulate(subglacial_water_flux)
            
        subglacial_discharge = discharge/(365.25*24*60*60)
        subglacial_discharge[ice_thickness==0] = 0.0
        #subglacial_discharge[subglacial_discharge<1e-6] = 0.0
        subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0
        
        subglacial_discharge[subglacial_discharge>Qmax] = Qmax[subglacial_discharge>Qmax]
                                    
        erosion_rate = K1 * (v_s / (((canal_depth*canal_ratio)/canal_depth)**3*subglacial_canals)) * (np.maximum((1/8*f_cc*rho_water*(subglacial_discharge/(canal_depth*canal_depth*canal_ratio*np.pi/4)*subglacial_canals)) - ss_k, 0) / (g * (rho_s - rho_water) * D15)) ** 1.5
        deposition_rate = K2*v_s/(((canal_depth*canal_ratio)/canal_depth)**3*subglacial_canals)*c_bar*np.sqrt(g*D15*(rho_s-rho_water)/(1/8*f_cc*rho_water*(subglacial_discharge/(canal_depth*canal_depth*canal_ratio*np.pi/4)*subglacial_canals)))
        erosion_rate[np.isnan(erosion_rate)] = 0
        deposition_rate[np.isnan(deposition_rate)] = 0
        deposition_rate[np.isinf(deposition_rate)] = 0
        
        num += 1
        
        if num == runtime:
            output = {'erosion_rate': erosion_rate,'deposition_rate': deposition_rate,'tunnel_depth': canal_depth, 'subglacial_discharge': subglacial_discharge}
        
    return output


def sliding_window_maximum(channels, scaled_distance_grid, radius):
    # Create an output grid initialized to zero
    max_grid = np.zeros_like(channels)
    
    # Find the indices of the channels
    channel_indices = np.argwhere(channels == 1)

    # Use a maximum filter to find the maximum values within the radius
    # The size of the filter is (2*radius + 1, 2*radius + 1)
    size = (2 * radius + 1, 2 * radius + 1)
    
    # Apply maximum filter to the scaled distance grid
    filtered_grid = maximum_filter(scaled_distance_grid, size=size)

    # Assign the maximum values to the max_grid only at the channel indices
    for idx in channel_indices:
        max_grid[idx[0], idx[1]] = filtered_grid[idx[0], idx[1]]

    return max_grid

def grid2linesegments(tunnel_valley_locations, dx, dy, grid_x, grid_y):
    
    """
    Finds the tunnel valleys in the grid and uses a skeletonization algorithm to convert these to line segments in order to avoid width>cell size
    
    Args:
        tunnel_valley_locations: grid with ones if tunnel valley and zero elsewhere
        dx: x cell size
        dy: y cell size
        grid_x: 1d array with x values of grid
        grid_y: 1d array with y values of grid

    Returns:
        x_coords: x coordinates
        y_coords: y coordinates
        half_maxwidth: half of width/distance from cell midpoint to edge of tunnel valley [m]
        unit_dir_vec_x: perpendicular direction of tunnel valley in x
        unit_dir_vec_y: perpendicular direction of tunnel valley in y
    """ 

    # Find the shortest distance from each cell to the edge of of the tunnel cell network 
    channels = tunnel_valley_locations
    distance_grid = distance_transform_edt(channels == 1)
    scaled_distance_grid = np.sqrt((distance_grid * dx)**2 + (distance_grid * dy)**2)*2
    radius = 0.1# Define your radius here
    max_values_grid = sliding_window_maximum(channels, scaled_distance_grid, radius)
    max_values_grid[scaled_distance_grid < max_values_grid] = 0


    # Skeletonize the grid
    #skeleton = skeletonize(max_values_grid > 0).astype(np.uint8)
    skeleton, distance = medial_axis(channels, return_distance=True)
    skeleton = skeleton.astype(np.uint8)
    max_values_grid = skeleton*distance
    
    # Detect junction points
    # Use a convolution filter to count neighbors of each pixel in the skeleton
    kernel = np.array([[1, 1, 1],
                        [1, 0, 1],
                        [1, 1, 1]])
    neighbors = convolve(skeleton.astype(int), kernel, mode='constant', cval=0)
    junctions = (neighbors >= 3) & skeleton

    # Break the skeleton into segments at junction points
    # Assign unique labels to each connected segment without junction points
    pruned_skeleton = skeleton & ~junctions

    label_structure = np.array([[1, 1, 1],
                                [1, 0, 1],
                                [1, 1, 1]])
    labeled_array, num_features = label(pruned_skeleton, structure = label_structure)
    #print(num_features)

    # Assign junction points to neighboring segments
    for y, x in zip(*np.where(junctions)):
        # Find labels of neighboring pixels
        neighbor_labels = labeled_array[max(0, y-1):y+2, max(0, x-1):x+2]
        neighbor_labels = neighbor_labels[neighbor_labels > 0]  # Exclude background
        if neighbor_labels.size > 0:
            # Assign the most common label to the junction point
            labeled_array[y, x] = np.bincount(neighbor_labels).argmax()

    for i in range(1, num_features + 1):
        segment = (labeled_array == i).astype(np.uint8)
        segment_coords = np.column_stack(np.where(segment > 0))
    
    non_zero_coords = np.column_stack(np.where(max_values_grid > 0))  # Get indices of all non-zero points in original grid
    non_zero_values = max_values_grid[max_values_grid > 0]  # Corresponding values at these coordinates

    # Build a k-d tree for fast nearest-neighbor lookup
    tree = cKDTree(non_zero_coords)
    
    # Dictionary to store results for each branch
    branch_info = {}
    
    # Find nearest points in the original grid for each labeled segment
    for i in range(1, num_features + 1):
        # Get coordinates for the current segment in the skeletonized image
        segment_coords = np.column_stack(np.where(labeled_array == i))
    
        # For each point in the segment, find the nearest point in the original grid
        distances, indices = tree.query(segment_coords, k=1)  # Find nearest original grid points
    
        # Retrieve the nearest original grid points and their values
        nearest_coords = non_zero_coords[indices]  # Coordinates in the original grid
        nearest_values = non_zero_values[indices]  # Values in the original grid

        # Store coordinates and values for the branch segment
        branch_info[i] = {
            "skeleton_coords": segment_coords,  # Coordinates in the skeletonized image
            "nearest_original_coords": nearest_coords,  # Closest coordinates in original grid
            "nearest_original_values": nearest_values  # Values at the nearest coordinates in original grid

        }
        
    # Initialize empty lists to gather data across loop iterations
    x_coords_list = []
    y_coords_list = []
    half_maxwidth_list = []
    unit_dir_vec_x_list = []
    unit_dir_vec_y_list = []
    
    for seg_num in range(1,num_features + 1):
        cut_branch, cut_indices = np.unique(branch_info[seg_num]["nearest_original_coords"][:,:], axis=0, return_index=True)
        y = cut_branch[:,0]
        x = cut_branch[:,1]
        x_coords = grid_x[y,x]
        y_coords = grid_y[y,x]
    
        #sfac = 200000 #just a smoothing factor for the spline to keep the tunnel segments in line
        sfac = 1 #just a smoothing factor for the spline to keep the tunnel segments in line


        if len(x)>3:    
            tck, u = splprep([x_coords, y_coords], s=len(x_coords)*sfac, k=3) 
            #u_fine = np.linspace(np.min(u), np.max(u), len(x_coords)*4)
            u_fine = np.linspace(np.min(u), np.max(u), len(x_coords))
            x_spline, y_spline = splev(u_fine, tck)
            
            half_width = branch_info[seg_num]["nearest_original_values"][cut_indices]/2
            n_spline = len(x_spline)
            original_indices = np.linspace(0, len(half_width) - 1, len(half_width))
            smoothing_spline = UnivariateSpline(original_indices, half_width, s=len(x_coords)*sfac, k=3)        
            new_indices = np.linspace(0, len(half_width) - 1, n_spline)
            half_width_spline = smoothing_spline(new_indices)
    
            dir_vec_x = np.array(x_spline[1:-1]-x_spline[0:-2])
            dir_vec_y = np.array(y_spline[1:-1]-y_spline[0:-2])
            dir_vec_x = np.concatenate(([dir_vec_x[1]], dir_vec_x, [dir_vec_x[-1]]))
            dir_vec_y = np.concatenate(([dir_vec_y[1]], dir_vec_y, [dir_vec_y[-1]]))
            vec_len = np.zeros_like(dir_vec_y)    
            
            for i in range(len(dir_vec_y)):
                vec_len[i] = np.linalg.norm([dir_vec_x[i], dir_vec_y[i]])
            
            unit_dir_vec_x = dir_vec_x / vec_len
            unit_dir_vec_y = dir_vec_y / vec_len
            
            # Append current segment data to each respective list
            x_coords_list.append(x_spline)
            y_coords_list.append(y_spline)
            half_maxwidth_list.append(half_width_spline)
            unit_dir_vec_x_list.append(unit_dir_vec_x) 
            unit_dir_vec_y_list.append(unit_dir_vec_y)
        

        elif len(x) == 2:  # Perform a linear fit for segments with length 2
            # Linear interpolation between the two points
            x_spline = np.linspace(x_coords[0], x_coords[1], num=10)  # Adjust num for resolution
            y_spline = np.linspace(y_coords[0], y_coords[1], num=10)

            half_width = branch_info[seg_num]["nearest_original_values"][cut_indices] / 2
            half_width_spline = np.full_like(x_spline, np.mean(half_width))

            dir_vec_x = np.diff(x_coords)
            dir_vec_y = np.diff(y_coords)
            vec_len = np.linalg.norm([dir_vec_x, dir_vec_y])

            unit_dir_vec_x = np.full_like(x_spline, dir_vec_x / vec_len)
            unit_dir_vec_y = np.full_like(y_spline, dir_vec_y / vec_len)

            # Append current segment data to each respective list
            x_coords_list.append(x_spline)
            y_coords_list.append(y_spline)
            half_maxwidth_list.append(half_width_spline)
            unit_dir_vec_x_list.append(unit_dir_vec_x) 
            unit_dir_vec_y_list.append(unit_dir_vec_y)

        elif len(x) == 1:  # Keep as a single point
            x_spline = x_coords
            y_spline = y_coords

            half_width = branch_info[seg_num]["nearest_original_values"][cut_indices] / 2

            unit_dir_vec_x = np.array([0])  # No direction for a single point
            unit_dir_vec_y = np.array([0])

            # Append current segment data to each respective list
            x_coords_list.append(x_spline)
            y_coords_list.append(y_spline)
            half_maxwidth_list.append(half_width)
            unit_dir_vec_x_list.append(unit_dir_vec_x) 
            unit_dir_vec_y_list.append(unit_dir_vec_y)    
    
    
    x_coords = np.round(np.hstack(x_coords_list) / 100) * 100
    y_coords = np.round(np.hstack(y_coords_list) / 100) * 100
    half_maxwidth = np.hstack(half_maxwidth_list)
    unit_dir_vec_x = np.hstack(unit_dir_vec_x_list)
    unit_dir_vec_y = np.hstack(unit_dir_vec_y_list) 

    
    #Delete lists to free up memory
    del x_coords_list, y_coords_list, half_maxwidth_list, unit_dir_vec_x_list, unit_dir_vec_y_list#, nearest_ice_thickness_list, nearest_topo_list
    del branch_info
    gc.collect()

    return x_coords, y_coords, half_maxwidth, unit_dir_vec_x, unit_dir_vec_y 


def TunnelNetworkEroder(timescaleflag, canal_ratio, initial_depth, runtime, K1, K2, D15, rho_s, f_cc, phi, nx, ny, dx, dy, xmin, xmax, ymin, ymax, subglacial_water_flux, subglacial_discharge, topo, ice_thickness, potential_tunnels, multilayergrid=None, erodibility_index=None, K1_types=None):
    
    #input_grid_x = np.arange(xmin, xmax + dx, dx)
    #input_grid_y = np.arange(ymin, ymax + dy, dy)
    
    #input_grid_x = np.arange(xmin, xmax + dx, dx)
    #input_grid_y = np.arange(ymin, ymax + dy, dy)
    #grid_x, grid_y = np.meshgrid(input_grid_x, input_grid_y)

    Ly = int(ny * dy)
    Lx = int(nx * dx)

    grid_x = np.arange(0, Lx, dx)
    grid_y = np.arange(0, Ly, dy)
    grid_x, grid_y = np.meshgrid(grid_x,grid_y)
    
    x_coords, y_coords, half_maxwidth, unit_dir_vec_x, unit_dir_vec_y  = grid2linesegments(potential_tunnels, dx, dy, grid_x, grid_y)
    
    Lx = xmax-xmin
    Ly = ymax-ymin
    
    #subglacial_canals = mark_tunnel_cells(subglacial_discharge,min_discharge)
    #subglacial_canals = potential_tunnels
    #subglacial_canals = subglacial_canals.astype(float)
    #canal_width = initial_depth*canal_ratio
    
    mu_water = 1.78*1e-3 #viscosity of water
    c_bar = 1500/(2650*1000) #1500/1000000 # mass fraction
    m = 0.025
    rho_water = 1000
    g = 9.8
    k = 0.925
    rho_ice = 920
    s2yr = 365.25*24*60*60
    s2day = 60*60*24
    if timescaleflag == 1:
        timeconv = s2yr
    elif timescaleflag == 2:
        timeconv = s2day
    
    ss_k = 0.025*D15*g*(rho_s-rho_water) #critical shear stress at base of channel
    v_s = D15**2*(2*g*(rho_s-rho_water)/(9*mu_water)) #mean settling sediment velocity

    erosion_rate = np.ones_like(x_coords)
    deposition_rate = np.ones_like(x_coords)
    canal_depth = np.ones_like(x_coords)
    canal_halfwidth = canal_depth*canal_ratio/2
    x_tunnelside1 = -unit_dir_vec_y*canal_halfwidth+x_coords
    y_tunnelside1 = unit_dir_vec_x*canal_halfwidth+y_coords
    x_tunnelside2 = unit_dir_vec_y*canal_halfwidth+x_coords
    y_tunnelside2 = -unit_dir_vec_x*canal_halfwidth+y_coords
    
    #topo_ero = nearest_topo
    
    grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)   
    grid_tree = cKDTree(np.column_stack((grid_x.ravel(), grid_y.ravel())))
    
    num = 0
    
    start = time.time()
    #print('Starting model...')
    while num <= runtime:            
        if num > 0:
            canal_depth += (erosion_rate-deposition_rate)*timeconv
            #canal_depth += (erosion_rate)*timeconv
        else:
            canal_depth = np.ones_like(x_coords)*initial_depth
        
        #maximum_depth = half_maxwidth*2/canal_ratio
        #if np.any(canal_depth >= maximum_depth):
        #    canal_depth[canal_depth >= maximum_depth] = maximum_depth
        canal_depth[canal_depth<0] = 0
        canal_halfwidth = canal_depth*canal_ratio/2

        #Tunnel Valley discharge depth/width limiter
        canal_depth_lim = 30
        canal_halfwidth_lim = 300/2
        
        # FIGURE OUT HOW TO UPDATE DISCHARGE 
        if num % 1 == 0 and num != 0:
            #Tunnel Valley discharge depth/width limiter
            #canal_halfwidth_limited = canal_halfwidth.copy()
            #canal_halfwidth_limited[canal_halfwidth_limited>=canal_halfwidth_lim] = canal_halfwidth_lim
            #canal_depth_limited = canal_depth.copy()
            #canal_depth_limited[canal_depth_limited>=canal_depth_lim] = canal_depth_lim
            
            tunnel_valley_locations = mark_tunnel_cells(subglacial_discharge,0.1)

            #canal_depth[tunnel_valley_locations>potential_tunnels] = initial_depth
            #canal_halfwidth = canal_depth*canal_ratio/2

            potential_tunnels[tunnel_valley_locations>potential_tunnels] = 1

            x_coords_new, y_coords_new, half_maxwidth, unit_dir_vec_x_new, unit_dir_vec_y_new  = grid2linesegments(tunnel_valley_locations, dx, dy, grid_x, grid_y)

            A_xy = np.column_stack([x_coords, y_coords])
            B_xy = np.column_stack([x_coords_new, y_coords_new])
            A_set = set(map(tuple, A_xy))
            is_new = np.array([tuple(pt) not in A_set for pt in B_xy], dtype=bool)
            canal_depth_new = np.ones_like(x_coords_new[is_new]) * initial_depth
            x_coords = np.concatenate([x_coords, x_coords_new[is_new]])
            y_coords = np.concatenate([y_coords, y_coords_new[is_new]])
            unit_dir_vec_x = np.concatenate([unit_dir_vec_x, unit_dir_vec_x_new[is_new]])
            unit_dir_vec_y = np.concatenate([unit_dir_vec_y, unit_dir_vec_y_new[is_new]])
            
            erosion_rate_new = np.ones_like(x_coords_new)
            deposition_rate_new = np.ones_like(x_coords_new)
            erosion_rate = np.concatenate([erosion_rate, erosion_rate_new[is_new]])
            deposition_rate = np.concatenate([deposition_rate, deposition_rate_new[is_new]])
            canal_depth = np.concatenate([canal_depth, canal_depth_new])
            canal_halfwidth = canal_depth*canal_ratio/2
            x_tunnelside1 = -unit_dir_vec_y*canal_halfwidth+x_coords
            y_tunnelside1 = unit_dir_vec_x*canal_halfwidth+y_coords
            x_tunnelside2 = unit_dir_vec_y*canal_halfwidth+x_coords
            y_tunnelside2 = -unit_dir_vec_x*canal_halfwidth+y_coords

            transect_pointdist = np.linspace(0,canal_halfwidth,8)
            x_transect_tunnelside1 = -unit_dir_vec_y*transect_pointdist+x_coords
            y_transect_tunnelside1 = unit_dir_vec_x*transect_pointdist+y_coords
            x_transect_tunnelside2 = unit_dir_vec_y*transect_pointdist+x_coords
            y_transect_tunnelside2 = -unit_dir_vec_x*transect_pointdist+y_coords
            #depth_transect = 1/canal_ratio*np.sqrt((canal_depth*canal_ratio)**2-transect_pointdist**2)
            depth_transect = np.ones_like(transect_pointdist)*canal_depth


            x_points = np.hstack([x_transect_tunnelside1, x_transect_tunnelside2]).flatten()
            y_points = np.hstack([y_transect_tunnelside1, y_transect_tunnelside2]).flatten()
            depth_values = np.hstack([depth_transect, depth_transect]).flatten()


            # Combine x and y into a single array of shape (n_points, 2)
            points = np.column_stack((x_points, y_points))

            depth_interp = griddata(points, depth_values, (grid_x, grid_y), method='nearest', fill_value=0.0)#*channels

            tree = cKDTree(points)
            grid_points = np.column_stack((grid_x.ravel(), grid_y.ravel()))

            # Find the distances to the nearest point and their indices
            distances, indices = tree.query(grid_points)

            # Set a tolerance, here based on an acceptable small distance
            tolerance = dx
            mask = distances > tolerance

            # Apply the mask to the interpolated grid
            depth_interp_flat = depth_interp.ravel()
            depth_interp_flat[mask] = 0
            depth_interp = depth_interp_flat.reshape(grid_x.shape)
            #topo_ero = topo-gaussian_filter(depth_interp, sigma=1)
            depth_interp_limited = depth_interp.copy()
            depth_interp_limited[depth_interp_limited>canal_depth_lim] = canal_depth_lim
            topo_ero = topo-depth_interp_limited
            

            #topo_ero_smoothed =  gaussian_filter(topo_ero,sigma=2)
            #ice_surface = ice_thickness+topo
            #ice_surface[ice_thickness==0]=0
            #ice_thickness_smoothed = ice_surface-topo_ero_smoothed
            #ice_thickness_smoothed[ice_thickness==0]=0            

            #phi = rho_water*g*topo_ero_smoothed + k*rho_ice*g*ice_thickness_smoothed
            phi = rho_water*g*topo_ero + k*rho_ice*g*ice_thickness
            phi_slope_x, phi_slope_y = np.gradient(phi, dx, dy)
            phi_slope = np.sqrt(phi_slope_x**2 + phi_slope_y**2)
            phi_slope_x = None
            phi_slope_y = None
            Qmax = 2*np.pi/2**(1/3)*(depth_interp*depth_interp*canal_ratio*np.pi/4*2/3)**(4/3)*(1/m)*np.sqrt(phi_slope/(rho_water*g))
            phi_slope = None
            
            #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()])
            flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()])
            subglacial_flow = flow_graph.update_routes(phi)
            subglacial_flow = None
            discharge = flow_graph.accumulate(subglacial_water_flux)
                
            subglacial_discharge = discharge/(365.25*24*60*60)
            subglacial_discharge[ice_thickness==0] = 0.0
            subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0
            subglacial_discharge[subglacial_discharge>Qmax] = Qmax[subglacial_discharge>Qmax]

        if multilayergrid is not None and erodibility_index is not None and K1_types is not None:
            canal_halfwidth = canal_depth*canal_ratio/2
            transect_pointdist = np.linspace(0,canal_halfwidth,20)
            x_transect_tunnelside1 = -unit_dir_vec_y*transect_pointdist+x_coords
            y_transect_tunnelside1 = unit_dir_vec_x*transect_pointdist+y_coords
            x_transect_tunnelside2 = unit_dir_vec_y*transect_pointdist+x_coords
            y_transect_tunnelside2 = -unit_dir_vec_x*transect_pointdist+y_coords
            depth_transect = 1/canal_ratio*np.sqrt((canal_depth*canal_ratio)**2-transect_pointdist**2)
                            
            x_points = np.hstack([x_transect_tunnelside1, x_transect_tunnelside2]).flatten()
            y_points = np.hstack([y_transect_tunnelside1, y_transect_tunnelside2]).flatten()
            depth_values = np.hstack([depth_transect, depth_transect]).flatten()

            # Combine x and y into a single array of shape (n_points, 2)
            points = np.column_stack((x_points, y_points))
                            
            depth_interp = griddata(points, depth_values, (grid_x, grid_y), method='nearest',fill_value=0.0)
            tree = cKDTree(points)
            grid_points = np.column_stack((grid_x.ravel(), grid_y.ravel()))

            # Find the distances to the nearest point and their indices
            distances, indices = tree.query(grid_points)

            # Set a tolerance, here based on an acceptable small distance
            tolerance = dx
            mask = distances > tolerance

            # Apply the mask to the interpolated grid
            depth_interp_flat = depth_interp.ravel()
            depth_interp_flat[mask] = 0
            erosion_depth = depth_interp_flat.reshape(grid_x.shape)

            K1 = calculate_K1(erosion_depth, multilayergrid, potential_tunnels, erodibility_index, K1_types)

        num_points = 60  # Number of points to sample along each line

        # Initialize an array to store discharge values for each transect
        discharge_across_section_values = np.zeros(len(x_tunnelside1))
        K1_across_section_values = np.zeros(len(x_tunnelside1))

        # Loop through each transect pair
        for i in range(len(x_tunnelside1)):
            # Points for the current transect
            x1, x2 = x_tunnelside1[i], x_tunnelside2[i]
            y1, y2 = y_tunnelside1[i], y_tunnelside2[i]

            # Generate points along the transect line
            transect = np.linspace(0, 1, num_points)
            line_x = x1 + transect * (x2 - x1)
            line_y = y1 + transect * (y2 - y1)

            # Calculate length of the current line segment
            line_length = np.sqrt((x2 - x1)**2 + (y2 - y1)**2)
            
            # Find the nearest neighbors in the grid for each point in line_x, line_y
            transect_points = np.column_stack((line_x, line_y))
    
            # Query KDTree to find the nearest neighbors
            nearest_indices = grid_tree.query(transect_points, k=1)[1]
    
            # Retrieve the corresponding subglacial_discharge values using the indices
            discharge_values = subglacial_discharge.ravel()[nearest_indices]  # Flatten subglacial_discharge for indexing
            
            if multilayergrid is not None and erodibility_index is not None and K1_types is not None:
                K1_values = K1.ravel()[nearest_indices]

            unique_values, counts = np.unique(discharge_values, return_counts=True)
            spacing = canal_halfwidth[i]*2/num_points
            dist_in_cells = counts*spacing
            fraction_of_cells = dist_in_cells/dx
            discharge_in_cells = unique_values*fraction_of_cells
            
            discharge_across_section = np.sum(discharge_in_cells)
            #discharge_across_section = average_discharge*canal_halfwidth[i]*2
            
            # Store the discharge value for this transect in the array
            discharge_across_section_values[i] = discharge_across_section
            if multilayergrid is not None and erodibility_index is not None and K1_types is not None:
                K1_across_section_values[i] = mode(K1_values, keepdims=False).mode

        if multilayergrid is not None and erodibility_index is not None and K1_types is not None:
            erosion_rate = K1_across_section_values * (v_s / (((canal_depth*canal_ratio)/canal_depth)**3)) * (np.maximum((1/8*f_cc*rho_water*(discharge_across_section_values/(canal_depth*canal_depth*canal_ratio*np.pi/4*2/3))) - ss_k, 0) / (g * (rho_s - rho_water) * D15)) ** 1.5
        else:
            erosion_rate = K1 * (v_s / (((canal_depth*canal_ratio)/canal_depth)**3)) * (np.maximum((1/8*f_cc*rho_water*(discharge_across_section_values/(canal_depth*canal_depth*canal_ratio*np.pi/4*2/3))) - ss_k, 0) / (g * (rho_s - rho_water) * D15)) ** 1.5
            #erosion_rate = K1 * (v_s / 1) * (np.maximum((1/8*f_cc*rho_water*(discharge_across_section_values/(canal_depth*canal_depth*canal_ratio*np.pi/4*2/3))) - ss_k, 0) / (g * (rho_s - rho_water) * D15)) ** 1.5

        deposition_rate = K2 * v_s / (((canal_depth*canal_ratio)/canal_depth)**3)*c_bar*np.sqrt(g*D15*(rho_s-rho_water)/(1/8*f_cc*rho_water*(discharge_across_section_values/(canal_depth*canal_depth*canal_ratio*np.pi/4*2/3))))
        #deposition_rate = K2 * v_s*c_bar*np.sqrt(g*D15*(rho_s-rho_water)/(1/8*f_cc*rho_water*(discharge_across_section_values/(canal_depth*canal_depth*canal_ratio*np.pi/4*2/3))))
        
        erosion_rate[np.isnan(erosion_rate)] = 0
        deposition_rate[np.isnan(deposition_rate)] = 0
        deposition_rate[np.isinf(deposition_rate)] = 0
        
        num += 1
        #if num % int(runtime/10) == 0:
            #print('Progress: ',num/runtime*100,' %')

    
    output = {'erosion_rate': erosion_rate,'deposition_rate': deposition_rate,'tunnel_depth': canal_depth, 'subglacial_discharge': subglacial_discharge, 'x_coords': x_coords, 'y_coords': y_coords, 'dir_x': unit_dir_vec_x, 'dir_y': unit_dir_vec_y}
    
    return output
