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
    
    grid = fs.RasterGrid.from_length([ny, nx], [100000, 20000], fs.NodeStatus.FIXED_VALUE)
    #flow_graph = fs.FlowGraph(grid, [fs.MultiFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()]) #, fs.MultiFlowRouter()
    flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()]) #, fs.MultiFlowRouter()
    #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()]) #, fs.MultiFlowRouter()

    
    subglacial_flow = flow_graph.update_routes(phi)    
    discharge = flow_graph.accumulate(subglacial_water_flux)
    
    subglacial_discharge = discharge#/(365.25*24*60*60)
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

    

def TunnelEroder(runtime, timescaleflag, K1, K2, D15, rho_s, f_cc, phi, nx, ny, dx, dy, xmin, xmax, ymin, ymax, subglacial_water_flux, subglacial_discharge, topo, ice_thickness):
    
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
    Ly = int(ny * dy)
    Lx = int(nx * dx)
    grid_x = np.arange(0, Lx, dx)
    grid_y = np.arange(0, Ly, dy)
    grid_x, grid_y = np.meshgrid(grid_x,grid_y)
    grid_tree = cKDTree(np.column_stack((grid_x.ravel(), grid_y.ravel())))
    #Lx = xmax-xmin
    #Ly = ymax-ymin
    
    
    ########## defining constants ##########
    mu_water = 1.79*1e-6 #kinematic viscosity of water m2 s-1
    c_bar = 1500/(2650*1000) #1500/1000000 # mass fraction
    m = 0.05
    rho_water = 1000
    g = 9.81
    k = 0.925
    rho_ice = 920
    s2yr = 365.25*24*60*60
    s2day = 60*60*24
    if timescaleflag == 1:
        timeconv = s2yr
    elif timescaleflag == 2:
        timeconv = s2day
    canal_halfwidth_lim = 300/2*1000 # limit to the possible width of a tunnel valley
    min_slope = 1e-4
 
    

    erosion_rate = np.zeros_like(topo)
    deposition_rate = np.zeros_like(topo)

    num = 0
    while num <= runtime:            
        
        hh = phi / (1000 * 9.81)
        
        grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)
        flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()])
        hh_updated = flow_graph.update_routes(hh)
        discharge = flow_graph.accumulate(subglacial_water_flux)
        subglacial_discharge = discharge#/(365.25*24*60*60)
        hh_dy, hh_dx = np.gradient(hh_updated, dy, dx)

        graph = flow_graph.impl()
        rec =  graph.receivers.copy()    # shape: (n_nodes, k)
        w   = graph.receivers_weight.copy()        # shape: (n_nodes, k)

        # Flatten node indices
        idx = np.arange(ny * nx)
        row = idx // nx
        col = idx % nx

        # Coordinates of each receiver
        rec_row = rec // nx
        rec_col = rec % nx

        # Δx, Δy for each receiver
        vx = (rec_col - col[:,None]) * grid.spacing[1]
        vy = (rec_row - row[:,None]) * grid.spacing[0]

        # Weighted sum → single effective vector
        Vx = np.sum(w * vx, axis=1)
        Vy = np.sum(w * vy, axis=1)

        # Normalize
        L = np.sqrt(Vx**2 + Vy**2)
        ux = Vx / L
        uy = Vy / L

        unit_dir_vec_x = ux.reshape((ny, nx))
        unit_dir_vec_y = uy.reshape((ny, nx))
        slope_along_line = np.abs(hh_dx*unit_dir_vec_x+hh_dy*unit_dir_vec_y)
        slope_along_line[slope_along_line<min_slope]=min_slope

        ########## calculating depth hp, velocity up and tunnel width ##########
        R = rho_s/rho_ice-1
        v_s = R*g*D15**2/(18*mu_water+np.sqrt(0.75*R*g*D15**3))
        Re = v_s/np.sqrt(R*g*D15)
        hp = 85.1*D15*np.sqrt(Re/slope_along_line)
        up = np.sqrt(8*g*hp*slope_along_line/f_cc)
        canal_width = subglacial_discharge/(up*hp)
        canal_halfwidth = canal_width/2
        canal_halfwidth[canal_halfwidth>=canal_halfwidth_lim] = canal_halfwidth_lim
        x_tunnelside1 = -unit_dir_vec_y*canal_halfwidth+grid_x
        y_tunnelside1 = unit_dir_vec_x*canal_halfwidth+grid_y
        x_tunnelside2 = unit_dir_vec_y*canal_halfwidth+grid_x
        y_tunnelside2 = -unit_dir_vec_x*canal_halfwidth+grid_y

        ########## calculating the net erosion at each tunnel valley cell ##########    
        ss = 1/8*f_cc*rho_water*up**2
        ss_c = m*D15*g*(rho_s-rho_water) #+yield_strength
        theta = ss/((rho_s-rho_water)*g*D15)
        theta_c = ss_c/((rho_s-rho_water)*g*D15)
        theta_max = 1000 # 1-10
        L_conc = 1000
        porosity = 0.3

        erosion_rate = K1 * v_s * np.minimum(np.maximum((theta-theta_c),0),theta_max)**(3/2)
        deposition_rate = K2 * v_s * c_bar * (g*(rho_s-rho_water)*D15/ss)
        erosion_rate[np.isnan(erosion_rate)] = 0
        erosion_rate[np.isinf(erosion_rate)] = 0
        deposition_rate[np.isnan(deposition_rate)] = 0
        deposition_rate[np.isinf(deposition_rate)] = 0


        # 2) Number of samples across each transect (inclusive endpoints)
        num_points = int(np.ceil((2 * canal_halfwidth_lim) / dx)) + 1
        num_points = max(num_points, 2)

        # 3) Initialize output and mask
        discharge_across_section_values = subglacial_discharge.copy()
        wide_mask = (2 * canal_halfwidth) > dx
        narrow_mask = (2 * canal_halfwidth) <= dx
        x0 = grid_x[0, 0]
        y0 = grid_y[0, 0]

        final_erosion = np.zeros_like(topo)

        #net_erosion = np.minimum(erosion_rate - deposition_rate,subglacial_discharge * c_bar / (0.1 * canal_halfwidth * 2 * L_conc * (1 - porosity)))
        net_erosion = erosion_rate - deposition_rate

        if np.any(wide_mask):
            # Flatten for vectorization
            x1 = x_tunnelside1.ravel()
            y1 = y_tunnelside1.ravel()
            x2 = x_tunnelside2.ravel()
            y2 = y_tunnelside2.ravel()
            subq_flat = subglacial_discharge.ravel()
            wide_idx = np.flatnonzero(wide_mask.ravel())
            Nw = wide_idx.size

            # Select only wide canals
            x1w = x1[wide_idx]; y1w = y1[wide_idx]
            x2w = x2[wide_idx]; y2w = y2[wide_idx]

            # Parameter along each transect
            t = np.linspace(0.0, 1.0, num_points)[None, :]  # (1, P)
            line_x = x1w[:, None] + (x2w - x1w)[:, None] * t  # (Nw, P)
            line_y = y1w[:, None] + (y2w - y1w)[:, None] * t  # (Nw, P)

            
            # Vectorized nearest-center mapping
            jf = (line_x - x0) / dx     # (Nw, P)
            if dy > 0:
                ifc = (line_y - y0) / dy
            else:
                ifc = (y0 - line_y) / (-dy)

            j = np.floor(jf + 0.5).astype(int)
            i = np.floor(ifc + 0.5).astype(int)
            j = np.clip(j, 0, nx - 1)
            i = np.clip(i, 0, ny - 1)

            # Gather values for all sample points
            vals = subglacial_discharge[i, j]  # (Nw, P)

            # Spacing along each transect (correct off-by-one)
            line_lengths = np.hypot(x2w - x1w, y2w - y1w)  # (Nw,)
            spacing = line_lengths / (num_points - 1)      # (Nw,)

            # ---- use full per-sample weights (Nw, P), not (Nw, 1) ----
            P = num_points
            weights_full = np.broadcast_to((spacing / dx)[:, None], (Nw, P))  # (Nw, P)

            # Sum contributions per transect (your rectangle rule)
            discharge_wide = np.sum(vals * weights_full, axis=1)  # (Nw,)

            # Scatter back
            out_flat = discharge_across_section_values.ravel()
            out_flat[wide_idx] = discharge_wide
            discharge_across_section_values = out_flat.reshape(ny, nx)



            # Your erosion formula
            #net_erosion = np.minimum(erosion_rate - deposition_rate,discharge_across_section_values * c_bar / (0.1 * canal_halfwidth * 2 * L_conc * (1 - porosity)))
            net_erosion = erosion_rate - deposition_rate
            
            net_erosion_wide = net_erosion.ravel()[wide_idx]  # (Nw,)

            # === WIDE CELLS: distribute each transect’s erosion to intersected cells, then take MAX across transects ===

            # Sum of weights per transect (over P samples)
            weight_sum = np.sum(weights_full, axis=1)  # (Nw,) = P * spacing/dx

            # Build flattened arrays for aggregation
            tran_ids = np.repeat(np.arange(Nw, dtype=np.int64), P)              # (Nw*P,)
            flat_idx_samples = (i * nx + j).ravel().astype(np.int64)            # (Nw*P,)

            # Contribution per sample point, normalized so per-transect sum == net_erosion_wide[n]
            contrib_p = net_erosion_wide[tran_ids] * (weights_full.ravel() / weight_sum[tran_ids])  # (Nw*P,)

            # --- Aggregate per (cell, transect): sum all samples from same transect hitting the same cell ---
            order = np.lexsort((tran_ids, flat_idx_samples))
            f_sorted = flat_idx_samples[order]
            t_sorted = tran_ids[order]
            c_sorted = contrib_p[order]

            start = np.empty_like(f_sorted, dtype=bool)
            start[0] = True
            start[1:] = (f_sorted[1:] != f_sorted[:-1]) | (t_sorted[1:] != t_sorted[:-1])

            idx_starts = np.flatnonzero(start)
            # idx_ends is not used; you can drop it if you like:
            # idx_ends = np.r_[idx_starts[1:], f_sorted.size]

            pair_sum  = np.add.reduceat(c_sorted, idx_starts)  # (Ngroups,)
            pair_flat = f_sorted[idx_starts]                   # (Ngroups,)

            neighbor_erosion_max_flat = np.zeros(ny * nx, dtype=pair_sum.dtype)
            np.maximum.at(neighbor_erosion_max_flat, pair_flat, pair_sum)
            neighbor_erosion_max = neighbor_erosion_max_flat.reshape(ny, nx)

            
        else:
            neighbor_erosion_max = np.zeros_like(net_erosion)

        # === NARROW CELLS: scale erosion to conserve volume when applied as cell-average ===

        if np.any(narrow_mask):
            #eps = 1e-12
            W = 2.0 * canal_halfwidth  # (ny, nx)

            # Footprint fraction in cell
            footprint = (W * dx) / (dx * dy)
            #footprint = np.clip(footprint, 0.0, 1.0)

            narrow_scaled = np.zeros_like(net_erosion)
            narrow_scaled[narrow_mask] = net_erosion[narrow_mask] * footprint[narrow_mask]
        else:
            narrow_scaled = np.zeros_like(net_erosion)

        # === Combine: max from wide contributions, and narrow cells scaled ===
        final_erosion = np.maximum(neighbor_erosion_max, narrow_scaled)
        final_erosion[np.isnan(final_erosion)]=0

        if num == 0:
            canal_depth = np.zeros_like(grid_x, dtype=float)
        canal_depth += final_erosion#*timeconv

        topo_ero = topo-canal_depth 
        topo_ero[topo_ero>topo]=topo[topo_ero>topo]

        phi = rho_water*g*(topo_ero-0.4*ice_thickness) + k*rho_ice*g*ice_thickness

        num += 1
        
        if num == runtime:
            output = {'erosion_rate': erosion_rate,'deposition_rate': deposition_rate,'net_change': net_erosion, 'erosion_depth': canal_depth, 'subglacial_discharge': subglacial_discharge, 'slope': slope_along_line}
        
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


def grid2linesegments(tunnel_valley_locations, phi, subglacial_discharge, dx, dy, grid_x, grid_y):
    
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


    hh = phi / (1000 * 9.81)
    hh_dy, hh_dx = np.gradient(hh, dy, dx)

    
    # Find nearest points in the original grid for each labeled segment
    for i in range(1, num_features + 1):
        # Get coordinates for the current segment in the skeletonized image
        segment_coords = np.column_stack(np.where(labeled_array == i))
    
        # For each point in the segment, find the nearest point in the original grid
        distances, indices = tree.query(segment_coords, k=1)  # Find nearest original grid points
    
        # Retrieve the nearest original grid points and their values
        nearest_coords = non_zero_coords[indices]  # Coordinates in the original grid
        nearest_values = non_zero_values[indices]  # Values in the original grid
        
        iy = nearest_coords[:, 0].astype(int)  # rows (y)
        ix = nearest_coords[:, 1].astype(int)  # cols (x)
        hh_s_x = hh_dx[iy, ix]                 # ∂h/∂x at nearest coords
        hh_s_y = hh_dy[iy, ix]                 # ∂h/∂y at nearest coords
        sub_dis = subglacial_discharge[iy, ix] # sample discharge at same coords

        # Store coordinates and values for the branch segment
        branch_info[i] = {
            "skeleton_coords": segment_coords,  # Coordinates in the skeletonized image
            "nearest_original_coords": nearest_coords,  # Closest coordinates in original grid
            "nearest_original_values": nearest_values,  # Values at the nearest coordinates in original grid
            "slope_x" : hh_s_x,
            "slope_y" : hh_s_y,
            "sub_dis" : sub_dis
        }
        
    # Initialize empty lists to gather data across loop iterations
    x_coords_list = []
    y_coords_list = []
    #half_maxwidth_list = []
    unit_dir_vec_x_list = []
    unit_dir_vec_y_list = []
    slope_along_line_list = []
    subglacial_discharge_list = []
    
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
            #half_width_spline = smoothing_spline(new_indices)
    
            dir_vec_x = np.array(x_spline[1:-1]-x_spline[0:-2])
            dir_vec_y = np.array(y_spline[1:-1]-y_spline[0:-2])
            dir_vec_x = np.concatenate(([dir_vec_x[1]], dir_vec_x, [dir_vec_x[-1]]))
            dir_vec_y = np.concatenate(([dir_vec_y[1]], dir_vec_y, [dir_vec_y[-1]]))
            vec_len = np.zeros_like(dir_vec_y)    
            
            for i in range(len(dir_vec_y)):
                vec_len[i] = np.linalg.norm([dir_vec_x[i], dir_vec_y[i]])
            
            unit_dir_vec_x = dir_vec_x / vec_len
            unit_dir_vec_y = dir_vec_y / vec_len

            slope_x_original = branch_info[seg_num]["slope_x"][cut_indices]
            smoothing_spline = UnivariateSpline(original_indices, slope_x_original, s=len(x_coords)*sfac, k=3)  
            slope_x_spline = smoothing_spline(new_indices)
            slope_y_original = branch_info[seg_num]["slope_y"][cut_indices]
            smoothing_spline = UnivariateSpline(original_indices, slope_y_original, s=len(x_coords)*sfac, k=3)  
            slope_y_spline = smoothing_spline(new_indices)
            slope_along_line = np.abs(slope_x_spline*unit_dir_vec_x+slope_y_spline*unit_dir_vec_y)

            sub_dis_original = branch_info[seg_num]["sub_dis"][cut_indices]
            smoothing_spline = UnivariateSpline(original_indices, sub_dis_original, s=len(x_coords)*sfac, k=3)  
            sub_dis_spline = smoothing_spline(new_indices)

            # Append current segment data to each respective list
            x_coords_list.append(x_spline)
            y_coords_list.append(y_spline)
            #half_maxwidth_list.append(half_width_spline)
            unit_dir_vec_x_list.append(unit_dir_vec_x) 
            unit_dir_vec_y_list.append(unit_dir_vec_y)
            slope_along_line_list.append(slope_along_line)
            subglacial_discharge_list.append(sub_dis_spline)



        elif len(x) == 2:  # Perform a linear fit for segments with length 2
            # Linear interpolation between the two points
            x_spline = np.linspace(x_coords[0], x_coords[1], num=10)  # Adjust num for resolution
            y_spline = np.linspace(y_coords[0], y_coords[1], num=10)

            #half_width = branch_info[seg_num]["nearest_original_values"][cut_indices] / 2
            #half_width_spline = np.full_like(x_spline, np.mean(half_width))

            dir_vec_x = np.diff(x_coords)
            dir_vec_y = np.diff(y_coords)
            vec_len = np.linalg.norm([dir_vec_x, dir_vec_y])

            unit_dir_vec_x = np.full_like(x_spline, dir_vec_x / vec_len)
            unit_dir_vec_y = np.full_like(y_spline, dir_vec_y / vec_len)

            slope_x_original = branch_info[seg_num]["slope_x"][cut_indices]
            slope_x_spline = np.full_like(x_spline, np.mean(slope_x_original))
            slope_y_original = branch_info[seg_num]["slope_y"][cut_indices]
            slope_y_spline = np.full_like(x_spline, np.mean(slope_y_original))
            slope_along_line = np.abs(slope_x_spline*unit_dir_vec_x+slope_y_spline*unit_dir_vec_y)

            sub_dis_original = branch_info[seg_num]["sub_dis"][cut_indices]
            sub_dis_spline = np.full_like(x_spline, np.mean(sub_dis_original))            

            # Append current segment data to each respective list
            x_coords_list.append(x_spline)
            y_coords_list.append(y_spline)
            #half_maxwidth_list.append(half_width_spline)
            unit_dir_vec_x_list.append(unit_dir_vec_x) 
            unit_dir_vec_y_list.append(unit_dir_vec_y)
            slope_along_line_list.append(slope_along_line)
            subglacial_discharge_list.append(sub_dis_spline)


        elif len(x) == 1:  # Keep as a single point
            x_spline = x_coords
            y_spline = y_coords

            #half_width = branch_info[seg_num]["nearest_original_values"][cut_indices] / 2

            unit_dir_vec_x = np.array([0])  # No direction for a single point
            unit_dir_vec_y = np.array([0])

            slope_x_original = branch_info[seg_num]["slope_x"][cut_indices]
            slope_y_original = branch_info[seg_num]["slope_y"][cut_indices]
            slope_along_line = np.sqrt(slope_x_original**2+slope_y_original**2)
            
            sub_dis = branch_info[seg_num]["sub_dis"][cut_indices]

            # Append current segment data to each respective list
            x_coords_list.append(x_spline)
            y_coords_list.append(y_spline)
            #half_maxwidth_list.append(half_width)
            unit_dir_vec_x_list.append(unit_dir_vec_x) 
            unit_dir_vec_y_list.append(unit_dir_vec_y) 
            slope_along_line_list.append(slope_along_line)
            subglacial_discharge_list.append(sub_dis)

   
    x_coords = np.round(np.hstack(x_coords_list) / 100) * 100
    y_coords = np.round(np.hstack(y_coords_list) / 100) * 100
    #half_maxwidth = np.hstack(half_maxwidth_list)
    unit_dir_vec_x = np.hstack(unit_dir_vec_x_list)
    unit_dir_vec_y = np.hstack(unit_dir_vec_y_list) 
    slope_along_line = np.hstack(slope_along_line_list)
    Q_along_line = np.hstack(subglacial_discharge_list)

    if Q_along_line < 0:
        print('Q < 0')

    
    #Delete lists to free up memory
    del x_coords_list, y_coords_list, unit_dir_vec_x_list, unit_dir_vec_y_list, slope_along_line_list, subglacial_discharge_list#, nearest_ice_thickness_list, nearest_topo_list
    del branch_info
    gc.collect()

    return x_coords, y_coords, unit_dir_vec_x, unit_dir_vec_y, slope_along_line, Q_along_line


def TunnelNetworkEroder(timescaleflag, runtime, K1, K2, D15, rho_s, f_cc, phi, nx, ny, dx, dy, xmin, xmax, ymin, ymax, subglacial_water_flux, subglacial_discharge, topo, ice_thickness, potential_tunnels):
    
    ########## setting up grid ##########
    Ly = int(ny * dy)
    Lx = int(nx * dx)
    grid_x = np.arange(0, Lx, dx)
    grid_y = np.arange(0, Ly, dy)
    grid_x, grid_y = np.meshgrid(grid_x,grid_y)
    Lx = xmax-xmin
    Ly = ymax-ymin
    

    ########## calling function grid2linesegments to reduce tunnel valleys on grid to line segments ##########
    x_coords, y_coords, unit_dir_vec_x, unit_dir_vec_y, slope_along_line, Q_along_line  = grid2linesegments(potential_tunnels, phi, subglacial_discharge, dx, dy, grid_x, grid_y)
    

    ########## defining constants ##########
    mu_water = 1.79*1e-6 #kinematic viscosity of water m2 s-1
    c_bar = 1500/(2650*1000) #1500/1000000 # mass fraction
    m = 0.05
    rho_water = 1000
    g = 9.81
    k = 0.925
    rho_ice = 920
    s2yr = 365.25*24*60*60
    s2day = 60*60*24
    if timescaleflag == 1:
        timeconv = s2yr
    elif timescaleflag == 2:
        timeconv = s2day
    canal_halfwidth_lim = 300/2 # limit to the possible width of a tunnel valley


    ########## calculating depth hp, velocity up and tunnel width ##########
    R = rho_s/rho_ice-1
    v_s = R*g*D15**2/(18*mu_water+np.sqrt(0.75*R*g*D15**3))
    #v_s = R*g*D15**2/(18*mu_water)
    Re = v_s/np.sqrt(R*g*D15)
    hp = 85.1*D15*np.sqrt(Re/slope_along_line)
    up = np.sqrt(8*g*hp*slope_along_line/f_cc)
    canal_width = Q_along_line/(up*hp)
    canal_halfwidth = canal_width/2
    canal_halfwidth[canal_halfwidth>=canal_halfwidth_lim] = canal_halfwidth_lim


    ########## Initializing arrays for time loop ##########
    erosion_rate = np.zeros_like(x_coords)
    deposition_rate = np.zeros_like(x_coords)
    canal_depth = np.zeros_like(x_coords)
    x_tunnelside1 = -unit_dir_vec_y*canal_halfwidth+x_coords
    y_tunnelside1 = unit_dir_vec_x*canal_halfwidth+y_coords
    x_tunnelside2 = unit_dir_vec_y*canal_halfwidth+x_coords
    y_tunnelside2 = -unit_dir_vec_x*canal_halfwidth+y_coords    
    grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)   
    grid_tree = cKDTree(np.column_stack((grid_x.ravel(), grid_y.ravel())))
    num = 0
    

    ########## ENTERING TIME LOOP ##########
    while num <= runtime:            
     
        ########## recalculating positions of tunnel valleys ########## 
        tunnel_valley_locations = mark_tunnel_cells(subglacial_discharge,0.1)
        potential_tunnels[tunnel_valley_locations>potential_tunnels] = 1
        x_coords_new, y_coords_new, unit_dir_vec_x_new, unit_dir_vec_y_new, slope_along_line_new, Q_along_line_new  = grid2linesegments(tunnel_valley_locations, phi, subglacial_discharge, dx, dy, grid_x, grid_y)
        

        ########## adding new active tunnel valley cells to existing arrays ##########    
        A_xy = np.column_stack([x_coords, y_coords])
        B_xy = np.column_stack([x_coords_new, y_coords_new])
        A_set = set(map(tuple, A_xy))
        is_new = np.array([tuple(pt) not in A_set for pt in B_xy], dtype=bool)
        canal_depth_new = np.zeros_like(x_coords_new[is_new])
        canal_width_new = np.zeros_like(x_coords_new[is_new])
        x_coords = np.concatenate([x_coords, x_coords_new[is_new]])
        y_coords = np.concatenate([y_coords, y_coords_new[is_new]])
        unit_dir_vec_x = np.concatenate([unit_dir_vec_x, unit_dir_vec_x_new[is_new]])
        unit_dir_vec_y = np.concatenate([unit_dir_vec_y, unit_dir_vec_y_new[is_new]])
        slope_along_line = np.concatenate([slope_along_line, slope_along_line_new[is_new]])
        Q_along_line = np.concatenate([Q_along_line, Q_along_line_new[is_new]])
        erosion_rate_new = np.zeros_like(x_coords_new)
        deposition_rate_new = np.zeros_like(x_coords_new)
        erosion_rate = np.concatenate([erosion_rate, erosion_rate_new[is_new]])
        deposition_rate = np.concatenate([deposition_rate, deposition_rate_new[is_new]])
        canal_depth = np.concatenate([canal_depth, canal_depth_new])
        canal_width = np.concatenate([canal_width, canal_width_new])
        canal_halfwidth = canal_width/2
        canal_halfwidth[canal_halfwidth>=canal_halfwidth_lim] = canal_halfwidth_lim
        x_tunnelside1 = -unit_dir_vec_y*canal_halfwidth+x_coords
        y_tunnelside1 = unit_dir_vec_x*canal_halfwidth+y_coords
        x_tunnelside2 = unit_dir_vec_y*canal_halfwidth+x_coords
        y_tunnelside2 = -unit_dir_vec_x*canal_halfwidth+y_coords


        ########## computing depth, velocity and width ##########    
        hp = 85.1*D15*np.sqrt(Re/slope_along_line)
        up = np.sqrt(8*g*hp*slope_along_line/f_cc)
        canal_width = Q_along_line/(up*hp)
        canal_halfwidth = canal_width/2
        canal_halfwidth[canal_halfwidth>=canal_halfwidth_lim] = canal_halfwidth_lim
        hp[canal_halfwidth>=canal_halfwidth_lim] = (Q_along_line[canal_halfwidth>=canal_halfwidth_lim]/(canal_halfwidth_lim*2*np.sqrt(8*g*slope_along_line[canal_halfwidth>=canal_halfwidth_lim]/f_cc)))**(2/3)
        up[canal_halfwidth>=canal_halfwidth_lim] = np.sqrt(8*g*hp[canal_halfwidth>=canal_halfwidth_lim]*slope_along_line[canal_halfwidth>=canal_halfwidth_lim]/f_cc)


        ########## looping through each tunnel valley cell to compute discharge if tunnel valley is wider than a single cell ##########    
        num_points = 60  # Number of points to sample along each line
        discharge_across_section_values = np.zeros(len(x_tunnelside1))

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
            
            unique_values, counts = np.unique(discharge_values, return_counts=True)
            spacing = canal_halfwidth[i]*2/num_points
            dist_in_cells = counts*spacing
            fraction_of_cells = dist_in_cells/dx
            discharge_in_cells = unique_values*fraction_of_cells
            discharge_across_section = np.sum(discharge_in_cells)
            
            # Store the discharge value for this transect in the array
            discharge_across_section_values[i] = discharge_across_section
        discharge_across_section_values[canal_halfwidth*2<=dx] = Q_along_line[canal_halfwidth*2<=dx] # if tunnel is no wider than a single cell just use discharge in that cell

        ########## calculating the net erosion at each tunnel valley cell ##########    
        ss = 1/8*f_cc*rho_water*up**2
        ss_c = m*D15*g*(rho_s-rho_water) #+yield_strength
        theta = ss/((rho_s-rho_water)*g*D15)
        theta_c = ss_c/((rho_s-rho_water)*g*D15)
        theta_max = 1000 # 1-10
        L_conc = 1000
        porosity = 0.3

        erosion_rate = K1 * v_s * np.minimum(np.maximum((theta-theta_c),0),theta_max)**(3/2)
        deposition_rate = K2 * v_s * c_bar * (g*(rho_s-rho_water)*D15/ss)
        erosion_rate[np.isnan(erosion_rate)] = 0
        erosion_rate[np.isinf(erosion_rate)] = 0
        deposition_rate[np.isnan(deposition_rate)] = 0
        deposition_rate[np.isinf(deposition_rate)] = 0

        net_erosion = np.minimum(erosion_rate-deposition_rate,discharge_across_section_values*c_bar/(0.1*canal_halfwidth*2*L_conc*(1-porosity)))
        #net_erosion = discharge_across_section_values*c_bar/(0.1*canal_halfwidth*2*L_conc*(1-porosity))
        #net_erosion = erosion_rate-deposition_rate

        ########## calculating the depth of the tunnel valley based on the net erosion rate ##########
        if num == 0:
            canal_depth = np.zeros_like(x_coords)
        canal_depth += net_erosion*timeconv

        ########## interpolating the depth from line segments to raster grid ##########    
        transect_pointdist = np.linspace(0,canal_halfwidth,3)
        x_transect_tunnelside1 = -unit_dir_vec_y*transect_pointdist+x_coords
        y_transect_tunnelside1 = unit_dir_vec_x*transect_pointdist+y_coords
        x_transect_tunnelside2 = unit_dir_vec_y*transect_pointdist+x_coords
        y_transect_tunnelside2 = -unit_dir_vec_x*transect_pointdist+y_coords
        depth_transect = np.ones_like(transect_pointdist)*canal_depth
        x_points = np.hstack([x_transect_tunnelside1, x_transect_tunnelside2]).flatten()
        y_points = np.hstack([y_transect_tunnelside1, y_transect_tunnelside2]).flatten()
        depth_values = np.hstack([depth_transect, depth_transect]).flatten()
        points = np.column_stack((x_points, y_points))
        depth_interp = griddata(points, depth_values, (grid_x, grid_y), method='nearest', fill_value=0.0)
        tree = cKDTree(points)
        grid_points = np.column_stack((grid_x.ravel(), grid_y.ravel()))
        distances, indices = tree.query(grid_points)
        tolerance = dx
        mask = distances > tolerance
        depth_interp_flat = depth_interp.ravel()
        depth_interp_flat[mask] = 0
        depth_interp = depth_interp_flat.reshape(grid_x.shape) 
        
        ########## calculating hydraulic potential and recompute subglacial discharge for next time step ##########
        topo_ero = topo-depth_interp 
        topo_ero[topo_ero>topo]=topo[topo_ero>topo]

        phi = rho_water*g*(topo_ero-0.4*ice_thickness) + k*rho_ice*g*ice_thickness
        flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()])
        subglacial_flow = flow_graph.update_routes(phi)
        subglacial_flow = None
        discharge = flow_graph.accumulate(subglacial_water_flux)    
        subglacial_discharge = discharge/(365.25*24*60*60)
        subglacial_discharge[ice_thickness==0] = 0.0
        subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0

        num += 1

    output = {'erosion_rate': erosion_rate,'deposition_rate': deposition_rate,'depth_grid': depth_interp, 'subglacial_discharge': subglacial_discharge, 'x_coords': x_coords, 'y_coords': y_coords, 'dir_x': unit_dir_vec_x, 'dir_y': unit_dir_vec_y, 'slope': slope_along_line}
    
    return output
