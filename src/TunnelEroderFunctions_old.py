import numpy as np
from scipy.spatial import Voronoi, KDTree
from scipy.ndimage import convolve, label, sum as nd_sum
from shapely.geometry import Polygon, Point
from rtree import index
import gc

import networkx as netx
from scipy.ndimage import binary_dilation, generate_binary_structure
from skimage.morphology import skeletonize
from scipy.spatial import cKDTree
from scipy.interpolate import interp2d
from scipy.interpolate import griddata
from scipy.interpolate import RegularGridInterpolator

from scipy.ndimage import distance_transform_edt
from scipy.ndimage import maximum_filter
from scipy.interpolate import RBFInterpolator
from scipy.interpolate import splprep, splrep, splev, BSpline
from scipy.integrate import quad
from scipy.interpolate import UnivariateSpline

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
    # Create an output grid initialized to zero (or np.nan if you prefer)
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


def TunnelNetworkEroder(min_discharge, canal_ratio, initial_depth, runtime, K1, K2, D15, rho_s, f_cc, phi, nx, ny, dx, dy, xmin, xmax, ymin, ymax, subglacial_water_flux, subglacial_discharge, topo, ice_thickness, potential_tunnels):
    
    input_grid_x = np.arange(xmin, xmax + dx, dx)
    input_grid_y = np.arange(ymin, ymax + dy, dy)
    grid_x, grid_y = np.meshgrid(input_grid_x, input_grid_y)
    
    # Find the shortest distance from each cell to the edge of of the tunnel cell network 
    channels = potential_tunnels
    distance_grid = distance_transform_edt(channels == 1)
    scaled_distance_grid = np.sqrt((distance_grid * dx)**2 + (distance_grid * dy)**2)*2
    radius = 1# Define your radius here
    max_values_grid = sliding_window_maximum(channels, scaled_distance_grid, radius)
    max_values_grid[scaled_distance_grid < max_values_grid] = 0
    
    # Skeletonize the grid
    skeleton = skeletonize(max_values_grid > 0).astype(np.uint8)

    # Label each connected component with improved connectivity
    # - Increase connectivity to consider nearby points as the same segment
    structure = generate_binary_structure(2, 2)  # 2-connectivity structure
    skeleton_dilated = binary_dilation(skeleton, structure, iterations=2)
    labeled_array, num_features = label(skeleton_dilated, structure=structure)

    # Identify branch points using neighbor counting, adjusted to avoid over-segmentation
    # - Define a kernel to detect pixels with 3+ neighbors (branch points)
    kernel = np.array([[1, 1, 1],
                       [1, 10, 1],
                       [1, 1, 1]], dtype=np.uint8)

    neighbors = np.convolve(skeleton.flatten(), kernel.flatten(), 'same').reshape(skeleton.shape)
    branch_points = (neighbors == 13).astype(np.uint8)  # Tweak threshold if necessary

    # Convert branch points to (x, y) coordinates
    branch_points_coords = np.column_stack(np.where(branch_points > 0))

    # Initialize graph structure to connect segments based on endpoints and branches
    G = netx.Graph()

    # Improve connectivity by connecting nearby segments within a threshold distance
    # Only endpoints far from others are kept as true endpoints to avoid over-segmentation
    distance_threshold = 1  # Customize this threshold
    for i in range(1, num_features + 1):
        segment = (labeled_array == i).astype(np.uint8)
        segment_coords = np.column_stack(np.where(segment > 0))
    
        if len(segment_coords) < 2:
            continue  # Skip if segment has less than 2 points

        # Get the endpoints of each segment
        start, end = tuple(segment_coords[0]), tuple(segment_coords[-1])

        # Check distance to other endpoints to reduce over-segmentation
        if np.any(np.linalg.norm(segment_coords - segment_coords[0], axis=1) > distance_threshold):
            G.add_node(start, type="endpoint")
        if np.any(np.linalg.norm(segment_coords - segment_coords[-1], axis=1) > distance_threshold):
            G.add_node(end, type="endpoint")
    
        G.add_edge(start, end, label=i)

        # Attach branch points nearby to the segment
        for branch in branch_points_coords:
            if np.any(np.all(branch == segment_coords, axis=1)):
                G.add_node(tuple(branch), type="branch")
                G.add_edge(start, tuple(branch), label=i)
                G.add_edge(end, tuple(branch), label=i)
    # Get coordinates of non-zero points in the original grid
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
        #nearest_ice_thickness = ice_thickness[indices]
        #nearest_topo = topo[indices]

        # Store coordinates and values for the branch segment
        branch_info[i] = {
            "skeleton_coords": segment_coords,  # Coordinates in the skeletonized image
            "nearest_original_coords": nearest_coords,  # Closest coordinates in original grid
            "nearest_original_values": nearest_values  # Values at the nearest coordinates in original grid
            #"nearest_ice_thickness": nearest_ice_thickness,
            #"nearest_topo": nearest_topo
        }
        
    # Initialize empty lists to gather data across loop iterations
    x_coords_list = []
    y_coords_list = []
    half_maxwidth_list = []
    unit_dir_vec_x_list = []
    unit_dir_vec_y_list = []
    #x_tunnelside1_list = []
    #y_tunnelside1_list = []
    #x_tunnelside2_list = []
    #y_tunnelside2_list = []
    #nearest_ice_thickness_list = []
    #nearest_topo_list = []
    
    for seg_num in range(1,num_features + 1):
        cut_branch, cut_indices = np.unique(branch_info[seg_num]["nearest_original_coords"][:,:], axis=0, return_index=True)
        y = cut_branch[:,0]
        x = cut_branch[:,1]
        x_coords = grid_x[y,x]
        y_coords = grid_y[y,x]
    
        sfac = 200000 #just a smoothing factor for the spline to keep the tunnel segments in line
            
        #if len(x)<=3 and seg_num < num_features:
            # next_segment = branch_info.get(seg_num + 1)
            # Merge current segment data into the next segment
            # next_segment["skeleton_coords"].extend(branch_info[seg_num]["skeleton_coords"])
            # next_segment["nearest_original_coords"].extend(branch_info[seg_num]["nearest_original_coords"])
            # next_segment["nearest_original_values"].extend(branch_info[seg_num]["nearest_original_values"])
            #branch_info[seg_num+1]["skeleton_coords"] = np.concatenate((branch_info[seg_num+1]["skeleton_coords"], branch_info[seg_num]["skeleton_coords"]))
            #branch_info[seg_num+1]["nearest_original_coords"] = np.concatenate((branch_info[seg_num+1]["nearest_original_coords"], branch_info[seg_num]["nearest_original_coords"]))
            #branch_info[seg_num+1]["nearest_original_values"] = np.concatenate((branch_info[seg_num+1]["nearest_original_values"], branch_info[seg_num]["nearest_original_values"]))
            #continue

        if len(x)>3:    
            tck, u = splprep([x_coords, y_coords], s=len(x_coords)*sfac, k=3) 
            u_fine = np.linspace(np.min(u), np.max(u), len(x_coords)*4)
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
            
            # Calculate the 90-degree/-90-degree rotated orthogonal vectors
            #x_maxtunnelside1 = -unit_dir_vec_y*half_width_spline+x_spline
            #y_maxtunnelside1 = unit_dir_vec_x*half_width_spline+y_spline
            #x_maxtunnelside2 = unit_dir_vec_y*half_width_spline+x_spline
            #y_maxtunnelside2 = -unit_dir_vec_x*half_width_spline+y_spline
            
            # Append current segment data to each respective list
            x_coords_list.append(x_spline)
            y_coords_list.append(y_spline)
            half_maxwidth_list.append(half_width_spline)
            unit_dir_vec_x_list.append(unit_dir_vec_x) 
            unit_dir_vec_y_list.append(unit_dir_vec_y)
            
            #x_tunnelside1_list.append(x_maxtunnelside1)
            #y_tunnelside1_list.append(y_maxtunnelside1)
            #x_tunnelside2_list.append(x_maxtunnelside2)
            #y_tunnelside2_list.append(y_maxtunnelside2)
            #nearest_ice_thickness_list.append(branch_info[seg_num]["nearest_ice_thickness"])
            #nearest_topo_list.append(branch_info[seg_num]["nearest_topo"])
        
        else:
            print('Segment number: ',seg_num, ' Removed. Segment was too short...')    
    
    #x_coords = np.asarray(x_coords_list)
    #y_coords = np.asarray(y_coords_list)
    #half_maxwidth = np.asarray(half_maxwidth_list)
    #unit_dir_vec_x = np.asarray(unit_dir_vec_x_list)
    #unit_dir_vec_y = np.asarray(unit_dir_vec_y_list)
    
    x_coords = np.hstack(x_coords_list)
    y_coords = np.hstack(y_coords_list)
    half_maxwidth = np.hstack(half_maxwidth_list)
    unit_dir_vec_x = np.hstack(unit_dir_vec_x_list)
    unit_dir_vec_y = np.hstack(unit_dir_vec_y_list)   
    
    
    
    #x_tunnelside1 = np.array(x_tunnelside1_list)
    #y_tunnelside1 = np.array(y_tunnelside1_list)
    #x_tunnelside2 = np.array(x_tunnelside2_list)
    #y_tunnelside2 = np.array(y_tunnelside2_list)
    #nearest_ice_thickness = np.array(nearest_ice_thickness_list)
    #nearest_topo = np.array(nearest_topo_list)

    
    #Delete lists to free up memory
    del x_coords_list, y_coords_list, half_maxwidth_list, unit_dir_vec_x_list, unit_dir_vec_y_list#, nearest_ice_thickness_list, nearest_topo_list
    del branch_info
    gc.collect()
    
    Lx = xmax-xmin
    Ly = ymax-ymin
    
    #subglacial_canals = mark_tunnel_cells(subglacial_discharge,min_discharge)
    subglacial_canals = potential_tunnels
    subglacial_canals = subglacial_canals.astype(float)
    #canal_width = initial_depth*canal_ratio
    
    mu_water = 1.78*1e-3 #viscosity of water
    c_bar = 1500/1000000 # mass fraction
    m = 0.025
    rho_water = 1000
    g = 9.8
    k = 0.925
    rho_ice = 920
    s2yr = 365.25*24*60*60
    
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
    #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter()]) #, fs.MultiFlowRouter()    
    #flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()]) #, fs.MultiFlowRouter()    
    grid_tree = cKDTree(np.column_stack((grid_x.ravel(), grid_y.ravel())))
    
    num = 0
    
    start = time.time()
    while num <= runtime:            
        if num > 0:
            canal_depth += (erosion_rate-deposition_rate)*s2yr
        else:
            canal_depth = np.ones_like(x_coords)*initial_depth
        
        maximum_depth = 600 #half_maxwidth*2/canal_ratio
        if np.any(canal_depth >= maximum_depth):
            #canal_depth[canal_depth >= maximum_depth] = maximum_depth[canal_depth >= maximum_depth] 
            canal_depth[canal_depth >= maximum_depth] = maximum_depth
        canal_depth[canal_depth<0] = 0
        canal_halfwidth = canal_depth*canal_ratio/2
        
        # FIGURE OUT HOW TO UPDATE DISCHARGE EVERY 20 YRS 
        if num % 2000 == 0 and num != 0:
            print('20 years has passed...Current Time: ',num,' years')
            #canal_halfwidth = canal_depth*canal_ratio/2
            transect_pointdist = np.linspace(0,canal_halfwidth,8)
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
            
            depth_interp = griddata(points, depth_values, (grid_x, grid_y), method='linear', fill_value=0.0)*channels
            topo_ero = topo-depth_interp
            
            phi = rho_water*g*topo_ero + k*rho_ice*g*ice_thickness
            phi_slope_x, phi_slope_y = np.gradient(phi, dx, dy)
            phi_slope = np.sqrt(phi_slope_x**2 + phi_slope_y**2)
            phi_slope_x = None
            phi_slope_y = None
            Qmax = 2*np.pi/2**(1/3)*(depth_interp*depth_interp*canal_ratio*np.pi/4)**(4/3)*(1/m)*np.sqrt(phi_slope/(rho_water*g))
            phi_slope = None
            
            flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()])
            subglacial_flow = flow_graph.update_routes(phi)
            subglacial_flow = None
            discharge = flow_graph.accumulate(subglacial_water_flux)
                
            subglacial_discharge = discharge/(365.25*24*60*60)
            subglacial_discharge[ice_thickness==0] = 0.0
            subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0
            subglacial_discharge[subglacial_discharge>Qmax] = Qmax[subglacial_discharge>Qmax]

        
        #interp = interp2d(input_grid_x, input_grid_y, subglacial_discharge, kind='linear')
        
        num_points = 60  # Number of points to sample along each line

        # Initialize an array to store discharge values for each transect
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
            # Find the nearest neighbors in the grid for each point in line_x, line_y
            transect_points = np.column_stack((line_x, line_y))
    
            # Query KDTree to find the nearest neighbors
            nearest_indices = grid_tree.query(transect_points, k=1)[1]
    
            # Retrieve the corresponding subglacial_discharge values using the indices
            discharge_values = subglacial_discharge.ravel()[nearest_indices]  # Flatten subglacial_discharge for indexing
            #average_discharge = np.mean(discharge_values)/dx
            #if average_discharge == 0:
                #print('discharge stopped',num)
            # Interpolate discharge values along the line
            #discharge_values = interp(line_x, line_y)
            
            unique_values, counts = np.unique(discharge_values, return_counts=True)
            spacing = canal_halfwidth[i]*2/num_points
            dist_in_cells = counts*spacing
            fraction_of_cells = dist_in_cells/dx
            discharge_in_cells = unique_values*fraction_of_cells
            
            discharge_across_section = np.sum(discharge_in_cells)
            #discharge_across_section = average_discharge*canal_halfwidth[i]*2
            
            # Store the discharge value for this transect in the array
            discharge_across_section_values[i] = discharge_across_section              
        
        #print('mean discharge = ',np.mean(discharge_across_section_values))
        #print('mean depth = ',np.mean(canal_depth))

        erosion_rate = K1 * (v_s / (((canal_depth*canal_ratio)/canal_depth)**3)) * (np.maximum((1/8*f_cc*rho_water*(discharge_across_section_values/(canal_depth*canal_depth*canal_ratio*np.pi/4))) - ss_k, 0) / (g * (rho_s - rho_water) * D15)) ** 1.5
        deposition_rate = K2 * v_s / (((canal_depth*canal_ratio)/canal_depth)**3)*c_bar*np.sqrt(g*D15*(rho_s-rho_water)/(1/8*f_cc*rho_water*(discharge_across_section_values/(canal_depth*canal_depth*canal_ratio*np.pi/4))))
        
        erosion_rate[np.isnan(erosion_rate)] = 0
        deposition_rate[np.isnan(deposition_rate)] = 0
        deposition_rate[np.isinf(deposition_rate)] = 0
        
        num += 1
    
    output = {'erosion_rate': erosion_rate,'deposition_rate': deposition_rate,'tunnel_depth': canal_depth, 'subglacial_discharge': subglacial_discharge, 'x_coords': x_coords, 'y_coords': y_coords, 'dir_x': unit_dir_vec_x, 'dir_y': unit_dir_vec_y}
    
    return output