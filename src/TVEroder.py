import numpy as np
import fastscapelib as fs

import os
import inspect
import matplotlib.pyplot as plt
from datetime import datetime

import warnings
warnings.filterwarnings('ignore') 

def get_ice_margin_mask(active_mask):
    """Return active cells that border the inactive domain in 8-connectivity."""
    active_mask = np.asarray(active_mask, dtype=bool)
    padded = np.pad(active_mask, 1, mode="constant", constant_values=False)
    surrounded = np.ones_like(active_mask, dtype=bool)
    ny, nx = active_mask.shape
    for row_offset in (-1, 0, 1):
        for col_offset in (-1, 0, 1):
            if row_offset == 0 and col_offset == 0:
                continue
            surrounded &= padded[
                1 + row_offset:1 + row_offset + ny,
                1 + col_offset:1 + col_offset + nx,
            ]
    return active_mask & ~surrounded


def build_flow_routing_grid(nx, ny, Lx, Ly, ice_thickness, mask_ice_free_cells=False):
    """Build a raster grid, optionally excluding ice-free cells from routing."""
    if not mask_ice_free_cells:
        return fs.RasterGrid.from_length(
            [ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE
        )

    active_mask = np.isfinite(ice_thickness) & (ice_thickness > 0.0)
    if not np.any(active_mask):
        raise ValueError("ice-mask routing requires at least one ice-covered cell")

    margin_mask = get_ice_margin_mask(active_mask)
    node_status = {
        tuple(index): fs.NodeStatus.GHOST
        for index in np.argwhere(~active_mask)
    }
    node_status.update(
        {
            tuple(index): fs.NodeStatus.FIXED_VALUE
            for index in np.argwhere(margin_mask)
        }
    )
    return fs.RasterGrid.from_length(
        [ny, nx],
        [Ly, Lx],
        fs.NodeStatus.FIXED_VALUE,
        node_status,
    )


def build_flow_graph(grid, flow_router):
    if flow_router == 'single':
        return fs.FlowGraph(
            grid,
            [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()],
        )
    if flow_router == 'multi':
        return fs.FlowGraph(
            grid,
            [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()],
        )
    raise ValueError("FlowRouter must be 'single' or 'multi'")


def getSubglacialMeltwater(nx, ny, Lx, Ly, bmr, moulin_melt, ice_thickness, phi, FlowRouter, mask_ice_free_cells=False):
    
    """
    Calculates the Subglacial Meltwater Discharge using a basal melt rate (uniform or gridded) and surface melt routed through moulins

    Args:
        nx: number of grid points in x [m]
        ny: number of grid points in y [m]
        Lx: grid length x [m]
        Ly: grid length y [m]
        bmr: basal melt rate grid or scalar [m/s]
        moulin_melt: moulin melt rate grid [m/s]
        ice_thickness: ice thickness grid [m]
        FlowRouter: *single* for D8 or *multi* for Dinf

    Returns:
        subglacial_water_flux: water entering cells [m/s]
        subglacial_discharge: subglacial water discharge [m^3/s]
    """
   
    subglacial_water_flux = np.asarray(moulin_melt + bmr).copy() #should be L/T (m/s)
    active_mask = np.isfinite(ice_thickness) & (ice_thickness > 0.0)
    if mask_ice_free_cells:
        subglacial_water_flux[~active_mask] = 0.0

    grid = build_flow_routing_grid(
        nx, ny, Lx, Ly, ice_thickness, mask_ice_free_cells
    )
    flow_graph = build_flow_graph(grid, FlowRouter)
    
    rho_water = 1000
    g = 9.81
    hydraulic_head = phi/(rho_water*g)

    hydraulic_head_updated = flow_graph.update_routes(hydraulic_head)    
    subglacial_discharge = flow_graph.accumulate(subglacial_water_flux)
    subglacial_discharge[~active_mask] = 0.0
    subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0
    
    return subglacial_water_flux, subglacial_discharge

def getHydraulicPotential(ice_thickness, topography, k):
    rho_ice = 920
    rho_water = 1000
    g = 9.81

    return rho_water*g*topography + k*rho_ice*g*ice_thickness


def getHydraulicHead(ice_thickness, topography, k):
    phi = getHydraulicPotential(ice_thickness, topography, k)
    phi = phi.copy()
    phi[ice_thickness==0] = 0.0
    rho_water = 1000
    g = 9.81
    hhead = phi/(rho_water*g)

    return phi, hhead    


def make_plot(X_plot, Y_plot, plotname: str, outdir):
    
    # Determine label names from the variable names passed into the function
    frame = inspect.currentframe().f_back
    name_map = {id(v): k for k, v in frame.f_locals.items()}
    x_label = name_map.get(id(X_plot), "X")
    y_label = name_map.get(id(Y_plot), "Y")

    # Flatten data if they are 2D grids
    y = Y_plot.ravel()
    if isinstance(X_plot, (float, int)):
        x = X_plot*np.ones_like(y)
    else:
        x = X_plot.ravel()

    os.makedirs(outdir, exist_ok=True)

    # Timestamp
    timestamp = datetime.now().strftime("%H%M%S")
    #filename = f"{plotname}_{timestamp}.png"
    filename = f"{plotname}.png"
    filepath = os.path.join(outdir, filename)

    # Plot
    plt.figure(figsize=(10, 10))
    plt.loglog(x, y, 'o', markersize=3)   # ← key change
    plt.xlabel(x_label)
    plt.ylabel(y_label)
    plt.title(plotname)
    plt.tight_layout()
    plt.savefig(filepath, dpi=150)
    plt.close()

    return filepath


def rasterize_segment_overlap_weights(x1, y1, x2, y2, nx, ny, dx, dy, x0, y0):
    """Return grid-cell overlap fractions for a segment on a regular raster."""
    segment_dx = x2 - x1
    segment_dy = y2 - y1
    segment_length = np.hypot(segment_dx, segment_dy)
    if segment_length == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=float)

    t_values = [0.0, 1.0]

    if segment_dx != 0:
        x_min = min(x1, x2)
        x_max = max(x1, x2)
        first_boundary = int(np.floor((x_min - x0) / dx + 0.5))
        last_boundary = int(np.ceil((x_max - x0) / dx - 0.5))
        for boundary_index in range(first_boundary, last_boundary + 1):
            boundary_x = x0 + (boundary_index + 0.5) * dx
            if x_min < boundary_x < x_max:
                t_values.append((boundary_x - x1) / segment_dx)

    if segment_dy != 0:
        y_min = min(y1, y2)
        y_max = max(y1, y2)
        first_boundary = int(np.floor((y_min - y0) / dy + 0.5))
        last_boundary = int(np.ceil((y_max - y0) / dy - 0.5))
        for boundary_index in range(first_boundary, last_boundary + 1):
            boundary_y = y0 + (boundary_index + 0.5) * dy
            if y_min < boundary_y < y_max:
                t_values.append((boundary_y - y1) / segment_dy)

    t = np.array(sorted(set(np.round(t_values, 14))))
    flat_indices = []
    weights = []

    for start, stop in zip(t[:-1], t[1:]):
        if stop <= start:
            continue
        midpoint = 0.5 * (start + stop)
        midpoint_x = x1 + segment_dx * midpoint
        midpoint_y = y1 + segment_dy * midpoint
        col = int(np.floor((midpoint_x - x0) / dx + 0.5))
        row = int(np.floor((midpoint_y - y0) / dy + 0.5))
        if not (0 <= row < ny and 0 <= col < nx):
            continue

        overlap_length = (stop - start) * segment_length
        flat_indices.append(row * nx + col)
        weights.append(min(overlap_length / dx, 1.0))

    if not flat_indices:
        return np.array([], dtype=np.int64), np.array([], dtype=float)

    flat_indices = np.array(flat_indices, dtype=np.int64)
    weights = np.array(weights, dtype=float)
    order = np.argsort(flat_indices)
    flat_sorted = flat_indices[order]
    weights_sorted = weights[order]
    starts = np.r_[True, flat_sorted[1:] != flat_sorted[:-1]]
    idx_starts = np.flatnonzero(starts)
    flat_unique = flat_sorted[idx_starts]
    weight_sum = np.add.reduceat(weights_sorted, idx_starts)

    return flat_unique, np.minimum(weight_sum, 1.0)


def get_primary_downstream_path_direction(receivers, receiver_weights, nx, ny, dx, dy, downstream_cells):
    """Return a smoothed downstream direction by following primary receivers."""
    n_nodes = nx * ny
    idx = np.arange(n_nodes)
    row = idx // nx
    col = idx % nx

    primary_receiver = receivers[idx, np.argmax(receiver_weights, axis=1)].astype(np.int64)
    current = idx.copy()
    for _ in range(max(1, downstream_cells)):
        next_node = primary_receiver[current]
        current = np.where(next_node == current, current, next_node)

    target_row = current // nx
    target_col = current % nx
    vx = (target_col - col) * dx
    vy = (target_row - row) * dy
    length = np.hypot(vx, vy)

    ux = np.zeros(n_nodes, dtype=float)
    uy = np.zeros(n_nodes, dtype=float)
    valid = length > 0
    ux[valid] = vx[valid] / length[valid]
    uy[valid] = vy[valid] / length[valid]

    return ux.reshape((ny, nx)), uy.reshape((ny, nx)), valid.reshape((ny, nx))


def get_channel_orientation_vectors(
    method,
    downstream_cells,
    hh_dx,
    hh_dy,
    receivers,
    receiver_weights,
    nx,
    ny,
    dx,
    dy,
    fallback_x,
    fallback_y,
):
    """Return flow-direction vectors used only for channel-width orientation."""
    path_x, path_y, path_valid = get_primary_downstream_path_direction(
        receivers, receiver_weights, nx, ny, dx, dy, downstream_cells
    )

    if method == "routing_path":
        orientation_x = np.where(path_valid, path_x, fallback_x)
        orientation_y = np.where(path_valid, path_y, fallback_y)
    elif method == "hydraulic_gradient":
        gradient_x = -hh_dx
        gradient_y = -hh_dy
        gradient_length = np.hypot(gradient_x, gradient_y)
        gradient_valid = gradient_length > 0
        gradient_unit_x = np.zeros_like(gradient_x, dtype=float)
        gradient_unit_y = np.zeros_like(gradient_y, dtype=float)
        gradient_unit_x[gradient_valid] = gradient_x[gradient_valid] / gradient_length[gradient_valid]
        gradient_unit_y[gradient_valid] = gradient_y[gradient_valid] / gradient_length[gradient_valid]
        orientation_x = np.where(gradient_valid, gradient_unit_x, path_x)
        orientation_y = np.where(gradient_valid, gradient_unit_y, path_y)
        fallback_mask = ~(gradient_valid | path_valid)
        orientation_x = np.where(fallback_mask, fallback_x, orientation_x)
        orientation_y = np.where(fallback_mask, fallback_y, orientation_y)
    else:
        raise ValueError("channel_orientation must be 'hydraulic_gradient' or 'routing_path'")

    length = np.hypot(orientation_x, orientation_y)
    valid = length > 0
    orientation_x = np.where(valid, orientation_x / length, fallback_x)
    orientation_y = np.where(valid, orientation_y / length, fallback_y)

    return orientation_x, orientation_y



DEPOSITION_MODES = {
    "zero_deposition",
    "cap_initial_bed",
    "allow_aggradation",
}


def apply_bed_change(topo, initial_topo, final_change, dt, deposition_mode):
    """Apply signed bed change and return updated topography plus applied dz."""
    if deposition_mode not in DEPOSITION_MODES:
        raise ValueError(
            "deposition_mode must be one of: "
            "'zero_deposition', 'cap_initial_bed', 'allow_aggradation'"
        )

    desired_dz = final_change * dt
    if deposition_mode == "zero_deposition":
        desired_dz = np.maximum(desired_dz, 0.0)
        topo_new = topo - desired_dz
    elif deposition_mode == "cap_initial_bed":
        topo_candidate = topo - desired_dz
        topo_new = np.minimum(topo_candidate, initial_topo)
    else:
        topo_new = topo - desired_dz

    applied_dz = topo - topo_new
    return topo_new, applied_dz


def accumulate_cell_contributions(change_flat, flat_idx, contribution, deposition_mode):
    """Accumulate repeated contributions to raster cells for one timestep."""
    if deposition_mode == "zero_deposition":
        np.maximum.at(change_flat, flat_idx, np.maximum(contribution, 0.0))
    else:
        np.add.at(change_flat, flat_idx, contribution)


def combine_grid_changes(narrow_scaled, narrow_mask, neighbor_change, deposition_mode):
    """Combine sub-grid narrow-channel and rasterized wide-channel changes."""
    final_change = np.zeros_like(narrow_scaled)
    if deposition_mode == "zero_deposition":
        narrow_positive = np.zeros_like(narrow_scaled)
        narrow_positive[narrow_mask] = np.maximum(narrow_scaled[narrow_mask], 0.0)
        return np.maximum(narrow_positive, np.maximum(neighbor_change, 0.0))

    final_change[narrow_mask] += narrow_scaled[narrow_mask]
    final_change += neighbor_change
    return final_change


def TunnelEroder(nsteps, dt, K1, K2, D15, rho_s, f_cc, c_bar, Wmax, L_conc, poro, eta, k, phi, nx, ny, dx, dy, Lx, Ly, subglacial_water_flux, subglacial_discharge, topo, ice_thickness, FlowRouter, channel_orientation, orientation_downstream_cells, diagnosticsFlag, print_all_time_steps, diagnostics_dir=None, saved_step_indices=None, maintain_fixed_ice_surface=True, deposition_mode="cap_initial_bed", mask_ice_free_cells=False):
    
    """
    Itteratively calculates the canal depth using the steady state erosion equation from Walter & Fowler 1994 but doing so using less ram than CanalEroder2 

    Args:
        nsteps: number of model time steps
        dt: time-step length [s]
        K1: erosion constant [m/s]
        K2: deposition constant [m/s]
        D15: 15th-percentile grain size distribution grid or scalar
        rho_s: sediment density [kg/m^3]
        f_cc: channel roughness parameter
        c_bar: volumetric suspended sediment concentration
        Wmax: maximum channel width
        L_conc: concentration adjustment length scale
        poro: sediment porosity
        eta: fraction of channel bed actively eroding in the sediment-flux cap
        k: flotation factor used to calculate hydraulic potential
        phi: hydraulic potential [Pa]
        nx: number of points in x axis
        ny: number of points in y axis
        dx: grid spacing in x [m]
        dy: ngrid spacing in y [m]
        Lx: x length [m]
        Ly: y length [m]
        subglacial_water_flux: water entering cells [m/yr]
        subglacial_discharge: subglacial water discharge [m^3/s]
        topo: topography grid [m]
        ice_thickness: ice thickness grid [m]
        channel_orientation: method for orienting channel-width transects
        orientation_downstream_cells: downstream receiver cells used for fallback/path orientation
        diagnosticsFlag: plot diagnostics figures
        print_all_time_steps: write time-indexed output instead of final state only
        diagnostics_dir: directory where diagnostics figures are written
        saved_step_indices: model step indices to write when print_all_time_steps is true
        maintain_fixed_ice_surface: keep the upper ice surface fixed as bed
            erosion and deposition modify the local ice thickness
        deposition_mode: controls how negative net_change modifies the bed.
            Options are 'zero_deposition', 'cap_initial_bed', and
            'allow_aggradation'.
        mask_ice_free_cells: exclude zero-ice cells from routing and treat
            adjacent ice-covered cells as fixed-value margin outlets

    Returns:
        output: dictionary with output arrays
    """ 
    grid_x = np.linspace(0, Lx, nx)
    grid_y = np.linspace(0, Ly, ny)
    grid_x, grid_y = np.meshgrid(grid_x,grid_y)    

    ########## defining constants ##########
    mu_water = 1.79*1e-6 #kinematic viscosity of water m2 s-1
    m = 0.05
    rho_water = 1000
    g = 9.81
    rho_ice = 920
    half_width_limit = Wmax / 2.0
    min_slope = 1e-4
 
    initial_topo = topo.copy()
    erosion_rate = np.zeros_like(topo)
    deposition_rate = np.zeros_like(topo)
    active_mask = np.isfinite(ice_thickness) & (ice_thickness > 0.0)
    grid = build_flow_routing_grid(
        nx, ny, Lx, Ly, ice_thickness, mask_ice_free_cells
    )

    if print_all_time_steps:
        if saved_step_indices is None:
            saved_step_indices = np.arange(nsteps, dtype=int)
        saved_step_indices = np.asarray(saved_step_indices, dtype=int)
        save_index_by_step = {step: index for index, step in enumerate(saved_step_indices)}
        n_saved_steps = len(saved_step_indices)
        erosion_rate_out = np.zeros((n_saved_steps, ny, nx))
        deposition_rate_out = np.zeros((n_saved_steps, ny, nx))
        net_change_out = np.zeros((n_saved_steps, ny, nx))
        erosion_depth_out = np.zeros((n_saved_steps, ny, nx))
        subglacial_discharge_out = np.zeros((n_saved_steps, ny, nx))
        slope_out = np.zeros((n_saved_steps, ny, nx))
        width_out = np.zeros((n_saved_steps, ny, nx))

    print(f"Starting time loop... {nsteps} steps (with dt = {dt} s)")
    last_printed = -1
    for num in range(nsteps):
        
        hh = phi / (1000 * 9.81)
        
        flow_graph = build_flow_graph(grid, FlowRouter)

        hh_updated = flow_graph.update_routes(hh)
        subglacial_discharge = flow_graph.accumulate(subglacial_water_flux)
        if mask_ice_free_cells:
            subglacial_discharge[~active_mask] = 0.0
            discharge_mask = (subglacial_discharge > 0) & active_mask
        else:
            discharge_mask = subglacial_discharge > 0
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

        channel_dir_vec_x, channel_dir_vec_y = get_channel_orientation_vectors(
            channel_orientation,
            orientation_downstream_cells,
            hh_dx,
            hh_dy,
            rec,
            w,
            nx,
            ny,
            dx,
            dy,
            unit_dir_vec_x,
            unit_dir_vec_y,
        )


        ########## calculating depth hp, velocity up and tunnel width ##########

        R = rho_s / rho_water - 1.0
        v_s = R * g * D15**2 / (18.0 * mu_water + np.sqrt(0.75 * R * g * D15**3))
        Re = v_s / np.sqrt(R * g * D15)

        # --- Parker (unconstrained) geometry ---
        hp_parker = 85.1 * D15 * np.sqrt(Re / slope_along_line)
        up_parker = np.sqrt(8.0 * g * hp_parker * slope_along_line / f_cc)
        width_parker = subglacial_discharge / (up_parker * hp_parker)

        # --- Maximum allowed width ---
        width_max = 2.0 * half_width_limit

        # --- Identify width-limited cells ---
        is_width_limited = width_parker >= width_max

        # Start from Parker solution
        hp = hp_parker.copy()
        up = up_parker.copy()
        width = width_parker.copy()

        # --- Recompute geometry where width exceeds width_max ---
        # Solve Q = Wmax * h * sqrt(8 g h S / f)
        # => h = [ Q / (Wmax * sqrt(8 g S / f)) ]^(2/3)
        prefactor = width_max * np.sqrt(8.0 * g * slope_along_line / f_cc)
        hp_width_limited = (subglacial_discharge / prefactor)**(2.0 / 3.0)
        up_width_limited = np.sqrt(8.0 * g * hp_width_limited * slope_along_line / f_cc)

        hp[is_width_limited] = hp_width_limited[is_width_limited]
        up[is_width_limited] = up_width_limited[is_width_limited]
        width[is_width_limited] = width_max

        half_width = width / 2.0

        x_tunnelside1 = -channel_dir_vec_y * half_width + grid_x
        y_tunnelside1 =  channel_dir_vec_x * half_width + grid_y
        x_tunnelside2 =  channel_dir_vec_y * half_width + grid_x
        y_tunnelside2 = -channel_dir_vec_x * half_width + grid_y

        ########## calculating the net erosion at each tunnel valley cell ##########

        # Recompute shear stress using the ACTUAL geometry
        ss = 1.0 / 8.0 * f_cc * rho_water * up**2
        # equivalently: ss = rho_water * g * hp * slope_along_line
        theta = ss / ((rho_s - rho_water) * g * D15)
        
        ss_c = m * D15 * g * (rho_s - rho_water)   # + yield_strength
        theta_c = ss_c / ((rho_s - rho_water) * g * D15)
        
        theta_max = 1000.0   # 1-10

        erosion_rate = K1 * v_s * np.minimum(np.maximum(theta - theta_c, 0.0), theta_max)**(3.0 / 2.0)
        erosion_rate[~discharge_mask] = 0.0

        # Keep your existing notation exactly:
        deposition_rate = K2 * v_s * c_bar * np.sqrt(g * (rho_s - rho_water) * D15 / ss)
        deposition_rate[~discharge_mask] = 0.0

        erosion_rate[np.isnan(erosion_rate)] = 0
        erosion_rate[np.isinf(erosion_rate)] = 0
        deposition_rate[np.isnan(deposition_rate)] = 0
        deposition_rate[np.isinf(deposition_rate)] = 0

        # 3) Initialize output and mask
        wide_mask = ((2 * half_width) > dx) & discharge_mask
        narrow_mask = ((2 * half_width) <= dx) & discharge_mask
        x0 = grid_x[0, 0]
        y0 = grid_y[0, 0]

        net_erosion = np.minimum(erosion_rate - deposition_rate, subglacial_discharge * c_bar / (eta * half_width * 2 * L_conc * (1 - poro)))
        net_erosion[~np.isfinite(net_erosion)] = 0.0

        if np.any(wide_mask):
            # Flatten for vectorization
            x1 = x_tunnelside1.ravel()
            y1 = y_tunnelside1.ravel()
            x2 = x_tunnelside2.ravel()
            y2 = y_tunnelside2.ravel()
            wide_idx = np.flatnonzero(wide_mask.ravel())

            # Select only wide canals
            x1w = x1[wide_idx]; y1w = y1[wide_idx]
            x2w = x2[wide_idx]; y2w = y2[wide_idx]

            net_erosion_wide = net_erosion.ravel()[wide_idx]  # (Nw,)

            neighbor_change_flat = np.zeros(ny * nx, dtype=net_erosion.dtype)
            for transect_id, (x_start, y_start, x_stop, y_stop) in enumerate(zip(x1w, y1w, x2w, y2w)):
                flat_idx, weights = rasterize_segment_overlap_weights(
                    x_start, y_start, x_stop, y_stop, nx, ny, dx, dy, x0, y0
                )
                if flat_idx.size == 0:
                    continue
                contribution = net_erosion_wide[transect_id] * weights
                accumulate_cell_contributions(
                    neighbor_change_flat,
                    flat_idx,
                    contribution,
                    deposition_mode,
                )
            neighbor_change = neighbor_change_flat.reshape(ny, nx)


        else:
            neighbor_change = np.zeros_like(net_erosion)

        neighbor_change[~np.isfinite(neighbor_change)] = 0.0

        # === NARROW CELLS: scale erosion to conserve volume when applied as cell-average ===

        if np.any(narrow_mask):
            W = 2.0 * half_width  # (ny, nx)

            # Footprint fraction in cell
            footprint = (W * dx) / (dx * dy)

            narrow_scaled = np.zeros_like(net_erosion)
            narrow_scaled[narrow_mask] = net_erosion[narrow_mask] * footprint[narrow_mask]
        else:
            narrow_scaled = np.zeros_like(net_erosion)

        narrow_scaled[~np.isfinite(narrow_scaled)] = 0.0

        final_change = combine_grid_changes(
            narrow_scaled,
            narrow_mask,
            neighbor_change,
            deposition_mode,
        )
        # clean any bad values
        final_change[~np.isfinite(final_change)] = 0.0
        if mask_ice_free_cells:
            final_change[~active_mask] = 0.0

        final_change[np.isnan(final_change)] = 0

        if num == 0:
            erosion_depth = np.zeros_like(grid_x, dtype=float)
        topo_new, applied_dz = apply_bed_change(
            topo,
            initial_topo,
            final_change,
            dt,
            deposition_mode,
        )
        topo = topo_new
        if maintain_fixed_ice_surface:
            ice_thickness = np.maximum(ice_thickness + applied_dz, 0.0)
        erosion_depth = initial_topo - topo
        phi = getHydraulicPotential(ice_thickness, topo, k)

        if mask_ice_free_cells:
            slope_along_line[~active_mask] = 0.0
            width[~active_mask] = 0.0
            slope_along_line[~np.isfinite(slope_along_line)] = 0.0
            width[~np.isfinite(width)] = 0.0

        progress = int(100 * (num + 1) / nsteps)

        if progress // 25 > last_printed:
            last_printed = progress // 25
            print(f"Progress: {last_printed * 25} %")

        if print_all_time_steps:
            save_index = save_index_by_step.get(num)
            if save_index is not None:
                erosion_rate_out[save_index, :, :] = erosion_rate
                deposition_rate_out[save_index, :, :] = deposition_rate
                net_change_out[save_index, :, :] = applied_dz / dt
                erosion_depth_out[save_index, :, :] = erosion_depth
                subglacial_discharge_out[save_index, :, :] = subglacial_discharge
                slope_out[save_index, :, :] = slope_along_line
                width_out[save_index, :, :] = width
        
        else:
            if num == nsteps - 1:
                output = {
                    "erosion_rate": erosion_rate,
                    "deposition_rate": deposition_rate,
                    "net_change": applied_dz / dt,
                    "erosion_depth": erosion_depth,
                    "subglacial_discharge": subglacial_discharge,
                    "slope": slope_along_line,
                    "width": width,
                }

    if diagnosticsFlag:
        if diagnostics_dir is None:
            diagnostics_dir = "diagnostics_figs"
        make_plot(slope_along_line, erosion_rate, 'slope_vs_E', diagnostics_dir)
        make_plot(slope_along_line, deposition_rate, 'slope_vs_D', diagnostics_dir)
        make_plot(slope_along_line, net_erosion, 'slope_vs_Enet', diagnostics_dir)
        make_plot(slope_along_line, applied_dz / dt, 'slope_vs_Enet_grid', diagnostics_dir)
        make_plot(D15, erosion_rate, 'D15_vs_E', diagnostics_dir)
        make_plot(D15, deposition_rate, 'D15_vs_D', diagnostics_dir)



    if print_all_time_steps:
        output = {
            "erosion_rate": erosion_rate_out,
            "deposition_rate": deposition_rate_out,
            "net_change": net_change_out,
            "erosion_depth": erosion_depth_out,
            "subglacial_discharge": subglacial_discharge_out,
            "slope": slope_out,
            "width": width_out,
        }
        
    return output
