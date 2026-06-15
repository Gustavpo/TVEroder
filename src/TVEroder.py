import numpy as np
import fastscapelib as fs

import os
import inspect
import matplotlib.pyplot as plt
from datetime import datetime

import warnings
warnings.filterwarnings('ignore') 

def getSubglacialMeltwater(nx, ny, Lx, Ly, bmr, moulin_melt, ice_thickness, phi, FlowRouter):
    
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
   
    subglacial_water_flux = moulin_melt+bmr #should be L/T (m/s)
    
    grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)

    if FlowRouter == 'single':
        flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()])
    elif FlowRouter == 'multi':
        flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()])
    else:
        print('Error: FlowRouter has options *single* or *multi*')
    
    rho_water = 1000
    g = 9.81
    hydraulic_head = phi/(rho_water*g)

    hydraulic_head_updated = flow_graph.update_routes(hydraulic_head)    
    subglacial_discharge = flow_graph.accumulate(subglacial_water_flux)
    subglacial_discharge[ice_thickness==0] = 0.0
    subglacial_discharge[np.isnan(subglacial_discharge)] = 0.0
    
    return subglacial_water_flux, subglacial_discharge

def getHydraulicHead(ice_thickness, topography, k):
    
    rho_ice = 920
    rho_water = 1000
    g = 9.81

    phi = rho_water*g*(topography) + k*rho_ice*g*ice_thickness
    phi[ice_thickness==0] = 0.0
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



def TunnelEroder(runtime, timestep, K1, K2, D15, rho_s, f_cc, c_bar, Wmax, L_conc, poro, phi, nx, ny, dx, dy, Lx, Ly, subglacial_water_flux, subglacial_discharge, topo, ice_thickness, FlowRouter, diagnosticsFlag, print_all_time_steps, diagnostics_dir=None):
    
    """
    Itteratively calculates the canal depth using the steady state erosion equation from Walter & Fowler 1994 but doing so using less ram than CanalEroder2 

    Args:
        runtime: total model time [s]
        timestep: length of timestep [s]
        K1: erosion constant [m/s]
        K2: deposition constant [m/s]
        D15: 15th-percentile grain size distribution grid or scalar
        rho_s: sediment density [kg/m^3]
        f_cc: channel roughness parameter
        c_bar: volumetric suspended sediment concentration
        Wmax: maximum channel width
        L_conc: concentration adjustment length scale
        poro: sediment porosity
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
        diagnosticsFlag: plot diagnostics figures
        diagnostics_dir: directory where diagnostics figures are written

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
    k = 0.925
    rho_ice = 920
    #half_width_limit = 300/2 # limit to the possible width of a tunnel valley
    half_width_limit = Wmax / 2.0
    min_slope = 1e-4
 
    erosion_rate = np.zeros_like(topo)
    deposition_rate = np.zeros_like(topo)



    if print_all_time_steps:
        erosion_rate_out = np.zeros((runtime, ny, nx))
        deposition_rate_out = np.zeros((runtime, ny, nx))
        net_change_out = np.zeros((runtime, ny, nx))
        erosion_depth_out = np.zeros((runtime, ny, nx))
        subglacial_discharge_out = np.zeros((runtime, ny, nx))
        slope_out = np.zeros((runtime, ny, nx))
        width_out = np.zeros((runtime, ny, nx))

    #num = 0
    #print('Starting time loop...', runtime)
    print(f"Starting time loop... {runtime} steps (with dt = {timestep} s)")
    #while num < runtime:            
    last_printed = -1
    for num in range(runtime):
        
        hh = phi / (1000 * 9.81)
        
        grid = fs.RasterGrid.from_length([ny, nx], [Ly, Lx], fs.NodeStatus.FIXED_VALUE)

        if FlowRouter == 'single':
            flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.SingleFlowRouter()])
        elif FlowRouter == 'multi':
            flow_graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver(), fs.MultiFlowRouter()])
        else:
            print('Error: FlowRouter has options *single* or *multi*')

        hh_updated = flow_graph.update_routes(hh)
        subglacial_discharge = flow_graph.accumulate(subglacial_water_flux)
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


        ########## calculating depth hp, velocity up and tunnel width ##########
        #R = rho_s/rho_ice-1
        #v_s = R*g*D15**2/(18*mu_water+np.sqrt(0.75*R*g*D15**3))
        #Re = v_s/np.sqrt(R*g*D15)
        #hp = 85.1*D15*np.sqrt(Re/slope_along_line)
        #up = np.sqrt(8*g*hp*slope_along_line/f_cc)
        #width = subglacial_discharge/(up*hp)
        #half_width = width/2
        #half_width[half_width>=half_width_limit] = half_width_limit
        #x_tunnelside1 = -unit_dir_vec_y*half_width+grid_x
        #y_tunnelside1 = unit_dir_vec_x*half_width+grid_y
        #x_tunnelside2 = unit_dir_vec_y*half_width+grid_x
        #y_tunnelside2 = -unit_dir_vec_x*half_width+grid_y

        ########## calculating the net erosion at each tunnel valley cell ##########    
        #ss = 1/8*f_cc*rho_water*up**2
        #ss_c = m*D15*g*(rho_s-rho_water) #+yield_strength
        #theta = ss/((rho_s-rho_water)*g*D15)
        #theta_c = ss_c/((rho_s-rho_water)*g*D15)
        #theta_max = 1000 # 1-10
        #L_conc = 1000
        #eta = 1
        #porosity = 0.4

        #erosion_rate = K1 * v_s * np.minimum(np.maximum((theta-theta_c),0),theta_max)**(3/2)
        #deposition_rate = K2 * v_s * c_bar * (g*(rho_s-rho_water)*D15/ss)

        # Wed Apr  1 11:27:27 AM CEST 2026 DOHCC Updated script 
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

        x_tunnelside1 = -unit_dir_vec_y * half_width + grid_x
        y_tunnelside1 =  unit_dir_vec_x * half_width + grid_y
        x_tunnelside2 =  unit_dir_vec_y * half_width + grid_x
        y_tunnelside2 = -unit_dir_vec_x * half_width + grid_y

        ########## calculating the net erosion at each tunnel valley cell ##########

        # Recompute shear stress using the ACTUAL geometry
        ss = 1.0 / 8.0 * f_cc * rho_water * up**2
        # equivalently: ss = rho_water * g * hp * slope_along_line
        theta = ss / ((rho_s - rho_water) * g * D15)
        
        ss_c = m * D15 * g * (rho_s - rho_water)   # + yield_strength
        theta_c = ss_c / ((rho_s - rho_water) * g * D15)
        
        theta_max = 1000.0   # 1-10
        eta = 1.0

        erosion_rate = K1 * v_s * np.minimum(np.maximum(theta - theta_c, 0.0), theta_max)**(3.0 / 2.0)
        erosion_rate[~discharge_mask] = 0.0

        # Keep your existing notation exactly:
        deposition_rate = K2 * v_s * c_bar * np.sqrt(g * (rho_s - rho_water) * D15 / ss)
        deposition_rate[~discharge_mask] = 0.0

        # If you intended the Walder/Fowler-style form instead, use:
        #net_erosion_rate = erosion_rate - deposition_rate

        erosion_rate[np.isnan(erosion_rate)] = 0
        erosion_rate[np.isinf(erosion_rate)] = 0
        deposition_rate[np.isnan(deposition_rate)] = 0
        deposition_rate[np.isinf(deposition_rate)] = 0

        # 2) Number of samples across each transect (inclusive endpoints)
        #num_points = int(np.ceil((2 * half_width_limit) / dx)) + 1
        #num_points = max(num_points, 2)+100
        num_points = max(3, int(np.ceil(width_max / min(dx, dy))) + 1) # that's enough

        # 3) Initialize output and mask
        discharge_across_section_values = subglacial_discharge.copy()
        wide_mask = ((2 * half_width) > dx) & discharge_mask
        narrow_mask = ((2 * half_width) <= dx) & discharge_mask
        x0 = grid_x[0, 0]
        y0 = grid_y[0, 0]

        final_erosion = np.zeros_like(topo)

        net_erosion = np.minimum(erosion_rate - deposition_rate, subglacial_discharge * c_bar / (eta * half_width * 2 * L_conc * (1 - poro)))
        net_erosion[~np.isfinite(net_erosion)] = 0.0
        #net_erosion = erosion_rate - deposition_rate # No cap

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

            # TODO: Remove later
            # Check
            #for n in range(min(5, Nw)):
            #    touched = np.unique(np.column_stack((i[n], j[n])), axis=0)
            #    print(f"transect {n}: unique touched cells = {len(touched)}")

            # Gather values for all sample points
            vals = subglacial_discharge[i, j]  # (Nw, P)

            # Spacing along each transect (correct off-by-one)
            dx_line = x2w - x1w
            dy_line = y2w - y1w
            line_lengths = np.hypot(dx_line, dy_line)
            cosθ = np.abs(dx_line / line_lengths)
            sinθ = np.abs(dy_line / line_lengths)
            direction_factor = np.maximum(cosθ, sinθ)

            spacing = line_lengths / (num_points - 1)      # (Nw,)

            # ---- use full per-sample weights (Nw, P), not (Nw, 1) ----
            P = num_points
            weights_full = np.broadcast_to((spacing / dx * direction_factor)[:, None], (Nw, P))  # (Nw, P)

            # Sum contributions per transect (your rectangle rule)
            discharge_wide = np.sum(vals * weights_full, axis=1)  # (Nw,)

            # Scatter back
            out_flat = discharge_across_section_values.ravel()
            out_flat[wide_idx] = discharge_wide
            discharge_across_section_values = out_flat.reshape(ny, nx)

            # Your erosion formula
            # NOTE: I don't understand why we are using the cumulative discharge of the neightboring cells. Should keep only flow from cell in use
            #net_erosion = np.minimum(erosion_rate - deposition_rate, discharge_across_section_values * c_bar / (eta * half_width * 2 * L_conc * (1 - poro)))
            #net_erosion = erosion_rate - deposition_rate # No cap
            
            net_erosion_wide = net_erosion.ravel()[wide_idx]  # (Nw,)

            # === WIDE CELLS: distribute each transect’s erosion to intersected cells, then take MAX across transects ===

            # Sum of weights per transect (over P samples)
            weight_sum = np.sum(weights_full, axis=1)  # (Nw,) = P * spacing/dx

            # Build flattened arrays for aggregation
            tran_ids = np.repeat(np.arange(Nw, dtype=np.int64), P)              # (Nw*P,)
            flat_idx_samples = (i * nx + j).ravel().astype(np.int64)            # (Nw*P,)

            # Contribution per sample point, normalized so per-transect sum == net_erosion_wide[n]
            #contrib_p = net_erosion_wide[tran_ids] * (weights_full.ravel() / weight_sum[tran_ids])  # (Nw*P,)
            contrib_p = net_erosion_wide[tran_ids] * np.minimum(weights_full.ravel(), 1.0)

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
            # TODO: Remove later
            # Check
            #print("pair_sum min/max:", np.nanmin(pair_sum), np.nanmax(pair_sum))
            #print("positive pair_sum:", np.sum(pair_sum > 0))
            #print("negative pair_sum:", np.sum(pair_sum < 0))
            pair_flat = f_sorted[idx_starts]                   # (Ngroups,)

            neighbor_erosion_max_flat = np.zeros(ny * nx, dtype=pair_sum.dtype)
            np.maximum.at(neighbor_erosion_max_flat, pair_flat, pair_sum)
            neighbor_erosion_max = neighbor_erosion_max_flat.reshape(ny, nx)

            
        else:
            neighbor_erosion_max = np.zeros_like(net_erosion)

        neighbor_erosion_max[~np.isfinite(neighbor_erosion_max)] = 0.0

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

        # === Combine: max from wide contributions, and narrow cells scaled ===
        final_erosion[narrow_mask] = narrow_scaled[narrow_mask]
        final_erosion = np.maximum(final_erosion, neighbor_erosion_max)
        # clean any bad values
        final_erosion[~np.isfinite(final_erosion)] = 0.0

        # TODO: Remove later
        # Check
        #print("check final==neighbor:", np.array_equal(final_erosion, neighbor_erosion_max))
        #print("nonzero final after combine:", np.sum(final_erosion != 0))
        #print("nonzero neighbor after combine:", np.sum(neighbor_erosion_max != 0))
        #print("max abs diff:", np.max(np.abs(final_erosion - np.maximum(np.where(narrow_mask, narrow_scaled, 0), neighbor_erosion_max))))
        #print("final min/max:", np.nanmin(final_erosion), np.nanmax(final_erosion))
        #print("narrow nonzero:", np.sum(narrow_scaled != 0))
        #print("NaNs in net_erosion:", np.sum(~np.isfinite(net_erosion)))
        #print("NaNs in narrow_scaled:", np.sum(~np.isfinite(narrow_scaled)))
        #print("NaNs in neighbor_erosion_max:", np.sum(~np.isfinite(neighbor_erosion_max)))
        #print("NaNs in final_erosion:", np.sum(~np.isfinite(final_erosion)))
        #print("positive neighbor_erosion_max:", np.sum(neighbor_erosion_max > 0))
        #print("positive final_erosion:", np.sum(final_erosion > 0))
       # print("wide cells:", np.sum(wide_mask))
       # print("nonzero net_erosion:", np.sum(net_erosion > 0))
       # print("nonzero final_erosion:", np.sum(final_erosion > 0))

        #final_erosion = np.maximum(neighbor_erosion_max, narrow_scaled) # ORIG
        final_erosion[np.isnan(final_erosion)]=0

        if num == 0:
            erosion_depth = np.zeros_like(grid_x, dtype=float)
        dz = final_erosion * timestep
        erosion_depth += dz
        #erosion_depth += final_erosion*timestep

        #topo_ero = topo-erosion_depth 
        #topo_ero[topo_ero>topo]=topo[topo_ero>topo]
        #phi = rho_water*g*(topo_ero) + k*rho_ice*g*ice_thickness
        topo = topo - dz
        phi = rho_water*g*topo + k*rho_ice*g*ice_thickness

        #num += 1

        #progress = int(100 * (num + 1) / runtime)
        #if progress in [25, 50, 75, 100]:
        #    print(f"Progress: {progress} %")


        progress = int(100 * (num + 1) / runtime)

        if progress // 25 > last_printed:
            last_printed = progress // 25
            print(f"Progress: {last_printed * 25} %")
        #if num == int(runtime/4):
        #    percent = 25
        #    print(f'Progress: {percent} %')
        #elif num == int(runtime/2):
        #    percent = 50
        #    print(f'Progress: {percent} %')
        #elif num == int(runtime/2)+int(runtime/4):
        #    percent = 75
        #    print(f'Progress: {percent} %')
        #elif num == runtime - 1:
        #    print('Model run finished! Writing output files...')
    

        #print("Non-zero net_erosion cells:", np.sum(net_erosion > 0))
        #print("Non-zero final_erosion cells:", np.sum(final_erosion > 0))
       # print("wide cells:", np.sum(wide_mask))
       # print("nonzero net_erosion:", np.sum(net_erosion != 0))
       # print("nonzero neighbor_erosion_max:", np.sum(neighbor_erosion_max != 0))
       # print("nonzero final_erosion:", np.sum(final_erosion != 0))
       # print("min/max net_erosion:", np.nanmin(net_erosion), np.nanmax(net_erosion))
       # print("min/max neighbor_erosion_max:", np.nanmin(neighbor_erosion_max), np.nanmax(neighbor_erosion_max))

        if print_all_time_steps:
            erosion_rate_out[num, :, :] = erosion_rate
            deposition_rate_out[num, :, :] = deposition_rate
            net_change_out[num, :, :] = final_erosion
            erosion_depth_out[num, :, :] = erosion_depth
            subglacial_discharge_out[num, :, :] = subglacial_discharge
            slope_out[num, :, :] = slope_along_line
            width_out[num, :, :] = width
        
        else:
            if num == runtime - 1:
                output = {
                    "erosion_rate": erosion_rate,
                    "deposition_rate": deposition_rate,
                    "net_change": final_erosion,
                    "erosion_depth": erosion_depth,
                    "subglacial_discharge": subglacial_discharge,
                    "slope": slope_along_line,
                    "width": width,
                }

#        if num == runtime:
#            output = {
#                'erosion_rate': erosion_rate,
#                'deposition_rate': deposition_rate,
#                #'net_change': net_erosion, 
#                'net_change': final_erosion, 
#                'erosion_depth': erosion_depth, 
#                'subglacial_discharge': subglacial_discharge, 
#                'slope': slope_along_line,
#                'width': width,
#            }
            
    if diagnosticsFlag:
        if diagnostics_dir is None:
            diagnostics_dir = "diagnostics_figs"
        make_plot(slope_along_line, erosion_rate, 'slope_vs_E', diagnostics_dir)
        make_plot(slope_along_line, deposition_rate, 'slope_vs_D', diagnostics_dir)
        make_plot(slope_along_line, net_erosion, 'slope_vs_Enet', diagnostics_dir)
        make_plot(slope_along_line, final_erosion, 'slope_vs_Enet_grid', diagnostics_dir)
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
