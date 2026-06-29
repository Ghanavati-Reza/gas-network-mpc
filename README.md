# Gas Network Simulation & MPC Control

Modeling a regional gas transmission network by solving the isothermal Euler PDEs as a system of ODEs and parameterizing a Nonlinear Model Predictive Controller to guarantee minimum delivery pressure at industrial contract nodes under demand surge conditions.

---

## Network Topology

The test network is a 20-node regional gas transmission system representative of high-elevation, multi-supplier topologies. It comprises 4 supply nodes, 7 junctions, 3 compressor stations, and 6 delivery nodes (3 industrial, 3 residential) connected by 19 pipe segments ranging from 20 km to 80 km.

![Network Schematic](fig0_network_schematic.png)

| Node type | Count | Details |
|-----------|-------|---------|
| Supply | 4 | Inlet pressures 10.0–12.0 MPa |
| Junction | 7 | Passive flow nodes |
| Compressor | 3 | C1 (r=1.30), C2 (r=1.25), C3 (r=1.20) |
| Industrial delivery ★ | 3 | D2 (180 kg/s), D3 (150 kg/s), D4 (130 kg/s) |
| Residential delivery | 3 | D1, D5, D6 |

The three industrial delivery nodes (★) are **contract-critical**: delivery pressure must remain above **P_min = 10.5 MPa** at all times.

---

## Physics Model

Gas flow through each pipe is governed by the **1D isothermal Euler equations**:

$$\frac{\partial \rho}{\partial t} + \frac{\partial (\rho v)}{\partial x} = 0 \quad \text{(continuity)}$$

$$\frac{\partial (\rho v)}{\partial t} + \frac{\partial (\rho v^2 + p)}{\partial x} = -\frac{f \rho v |v|}{2D} \quad \text{(momentum with Darcy–Weisbach friction)}$$

Under the **isothermal assumption** (T = 300 K, specific gravity 0.6), pressure and density are related by p = c²ρ where c = √(RT/M). Each pipe is spatially discretized on a staggered finite-volume grid (pressure at cell centers, mass flux at cell faces). The resulting ODE system is integrated with MATLAB's `ode23s` stiff solver at each 5-minute control interval.

Compressor stations impose a **pressure-ratio boundary condition**:

$$P_{\text{discharge}} = r \cdot P_{\text{suction}}, \quad r \in [r_{\min},\, r_{\max}]$$

where r is the decision variable optimized by the controller.

---

## Controllers

Three control strategies are implemented and compared:

| Controller | Description |
|------------|-------------|
| **PID** | Industry-standard PID with anti-windup, one loop per compressor |
| **Linear MPC** | Receding-horizon MPC on a linearized step-response model (MATLAB `mpc` toolbox) |
| **Nonlinear MPC** | Receding-horizon MPC using the full physics ODE model inside `fmincon` (Np=5, Nc=3) |

---

## Simulation Results

All results use a **+80% industrial demand surge** sustained over **15 hours**, with P_min = 10.5 MPa enforced as a hard constraint.

### Delivery Pressure Response

![Pressure Response](fig1_pressure_response.png)

PID incurs **290 minutes** of pressure violations (max 0.30 MPa below P_min). Both MPC strategies prevent violations, but Linear MPC drifts downward toward the constraint over time.

### Constraint Violation Summary

![Violation Summary](fig2_violation_summary.png)

| Controller | Max violation depth (MPa) | Violation duration (min) |
|------------|--------------------------|--------------------------|
| PID | 0.30 | 290 |
| Linear MPC | 0.00 | 0 |
| Nonlinear MPC | 0.00 | 0 |

### Steady-State Stability: Linear vs Nonlinear MPC

![Steady State](fig3_steadystate.png)

Linear MPC exhibits a slow downward drift (−0.17 MPa over 15 h) driven by model mismatch between the linearized prediction model and nonlinear network dynamics under high-demand conditions. Nonlinear MPC holds a stable steady state within **±0.03 MPa** of setpoint across the full 15-hour window.

### Compressor Dispatch

![Compressor Dispatch](fig4_compressor_dispatch.png)

MPC controllers produce smooth, coordinated compressor ratio trajectories within physical limits. PID produces oscillatory dispatch that contributes to repeated pressure violations.

---

## Code Structure

```
├── network_definition.m          % 20-node network topology and parameters
├── ode_fun.m                     % Isothermal Euler ODE right-hand side
├── ode_solver.m                  % ODE integration wrapper (ode23s)
├── get_delivery_indices.m        % Utility: extract delivery node state indices
│
├── run_closed_loop.m             % Main closed-loop simulation engine
│                                 %   supports: PID, Linear MPC, Nonlinear MPC,
│                                 %             Volterra MPC, ML MPC
│
├── parameterize_linear_mpc.m     % Identify linear step-response model + tune MPC
├── parameterize_nonlinear_mpc.m  % Set up nonlinear MPC (fmincon, Weymouth ODE)
├── parameterize_volterra_mpc.m   % Volterra series MPC parameterization
├── parameterize_ml_mpc_v3.m      % NARX-LSTM model training (future work)
│
├── run_comparison.m              % Warm-up: bring network to steady state
├── run_comparison_15h.m          % 15-hour 3-controller comparison (main results)
├── run_comparison_all.m          % 8-hour 5-controller comparison
│
├── export_preliminary_figures.m  % Generate publication figures (fig1–fig4)
├── export_network_schematic.m    % Generate network topology figure (fig0)
│
├── weymouth_state_fcn.m          % Weymouth ODE state function (for Nonlinear MPC)
├── weymouth_output_fcn.m         % Weymouth ODE output function
├── weymouth_cost_fcn.m           % Nonlinear MPC cost function
│
└── fig0_network_schematic.png    % Figures (300 DPI, publication quality)
    fig1_pressure_response.png
    fig2_violation_summary.png
    fig3_steadystate.png
    fig4_compressor_dispatch.png
```

---

## How to Run

### Prerequisites
- MATLAB R2022b or later
- Model Predictive Control Toolbox (for Linear MPC)
- Optimization Toolbox (for Nonlinear MPC / `fmincon`)

### Step 1 — Warm-up (steady-state initialization)
```matlab
run_comparison   % Saves: comparison_checkpoint.mat
```

### Step 2 — Parameterize controllers
```matlab
parameterize_linear_mpc      % Saves: linear_mpc_model.mat
parameterize_nonlinear_mpc   % Saves: nonlinear_mpc_model.mat
parameterize_volterra_mpc    % Saves: volterra_mpc_model.mat
```

### Step 3 — Run 15-hour comparison
```matlab
run_comparison_15h   % Saves: comparison_results_15h.mat
```

### Step 4 — Export figures
```matlab
export_network_schematic      % fig0_network_schematic.png
export_preliminary_figures    % fig1–fig4 (loads comparison_results_15h.mat)
```

---

## Key Parameters

| Parameter | Value |
|-----------|-------|
| Pipe friction factor (f) | 0.0108 |
| Pipe diameter (D) | 1.0668 m |
| Gas temperature (T) | 300 K |
| Gas specific gravity | 0.6 |
| Control interval (Ts) | 300 s (5 min) |
| Compressor ratio bounds | [1.05, 1.60] |
| Min delivery pressure (P_min) | 10.5 MPa |
| MPC prediction horizon (Np) | 5 steps |
| MPC control horizon (Nc) | 3 steps |

---

## Future Work

An LSTM-based MPC (ML MPC) using a NARX (Nonlinear AutoRegressive with eXogenous inputs) architecture is under development. The model takes current compressor ratios and feedback delivery pressures as inputs and predicts next-step pressures for use in the receding-horizon optimizer. Preliminary training on 480 hours of synthetic excitation data achieves open-loop validation R² of 47–64%. Full closed-loop integration, extended training on physics-informed synthetic data, and deployment at 5-minute inference speed are planned next steps.
