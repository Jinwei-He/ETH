# ETH

MATLAB utilities for building embedded discrete fracture model (EDFM) grids and thermal-hydraulic geothermal simulations in fractured reservoirs. The repository extends MRST-style EDFM workflows with layered-grid handling, fracture-matrix and fracture-fracture non-neighboring connections (NNCs), heat transmissibility terms, and a custom geothermal reservoir model for fractured domains.

## Features

- Build EDFM grids for layered reservoir models while removing unwanted top/bottom layers.
- Generate fracture-matrix NNCs and fracture-fracture NNCs for embedded fracture grids.
- Add fracture thermal properties, including thermal conductivity, density, heat capacity, and tortuosity.
- Compute rock/fluid heat transmissibilities for matrix-fracture and fracture-fracture NNCs.
- Assemble TPFA operators that include EDFM NNC flow transmissibilities.
- Use `fractureGeothermalModel`, a geothermal reservoir model derived from MRST's `ReservoirModel`, for coupled mass and thermal-energy equations.

## Repository Structure

| File | Purpose |
| --- | --- |
| `fractureGeothermalModel.m` | Main fractured geothermal reservoir model. Handles thermal variables, state functions, equations, sources, boundary conditions, and NNC-aware operators. |
| `EDFMgrid_layers.m` | Builds EDFM fracture grids for layered reservoirs and removes selected outer layers from the matrix grid. |
| `dividelayersgrid.m` | Divides matrix cells into layers from user-defined interface coordinates. |
| `fracturematrixNNC_TH.m` | Generates fracture-matrix NNCs and flow transmissibilities. |
| `fracturefractureNNCs_TH.m` | Detects intersecting fracture planes and generates fracture-fracture NNCs. |
| `fgridNNCs_TH.m` | Helper for fracture-fracture NNC construction. |
| `matr_fracHeatNNCs.m` | Computes matrix-fracture heat transmissibilities for NNCs. |
| `frac_fracHeatNNCs.m` | Computes fracture-fracture heat transmissibilities for NNCs. |
| `addThermalFracProps.m` | Assigns thermal rock properties to fracture grids and the global grid. |
| `setupEDFMOperatorsTPFA_TH.m` | Modified TPFA operator setup with EDFM NNC support and heat-flow-related operator fields. |
| `timeset.m` | Generates linear or smoothly varying simulation time steps. |

## Requirements

- MATLAB
- MATLAB Reservoir Simulation Toolbox (MRST)
- MRST modules used by the EDFM/geothermal workflow, such as automatic differentiation, geothermal/compositional functionality, and EDFM/HFM utilities

Before using the functions, add MRST and this repository to the MATLAB path:

```matlab
run('/path/to/mrst/startup.m');
addpath('/path/to/ETH');

mrstModule add ad-core ad-props geothermal compositional hfm
```

Adjust the module list to match your local MRST installation and the functions used in your case.

## Basic Workflow

The typical workflow is:

1. Build the matrix grid and assign matrix rock/thermal properties.
2. Define fracture planes with geometry, aperture, permeability, and porosity.
3. Divide the matrix grid into layers.
4. Generate the layered EDFM grid.
5. Generate fracture-matrix and fracture-fracture NNCs.
6. Add fracture thermal properties.
7. Compute heat transmissibilities for NNCs.
8. Create a `fractureGeothermalModel`.
9. Run the model with an MRST AD schedule/solver.

## Example Skeleton

```matlab
% Start MRST and add required modules before running this script.
% run('/path/to/mrst/startup.m');
% mrstModule add ad-core ad-props geothermal compositional hfm
% addpath('/path/to/ETH');

tol = 1e-5;

% 1. Create or load matrix grid G, rock, fluid, and fracture plane data.
% G = ...
% rock = ...
% fluid = ...
% fracplanes = ...
% interface = ...

G.rock = rock;

% 2. Divide cells into geological/reservoir layers.
layer = dividelayersgrid(G, interface);

% 3. Build layered EDFM grid.
[G, fracplanes] = EDFMgrid_layers(G, fracplanes, layer, tol);

% 4. Generate NNCs for flow.
flagWeight = true;
G = fracturematrixNNC_TH(G, flagWeight, tol);
[G, fracplanes] = fracturefractureNNCs_TH(G, fracplanes, tol);

% 5. Add fracture thermal properties.
G = addThermalFracProps(G, fracplanes, ...
    'lambdaFrac', 2.0*joule/(second*meter*Kelvin), ...
    'rhoFrac',    2700*kilogram/meter^3, ...
    'CpFrac',     1000*joule/(kilogram*Kelvin), ...
    'tau',        1);

% 6. Compute heat transmissibilities for NNCs.
G = matr_fracHeatNNCs(G, tol, fluid, flagWeight);
[G, fracplanes] = frac_fracHeatNNCs(G, fluid);

% 7. Create fractured geothermal model.
model = fractureGeothermalModel(G, G.rock, fluid);

% 8. Continue with MRST state, schedule, nonlinear solver, and simulation.
% state0 = ...
% schedule = ...
% [wellSols, states, report] = simulateScheduleAD(state0, model, schedule);
```

## Notes

- This repository currently provides model-building functions rather than a complete standalone example case.
- `fracplanes` is expected to contain geometric and petrophysical fields such as `points`, `aperture`, `perm`, and `poro`.
- The EDFM workflow depends on MRST-compatible grid structures and EDFM helper functions such as `EDFMgrid`, `fracmatnnc`, `assembleGlobalGrid`, and related geometry/intersection utilities.
- Some files are modified from MRST/EDFM functions. Check MRST's license terms before redistributing derived code.

## License

No license file is currently included in this repository. Add a license before publishing or redistributing the code.
