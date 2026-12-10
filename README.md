# Coupling Europe's Capacity Markets
Julia implementation of the long-run equilibrium model described in:

Adekola, de Vries, Bruninx (2026). Coupling Europe's Capacity Markets. arXiv:2603.08248
https://arxiv.org/abs/2603.08248

## Abstract
European Member States are increasingly introducing national capacity mechanisms (CMs) to manage growing adequacy risks. However, isolated national CMs are inefficient in highly interconnected electricity systems, such as the European system. While progress has been made in facilitating cross-border participation by generation capacity in CMs, existing arrangements are prone to under- or over-investment and do not properly value the contribution of interconnection capacity to Member States’ adequacy targets. We argue that national capacity markets, offering long-term contracts, need a second tier: an annual capacity auction coupled across zones, which sets zonal prices for firm, deliverable capacity. 
We design such an auction by extending the logic of flow-based market coupling to capacity markets. In a comparative analysis of different market design scenarios in an illustrative multi-zone case study, using a bespoke long-run equilibrium problem, we show that the proposed auction removes the circular dependency between imports and available capacity in current cross-border participation schemes, locates investment where it is cheapest while keeping it deliverable under network constraints in defined scarcity situations, and makes the value of additional interconnection capacity explicit.

## Model
The model is a Mixed Complementarity Problem (MCP) solved via the Alternating Direction Method of Multipliers (ADMM). It includes:
Generation Agents: Investment and dispatch optimization.
Consumer Agents: Elastic and inelastic demand response.
Energy & Capacity Market Operators: Flow-based market coupling applied to both energy and capacity markets


## Requirements

- [Julia](https://julialang.org/downloads/).
- [Gurobi Optimizer](https://www.gurobi.com/) with a valid licence covering the solver version being used and the model size. Eligible academic users can obtain an academic licence from Gurobi. Users must obtain and configure their own licence.
- Julia packages: JuMP, Gurobi, DataFrames, CSV, YAML, DataStructures, ProgressBars, TimerOutputs, and ArgParse. Printf is part of Julia's standard library.


| Component | Version |
| --- | --- |
| Julia | 1.12.3 |
| Gurobi.jl (Julia interface) | 1.9.1 |
| Gurobi Optimizer loaded by Julia | 13.0.0 |

## Installation

1. Download and extract the code archive, or clone this repository. Keep the following files and directories together:
   - [MAIN.jl](MAIN.jl): model entry point.
   - [Source](Source): model definitions, solution algorithm, and result-writing functions.
   - [Input](Input): configuration and input CSV files.
   - [overview_scenarios.csv](overview_scenarios.csv): scenario metadata.
   - [overview_sensitivity.csv](overview_sensitivity.csv): sensitivity definitions.

2. Open a terminal in the extracted repository directory and start Julia with a project-local environment:

   ```shell
   julia --project=.
   ```

3. Install the required packages from the Julia prompt:

   ```julia
   using Pkg
   Pkg.add([
       "JuMP", "Gurobi", "DataFrames", "CSV", "YAML",
       "DataStructures", "ProgressBars", "TimerOutputs", "ArgParse",
   ])
   ```

4. Configure a Gurobi licence for the optimizer version loaded by Julia, following the [Gurobi.jl installation and licensing instructions](https://github.com/jump-dev/Gurobi.jl#installation).
   Check the loaded solver version and licence from the same Julia prompt:

   ```julia
   using Gurobi
   println("Julia version: ", VERSION)
   println("Gurobi.jl version: ", Base.pkgversion(Gurobi))
   major, minor, technical = Ref{Cint}(0), Ref{Cint}(0), Ref{Cint}(0)
   Gurobi.GRBversion(major, minor, technical)
   println("Gurobi Optimizer version: ", major[], ".", minor[], ".", technical[])
   env = Gurobi.Env()
   ```

Environment creation must succeed before running the model. If it reports a licensing error, resolve the licence configuration first.

5. Exit the Julia prompt with `exit()` before running the terminal command below.

## Running the model

From the repository directory:

```shell
julia --project=. MAIN.jl
```

The script resolves input and source paths relative to its own location. It creates a Gurobi environment, loads the inputs, builds the agent models, solves the equilibrium using ADMM, and writes results. The repository directory must be writable.

### Selecting a configuration

- Edit [Input/config.yaml](Input/config.yaml) to set model parameters, network coupling, zonal capacity targets, and ADMM settings.
- The current [MAIN.jl](MAIN.jl) runs one case: `scen_number = 1` selects the first row of [overview_scenarios.csv](overview_scenarios.csv), and `sens_number = 1` runs the reference case without sensitivity scaling.
- Capacity targets must be set explicitly for the intended market design. Changing `Network.coupling` or the scenario row does not automatically update the zonal `CM` capacity targets. Preserve the exact configuration and inputs used for each reported case.

### Outputs
- The script creates [Results](Results) if needed and writes semicolon-separated, zone-level CSV files. For the default selection, these are named `Scenario_1_EOM_Zone_A_ref.csv`, with corresponding files for zones B and C.
- These files contain energy and capacity prices, generation, consumption, capacity, and network positions.
- Run-level iteration counts, wall time, and energy-market residuals are appended to [overview_results.csv](overview_results.csv), which is created if absent.
- Re-running the same scenario and sensitivity overwrites the corresponding zone-level files, while appending another overview row.
- Inspect the reported primal and dual residuals against their tolerances before interpreting a run as converged.

## Reference
If you use this code in your research, please cite:
Adekola, K., de Vries, L., & Bruninx, K. (2026). Coupling Europe's Capacity Markets. arXiv:2603.08248.

Disclaimer: The referenced paper and this code are currently under peer-review and may be subject to changes.
