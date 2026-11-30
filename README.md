# olfactory_pursuit

**Catching a moving odor source in turbulent-like environments.**

This repository contains the code used to simulate the olfactory search of a moving odor source in turbulent-like environments, as described in the associated paper https://arxiv.org/pdf/2604.13121. The source performs a continuous run-and-tumble motion in a two dimensional periodic domain, while the searching agent is constrained to move on a lattice.

## 1. Compilation

To compile the code, go to the `bin/` directory, edit the `Makefile` to select the desired compilation options and paths (GSL required), and execute:

```bash
make
```

The executable `agent_search` will be generated in the `bin/` directory.

## 2. Running the simulations

From the `bin/` directory, run:

```bash
./agent_search N E
```

where:
- `N` is the number of realizations of the simulation setting.
- `E` is the simulation setting index.

The code reads the simulation parameters from:

```text
../input/settings.para.nE
```

where `E` is the index supplied at runtime.

## 3. Compilation options

The `Makefile` provides options to configure the simulations:

- **Diagonal move:** `DIAG` allows the agent to move along diagonal neighboring points.
- **Belief output:** `PRINTBELIEF` saves the belief field at every time step and for every episode. This option can be memory-intensive.

## 4. Markov Decision Process (MDP)

At runtime, the code loads the Q-matrix associated with the selected Markov Decision Process (MDP). This matrix must be computed separately.

Go to the `MDP/` directory and compile the MDP solver. For example, the periodic-boundary solver can be compiled using:

```bash
gcc -o periodic_MDP.x -Dperiodic_BC -O3 -lm cont_RT_MDP.c
```

Run the solver as:

```bash
./periodic_MDP.x N N V Taup Dr gamma epochs 
```

where:

- `N`: linear grid size.
- `V`: agent speed.
- `Taup`: average persistence time of the target motion.
- `Dr`: angular diffusivity parameter (set to zero in the results presented in the paper).
- `gamma`: discount factor in the Bellman equation.
- `epochs`: number of iterations of the solver.

For the results presented in the paper, the parameters are:

- `N = 51`
- `V = 1`
- `Dr = 0`
- `gamma = 0.95`
- `epochs = 500`

The resulting Q-matrix is saved in:

```text
MDP/output/
```

The simulation code automatically looks for the corresponding Q-matrix at runtime.

## 5. Run and Tumble sampling

The Markov Decision Process (MDP) requires the transition matrix of the source, approximated and discretized over the lattice in which the agent is constrained to move. This transition matrix must be computed separately.

Go to the `cont_RT/` directory and compile the run-and-tumble solver using:

```bash
gcc -o rt.x -O3 -lm rt.c
```

Run the solver as:

```bash
./rt.x Taup Dr
```

The code will store the transition matrix in the text file Tau{Taup}-Dr{Dr}.dat, and its symmetrized version in Tau{Taup}-Dr{Dr}.sym. This will be then used at runtime by the MDP and agent_search codes.

## 6. Input file: `settings.para.nE`

The input file contains the parameters defining the simulation environment, the target, the agent, and the quantities to be saved.

The parameters must be provided in the following order:

| Line | Parameters | Description |
|---|---|---|
| 1 | `DX` | Spatial grid spacing. |
| 2 | `tMax` | Maximum number of simulation time steps. |
| 3 | `Nhits` | Number of possible detection outcomes. `Nhits = 2` corresponds to binary detection; larger values correspond to non-binary detection. |
| 4 | `Rate Tau Diff Wind Taup Dr` | Physical parameters of the actual odor source and its environment: emission rate, persistence time, diffusivity, wind intensity (set to zero in the paper), persistence time and angular diffusivity parameter. |
| 5 | `rSx rSy rAx rAy` | Initial source and agent positions. Used when initializing positions from file. |
| 6 | `save_params save_trajs save_end save_belief_info` | Flags controlling which simulation quantities are saved. |
| 7 | `M_Rate M_Tau M_Diff M_Wind M_Taup M_Dr` | Parameters of the environmental model used by the agent. |
| 8 | `V_agent` | Agent speed. |
| 9 | `weight` | assigned policy weight. |
| 10 | `discount` | Discount factor used to load the MDP Q-matrix (when MDP is enabled). |

### Example input file

```text
1
10000
2
120.0 .3 30. 0. 1. 0.0
-1 -1 -1 -1
1 1 1 1
120.0 .3 30. 0. 1. 0.0
1
0.4
0.95
```

This example corresponds to:
- Grid spacing: `DX = 1`.
- Maximum simulation time: `tMax = 10000`.
- Binary detection (`Nhits = 2`).
- Source parameters: `Rate = 120`, `Tau = 0.3`, `Diff = 30`, `Wind = 0`, `Taup = 1.0`, `Dr = 0`.
- All four output flags enabled.
- Agent environmental model identical to the actual source parameters.
- Agent speed: `V_agent = 1`.
- Agent weight: `0.4`.
- MDP discount factor: `gamma = 0.95`.

## 7. Output files

After each simulation, the resulting statistics are stored in:

```text
output/Time_statistics/
```

Depending on the output flags specified in the input file, additional information about the simulation history is saved in the corresponding directories:

```text
output/
├── Parameters/
├── Agents_info/
├── Source_info/
├── Belief_info/
├── Time_statistics/
```

The output files are stored in binary format.

### 7.1 Agent information

The `Agents_info` files contain one record for each agent and time step. Each record consists of the following integer-valued quantities, in order:

| Index | Quantity | Description |
|---|---|---|
| 1 | `episode` | Episode index. |
| 2 | `t` | Time step. |
| 3 | `x_agent` | Agent x-coordinate. |
| 4 | `y_agent` | Agent y-coordinate. |
| 5 | `nh` | Number of odor hits at that time step. |
| 6 | `distance` | Manhattan distance between the agent and the source. |

The Manhattan distance is defined as:

$$
d_1 = |x_{\mathrm{agent}}-x_{\mathrm{source}}|
     + |y_{\mathrm{agent}}-y_{\mathrm{source}}|.
$$

### 7.2 Source information

The `Source_info` files contain one record per time step:

| Index | Quantity | Description |
|---|---|---|
| 1 | `episode` | Episode index. |
| 2 | `t` | Time step. |
| 3 | `x_source` | Source x-coordinate. |
| 4 | `y_source` | Source y-coordinate. |

The code compiled with PRINTBELIEF flag enabled stores in this folder binary files containing the coordinates and lifetime, at each time step, of the active tracers emitted by the source.

### 7.3 Belief information

The `Belief_info` files contain one record per time step:

| Index | Quantity | Description |
|---|---|---|
| 1 | `episode` | Episode index. |
| 2 | `t` | Time step. |
| 3-6 | `moments` | Moments of order 1 and 2 of expected source position x and y. |
| 7 | `Entropy` | Entropy of the full belief. |
| 8 | `Value` | Expected value of the greedy/MDP part of the selected action. |

The code compiled with PRINTBELIEF flag enabled stores in this folder binary files containing the belief at each time step.

### 7.4 Time statistics

The `Time_statistics` files contain one record for each completed episode:

| Index | Quantity | Description |
|---|---|---|
| 1 | `episode` | Episode index. |
| 2 | `t` | Time step at termination. |
| 3 | `MD0` | Value of `MD0` for the agent that found the source. |
| 5 | `weight` | Weight of the successful agent. |
| 8 | `seed` | Random seed. |
| 9 | `distance` | Manhattan distance between the agent and the source. |

