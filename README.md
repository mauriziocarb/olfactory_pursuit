# olfactory_pursuit

**Catching a moving odor source in turbulent-like environments.**

This repository contains the code used to simulate the olfactory search of a moving odor source in turbulent-like environments, as described in the associated paper https://arxiv.org/pdf/2604.13121.

## 1. Compilation

To compile the code, go to the `bin/` directory, edit the `Makefile` to select the desired compilation options and paths (GSL library required), and execute:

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

The `Makefile` provides several options to configure the simulations:

- **Boundary conditions:** `periodic_BC` or `reflective_BC`, to select periodic or reflective boundary conditions. Notice that they require their respective periodic/reflective Q-matrices computed beforehand by solving the MDP (see Section 4).
- **Belief representation:** `b_xonly` uses a belief marginalized over the target's velocity, as discussed in the paper.
- **Belief output:** `PRINTBELIEF` saves the belief field at every time step and for every episode. This option can be memory-intensive.

Other compilation flags can be inspected directly in the `Makefile`.

## 4. Markov Decision Process (MDP)

At runtime, the code loads the Q-matrix associated with the selected Markov Decision Process (MDP). This matrix must be computed separately.

Go to the `MDP/` directory and compile the MDP solver. For example, the periodic-boundary solver can be compiled using:

```bash
gcc -o periodic_MDP.x -Dperiodic_BC -O3 -lm MDP.c
```

Use the corresponding `reflective_BC` option for reflective boundary conditions.

Run the solver as:

```bash
./periodic_MDP.x N N V eps alpha gamma epochs
```

where:

- `N`: linear grid size.
- `V`: agent speed.
- `eps`: persistence parameter of the target, related to its persistence time by
  \[
  \tau_p = \frac{1}{1-\mathrm{eps}}.
  \]
- `alpha`: diffusivity parameter (set to zero in the results presented in the paper).
- `gamma`: discount factor in the Bellman equation.
- `epochs`: number of iterations of the solver.

For the results presented in the paper, the parameters are:

- `N = 51`
- `V = 1` or `2`
- `alpha = 0`
- `gamma = 0.95`
- `epochs = 500`

The resulting Q-matrix is saved in:

```text
MDP/output/
```

The simulation code automatically looks for the corresponding Q-matrix at runtime.

## 5. Input file: `settings.para.nE`

The input file contains the parameters defining the simulation environment, the target, the agent, and the quantities to be saved.

The parameters must be provided in the following order:

| Line | Parameters | Description |
|---|---|---|
| 1 | `DX` | Spatial grid spacing. |
| 2 | `tMax` | Maximum number of simulation time steps. |
| 3 | `Nhits` | Number of possible detection outcomes. `Nhits = 2` corresponds to binary detection; larger values correspond to non-binary detection. |
| 4 | `Rate Tau Diff Wind Epsilon Alpha` | Physical parameters of the actual odor source and its environment: emission rate, persistence time, diffusivity, wind intensity (set to zero in the paper), persistence parameter and diffusivity parameter. |
| 5 | `rSx rSy rAx rAy` | Initial source and agent positions. Used when initializing positions from file. |
| 6 | `save_params save_trajs save_end save_belief_info` | Flags controlling which simulation quantities are saved. |
| 7 | `M_Rate M_Tau M_Diff M_Wind M_Epsilon M_Alpha` | Parameters of the environmental model used by the agent. |
| 8 | `V_agent` | Agent speed. |
| 9 | `weight` | Assigned policy weight |
| 10 | `discount` | Discount factor used to load the MDP Q-matrix (when MDP is enabled). |

### Example input file

```text
1
10000
2
1.0 3.0 3.0 0. 0.98 0.0
-1 -1 -1 -1
1 1 1 1
1.0 3.0 3.0 0. 0.98 0.0
1
0.8
0.95
```

This example corresponds to:
- Grid spacing: `DX = 1`.
- Maximum simulation time: `tMax = 10000`.
- Binary detection (`Nhits = 2`).
- Source parameters: `Rate = 1`, `Tau = 3`, `Diff = 3`, `Wind = 0`, `Epsilon = 0.98`, `Alpha = 0`.
- Particle threshold: `c_thr = 1`.
- Temporal overlap: `tOverlap = 3000`.
- All four output flags enabled.
- One searching agent.
- Agent environmental model identical to the actual source parameters.
- Agent speed: `V_agent = 1`.
- Agent weight: `0.8`.
- MDP discount factor: `gamma = 0.95`.

## 6. Output files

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

### 6.1 Agent information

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

### 6.2 Source information

The `Source_info` files contain one record per time step:

| Index | Quantity | Description |
|---|---|---|
| 1 | `episode` | Episode index. |
| 2 | `t` | Time step. |
| 3 | `x_source` | Source x-coordinate. |
| 4 | `y_source` | Source y-coordinate. |
| 5 | `actionS` | Source action at that time step. |


### 6.3 Belief information

The `Belief_info` files contain one record per time step:

| Index | Quantity | Description |
|---|---|---|
| 1 | `episode` | Episode index. |
| 2 | `t` | Time. |
| 3-6 | `Moments` | Moments of order 1 and 2 of expected x and y of the source. |
| 7-9 | `Entropies` | Entropy of the joint **x-u** (source position and velocity) belief; Entropy of belief marginalized over **u**; Entropy of belief marginalized over **x**. |
| 10-12 | `Likelihoods` | Belief on source position evaluated at the actual source position; belief over source velocity evaluated at the actual source velocity; belief over source state evaluated at the actual source state. |
| 13-20 | `Values` | Entropy and MDP value corresponding to each agent action. |

The code compiled with PRINTBELIEF flag will store in this directory binary files containing the full belief at each time step.

### 6.4 Time statistics

The `Time_statistics` files contain one record for each completed episode:

| Index | Quantity | Description |
|---|---|---|
| 1 | `episode` | Episode index. |
| 2 | `t` | Time step at termination. |
| 3 | `MD0` | Value of `MD0` for the agent that found the source. |
| 5 | `weight` | Weight of the successful agent. |
| 8 | `seed` | Random seed. |
| 9 | `distance` | Manhattan distance between agent and the source. |
