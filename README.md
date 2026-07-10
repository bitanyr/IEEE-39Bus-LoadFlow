# IEEE 39-Bus System (New England) Load Flow Analysis via Newton-Raphson Method

This repository contains a robust, production-grade MATLAB implementation of the steady-state **Newton-Raphson (NR) Load Flow Algorithm** customized for the standard **IEEE 39-bus system** (New England Test System). The project evaluates bus voltage magnitudes, phase angles, active/reactive power profiles, shunt reactive compensation, and transmission line branch flows/losses.

---

## Technical Specifications & System Profile
The IEEE 39-bus system represents a simplified model of the New England power grid, characterized by:
* **Buses:** 39 (1 Slack Bus [Bus 31], 9 PV Buses, and 29 PQ Buses)
* **Transmission Lines & Transformers:** 46 branches
* **Generators:** 10 units
* **Base MVA:** 100 MVA

---

## Mathematical Formulation

The steady-state network performance is governed by the nodal Admittance Matrix ($Y_{bus} = G + jB$). The complex power injection at any bus $i$ must satisfy the non-linear power balance equations:

$$P_i = |V_i| \sum_{j=1}^{N_{bus}} |V_j| \left( G_{ij}\cos\theta_{ij} + B_{ij}\sin\theta_{ij} \right)$$

$$Q_i = |V_i| \sum_{j=1}^{N_{bus}} |V_j| \left( G_{ij}\sin\theta_{ij} - B_{ij}\cos\theta_{ij} \right)$$

Where $\theta_{ij} = \delta_i - \delta_j$ represents the voltage phase angle difference between bus $i$ and bus $j$.

### Linearized Mismatch System & Jacobian Matrix
To find the state variables (voltage magnitudes $|V|$ for PQ buses and angles $\delta$ for non-slack buses), the system is linearized via Taylor series expansion at each iteration $k$:

$$\begin{bmatrix} \Delta P^{(k)} \\ \Delta Q^{(k)} \end{bmatrix} = \begin{bmatrix} J_{11} & J_{12} \\ J_{21} & J_{22} \end{bmatrix} \begin{bmatrix} \Delta \delta^{(k)} \\ \Delta |V|^{(k)} \end{bmatrix}$$

The sub-matrices of the **Jacobian Matrix** ($J$) are formulated via partial differentiation:
* **$J_{11} \ (\partial P / \partial \delta)$:**
  $$\text{Off-diagonal } (i \neq j): \quad J_{11}(i,j) = |V_i||V_j|(G_{ij}\sin\theta_{ij} - B_{ij}\cos\theta_{ij})$$
  $$\text{Diagonal } (i = j): \quad J_{11}(i,i) = -Q_i^{calc} - B_{ii}|V_i|^2$$

* **$J_{12} \ (\partial P / \partial |V|)$:**
  $$\text{Off-diagonal } (i \neq j): \quad J_{12}(i,j) = |V_i|(G_{ij}\cos\theta_{ij} + B_{ij}\sin\theta_{ij})$$
  $$\text{Diagonal } (i = j): \quad J_{12}(i,i) = \frac{P_i^{calc}}{|V_i|} + G_{ii}|V_i|$$

* **$J_{21} \ (\partial Q / \partial \delta)$:**
  $$\text{Off-diagonal } (i \neq j): \quad J_{21}(i,j) = -|V_i||V_j|(G_{ij}\cos\theta_{ij} + B_{ij}\sin\theta_{ij})$$
  $$\text{Diagonal } (i = j): \quad J_{21}(i,i) = P_i^{calc} - G_{ii}|V_i|^2$$

* **$J_{22} \ (\partial Q / \partial |V|)$:**
  $$\text{Off-diagonal } (i \neq j): \quad J_{22}(i,j) = |V_i|(G_{ij}\sin\theta_{ij} - B_{ij}\cos\theta_{ij})$$
  $$\text{Diagonal } (i = j): \quad J_{22}(i,i) = \frac{Q_i^{calc}}{|V_i|} - B_{ii}|V_i|$$

---

## Core Algorithmic Features

### 1. Dynamic PV-PQ Bus Switching (Q-Limit Enforcement)
In practical power system operation, reactive power limits ($Q_{min}$ and $Q_{max}$) constrain synchronous generators. If a PV bus violates its reactive boundary ($Q_{g,i} \notin [Q_{min,i}, Q_{max,i}]$) during NR iterations:
1. The bus type is dynamically converted from **PV $\rightarrow$ PQ**.
2. The reactive power injection is fixed at the violated boundary limit ($Q_{spec,i} = Q_{limit,i} - Q_{d,i}$).
3. The voltage magnitude regulation is released, converting $|V_i|$ into an unknown state variable.
4. The Jacobian matrix dimension is dynamically updated to account for the new $\Delta Q$ mismatch equation.

### 2. Voltage Stability & Ill-Conditioned Grid Mitigation (Heuristic Load Shedding)
Heavily stressed networks operating close to the Maximum Loadability Limit (critical point on the PV/QV nose curve) face numerical divergence due to the near-singularity of the Jacobian matrix. 

To mitigate ill-conditioned divergence, this script implements an automated **Heuristic Voltage Boundary Controller**:
* If convergence fails within the maximum numerical iterations, a 1% step-wise scaling decrement factor (`Qd_factor`) is automatically applied to the reactive power load demands ($Q_d$).
* This control action restores numerical solvability, identifying the boundary operating conditions and preventing total mathematical collapse.

---

## Repository Structure

```text
IEEE-39Bus-LoadFlow/
├── project.m              # Core MATLAB solver script (includes automation for plots)
├── Netdata_39bus.xlsx     # Grid parameters (Bus_Data and Line_Data sheets)
├── README.md              # Documentation and mathematical formulation
└── results/               # Generated simulation assets
    ├── Result.xls         # Structured load flow output tables
    └── Voltage_Profile.png # High-resolution visualization of system state variables
