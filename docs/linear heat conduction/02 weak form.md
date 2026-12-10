### Weak Form and Finite Element Formulation of the Heat Equation

---

### 1. Multiply the strong form by a test function $w$

```math
\rho \, c \, \dot{T} \, w - \lambda \, T^{,\gamma \gamma} \, w = Q \, w
```

---

### 2. Integrate over the domain $\Omega$

```math
\int_{\Omega} \rho \, c \, \dot{T} \, w \, dV
- \int_{\Omega} \lambda \, T^{,\gamma\gamma} \, w \, dV
=
\int_{\Omega} Q \, w \, dV
```

---

### 3. Shift the derivative to the test function

Using integration by parts:

```math
T^{,\gamma\gamma} \, w = (T^{,\gamma} w)^{,\gamma} - T^{,\gamma} \, w^{,\gamma}
```

This leads to

```math
\int_{\Omega} \rho \, c \, \dot{T} \, w \, dV
+ \int_{\Omega} \lambda \, T^{,\gamma} \, w^{,\gamma} \, dV
=
\int_{\Omega} Q \, w \, dV
+ \int_{\Gamma_N} \lambda \, T^{,\gamma} n^\gamma \, w \, dA
```

---

### 4. Incorporate Robin boundary conditions

```math
\int_{\Omega} \rho \, c \, \dot{T} \, w \, dV
+ \int_{\Omega} \lambda \, T^{,\gamma} \, w^{,\gamma} \, dV
+ \int_{\Gamma_N} \alpha \, T \, w \, dA
=
\int_{\Omega} Q \, w \, dV
+ \int_{\Gamma_N} (\alpha \, \bar{T} + q) \, w \, dA
```

---

### 5. Discretize the solution

Decompose $T(\boldsymbol{x},t)$ as

```math
T(\boldsymbol{x},t) = T_j(t) \, \phi_j(\boldsymbol{x}), \quad j = 1,\dots,N
```

This gives

```math
\int_{\Omega} \rho \, c \, \dot{T}_j \, \phi_j \, w \, dV
+ \int_{\Omega} \lambda \, T_j \, \phi_j^{,\gamma} \, w^{,\gamma} \, dV
+ \int_{\Gamma_N} \alpha \, T_j \, \phi_j \, w \, dA
=
\int_{\Omega} Q \, w \, dV
+ \int_{\Gamma_N} (\alpha \, \bar{T} + q) \, w \, dA
```

---

### 6. Choose $`w = \phi_i`$

```math
M_{ij} \, \dot{T}_j + K_{ij} \, T_j + R_{ij} \, T_j = F_i + G_i
```

---

### 7. Definition of Matrices and Vectors

**Mass Matrix** $\boldsymbol{M} \in \mathbb{R}^{N \times N}$:

```math
M_{ij} = \rho \, c \int_{\Omega} \phi_i \, \phi_j \, dV
```

**Stiffness Matrix** $\boldsymbol{K} \in \mathbb{R}^{N \times N}$:

```math
K_{ij} = \lambda \int_{\Omega} \phi_i^{,\gamma} \, \phi_j^{,\gamma} \, dV
```

**Robin (Boundary) Matrix** $\boldsymbol{R} \in \mathbb{R}^{N \times N}$:

```math
R_{ij} = \alpha \int_{\Gamma_N} \phi_i \, \phi_j \, dA
```

**Load vector (volume sources)** $\boldsymbol{F} \in \mathbb{R}^{N}$:

```math
F_i = \int_{\Omega} Q \, \phi_i \, dV
```

**Neumann vector (surface sources)** $\boldsymbol{G} \in \mathbb{R}^{N}$:

```math
G_i = \int_{\Gamma_N} (\alpha \, \bar{T} + q) \, \phi_i \, dA
```
