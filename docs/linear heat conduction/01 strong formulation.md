## Strong Form of the Linear Heat Equation

> **Note:** Einstein summation convention is used in this section.

Let $\Omega \subset \mathbb{R}^3$ be a spatial domain with boundary $\partial \Omega$, and let $`t \in (0, t_\mathrm{end}]`$ denote the time interval.  

The temperature field $T(\boldsymbol{x},t)$, as a function of location $\boldsymbol{x} \in \Omega$ and time $t$, satisfies the **linear heat equation**:

```math
\rho \, c \, \dot{T} - \lambda \, T^{,\gamma\gamma} = Q,
```

where:  

- $\rho$ is the **mass density**  
- $c$ is the **specific heat capacity**  
- $\lambda$ is the **thermal conductivity**  
- $Q$ is a **volume-related heat source**

Boundary and initial conditions must be specified to fully define the problem.  

---

### Dirichlet Boundary Condition

On the boundary $`\Gamma_D \subseteq \partial \Omega`$, the temperature is prescribed:

```math
T = \bar{T}.
```

---

### Robin (Convective) Boundary Condition

On the boundary $`\Gamma_N \subseteq \partial \Omega`$, the **heat flux** is given by:

```math
- \lambda \, T^{,\gamma} \, n^\gamma = \alpha (\bar{T} - T) + q,
```

where:  

- $\alpha$ is the **film coefficient** describing heat exchange with another body at temperature $\bar{T}$  
- $q$ is a **direct heat flux** applied on the surface  
- $n^\gamma$ are the components of the **outward normal vector** $\boldsymbol{n}$ at the surface point $\boldsymbol{x}$
