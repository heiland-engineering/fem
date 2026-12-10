## Strong Formulation

> **Note:** Einstein summation convention is used in this section.

Let $\Omega \subset \mathbb{R}^3$ be a spatial domain with boundary $\partial \Omega$, and let $`t \in (0, t_\mathrm{end}]`$ denote the time interval.  

The displacement vector $\boldsymbol{u}(\boldsymbol{x},t)$, as a function of location $\boldsymbol{x} \in \Omega$ and time $t$, satisfies the **momentum equation**:

```math
\rho  \, \ddot{u}^{\alpha} - \sigma^{\alpha \beta,\beta} = \rho \,b^{\alpha}
```

where:  

- $\rho$ is the **mass density**  
- $\boldsymbol{\sigma}$ is the **stress tensor**  
- $\boldsymbol{b}$ is the **body force per unit reference volume**  

In order to close the system of equation, a constitutive law in needed to describe the relationship between stress and displacement:

```math
\begin{equation*}
\quad    \sigma^{\alpha \beta} = 2 \mu \, \varepsilon^{\alpha \beta} +   \lambda  \, \delta^{\alpha \beta} \,  \varepsilon^{\gamma \gamma}
\end{equation*}
```

With the kinematic equations

```math
\begin{equation*}
\quad \varepsilon^{\alpha \beta} = \frac{1}{2} \left(u^{\alpha,\beta} + u^{\beta,\alpha}  \right)
\end{equation*}
```

we get the final constitutive equations:

```math
\begin{equation*}
\quad    \sigma^{\alpha \beta} = \mu \, \left(u^{\alpha,\beta} + u^{\beta,\alpha}  \right)  +   \lambda  \, \delta^{\alpha \beta} \,  u^{\gamma, \gamma}
\end{equation*}
```

Boundary and initial conditions must be specified to fully define the problem.  

---

### Dirichlet Boundary Condition

On the boundary $`\Gamma_D \subseteq \partial \Omega`$, the displacement is prescribed:

```math
\begin{equation*}
u^{\alpha} = \bar{u}^{\alpha}.
\end{equation*}
```

---

### Neumann Boundary Condition

On the boundary $`\Gamma_N \subseteq \partial \Omega`$, the  stress tensor  is defined as:

```math
\sigma^{\alpha \beta} \, n^{\beta} = t^{\alpha}
```

where:  

- $\boldsymbol{t}$ is a **stress vector** applied on the surface  
- $n^\beta$ are the components of the **outward normal vector** $\boldsymbol{n}$ at the surface point $\boldsymbol{x}$
