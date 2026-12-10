## Isoparametric Finite Elements (3D)

An **isoparametric element** uses the same shape functions to describe both the geometry and the field variables. Finite elements are defined in **reference coordinates**:

```math
(\xi,\eta,\zeta) \in [-1,1] \times [-1,1] \times [-1,1].
```

---

## Transformation to global coordinates

For an element with $n$ shape functions, the mapping to the **global coordinate system** $\boldsymbol{x}$ is

```math
\boldsymbol{x}(\xi,\eta,\zeta) = \sum_{i=1}^{n} N_i(\xi,\eta,\zeta)\, \boldsymbol{x}_i,
```

with the **shape function vector**

```math
\boldsymbol{N} =
\begin{bmatrix}
N_1(\xi,\eta,\zeta) & \cdots & N_n(\xi,\eta,\zeta)
\end{bmatrix}
\in \mathbb{R}^{1 \times n}.
```

---

## Gradient and Jacobian

The **gradient matrix** $\boldsymbol{B}$ is defined as

```math
\boldsymbol{B} =
\begin{bmatrix}
\frac{\partial N_1}{\partial x} & \cdots & \frac{\partial N_n}{\partial x} \\
\frac{\partial N_1}{\partial y} & \cdots & \frac{\partial N_n}{\partial y} \\
\frac{\partial N_1}{\partial z} & \cdots & \frac{\partial N_n}{\partial z}
\end{bmatrix}
\in \mathbb{R}^{3 \times n}.
```

The **Jacobian matrix** is

```math
\boldsymbol{J} =
\begin{bmatrix}
\frac{\partial x}{\partial \xi} & \frac{\partial y}{\partial \xi} & \frac{\partial z}{\partial \xi} \\
\frac{\partial x}{\partial \eta} & \frac{\partial y}{\partial \eta} & \frac{\partial z}{\partial \eta} \\
\frac{\partial x}{\partial \zeta} & \frac{\partial y}{\partial \zeta} & \frac{\partial z}{\partial \zeta}
\end{bmatrix}
\in \mathbb{R}^{3 \times 3}.
```

Its determinant is

```math
\det(\boldsymbol{J}) =
\begin{vmatrix}
\frac{\partial x}{\partial \xi} & \frac{\partial y}{\partial \xi} & \frac{\partial z}{\partial \xi} \\
\frac{\partial x}{\partial \eta} & \frac{\partial y}{\partial \eta} & \frac{\partial z}{\partial \eta} \\
\frac{\partial x}{\partial \zeta} & \frac{\partial y}{\partial \zeta} & \frac{\partial z}{\partial \zeta}
\end{vmatrix}.
```

The **inverse Jacobian** is

```math
\boldsymbol{J}^{-1}
=
\frac{1}{\det(\boldsymbol{J})}
\mathrm{adj}(\boldsymbol{J}),
```

where $\mathrm{adj}(\boldsymbol{J})$ denotes the adjugate matrix.

---

## Typical element integrals

### Mass-like integral

```math
\int_{\Omega^e} \boldsymbol{N}^T \boldsymbol{N} \, dV
=
\int_{\Omega^e(\xi,\eta,\zeta)} \boldsymbol{N}^T(\xi,\eta,\zeta) \, \boldsymbol{N}(\xi,\eta,\zeta) \, \det(\boldsymbol{J}) \, d\xi d\eta d\zeta
\in \mathbb{R}^{n \times n}.
```

### Stiffness-like integral

```math
\int_{\Omega^e} \boldsymbol{B}^T \boldsymbol{B} \, dV
=
\int_{\Omega^e(\xi,\eta,\zeta)}
\left(\boldsymbol{J}^{-1} \boldsymbol{B}(\xi,\eta,\zeta)\right)^T
\left(\boldsymbol{J}^{-1} \boldsymbol{B}(\xi,\eta,\zeta)\right)
\det(\boldsymbol{J}) \, d\xi d\eta d\zeta
\in \mathbb{R}^{n \times n}.
```

---

## Boundary integrals

For a surface $`\Gamma_{ijk} \subset \partial \Omega = \Gamma_N^e`$, with local coordinates $(\xi,\eta) \in [-1,1]^2$:

**Linear vector integral:**

```math
\int_{\Gamma_{ijk}} \boldsymbol{N}^T \, d\Gamma
=
\int_{\Gamma_{ijk}(\xi,\eta)} \boldsymbol{N}^T(\xi,\eta) \, \| \boldsymbol{J}_\Gamma \| \, d\xi d\eta,
```

**Quadratic (matrix) integral:**

```math
\int_{\Gamma_{ijk}} \boldsymbol{N}^T \boldsymbol{N} \, d\Gamma
=
\int_{\Gamma_{ijk}(\xi,\eta)} \boldsymbol{N}^T(\xi,\eta) \, \boldsymbol{N}(\xi,\eta) \, \| \boldsymbol{J}_\Gamma \| \, d\xi d\eta,
```

where

```math
\| \boldsymbol{J}_\Gamma \|
=
\left\|
\frac{\partial \boldsymbol{x}}{\partial \xi}
\times
\frac{\partial \boldsymbol{x}}{\partial \eta}
\right\|
```

is the **surface Jacobian determinant**, representing the physical surface measure.
