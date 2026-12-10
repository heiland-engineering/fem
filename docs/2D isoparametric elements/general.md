## Isoparametric Finite Elements

An **isoparametric element** uses the same shape functions to describe both the geometry and the field variables. Finite elements are defined in **reference coordinates**:

```math
(\xi,\eta) \in [-1,1] \times [-1,1].
```

---

## Transformation to global coordinates

For an element with $n$ shape functions, the mapping to the **global coordinate system** $\boldsymbol{x}$ is

```math
\boldsymbol{x}(\xi,\eta) = \sum_{i=1}^{n} N_i(\xi,\eta)\, \boldsymbol{x}_i,
```

with the **shape function vector**

```math
\boldsymbol{N} =
\begin{bmatrix}
N_1(\xi,\eta) & \cdots & N_n(\xi,\eta)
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
\frac{\partial N_1}{\partial y} & \cdots & \frac{\partial N_n}{\partial y}
\end{bmatrix}
\in \mathbb{R}^{2 \times n}.
```

The **Jacobian matrix** is

```math
\boldsymbol{J} =
\begin{bmatrix}
\frac{\partial x}{\partial \xi} & \frac{\partial y}{\partial \xi} \\
\frac{\partial x}{\partial \eta} & \frac{\partial y}{\partial \eta}
\end{bmatrix}
\in \mathbb{R}^{2 \times 2},
```

with determinant

```math
\det(\boldsymbol{J}) =
\frac{\partial x}{\partial \xi} \frac{\partial y}{\partial \eta} -
\frac{\partial x}{\partial \eta} \frac{\partial y}{\partial \xi}.
```

The **inverse Jacobian** is

```math
\boldsymbol{J}^{-1} =
\frac{1}{\det(\boldsymbol{J})}
\begin{bmatrix}
\frac{\partial y}{\partial \eta} & -\frac{\partial y}{\partial \xi} \\
-\frac{\partial x}{\partial \eta} & \frac{\partial x}{\partial \xi}
\end{bmatrix}.
```

---

## Typical element integrals

### Mass-like integral

```math
\int_{\Omega^e} \boldsymbol{N}^T \boldsymbol{N} \, dA
=
\int_{\Omega^e(\xi,\eta)} \boldsymbol{N}^T(\xi,\eta) \, \boldsymbol{N}(\xi,\eta) \, \det(\boldsymbol{J}) \, d\xi d\eta
\in \mathbb{R}^{n \times n}.
```

### Stiffness-like integral

```math
\int_{\Omega^e} \boldsymbol{B}^T \boldsymbol{B} \, dA
=
\int_{\Omega^e(\xi,\eta)}
\left(\boldsymbol{J}^{-1} \boldsymbol{B}(\xi,\eta)\right)^T
\left(\boldsymbol{J}^{-1} \boldsymbol{B}(\xi,\eta)\right)
\det(\boldsymbol{J}) \, d\xi d\eta
\in \mathbb{R}^{n \times n}.
```

---

## Boundary integrals

For an edge $`\Gamma_{ij} \subset \partial \Omega = \Gamma_N^e`$, with local coordinate $s \in [0,1]$:

**Linear vector integral:**

```math
\int_{\Gamma_{ij}} \boldsymbol{N}^T \, d\Gamma
=
L_{ij} \int_0^1 \boldsymbol{N}^T(s) \, ds,
```

**Quadratic (matrix) integral:**

```math
\int_{\Gamma_{ij}} \boldsymbol{N}^T \boldsymbol{N} \, d\Gamma
=
L_{ij} \int_0^1 \boldsymbol{N}^T(s) \, \boldsymbol{N}(s) \, ds,
```

where $`L_{ij}`$ is the **physical length of the edge**.

---
