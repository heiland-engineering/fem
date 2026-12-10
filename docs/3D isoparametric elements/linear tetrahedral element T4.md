## Linear 3D Tetrahedral Element (T4) in Reference Coordinates

The **tetrahedral element** defined in reference coordinates has the following shape functions for $0 \leq \xi \leq 1$, $0 \leq \eta \leq 1-\xi$, and $0 \leq \zeta \leq 1-\xi-\eta$:

```math
\begin{align*}
N_1 &= 1 - \xi - \eta - \zeta \\
N_2 &= \xi \\
N_3 &= \eta \\
N_4 &= \zeta
\end{align*}
```

---

## Transformation to global coordinates

The mapping to the **global coordinate system** $\boldsymbol{x}$ is:

```math
\boldsymbol{x}(\xi,\eta,\zeta) = \sum_{i=1}^{4} N_i(\xi,\eta,\zeta) \, \boldsymbol{x}_i,
```

with the **shape function vector**:

```math
\boldsymbol{N} =
\begin{bmatrix}
N_1(\xi,\eta,\zeta) & N_2(\xi,\eta,\zeta) & N_3(\xi,\eta,\zeta) & N_4(\xi,\eta,\zeta)
\end{bmatrix}
\in \mathbb{R}^{1 \times 4}.
```

---

## Gradient matrix

The **gradient matrix** $\boldsymbol{B}$ in reference coordinates is

```math
\boldsymbol{B} =
\begin{bmatrix}
\frac{\partial N_1}{\partial \xi} & \frac{\partial N_2}{\partial \xi} & \frac{\partial N_3}{\partial \xi} & \frac{\partial N_4}{\partial \xi} \\
\frac{\partial N_1}{\partial \eta} & \frac{\partial N_2}{\partial \eta} & \frac{\partial N_3}{\partial \eta} & \frac{\partial N_4}{\partial \eta} \\
\frac{\partial N_1}{\partial \zeta} & \frac{\partial N_2}{\partial \zeta} & \frac{\partial N_3}{\partial \zeta} & \frac{\partial N_4}{\partial \zeta}
\end{bmatrix}
=
\begin{bmatrix}
-1 & 1 & 0 & 0 \\
-1 & 0 & 1 & 0 \\
-1 & 0 & 0 & 1
\end{bmatrix}
\in \mathbb{R}^{3 \times 4}.
```

---

## Inverse Jacobian

The **Jacobian matrix** is

```math
\boldsymbol{J} =
\begin{bmatrix}
\frac{\partial x}{\partial \xi} & \frac{\partial y}{\partial \xi} & \frac{\partial z}{\partial \xi} \\
\frac{\partial x}{\partial \eta} & \frac{\partial y}{\partial \eta} & \frac{\partial z}{\partial \eta} \\
\frac{\partial x}{\partial \zeta} & \frac{\partial y}{\partial \zeta} & \frac{\partial z}{\partial \zeta}
\end{bmatrix}
=
\begin{bmatrix}
x_2 - x_1 & y_2 - y_1 & z_2 - z_1 \\
x_3 - x_1 & y_3 - y_1 & z_3 - z_1 \\
x_4 - x_1 & y_4 - y_1 & z_4 - z_1
\end{bmatrix}
\in \mathbb{R}^{3 \times 3}.
```

The **inverse Jacobian** is

```math
\boldsymbol{J}^{-1} = \frac{1}{\det(\boldsymbol{J})} \mathrm{adj}(\boldsymbol{J}),
```

where $\mathrm{adj}(\boldsymbol{J})$ is the adjugate matrix.

---

## Typical element integrals

**Mass-like integral:**

```math
\int_{\Omega^e} \boldsymbol{N}^T \boldsymbol{N} \, dV
=
\int_{\Omega^e(\xi,\eta,\zeta)} \boldsymbol{N}^T(\xi,\eta,\zeta) \, \boldsymbol{N}(\xi,\eta,\zeta) \, \det(\boldsymbol{J}) \, d\xi d\eta d\zeta
=
\frac{\det(\boldsymbol{J})}{120}
\begin{bmatrix}
2 & 1 & 1 & 1 \\
1 & 2 & 1 & 1 \\
1 & 1 & 2 & 1 \\
1 & 1 & 1 & 2
\end{bmatrix}
\in \mathbb{R}^{4 \times 4}.
```

**Stiffness-like integral:**

```math
\int_{\Omega^e} (\boldsymbol{J}^{-1} \boldsymbol{B})^T (\boldsymbol{J}^{-1} \boldsymbol{B}) \, \det(\boldsymbol{J}) \, d\xi d\eta d\zeta
=
\frac{1}{6} \det(\boldsymbol{J}) (\boldsymbol{J}^{-1} \boldsymbol{B})^T (\boldsymbol{J}^{-1} \boldsymbol{B})
\in \mathbb{R}^{4 \times 4}.
```

---

## Boundary integrals

For a face $`\Gamma_{ijk} \subset \partial \Omega = \Gamma_N^e`$, with local coordinates $(\xi,\eta)$ and $i,j,k = 1,2,3,4$:

**Linear vector integral:**

```math
\int_{\Gamma_{ijk}} \boldsymbol{N}^T \, d\Gamma
=
\frac{A_{ijk}}{3}
\begin{bmatrix} 1 & 1 & 1 \end{bmatrix}^T,
```

**Quadratic (matrix) integral:**

```math
\int_{\Gamma_{ijk}} \boldsymbol{N}^T \boldsymbol{N} \, d\Gamma
=
\frac{A_{ijk}}{12}
\begin{bmatrix}
2 & 1 & 1 \\
1 & 2 & 1 \\
1 & 1 & 2
\end{bmatrix}.
```

The **face area** is

```math
A_{ijk} = \frac{1}{2} \left\| (\boldsymbol{x}_j - \boldsymbol{x}_i) \times (\boldsymbol{x}_k - \boldsymbol{x}_i) \right\|.
```
