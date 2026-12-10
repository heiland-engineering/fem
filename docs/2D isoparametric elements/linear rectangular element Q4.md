## Linear 2D Rectangular Element (Q4) in Reference Coordinates

The **rectangular element** defined in reference coordinates has the following shape functions for $-1 \leq \xi \leq 1$ and $-1 \leq \eta \leq 1$:

```math
\begin{align*}
N_1 &= \frac{1}{4} (1-\xi)(1-\eta) \\
N_2 &= \frac{1}{4} (1+\xi)(1-\eta) \\
N_3 &= \frac{1}{4} (1+\xi)(1+\eta) \\
N_4 &= \frac{1}{4} (1-\xi)(1+\eta)
\end{align*}
```

* * *

## Transformation to global coordinates

The mapping to the **global coordinate system** $\boldsymbol{x}$ is:

```math
\boldsymbol{x}(\xi,\eta) = \sum_{i=1}^{4} N_i(\xi,\eta) \, \boldsymbol{x}_i,
```

with the **shape function vector**:

```math
\boldsymbol{N} =
\begin{bmatrix}
N_1(\xi,\eta) & N_2(\xi,\eta) & N_3(\xi,\eta) & N_4(\xi,\eta)
\end{bmatrix}
\in \mathbb{R}^{1 \times 4}.
```

* * *

## Gradient matrix

The **gradient matrix** $\boldsymbol{B}$ in reference coordinates is

```math
\boldsymbol{B} =
\begin{bmatrix}
\frac{\partial N_1}{\partial \xi} & \frac{\partial N_2}{\partial \xi} & \frac{\partial N_3}{\partial \xi} & \frac{\partial N_4}{\partial \xi} \\
\frac{\partial N_1}{\partial \eta} & \frac{\partial N_2}{\partial \eta} & \frac{\partial N_3}{\partial \eta} & \frac{\partial N_4}{\partial \eta}
\end{bmatrix}
=
\begin{bmatrix}
-\frac{1}{4}(1-\eta) & \frac{1}{4}(1-\eta) & \frac{1}{4}(1+\eta) & -\frac{1}{4}(1+\eta) \\
-\frac{1}{4}(1-\xi) & -\frac{1}{4}(1+\xi) & \frac{1}{4}(1+\xi) & \frac{1}{4}(1-\xi)
\end{bmatrix}
\in \mathbb{R}^{2 \times 4}.
```

* * *

## Jacobian and Inverse Jacobian

The **Jacobian matrix** is

```math
\boldsymbol{J} =
\begin{bmatrix}
\frac{\partial x}{\partial \xi} & \frac{\partial y}{\partial \xi} \\
\frac{\partial x}{\partial \eta} & \frac{\partial y}{\partial \eta}
\end{bmatrix}
\in \mathbb{R}^{2 \times 2}, \quad
\boldsymbol{J}^{-1} =
\frac{1}{\det(\boldsymbol{J})}
\begin{bmatrix}
\frac{\partial y}{\partial \eta} & -\frac{\partial y}{\partial \xi} \\
-\frac{\partial x}{\partial \eta} & \frac{\partial x}{\partial \xi}
\end{bmatrix}.
```

```math
\frac{\partial x}{\partial \xi} = \sum_{i=1}^{4} \frac{\partial N_i}{\partial \xi} x_i, \quad
\frac{\partial x}{\partial \eta} = \sum_{i=1}^{4} \frac{\partial N_i}{\partial \eta} x_i
```

```math
\frac{\partial y}{\partial \xi} = \sum_{i=1}^{4} \frac{\partial N_i}{\partial \xi} y_i, \quad
\frac{\partial y}{\partial \eta} = \sum_{i=1}^{4} \frac{\partial N_i}{\partial \eta} y_i
```

The **Jacobian determinant** is

```math
\det(\boldsymbol{J}) = \frac{\partial x}{\partial \xi} \frac{\partial y}{\partial \eta} -
\frac{\partial x}{\partial \eta} \frac{\partial y}{\partial \xi}.
```

* * *

## Typical element integrals

**Mass-like integral:**  
$3\times3$  Gauss quadrature is needed for the exact solution

```math
\int_{\Omega^e} \boldsymbol{N}^T \boldsymbol{N} \, dA
=
\sum_{i=1}^{3} \sum_{j=1}^{3} w_i w_j  \, N^T(\xi_i, \eta_j) \, N(\xi_i, \eta_j) \, \det(\mathbf{J}(\xi_i, \eta_j))
\in \mathbb{R}^{4 \times 4}.
```

**Stiffness-like integral:**  
$2\times2$ Gauss quadrature is needed for the exact solution

```math
\int_{\Omega^e} (\boldsymbol{J}^{-1} \boldsymbol{B})^T (\boldsymbol{J}^{-1} \boldsymbol{B}) \, \det(\boldsymbol{J}) \, d\xi d\eta
= \sum_{i=1}^{2} \sum_{j=1}^{2} w_i w_j \, B^T(\xi_i, \eta_j) \, B(\xi_i, \eta_j) \, \det(J(\xi_i, \eta_j))
\in \mathbb{R}^{4 \times 4}.
```

For 2D Gauss quadrature with 3 points per direction:

1D Gauss points:

```math
\xi_1 = -\sqrt{\frac{3}{5}},\quad
\xi_2 = 0, \quad
\xi_3 = \sqrt{\frac{3}{5}}
```

1D Gauss weights:

```math
w_1 = \frac{5}{9}, \quad
w_2 = \frac{8}{9}, \quad
w_3 = \frac{5}{9}
```

* * *

## Boundary integrals

For an edge $`\Gamma_{ij} \subset \partial \Omega = \Gamma_N^e`$, with $s \in [-1,1]$ and $i,j = 1,\dots,4$:

**Linear vector integral:**

```math
\int_{-1}^{1} \boldsymbol{N}^T(s) \, ds \, L_{ij} = \frac{L_{ij}}{2}
\begin{bmatrix} 1 \\ 1 \end{bmatrix}.
```

**Quadratic (matrix) integral:**

```math
\int_{-1}^{1} \boldsymbol{N}^T(s) \boldsymbol{N}(s) \, ds \, L_{ij} =
\frac{L_{ij}}{6}
\begin{bmatrix} 2 & 1 \\ 1 & 2 \end{bmatrix}.
```

The **edge length** is

```math
L_{ij} = \sqrt{(x_j - x_i)^2 + (y_j - y_i)^2}.
```
