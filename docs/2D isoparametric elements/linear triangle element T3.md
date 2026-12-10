## Linear 2D Triangle Element (T3) in Reference Coordinates

The **triangle element** defined in reference coordinates has the following shape functions for  $0 \leq \xi \leq 1$ and $0 \leq \eta \leq 1-\xi$:

```math
\begin{align*}
N_1 &= 1 - \xi - \eta \\
N_2 &= \xi \\
N_3 &= \eta
\end{align*}
```

---

## Transformation to global coordinates

The mapping to the **global coordinate system** $\boldsymbol{x}$ is:

```math
\boldsymbol{x}(\xi,\eta) = \sum_{i=1}^{3} N_i(\xi,\eta) \, \boldsymbol{x}_i,
```

with the **shape function vector**:

```math
\boldsymbol{N} =
\begin{bmatrix}
N_1(\xi,\eta) & N_2(\xi,\eta) & N_3(\xi,\eta)
\end{bmatrix}
\in \mathbb{R}^{1 \times 3}.
```

---

## Gradient matrix

The **gradient matrix** $\boldsymbol{B}$ in reference coordinates is

```math
\boldsymbol{B} =
\begin{bmatrix}
\frac{\partial N_1}{\partial \xi} & \frac{\partial N_2}{\partial \xi} & \frac{\partial N_3}{\partial \xi} \\
\frac{\partial N_1}{\partial \eta} & \frac{\partial N_2}{\partial \eta} & \frac{\partial N_3}{\partial \eta}
\end{bmatrix}
=
\begin{bmatrix}
-1 & 1 & 0 \\
-1 & 0 & 1
\end{bmatrix}
\in \mathbb{R}^{2 \times 3}.
```

---

## Inverse Jacobian

The **inverse Jacobian** is defined as

```math
\boldsymbol{J}^{-1} =
\frac{1}{\det(\boldsymbol{J})}
\begin{bmatrix}
\frac{\partial y}{\partial \eta} & -\frac{\partial y}{\partial \xi} \\
-\frac{\partial x}{\partial \eta} & \frac{\partial x}{\partial \xi}
\end{bmatrix}
=
\frac{1}{\det(\boldsymbol{J})}
\begin{bmatrix}
y_3 - y_1 & y_1 - y_2 \\
x_1 - x_3 & x_2 - x_1
\end{bmatrix}
\in \mathbb{R}^{2 \times 2}.
```

The **Jacobian determinant** is

```math
\det(\boldsymbol{J}) =
\frac{\partial x}{\partial \xi} \frac{\partial y}{\partial \eta} -
\frac{\partial x}{\partial \eta} \frac{\partial y}{\partial \xi}
= x_1 (y_2 - y_3) + x_2 (y_3 - y_1) + x_3 (y_1 - y_2).
```

---

## Typical element integrals

**Mass-like integral:**

```math
\int_{\Omega^e} \boldsymbol{N}^T \boldsymbol{N} \, dA
=
\int_{\Omega^e(\xi,\eta)} \boldsymbol{N}^T(\xi,\eta) \, \boldsymbol{N}(\xi,\eta) \, \det(\boldsymbol{J}) \, d\xi d\eta
=
\frac{\det(\boldsymbol{J})}{24}
\begin{bmatrix}
2 & 1 & 1 \\
1 & 2 & 1 \\
1 & 1 & 2
\end{bmatrix}
\in \mathbb{R}^{3 \times 3}.
```

**Stiffness-like integral:**

```math
\int_{\Omega^e} (\boldsymbol{J}^{-1} \boldsymbol{B})^T (\boldsymbol{J}^{-1} \boldsymbol{B}) \, \det(\boldsymbol{J}) \, d\xi d\eta
=
\frac{1}{2} \det(\boldsymbol{J}) (\boldsymbol{J}^{-1} \boldsymbol{B})^T (\boldsymbol{J}^{-1} \boldsymbol{B})
\in \mathbb{R}^{3 \times 3}.
```

---

## Boundary integrals

For an edge $`\Gamma_{ij} \subset \partial \Omega = \Gamma_N^e`$, with $s \in [0,1]$ and $i,j = 1,2,3$:

**Linear vector integral:**

```math
\int_0^1 \boldsymbol{N}^T(s) \, ds \, L_{ij} = \frac{L_{ij}}{2}.
```

**Quadratic (matrix) integral:**

```math
\int_0^1 \boldsymbol{N}^T(s) \boldsymbol{N}(s) \, ds \, L_{ij} =
\frac{L_{ij}}{6}
\begin{bmatrix}
2 & 1 \\
1 & 2
\end{bmatrix}.
```

The **edge length** is

```math
L_{ij} = \sqrt{(x_j - x_i)^2 + (y_j - y_i)^2}.
```
