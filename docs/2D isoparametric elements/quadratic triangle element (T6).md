## Quadratic 2D Triangle Element (T6) in Reference Coordinates

The **quadratic triangle element** in reference coordinates has the following shape functions for $0 \leq \xi \leq 1$ and $0 \leq \eta \leq 1-\xi$:

```math
\begin{align*}
N_1 &= (1-\xi-\eta)(1-2\xi-2\eta) \\
N_2 &= \xi (2\xi-1) \\
N_3 &= \eta (2\eta-1) \\
N_4 &= 4 \xi (1-\xi-\eta) \\
N_5 &= 4 \xi \eta \\
N_6 &= 4 \eta (1-\xi-\eta)
\end{align*}
```

---

## Transformation to global coordinates

The mapping to the **global coordinate system** $\boldsymbol{x}$ is:

```math
\boldsymbol{x}(\xi,\eta) = \sum_{i=1}^{6} N_i(\xi,\eta) \, \boldsymbol{x}_i,
```

with the **shape function vector**:

```math
\boldsymbol{N} =
\begin{bmatrix}
N_1(\xi,\eta) & N_2(\xi,\eta) & N_3(\xi,\eta) & N_4(\xi,\eta) & N_5(\xi,\eta) & N_6(\xi,\eta)
\end{bmatrix}
\in \mathbb{R}^{1 \times 6}.
```

---

## Gradient matrix

The **gradient matrix** $\boldsymbol{B}$ in reference coordinates is

```math
\boldsymbol{B} =
\begin{bmatrix}
\frac{\partial N_1}{\partial \xi} & \cdots & \frac{\partial N_6}{\partial \xi} \\
\frac{\partial N_1}{\partial \eta} & \cdots & \frac{\partial N_6}{\partial \eta}
\end{bmatrix}
\in \mathbb{R}^{2 \times 6}.
```

---

## Inverse Jacobian and determinant

The **inverse Jacobian** is

```math
\boldsymbol{J}^{-1} =
\frac{1}{\det(\boldsymbol{J})}
\begin{bmatrix}
\frac{\partial y}{\partial \eta} & -\frac{\partial y}{\partial \xi} \\
-\frac{\partial x}{\partial \eta} & \frac{\partial x}{\partial \xi}
\end{bmatrix},
\quad
\boldsymbol{J} =
\begin{bmatrix}
\frac{\partial x}{\partial \xi} & \frac{\partial y}{\partial \xi} \\
\frac{\partial x}{\partial \eta} & \frac{\partial y}{\partial \eta}
\end{bmatrix}.
```

The **Jacobian determinant** is

```math
\det(\boldsymbol{J}) = \frac{\partial x}{\partial \xi} \frac{\partial y}{\partial \eta} - \frac{\partial x}{\partial \eta} \frac{\partial y}{\partial \xi}.
```

---

## Typical element integrals

**Mass-like integral (consistent mass matrix for T6):**

For a **uniform triangle**, the **analytical consistent mass matrix** is:

```math
\int_{\Omega^e} \boldsymbol{N}^T \boldsymbol{N} \, dA
=
\frac{\det(\boldsymbol{J})}{180}
\begin{bmatrix}
6 & -1 & -1 & 0 & -4 & 0\\
-1 & 6 & -1 & 0 & 0 & -4\\
-1 & -1 & 6 & -4 & 0 & 0\\
0 & 0 & -4 & 32 & 16 & 16\\
-4 & 0 & 0 & 16 & 32 & 16\\
0 & -4 & 0 & 16 & 16 & 32
\end{bmatrix}
\in \mathbb{R}^{6 \times 6}.
```

**Stiffness-like integral:**

```math
\int_{\Omega^e} (\boldsymbol{J}^{-1} \boldsymbol{B})^T (\boldsymbol{J}^{-1} \boldsymbol{B}) \, \det(\boldsymbol{J}) \, d\xi d\eta
\in \mathbb{R}^{6 \times 6}.
```

---

## Boundary integrals

For an edge $`\Gamma_{ij} \subset \partial \Omega = \Gamma_N^e`$, with $s \in [0,1]$ and three nodes per edge:

**Linear vector integral** along a quadratic edge:

```math
\int_0^1 \boldsymbol{N}^T(s) \, ds \, L_{ij} =
\frac{L_{ij}}{6}
\begin{bmatrix} 1 \\ 1 \\ 4 \end{bmatrix}.
```

**Quadratic (matrix) integral** along a quadratic edge:

```math
\int_0^1 \boldsymbol{N}^T(s) \boldsymbol{N}(s) \, ds \, L_{ij} =
\frac{L_{ij}}{30}
\begin{bmatrix}
4 & 2 & -1 \\
2 & 4 & 2 \\
-1 & 2 & 4
\end{bmatrix}.
```

The **edge length** is

```math
L_{ij} = \sqrt{(x_j - x_i)^2 + (y_j - y_i)^2}.
```
