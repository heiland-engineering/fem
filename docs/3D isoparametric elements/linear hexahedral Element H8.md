## Linear 3D Hexahedral Element (H8) in Reference Coordinates

The **hexahedral element** defined in reference coordinates has the following shape functions for $-1 \le \xi \le 1$, $-1 \le \eta \le 1$, and $-1 \le \zeta \le 1$:

```math
\begin{align*}
N_1 &= \frac{1}{8}(1-\xi)(1-\eta)(1-\zeta) \\
N_2 &= \frac{1}{8}(1+\xi)(1-\eta)(1-\zeta) \\
N_3 &= \frac{1}{8}(1+\xi)(1+\eta)(1-\zeta) \\
N_4 &= \frac{1}{8}(1-\xi)(1+\eta)(1-\zeta) \\
N_5 &= \frac{1}{8}(1-\xi)(1-\eta)(1+\zeta) \\
N_6 &= \frac{1}{8}(1+\xi)(1-\eta)(1+\zeta) \\
N_7 &= \frac{1}{8}(1+\xi)(1+\eta)(1+\zeta) \\
N_8 &= \frac{1}{8}(1-\xi)(1+\eta)(1+\zeta)
\end{align*}
```

* * *

## Transformation to global coordinates

The mapping to the **global coordinate system** $\boldsymbol{x} = (x,y,z)^T$ is:

```math
\boldsymbol{x}(\xi,\eta,\zeta)
=
\sum_{i=1}^{8}
N_i(\xi,\eta,\zeta)\,\boldsymbol{x}_i
```

with the **shape function vector**

```math
\boldsymbol{N}
=
\begin{bmatrix}
N_1 & N_2 & N_3 & N_4 & N_5 & N_6 & N_7 & N_8
\end{bmatrix}
\in \mathbb{R}^{1 \times 8}.
```

* * *

## Gradient matrix

The **gradient matrix** $\boldsymbol{B}$ in reference coordinates is

```math
\boldsymbol{B}
=
\begin{bmatrix}
\frac{\partial N_1}{\partial \xi} & \frac{\partial N_2}{\partial \xi} & \frac{\partial N_3}{\partial \xi} & \frac{\partial N_4}{\partial \xi} & \frac{\partial N_5}{\partial \xi} & \frac{\partial N_6}{\partial \xi} & \frac{\partial N_7}{\partial \xi} & \frac{\partial N_8}{\partial \xi} \\
\frac{\partial N_1}{\partial \eta} & \frac{\partial N_2}{\partial \eta} & \frac{\partial N_3}{\partial \eta} & \frac{\partial N_4}{\partial \eta} & \frac{\partial N_5}{\partial \eta} & \frac{\partial N_6}{\partial \eta} & \frac{\partial N_7}{\partial \eta} & \frac{\partial N_8}{\partial \eta} \\
\frac{\partial N_1}{\partial \zeta} & \frac{\partial N_2}{\partial \zeta} & \frac{\partial N_3}{\partial \zeta} & \frac{\partial N_4}{\partial \zeta} & \frac{\partial N_5}{\partial \zeta} & \frac{\partial N_6}{\partial \zeta} & \frac{\partial N_7}{\partial \zeta} & \frac{\partial N_8}{\partial \zeta}
\end{bmatrix}
\in \mathbb{R}^{3 \times 8}.
```

is explicitly:

```math
\boldsymbol{B}
=
\frac{1}{8}
\begin{bmatrix}
-(1-\eta)(1-\zeta) &
 (1-\eta)(1-\zeta) &
 (1+\eta)(1-\zeta) &
-(1+\eta)(1-\zeta) &
-(1-\eta)(1+\zeta) &
 (1-\eta)(1+\zeta) &
 (1+\eta)(1+\zeta) &
-(1+\eta)(1+\zeta)
\\[8pt]
-(1-\xi)(1-\zeta) &
-(1+\xi)(1-\zeta) &
 (1+\xi)(1-\zeta) &
 (1-\xi)(1-\zeta) &
-(1-\xi)(1+\zeta) &
-(1+\xi)(1+\zeta) &
 (1+\xi)(1+\zeta) &
 (1-\xi)(1+\zeta)
\\[8pt]
-(1-\xi)(1-\eta) &
-(1+\xi)(1-\eta) &
-(1+\xi)(1+\eta) &
-(1-\xi)(1+\eta) &
 (1-\xi)(1-\eta) &
 (1+\xi)(1-\eta) &
 (1+\xi)(1+\eta) &
 (1-\xi)(1+\eta)
\end{bmatrix}
```

* * *

## Jacobian and Inverse Jacobian

The **Jacobian matrix** is defined as

```math
\boldsymbol{J}
=
\frac{\partial (x,y,z)}{\partial (\xi,\eta,\zeta)}
=
\begin{bmatrix}
\frac{\partial x}{\partial \xi} &
\frac{\partial x}{\partial \eta} &
\frac{\partial x}{\partial \zeta}
\\[6pt]
\frac{\partial y}{\partial \xi} &
\frac{\partial y}{\partial \eta} &
\frac{\partial y}{\partial \zeta}
\\[6pt]
\frac{\partial z}{\partial \xi} &
\frac{\partial z}{\partial \eta} &
\frac{\partial z}{\partial \zeta}
\end{bmatrix}
\in \mathbb{R}^{3 \times 3}
```

with

```math
\frac{\partial x}{\partial \xi}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \xi} x_i,
\qquad
\frac{\partial x}{\partial \eta}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \eta} x_i,
\qquad
\frac{\partial x}{\partial \zeta}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \zeta} x_i
```

```math
\frac{\partial y}{\partial \xi}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \xi} y_i,
\qquad
\frac{\partial y}{\partial \eta}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \eta} y_i,
\qquad
\frac{\partial y}{\partial \zeta}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \zeta} y_i
```

```math
\frac{\partial z}{\partial \xi}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \xi} z_i,
\qquad
\frac{\partial z}{\partial \eta}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \eta} z_i,
\qquad
\frac{\partial z}{\partial \zeta}
=
\sum_{i=1}^{8}
\frac{\partial N_i}{\partial \zeta} z_i
```

* * *

## Typical element integrals

**Mass-like integral:**  
$3 \times 3 \times 3$ Gauss quadrature is needed for the exact solution

```math
\int_{\Omega^e}
\boldsymbol{N}^T \boldsymbol{N}
\, dV
=
\sum_{i=1}^{3}
\sum_{j=1}^{3}
\sum_{k=1}^{3}
w_i w_j w_k
\,
N^T(\xi_i,\eta_j,\zeta_k)
N(\xi_i,\eta_j,\zeta_k)
\det(\boldsymbol{J}(\xi_i,\eta_j,\zeta_k))
\in \mathbb{R}^{8 \times 8}
```

**Stiffness-like integral:**  
$2 \times 2 \times 2$ Gauss quadrature is needed for the exact solution

```math
\int_{\Omega^e}
(\boldsymbol{J}^{-T}\boldsymbol{B})^T
(\boldsymbol{J}^{-T}\boldsymbol{B})
\det(\boldsymbol{J})
\, d\xi d\eta d\zeta
=
\sum_{i=1}^{2}
\sum_{j=1}^{2}
\sum_{k=1}^{2}
w_i w_j w_k
\,
B^T(\xi_i,\eta_j,\zeta_k)
B(\xi_i,\eta_j,\zeta_k)
\det(\boldsymbol{J}(\xi_i,\eta_j,\zeta_k))
\in \mathbb{R}^{8 \times 8}
```

For 3D Gauss quadrature with 3 points per direction:

1D Gauss points:

```math
\xi_1 = -\sqrt{\frac{3}{5}},
\quad
\xi_2 = 0,
\quad
\xi_3 = \sqrt{\frac{3}{5}}
```

1D Gauss weights:

```math
w_1 = \frac{5}{9},
\quad
w_2 = \frac{8}{9},
\quad
w_3 = \frac{5}{9}
```

* * *

## Boundary integrals

For a face $`\Gamma^e_f \subset \partial \Omega^e`$,
let $(\xi,\eta)$ be the two local coordinates on the face,
with $(\xi,\eta) \in [-1,1]^2$.

The surface mapping is

```math
\boldsymbol{x}(\xi,\eta)
=
\sum_{i=1}^{8}
N_i(\xi,\eta,\zeta_f)\,\boldsymbol{x}_i
```

where $`\zeta_f = \pm 1`$ (or equivalently fixing $\xi=\pm1$ or $\eta=\pm1$
depending on the face).

---

### Surface Jacobian

The surface differential is

```math
d\Gamma
=
\left\|
\frac{\partial \boldsymbol{x}}{\partial \xi}
\times
\frac{\partial \boldsymbol{x}}{\partial \eta}
\right\|
\, d\xi d\eta
```

Define the **surface Jacobian**

```math
J_s(\xi,\eta)
=
\left\|
\frac{\partial \boldsymbol{x}}{\partial \xi}
\times
\frac{\partial \boldsymbol{x}}{\partial \eta}
\right\|
```

---

## Linear boundary vector integral

```math
\int_{\Gamma^e_f}
\boldsymbol{N}^T
\, d\Gamma
=
\int_{-1}^{1}
\int_{-1}^{1}
\boldsymbol{N}^T(\xi,\eta)
\, J_s(\xi,\eta)
\, d\xi d\eta
```

Using **2 × 2 Gauss quadrature** (exact for H8 faces):

```math
=
\sum_{i=1}^{2}
\sum_{j=1}^{2}
w_i w_j
\,
\boldsymbol{N}^T(\xi_i,\eta_j)
\, J_s(\xi_i,\eta_j)
```

Result:

```math
\in \mathbb{R}^{8 \times 1}
```

(Only the four nodes of the active face contribute;
the others evaluate to zero.)

---

## Quadratic boundary matrix integral

```math
\int_{\Gamma^e_f}
\boldsymbol{N}^T \boldsymbol{N}
\, d\Gamma
=
\int_{-1}^{1}
\int_{-1}^{1}
\boldsymbol{N}^T
\boldsymbol{N}
\, J_s(\xi,\eta)
\, d\xi d\eta
```

Using **2 × 2 Gauss quadrature**:

```math
=
\sum_{i=1}^{2}
\sum_{j=1}^{2}
w_i w_j
\,
\boldsymbol{N}^T(\xi_i,\eta_j)
\boldsymbol{N}(\xi_i,\eta_j)
\, J_s(\xi_i,\eta_j)
```

Result:

```math
\in \mathbb{R}^{8 \times 8}
```

---

## 2D Gauss quadrature (per direction)

Gauss points:

```math
\xi_1 = -\frac{1}{\sqrt{3}},
\qquad
\xi_2 = \frac{1}{\sqrt{3}}
```

Weights:

```math
w_1 = 1,
\qquad
w_2 = 1
```
