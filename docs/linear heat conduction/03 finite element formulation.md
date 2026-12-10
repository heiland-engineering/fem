The continuous domain $\Omega$ is approximated by a finite element mesh $`\Omega_h`$:

```math
\Omega \;\longrightarrow\;
\Omega_h = \bigcup_{e=1}^{n_e} \Omega^e
```

For each finite element $\Omega^e$ with $n$ nodes, the temperature field is approximated by

```math
T(t,\boldsymbol{x})
= \sum_{i=1}^{n} N_i(\boldsymbol{x})\, T_i(t)
= \boldsymbol{N}(\boldsymbol{x})\, \boldsymbol{T}(t)
```

with the nodal temperature vector

```math
\boldsymbol{T}(t) =
\begin{pmatrix}
T_1(t) \\
\vdots \\
T_n(t)
\end{pmatrix}
\in \mathbb{R}^{n}
```

and the shape function vector

```math
\boldsymbol{N}(\boldsymbol{x}) =
\begin{pmatrix}
N_1(\boldsymbol{x}) & \cdots & N_n(\boldsymbol{x})
\end{pmatrix}
\in \mathbb{R}^{1 \times n}
```

This leads to the local semi-discrete heat equation for each element:

```math
\boldsymbol{M}^e \, \dot{\boldsymbol{T}}
+ \left( \boldsymbol{K}^e + \boldsymbol{R}^e \right)\boldsymbol{T}
=
\boldsymbol{F}_Q^e + \boldsymbol{F}_q^e
```

with the local mass matrix

```math
\boldsymbol{M}^e
=
\int_{\Omega^e}
\rho c \, \boldsymbol{N}^T \boldsymbol{N} \, dV
\in \mathbb{R}^{n \times n}
```

The local conductivity (stiffness) matrix is given by

```math
\boldsymbol{K}^e
=
\int_{\Omega^e}
\lambda \, \boldsymbol{B}^T \boldsymbol{B} \, dV
\in \mathbb{R}^{n \times n}
```

where the gradient matrix $\boldsymbol{B}$ is defined as

```math
\boldsymbol{B} =
\begin{pmatrix}
\frac{\partial N_1}{\partial x} & \cdots & \frac{\partial N_n}{\partial x} \\
\frac{\partial N_1}{\partial y} & \cdots & \frac{\partial N_n}{\partial y} \\
\frac{\partial N_1}{\partial z} & \cdots & \frac{\partial N_n}{\partial z}
\end{pmatrix}
\in \mathbb{R}^{3 \times n}
```

The Robin (convection) matrix is

```math
\boldsymbol{R}^e
=
\int_{\Gamma_N^e}
\alpha \, \boldsymbol{N}^T \boldsymbol{N} \, dA
\in \mathbb{R}^{n \times n}
```

The volumetric heat source is approximated by

```math
Q(t,\boldsymbol{x})
= \sum_{i=1}^{n} N_i(\boldsymbol{x})\, Q_i(t)
= \boldsymbol{N}(\boldsymbol{x})\, \boldsymbol{Q}(t)
```

with

```math
\boldsymbol{Q}(t) =
\begin{pmatrix}
Q_1(t) \\
\vdots \\
Q_n(t)
\end{pmatrix}
\in \mathbb{R}^{n}
```

The corresponding volumetric load vector is

```math
\boldsymbol{F}_Q^e
=
\int_{\Omega^e}
\boldsymbol{N}^T \boldsymbol{N}\boldsymbol{Q}  \, dV
\in \mathbb{R}^{n}
```

The boundary load vector due to prescribed heat flux and ambient temperature is

```math
\boldsymbol{F}_q^e
=
\int_{\Gamma_N^e}
\boldsymbol{N}^T (\alpha \, \bar{T} + q) dA
\in \mathbb{R}^{n}
```

Given a first order time discretisation

```math
 \dot{\boldsymbol{T}} \approx  f_{s} (\boldsymbol{T}_k-\boldsymbol{T}_{k-1})
```

We get the final equation system in implicit form:

```math
\begin{equation*}
	\quad	\left( f_{s}\boldsymbol{M}^e+ \boldsymbol{K}^e+ \boldsymbol{R}^e\right)\boldsymbol{T}_k =\boldsymbol{F}_{Q,k}^e+\boldsymbol{F}^e_{q,k}+f_{s}\boldsymbol{M}^e\boldsymbol{T}_{k-1}
\end{equation*}
```

To incorporate Dirichlet boundary conditions, the temperature vector is split into free and Dirichlet nodes:

```math
\boldsymbol{T}=
\begin{pmatrix}
\boldsymbol{T}_f \\
\boldsymbol{T}_d \\
\end{pmatrix}
\in \mathbb{R}^{n}
```

This leads to a system of the following form:

```math
\begin{equation*}
	\quad
	\left( f_{s}
	\begin{pmatrix}
        \boldsymbol{M}^e_{ff} & \boldsymbol{M}^e_{fd}\\
        \boldsymbol{M}^e_{df} & \boldsymbol{M}^e_{dd}
    \end{pmatrix}
+
\begin{pmatrix}
        \boldsymbol{K}^e_{ff} & \boldsymbol{K}^e_{fd}\\
        \boldsymbol{K}^e_{df} & \boldsymbol{K}^e_{dd}
\end{pmatrix}
+
\begin{pmatrix}
        \boldsymbol{R}^e_{ff} & \boldsymbol{R}^e_{fd}\\
        \boldsymbol{R}^e_{df} & \boldsymbol{R}^e_{dd}
\end{pmatrix}
\right)
\begin{pmatrix}
    \boldsymbol{T}_{f,k} \\
    \boldsymbol{T}_{d,k} \\
\end{pmatrix}
=
\begin{pmatrix}
    \boldsymbol{F}^e_{Qf,k} \\
    \boldsymbol{F}^e_{Qd,k} \\
\end{pmatrix}
+
\begin{pmatrix}
    \boldsymbol{F}^e_{qf,k} \\
    \boldsymbol{F}^e_{qd,k} \\
\end{pmatrix}
+ f_{s}
	\begin{pmatrix}
        \boldsymbol{M}^e_{ff} & \boldsymbol{M}^e_{fd}\\
        \boldsymbol{M}^e_{df} & \boldsymbol{M}^e_{dd}
    \end{pmatrix}
\begin{pmatrix}
    \boldsymbol{T}_{f,k-1} \\
    \boldsymbol{T}_{d,k-1} \\
\end{pmatrix}
\end{equation*}
```

Eliminating the Dirichlet degree of freedoms leads to:

```math
\begin{equation*}
	\quad	\left( f_{s}\boldsymbol{M}^e_{ff}+ \boldsymbol{K}^e_{ff}+ \boldsymbol{R}^e_{ff}\right)\boldsymbol{T}_{f,k} =\boldsymbol{F}_{Qf,k}^e+\boldsymbol{F}_{qf,k}^e +f_{s}\boldsymbol{M}^e_{ff}\boldsymbol{T}_{f,k-1}
- \left( f_{s}\boldsymbol{M}^e_{fd}+ \boldsymbol{K}^e_{fd}+ \boldsymbol{R}^e_{fd}\right)\boldsymbol{T}_{d,k}
+f_{s}\boldsymbol{M}^e_{fd}\boldsymbol{T}_{d,k-1}
\end{equation*}
```
