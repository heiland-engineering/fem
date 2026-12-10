The continuous domain $\Omega$ is approximated by a finite element mesh $`\Omega_h`$:

```math
\Omega \;\longrightarrow\;
\Omega_h = \bigcup_{e=1}^{n_e} \Omega^e
```

For each finite element $\Omega^e$ with $n$ nodes, the displacement field

```math
\begin{equation*}
   \quad
	\boldsymbol{u}=
	\left(
	\begin{array}{c}
		u(\boldsymbol{x},t) \\
		v(\boldsymbol{x},t)  \\
		w(\boldsymbol{x},t)
	\end{array}
	\right) \in \mathbb{R}^{3}
\end{equation*}
```

is approximated by:

```math
\boldsymbol{u}(t,\boldsymbol{x})
= \sum_{i=1}^{n} N_i(\boldsymbol{x})\, \boldsymbol{u}_i(t) \quad \boldsymbol{x} \in  \Omega^e
```

with the definition of the element displacement vector

```math
\boldsymbol{u}^e(t) =
\begin{pmatrix}
u_1(t) \\
\vdots \\
u_n(t) \\
v_1(t) \\
\vdots \\
v_n(t) \\
w_1(t) \\
\vdots \\
w_n(t) \\
\end{pmatrix}
\in \mathbb{R}^{3n}
```

and the shape function vector

```math
\boldsymbol{N}(\boldsymbol{x}) =
\begin{pmatrix}
N_1(\boldsymbol{x}) & \cdots & N_n(\boldsymbol{x})
\end{pmatrix}
\in \mathbb{R}^{1 \times n}
```

The element element equations are as follows::

```math
\boldsymbol{M}^e \, \ddot{\boldsymbol{u}}^e +
\boldsymbol{K}^e\boldsymbol{u}^e
=
\boldsymbol{F}_V^e \boldsymbol{b}^e + \boldsymbol{F}_t^e \boldsymbol{t}^e
```

* * *

**Element Mass Matrix:**

```math
\boldsymbol{M}^e
=
	\begin{pmatrix}
        \boldsymbol{M}^s & \boldsymbol{0} & \boldsymbol{0} \\
        \boldsymbol{0} & \boldsymbol{M}^s & \boldsymbol{0} \\
		\boldsymbol{0} & \boldsymbol{0}  & \boldsymbol{M}^s
    \end{pmatrix}
\in \mathbb{R}^{3n \times 3n}
```

with

```math
\boldsymbol{M}^s
=
\int_{\Omega^e}
\rho \, \boldsymbol{N}^T \boldsymbol{N} \, dV
\in \mathbb{R}^{n \times n}
```

* * *

**Element Stiffness Matrix:**

```math
\boldsymbol{K}^e
=
\begin{pmatrix}
(\lambda+2\mu)\boldsymbol{K}_{11}^s
+ \mu(\boldsymbol{K}_{22}^s + \boldsymbol{K}_{33}^s)
&
\lambda \boldsymbol{K}_{12}^s + \mu \boldsymbol{K}_{21}^s
&
\lambda \boldsymbol{K}_{13}^s + \mu \boldsymbol{K}_{31}^s
\\[6pt]
\lambda \boldsymbol{K}_{21}^s + \mu \boldsymbol{K}_{12}^s
&
(\lambda+2\mu)\boldsymbol{K}_{22}^s
+ \mu(\boldsymbol{K}_{11}^s + \boldsymbol{K}_{33}^s)
&
\lambda \boldsymbol{K}_{23}^s + \mu \boldsymbol{K}_{32}^s
\\[6pt]
\lambda \boldsymbol{K}_{31}^s + \mu \boldsymbol{K}_{13}^s
&
\lambda \boldsymbol{K}_{32}^s + \mu \boldsymbol{K}_{23}^s
&
(\lambda+2\mu)\boldsymbol{K}_{33}^s
+ \mu(\boldsymbol{K}_{11}^s + \boldsymbol{K}_{22}^s)
\end{pmatrix}
```

with

```math
\boldsymbol{K}^s_{\alpha \beta}
=
\int_{\Omega^e}
 \, \frac{\partial \boldsymbol{N}}{\partial x_{\alpha}}^T \frac{\partial \boldsymbol{N}}{\partial x_{\beta}} \, dV
\in \mathbb{R}^{n \times n}
```

The symmetry of the matrix is still fulfilled since $`\boldsymbol{K}^s_{\alpha \beta} = (\boldsymbol{K}^{s}_{\beta \alpha})^T`$.

* * *

**Element Volume Load Vector**

The volumetric body forces are approximated by

```math
\boldsymbol{b}(t,\boldsymbol{x})
= \sum_{i=1}^{n} N_i(\boldsymbol{x})\, \boldsymbol{b}_i(t) \quad \boldsymbol{x} \in  \Omega^e
```

with

```math
\boldsymbol{b}^e(t) =
\begin{pmatrix}
b_1^x(t) \\
\vdots \\
b_n^x(t) \\
b_1^y(t) \\
\vdots \\
b_n^y(t) \\
b_1^z(t) \\
\vdots \\
b_n^z(t) \\
\end{pmatrix}
\in \mathbb{R}^{3n}
```

The corresponding volumetric load vector is

```math
\boldsymbol{F}_V^e
=
\begin{pmatrix}
        \boldsymbol{F}^s_V & \boldsymbol{0} & \boldsymbol{0} \\
        \boldsymbol{0} & \boldsymbol{F}_V^s & \boldsymbol{0} \\
		\boldsymbol{0} & \boldsymbol{0}  & \boldsymbol{F}^s_V
\end{pmatrix}
\in \mathbb{R}^{3n \times 3n}
```

With the scalar matrix

```math
\boldsymbol{F}_V^s
=
\int_{\Omega^e}
\boldsymbol{N}^T \boldsymbol{N}  \, dV
\in \mathbb{R}^{n \times n}
```

* * *

**Boundary Load Vector**

The stress vector $\boldsymbol{t}$ has to be adpated to the element geometry:

```math
\boldsymbol{b}^e(t) =
\begin{pmatrix}
t_1^x(t) \\
\vdots \\
t_n^x(t) \\
t_1^y(t) \\
\vdots \\
t_n^y(t) \\
t_1^z(t) \\
\vdots \\
t_n^z(t) \\
\end{pmatrix}
\in \mathbb{R}^{3n}
```

with $`t_i^x= t_x, \ t_i^y= t_y , \ t_i^z= t_z \quad i=1,..,n`$

The boundary interal is divided in three parts :

```math
\boldsymbol{F}_t^e
=
\begin{pmatrix}
        \boldsymbol{F}_t^s \\
        \boldsymbol{F}_t^s \\
		\boldsymbol{F}_t^s
\end{pmatrix}
\in \mathbb{R}^{n \times 3}
```

With

```math
\boldsymbol{F}_t^s
=
\int_{\Gamma_N^e}
\boldsymbol{N}^T dA
\in \mathbb{R}^{n \times 1}
```

* * *

**Time Discretiation:**

Given a second order time discretisation

```math
  \ddot{\boldsymbol{u}}  \approx f_s^{2} \, \left(\boldsymbol{u}_{k} - 2 \, \boldsymbol{u}_{k-1} + \boldsymbol{u}_{k-2} \right)
```

We get the final equation system in implicit form:

```math
\begin{equation*}
	\quad	\left( f_{s}^2\boldsymbol{M}^e+ \boldsymbol{K}^e\right)\boldsymbol{u}_k^e =\boldsymbol{F}_V^e \boldsymbol{b}^e + \boldsymbol{F}_t^e \boldsymbol{t}^e+\boldsymbol{M}^ef_{s}^2 (2 \boldsymbol{u}_{k-1}^e - \boldsymbol{u}_{k-2}^e )
\end{equation*}
```

* * *

**Dirichlet Boundary Conditions**  
To incorporate Dirichlet boundary conditions, the displacement vector is split into free and Dirichlet nodes:

```math
\boldsymbol{u}^e=
\begin{pmatrix}
\boldsymbol{u}_f^e \\
\boldsymbol{u}_d^e \\
\end{pmatrix}
\in \mathbb{R}^{3n}
```

This leads to a system of the following form:

```math
\begin{equation*}
	\quad
	\left( f_{s}^2
	\begin{pmatrix}
        \boldsymbol{M}^e_{ff} & \boldsymbol{M}^e_{fd}\\
        \boldsymbol{M}^e_{df} & \boldsymbol{M}^e_{dd}
    \end{pmatrix}
+
\begin{pmatrix}
        \boldsymbol{K}^e_{ff} & \boldsymbol{K}^e_{fd}\\
        \boldsymbol{K}^e_{df} & \boldsymbol{K}^e_{dd}
\end{pmatrix}
\right)
\begin{pmatrix}
    \boldsymbol{u}_{f,k}^e \\
    \boldsymbol{u}_{d,k}^e \\
\end{pmatrix}
=
\boldsymbol{F}_V^e \boldsymbol{b}^e + \boldsymbol{F}_t^e \boldsymbol{t}^e
+ f_{s}^2
	\begin{pmatrix}
        \boldsymbol{M}^e_{ff} & \boldsymbol{M}^e_{fd}\\
        \boldsymbol{M}^e_{df} & \boldsymbol{M}^e_{dd}
    \end{pmatrix}
\left( 2
\begin{pmatrix}
    \boldsymbol{u}_{f,k-1}^e \\
    \boldsymbol{u}_{d,k-1}^e \\
\end{pmatrix}
-
\begin{pmatrix}
    \boldsymbol{u}_{f,k-2}^e \\
    \boldsymbol{u}_{d,k-2}^e \\
\end{pmatrix}
\right)
\end{equation*}
```

Eliminating the Dirichlet degree of freedoms leads to:

```math
\begin{equation*}
	\quad	\left( f_{s}^2 \boldsymbol{M}^e_{ff}+ \boldsymbol{K}^e_{ff}\right)\boldsymbol{u}_{f,k}^e
	=\boldsymbol{F}_V^e \boldsymbol{b}^e + \boldsymbol{F}_t^e \boldsymbol{t}^e
	+f_{s}^2 \boldsymbol{M}^e_{ff}(2\boldsymbol{u}_{f,k-1}^e-\boldsymbol{u}_{f,k-2}^e)
- \left( f_{s}^2 \boldsymbol{M}^e_{fd}+ \boldsymbol{K}^e_{fd}\right)\boldsymbol{u}_{d,k}^e
+f_{s}^2 \boldsymbol{M}^e_{fd}(2\boldsymbol{u}_{d,k-1}^e -
\boldsymbol{u}_{d,k-2}^e )
\end{equation*}
```
