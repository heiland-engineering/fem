### Weak Form and Finite Element Formulation

* * *

### 1\. Multiply the strong form by a vector test function $w^{\alpha}$

```math
\rho  \, \ddot{u}^{\alpha} \, w^{\alpha} - \sigma^{\alpha \beta,\beta} \, w^{\alpha} = \rho \,b^{\alpha} \,w^{\alpha}
```

* * *

### 2\. Integrate over the domain $\Omega$

```math
\int_{\Omega} \rho \, \ddot{u}^{\alpha} \, w^{\alpha} \, dV
- \int_{\Omega} \sigma^{\alpha \beta,\beta}  \, w^{\alpha} \, dV
=
\int_{\Omega} \rho \,b^{\alpha}  \, w^{\alpha} \, dV
```

* * *

### 3\. Shift the derivative to the test function

Using integration by parts:

```math
\sigma^{\alpha \beta,\beta}  \, w^{\alpha} = (\sigma^{\alpha \beta}  w^{\alpha})^{,\beta} - \sigma^{\alpha \beta}  \, w^{\alpha,\beta}
```

This leads to

```math
\int_{\Omega} \rho \, \ddot{u}^{\alpha} \, w^{\alpha} \, dV
+ \int_{\Omega} \sigma^{\alpha \beta}  \, w^{\alpha,\beta} \, dV
=
\int_{\Omega} \rho \,b^{\alpha}  \, w^{\alpha} \, dV
+ \int_{\Gamma_N} \sigma^{\alpha \beta} \, n^{\beta}  \, w^{\alpha} \, dA
```

* * *

### 4\. Integrate Neumann Boundary Conditions

```math
\int_{\Omega} \rho \, \ddot{u}^{\alpha} \, w^{\alpha} \, dV
+ \int_{\Omega} \sigma^{\alpha \beta}  \, w^{\alpha,\beta} \, dV
=
\int_{\Omega} \rho \,b^{\alpha}  \, w^{\alpha} \, dV
+ \int_{\Gamma_N} t^{\alpha}  \, w^{\alpha} \, dA
```

* * *

### 5\. Incorporating elasticity tensor

```math
\sigma^{\alpha \beta} = C^{\alpha \beta \gamma \eta} \, \varepsilon^{\gamma \eta} = \frac{1}{2} C^{\alpha \beta \gamma \eta} \left( u^{\gamma,\eta} + u^{\eta,\gamma}\right)
```

```math
\int_{\Omega} \rho \, \ddot{u}^{\alpha} \, w^{\alpha} \, dV
+ \int_{\Omega} \frac{1}{2} C^{\alpha \beta \gamma \eta} \left( u^{\gamma,\eta} + u^{\eta,\gamma}\right)  \, w^{\alpha,\beta} \, dV
=
\int_{\Omega} \rho \,b^{\alpha}  \, w^{\alpha} \, dV
+ \int_{\Gamma_N} t^{\alpha}  \, w^{\alpha} \, dA
```

* * *

### 5\. Discretize the solution

Decompose $u(\boldsymbol{x},t)$ as

```math
u^{\alpha}(\boldsymbol{x},t) = u^{\alpha}_j(t) \, \phi_j(\boldsymbol{x}), \quad j = 1,\dots,N
```

This gives

```math
\int_{\Omega}  \rho \, \ddot{u}^{\alpha}_{j} \phi_j \, w^{\alpha} \, dV
+ \int_{\Omega}  \frac{1}{2} C^{\alpha \beta \gamma \eta} \left( u_{j}^{\gamma}\phi_j^{,\eta} +  u_{j}^{\eta}\phi_j^{,\gamma} \right)   \, w^{\alpha,\beta} \, dV
=
\int_{\Omega} \rho \,b^{\alpha}  \, w^{\alpha} \, dV
+ \int_{\Gamma_N} t^{\alpha}  \, w^{\alpha} \, dA
```

With the following formulas

* * *

### 6\. Choose $`w^{\alpha} = \phi_i`$

```math
\int_{\Omega}  \rho \, \ddot{u}^{\alpha}_{j} \phi_j \, \phi_i \, dV
+ \int_{\Omega}
 \frac{1}{2} C^{\alpha \beta \gamma \eta} \left( u_{j}^{\gamma}\phi_j^{,\eta}  \phi_i^{,\beta}+  u_{j}^{\eta}\phi_j^{,\gamma}  \phi_i^{,\beta} \right)
\   \, dV
=
\int_{\Omega} \rho \,b^{\alpha}  \, \phi_i \, dV
+ \int_{\Gamma_N} t^{\alpha}  \, \phi_i \, dA
```

---
### 5\. Incorporate material law
The stiffnes part is divided as follows:

```math
 \int_{\Omega}
 \frac{1}{2} C^{\alpha \beta \gamma \eta} \left( u_{j}^{\gamma} \phi_j^{,\eta}  \phi_i^{,\beta}+  u_{j}^{\eta} \phi_j^{,\gamma}  \phi_i^{,\beta} \right) \, dV
 =
  \frac{1}{2}   u_{j}^{\gamma}  \int_{\Omega}  C^{\alpha \beta \gamma \eta} \phi_j^{,\eta}  \phi_i^{,\beta}dV +
  \frac{1}{2}   u_{j}^{\eta}  \int_{\Omega}  C^{\alpha \beta \gamma \eta} \phi_j^{,\gamma}  \phi_i^{,\beta}  dV
```

For the second of the right-hand-side equation we are switching indices $\gamma \leftrightarrow \eta$ and therefore ot follows:

```math
 =
  \frac{1}{2}   u_{j}^{\gamma}  \int_{\Omega}  \left(C^{\alpha \beta \gamma \eta}+ C^{\alpha \beta \eta \gamma} \right) \phi_j^{,\eta}  \phi_i^{,\beta}dV
```

The elastic tensor satisfies the symmetry $C^{\alpha \beta \gamma \eta}= C^{\alpha \beta \eta \gamma}$ and so we get:

```math
 =
  u_{j}^{\gamma}  \int_{\Omega}  C^{\alpha \beta \gamma \eta} \phi_j^{,\eta}  \phi_i^{,\beta}dV
```

With  the material law:

```math
C^{\alpha \beta \gamma \eta}
=
\lambda \, \delta^{\alpha \beta} \delta^{\gamma \eta}
+
\mu \left(
\delta^{\alpha \gamma} \delta^{\beta \eta}
+
\delta^{\alpha \eta} \delta^{\beta \gamma}
\right)
```

we get 

```math
 =
  u_{j}^{\gamma}  \int_{\Omega}  C^{\alpha \beta \gamma \eta} \phi_j^{,\eta}  \phi_i^{,\beta}dV
```

```math
 =
  u_{j}^{\gamma}  \int_{\Omega}  \left(
  \lambda  \, \phi_i^{,\alpha} \phi_{j}^{,\gamma} + \mu  \, \delta ^{\alpha \gamma}  \, \phi_i^{,\eta} \phi_{j}^{,\eta} + \mu  \, \phi_i^{,\gamma} \phi_{j}^{,\alpha}
  \right)dV
```

* * *

### 7\. Final System

```math
\ddot{u}^{\alpha}_{j} \int_{\Omega}  \rho \,  \phi_j \, \phi_i \, dV
+
  u_{j}^{\gamma}  \int_{\Omega}  \left(
  \lambda  \, \phi_i^{,\alpha} \phi_{j}^{,\gamma} + \mu  \, \delta ^{\alpha \gamma}  \, \phi_i^{,\eta} \phi_{j}^{,\eta} + \mu  \, \phi_i^{,\gamma} \phi_{j}^{,\alpha}
  \right)dV
=
\int_{\Omega} \rho \,b^{\alpha}  \, \phi_i \, dV
+ \int_{\Gamma_N} t^{\alpha}  \, \phi_i \, dA
```
