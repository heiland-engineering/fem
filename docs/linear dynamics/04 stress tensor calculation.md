The stresses are calculated in the following way:

```math
\begin{align*}
\quad    \sigma_{xx} & = (\lambda + 2 \mu) \, u_{x,x}  +   \lambda  u_{y,y}+ \lambda  \, u_{z,z} \\
\quad    \sigma_{yy} & = (\lambda + 2 \mu) \, u_{y,y}  +   \lambda  u_{x,x}+ \lambda  \, u_{z,z} \\
\quad    \sigma_{zz} & = (\lambda + 2 \mu) \, u_{z,z}  +   \lambda  u_{x,x}+ \lambda  \, u_{y,y} \\
\quad    \sigma_{xy} & =  \mu \, u^{x,y} +  \mu \, u^{y,x}   \\
\quad    \sigma_{xz} & =  \mu \, u^{x,z} +  \mu \, u^{z,x}   \\
\quad    \sigma_{yz} & =  \mu \, u^{y,z} +  \mu \, u^{z,y}   \\
\end{align*}
```

With the element based partial derivations

```math
\frac{\partial \boldsymbol{u}(t,\boldsymbol{x})}{\partial x}
= \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x})}{\partial x}\, \boldsymbol{u}_i(t) \quad \boldsymbol{x} \in  \Omega^e
```

```math
\frac{\partial \boldsymbol{u}(t,\boldsymbol{y})}{\partial y}
= \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x})}{\partial y}\, \boldsymbol{u}_i(t) \quad \boldsymbol{x} \in  \Omega^e
```

```math
\frac{\partial \boldsymbol{u}(t,\boldsymbol{x})}{\partial z}
= \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x})}{\partial z}\, \boldsymbol{u}_i(t) \quad \boldsymbol{x} \in  \Omega^e
```

For each element node $j$ for come to thefinal system of equations. The Weight factor $`\omega_{j}`$ takes contributions of one node to many elements into acount. 

```math
\begin{align*}
\quad    \sigma_{j,xx} & = \frac{\lambda + 2 \mu}{\omega_j} \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial x}\, u_i   +   \frac{\lambda}{\omega_j}   \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial y}\, v_i  + \frac{\lambda}{\omega_j}    \, \sum_{i=1}^{n}  \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial z}\, w_i  \\
\quad    \sigma_{j,xy} & = \frac{\mu}{\omega_j} \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial y}\, u_i   +   \frac{\mu}{\omega_j}   \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial x}\, v_i   \\
\quad    \sigma_{j,xz} & = \frac{\mu}{\omega_j} \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial z}\, u_i   +   \frac{\mu}{\omega_j}   \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial x}\, w_i   \\
\quad    \sigma_{j,yy} & =    \frac{\lambda}{\omega_j}   \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial x}\, u_i  + \frac{\lambda + 2 \mu}{\omega_j} \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial y}\, v_i   +\frac{\lambda}{\omega_j}    \, \sum_{i=1}^{n}  \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial z}\, w_i  \\
\quad    \sigma_{j,yz} & = \frac{\mu}{\omega_j} \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial z}\, v_i   +   \frac{\mu}{\omega_j}   \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial y}\, w_i   \\
\quad    \sigma_{j,zz} & =    \frac{\lambda}{\omega_j}   \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial x}\, u_i  + \frac{\lambda}{\omega_j}    \, \sum_{i=1}^{n}  \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial y}\, v_i + \frac{\lambda + 2 \mu}{\omega_j} \sum_{i=1}^{n} \frac{\partial N_i(\boldsymbol{x_{j}})}{\partial z}\, w_i    \\
\end{align*}
```
