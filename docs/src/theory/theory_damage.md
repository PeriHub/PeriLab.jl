# Damage Models Theory

## Critical stretch
The critical stretch model is widely used in literature [BobaruF2016](@cite), [MadenciE2014](@cite). It defines the critical length change, or stretch $s$ as a criterion for a damage.

$$s_{crit}\leq s \frac{| \underline{\mathbf{Y}} |}{| \underline{\mathbf{X}} |}$$

The advantage of this criterion is, that the implementation is rather simple. Also the result is purely geometrical and therefore not influenced by the origin of the bond, because it is neighborhood independent. However, for complex load cases it is to simple and won't work well.

Some literature describes the possibility to compute the critical stretch based on the energy release rate.

$$s_{crit} = \sqrt{\frac{G_{0C}}{[3G+(\frac{3}{4})^4(K-\frac{5G}{3})]\delta}}$$

## Critical energy

The critical energy model introduced by [FosterJT2011](@cite) is valid for state-based peridynamic analysis.
The bond energy is defined as:

$$w_{bond} = \int_{\boldsymbol{\eta}_{final}} (\mathbf{\underline{T}}[x,t]\langle x'-x\rangle - \mathbf{\underline{T}}[x',t]\langle x-x'\rangle)d\boldsymbol{\eta}$$

with the relative displacement vector as:

$$\boldsymbol{\eta}=\mathbf{\underline{u}}[x',t]-\mathbf{\underline{u}}[x,t]$$

i.e. the deformed minus the undeformed bond, $\boldsymbol{\eta}=\mathbf{Y}-\mathbf{X}$. Under a rigid rotation $\mathbf{R}$ of a loaded neighborhood, $\boldsymbol{\eta}=(\mathbf{R}-\mathbf{I})\mathbf{X}\neq\mathbf{0}$ while the bond forces rotate with it, so the rotation adds bond energy. With `Bond Deformation: no rotation`, the rotation of the polar decomposition $\mathbf{F}=\mathbf{R}\mathbf{U}$ of the node's deformation gradient is removed:

$$\boldsymbol{\eta}=\mathbf{Y}-\mathbf{R}\mathbf{X}$$

If the bond energy is greater than or equal to the critical energy value, then the bond is considered to be broken:

$$w_{crit} \leq w_{bond}$$

By default the integral is approximated by its value for proportional loading, half the product of the current force and relative displacement. `Bond Energy: path` integrates it over the time steps with the trapezoidal rule, see [Bond Energy](../man/models/damage.md#Bond-Energy).

[FosterJT2011](@cite) give the critical energy of a bond pair as $4G_{0C}/(\pi\delta^4)$. PeriLab compares the energy of a half bond (the share of one node), $w_{bond}/2$, with half of this value:

$$w_{crit} = \frac{2G_{0C}}{\pi\delta^4} \quad \text{(3D)}, \qquad w_{crit} = \frac{3G_{0C}}{4\delta^3 t} \quad \text{(2D, thickness } t \text{)}$$

!!! info "Direction"
    Because the bond energy potential can be different in $ij$ compared to $ji$, the stiffness matrix can become unsymmetric. This is a difference to the critical stretch model. However, the critical stretch varies this might occur as well.
