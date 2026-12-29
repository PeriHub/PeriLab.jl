# Additive Models

!!! info "Licensed models"
    The additive models are licensed modules, loaded only with a configured license. Their keys are therefore not part of the generated [input reference](../../generated/input_models.md).

## Simple

To realize an additive model all bonds from a point are disconnected from it's neighbors by setting all $\underline{\omega}\langle\boldsymbol{\xi}\rangle = 0$. Within the mesh input an activation time is specified $t_{activate}$. If this time is reached during the simulation process the point is activated.

$\underline{\omega}\langle\boldsymbol{\xi}\rangle \in \mathcal{H}_{\textbf{x}} =    \left\{\begin{array}{l}
0 \qquad\text{for }t<t_{activate}\\
1  \qquad\text{for }t \geq t_{activate}\\
\end{array}\right.$

Depended on the process modeled, additional information can be passed to the point or the bonds connected with him.
For this simple printing process a printing temperature is added utilized the heat source $S_i$. In the presented model, the bonding is ideal an no phase or chemical changes occur. However, in principal such models are applicable. Also it must be noted, that due to mechanical or thermo-mechanical loading bonds can be damaged, if a damage model is applied. In that case it won't be activated again.

Within this process the $t_{activate}$ can be user defined. However, to reproduce real processes an interface with the G-code is needed. This interface provides the information when the tool arrives at a specific point and defines the activation time as shown in the figure (taken from [WillbergC2024b](@cite)).


![Virtual printing process](../../assets/gcode_concept.png)

Results to rotate and play in the browser: [printed 3DBenchy](https://perilab-results.nimbus-extern.dlr.de/models/Benchy), [tensile bar, printed and then pulled until it breaks](https://perilab-results.nimbus-extern.dlr.de/models/PrintPull).

How to create the mesh from G-code, KUKA or Sinumerik programs is described in [Toolpath Programs](@ref).
