
# Verification

## Matrix based solver Strategies
The following strategies are provided in [WillbergC2026](@cite).
### Strategy 1: Verlet — Pointwise Summation
Full-domain Velocity-Verlet integration with pointwise bond-force summation throughout. Reference solution.

**Strategy 2: Static + Pointwise Verlet**

Linear static solver assembles **K once** and solves `Ku = F_ext` incrementally during load introduction. At each increment, bond damage indicators are checked; the load factor λ* at first failure is determined by linearity and scaled by S < 1. The static solution initialises the Verlet phase (`u₀ = λ* u_static`). Dynamic phase uses pointwise summation — no Matrix Update needed on bond breakage.

**Strategy 3: Guyan-Condensed Verlet**

Guyan condensation applied from the start. Domain partitioned into condensed nodes, matrix retained nodes Ω_c, and PD nodes Ω_p. Condensed dynamic system integrated with Velocity-Verlet throughout.

**Strategy 4: Static + Guyan-Condensed Verlet**

Combines Strategy 2 (static load introduction) with Strategy 3 (condensed dynamic phase). After the static phase, condensed DOFs are eliminated and the condensed system is integrated with Velocity-Verlet. Efficient load introduction + reduced active DOFs during crack propagation.

### Solutions

The crack path is given here and practically identical.
![w:600](../assets/fracture_variants.png)

The force displacement curve is given here. It shows that all variants are in good agreement.

![w:600](../assets/force–displacement_curves_for_the_DCB_simulation.png)


## Kalthoff-Winkler Experiment
The classical Kalthoff-Winkler experiment was applied. The data is provided by [LiuY2024](@cite).
The displacement, initiation and fracture angle are in good agreement with the experiment.

| Material properties               | Symbol      | Unit  | Value |
|-----------------------------------|-------------|-------|-------|
| Young's modulus                   | $E$         | GPa   | 190   |
| Poisson's ratio                   | $\nu$       | –     | 0.3   |
| Density                           | $\rho$      | g/cm³ | 8     |
| Critical energy release rate      | $G_c$       | N/mm  | 22.2  |


![w:600](../assets/Kalthoff-Winkler_displacements.png)

![w:600](../assets/Kalthoff-Winkler_damage.png)

A Kalthoff-Winkler simulation to rotate and play in the browser:

[![Kalthoff-Winkler experiment](../assets/examples/Kalthoff-Winkler.webp)](https://perilab-results.nimbus-extern.dlr.de/models/KalthoffWinkler)
