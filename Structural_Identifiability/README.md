# Structural Identifiability Analysis

## A Coupled Epidemiological–Evolutionary Model for Tuberculosis Dynamics

This folder contains the Julia implementation and computational results of the local structural identifiability analysis of the coupled epidemiological–evolutionary tuberculosis model.

## Files

- `TB_Structural_Identifiability.jl`: Julia implementation of the rational reformulation and local structural identifiability analysis.
- `Identifiability_Results.txt`: Structural identifiability results for the state variables and model parameters in the unconstrained rational reformulation.
- `TB_Identifiability_Combinations.jl`: Julia implementation of the additional structural identifiability analysis of parameter combinations.
- `TB_Identifiability_Combinations.txt`: Computational results of the additional structural identifiability analysis.

## Model Reformulation

Because the transmission and recovery trade-off functions contain exponential terms, two auxiliary variables are introduced:

$$
z_1(t)=\exp\left(-\frac{u(t)^2}{2\phi^2}\right),
$$

$$
z_2(t)=\exp\left(-\frac{u(t)^2}{2\psi^2}\right).
$$

These auxiliary variables allow the model to be represented as a rational system of ordinary differential equations.

## Measured Outputs

The measured outputs used in the structural identifiability analysis are

$$
y_1(t)=k_1L(t)+k_2I(t),
$$

$$
y_2(t)=\nu_1I(t)+\nu_2T(t),
$$

$$
y_3(t)=u(t).
$$

## Software Requirements

The analyses were performed using:

- Julia version 1.11.2
- StructuralIdentifiability.jl version 0.5.18

The package documentation is available at:

https://github.com/SciML/StructuralIdentifiability.jl

## Running the Original Analysis

Install the required Julia package using:

```julia
using Pkg
Pkg.add("StructuralIdentifiability")
```

Run the script from the `Structural_Identifiability` folder:

```julia
include("TB_Structural_Identifiability.jl")
```

To display the results, use:

```julia
display(loc)
display(loc_pars)
```

## Interpretation of the Original Results

- 1: Locally structurally identifiable or observable.
- 0: Not locally structurally identifiable or observable.

The reported results correspond to the rational reformulation in which the auxiliary-variable initial conditions are treated as unconstrained.

All six original state variables are locally observable, whereas the two auxiliary variables are not locally observable. Thirteen of the fifteen model parameters are locally structurally identifiable. The parameters beta0 and gamma0 are not locally structurally identifiable in this unconstrained rational reformulation.

## Additional Structural Identifiability Analysis

An additional analysis was performed to investigate the effect of unconstrained auxiliary initial conditions on the structural identifiability of beta0 and gamma0.

The following parameter combinations and parameters were examined:

$$
\beta_0z_1(t), \qquad
\gamma_0z_2(t), \qquad
\phi, \qquad \psi.
$$

All four quantities were found to be locally structurally identifiable.

In the original model, the auxiliary initial conditions satisfy

$$
z_1(0)=\exp\left(-\frac{u(0)^2}{2\phi^2}\right),
$$

$$
z_2(0)=\exp\left(-\frac{u(0)^2}{2\psi^2}\right).
$$

Using the original exponential definitions of the auxiliary variables, the parameters can be recovered as

$$
\beta_0=
[\beta_0z_1(t)]
\exp\left(\frac{u(t)^2}{2\phi^2}\right),
$$

$$
\gamma_0=
[\gamma_0z_2(t)]
\exp\left(\frac{u(t)^2}{2\psi^2}\right).
$$

Since the products, the parameters phi and psi, and the state variable u(t) are locally identifiable or observable, these recovery formulas establish the generic local structural identifiability of beta0 and gamma0 in the original model when the exponential constraints are enforced.

Thus, the non-identifiability of beta0 and gamma0 in the unconstrained rational reformulation does not imply their non-identifiability in the original model.

This conclusion is obtained from the computational analysis of the parameter combinations and the mathematical recovery formulas, rather than from a direct computational analysis with constrained auxiliary initial conditions.

## Running the Additional Analysis

To reproduce the additional structural identifiability analysis, run:

```julia
include("TB_Identifiability_Combinations.jl")
```

To display the results, use:

```julia
display(loc_comb)
```

Both Julia scripts must be located in the same directory.

## Associated Manuscript

A Coupled Epidemiological–Evolutionary Model for Tuberculosis Dynamics.
