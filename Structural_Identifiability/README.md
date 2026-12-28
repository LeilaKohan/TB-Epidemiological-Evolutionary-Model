# Structural Identifiability Analysis

## A Coupled Epidemiological–Evolutionary Model for Tuberculosis Dynamics

This folder contains the Julia implementation and computational results of the local structural identifiability analysis of the coupled epidemiological–evolutionary tuberculosis model.

## Files

- `TB_Structural_Identifiability.jl`: Julia implementation of the rational reformulation and local structural identifiability analysis.
- `Identifiability_Results.txt`: Reported structural identifiability results for the state variables and model parameters.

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

- Julia
- StructuralIdentifiability.jl

The package documentation is available at:

https://github.com/SciML/StructuralIdentifiability.jl

## Running the Analysis

Install the required Julia package using:

```julia
using Pkg
Pkg.add("StructuralIdentifiability")
```

Run the script from the Structural_Identifiability folder:

```julia
include("TB_Structural_Identifiability.jl")
```

To display the results, use:

```julia
display(loc)
display(loc_pars)
```

## Interpretation of Results

- 1: Locally structurally identifiable or observable.
- 0: Not locally structurally identifiable or observable.

The reported results correspond to the rational reformulation in which the auxiliary-variable initial conditions are treated as unconstrained.

## Associated Manuscript

A Coupled Epidemiological–Evolutionary Model for Tuberculosis Dynamics.
