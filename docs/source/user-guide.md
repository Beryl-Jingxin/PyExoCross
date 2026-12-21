# User guide

See the [CLI to API parameter mapping](python_api/inp_mapping.md) to translate input-file settings into Python keyword arguments.

Browse the physical quantities, equations and input conventions for each calculation.

## Choose the physical quantity

A line list connects energy levels through radiative transitions. The calculation you choose determines both the input records you need and the meaning of the output.

| Scientific question | Quantity and interpretation |
|---|---|
| How are states populated in thermal equilibrium? | The [partition function](partitionfunc.md) sums statistical weights over levels. [Specific heat](specificheats.md) describes how the molar enthalpy changes with temperature. |
| How rapidly does a state decay or a molecule cool? | [Lifetime](lifetimes.md) is a property of a state. The [cooling function](coolingfunc.md) combines radiative transitions with temperature-dependent populations. |
| Which transitions contribute to a spectrum? | Use [oscillator strengths](oscillatorstrengths.md) for individual transitions or [stick spectra](stickspectra.md) for intensities at the specified conditions. |
| What is the absorption cross section on a grid? | Choose a line profile, grid and broadening conditions in [cross sections](crosssections.md). The [combined calculation](stickspectracrosssection.md) also returns the line table. |

## Interpret a calculation

Check the [input conventions and units](basicinfo.md) before comparing spectra. [Filters](filters.md) change the transitions included in the sum. [Non-LTE models](nonlte.md) change the populations used for absorption or emission. To reproduce a calculation with your own line list, select its database in the [tutorials](tutorials.md).

## Inspect Python results and get help

Use `result = px.cross_sections(..., output='memory')` to work with a `Result` in Python, or use `output='both'` to also write files. The [interactive results guide](python_api/interactive_results.md) shows how to select data by temperature, pressure or product and how to inspect coordinates and units.

Use `px.help('cross_sections')` to look up a function, `help(px.cross_sections)` to read its Python help, or `result.help()` for examples specific to the returned result. See {ref}`Help and discovery <result-help>` for more ways to explore the API.

```{toctree}
:hidden:
:maxdepth: 1

basicinfo
conversion
partitionfunc
specificheats
coolingfunc
lifetimes
oscillatorstrengths
stickspectra
crosssections
stickspectracrosssection
nonlte
filters
CPUGPU
```
