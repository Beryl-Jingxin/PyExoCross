# Tutorials

Use the [CLI to API parameter mapping](python_api/inp_mapping.md) to look up equivalent input-file keywords and Python arguments.

[Run your first Python calculation](python_api/quickstart.md) or [run a configuration file from the command line](command.md). For CLI examples, adapt the paths in the input file to your local data directory.

## Choose a calculation

Choose a task, then a database. Each combination has a complete input file and a standalone notebook. The CLI writes files under `output/`; the Python examples show the result directly. HITRAN and HITEMP example outputs use ¹⁴N¹⁶O records up to 150 cm⁻¹ from the respective databases. Quantities that sum over states or transitions depend on this input coverage. The ExoMolHR examples use the NO XABC CSV line list.

```{tip}
Use the same database release and isotopologue when comparing results. Set the paths in the input file or notebook to your local directories.
```

| Tutorial · CLI and notebook                                                     | Output                                        |
| -------------------------------------------------------------------------------- | --------------------------------------------- |
| [Line list conversion](tutorial/conversion.md)                                   | ExoMol or HITRAN format line list            |
| [Partition functions](tutorial/partitionfunc.md)                                  | Partition sum at each temperature             |
| [Specific heats](tutorial/specificheats.md)                                       | Specific heat at each temperature           |
| [Cooling functions](tutorial/coolingfunc.md)                                      | Cooling function at each temperature         |
| [Radiative lifetimes](tutorial/lifetimes.md)                                      | Lifetime for each state                       |
| [Oscillator strengths](tutorial/oscillatorstrengths.md)                           | Oscillator strength for each transition       |
| [Stick spectra](tutorial/stickspectra.md)                                         | Absorption and emission line strength        |
| [Cross sections](tutorial/crosssections.md)                                       | Absorption and emission cross section         |
| [Combined stick spectra and cross sections](tutorial/stickspectracrosssection.md) | Intensity and cross section                  |
| [Non-LTE populations](tutorial/nonlte.md)                                         | Two-temperature intensity and cross section |

## Choose a data source

| Data source                                         | Example to start with                                                                                                                                                        |
| --------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [ExoMol](python_api/examples.md#exomol-examples)     | Select an MgH isotopologue and work with its states and transitions.                                                                                                         |
| [ExoMolHR](python_api/examples.md#exomolhr-examples) | Request MgH lines over a selected wavenumber range at a specified temperature.                                                                                               |
| [ExoAtom](python_api/examples.md#exoatom-examples)   | Select an atom or ion and a data source, such as He from NIST.                                                                                                               |
| [HITRAN and HITEMP](basicinfo.md)                    | Start with the [HITRAN NO example](python_api/examples.md#hitran-examples). For a local HITEMP line list, select HITEMP and supply the matching file and species identifiers. |

See the [download examples](download.md) for database-specific requests. Use {ref}`the Python loading example <reuse-line-data>` to reuse data across calculations.

ExoMolHR supports format conversion and spectra, including the combined line and cross-section calculation. For partition functions, heat capacities, cooling functions, lifetimes and oscillator strengths, choose ExoMol, ExoAtom, HITRAN or HITEMP.

## Load data or run an existing input

[Load reusable data](tutorial/load.md) when several calculations use the same line list. [Run an input file](tutorial/run.md) when moving a CLI workflow into a Python script.

```{toctree}
:hidden:
:maxdepth: 1

python_api/quickstart
download
examples
python_api/examples
tutorial/load
tutorial/run
tutorial/conversion
tutorial/partitionfunc
tutorial/specificheats
tutorial/coolingfunc
tutorial/lifetimes
tutorial/oscillatorstrengths
tutorial/stickspectra
tutorial/crosssections
tutorial/stickspectracrosssection
tutorial/nonlte
```
