# Getting started

Install PyExoCross and prepare your first calculation.

## Install and check the package

Install the Python package in the environment you will use for the calculation and check which version it imports.

````{container} px-cli
**CLI - Command**

```bash
python -m pip install pyexocross
python -c "import pyexocross as px; print(px.__version__)"
```
````

For command-line calculations, run `run.py` from the source checkout. The [command-line instructions](command.md) cover obtaining the program and passing an input file.

## Prepare a line list

A small first calculation is the partition function of ²⁴MgH using the ExoMol XAB line list. The [database download guide](download.md) describes how to obtain the files. Put them under `Data/Database/ExoMol/MgH/24Mg-1H/XAB/` relative to the directory where you will run the example, or change its input path.

## Run and inspect your first result

Open the [partition-function tutorial](tutorial/partitionfunc.md#exomol). Download its input file for a CLI run or execute the entire Python cell in its notebook. The example uses a 100 K temperature step and stops at 500 K. For XAB the dimensionless partition sum at 300 K is approximately 147.55. Once the paths and units are familiar, try the [stick spectrum](tutorial/stickspectra.md) to work with individual transitions.

```{toctree}
:hidden:
:maxdepth: 1

intro
requirements
```
