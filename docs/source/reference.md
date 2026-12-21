# Reference

Look up command-line syntax or a Python function and its parameters.

## Find a setting in either interface

The command line reads keyword rows from an input file. Python accepts named arguments and can return results in memory. Use the [keyword mapping](python_api/inp_mapping.md) when translating an existing input file into Python.

| What you need | Where to look |
|---|---|
| Launch the program with an input file | [Command-line syntax](command.md) |
| Find a calculation by its Python name | [Python API function index](python_api/index.md) |
| Check a parameter, unit or default | [Parameter reference](python_api/parameters.md) |
| Select one temperature, pressure or product from a result | [Interactive results](python_api/interactive_results.md) |

For example, the CLI partition-function settings `Ntemp` and `Tmax` correspond to the Python arguments `ntemp` and `tmax`. The [worked example](tutorial/partitionfunc.md) shows them in both interfaces alongside the resulting temperature grid.

```{toctree}
:hidden:
:maxdepth: 1

command
python_api/index
```
