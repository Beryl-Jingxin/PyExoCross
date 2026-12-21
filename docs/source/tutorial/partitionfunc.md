# Partition functions

See the {ref}`CLI to API parameter mapping <mapping-partitionfunc>` for the corresponding input-file keywords and Python arguments.

Set the temperature step in kelvin and the maximum temperature. The result gives one partition sum per temperature. [Method and definitions](../partitionfunc.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

A 100 K step with a 500 K upper limit produces results at 100, 200, 300, 400 and 500 K. If the upper limit is not a multiple of the step, the last temperature is the largest grid point below that limit.

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`partition_functions_exomol.inp <exomol/partition_functions_exomol.inp>`

```{literalinclude} exomol/partition_functions_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p partition_functions_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`partition_functions_exomol.ipynb <exomol/partition_functions_exomol.ipynb>`

```{notebook-cell} exomol/partition_functions_exomol.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`partition_functions_exoatom.inp <exoatom/partition_functions_exoatom.inp>`

```{literalinclude} exoatom/partition_functions_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p partition_functions_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`partition_functions_exoatom.ipynb <exoatom/partition_functions_exoatom.ipynb>`

```{notebook-cell} exoatom/partition_functions_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`partition_functions_hitran.inp <hitran/partition_functions_hitran.inp>`

```{literalinclude} hitran/partition_functions_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p partition_functions_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`partition_functions_hitran.ipynb <hitran/partition_functions_hitran.ipynb>`

```{notebook-cell} hitran/partition_functions_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`partition_functions_hitemp.inp <hitemp/partition_functions_hitemp.inp>`

```{literalinclude} hitemp/partition_functions_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p partition_functions_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`partition_functions_hitemp.ipynb <hitemp/partition_functions_hitemp.ipynb>`

```{notebook-cell} hitemp/partition_functions_hitemp.ipynb
```
````
