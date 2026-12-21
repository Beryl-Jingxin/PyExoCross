# Cooling functions

See the {ref}`CLI to API parameter mapping <mapping-partitionfunc>` for the corresponding input-file keywords and Python arguments.

Choose the temperature grid. The output gives radiated power per molecule and steradian. [Method and definitions](../coolingfunc.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`cooling_functions_exomol.inp <exomol/cooling_functions_exomol.inp>`

```{literalinclude} exomol/cooling_functions_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cooling_functions_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cooling_functions_exomol.ipynb <exomol/cooling_functions_exomol.ipynb>`

```{notebook-cell} exomol/cooling_functions_exomol.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`cooling_functions_exoatom.inp <exoatom/cooling_functions_exoatom.inp>`

```{literalinclude} exoatom/cooling_functions_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cooling_functions_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cooling_functions_exoatom.ipynb <exoatom/cooling_functions_exoatom.ipynb>`

```{notebook-cell} exoatom/cooling_functions_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`cooling_functions_hitran.inp <hitran/cooling_functions_hitran.inp>`

```{literalinclude} hitran/cooling_functions_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cooling_functions_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cooling_functions_hitran.ipynb <hitran/cooling_functions_hitran.ipynb>`

```{notebook-cell} hitran/cooling_functions_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`cooling_functions_hitemp.inp <hitemp/cooling_functions_hitemp.inp>`

```{literalinclude} hitemp/cooling_functions_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cooling_functions_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cooling_functions_hitemp.ipynb <hitemp/cooling_functions_hitemp.ipynb>`

```{notebook-cell} hitemp/cooling_functions_hitemp.ipynb
```
````
