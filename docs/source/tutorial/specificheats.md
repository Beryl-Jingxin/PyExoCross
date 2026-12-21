# Specific heats

See the {ref}`CLI to API parameter mapping <mapping-partitionfunc>` for the corresponding input-file keywords and Python arguments.

Choose the temperature step and maximum temperature. The output gives molar heat capacity in J mol⁻¹ K⁻¹. [Method and definitions](../specificheats.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`specific_heats_exomol.inp <exomol/specific_heats_exomol.inp>`

```{literalinclude} exomol/specific_heats_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p specific_heats_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`specific_heats_exomol.ipynb <exomol/specific_heats_exomol.ipynb>`

```{notebook-cell} exomol/specific_heats_exomol.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`specific_heats_exoatom.inp <exoatom/specific_heats_exoatom.inp>`

```{literalinclude} exoatom/specific_heats_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p specific_heats_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`specific_heats_exoatom.ipynb <exoatom/specific_heats_exoatom.ipynb>`

```{notebook-cell} exoatom/specific_heats_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`specific_heats_hitran.inp <hitran/specific_heats_hitran.inp>`

```{literalinclude} hitran/specific_heats_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p specific_heats_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`specific_heats_hitran.ipynb <hitran/specific_heats_hitran.ipynb>`

```{notebook-cell} hitran/specific_heats_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`specific_heats_hitemp.inp <hitemp/specific_heats_hitemp.inp>`

```{literalinclude} hitemp/specific_heats_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p specific_heats_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`specific_heats_hitemp.ipynb <hitemp/specific_heats_hitemp.ipynb>`

```{notebook-cell} hitemp/specific_heats_hitemp.ipynb
```
````
