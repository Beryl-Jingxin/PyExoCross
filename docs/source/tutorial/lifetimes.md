# Lifetimes

See the {ref}`CLI to API parameter mapping <mapping-lifetimes>` for the corresponding input-file keywords and Python arguments.

Choose whether to compress the states file. Each lifetime is associated with a state ID. [Method and definitions](../lifetimes.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

The lifetime table reports one value per state. An infinite lifetime corresponds to zero summed spontaneous decay rate in the supplied transitions; it describes the input line list and the processes included in the calculation.

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`lifetimes_exomol.inp <exomol/lifetimes_exomol.inp>`

```{literalinclude} exomol/lifetimes_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p lifetimes_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`lifetimes_exomol.ipynb <exomol/lifetimes_exomol.ipynb>`

```{notebook-cell} exomol/lifetimes_exomol.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`lifetimes_exoatom.inp <exoatom/lifetimes_exoatom.inp>`

```{literalinclude} exoatom/lifetimes_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p lifetimes_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`lifetimes_exoatom.ipynb <exoatom/lifetimes_exoatom.ipynb>`

```{notebook-cell} exoatom/lifetimes_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`lifetimes_hitran.inp <hitran/lifetimes_hitran.inp>`

```{literalinclude} hitran/lifetimes_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p lifetimes_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`lifetimes_hitran.ipynb <hitran/lifetimes_hitran.ipynb>`

```{notebook-cell} hitran/lifetimes_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`lifetimes_hitemp.inp <hitemp/lifetimes_hitemp.inp>`

```{literalinclude} hitemp/lifetimes_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p lifetimes_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`lifetimes_hitemp.ipynb <hitemp/lifetimes_hitemp.ipynb>`

```{notebook-cell} hitemp/lifetimes_hitemp.ipynb
```
````
