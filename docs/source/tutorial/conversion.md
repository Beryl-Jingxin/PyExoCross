# Conversion

See the {ref}`CLI to API parameter mapping <mapping-conversion>` for the corresponding input-file keywords and Python arguments.

Set the target format and the wavenumber range. The conversion writes a HITRAN-format file. [Method and definitions](../conversion.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`conversion_exomol.inp <exomol/conversion_exomol.inp>`

```{literalinclude} exomol/conversion_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p conversion_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`conversion_exomol.ipynb <exomol/conversion_exomol.ipynb>`

```{notebook-cell} exomol/conversion_exomol.ipynb
```
````

## ExoMolHR

Place one NO CSV line list and its matching partition function in `Data/Database/ExoMolHR/NO/14N-16O/`.

````{container} px-cli
**CLI - .inp**

{download}`conversion_exomolhr.inp <exomolhr/conversion_exomolhr.inp>`

```{literalinclude} exomolhr/conversion_exomolhr.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p conversion_exomolhr.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`conversion_exomolhr.ipynb <exomolhr/conversion_exomolhr.ipynb>`

```{notebook-cell} exomolhr/conversion_exomolhr.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`conversion_exoatom.inp <exoatom/conversion_exoatom.inp>`

```{literalinclude} exoatom/conversion_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p conversion_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`conversion_exoatom.ipynb <exoatom/conversion_exoatom.ipynb>`

```{notebook-cell} exoatom/conversion_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`conversion_hitran.inp <hitran/conversion_hitran.inp>`

```{literalinclude} hitran/conversion_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p conversion_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`conversion_hitran.ipynb <hitran/conversion_hitran.ipynb>`

```{notebook-cell} hitran/conversion_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`conversion_hitemp.inp <hitemp/conversion_hitemp.inp>`

```{literalinclude} hitemp/conversion_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p conversion_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`conversion_hitemp.ipynb <hitemp/conversion_hitemp.ipynb>`

```{notebook-cell} hitemp/conversion_hitemp.ipynb
```
````
