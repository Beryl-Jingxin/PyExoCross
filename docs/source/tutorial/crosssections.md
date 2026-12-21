# Cross sections

See the {ref}`CLI to API parameter mapping <mapping-crosssections>` for the corresponding input-file keywords and Python arguments.

Choose a temperature, pressure, profile and grid spacing. Select the corresponding temperature and pressure from the result. [Method and definitions](../crosssections.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

The ExoMol example samples 0–100 cm⁻¹ at 0.1 cm⁻¹ intervals. Grid spacing controls where the cross section is tabulated. The Gaussian profile and its width control how individual lines are broadened.

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`cross_sections_exomol.inp <exomol/cross_sections_exomol.inp>`

```{literalinclude} exomol/cross_sections_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cross_sections_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cross_sections_exomol.ipynb <exomol/cross_sections_exomol.ipynb>`

```{notebook-cell} exomol/cross_sections_exomol.ipynb
```
````

## ExoMolHR

Place one NO CSV line list and its matching partition function in `Data/Database/ExoMolHR/NO/14N-16O/`.

````{container} px-cli
**CLI - .inp**

{download}`cross_sections_exomolhr.inp <exomolhr/cross_sections_exomolhr.inp>`

```{literalinclude} exomolhr/cross_sections_exomolhr.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cross_sections_exomolhr.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cross_sections_exomolhr.ipynb <exomolhr/cross_sections_exomolhr.ipynb>`

```{notebook-cell} exomolhr/cross_sections_exomolhr.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`cross_sections_exoatom.inp <exoatom/cross_sections_exoatom.inp>`

```{literalinclude} exoatom/cross_sections_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cross_sections_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cross_sections_exoatom.ipynb <exoatom/cross_sections_exoatom.ipynb>`

```{notebook-cell} exoatom/cross_sections_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`cross_sections_hitran.inp <hitran/cross_sections_hitran.inp>`

```{literalinclude} hitran/cross_sections_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cross_sections_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cross_sections_hitran.ipynb <hitran/cross_sections_hitran.ipynb>`

```{notebook-cell} hitran/cross_sections_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`cross_sections_hitemp.inp <hitemp/cross_sections_hitemp.inp>`

```{literalinclude} hitemp/cross_sections_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p cross_sections_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`cross_sections_hitemp.ipynb <hitemp/cross_sections_hitemp.ipynb>`

```{notebook-cell} hitemp/cross_sections_hitemp.ipynb
```
````
