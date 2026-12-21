# Oscillator strengths

See the {ref}`CLI to API parameter mapping <mapping-oscillatorstrengths>` for the corresponding input-file keywords and Python arguments.

Select f for oscillator strength or gf for the degeneracy-weighted value. [Method and definitions](../oscillatorstrengths.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`oscillator_strengths_exomol.inp <exomol/oscillator_strengths_exomol.inp>`

```{literalinclude} exomol/oscillator_strengths_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p oscillator_strengths_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`oscillator_strengths_exomol.ipynb <exomol/oscillator_strengths_exomol.ipynb>`

```{notebook-cell} exomol/oscillator_strengths_exomol.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`oscillator_strengths_exoatom.inp <exoatom/oscillator_strengths_exoatom.inp>`

```{literalinclude} exoatom/oscillator_strengths_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p oscillator_strengths_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`oscillator_strengths_exoatom.ipynb <exoatom/oscillator_strengths_exoatom.ipynb>`

```{notebook-cell} exoatom/oscillator_strengths_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`oscillator_strengths_hitran.inp <hitran/oscillator_strengths_hitran.inp>`

```{literalinclude} hitran/oscillator_strengths_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p oscillator_strengths_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`oscillator_strengths_hitran.ipynb <hitran/oscillator_strengths_hitran.ipynb>`

```{notebook-cell} hitran/oscillator_strengths_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`oscillator_strengths_hitemp.inp <hitemp/oscillator_strengths_hitemp.inp>`

```{literalinclude} hitemp/oscillator_strengths_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p oscillator_strengths_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`oscillator_strengths_hitemp.ipynb <hitemp/oscillator_strengths_hitemp.ipynb>`

```{notebook-cell} hitemp/oscillator_strengths_hitemp.ipynb
```
````
