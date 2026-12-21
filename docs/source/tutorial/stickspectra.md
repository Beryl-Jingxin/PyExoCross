# Stick spectra

See the {ref}`CLI to API parameter mapping <mapping-stickspectra>` for the corresponding input-file keywords and Python arguments.

Set the temperature, spectral window and absorption or emission mode. Each row represents one transition. [Method and definitions](../stickspectra.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`stick_spectra_exomol.inp <exomol/stick_spectra_exomol.inp>`

```{literalinclude} exomol/stick_spectra_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p stick_spectra_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`stick_spectra_exomol.ipynb <exomol/stick_spectra_exomol.ipynb>`

```{notebook-cell} exomol/stick_spectra_exomol.ipynb
```
````

## ExoMolHR

Place one NO CSV line list and its matching partition function in `Data/Database/ExoMolHR/NO/14N-16O/`.

````{container} px-cli
**CLI - .inp**

{download}`stick_spectra_exomolhr.inp <exomolhr/stick_spectra_exomolhr.inp>`

```{literalinclude} exomolhr/stick_spectra_exomolhr.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p stick_spectra_exomolhr.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`stick_spectra_exomolhr.ipynb <exomolhr/stick_spectra_exomolhr.ipynb>`

```{notebook-cell} exomolhr/stick_spectra_exomolhr.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`stick_spectra_exoatom.inp <exoatom/stick_spectra_exoatom.inp>`

```{literalinclude} exoatom/stick_spectra_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p stick_spectra_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`stick_spectra_exoatom.ipynb <exoatom/stick_spectra_exoatom.ipynb>`

```{notebook-cell} exoatom/stick_spectra_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`stick_spectra_hitran.inp <hitran/stick_spectra_hitran.inp>`

```{literalinclude} hitran/stick_spectra_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p stick_spectra_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`stick_spectra_hitran.ipynb <hitran/stick_spectra_hitran.ipynb>`

```{notebook-cell} hitran/stick_spectra_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`stick_spectra_hitemp.inp <hitemp/stick_spectra_hitemp.inp>`

```{literalinclude} hitemp/stick_spectra_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p stick_spectra_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`stick_spectra_hitemp.ipynb <hitemp/stick_spectra_hitemp.ipynb>`

```{notebook-cell} hitemp/stick_spectra_hitemp.ipynb
```
````
