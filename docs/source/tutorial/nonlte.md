# Non-LTE

See the {ref}`CLI to API parameter mapping <mapping-nonlte>` for the corresponding input-file keywords and Python arguments.

Select the two-temperature model and specify the vibrational and rotational quantum labels for XAB. [Method and definitions](../nonlte.md).

Run from the PyExoCross checkout for the CLI examples. Set the input paths in the downloaded file to match your local data and run the command below. For Python, adjust `read_path` and `save_path` before running the notebook or copying its code into a script. Relative paths are resolved from the working directory. Jupyter displays the final expression of a cell inline.

```{contents} Database examples
:local:
:depth: 1
```

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`nlte_stick_spectra_exomol.inp <exomol/nlte_stick_spectra_exomol.inp>`

```{literalinclude} exomol/nlte_stick_spectra_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p nlte_stick_spectra_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`nlte_stick_spectra_exomol.ipynb <exomol/nlte_stick_spectra_exomol.ipynb>`

```{notebook-cell} exomol/nlte_stick_spectra_exomol.ipynb
```
````

## ExoMolHR

Place one NO CSV line list and its matching partition function in `Data/Database/ExoMolHR/NO/14N-16O/`.

````{container} px-cli
**CLI - .inp**

{download}`nlte_stick_spectra_exomolhr.inp <exomolhr/nlte_stick_spectra_exomolhr.inp>`

```{literalinclude} exomolhr/nlte_stick_spectra_exomolhr.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p nlte_stick_spectra_exomolhr.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`nlte_stick_spectra_exomolhr.ipynb <exomolhr/nlte_stick_spectra_exomolhr.ipynb>`

```{notebook-cell} exomolhr/nlte_stick_spectra_exomolhr.ipynb
```
````

## ExoAtom

This population example also requires `Ar_Ids.csv` with state IDs and populations in the Ar/NIST directory.

````{container} px-cli
**CLI - .inp**

{download}`nlte_stick_spectra_exoatom.inp <exoatom/nlte_stick_spectra_exoatom.inp>`

```{literalinclude} exoatom/nlte_stick_spectra_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p nlte_stick_spectra_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`nlte_stick_spectra_exoatom.ipynb <exoatom/nlte_stick_spectra_exoatom.ipynb>`

```{notebook-cell} exoatom/nlte_stick_spectra_exoatom.ipynb
```
````

## HITRAN

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITRAN/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`nlte_stick_spectra_hitran.inp <hitran/nlte_stick_spectra_hitran.inp>`

```{literalinclude} hitran/nlte_stick_spectra_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p nlte_stick_spectra_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`nlte_stick_spectra_hitran.ipynb <hitran/nlte_stick_spectra_hitran.ipynb>`

```{notebook-cell} hitran/nlte_stick_spectra_hitran.ipynb
```
````

## HITEMP

Use the ¹⁴N¹⁶O line list and its matching partition function in `Data/Database/HITEMP/NO/14N-16O/`, named `NO__14N-16O.par` and `NO__14N-16O.pf`. For a multi-isotopologue file, extract molecule 8, isotopologue 1 first.

````{container} px-cli
**CLI - .inp**

{download}`nlte_stick_spectra_hitemp.inp <hitemp/nlte_stick_spectra_hitemp.inp>`

```{literalinclude} hitemp/nlte_stick_spectra_hitemp.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p nlte_stick_spectra_hitemp.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`nlte_stick_spectra_hitemp.ipynb <hitemp/nlte_stick_spectra_hitemp.ipynb>`

```{notebook-cell} hitemp/nlte_stick_spectra_hitemp.ipynb
```
````
