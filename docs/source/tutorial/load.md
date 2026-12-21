# Load reusable data

See the {ref}`CLI to API parameter mapping <mapping-species>` for the corresponding input-file keywords and Python arguments.

Use `px.load` to prepare a line list for several Python calculations. In a CLI calculation the input file selects the database and PyExoCross loads the data during the run.

## ExoMol

````{container} px-python
**API - .py / .ipynb**

{download}`load_exomol.ipynb <exomol/load_exomol.ipynb>`

```{notebook-cell} exomol/load_exomol.ipynb
```
````

## ExoMolHR

````{container} px-python
**API - .py / .ipynb**

{download}`load_exomolhr.ipynb <exomolhr/load_exomolhr.ipynb>`

```{notebook-cell} exomolhr/load_exomolhr.ipynb
```
````

## ExoAtom

````{container} px-python
**API - .py / .ipynb**

{download}`load_exoatom.ipynb <exoatom/load_exoatom.ipynb>`

```{notebook-cell} exoatom/load_exoatom.ipynb
```
````

## HITRAN and HITEMP

The examples below use HITRAN NO data. To use the same examples with HITEMP, set `Database` or `database` to `HITEMP`, update the dataset name and input path, and provide the HITEMP line list and its matching partition function. Keep the same species ID for the same isotopologue.

````{container} px-python
**API - .py / .ipynb**

{download}`load_hitran.ipynb <hitran/load_hitran.ipynb>`

```{notebook-cell} hitran/load_hitran.ipynb
```
````
