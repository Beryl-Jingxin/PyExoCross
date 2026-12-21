# Run an input file

See the {ref}`CLI to API parameter mapping <mapping-toggles>` for the corresponding input-file keywords and Python arguments.

Run the same input from the shell or through Python. Each notebook writes its complete configuration before calling `px.run`.

## ExoMol

````{container} px-cli
**CLI - .inp**

{download}`run_exomol.inp <exomol/run_exomol.inp>`

```{literalinclude} exomol/run_exomol.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p run_exomol.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`run_exomol.ipynb <exomol/run_exomol.ipynb>`

```{notebook-cell} exomol/run_exomol.ipynb
```
````

## ExoMolHR

````{container} px-cli
**CLI - .inp**

{download}`run_exomolhr.inp <exomolhr/run_exomolhr.inp>`

```{literalinclude} exomolhr/run_exomolhr.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p run_exomolhr.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`run_exomolhr.ipynb <exomolhr/run_exomolhr.ipynb>`

```{notebook-cell} exomolhr/run_exomolhr.ipynb
```
````

## ExoAtom

````{container} px-cli
**CLI - .inp**

{download}`run_exoatom.inp <exoatom/run_exoatom.inp>`

```{literalinclude} exoatom/run_exoatom.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p run_exoatom.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`run_exoatom.ipynb <exoatom/run_exoatom.ipynb>`

```{notebook-cell} exoatom/run_exoatom.ipynb
```
````

## HITRAN and HITEMP

The examples below use HITRAN NO data. To use the same examples with HITEMP, set `Database` or `database` to `HITEMP`, update the dataset name and input path, and provide the HITEMP line list and its matching partition function. Keep the same species ID for the same isotopologue.

````{container} px-cli
**CLI - .inp**

{download}`run_hitran.inp <hitran/run_hitran.inp>`

```{literalinclude} hitran/run_hitran.inp
:language: text
```

```{rubric} CLI - Command
:class: command-title
```

```bash
python run.py -p run_hitran.inp
```
````

````{container} px-python
**API - .py / .ipynb**

{download}`run_hitran.ipynb <hitran/run_hitran.ipynb>`

```{notebook-cell} hitran/run_hitran.ipynb
```
````
