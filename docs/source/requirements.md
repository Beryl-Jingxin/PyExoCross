# Installation and requirements

## Install from PyPI (Python package)

````{container} px-cli
**CLI - Command**

```bash
pip install pyexocross
```
````

## Update PyExoCross Python package version

````{container} px-cli
**CLI - Command**

```bash
python3 -m pip install --upgrade pyexocross
# OR
python3 -m pip install --upgrade pyexocross==1.1.22
# OR
python3 -m pip install --upgrade --index-url https://pypi.org/simple --no-cache-dir pyexocross==1.1.22
```
````

Check your PyExoCross Python package version

````{container} px-cli
**CLI - Command**

```bash
python3 -c "import pyexocross as px; print(px.__version__)"
```
````

````{container} px-python
**API - .py / .ipynb**

```python
import pyexocross as px

print(px.__version__)
```
````

For the source checkout and command-line workflow, follow the [command-line instructions](command.md).

## Install Python packages

````{container} px-cli
**CLI - Command**

```bash
pip install -r requirements.txt
```
````

## Python packages version

Python packages version (see `requirements.txt` for installable bounds; tested on Python 3.8–3.12):

| Python packages   | Version range              |
| :---------------- | -------------------------- |
| python_version    | 3.8, 3.9, 3.10, 3.11, 3.12 |
| numpy             | >=1.20.0                   |
| pandas            | >=1.4.0                    |
| pyarrow           | >=10.0.0                   |
| scipy             | >=1.7.0                    |
| numexpr           | >=2.7.0                    |
| matplotlib        | >=3.5.0                    |
| tqdm              | >=4.64.0                   |
| tabulate          | >=0.8.9                    |
| requests          | >=2.25.1                   |
| astropy           | >=5.0.0                    |
| h5py              | >=3.8                      |
| dask              | >=2022.5.0                 |
| pandarallel       | >=1.6.5                    |
