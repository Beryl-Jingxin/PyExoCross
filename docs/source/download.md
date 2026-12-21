# Database Downloading

Use the [CLI to API parameter mapping](python_api/inp_mapping.md) to look up equivalent input-file keywords and Python arguments.

PyExoCross provides a built-in Python API for downloading molecular and atomic data from external databases, including **ExoMol**, **ExoAtom**, **ExoMolHR**, and **HITRAN**.

---

```{important}
Choose the database before setting species identifiers. ExoAtom uses atomic species and data sources, while ExoMol molecular requests use molecule and isotopologue names.
```

## Python API Usage

All database downloads are handled through the main function `pyexocross.download()`.

````{container} px-python
**API - .py / .ipynb**

```python
import pyexocross as px

px.download(database, file_path=None, **kwargs)
```
````

### Common Parameters

| Parameter | Type | Required | Description |
|---|---|---|---|
| `database` | `str` | Yes | Database name: `'ExoMol'`, `'ExoAtom'`, `'ExoMolHR'`, or `'HITRAN'` |
| `file_path` | `str` | Yes | Folder where the downloaded files will be saved, can also use `save_path` |
| `species_info` | `dict` | Yes | Molecule/isotopologue or atom configuration dict |
| `download` | `bool` | yes | If `True` (default), download the files. If `False`, only generate the URL list file. |
| `wn_range` | `list` | Optional | Filter transitions by wavenumber range (cm⁻¹). |
| `wl_range` | `list` | Optional | Filter transitions by wavelength range (nm) only for ExoMolHR. |
| `T` | `int` | Optional | Temperature in Kelvin. |
| `threshold` | `float` | Optional | Minimum line intensity threshold in cm/molecule. |
| `dataset` | `str` | Optional | The dataset to use. Can be either `'NIST'` or `'Kurucz'`. |

### Species Configuration Details (`species_info`)

The dictionary structure for `species_info` allows you to customize the files to be downloaded. You can specify parameters such as:

*   **`wn_range`** (list of two floats: `[wn_min, wn_max]`): Filter transition files by wavenumber range (in cm⁻¹). 
    *   *ExoMol*: Used to download only the segmented transition files (`.trans.bz2`) that fall completely within the requested range.
    *   *HITRAN* / *ExoMolHR*: Used to query and download the line transitions matching this specific range.
*   **`wl_range`** (list of two floats): Query ExoMolHR by wavelength range (nm).
*   **`T`** or **`temperature`** (int): Temperature (in Kelvin) for fetching temperature-dependent high-resolution datasets.
    *   *ExoMolHR*: Required for online query-based CSV download.
*   **`threshold`** or **`Smin`** (float): The minimum line intensity threshold (in cm/molecule).
    *   *ExoMolHR*: Required for online query-based CSV download to filter weak lines.
*   **`dataset`** (str): The dataset to use. Required for ExoAtom downloads. 
    *   *ExoAtom*: Can be either `'NIST'` (critically evaluated and recommended for accuracy) or `'Kurucz'` (recommended for completeness).

| Database | Required Parameters | Optional Parameters |
| :--- | :--- | :--- |
| `'ExoMol'` | `database`, `file_path`, `species_info`, `download` | `wn_range` |
| `'ExoMolHR'` | `database`, `file_path`, `species_info`, `download` | `T`, `threshold`, `wn_range` or `wl_range` |
| `'ExoAtom'`| `database`, `file_path`, `species_info`, `download` | `dataset` |
| `'HITRAN'` | `database`, `file_path`, `species_info`, `download` | `wn_range` |

---

## 1. ExoMol Database (`database='ExoMol'`)

Downloads line lists, states, transition files, and partition functions from the [ExoMol database](https://www.exomol.com/).

### Example

````{container} px-python
**API - .py / .ipynb**

{download}`download_exomol.ipynb <tutorial/exomol/download_exomol.ipynb>`

```{notebook-cell} tutorial/exomol/download_exomol.ipynb
```
````

---

## 2. ExoMolHR Database (`database='ExoMolHR'`)

Downloads high-resolution line lists and partition functions. For an online CSV query, specify a temperature (`T`), intensity threshold (`threshold`), and exactly one spectral range in the isotopologue configuration. Use `wn_range=[min, max]` in cm⁻¹ or `wl_range=[min, max]` in nm.

### Example

````{container} px-python
**API - .py / .ipynb**

{download}`download_exomolhr.ipynb <tutorial/exomolhr/download_exomolhr.ipynb>`

```{notebook-cell} tutorial/exomolhr/download_exomolhr.ipynb
```
````

---

## 3. ExoAtom Database (`database='ExoAtom'`)

Downloads atomic transitions and energy levels from the NIST or Kurucz databases using the ExoAtom configuration.

### Example

````{container} px-python
**API - .py / .ipynb**

{download}`download_exoatom.ipynb <tutorial/exoatom/download_exoatom.ipynb>`

```{notebook-cell} tutorial/exoatom/download_exoatom.ipynb
```
````

---

## 4. HITRAN Database (`database='HITRAN'`)

Downloads line-by-line spectroscopic data and partition functions directly from the [HITRAN database](https://hitran.org) via the HITRANonline API.

### Example

````{container} px-python
**API - .py / .ipynb**

{download}`download_hitran.ipynb <tutorial/hitran/download_hitran.ipynb>`

```{notebook-cell} tutorial/hitran/download_hitran.ipynb
```
````

---

## Generating URLs Only

If you only want to generate the list of URLs to be downloaded later, set `download=False`:

````{container} px-python
**API - .py / .ipynb**

```python
px.download(
    database='ExoMol',
    file_path='/path/to/ExoMol/',
    species_info={'MgH': {'24Mg-1H': None}},
    download=False,
)
```
````

This will save the URLs to `/path/to/ExoMol/url/exomol__urls.txt` and print them to the console.
