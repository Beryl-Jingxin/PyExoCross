# Python workflows

## Supported Databases

| Database | Keyword | Species Identifier |
|---|---|---|
| **ExoMol**   | `database='ExoMol'`   | `molecule`, `isotopologue`, `dataset` |
| **ExoMolHR** | `database='ExoMolHR'` | `molecule`, `isotopologue` |
| **ExoAtom**  | `database='ExoAtom'`  | `atom`, `dataset` |
| **HITRAN**   | `database='HITRAN'`   | `molecule`, `isotopologue`, `dataset` |
| **HITEMP**   | `database='HITEMP'`   | `molecule`, `isotopologue`, `dataset` |

All listed databases support `cache='auto'`, `cache='parquet'`, and
`cache='none'`. ExoMol/ExoAtom use transition caches; HITRAN/HITEMP cache the
normalized fixed-width line list; ExoMolHR caches the normalized CSV line list.

## Three Ways to Use PyExoCross Python Package

### 1. From an `.inp` file (traditional)

````{container} px-python
**API - .py / .ipynb**

```python
px.run('/path/to/config.inp')

# Force re-parse when the same .inp file was edited in this session
px.run('/path/to/config.inp', force_reload=True)
```
````

### 2. With keyword arguments (recommended for scripting)

````{container} px-python
**API - .py / .ipynb**

```python
px.cross_sections(
    database='ExoMol',
    molecule='MgH',
    isotopologue='24Mg-1H',
    dataset='XAB',
    species_id=501,
    read_path='/path/to/ExoMol/',
    save_path='/path/to/output/',
    temperatures=[1000, 2000],
    pressures=[1.0],
    pressure_unit='atm',
    profile='SciPyVoigt',
)
```
````

If do not provide `pressure_unit`, PyExoCross uses default pressure unit `atm`. 

(reuse-line-data)=
### 3. Reuse loaded data

````{container} px-python
**API - .py / .ipynb**

```python
data = px.load(
    database='ExoMol',
    molecule='MgH',
    isotopologue='24Mg-1H',
    dataset='XAB',
    read_path='/path/to/ExoMol/',
    min_range=0,
    max_range=10000,
    cache='auto',
)

px.conversion(data=data, conversion_format='HITRAN')
px.lifetimes(data=data)
px.cooling_functions(data=data)
px.oscillator_strengths(data=data)
px.stick_spectra(data=data, temperatures=[296, 1000])
px.cross_sections(data=data, temperatures=[1000], pressures=[0.1, 1.0])
px.stick_spectra_cross_section(data=data, temperatures=[1000], pressures=[0.1, 1.0])
```
````

`cache` accepts `auto`, `parquet`, or `none`. \
Range changes reuse loaded data while they remain covered by the transition files selected by `px.load`. 
These options can also be passed directly to transition-based calculation functions without calling `px.load` first. \
By default, persistent caches are stored in `<read_path>/<data_info>/.pyexocross_cache/`.

For ExoMol/ExoAtom, lifetimes, cooling functions, and oscillator strengths 
automatically expand range-loaded data to all transitions on first use.
`all_transitions=True` remains available for eager loading. 
Partition functions and specific heats do not use transition-loaded data.


## Interactive results

Use `output='memory'` to keep a calculation result in Python:

````{container} px-python
**API - .py / .ipynb**

```python
result = px.cross_sections(
    data=data,
    temperatures=[300, 500],
    pressures=[0.1, 1.0],
    pressure_unit='atm',
    output='memory',
    log='none',
)

xsec = result.select(T=300, P=1.0)
grid = result.coords['wavenumber']
```
````

The default `output='files'` saves files and returns `None`.
`output='both'` saves files and returns the same `Result` object.

See [**Interactive results**](interactive_results.md) for:

- the fields available under `result.`;
- single-table, spectrum, cross-section, combined, and Non-LTE selection;
- parameters, units, timing, logging, and help;
- common mistakes and executable tutorial notebooks.

## CPU / GPU Compute Mode

PyExoCross uses CPU mode by default. You can switch to GPU mode with
`device='GPU'` and optionally select a backend with `gpu_backend`.
`run_mode` remains a compatibility alias, same as `device`.

````{container} px-python
**API - .py / .ipynb**

```python
# Default CPU mode
px.cross_sections(..., device='CPU')

# Auto-select GPU backend (recommended)
# Priority: PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU fallback
px.cross_sections(..., device='GPU', gpu_backend='AUTO')

# CUDA policy
# Priority: PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU fallback
px.cross_sections(..., device='GPU', gpu_backend='CUDA')

# Force PyTorch CUDA only
px.cross_sections(..., device='GPU', gpu_backend='PyTorch-CUDA')

# Force CuPy CUDA only
px.cross_sections(..., device='GPU', gpu_backend='CuPy-CUDA')

# Force Apple Metal (MPS)
px.cross_sections(..., device='GPU', gpu_backend='MPS')
```
````

GPU memory-control knobs:

````{container} px-python
**API - .py / .ipynb**

```python
px.cross_sections(
    ...,
    device='GPU',
    gpu_backend='AUTO',   # AUTO (recommended), CUDA, PyTorch-CUDA, CuPy-CUDA, or MPS
    gpu_batch_lines=8192,
    gpu_batch_grid=256,
)
```
````

```{note}
- If GPU backend is unavailable, execution falls back to CPU formulas.
- `AUTO` order: `PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU`.
- `CUDA` order: `PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU`.
- On Apple Silicon, MPS uses float32 kernels so tiny numeric differences vs CPU/CUDA are expected.
- GPU acceleration applies to:
  `cooling_functions`, `stick_spectra`, `cross_sections`,
  `stick_spectra_cross_section`.
```

You can also mix the two approaches -- pass an `.inp` file **and** override
individual parameters with keyword arguments:

````{container} px-python
**API - .py / .ipynb**

```python
px.cross_sections(
    inp_filepath='/path/to/base_config.inp',
    temperatures=[3000],          # Override .inp value
    pressures=[0.1, 1.0, 10.0],   # Override .inp value
)
```
````

