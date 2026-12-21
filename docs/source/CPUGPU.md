# CPU and GPU

This page explains how to run ***PyExoCross*** in CPU mode or GPU mode, and which functions support GPU acceleration.

The settings below use input-file keywords. For their Python equivalents, see the [CLI to API parameter mapping](python_api/inp_mapping.md#mapping-cpugpu). 

```{figure} images/previews/cpugpu.png
:alt: Measured CPU and GPU runtimes for individual line profiles in the published benchmark.

Measured CPU and GPU runtimes for individual line profiles in the published benchmark. [Zhang et al. (2026)](https://doi.org/10.1093/rasti/rzag094) · {download}`Original PDF <images/profiles_runtime_cpu_gpu.pdf>`
```

## CPU mode (Default)

If you do not set GPU options, ***PyExoCross*** runs on CPU by default.

**Command line · input settings**

````{container} px-cli
**CLI - .inp**

```text
Device                                  CPU                       # CPU(default) or GPU
```
````

**Python API · calculation options**

````{container} px-python
**API - .py / .ipynb**

```python
import pyexocross as px

# Run the MgH notebook setup first.
result = px.cross_sections(
    data=data,
    temperatures=[296],
    pressures=[1.0],
    min_range=0,
    max_range=100,
    device='CPU',
    output='memory',
)
```
````

Use CPU mode when:
- no GPU is available
- you want maximum portability
- you are running small jobs where GPU startup overhead is unnecessary

## GPU mode (CUDA or MPS)

Enable GPU mode with:
- `device='GPU'`
- optional `gpu_backend` selection

**Command line · input settings**

````{container} px-cli
**CLI - .inp**

```text
Device                                  GPU                       # CPU(default) or GPU
GPUBackend                              AUTO                      # AUTO(default), CUDA, PyTorch-CUDA, CuPy-CUDA, or MPS (used only when Device=GPU)
GPUBatchLines                           8192                      # GPU line-batch size (only used when Device=GPU)
GPUBatchGrid                            256                       # GPU grid-batch size (only used when Device=GPU)
```
````

**Python API · calculation options**

````{container} px-python
**API - .py / .ipynb**

```python
import pyexocross as px

# Run the MgH notebook setup first.
result = px.cross_sections(
    **dict(COMMON, device='GPU'),
    temperatures=[296],
    pressures=[1.0],
    min_range=0,
    max_range=100,
    gpu_backend='AUTO',
    gpu_batch_lines=8192,
    gpu_batch_grid=256,
    output='memory',
)
```
````

## GPU backend options

| `gpu_backend` | Meaning | Selection / fallback order |
|---|---|---|
| `AUTO` | Recommended automatic mode | `PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU` |
| `CUDA` | CUDA policy mode | `PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU` |
| `PyTorch-CUDA` | Force PyTorch CUDA only | `PyTorch-CUDA -> CPU` |
| `CuPy-CUDA` | Force CuPy CUDA only | `CuPy-CUDA -> CPU` |
| `MPS` | Force Apple Metal backend | `MPS -> CPU` |

```{note}
If the requested backend is unavailable, PyExoCross falls back to CPU.
```

## GPU batch sizes

- `gpu_batch_lines` is the maximum number of spectral lines processed in one GPU batch.
- `gpu_batch_grid` is the maximum number of spectral grid points processed in one GPU batch.

The main temporary arrays have an approximate shape of
`(gpu_batch_grid, gpu_batch_lines)`, so GPU memory use generally increases
with the product of the two values. Larger batches may reduce launch overhead
but require more GPU memory.

```{warning}
If a calculation runs out of GPU memory, reduce one batch dimension at a time and retry.
```

Both parameters may be any positive integer. They are data-batch dimensions,
not CUDA thread-block dimensions, and therefore do not need to be powers of two
or multiples of 32. The final incomplete batch is handled automatically.

## Functions support GPU

Only the following three functions support GPU acceleration:

| Function               | GPU Support |
|------------------------|-------------|
| Convert Data Format    | ❌          |
| Partition Functions    | ❌          |
| Specific Heats         | ❌          |
| Cooling Functions      | ✅          |
| Lifetimes              | ❌          |
| Oscillator Strengths   | ❌          |
| Stick Spectra          | ✅          |
| Cross Sections         | ✅          |
