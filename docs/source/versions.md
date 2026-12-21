# PyExoCross feature comparison

The columns describe the software documented in the two papers. “2.0” follows the paper title. To identify an installed Python package, use `pyexocross.__version__`.

| Capability | Original PyExoCross (2024) | PyExoCross 2.0 (2026) |
|---|---|---|
| Input data | ExoMol, HITRAN and HITEMP molecular line lists | Retains these sources and adds ExoMolHR molecular data and ExoAtom atomic data |
| Spectra | LTE absorption and emission, stick spectra and broadened cross sections | Retains LTE and adds explicit non-LTE models, including two temperatures and user-supplied populations |
| Line profiles | Doppler, Gaussian, Lorentzian and Voigt cross sections | Retains the line-profile calculations |
| Format conversion | Conversion between ExoMol and HITRAN formats | Extends processing to the additional data sources described above |
| Spectroscopic properties | Partition functions, specific heats, cooling functions, radiative lifetimes and oscillator strengths | Retains these calculations for applicable input data |
| Workflow | Configuration files for command-line runs | Configuration files and a Python API for scripts and notebooks |
| Computation | CPU processing | CPU processing and optional GPU acceleration for selected calculations |

[Original paper](https://doi.org/10.1093/rasti/rzae016) · [2.0 paper](https://doi.org/10.1093/rasti/rzag094) · [CPU and GPU guide](CPUGPU.md)
