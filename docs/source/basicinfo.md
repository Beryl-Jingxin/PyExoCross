# Basic information

The settings below use input-file keywords. For their Python equivalents, see the [CLI to API parameter mapping](python_api/inp_mapping.md). To run a complete example in either interface, choose a calculation and database in the [tutorials](tutorials.md).


Basic information includes data source, file path and functions.

## Data source

In data source section, please provide:

1. The name of database, molecule, isotopologue and dataset.
2. The molecule ID and isotopologue ID.

### Molecule database

**For ExoMol database**

The name of `Database`, `Molecule`, `Isotopologue`, and `Dataset` are necessary.

The molecule and isotopologue ID `SpeciesID` can be set as `0` or any other integers.

### Example: ExoMol

````{container} px-cli
**CLI - .inp**

```text
# Data source #
Database                                ExoMol
Molecule                                H2O
Isotopologue                            1H2-16O
Dataset                                 POKAZATEL
SpeciesID                               11
```
````

**For ExoMol database**

The name of `Database`, `Molecule`, and `Isotopologue` are necessary.

The molecule and isotopologue ID `SpeciesID` can be set as `0` or any other integers.

### Example: ExoMolHR

````{container} px-cli
**CLI - .inp**

```text
# Data source #
Database                                ExoMolHR
Molecule                                NO
Isotopologue                            14N-16O
SpeciesID                               81
```
````

**For HITRAN and HITEMP databases**

The `Database` name, `Molecule` name, and the molecule and isotopologue ID `SpeciesID` are necessary.

The first two digits of `SpeciesID` are molcule ID and the third digit is isotopologue ID and there is no blank between molecule ID and isotopologue ID. `SpeciesID` can be found from [HITRANOnline Isotopologue Metadata](https://hitran.org/docs/iso-meta/).

The name of `Isotopologue` and `Dataset` can be set as 'none' or any other strings.

### Example: HITRAN

````{container} px-cli
**CLI - .inp**

```text
# Data source #
Database                                HITRAN
Molecule                                CO2
Isotopologue                            none
Dataset                                 none
SpeciesID                               21
```
````

````{container} px-cli
**CLI - .inp**

```text
# Data source #
Database                                HITRAN
Molecule                                C2H2
Isotopologue                            abcd
Dataset                                 EfGh
SpeciesID                               261
```
````

### Atom and ion database

**For ExoAtom database**

The name of `Database`, `Atom`, and `Dataset` are necessary.

Only provide two datasets: `NIST` and `Kurucz`.

### Example: ExoAtom

````{container} px-cli
**CLI - .inp**

```text
# Data source #
Database                                ExoAtom
Atom                                    Ar
Dataset                                 NIST
```
````

````{container} px-cli
**CLI - .inp**

```text
# Data source #
Database                                ExoAtom
Atom                                    Al
Dataset                                 Kurucz
```
````

## File path

File path section records the file path for both reading and saving.

`ReadPath` and `SavePath` are folder paths and should start with `/`, but don't need to end with `/`.

`LogFilePath` is the file path of the log file, not the folder path. Set it to
`None` to disable log-file output. `None` is case-insensitive.

&#x2705; /aaa/bbb/ccc

&#x2705; /aaa/bbb/ccc/

&#x2705; /aaa/bbb/ccc/ddd.log

`Verbose` optionally controls normal terminal output. Use `True` to keep the
current display behaviour or `False` to keep the terminal quiet. When
`Verbose` is `False`, configured log-file output is still written.

The two settings are independent:

| `LogFilePath` | `Verbose` | Behaviour |
|---|---:|---|
| Valid path | `True` | Show normal terminal output and write the log |
| Valid path | `False` | Keep the terminal quiet and write the log |
| `None` | `True` | Show normal terminal output without a log file |
| `None` | `False` | Keep the terminal quiet without a log file |

`Cache` is optional and accepts `Auto`, `Parquet`, or `None` (case-insensitive).\
The default is `Auto`. It reuses a valid Parquet cache covering the requested
wavenumber range when one is available. Otherwise, it uses memory for small
inputs and creates a Parquet cache for larger inputs, using the default
512 MB threshold. \
`Parquet` always uses an existing valid cache or creates one. \
`None` reads the source files without a cache. \
Caches are stored beside the source files in `.pyexocross_cache`; keep the source
files because PyExoCross uses them to validate cached data.

````{container} px-cli
**CLI - .inp**

```text
Cache                                   Auto
```
````

**For ExoMol database**

`ReadPath` is the folder path of input files when the input line list files path is stored in the following format.

<font color=Orange>`ReadPath`</font>/<font color=Pink>`Molecule`</font>/<font color=SkyBlue>`Isotopologue`</font>/<font color=YellowGreen>`Dataset`</font>/<font color=SkyBlue>`Isotopologue`</font><font color=Brown>__</font><font color=YellowGreen>`Dataset`</font><font color=Brown>.states.bz2</font>

<font color=Orange>/mnt/data/exomol/exomol3_data</font>/<font color=Pink>MgH</font>/<font color=SkyBlue>24Mg-1H</font>/<font color=YellowGreen>XAB</font>/<font color=SkyBlue>24Mg-1H</font><font color=Brown>__</font><font color=YellowGreen>XAB</font><font color=Brown>.states.bz2</font></font>

```
└── exomol3_data
           ├── C2H2
           ├── CO2
           │     ├── 12C-16O2
           │     ├── 13C-16O2
           │     ├── ...
           │     ├── 12C-16O2__air.broad
           │     └── 12C-16O2__self.broad
           ├── MgH
           │     ├── 24Mg-1H
           │     │       ├── Yadin
           │     │       └── XAB
           │     │            ├── 24Mg-1H__XAB.def
           │     │            ├── 24Mg-1H__XAB.def.json
           │     │            ├── 24Mg-1H__XAB.pf
           │     │            ├── 24Mg-1H__XAB.states.bz2
           │     │            └── 24Mg-1H__XAB.trans.bz2
           │     ├── 25Mg-1H
           │     │       ├── Yadin
           │     │       └── XAB
           │     │            ├── 25Mg-1H__XAB.def
           │     │            ├── 25Mg-1H__XAB.def.json
           │     │            ├── 25Mg-1H__XAB.pf
           │     │            ├── 25Mg-1H__XAB.states.bz2
           │     │            └── 25Mg-1H__XAB.trans.bz2
           │     └── 26Mg-1H
           ├── ...
           │
```

`SavePath` is the folder path for saving all results obtained by the PyExoCross program.

`LogFilePath` controls log-file output. Give a valid file path to record the
run, or use `None` to disable logging.

### Example 1

````{container} px-cli
**CLI - .inp**

```text
# File path #
ReadPath                                /mnt/data/exomol/exomol3_data/
SavePath                                /home/jingxin/data/pyexocross/
LogFilePath                             /home/jingxin/data/pyexocross/log/MgH_ExoMol.log    # Use None to disable log-file output
Verbose                                 True
Cache                                   Parquet
```
````

**For ExoMolHR database**

`ReadPath` is the folder path of input files when the input line list files path is stored in the following format.

For ExoMolHR line list files, the standard filename formats are: 

<font color=Orange>`ReadPath`</font>/<font color=Pink>`Molecule`</font>/<font color=SkyBlue>`Isotopologue`</font>/<font color=Brown></font><font color=Brown>date__</font><font color=SkyBlue>`Isotopologue`</font><font color=Brown>__T</font><font color=Brown>.csv</font>

<font color=Orange>/mnt/data/exomolhr/exomolhr_results</font>/<font color=Pink>NO</font>/<font color=SkyBlue>14N-16O</font>/<font color=Brown>20260311080614__</font><font color=SkyBlue>14N-16O</font><font color=Brown>__1000K.csv</font></font>

<font color=Orange>`ReadPath`</font>/<font color=Pink>`Molecule`</font>/<font color=SkyBlue>`Isotopologue`</font>/<font color=SkyBlue>`Isotopologue`</font><font color=Brown>__</font><font color=YellowGreen>`Dataset`</font><font color=Brown>.pf</font>

<font color=Orange>/mnt/data/exomol/exomol3_data</font>/<font color=Pink>NO</font>/<font color=SkyBlue>14N-16O</font>/<font color=SkyBlue>14N-16O</font><font color=Brown>__</font><font color=YellowGreen>XABC</font><font color=Brown>.pf</font></font>

However, users can also rename the CSV filenames in any formats as long as `Isotopologue` is included in the filename.

&#x2705; date__`Isotopologue`__T.csv

&#x2705; `Molecule`__`Isotopologue`.csv

&#x2705; `Molecule`__`Isotopologue`__T.csv

&#x2705; `Molecule`__`Isotopologue`__T__WNmin-WNmax__Smin.csv

```{note}
This folder should contain only one .csv file.
```

```
└── exomolhr_results
           ├── C2H2
           ├── CO2
           │     ├── 12C-16O2
           │     ├── 13C-16O2
           │     ├── ...
           │     ├── 12C-16O2__air.broad
           │     └── 12C-16O2__self.broad
           ├── NO
           │     └── 14N-16O
           │             ├── 14N-16O__XABC.pf
           │             └── NO__14N-16O__T500__0-1000__Smin1e-30.csv
           ├── MgH
           │     ├── 24Mg-1H
           │     │       ├── 24Mg-1H__XAB.pf
           │     │       └── 20260311080614__24Mg-1H__1000K.csv
           │     ├── 25Mg-1H
           │     │       ├── 25Mg-1H__XAB.pf
           │     │       └── MgH__25Mg-1H__1000K.csv
           │     └── 26Mg-1H    
           │             ├── 26Mg-1H__XAB.pf
           │             └── MgH__26Mg-1H.csv     
           ├── ...
           │
```

`SavePath` is the folder path for saving all results obtained by the PyExoCross program.

`LogFilePath` accepts a log file path or `None` to disable file logging.

### Example 2

````{container} px-cli
**CLI - .inp**

```text
# File path #
ReadPath                                /mnt/data/exomolhr/exomolhr_results/
SavePath                                /home/jingxin/data/pyexocross/
LogFilePath                             /home/jingxin/data/pyexocross/log/NO_ExoMolHR.log    # Use None to disable log-file output
Verbose                                 True
Cache                                   Parquet
```
````

**For ExoAtom database**

`ReadPath` is the folder path of input files when the input line list files path is stored in the following format.

<font color=Orange>`ReadPath`</font>/<font color=SkyBlue>`Atom`</font>/<font color=YellowGreen>`Dataset`</font>/<font color=SkyBlue>`Atom`</font><font color=Brown>__</font><font color=YellowGreen>`Dataset`</font><font color=Brown>.states</font>

<font color=Orange>/mnt/data/exoatom/exoatom_data</font>/<font color=SkyBlue>Li</font>/<font color=YellowGreen>NIST</font>/<font color=SkyBlue>Li</font><font color=Brown>__</font><font color=YellowGreen>NIST</font><font color=Brown>.states</font></font>

`SavePath` is the folder path for saving all results obtained by the PyExoCross program.

`LogFilePath` accepts a log file path or `None` to disable file logging.

```
└── exoatom_data
           ├── Al
           ├── Al_p
           ├── Li
           │    ├── NIST
           │    │     ├── Li_p__NIST.adef.json
           │    │     ├── Li_p__NIST.pf
           │    │     ├── Li_p__NIST.states
           │    │     └── Li_p__NIST.trans
           │    └── Kurucz
           │          ├── Li_p__Kurucz.adef.json
           │          ├── Li_p__Kurucz.pf
           │          ├── Li_p__Kurucz.states
           │          └── Li_p__Kurucz.trans
           ├── Li_p
           │    ├── NIST
           │    │     ├── Li__NIST.adef.json
           │    │     ├── Li__NIST.pf
           │    │     ├── Li__NIST.states
           │    │     └── Li__NIST.trans
           │    └── Kurucz
           │          ├── Li__Kurucz.adef.json
           │          ├── Li__Kurucz.pf
           │          ├── Li__Kurucz.states
           │          └── Li__Kurucz.trans   
           ├── ...
           │
```

### Example 3

````{container} px-cli
**CLI - .inp**

```text
# File path #
ReadPath                                /mnt/data/exoatom/exoatom_data/
SavePath                                /home/jingxin/data/pyexocross/
LogFilePath                             /home/jingxin/data/pyexocross/log/Li_NIST.log    # Use None to disable log-file output
Verbose                                 True
Cache                                   Auto
```
````

**For HITRAN and HITEMP databases**

`ReadPath` is the folder path of input files when the input line list files path is stored in the following format.

<font color=Orange>`ReadPath`</font>/<font color=SkyBlue>`Molecule`</font>/<font color=YellowGreen>`Isotopologue`</font>/<font color=SkyBlue>`Molecule`</font><font color=Brown>__</font><font color=YellowGreen>`Isotopologue`</font><font color=Brown>.par</font>

<font color=Orange>/path/HITRAN</font>/<font color=SkyBlue>NO</font>/<font color=YellowGreen>14N-16O</font>/<font color=SkyBlue>NO</font><font color=Brown>__</font><font color=YellowGreen>14N-16O</font><font color=Brown>.par</font></font>

`SavePath` is the folder path for saving all results obtained by the PyExoCross program.

`LogFilePath` accepts a log file path or `None` to disable file logging.

```
└── HITRAN
           ├── H2O
           ├── CO2
           ├── NO
           │    ├── 14N-16O
           │    │     ├── NO__14N-16O.par
           │    │     └── NO__14N-16O.pf / NO__14N-16O.txt
           │    ├── 15N-16O
           │    │     ├── NO__15N-16O.par
           │    │     └── NO__15N-16O.pf / NO__15N-16O.txt
           │    └── 14N-18O
           │          ├── NO__14N-18O.par
           │          └── NO__14N-18O.pf / NO__14N-18O.txt
           ├── NO_p
           │    └── 14N-16O_p
           │          ├── NO_p__14N-16O_p.par
           │          └── NO_p__14N-16O_p.pf / NO_p__14N-16O_p.txt
           ├── ...
           │
```

### Example 4

````{container} px-cli
**CLI - .inp**

```text
# File path #
ReadPath                                /home/jingxin/data/HITRAN/
SavePath                                /home/jingxin/data/pyexocross/
LogFilePath                             /home/jingxin/data/pyexocross/log/CO2_HITRAN.log    # Use None to disable log-file output
Verbose                                 True
Cache                                   Parquet
```
````

## Functions

In current version, *PyExoCross* can convert data format between the ExoMol (ExoMol, ExoMolHR, and ExoAtom databases) and the HITRAN (HITRAN and HITEMP database) formats.

*PyExoCross* also implements the computations of other useful functions including partition functions, specific heats, cooling functions, radiative lifetimes, oscillator strengths, LTE and non-LTE stick spectra and cross sections.

*PyExoCross* can only compute stick spectra and cross sections for ExoMolHR database.

If users use `.inp` input files:

*PyExoCross* can calculate partition functions, specific heats, cooling functions, oscillator strengths, LTE and non-LTE stick spectra and cross sections directly for data from the HITRAN format databases. Lifetimes still require HITRAN data to be converted to the ExoMol format first and then treated as ExoMol data in *PyExoCross*. 

If users use Python package:

*PyExoCross* can convert data format automatically if required.


Use this function or not:

`0` means no;

`1` means yes.

If the value of a function's second column is `0`, then there is no need to do any changes in this function's own section, the program won't process data with this function.

### Example 1

````{container} px-cli
**CLI - .inp**

```text
# Functions #
Conversion                              0
PartitionFunctions                      0
SpecificHeats                           1
CoolingFunctions                        0
Lifetimes                               0
OscillatorStrengths                     0
StickSpectra                            0
CrossSections                           1
```
````

## Cores and chunks

Please provide the number of cores `NCPU` and the size of chunks `ChunkSize` of the quantum numbers when you use *PyExoCross* uses multiprocessing.

The program will run on different cores together. 

`NCPUtrans`: The number of cores for processing each transitions file. 

`NCPUfiles`: The number of transitions files for processing at the same time. 

`ChunkSize`: The program splits each transitions file to many chunks when reading and calculating. `ChunkSize` is the size of each chunk.

`Device` or `RunMode`: Choose to run the program in CPU or GPU mode.

`GPUBackend`: GPU backend selection (only used when `Device=GPU`):

- `'AUTO'` (recommended): `PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU fallback`
- `'CUDA'`: `PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU fallback`
- `'PyTorch-CUDA'`: NVIDIA PyTorch CUDA only; otherwise CPU fallback
- `'CuPy-CUDA'`: NVIDIA CuPy CUDA only; otherwise CPU fallback
- `'MPS'`: Apple Metal (MPS) only; otherwise CPU fallback

```{note}
- MPS uses float32 kernels, so results can differ slightly from CPU/CUDA float64.
- If no compatible GPU backend is available, PyExoCross falls back to CPU automatically.
- GPU acceleration is available for cooling functions, stick spectra, cross sections, and stick spectra + cross sections.
```


`GPUBatchLines`: The maximum number of spectral lines processed in one GPU batch. Default value is 8192.

`GPUBatchGrid`: The maximum number of spectral grid points processed in one GPU batch. Default value is 256.

GPU memory use generally increases with `GPUBatchLines * GPUBatchGrid`.
Both values may be any positive integer; powers of two and multiples of 32 are
not required. Reduce either value if the calculation exceeds available GPU
memory. The final incomplete batch is handled automatically.

```{note}
Some suggestions on setting the number of `NCPUtrans` and `NCPUfiles`.
```

1. `NCPUtrans` $*$ `NCPUfiles` $\leq$ Your cores number
2. Some cases (depend on `.trans` files):
   
   | `.trans` files size | `.trans` files number | `NCPUtrans` ? `NCPUfiles`         |
   | :-----------------: | :-------------------: | :-------------------------------: |
   | Very small          |  Not small            | `NCPUtrans` $=1<$ `NCPUfiles`     |
   | Not large           |  Very large           | `NCPUtrans` $<$ `NCPUfiles`       |
   | Not large           |  Not large            | `NCPUtrans` $\approx$ `NCPUfiles` |
   | Very large          |  Small                | `NCPUtrans` $>1=$ `NCPUfiles`     |

### Example 1

````{container} px-cli
**CLI - .inp**

```text
# Cores and chunks #
NCPUtrans                               2
NCPUfiles                               4
ChunkSize                               500000
Device                                  CPU                       # CPU(default) or GPU
GPUBackend                              AUTO                      # AUTO(default): PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU fallback
GPUBatchLines                           8192                      # GPU line-batch size (only used when Device=GPU)
GPUBatchGrid                            256                       # GPU grid-batch size (only used when Device=GPU)
```
````


````{container} px-cli
**CLI - .inp**

```text
# Cores and chunks #
NCPUtrans                               8
NCPUfiles                               1
ChunkSize                               1000000
Device                                  GPU                       # CPU(default) or GPU
GPUBackend                              AUTO                      # AUTO(default): PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU fallback
GPUBatchLines                           8192                      # GPU line-batch size (only used when Device=GPU)
GPUBatchGrid                            256                       # GPU grid-batch size (only used when Device=GPU)
```
````

````{container} px-cli
**CLI - .inp**

```text
# CUDA policy (NVIDIA)
# Priority: PyTorch-CUDA -> CuPy-CUDA -> MPS -> CPU fallback
Device                                  GPU
GPUBackend                              CUDA
GPUBatchLines                           8192
GPUBatchGrid                            256
```
````

````{container} px-cli
**CLI - .inp**

```text
# Force PyTorch CUDA only
Device                                  GPU
GPUBackend                              PyTorch-CUDA
GPUBatchLines                           8192
GPUBatchGrid                            256
```
````

````{container} px-cli
**CLI - .inp**

```text
# Force CuPy CUDA only
Device                                  GPU
GPUBackend                              CuPy-CUDA
GPUBatchLines                           8192
GPUBatchGrid                            256
```
````

````{container} px-cli
**CLI - .inp**

```text
# Force MPS (Apple Silicon)
Device                                  GPU
GPUBackend                              MPS
GPUBatchLines                           8192
GPUBatchGrid                            256
```
````

## Quantum numbers

For ExoMol and ExoAtom input, *PyExoCross* reads the quantum number labels and formats from the definition metadata files (`.def.json`, `.def`, or `.adef.json`) when they are needed for data conversion, stick spectra, cross sections, or quantum number filters. \
For ExoMolHR input, *PyExoCross* reads the quantum number labels and formats from the default metadata automatically.

* Metadata labels with a namespace are shortened before use, for example `Herzberg:n1` is used as `n1` and `qn:configuration` is used as `configuration`.
* Optional non quantum number state columns such as uncertainty, lifetime, and oscillator strength are not added to the automatic quantum number list.
* `QNslabel` and `QNsformat` are optional overrides for custom or legacy files. Standard ExoMol, ExoMolHR, and ExoAtom runs can usually omit them.
* `GlobalQNFormat` and `LocalQNFormat` can also be omitted for ExoMol, ExoMolHR, and ExoAtom conversion when the corresponding `GlobalQNLabel` and `LocalQNLabel` entries are present in the metadata. Provide the formats only when you need to override the metadata-derived formats.
* HITRAN and HITEMP input do not have ExoMol definition metadata, so provide the required quantum number labels and formats explicitly for those conversions or filters.
* The definition files `.def`, `.def.json`, and `.adef.json` of ExoMol and ExoAtom databases (available at [exomol.com](https://www.exomol.com/)) provide the labels and formats of the quantum numbers for each species for reference.
* The quantum number metadata for ExoMolHR database can be accessed from [https://www.exomol.com/exomolhr/qn/](https://www.exomol.com/exomolhr/qn/).
* HITRAN2024 supplementary material ([link](https://hitran.org/media/refs/HITRAN_QN_formats.pdf)) provides the notation and format for quanta identifications for reference.

```{note}
You can define the quantum number column name by yourself, but please make sure it has letters without any blanks. \
e.g. 'c1', 'c2', 'v1', 'v2', 'electronicState', 'electronic_state', '1v', '2v', 'M/E/C'. \
Wrong format of the quantum number column nams: '1', '2', 'electronic state'.
```

### Example 1

````{container} px-cli
**CLI - .inp**

```text
# Quantum numbers for conversion, stick spectra and cross sections #
QNslabel                                par  e/f   eS    v     Lambda   Sigma    Omega
QNsformat                               %1s  %1s   %13s  %3d   %1d      %7.1f    %7.1f
```
````
