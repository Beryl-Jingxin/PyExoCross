# Lifetimes

Radiative lifetimes describe how long an excited state survives spontaneous emission.

The settings below use input-file keywords. For their Python equivalents, see the [CLI to API parameter mapping](python_api/inp_mapping.md#mapping-lifetimes). To run a complete example in either interface, choose a calculation and database in the [tutorials](tutorial/lifetimes.md).

Set `Compress(Y/N)` to `Y` to write a compressed `.states.bz2` file or to `N` for a plain `.states` file.

The lifetimes equation is:

$$ 
    \tau_i = \frac{1}{{\textstyle \sum_{f} A_{fi}}}. 
$$


```{figure} images/previews/lifetimes.png
:alt: Radiative lifetimes of NO, MgH and AlH as a function of state energy.

Radiative lifetimes of NO, MgH and AlH as a function of state energy. [Zhang et al. (2024)](https://doi.org/10.1093/rasti/rzae016) · {download}`Original PDF <images/lifetime__NO_MgH_AlH.pdf>`
```

## Example: ExoMol

````{container} px-cli
**CLI - .inp**

```text
# Data source #
Database                                ExoMol
Molecule                                MgH
Isotopologue                            24Mg-1H
Dataset                                 XAB
SpeciesID                               501


# File path #
ReadPath                                /mnt/data/exomol/exomol3_data/
SavePath                                /home/jingxin/data/pyexocross/
LogFilePath                             /home/jingxin/data/pyexocross/log/MgH_ExoMol_lifetime.log    # Use None to disable log-file output


# Functions #
Conversion                              0
PartitionFunctions                      0
SpecificHeats                           0
CoolingFunctions                        0
Lifetimes                               1
OscillatorStrengths                     0
StickSpectra                            0
CrossSections                           0


# Cores and chunks #
NCPUtrans                               4
NCPUfiles                               1 
ChunkSize                               1000000


# Calculate lifetimes #
Compress(Y/N)                           Y                         # If Y, save as .states.bz2 file; otherwise, save as .states file
```
````

```{note}
If the line lists data is not in the ExoMol format, please convert your
data format into the ExoMol format at first and then compute lifetime with *PyExoCross*. \
So please read [**Conversion**](conversion.md) and write ``1`` after ``Conversion``, ``2`` after ``ConversionFormat`` and fill ``Conversion`` section.
```