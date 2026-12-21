"""
PyExoCross: A Python package for calculating molecular cross sections and spectra.

PyExoCross provides tools for calculating absorption/emission cross sections,
stick spectra, partition functions, and other molecular properties from ExoMol,
ExoAtom, HITRAN, and HITEMP databases.

Recommended import convention::

    import pyexocross as px

Quick start::

    # Run all functions from an .inp file (equivalent to CLI)
    px.run('/path/to/config.inp')

    # Or call individual functions with keyword arguments
    px.cross_sections(database='ExoMol', molecule='MgH', ...)

Functions
---------
- ``px.run(inp_filepath)``                  -- Run all functions from .inp file
- ``px.load(...)``                          -- Load reusable ExoMol/ExoAtom data
- ``px.conversion(...)``                    -- Format conversion
- ``px.partition_functions(...)``           -- Partition functions
- ``px.specific_heats(...)``                -- Specific heats
- ``px.cooling_functions(...)``             -- Cooling functions
- ``px.lifetimes(...)``                     -- Radiative lifetimes
- ``px.oscillator_strengths(...)``          -- Oscillator strengths
- ``px.stick_spectra(...)``                 -- Stick spectra
- ``px.cross_sections(...)``                -- Cross sections
- ``px.stick_spectra_cross_section(...)``   -- Stick spectra and Cross section calculation simultaneously
- ``px.download(...)``                      -- Download database files
- ``px.download_exomol(...)``               -- Download ExoMol line list files
"""

__version__ = "1.1.23"

from pyexocross.api import (
    # Run from .inp file
    run,
    help,
    # Logging reset
    close_logging,
    # Primary API (snake_case plurals)
    load,
    load_data,
    conversion,
    partition_functions,
    specific_heats,
    cooling_functions,
    lifetimes,
    oscillator_strengths,
    stick_spectra,
    cross_sections,
    stick_spectra_cross_section,
    # Legacy aliases kept for backward compatibility
    convert_exomol_to_hitran,
    convert_exomolhr_to_hitran,
    convert_exoatom_to_hitran,
    convert_hitran_to_exomol,
    partition_function,
    specific_heat,
    lifetime,
    cooling_function,
    oscillator_strength,
    stick_spectra,
    cross_section,
    stick_spectra_cross_section,
)
from pyexocross.base.result import Condition, Parameters, Result
from pyexocross.download import (
    download,
    download_exoatom,
    download_exomol,
    download_exomolhr,
    download_hitran,
    get_exoatom_urls,
    get_exomol_urls,
    get_exomolhr_urls,
    get_hitran_targets,
)

from . import opacity

__all__ = [
    'opacity',
    # Run from .inp
    'run',
    'help',
    # Primary API
    'load',
    'load_data',
    'conversion',
    'partition_functions',
    'specific_heats',
    'cooling_functions',
    'lifetimes',
    'oscillator_strengths',
    'stick_spectra',
    'cross_sections',
    'stick_spectra_cross_section',
    # Legacy aliases
    'convert_exomol_to_hitran',
    'convert_exomolhr_to_hitran',
    'convert_exoatom_to_hitran',
    'convert_hitran_to_exomol',
    'partition_function',
    'specific_heat',
    'lifetime',
    'cooling_function',
    'oscillator_strength',
    'stick_spectra',
    'cross_section',
    'stick_spectra_cross_section',
    'download',
    'download_exoatom',
    'download_exomol',
    'download_exomolhr',
    'download_hitran',
    'get_exoatom_urls',
    'get_exomol_urls',
    'get_exomolhr_urls',
    'get_hitran_targets',
]
