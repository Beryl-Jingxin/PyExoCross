"""
Configuration management for PyExoCross.

Supports two input methods:
1. Reading from .inp configuration file
2. Direct parameter passing via function arguments
"""
import os
import re
import warnings
import numpy as np
import pandas as pd
from tabulate import tabulate

from pyexocross.base.input import inp_para, parse_TP_values
from pyexocross.base.log import normalize_verbose, parse_verbose_info
from pyexocross.base.utils import ensure_dir
from pyexocross.base.constants import *
from pyexocross.base.qn_metadata import qn_formats_for_labels

class Config:
    """
    Configuration class that manages all PyExoCross parameters.
    
    Can be initialized from an .inp file or from keyword arguments.
    """
    
    def __init__(self, inp_filepath=None, force_reload=False, **kwargs):
        """
        Initialize configuration from .inp file or keyword arguments.

        Parameters
        ----------
        inp_filepath : str, optional
            Path to .inp configuration file. If provided, parameters are read from file.
        force_reload : bool, optional
            If True, bypass cached parsed .inp parameters and re-parse the file.
            This is useful when the same .inp file is edited within a long-lived
            Python session (e.g., Jupyter). Default is False.
        **kwargs
            Direct parameter values. Used when inp_filepath is None or to override file values.
        """
        if inp_filepath is not None:
            self._load_from_file(inp_filepath, force_reload=force_reload)
            self.output = 'files'
        
        # Always call _load_from_kwargs to handle overrides and defaults.
        # If inp_filepath was provided, kwargs will override file values.
        # If inp_filepath was None, kwargs (plus defaults) will set initial values.
        if inp_filepath is None or kwargs:
            self._load_from_kwargs(**kwargs)
        
        # Store on ConfigManager so get_config() works for both pathways.
        from pyexocross.base.config_manager import ConfigManager
        ConfigManager._last_config = self
    
    def _load_from_file(self, inp_filepath, force_reload=False):
        """Load configuration from .inp file."""
        # Use ConfigManager to cache parsed configurations
        from pyexocross.base.config_manager import ConfigManager
        params = ConfigManager.get_config(inp_filepath, force_reload=force_reload)
        self._set_attributes(params)
        self.verbose = parse_verbose_info(inp_filepath)
    
    def _load_from_kwargs(self, **kwargs):
        """Load configuration from keyword arguments with defaults."""
        if 'abundance' in kwargs:
            self._api_abundance = float(kwargs['abundance'])
        elif not hasattr(self, '_api_abundance'):
            self._api_abundance = 1.0
        if not np.isfinite(self._api_abundance) or self._api_abundance < 0:
            raise ValueError('abundance must be a finite non-negative number.')
        self.abundance = self._api_abundance

        # Database info
        self.database = kwargs.get('database', getattr(self, 'database', 'ExoMol'))
        self.molecule = kwargs.get('molecule', getattr(self, 'molecule', None))
        self.isotopologue = kwargs.get('isotopologue', getattr(self, 'isotopologue', None))
        self.dataset = kwargs.get('dataset', getattr(self, 'dataset', None))
        self.atom = kwargs.get('atom', getattr(self, 'atom', None))  # For ExoAtom
        self.species_id = kwargs.get('species_id', getattr(self, 'species_id', None))
        
        # File paths
        self.read_path = kwargs.get('read_path', getattr(self, 'read_path', './'))
        self.save_path = kwargs.get('save_path', getattr(self, 'save_path', './output/'))
        self.logs_path = kwargs.get('logs_path', getattr(self, 'logs_path', './pyexocross.log'))
        self.verbose = normalize_verbose(
            kwargs.get('verbose', getattr(self, 'verbose', True))
        )
        self.output = str(kwargs.get('output', getattr(self, 'output', 'files'))).lower()
        if self.output not in ('files', 'memory', 'both'):
            raise ValueError("output must be 'files', 'memory', or 'both'.")
        self.cache = str(kwargs.get('cache', getattr(self, 'cache', 'auto'))).strip().lower()
        if self.cache not in ('auto', 'parquet', 'none'):
            raise ValueError("cache must be 'auto', 'parquet', or 'none'.")
        self.cache_dir = kwargs.get('cache_dir', getattr(self, 'cache_dir', None))
        self.max_memory = int(kwargs.get('max_memory', getattr(self, 'max_memory', 512)))
        self.refresh_cache = bool(kwargs.get('refresh', kwargs.get(
            'refresh_cache', getattr(self, 'refresh_cache', False)
        )))
        if self.max_memory < 0:
            raise ValueError('max_memory must be zero or a positive number of MB.')
        
        # Ensure directories exist
        ensure_dir(self.save_path)
        if self.logs_path:
            log_dir = os.path.dirname(self.logs_path)
            if log_dir:
                ensure_dir(log_dir + '/')
        
        # Function flags
        self.conversion = kwargs.get('conversion', getattr(self, 'conversion', 0))
        self.partition_functions = kwargs.get('partition_functions', getattr(self, 'partition_functions', 0))
        self.specific_heats = kwargs.get('specific_heats', getattr(self, 'specific_heats', 0))
        self.lifetimes = kwargs.get('lifetimes', getattr(self, 'lifetimes', 0))
        self.cooling_functions = kwargs.get('cooling_functions', getattr(self, 'cooling_functions', 0))
        self.oscillator_strengths = kwargs.get('oscillator_strengths', getattr(self, 'oscillator_strengths', 0))
        self.stick_spectra = kwargs.get('stick_spectra', getattr(self, 'stick_spectra', 0))
        self.cross_sections = kwargs.get('cross_sections', getattr(self, 'cross_sections', 0))
        # For ExoMol / ExoAtom, SpeciesID is only required for conversion
        # because HITRAN output needs molecule/isotopologue IDs.
        if (
            self.database in ('ExoMol', 'ExoAtom')
            and self.conversion == 1
            and (self.species_id is None or int(self.species_id) == 0)
        ):
            raise ValueError(
                "species_id is required when conversion is enabled for ExoMol/ExoAtom."
            )
        
        # Computational parameters
        self.ncputrans = kwargs.get('ncputrans', getattr(self, 'ncputrans', 4))
        self.ncpufiles = kwargs.get('ncpufiles', getattr(self, 'ncpufiles', 1))
        self.chunk_size = kwargs.get('chunk_size', getattr(self, 'chunk_size', 100000))
        from pyexocross.gpu.base_gpu import normalize_run_mode, normalize_gpu_backend
        if 'device' in kwargs and 'run_mode' in kwargs:
            if normalize_run_mode(kwargs['device']) != normalize_run_mode(kwargs['run_mode']):
                raise ValueError('device and run_mode must request the same CPU/GPU mode.')
        mode = kwargs.get('device', kwargs.get('run_mode', getattr(self, 'run_mode', 'CPU')))
        self.run_mode = normalize_run_mode(mode)
        self.device = self.run_mode
        self.gpu_backend = normalize_gpu_backend(kwargs.get('gpu_backend', getattr(self, 'gpu_backend', 'CUDA')))
        self.gpu_batch_lines = int(kwargs.get('gpu_batch_lines', getattr(self, 'gpu_batch_lines', 8192)))
        self.gpu_batch_grid = int(kwargs.get('gpu_batch_grid', getattr(self, 'gpu_batch_grid', 256)))
        if self.gpu_batch_lines <= 0 or self.gpu_batch_grid <= 0:
            raise ValueError("gpu_batch_lines and gpu_batch_grid must be positive integers.")
        
        # Temperature and pressure
        if 'temperatures' in kwargs:
            T_input = kwargs['temperatures']
            self.T_list = parse_TP_values(str(T_input[0])) if isinstance(T_input, (list, np.ndarray)) and len(T_input) == 1 else T_input
        elif not hasattr(self, 'T_list'):
            self.T_list = [1000]

        if 'pressures' in kwargs:
            P_input = kwargs['pressures']
            self.P_list = parse_TP_values(str(P_input[0])) if isinstance(P_input, (list, np.ndarray)) and len(P_input) == 1 else P_input
        elif not hasattr(self, 'P_list'):
            self.P_list = [1.0]
        self.pressure_unit = str(kwargs.get('pressure_unit', getattr(self, 'pressure_unit', 'atm'))).lower()
        if self.pressure_unit not in ('atm', 'bar'):
            raise ValueError("pressure_unit must be 'atm' or 'bar'.")
        
        # Wavenumber/wavelength settings
        self.wn_wl = kwargs.get('wn_wl', getattr(self, 'wn_wl', 'WN')).upper()
        self.wn_wl_unit = kwargs.get('wn_wl_unit', getattr(self, 'wn_wl_unit', 'cm-1')).lower().replace('cm^-1', 'cm-1')
        
        min_range = kwargs.get('min_range', getattr(self, 'min_wnl', 0))
        max_range = kwargs.get('max_range', getattr(self, 'max_wnl', 30000))
        
        if self.wn_wl == 'WN':
            self.min_wn = min_range
            self.max_wn = max_range
        elif self.wn_wl == 'WL':
            if min_range <= 0 or max_range <= 0:
                raise ValueError("Wavelength range values must be greater than 0.")
            if self.wn_wl_unit == 'um':
                unit_change = 1e4
            elif self.wn_wl_unit == 'nm':
                unit_change = 1e7
            else:
                raise ValueError("Please give the unit of wavelength as 'um' or 'nm'.")
            wl_bounds_as_wn = [unit_change / min_range, unit_change / max_range]
            self.min_wn = min(wl_bounds_as_wn)
            self.max_wn = max(wl_bounds_as_wn)
        else:
            raise ValueError("Please choose wavenumber or wavelength with wn_wl='WN' or wn_wl='WL'.")
        self.min_wnl = min_range
        self.max_wnl = max_range
        
        # Grid settings (n_point and bin_size are mutually exclusive)
        _n_point = kwargs.get('n_point', None)
        _bin_size = kwargs.get('bin_size', None)
        if _n_point is not None and _bin_size is not None:
            raise ValueError("Provide either n_point or bin_size, not both.")
        
        if _n_point is not None:
            self.N_point = int(_n_point)
            self.bin_size = abs(max_range - min_range) / max(self.N_point - 1, 1)
        elif _bin_size is not None:
            self.bin_size = float(_bin_size)
            self.N_point = int(abs(max_range - min_range) / self.bin_size) + 1
        elif not hasattr(self, 'N_point') or not hasattr(self, 'bin_size'):
            # Default bin size is in the selected WnWlUnit.
            self.bin_size = 0.1
            self.N_point = int(abs(max_range - min_range) / self.bin_size) + 1
        if self.wn_wl == 'WN':
            self.wn_grid = np.linspace(self.min_wn, self.max_wn, self.N_point)
        else:
            wl_grid = np.linspace(min_range, max_range, self.N_point)
            self.wn_grid = np.sort(unit_change / wl_grid)
        
        # Filters (None = disabled, float/int value = enabled)
        current_threshold = getattr(self, 'threshold', 'None')
        _threshold = kwargs.get('threshold', current_threshold if current_threshold != 'None' else None)
        self.threshold = 'None' if _threshold is None else _threshold
        
        current_unc = getattr(self, 'unc_filter', 'None')
        _unc_filter = kwargs.get('unc_filter', current_unc if current_unc != 'None' else None)
        self.unc_filter = 'None' if _unc_filter is None else _unc_filter
        
        # NLTE settings
        self.nlte_method = kwargs.get('nlte_method', getattr(self, 'nlte_method', 'L'))
        self.tvib_list = list(kwargs.get('tvib_list', getattr(self, 'tvib_list', [])))
        self.trot_list = list(kwargs.get('trot_list', getattr(self, 'trot_list', [])))
        self.vib_label = kwargs.get('vib_label', getattr(self, 'vib_label', []))
        self.rot_label = kwargs.get('rot_label', getattr(self, 'rot_label', []))
        self.nlte_path = kwargs.get('nlte_path', getattr(self, 'nlte_path', None))
        
        # Line profile (uppercase and strip 'PRO' suffix to match inp_para convention)
        _profile_raw = kwargs.get('profile', getattr(self, 'profile', 'Gaussian'))
        self.profile = _profile_raw.upper().replace('PRO', '')
        
        _abs_emi_raw = kwargs.get('abs_emi', getattr(self, 'abs_emi', 'Ab'))
        self.abs_emi = 'Ab' if _abs_emi_raw.upper().startswith('AB') else 'Em'
        
        current_cutoff = getattr(self, 'cutoff', 'None')
        _cutoff = kwargs.get('cutoff', current_cutoff if current_cutoff != 'None' else None)
        self.cutoff = 'None' if _cutoff is None else _cutoff
        
        # Predissociation: bool (new) or legacy 'Y'/'N' string
        _predissoc_default = getattr(self, 'predissoc_yn', False)
        # Convert file-loaded 'Y'/'N' to bool for default logic
        if isinstance(_predissoc_default, str):
            _predissoc_default = (_predissoc_default == 'Y')
            
        _predissoc = kwargs.get('predissociation', kwargs.get('predissoc_yn', _predissoc_default))
        if isinstance(_predissoc, bool):
            self.predissoc_yn = 'Y' if _predissoc else 'N'
        else:
            self.predissoc_yn = _predissoc
        
        # Broadening
        self.broadeners = kwargs.get('broadeners', getattr(self, 'broadeners', ['Default']))
        self.ratios = kwargs.get('ratios', getattr(self, 'ratios', [1.0]))
        self.gamma_broadening = kwargs.get(
            'gamma_broadening', getattr(self, 'gamma_broadening', [])
        )
        self.n_broadening = kwargs.get(
            'n_broadening', getattr(self, 'n_broadening', [])
        )
        self._validate_broadening()
        
        # Set data_info based on database
        if self.database == 'ExoAtom':
            if self.atom is None:
                raise ValueError("atom must be specified for ExoAtom database")
            self.data_info = [self.atom, self.dataset]
        else:
            if self.molecule is None or self.isotopologue is None:
                raise ValueError("molecule and isotopologue must be specified")
            if self.database == 'ExoMolHR':
                self.data_info = [self.molecule, self.isotopologue, self.dataset]
            else:
                if self.dataset is None:
                    raise ValueError("molecule, isotopologue, and dataset must be specified")
                self.data_info = [self.molecule, self.isotopologue, self.dataset]
        
        # Set defaults for other parameters
        self._set_defaults(**kwargs)
        
        # Automatic QN aliasing for Class 1 HITRAN/HITEMP molecules to avoid 'v' collision
        if self.database in ('HITRAN', 'HITEMP'):
            class1_molecules = ['CO','HF','HCl','HBr','HI','N2','NO+','NO_p','H2','CS', 'O2','NO','OH','ClO','SO','S2']
            if self.molecule in class1_molecules:
                if hasattr(self, 'global_qn_label_list'):
                    self.global_qn_label_list = ['v1' if x == 'v' else x for x in self.global_qn_label_list]
                if hasattr(self, 'qnslabel_list'):
                    self.qnslabel_list = ['v1' if x == 'v' else x for x in self.qnslabel_list]
                if hasattr(self, 'qns_label'):
                    self.qns_label = ['v1' if x == 'v' else x for x in self.qns_label]
                if hasattr(self, 'qns_filter') and isinstance(self.qns_filter, list):
                    new_qns_filter = []
                    for qf in self.qns_filter:
                        if qf.startswith('v['):
                            new_qns_filter.append('v1[' + qf[2:])
                        elif qf == 'v':
                            new_qns_filter.append('v1')
                        else:
                            new_qns_filter.append(qf)
                    self.qns_filter = new_qns_filter
        
        # Resolve database-specific metadata from definition files
        self._resolve_metadata()
        
        # NLTE mesh grid alignment (matching inp_para logic)
        if self.nlte_method == 'T':
            # Two-temperature NLTE: align Tvib_list x Trot_list
            if len(self.tvib_list) == 1 and len(self.trot_list) > 1:
                self.tvib_list = self.tvib_list * len(self.trot_list)
            elif len(self.tvib_list) > 1 and len(self.trot_list) == 1:
                self.trot_list = self.trot_list * len(self.tvib_list)
            elif len(self.tvib_list) > 1 and len(self.trot_list) > 1:
                grid_v, grid_r = np.meshgrid(self.tvib_list, self.trot_list, indexing='ij')
                self.tvib_list = grid_v.ravel().tolist()
                self.trot_list = grid_r.ravel().tolist()
            self.lte_nlte = '__2T-nlte'
        elif self.nlte_method == 'D':
            # Density NLTE uses only user-supplied vibrational weights and Trot.
            if not self.nlte_path:
                raise ValueError("nlte_path is required for NLTE method 'D'")
            self.vib_label = []
            self.rot_label = []
            self.tvib_list = []
            self.T_list = []
            self.lte_nlte = '__nvib-nlte'
        elif self.nlte_method == 'P':
            # Population NLTE: requires nlte_path; no extra temperature lists
            if not self.nlte_path:
                raise ValueError("nlte_path is required for NLTE method 'P'")
            self.vib_label = []
            self.rot_label = []
            self.tvib_list = []
            self.trot_list = []
            self.lte_nlte = '__pop-nlte'
        else:
            self.lte_nlte = ''
        
        # Derive photo suffix from predissoc_yn
        self.photo = '__photo' if self.predissoc_yn == 'Y' else ''
    
    def _set_defaults(self, **kwargs):
        """Set default values for parameters not specified, with kwargs overrides."""
        # Conversion defaults
        self.conversion_format = kwargs.get('conversion_format', getattr(self, 'conversion_format', 'None'))
        self.conversion_min_freq = kwargs.get('conversion_min_freq', getattr(self, 'conversion_min_freq', 0))
        self.conversion_max_freq = kwargs.get('conversion_max_freq', getattr(self, 'conversion_max_freq', 1e10))
        
        curr_conv_unc = getattr(self, 'conversion_unc', 'None')
        _conv_unc = kwargs.get('conversion_unc', curr_conv_unc if curr_conv_unc != 'None' else None)
        self.conversion_unc = 'None' if _conv_unc is None else _conv_unc
        
        curr_conv_thr = getattr(self, 'conversion_threshold', 'None')
        _conv_thr = kwargs.get('conversion_threshold', curr_conv_thr if curr_conv_thr != 'None' else None)
        self.conversion_threshold = 'None' if _conv_thr is None else _conv_thr
        
        self.global_qn_label_list = kwargs.get('global_qn_label_list', getattr(self, 'global_qn_label_list', []))
        self.global_qn_format_list = kwargs.get('global_qn_format_list', getattr(self, 'global_qn_format_list', []))
        self.local_qn_label_list = kwargs.get('local_qn_label_list', getattr(self, 'local_qn_label_list', []))
        self.local_qn_format_list = kwargs.get('local_qn_format_list', getattr(self, 'local_qn_format_list', []))
        
        # Partition function defaults
        self.ntemp = kwargs.get('ntemp', getattr(self, 'ntemp', 1))
        self.tmax = kwargs.get('tmax', getattr(self, 'tmax', 5000))
        
        # Compress: bool (new) or legacy 'Y'/'N' string
        _compress_default = getattr(self, 'compress_yn', False)
        if isinstance(_compress_default, str):
             _compress_default = (_compress_default == 'Y')
             
        _compress = kwargs.get('compress', kwargs.get('compress_yn', _compress_default))
        if isinstance(_compress, bool):
            self.compress_yn = 'Y' if _compress else 'N'
        else:
            self.compress_yn = _compress

        self.gf_or_f = kwargs.get('gf_or_f', getattr(self, 'gf_or_f', 'f'))
        self.lte_nlte = ''
        self.photo = ''
        self.qnslabel_list = kwargs.get('qnslabel_list', getattr(self, 'qnslabel_list', []))
        self.qnsformat_list = kwargs.get('qnsformat_list', getattr(self, 'qnsformat_list', []))
        
        # QN Filter logic
        _qns_filter_raw = kwargs.get('qns_filter', None)
        
        if _qns_filter_raw is not None:
            # Explicit kwarg provided
            if isinstance(_qns_filter_raw, dict) and _qns_filter_raw:
                # Dict-based
                self.qns_label = list(_qns_filter_raw.keys())
                self.qns_value = [v if v else [''] for v in _qns_filter_raw.values()]
                self.qns_format = [
                    self.qnsformat_list[self.qnslabel_list.index(label)]
                    for label in self.qns_label
                    if label in self.qnslabel_list
                ]
                self.qns_filter = [
                    f"{label}[{';'.join(vals)}]" if vals != [''] else label
                    for label, vals in zip(self.qns_label, self.qns_value)
                ]
            else:
                # Legacy list provided in kwargs
                self.qns_label = kwargs.get('qns_label', [])
                self.qns_value = kwargs.get('qns_value', [])
                self.qns_format = kwargs.get('qns_format', [])
                self.qns_filter = _qns_filter_raw
        elif not hasattr(self, 'qns_filter'):
            # Not in kwargs, not in self -> default empty
            self.qns_label = []
            self.qns_value = []
            self.qns_format = []
            self.qns_filter = []
        # else: use existing self.qns_filter from file

        # Doppler HWHM
        _alpha = kwargs.get('alpha_hwhm', getattr(self, 'alpha_hwhm', None))
        # Prioritize doppler_hwhm_yn if explicitly passed, else check alpha value
        if kwargs.get('doppler_hwhm_yn') is not None:
            self.doppler_hwhm_yn = kwargs['doppler_hwhm_yn']
            self.alpha_hwhm = float(_alpha) if _alpha is not None else 3.0
        elif hasattr(self, 'doppler_hwhm_yn') and 'alpha_hwhm' not in kwargs:
             # Keep file setting if alpha not overridden
             pass
        elif _alpha is None:
            self.doppler_hwhm_yn = 'N'
            self.alpha_hwhm = 3.0
        else:
            self.doppler_hwhm_yn = 'Y'
            self.alpha_hwhm = float(_alpha)
        
        # Lorentzian HWHM
        _gamma = kwargs.get('gamma_hwhm', getattr(self, 'gamma_hwhm', None))
        if kwargs.get('lorentzian_hwhm_yn') is not None:
            self.lorentzian_hwhm_yn = kwargs['lorentzian_hwhm_yn']
            self.gamma_hwhm = float(_gamma) if _gamma is not None else 0.5
        elif hasattr(self, 'lorentzian_hwhm_yn') and 'gamma_hwhm' not in kwargs:
             pass
        elif _gamma is None:
            self.lorentzian_hwhm_yn = 'N'
            self.gamma_hwhm = 0.5
        else:
            self.lorentzian_hwhm_yn = 'Y'
            self.gamma_hwhm = float(_gamma)
            
        self.alpha_hwhm_colid = kwargs.get('alpha_hwhm_colid', getattr(self, 'alpha_hwhm_colid', None))
        self.gamma_hwhm_colid = kwargs.get('gamma_hwhm_colid', getattr(self, 'gamma_hwhm_colid', None))
        
        # Database-specific defaults (will be overridden by _resolve_metadata)
        if not hasattr(self, 'species_id') or self.species_id is None:
            self.species_id = 0
        self.species_main_id = getattr(self, 'species_main_id', 0)
        self.species_sub_id = getattr(self, 'species_sub_id', 0)
        self.abundance = getattr(self, 'abundance', 1.0)
        self.mass = getattr(self, 'mass', 1.0)
        self.states_col = getattr(self, 'states_col', [])
        self.states_fmt = getattr(self, 'states_fmt', [])
        self.check_uncertainty = getattr(self, 'check_uncertainty', False)
        self.check_lifetime = getattr(self, 'check_lifetime', False)
        self.check_gfactor = getattr(self, 'check_gfactor', False)
        self.check_predissoc = getattr(self, 'check_predissoc', False)
        
        # Plotting defaults
        # Oscillator Strength
        if 'plot_oscillator_strength' in kwargs:
            self.plot_oscillator_strength_yn = 'Y' if kwargs['plot_oscillator_strength'] else 'N'
        elif 'plot_oscillator_strength_yn' in kwargs:
            self.plot_oscillator_strength_yn = kwargs['plot_oscillator_strength_yn']
        elif not hasattr(self, 'plot_oscillator_strength_yn'):
            self.plot_oscillator_strength_yn = 'N'

        self.plot_oscillator_strength_method = kwargs.get('plot_oscillator_strength_method', getattr(self, 'plot_oscillator_strength_method', 'log')).upper()
        self.plot_oscillator_strength_wn_wl = kwargs.get('plot_oscillator_strength_wn_wl', getattr(self, 'plot_oscillator_strength_wn_wl', 'WN')).upper()
        self.plot_oscillator_strength_unit = kwargs.get('plot_oscillator_strength_unit', getattr(self, 'plot_oscillator_strength_unit', 'cm-1')).lower()
        self.limit_yaxis_os = kwargs.get('limit_yaxis_os', getattr(self, 'limit_yaxis_os', 1e-30))
        
        # Stick Spectra
        if 'plot_stick_spectra' in kwargs:
            self.plot_stick_spectra_yn = 'Y' if kwargs['plot_stick_spectra'] else 'N'
        elif 'plot_stick_spectra_yn' in kwargs:
            self.plot_stick_spectra_yn = kwargs['plot_stick_spectra_yn']
        elif not hasattr(self, 'plot_stick_spectra_yn'):
            self.plot_stick_spectra_yn = 'N'
            
        self.plot_stick_spectra_method = kwargs.get('plot_stick_spectra_method', getattr(self, 'plot_stick_spectra_method', 'log')).upper()
        self.plot_stick_spectra_wn_wl = kwargs.get('plot_stick_spectra_wn_wl', getattr(self, 'plot_stick_spectra_wn_wl', 'WN')).upper()
        self.plot_stick_spectra_unit = kwargs.get('plot_stick_spectra_unit', getattr(self, 'plot_stick_spectra_unit', 'cm-1')).lower()
        self.limit_yaxis_stick_spectra = kwargs.get('limit_yaxis_stick_spectra', getattr(self, 'limit_yaxis_stick_spectra', 1e-30))
        
        # Cross Section
        if 'plot_cross_section' in kwargs:
            self.plot_cross_section_yn = 'Y' if kwargs['plot_cross_section'] else 'N'
        elif 'plot_cross_section_yn' in kwargs:
            self.plot_cross_section_yn = kwargs['plot_cross_section_yn']
        elif not hasattr(self, 'plot_cross_section_yn'):
            self.plot_cross_section_yn = 'N'

        self.plot_cross_section_method = kwargs.get('plot_cross_section_method', getattr(self, 'plot_cross_section_method', 'log')).upper()
        self.plot_cross_section_wn_wl = kwargs.get('plot_cross_section_wn_wl', getattr(self, 'plot_cross_section_wn_wl', 'WN')).upper()
        self.plot_cross_section_unit = kwargs.get('plot_cross_section_unit', getattr(self, 'plot_cross_section_unit', 'cm-1')).lower()
        self.limit_yaxis_xsec = kwargs.get('limit_yaxis_xsec', getattr(self, 'limit_yaxis_xsec', 1e-30))
    
    def _resolve_metadata(self):
        """Resolve database-specific metadata from definition files."""
        from pyexocross.api._resolve import resolve_database_metadata
        # Preserve already-parsed IDs (from inp_para) when available.
        current_species_main_id = getattr(self, 'species_main_id', 0)
        current_species_sub_id = getattr(self, 'species_sub_id', 0)
        meta = resolve_database_metadata(
            database=self.database,
            read_path=self.read_path,
            data_info=self.data_info,
            species_id=self.species_id,
        )
        self.states_col = meta['states_col']
        self.states_fmt = meta['states_fmt']
        self.check_uncertainty = meta['check_uncertainty']
        self.check_lifetime = meta['check_lifetime']
        self.check_gfactor = meta['check_gfactor']
        self.check_predissoc = meta['check_predissoc']
        if not getattr(self, 'qnslabel_list', []):
            self.qnslabel_list = meta.get('qnslabel_list', [])
        if not getattr(self, 'qnsformat_list', []):
            self.qnsformat_list = meta.get('qnsformat_list', [])
        if getattr(self, 'qns_label', []) and not getattr(self, 'qns_format', []):
            self.qns_format = qn_formats_for_labels(
                self.qns_label,
                self.qnslabel_list,
                self.qnsformat_list,
                self.states_col,
                self.states_fmt,
            )
        if getattr(self, 'global_qn_label_list', []) and len(getattr(self, 'global_qn_format_list', [])) != len(self.global_qn_label_list):
            self.global_qn_format_list = qn_formats_for_labels(
                self.global_qn_label_list,
                self.qnslabel_list,
                self.qnsformat_list,
                self.states_col,
                self.states_fmt,
            )
        if getattr(self, 'local_qn_label_list', []) and len(getattr(self, 'local_qn_format_list', [])) != len(self.local_qn_label_list):
            self.local_qn_format_list = qn_formats_for_labels(
                self.local_qn_label_list,
                self.qnslabel_list,
                self.qnsformat_list,
                self.states_col,
                self.states_fmt,
            )
        if self.database == 'ExoMolHR':
            self.dataset = meta.get('dataset', self.dataset)
            self.data_info = [self.molecule, self.isotopologue, self.dataset]
        resolved_species_main_id = meta['species_main_id']
        resolved_species_sub_id = meta['species_sub_id']
        # For ExoMol/ExoAtom, keep non-zero IDs that were already parsed from
        # inp_para(). If resolver returns zeros, do not overwrite valid values.
        if self.database in ('ExoMol', 'ExoAtom', 'ExoMolHR'):
            if current_species_main_id and current_species_sub_id and not (resolved_species_main_id or resolved_species_sub_id):
                self.species_main_id = current_species_main_id
                self.species_sub_id = current_species_sub_id
            else:
                self.species_main_id = resolved_species_main_id
                self.species_sub_id = resolved_species_sub_id
        else:
            self.species_main_id = resolved_species_main_id
            self.species_sub_id = resolved_species_sub_id
        self.abundance = getattr(self, '_api_abundance', meta['abundance'])
        self.mass = meta['mass']
    
    def _set_attributes(self, params):
        """Set attributes from parsed parameters tuple."""
        # Backward compatibility: older cached tuples do not contain
        # run_mode / gpu_backend / gpu_batch_lines / gpu_batch_grid.
        if len(params) == 94:
            params = list(params)
            params[16:16] = ['CPU', 'AUTO', 8192, 256]
            params = tuple(params)
        elif len(params) == 97:
            params = list(params)
            params[17:17] = ['AUTO']
            params = tuple(params)
        if len(params) == 98:
            params = list(params)
            params[35:35] = [[], []]
            params = tuple(params)

        # Unpack all parameters (matching inp_para return structure)
        (self.database, self.data_info, self.read_path, self.save_path, self.logs_path, self.cache,
         self.conversion, self.partition_functions, self.specific_heats, self.cooling_functions,
         self.lifetimes, self.oscillator_strengths, self.stick_spectra, self.cross_sections,
         self.ncputrans, self.ncpufiles, self.chunk_size,
         self.run_mode, self.gpu_backend, self.gpu_batch_lines, self.gpu_batch_grid,
         self.conversion_format, self.conversion_min_freq, self.conversion_max_freq,
         self.conversion_unc, self.conversion_threshold,
         self.global_qn_label_list, self.global_qn_format_list,
         self.local_qn_label_list, self.local_qn_format_list,
         self.ntemp, self.tmax, self.compress_yn, self.gf_or_f,
         self.broadeners, self.ratios, self.gamma_broadening, self.n_broadening,
         self.T_list, self.P_list, self.pressure_unit,
         self.wn_wl, self.wn_wl_unit, self.min_wnl, self.max_wnl,
         self.min_wn, self.max_wn, self.N_point, self.bin_size, self.wn_grid,
         self.predissoc_yn, self.photo, self.cutoff, self.threshold, self.unc_filter,
         self.nlte_method, self.nlte_path, self.lte_nlte,
         self.qnslabel_list, self.qnsformat_list, self.qns_label, self.qns_value,
         self.qns_format, self.qns_filter,
         self.doppler_hwhm_yn, self.lorentzian_hwhm_yn,
         self.alpha_hwhm, self.gamma_hwhm, self.alpha_hwhm_colid, self.gamma_hwhm_colid,
         self.abs_emi, self.profile,
         self.species_id, self.species_main_id, self.species_sub_id, self.abundance, self.mass,
         self.states_col, self.states_fmt,
         self.check_uncertainty, self.check_lifetime, self.check_gfactor, self.check_predissoc,
         self.plot_oscillator_strength_yn, self.plot_oscillator_strength_method,
         self.plot_oscillator_strength_wn_wl, self.plot_oscillator_strength_unit, self.limit_yaxis_os,
         self.plot_stick_spectra_yn, self.plot_stick_spectra_method,
         self.plot_stick_spectra_wn_wl, self.plot_stick_spectra_unit, self.limit_yaxis_stick_spectra,
         self.tvib_list, self.trot_list, self.vib_label, self.rot_label,
         self.plot_cross_section_yn, self.plot_cross_section_method,
         self.plot_cross_section_wn_wl, self.plot_cross_section_unit, self.limit_yaxis_xsec) = params
        if self.database == 'ExoAtom':
            self.atom, self.dataset = self.data_info
        else:
            self.molecule, self.isotopologue, self.dataset = self.data_info
        self._validate_broadening()
        self.device = self.run_mode
        self.cache_dir = None
        self.max_memory = 512
        self.refresh_cache = False
    
    def to_globals(self):
        """
        Set global variables from configuration.
        
        This is used to make configuration available to legacy code that uses
        global variables. Sets variables in the core module's globals.
        """
        from pyexocross.base.config_manager import ConfigManager
        ConfigManager._last_config = self

        import sys
        import pyexocross.core as core_module
        
        # Map all attributes to legacy global variable names
        globals_map = {
            'database': 'database',
            'data_info': 'data_info',
            'read_path': 'read_path',
            'save_path': 'save_path',
            'logs_path': 'logs_path',
            'conversion': 'Conversion',
            'partition_functions': 'PartitionFunctions',
            'specific_heats': 'SpecificHeats',
            'lifetimes': 'Lifetimes',
            'cooling_functions': 'CoolingFunctions',
            'oscillator_strengths': 'OscillatorStrengths',
            'stick_spectra': 'StickSpectra',
            'cross_sections': 'CrossSections',
            'ncputrans': 'ncputrans',
            'ncpufiles': 'ncpufiles',
            'chunk_size': 'chunk_size',
            'run_mode': 'run_mode',
            'device': 'device',
            'gpu_backend': 'gpu_backend',
            'gpu_batch_lines': 'gpu_batch_lines',
            'gpu_batch_grid': 'gpu_batch_grid',
            'conversion_format': 'ConversionFormat',
            'conversion_min_freq': 'ConversionMinFreq',
            'conversion_max_freq': 'ConversionMaxFreq',
            'conversion_unc': 'ConversionUnc',
            'conversion_threshold': 'ConversionThreshold',
            'global_qn_label_list': 'GlobalQNLabel_list',
            'global_qn_format_list': 'GlobalQNFormat_list',
            'local_qn_label_list': 'LocalQNLabel_list',
            'local_qn_format_list': 'LocalQNFormat_list',
            'ntemp': 'Ntemp',
            'tmax': 'Tmax',
            'compress_yn': 'CompressYN',
            'gf_or_f': 'gfORf',
            'broadeners': 'broadeners',
            'ratios': 'ratios',
            'gamma_broadening': 'gamma_broadening',
            'n_broadening': 'n_broadening',
            'T_list': 'T_list',
            'P_list': 'P_list',
            'pressure_unit': 'pressure_unit',
            'wn_wl': 'wn_wl',
            'wn_wl_unit': 'wn_wl_unit',
            'min_wnl': 'min_wnl',
            'max_wnl': 'max_wnl',
            'min_wn': 'min_wn',
            'max_wn': 'max_wn',
            'N_point': 'N_point',
            'bin_size': 'bin_size',
            'wn_grid': 'wn_grid',
            'predissoc_yn': 'predissocYN',
            'photo': 'photo',
            'cutoff': 'cutoff',
            'threshold': 'threshold',
            'unc_filter': 'UncFilter',
            'nlte_method': 'NLTEMethod',
            'nlte_path': 'NLTEPath',
            'lte_nlte': 'LTE_NLTE',
            'qnslabel_list': 'QNslabel_list',
            'qnsformat_list': 'QNsformat_list',
            'qns_label': 'QNs_label',
            'qns_value': 'QNs_value',
            'qns_format': 'QNs_format',
            'qns_filter': 'QNsFilter',
            'doppler_hwhm_yn': 'DopplerHWHMYN',
            'lorentzian_hwhm_yn': 'LorentzianHWHMYN',
            'alpha_hwhm': 'alpha_HWHM',
            'gamma_hwhm': 'gamma_HWHM',
            'alpha_hwhm_colid': 'alpha_hwhm_colid',
            'gamma_hwhm_colid': 'gamma_hwhm_colid',
            'abs_emi': 'abs_emi',
            'profile': 'profile',
            'species_id': 'species_id',
            'species_main_id': 'species_main_id',
            'species_sub_id': 'species_sub_id',
            'abundance': 'abundance',
            'mass': 'mass',
            'states_col': 'states_col',
            'states_fmt': 'states_fmt',
            'check_uncertainty': 'check_uncertainty',
            'check_lifetime': 'check_lifetime',
            'check_gfactor': 'check_gfactor',
            'check_predissoc': 'check_predissoc',
            'plot_oscillator_strength_yn': 'PlotOscillatorStrengthYN',
            'plot_oscillator_strength_method': 'PlotOscillatorStrengthMethod',
            'plot_oscillator_strength_wn_wl': 'PlotOscillatorStrengthWnWl',
            'plot_oscillator_strength_unit': 'PlotOscillatorStrengthUnit',
            'limit_yaxis_os': 'limitYaxisOS',
            'plot_stick_spectra_yn': 'PlotStickSpectraYN',
            'plot_stick_spectra_method': 'PlotStickSpectraMethod',
            'plot_stick_spectra_wn_wl': 'PlotStickSpectraWnWl',
            'plot_stick_spectra_unit': 'PlotStickSpectraUnit',
            'limit_yaxis_stick_spectra': 'limitYaxisStickSpectra',
            'tvib_list': 'Tvib_list',
            'trot_list': 'Trot_list',
            'vib_label': 'vib_label',
            'rot_label': 'rot_label',
            'plot_cross_section_yn': 'PlotCrossSectionYN',
            'plot_cross_section_method': 'PlotCrossSectionMethod',
            'plot_cross_section_wn_wl': 'PlotCrossSectionWnWl',
            'plot_cross_section_unit': 'PlotCrossSectionUnit',
            'limit_yaxis_xsec': 'limitYaxisXsec',
        }
        
        # Set variables in core module's globals
        for attr_name, legacy_name in globals_map.items():
            if hasattr(self, attr_name):
                value = getattr(self, attr_name)
                setattr(core_module, legacy_name, value)
                # Also set in sys.modules['__main__'] if it exists
                if '__main__' in sys.modules:
                    setattr(sys.modules['__main__'], legacy_name, value)
        
        # Also update src.base.input module-level attributes that other
        # modules access dynamically (e.g. hitran_qn.py).
        try:
            import pyexocross.base.input as _input_mod
            _qn_attrs = {
                'global_qn_label_list': 'GlobalQNLabel_list',
                'global_qn_format_list': 'GlobalQNFormat_list',
                'local_qn_label_list': 'LocalQNLabel_list',
                'local_qn_format_list': 'LocalQNFormat_list',
            }
            for attr_name, mod_name in _qn_attrs.items():
                if hasattr(self, attr_name):
                    setattr(_input_mod, mod_name, getattr(self, attr_name))
        except ImportError:
            pass
        
        # Refresh module-level variables in source modules that cache
        # get_config() results at import time.  Without this, a second
        # px.run() call would use stale values for database, profile,
        # DopplerHWHMYN, LorentzianHWHMYN, predissocYN, and check_predissoc.
        _stale_var_map = {
            'DopplerHWHMYN': self.doppler_hwhm_yn,
            'LorentzianHWHMYN': self.lorentzian_hwhm_yn,
            'database': self.database,
            'predissocYN': self.predissoc_yn,
            'check_predissoc': self.check_predissoc,
            'profile': self.profile,
        }
        _stale_modules = [
            'pyexocross.calculation.calcualte_line_profile',
            'pyexocross.save.hitran.hitran_cross_section',
            'pyexocross.save.hitran.hitran_stick_spectra_cross_section',
        ]
        for _mod_name in _stale_modules:
            if _mod_name in sys.modules:
                _mod = sys.modules[_mod_name]
                for _var, _val in _stale_var_map.items():
                    setattr(_mod, _var, _val)
    
    def _to_legacy_name(self, key):
        """Convert config attribute name to legacy global variable name."""
        name_map = {
            'conversion': 'Conversion',
            'partition_functions': 'PartitionFunctions',
            'specific_heats': 'SpecificHeats',
            'lifetimes': 'Lifetimes',
            'cooling_functions': 'CoolingFunctions',
            'oscillator_strengths': 'OscillatorStrengths',
            'stick_spectra': 'StickSpectra',
            'cross_sections': 'CrossSections',
            'ncputrans': 'ncputrans',
            'ncpufiles': 'ncpufiles',
            'chunk_size': 'chunk_size',
            'run_mode': 'run_mode',
            'device': 'device',
            'gpu_backend': 'gpu_backend',
            'gpu_batch_lines': 'gpu_batch_lines',
            'gpu_batch_grid': 'gpu_batch_grid',
            'conversion_format': 'ConversionFormat',
            'conversion_min_freq': 'ConversionMinFreq',
            'conversion_max_freq': 'ConversionMaxFreq',
            'conversion_unc': 'ConversionUnc',
            'conversion_threshold': 'ConversionThreshold',
            'global_qn_label_list': 'GlobalQNLabel_list',
            'global_qn_format_list': 'GlobalQNFormat_list',
            'local_qn_label_list': 'LocalQNLabel_list',
            'local_qn_format_list': 'LocalQNFormat_list',
            'ntemp': 'Ntemp',
            'tmax': 'Tmax',
            'compress_yn': 'CompressYN',
            'gf_or_f': 'gfORf',
            'broadeners': 'broadeners',
            'ratios': 'ratios',
            'gamma_broadening': 'gamma_broadening',
            'n_broadening': 'n_broadening',
            'T_list': 'T_list',
            'P_list': 'P_list',
            'wn_wl': 'wn_wl',
            'wn_wl_unit': 'wn_wl_unit',
            'min_wnl': 'min_wnl',
            'max_wnl': 'max_wnl',
            'min_wn': 'min_wn',
            'max_wn': 'max_wn',
            'N_point': 'N_point',
            'bin_size': 'bin_size',
            'wn_grid': 'wn_grid',
            'predissoc_yn': 'predissocYN',
            'photo': 'photo',
            'cutoff': 'cutoff',
            'threshold': 'threshold',
            'unc_filter': 'UncFilter',
            'nlte_method': 'NLTEMethod',
            'nlte_path': 'NLTEPath',
            'lte_nlte': 'LTE_NLTE',
            'qnslabel_list': 'QNslabel_list',
            'qnsformat_list': 'QNsformat_list',
            'qns_label': 'QNs_label',
            'qns_value': 'QNs_value',
            'qns_format': 'QNs_format',
            'qns_filter': 'QNsFilter',
            'doppler_hwhm_yn': 'DopplerHWHMYN',
            'lorentzian_hwhm_yn': 'LorentzianHWHMYN',
            'alpha_hwhm': 'alpha_HWHM',
            'gamma_hwhm': 'gamma_HWHM',
            'alpha_hwhm_colid': 'alpha_hwhm_colid',
            'gamma_hwhm_colid': 'gamma_hwhm_colid',
            'abs_emi': 'abs_emi',
            'profile': 'profile',
            'species_id': 'species_id',
            'species_main_id': 'species_main_id',
            'species_sub_id': 'species_sub_id',
            'abundance': 'abundance',
            'mass': 'mass',
            'states_col': 'states_col',
            'states_fmt': 'states_fmt',
            'check_uncertainty': 'check_uncertainty',
            'check_lifetime': 'check_lifetime',
            'check_gfactor': 'check_gfactor',
            'check_predissoc': 'check_predissoc',
            'plot_oscillator_strength_yn': 'PlotOscillatorStrengthYN',
            'plot_oscillator_strength_method': 'PlotOscillatorStrengthMethod',
            'plot_oscillator_strength_wn_wl': 'PlotOscillatorStrengthWnWl',
            'plot_oscillator_strength_unit': 'PlotOscillatorStrengthUnit',
            'limit_yaxis_os': 'limitYaxisOS',
            'plot_stick_spectra_yn': 'PlotStickSpectraYN',
            'plot_stick_spectra_method': 'PlotStickSpectraMethod',
            'plot_stick_spectra_wn_wl': 'PlotStickSpectraWnWl',
            'plot_stick_spectra_unit': 'PlotStickSpectraUnit',
            'limit_yaxis_stick_spectra': 'limitYaxisStickSpectra',
            'tvib_list': 'Tvib_list',
            'trot_list': 'Trot_list',
            'vib_label': 'vib_label',
            'rot_label': 'rot_label',
            'plot_cross_section_yn': 'PlotCrossSectionYN',
            'plot_cross_section_method': 'PlotCrossSectionMethod',
            'plot_cross_section_wn_wl': 'PlotCrossSectionWnWl',
            'plot_cross_section_unit': 'PlotCrossSectionUnit',
            'limit_yaxis_xsec': 'limitYaxisXsec',
        }
        return name_map.get(key, key)

    def _validate_broadening(self):
        """Validate custom pressure-broadening parameters."""
        def as_list(value):
            if value is None:
                return []
            if np.isscalar(value):
                return [value]
            return list(value)

        self.broadeners = list(self.broadeners)
        self.ratios = [float(value) for value in self.ratios]
        gamma = as_list(self.gamma_broadening)
        exponent = as_list(self.n_broadening)
        if bool(gamma) != bool(exponent):
            raise ValueError(
                "gamma_broadening and n_broadening must be provided together."
            )
        expected = len(self.broadeners)
        if len(self.ratios) != expected:
            raise ValueError("broadeners and ratios must have the same length.")
        if gamma and (len(gamma) != expected or len(exponent) != expected):
            raise ValueError(
                "broadeners, ratios, gamma_broadening, and n_broadening "
                "must have the same length."
            )
        self.gamma_broadening = [float(value) for value in gamma]
        self.n_broadening = [float(value) for value in exponent]
