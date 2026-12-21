"""
Command-line interface for PyExoCross.
"""
import argparse
import multiprocessing as mp
import concurrent.futures as cf
import sys
from pyexocross.api import run
from pyexocross.base.log import output_context, parse_verbose_info


def main():
    """
    Main CLI entry point.
    """
    parser = argparse.ArgumentParser(
        description='PyExoCross: Calculate molecular cross sections and spectra',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Using .inp file
  pyexocross -p config.inp
  
  # Using Python API
  python -c "import pyexocross as pe; pe.stick_spectra(database='ExoMol', ...)"
        """
    )
    parser.add_argument(
        '-p', '--path',
        type=str,
        metavar='PATH',
        required=True,
        help='Path to .inp configuration file'
    )
    
    args = parser.parse_args()
    try:
        mp.set_start_method('fork')
    except (RuntimeError, ValueError):
        pass
    if sys.platform == 'darwin':
        cf.ProcessPoolExecutor = cf.ThreadPoolExecutor
    
    try:
        verbose = parse_verbose_info(args.path)
        result = run(args.path, force_reload=True, verbose=verbose)
        with output_context(verbose):
            if result is not None:
                print(f'Opacity table: {result}')
            print('Done!')
    except Exception as e:
        print(f'Error: {e}', file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()
