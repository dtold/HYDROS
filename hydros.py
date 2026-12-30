#!/usr/bin/env python3
"""Public Python interface and command line entry point for HYDROS."""
from src.dispersion import Plasma, Root, dispersion_map, matrix, solve
from src.scan_tools import ScanResult, scan

__all__ = ['Plasma', 'Root', 'ScanResult', 'solve', 'scan', 'matrix', 'dispersion_map']


if __name__ == '__main__':
    from src.cli import main
    raise SystemExit(main())
