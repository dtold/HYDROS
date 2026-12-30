#!/usr/bin/env python3
"""Public Python interface and command line entry point for HYDROS."""
from src.dispersion import Plasma, Root, dispersion_map, matrix, solve
from src.scan_tools import ScanResult, scan, HYDROS


def main():
    import sys
    import os
    import numpy as np
    np.set_printoptions(threshold=np.inf)

    #read input parameters from file name given on command line
    try:
        inputfile=sys.argv[1]
    except:
        inputfile='parameters'

    p = {}
    with open(inputfile) as par:
        for line in par:
            line = line.partition('#')[0].strip()
            if line:
                var, val = line.split('=', 1)
                p[var.strip()] = val.strip()

    #from M. Oberparleitner's additions to ParIO.py in GENE:
    for var in p:
        try:
            p[var] = int(p[var])
        except ValueError:
            try:
                p[var] = float(p[var])
            except ValueError:
                pass
    for var in p:
        try:
            p[var]=eval(p[var])
        except:
            pass

    #set parameters as used in the code
    params=[p['wavevector_mode'],p['kperp'],p['kpar'],p['beta'],p['tau'],p['Tpar_Tperp'],p['gam'],p['eta'],p['nb'],p['theta'],p['k']]

    #here we prepare and run the actual scan
    scan_options= [p['radius'],p['dev_limit'],p['cp_limit']]
    scan1=        [p['scanvar'],p['nval'],p['scan_range'],p['log'],p['scan_list1']]
    scan2=        [p['scanvar2'],p['nval2'],p['scan_range2'],p['log2'],p['scan_list2']]

    #generate output file paths
    os.makedirs('output', exist_ok=True)
    resultfilepath=os.path.join('output/',p['resultfile'])
    logfilepath=os.path.join('output/',p['logfile'])

    #run the code
    partial = HYDROS(params, p['start'], scan1, scan2, p['log'], p['method'], scan_options,
                     scan_type=p['scan_type'], outfilename=logfilepath,
                     scanfilename=resultfilepath, normalization=p['normalization'])
    if partial is not None:
        sys.exit('Incomplete scan; see %s' % logfilepath)

    if p['scan_type'] == 'DR-map':
        resultfilepath = 'DR2d.log'
    print('_'*80+'\n')
    print('Output files: %s, %s\n\n' %(resultfilepath,logfilepath))


if __name__ == '__main__':
    main()
