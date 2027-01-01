'''Check the number of threads that MOPAC uses with and without THREADS=n and OMP_NUM_THREADS.

usage: default_threads.py <path to the mopac executable>

Without either, a job must use one thread, also when it follows a job with THREADS=2 in the same input file.
With THREADS=AUTO, MOPAC chooses the number from the number of orbitals (auto_threads_test.F90 checks the rule),
but never more than the cores available or OMP_NUM_THREADS.'''

import os
import re
import subprocess
import sys
import tempfile

GEOMETRY = '''
O 0.00 0 0.00 0 0.00 0
H 0.96 0 0.00 0 0.00 0
H -0.24 0 0.93 0 0.00 0
'''

# (name, OMP_NUM_THREADS, keywords of each job, expected number of threads of each job)
CASES = [('no THREADS', None, ['', 'THREADS=2', ''], [1, 2, 1]),
         ('OMP_NUM_THREADS=3', '3', ['', 'THREADS=2', '', 'THREADS=1'], [3, 2, 3, 1]),
         ('THREADS=AUTO, small system', None, ['THREADS=AUTO', '', 'THREADS=2', 'threads=auto'], [1, 1, 2, 1])]

# 27 water molecules on a grid, 162 orbitals: with MOZYME 9 threads, if there are as many cores
WATERS = ''.join(f'O {3*i + x:.2f} 0 {3*j + y:.2f} 0 {3*k:.2f} 0\n'.replace('O', e)
                 for i in range(3) for j in range(3) for k in range(3)
                 for e, x, y in (('O', 0.0, 0.0), ('H', 0.96, 0.0), ('H', -0.24, 0.93)))


def threads_used(mopac, folder, omp, keywords, geometry=GEOMETRY):
    '''Run one input file and return the numbers of threads that its jobs report.'''
    path = os.path.join(folder, f'threads_{omp or "unset"}')
    with open(path + '.mop', 'w') as f:
        f.write('\n'.join(f'PM7 1SCF {k}\nWater\n\n{geometry.strip()}\n' for k in keywords))
    env = {k: v for k, v in os.environ.items() if k != 'OMP_NUM_THREADS'}
    if omp:
        env['OMP_NUM_THREADS'] = omp
    subprocess.run([mopac, path + '.mop'], env=env, check=True, stdout=subprocess.DEVNULL)
    with open(path + '.out') as f:
        text = f.read()
    if 'JOB ENDED NORMALLY' not in text:
        sys.exit(f'ERROR: the job did not end normally\n{text}')
    # with THREADS=AUTO the heading says AUTO, and a line after it gives the number, orbitals and cores
    found = re.findall(r'\(MAX THREADS = *(\d+)\)|THREADS=AUTO: NUMBER OF THREADS = *(\d+) \((\d+) ORBITALS, (\d+) CORES', text)
    if geometry is not GEOMETRY:
        return [tuple(int(n) for n in f[1:]) for f in found]
    return [int(f[0] or f[1]) for f in found]


failed = False
with tempfile.TemporaryDirectory() as folder:
    for name, omp, keywords, expected in CASES:
        found = threads_used(os.path.abspath(sys.argv[1]), folder, omp, keywords)
        print(f'{name}: jobs with {keywords} used {found} threads, expected {expected}')
        failed = failed or found != expected
    for omp in (None, '2'):
        (threads, orbitals, cores), = threads_used(os.path.abspath(sys.argv[1]), folder, omp,
                                                   ['MOZYME THREADS=AUTO'], WATERS)
        expected = min(9, cores, int(omp or 9))
        print(f'THREADS=AUTO, OMP_NUM_THREADS={omp}: {threads} threads for {orbitals} orbitals on {cores} cores, '
              f'expected {expected}')
        failed = failed or threads != expected or orbitals != 162 or cores > os.cpu_count()
sys.exit(1 if failed else 0)
