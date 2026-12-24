'''Check the number of threads that MOPAC uses with and without THREADS=n and OMP_NUM_THREADS.

usage: default_threads.py <path to the mopac executable>

Without either, a job must use one thread, also when it follows a job with THREADS=2 in the same input file.'''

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
         ('OMP_NUM_THREADS=3', '3', ['', 'THREADS=2', '', 'THREADS=1'], [3, 2, 3, 1])]


def threads_used(mopac, folder, omp, keywords):
    '''Run one input file and return the numbers of threads that its jobs report.'''
    path = os.path.join(folder, f'threads_{omp or "unset"}')
    with open(path + '.mop', 'w') as f:
        f.write('\n'.join(f'PM7 1SCF {k}\nWater\n{GEOMETRY}' for k in keywords))
    env = {k: v for k, v in os.environ.items() if k != 'OMP_NUM_THREADS'}
    if omp:
        env['OMP_NUM_THREADS'] = omp
    subprocess.run([mopac, path + '.mop'], env=env, check=True, stdout=subprocess.DEVNULL)
    with open(path + '.out') as f:
        text = f.read()
    if 'JOB ENDED NORMALLY' not in text:
        sys.exit(f'ERROR: the job did not end normally\n{text}')
    return [int(n) for n in re.findall(r'\(MAX THREADS = *(\d+)\)', text)]


failed = False
with tempfile.TemporaryDirectory() as folder:
    for name, omp, keywords, expected in CASES:
        found = threads_used(os.path.abspath(sys.argv[1]), folder, omp, keywords)
        print(f'{name}: jobs with {keywords} used {found} threads, expected {expected}')
        failed = failed or found != expected
sys.exit(1 if failed else 0)
