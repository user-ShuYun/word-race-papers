"""Run the numerical checks and compare with the archived reference logs."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
TESTS = (
    ('verify.py', 'results.txt'),
    ('census.py', 'census.txt'),
    ('spectrum.py', 'spectrum.txt'),
    ('odds.py', 'odds.txt'),
    ('check_nonfair.py', 'nonfair.txt'),
)


def verify_files():
    manifest = ROOT / 'MANIFEST.sha256'
    if not manifest.exists():
        print('Source tree without archive manifest. Running the numerical checks.')
        return
    files = manifest.read_text(encoding='utf-8').splitlines()
    for line in files:
        checksum, rel = line.split('  ',1)
        path = (ROOT / rel).resolve()
        if not path.is_relative_to(ROOT) or not path.is_file():
            raise RuntimeError(f'missing archive member: {rel}')
        if checksum != sha256(path.read_bytes()).hexdigest():
            raise RuntimeError(f'file has changed: {rel}')
    print(f'Archive integrity verified for {len(files)} files.', flush=True)


def main():
    if sys.version_info < (3,10):
        raise RuntimeError('Python 3.10 or newer is required')
    if not __debug__:
        raise RuntimeError('run without -O, -OO or PYTHONOPTIMIZE')
    verify_files()
    for script, expected in TESTS:
        print(f'Running {script} ...', flush=True)
        result = subprocess.run([sys.executable, '-B', script], cwd=ROOT,
                                stdout=subprocess.PIPE, text=True,
                                encoding='utf-8', check=True)
        reference = (ROOT / expected).read_text(encoding='utf-8')
        if reference.splitlines() != result.stdout.splitlines():
            print(result.stdout)
            raise RuntimeError(f'log differs from {expected}')
        print(f'  Passed. Output agrees with {expected}.', flush=True)
    print('All five check suites passed.')


if __name__ == '__main__':
    main()
