"""Launch the packaged native executables; all parsing stays in C++."""
import os
from pathlib import Path
import sys


def _launch(name):
    executable = Path(__file__).with_name('bin')/(name+('.exe' if os.name == 'nt' else ''))
    if not executable.is_file():
        raise SystemExit('Packaged native executable missing; rebuild the matching Mplus wheel')
    environment = dict(os.environ, MPLUS_PYTHON=sys.executable)
    os.execve(str(executable), [str(executable)]+sys.argv[1:], environment)


def main():
    _launch('mplus')


def debug():
    _launch('mplus-debug')
