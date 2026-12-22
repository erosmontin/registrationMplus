"""Optional integration must not require Pyable for standalone Mplus builds."""
import inspect


def current_pyable():
    try:
        from pyable import Imaginable
        return 'channels' in inspect.signature(Imaginable.registerTo).parameters
    except ImportError:
        return False
