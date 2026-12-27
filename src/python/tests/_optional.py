"""Optional integration must not require Pyable for standalone Mplus builds."""
import inspect


def current_pyable():
    try:
        from pyable import Imaginable
        method = getattr(Imaginable, 'registerTo', None)
        return method is not None and 'channels' in inspect.signature(method).parameters
    except ImportError:
        return False
