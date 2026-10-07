"""Computational companion for fourth-order iterative functional BVPs."""
__version__ = "1.0.0"
__all__ = ["solve_nystrom", "solve_collocation", "psi"]


def __getattr__(name):
    if name in __all__:
        from . import solver
        return getattr(solver, name)
    raise AttributeError(name)
