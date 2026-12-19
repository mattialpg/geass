"""Geass biosynthetic fragmentation and molecular graph representation."""

from importlib import import_module

from .results import Connection, Fragment, FragmentationResult, ResultCollection

__all__ = [
    "Geass",
    "NoBreakableBondError",
    "Connection",
    "Fragment",
    "FragmentationResult",
    "ResultCollection",
    "mol2svg",
    "build_variational_graph",
    "show_variational_graph",
]


def __getattr__(name):
    if name in {"Geass", "NoBreakableBondError"}:
        module = import_module(".engine", __name__)
    elif name == "mol2svg":
        module = import_module(".utils", __name__)
    elif name in {"build_variational_graph", "show_variational_graph"}:
        module = import_module(".variational_graph", __name__)
    else:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

    value = getattr(module, name)
    globals()[name] = value
    return value
