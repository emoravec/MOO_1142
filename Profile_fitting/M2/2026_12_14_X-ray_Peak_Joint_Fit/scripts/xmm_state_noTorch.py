"""
Load a pocoMC `pmc_final.state` without pocomc or torch installed.

Only the stored particles are needed for the posterior samples, and pocomc keeps those as numpy
arrays in `Particles.past`. Every pocomc / torch object in the pickle is replaced by a stub that
just keeps its state; `Particles` gets pocomc 1.2.6's own `get` so the samples come out the same.
"""

import pickle
from types import SimpleNamespace

import dill
import numpy as np

STUBBED = ("pocomc", "torch", "zuko", "nflows")


class _Stub:
    """Stand-in for a pocomc or torch object: accepts any construction and keeps its state."""

    def __init__(self, *args, **kwargs):
        self._args = args

    def __setstate__(self, state):
        if isinstance(state, tuple) and len(state) == 2 and isinstance(state[1], dict):
            state = {**(state[0] or {}), **state[1]}
        if isinstance(state, dict):
            self.__dict__.update(state)
        else:
            self._state = state


class Particles(_Stub):
    """Stand-in for pocomc.particles.Particles with pocomc 1.2.6's `get`."""

    def get(self, key: str, index: int | None = None, flat: bool = False) -> np.ndarray:
        """
        Return stored particles, as pocomc.particles.Particles.get.

        Parameters
        ----------
        key : str
            Which quantity, ie: "x" for the samples.
        index : int | None, default: None
            One iteration, or all of them if None.
        flat : bool, default: False
            Concatenate all iterations into one array.

        Returns
        -------
        values : np.ndarray
            The requested particles.
        """
        if index is None:
            if flat:
                return np.concatenate(self.past.get(key))
            return np.asarray(self.past.get(key))
        return self.past.get(key)[index]


def _stub_callable(*args, **kwargs):
    """Stand-in for a pickled function from a stubbed module, ie: torch tensor rebuilders."""
    return _Stub()


class _Unpickler(dill.Unpickler):
    """dill Unpickler that stubs pocomc and torch."""

    def find_class(self, module, name):
        if module.split(".")[0] in STUBBED:
            if name == "Particles":
                return Particles
            if name[:1].isupper():
                return type(name, (_Stub,), {})
            return _stub_callable
        return super().find_class(module, name)

    def persistent_load(self, pid):
        # torch storages are pickled as persistent ids, the samples don't need them
        return None


def load(file_handle):
    """Drop in replacement for `dill.load` that needs neither pocomc nor torch."""
    return _Unpickler(file_handle).load()


# For monkeypatching modules that call `dill.load`
dill_shim = SimpleNamespace(load=load)
_ = pickle  # Unpickler protocol lives in pickle, imported for reference
