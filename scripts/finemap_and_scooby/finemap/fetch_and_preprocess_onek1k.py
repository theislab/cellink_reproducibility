#!/usr/bin/env python
import argparse
import sys
import types
import importlib.abc
import importlib.machinery

_STUB_MODULES = {"dask_ml"}


class _StubFinder(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path, target=None):
        if fullname in _STUB_MODULES or fullname.startswith("dask_ml."):
            return importlib.machinery.ModuleSpec(fullname, _StubLoader())
        return None


class _StubLoader(importlib.abc.Loader):
    def create_module(self, spec):
        mod = types.ModuleType(spec.name)
        mod.__path__ = []
        return mod

    def exec_module(self, module):
        pass


sys.meta_path.insert(0, _StubFinder())

from cellink.resources import get_onek1k  # noqa: E402


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--data-home", required=True)
    p.add_argument("--worker-processes", type=int, default=8)
    p.add_argument("--max-memory", default="48G")
    args = p.parse_args()

    hd = get_onek1k(
        data_home=args.data_home,
        worker_processes=args.worker_processes,
        max_memory=args.max_memory,
    )
    print(f"[fetch_onek1k] loaded HiData: G={hd.G.shape}, C={hd.C.shape}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
