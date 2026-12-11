#!/usr/bin/env python3
"""Run a figure script in the Nature Methods-style pilot mode (2026-11-17).

    python3 run_nmstyle.py SCRIPT.py [args...]

- sets NMSTYLE=1, which switches on the style rules in nm_style / the figure scripts (no in-panel sentences, values only
  for ProxLabToolkit or the items discussed, short axis labels, compact layouts);
- every file the script WRITES under Results/BaitInteractomes/figures/ is written to
  Results/BaitInteractomes/figures_NMstyle/ instead (figures, panel files, source data, stats tables); reads are not
  redirected, so inputs kept in figures/ are still found. The current figure set is never modified.
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import builtins
import os
import runpy
import sys

ROOT = _HPA_ROOT + "/Results/BaitInteractomes"
SRC, DST = f"{ROOT}/figures", f"{ROOT}/figures_NMstyle"
os.environ["NMSTYLE"] = "1"


def _redir(path):
    p = os.fspath(path)
    if isinstance(p, str) and os.path.abspath(p).startswith(SRC + "/") and not p.startswith(DST):
        q = DST + os.path.abspath(p)[len(SRC):]
        os.makedirs(os.path.dirname(q), exist_ok=True)
        return q
    return path


_open = builtins.open


def _open_w(file, mode="r", *a, **k):
    if any(c in mode for c in "wax+"):
        file = _redir(file)
    return _open(file, mode, *a, **k)


builtins.open = _open_w

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.figure  # noqa: E402

_save = matplotlib.figure.Figure.savefig


def _savefig(self, fname, *a, **k):
    return _save(self, _redir(fname), *a, **k)


matplotlib.figure.Figure.savefig = _savefig

import pandas as pd  # noqa: E402

_xw = pd.ExcelWriter


class _ExcelWriter(_xw):
    def __new__(cls, path, *a, **k):
        return _xw(_redir(path), *a, **k)


pd.ExcelWriter = _ExcelWriter
_to_csv = pd.DataFrame.to_csv
pd.DataFrame.to_csv = lambda self, path=None, *a, **k: _to_csv(self, _redir(path) if path else path, *a, **k)

_makedirs = os.makedirs
os.makedirs = lambda p, *a, **k: _makedirs(_redir(p) if isinstance(p, str) and p.startswith(SRC) else p, *a, **k)
_remove = os.remove


def _remove_safe(p):                                # never delete from the current figure set
    q = _redir(p)
    if os.path.exists(q):
        _remove(q)


os.remove = _remove_safe

if __name__ == "__main__":
    script = os.path.abspath(sys.argv[1])
    sys.argv = [script] + sys.argv[2:]
    sys.path.insert(0, os.path.dirname(script))
    os.chdir(os.path.dirname(script))
    runpy.run_path(script, run_name="__main__")
