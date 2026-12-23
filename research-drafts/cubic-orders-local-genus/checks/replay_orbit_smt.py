"""Replay only the four archived finite orbit obligations (libz3 required)."""
from ctypes import CDLL, c_char_p, c_void_p
from ctypes.util import find_library
from pathlib import Path

lib = CDLL(find_library("z3") or "libz3.so.4")
for name, args, result in (
    ("Z3_mk_config", [], c_void_p),
    ("Z3_mk_context", [c_void_p], c_void_p),
    ("Z3_del_config", [c_void_p], None),
    ("Z3_del_context", [c_void_p], None),
    ("Z3_eval_smtlib2_string", [c_void_p, c_char_p], c_char_p),
    ("Z3_get_full_version", [], c_char_p),
):
    fn = getattr(lib, name)
    fn.argtypes, fn.restype = args, result
print("Z3", lib.Z3_get_full_version().decode())
root = Path(__file__).resolve().parents[1] / "evidence" / "smt"
for name in ("orbit-base", "orbit-forward", "orbit-inverse", "orbit-exclusion"):
    config = lib.Z3_mk_config()
    ctx = lib.Z3_mk_context(config)
    lib.Z3_del_config(config)
    try:
        ans = lib.Z3_eval_smtlib2_string(ctx, (root / (name + ".smt2")).read_bytes()).decode().strip()
        if ans != "unsat":
            raise ValueError(f"{name}: {ans}")
        print(name, ans)
    finally:
        lib.Z3_del_context(ctx)
