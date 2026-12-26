#!/usr/bin/env python3
"""Strict AST static audit for verify_c22a_v1.py and verify_c22a_v2.py."""
import ast
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
V1_PATH = BASE / "verify_c22a_v1.py"
V2_PATH = BASE / "verify_c22a_v2.py"

FORBIDDEN_COMMON = {"cmath", "decimal", "numpy", "scipy", "mpmath", "sympy"}
FORBIDDEN_V1 = FORBIDDEN_COMMON | {"math"}
FORBIDDEN_V2 = FORBIDDEN_COMMON | {"math", "fractions", "ast", "re"}
FORBIDDEN_CALLS = {"float", "eval", "exec", "compile", "__import__"}


def audit_one(path: Path, forbidden_mods: set[str]):
    src = path.read_text(encoding="utf-8")
    if "\r" in src:
        raise RuntimeError(f"{path.name}: contains CR bytes (must be LF only)")
    if "\u2014" in src or "\u2013" in src:
        raise RuntimeError(f"{path.name}: contains em/en dash")
    tree = ast.parse(src, filename=str(path))
    top_defs = set()
    has_parse_float = False
    has_parse_constant = False

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            top_defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise RuntimeError(f"{path.name}: float literal {node.value} at line {node.lineno}")
        if isinstance(node, ast.Div):
            raise RuntimeError(f"{path.name}: ast.Div ('/') operator forbidden at line {getattr(node, 'lineno', '?')}")
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"{path.name}: ast.Assert forbidden at line {node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in forbidden_mods:
                    raise RuntimeError(f"{path.name}: forbidden import '{alias.name}' at line {node.lineno}")
        if isinstance(node, ast.ImportFrom) and node.module:
            root = node.module.split(".")[0]
            if root in forbidden_mods:
                raise RuntimeError(f"{path.name}: forbidden import-from '{node.module}' at line {node.lineno}")
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in FORBIDDEN_CALLS:
                raise RuntimeError(f"{path.name}: forbidden call '{node.func.id}()' at line {node.lineno}")
            for kw in node.keywords:
                if kw.arg == "parse_float":
                    has_parse_float = True
                if kw.arg == "parse_constant":
                    has_parse_constant = True

    if not (has_parse_float and has_parse_constant):
        raise RuntimeError(f"{path.name}: missing strict json parse_float/parse_constant rejection hooks")
    return top_defs


def main():
    defs1 = audit_one(V1_PATH, FORBIDDEN_V1)
    defs2 = audit_one(V2_PATH, FORBIDDEN_V2)
    shared = (defs1 & defs2) - {"main"}
    if shared:
        raise RuntimeError(f"Shared top-level definitions between V1 and V2 outside main: {sorted(shared)}")
    print(
        f"AST AUDIT PASS: {V1_PATH.name} ({len(defs1)} defs, math banned, 0 floats, 0 ast.Div, 0 assert) & "
        f"{V2_PATH.name} ({len(defs2)} defs, fractions/ast/re/math banned, 0 floats, 0 ast.Div, 0 assert), "
        f"shared_outside_main=0"
    )


if __name__ == "__main__":
    main()
