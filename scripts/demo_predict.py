"""Manual demo: type compound names / CAS / SMILES / InChIKeys (with optional fractions), get predicted fuel properties.

Examples (PowerShell, from the repo root):
  .venv\\Scripts\\python.exe scripts/demo_predict.py dodecane=0.6 toluene=0.4
  .venv\\Scripts\\python.exe scripts/demo_predict.py n-decane n-dodecane "1,2,4-trimethylbenzene" --T 20
  .venv\\Scripts\\python.exe scripts/demo_predict.py JP-9
  .venv\\Scripts\\python.exe scripts/demo_predict.py            (interactive prompt)
  .venv\\Scripts\\python.exe scripts/demo_predict.py --search decal   (find compound names)

Item = <id>[=<fraction>]; id = name, CAS, SMILES or InChIKey. No fractions -> equal split.
Fractions are mass fractions unless --mole is given. --T is in degC (default 25). Flags: --all, --json.
"""
import argparse
import json
import math
import re
import sys
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
warnings.filterwarnings("ignore")

import pandas as pd  # noqa: E402

IK_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
SHOW = ["flash_point_C", "viscosity_kin_cSt", "viscosity_dyn_mPas", "density_kg_m3", "freezing_point_C"]


def load_names() -> pd.DataFrame:
    d = pd.read_csv(ROOT / "data" / "compounds_canonical.csv", usecols=["inchikey", "smiles_canonical", "cas", "name", "formula"])
    d["_n"] = d["name"].fillna("").astype(str).str.lower().str.strip()
    d["cas"] = d["cas"].fillna("").astype(str)
    return d


def norm(s: str) -> str:
    return re.sub(r"[\s_\-,()\[\]']", "", s.lower())


def lookup(token: str, d: pd.DataFrame) -> str:
    """Return an InChIKey or SMILES for the token, or raise ValueError with suggestions."""
    t = token.strip()
    if IK_RE.match(t):
        return t
    hit = d[d["_n"] == t.lower()]
    if hit.empty:
        hit = d[d["cas"].astype(str) == t]
    if hit.empty:
        n = norm(t)
        hit = d[d["_n"].map(norm) == n]
        if hit.empty:
            hit = d[d["_n"].map(norm) == "n" + n]   # 'dodecane' -> 'n-dodecane'
    if not hit.empty:
        return hit.iloc[0]["inchikey"]
    from rdkit import Chem
    if Chem.MolFromSmiles(t) is not None and not t.isalpha():   # looks like a real SMILES, not a stray word
        return t
    sug = d[d["_n"].str.contains(re.escape(t.lower()), na=False)]["name"].head(8).tolist()
    raise ValueError(f"unknown compound {token!r}" + (f"; did you mean: {', '.join(sug)}" if sug else "; try --search"))


def parse_items(items: list[str], d: pd.DataFrame):
    pairs, shown = [], []
    for it in items:
        m = re.match(r"^(.*?)(?:=([0-9.eE+-]+))?$", it.strip())
        key, w = m.group(1), m.group(2)
        pairs.append((lookup(key, d), float(w) if w is not None else None))
        shown.append(key)
    if all(w is None for _, w in pairs):
        pairs = [(k, 1.0) for k, _ in pairs]
    elif any(w is None for _, w in pairs):
        raise ValueError("give a fraction for every item or for none")
    return pairs, shown


def fmt(v, nd=2):
    return "n/a" if v is None or (isinstance(v, float) and not math.isfinite(v)) else f"{v:.{nd}f}"


def report(res: dict, T_C: float, show_all: bool):
    print(f"\nT = {T_C:.1f} C   ({res['T_K']:.2f} K)")
    print("Components (mass fraction used):")
    for c in res["components"]:
        print(f"  {c['w']:.4f}  {c['smiles']}  [{c['ik']}]")
    print(f"\n{'property':<22}{'value':>10}  {'unit':<8}{'90% bound (lo, hi)':<24}status / method")
    keys = SHOW + ([k for k, v in res.items() if isinstance(v, dict) and "value" in v and k not in SHOW] if show_all else [])
    for k in keys:
        p = res.get(k)
        if not isinstance(p, dict) or "value" not in p:
            continue
        rng = f"({fmt(p.get('lo'))}, {fmt(p.get('hi'))})" if p.get("lo") is not None else ""
        print(f"{k:<22}{fmt(p.get('value')):>10}  {str(p.get('unit', '')):<8}{rng:<24}{p.get('status', '')} / {p.get('method', '')}")
    warns = list(res.get("warnings", []))
    for k in keys:
        p = res.get(k)
        if isinstance(p, dict):
            warns += [f"{k}: {w}" for w in p.get("warnings", [])]
    if warns:
        print("\nWarnings:")
        for w in dict.fromkeys(warns):
            print("  -", w[:200])


def run(items, T_C, mole, show_all, as_json):
    from fuelblend.api.predict_route import NAMED_BLENDS, predict_fuel, predict_named_blend
    T_K = T_C + 273.15
    if len(items) == 1 and items[0] in NAMED_BLENDS:
        res = predict_named_blend(items[0], T_K=T_K)
        print(f"Named blend {items[0]}: {res['named_blend']['source']}")
    else:
        d = load_names()
        pairs, _ = parse_items(items, d)
        res = predict_fuel(pairs, T_K=T_K, mole_fractions=[w for _, w in pairs] if mole else None)
    if as_json:
        print(json.dumps(res, default=str, indent=1))
    else:
        report(res, T_C, show_all)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("items", nargs="*", help="name[=fraction] ...")
    ap.add_argument("--T", type=float, default=25.0, help="temperature, degC (default 25)")
    ap.add_argument("--mole", action="store_true", help="fractions are mole fractions")
    ap.add_argument("--all", action="store_true", help="show every predicted property")
    ap.add_argument("--json", action="store_true", help="raw JSON output")
    ap.add_argument("--search", help="list compound names containing this text")
    a = ap.parse_args()
    if a.search:
        d = load_names()
        print(d[d["_n"].str.contains(re.escape(a.search.lower()), na=False)][["name", "cas", "formula"]].head(40).to_string(index=False))
        return
    if a.items:
        try:
            run(a.items, a.T, a.mole, a.all, a.json)
        except ValueError as e:
            sys.exit(f"error: {e}")
        return
    print("Interactive demo. Enter compounds like: dodecane=0.6 toluene=0.4   (blank line quits; 'T=-20' sets degC)")
    T = a.T
    while True:
        try:
            line = input("\nblend> ").strip()
        except EOFError:
            break
        if not line:
            break
        if line.lower().startswith("t="):
            T = float(line[2:])
            print(f"T set to {T} C")
            continue
        try:
            run(re.findall(r'"[^"]+"|\S+', line.replace('"', "")) if '"' not in line else [s.strip('"') for s in re.findall(r'"[^"]+"|\S+', line)], T, a.mole, a.all, a.json)
        except Exception as e:
            print(f"error: {e}")


if __name__ == "__main__":
    main()
