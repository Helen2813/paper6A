"""Post-failure diagnostics for RC3 aggregate outputs only. No data values in result.

compare(actual, expected) uses trusted reference schema names only. A comparison
passes exclusively on equal=True, the byte test. No parsed comparison can pass.
"""
import csv
import io
import json
import math
import re
from decimal import Decimal, DecimalException
from itertools import zip_longest
from pathlib import Path

_NUM = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
_SHA = re.compile(r"[0-9a-fA-F]{64}\Z")
_PREDICTION = {("predictions.sha.csv", "sha256"), ("actg_split.csv", "score_hash"),
               ("scores.sha", "sha256")}
_MISSING = object()
_ABS, _REL = Decimal("1e-10"), Decimal("1e-9")
_MAX_BYTES = 16 * 1024 * 1024


def _name(field):
    # Keys come only from the pinned schema. Never echo a changed output header.
    return field if re.fullmatch(r"[a-zA-Z0-9_%.-]{1,72}", field) else "(key)"


def _pairs(items):
    d = dict(items)
    if len(d) != len(items):
        raise ValueError("Duplicate JSON keys")
    return d


def _bad_float(_):
    raise ValueError("Nonfinite JSON")


def _csv(raw):
    rows = list(csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True))
    if not rows or not rows[0] or len(set(rows[0])) != len(rows[0]):
        raise ValueError("Invalid schema")
    return rows[0], rows[1:]


def _json(raw):
    x = json.loads(raw.decode("utf-8-sig"), parse_float=Decimal,
                   object_pairs_hook=_pairs, parse_constant=_bad_float)
    return isinstance(x, list), (x if isinstance(x, list) else [x])


def _hashrow(raw):
    a = raw.decode("ascii").strip().split(None, 1)
    if len(a) != 2 or not _SHA.fullmatch(a[0]):
        raise ValueError("Invalid checksum row")
    return ["sha256", "target"], [a]


def _number(v):
    if isinstance(v, str):
        if len(v) > 96 or not _NUM.fullmatch(v):
            return None
    elif type(v) not in (Decimal, int):
        return None
    x = Decimal(v)
    if not x.is_finite() or (x and not -350 <= x.adjusted() <= 307):
        return None
    return x


def compare(actual: Path, expected: Path) -> dict:
    """Compare corresponding aggregate files. Never call on participant-level data.

    Columns are reported as trusted reference keys, JSON arrays as top-level rows.
    Nested structures are traversed without returning indexes, raw values or paths.
    A prediction digest mismatch is never evidence of close numeric predictions.
    """
    actual, expected = Path(actual), Path(expected)
    d = dict(equal=False, status="unreadable", same_structure=False,
             expected_rows=None, actual_rows=None, different_rows=None, changed_columns=[],
             numeric_only=False, hash_only=False, hash_and_numeric_only=False,
             formatting_only=False, max_abs_diff=0.0, n_prediction_hash=0,
             n_float_close=0, n_float_far=0, n_integer_changed=0, n_other=0,
             n_sign_changes=0)
    keys = set()
    try:
        if not actual.is_file() or not expected.is_file():
            d["status"] = "missing_actual" if not actual.is_file() else "missing_reference"
            return d
        if max(actual.stat().st_size, expected.stat().st_size) > _MAX_BYTES:
            d["status"] = "outside_aggregate_scope"
            return d
        av, ev = actual.read_bytes(), expected.read_bytes()
        exact = av == ev
        csv_like = expected.suffix in (".csv", ".sha")
        if csv_like:
            load = _csv if expected.suffix == ".csv" else _hashrow
        elif expected.suffix == ".json":
            load = _json
        else:
            d.update(equal=exact, same_structure=exact, status="exact" if exact else "byte_mismatch")
            return d
        eh, e = load(ev)
        ah, a = load(av)
        d.update(expected_rows=len(e), actual_rows=len(a), different_rows=0,
                 same_structure=(eh == ah and len(a) == len(e)))
        if exact:
            d.update(equal=True, status="exact")
            return d
        if eh != ah:
            d["status"] = "structure"
            d["different_rows"] = max(len(a), len(e))
            if csv_like:
                d["changed_columns"] = sorted({_name(c) for i,c in enumerate(eh)
                                                if i >= len(ah) or ah[i] != c})
            return d
        # Respect discrete counts even if pandas writes integer counts as 7.0.
        # Keep the source value exact in Decimal before diagnostic tolerances.
        integer_cols = set()
        if csv_like:
            for i, name in enumerate(eh):
                vals = [_number(r[i]) for r in e if len(r) > i and r[i] not in ("", "inf", "-inf")]
                if vals and all(v is not None and v == v.to_integral_value() for v in vals):
                    integer_cols.add(name)

        def inspect(x, y, key):
            if x is _MISSING or y is _MISSING:
                d["same_structure"] = False
                keys.add(_name(key))
                return True
            if isinstance(y, (dict, list)) or isinstance(x, (dict, list)):
                if type(x) is not type(y):
                    d["same_structure"] = False
                    keys.add(_name(key))
                    return True
                if isinstance(y, dict):
                    changed = x.keys() != y.keys()
                    if changed:
                        d["same_structure"] = False
                        keys.add(_name(key))
                    for k,v in y.items():
                        changed |= inspect(x.get(k, _MISSING),v,k)
                    return changed
                changed = False
                for u,v in zip_longest(x,y,fillvalue=_MISSING):
                    changed |= inspect(u,v,key)
                return changed
            if type(x) is type(y) and x == y:
                return False
            keys.add(_name(key))
            if ((expected.name,key) in _PREDICTION and isinstance(x,str)
                    and isinstance(y,str) and _SHA.fullmatch(x) and _SHA.fullmatch(y)):
                d["n_prediction_hash"] += 1
                return True
            if not csv_like and isinstance(x,str) != isinstance(y,str):
                d["same_structure"] = False
                d["n_other"] += 1
                return True
            ax, ex = _number(x), _number(y)
            if ax is None or ex is None:
                d["n_other"] += 1
                return True
            if ax == ex:
                return True  # same number in a different representation
            delta = abs(ax-ex)
            magnitude = float(delta)
            if not math.isfinite(magnitude):
                raise ValueError("Excessive magnitude")
            d["max_abs_diff"] = max(d["max_abs_diff"],magnitude)
            d["n_sign_changes"] += int((ax>0)!=(ex>0) or (ax<0)!=(ex<0))
            if key in integer_cols or (not csv_like and type(y) is int):
                d["n_integer_changed"] += 1
            elif delta <= _ABS + _REL*abs(ex):
                d["n_float_close"] += 1
            else:
                d["n_float_far"] += 1
            return True

        for u,v in zip_longest(a,e,fillvalue=_MISSING):
            if not csv_like or u is _MISSING or v is _MISSING:
                changed = inspect(u,v,"row")
            elif len(u) != len(eh) or len(v) != len(eh):
                d["same_structure"] = False
                changed = True
                keys.add("row_width")
            else:
                changed = False
                for c,x,y in zip(eh,u,v):
                    if x != y:
                        changed |= inspect(x,y,c)
            d["different_rows"] += int(changed)
        d["changed_columns"] = sorted(keys)
        if not d["same_structure"]:
            d["status"] = "structure"
        elif d["n_integer_changed"] or d["n_float_far"] or d["n_other"]:
            d["status"] = "substantive"
        else:
            h,n = bool(d["n_prediction_hash"]), bool(d["n_float_close"])
            status = {(True,True):"hash_and_numeric_only", (True,False):"hash_only",
                      (False,True):"numeric_only", (False,False):"formatting_only"}[h,n]
            d[status] = True
            d["status"] = status
        return d
    except (OSError, csv.Error, ValueError, DecimalException, RecursionError, OverflowError):
        d.update(equal=False, same_structure=False, status="unreadable")
        return d
