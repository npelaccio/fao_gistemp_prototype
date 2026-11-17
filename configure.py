#!/usr/bin/env python3
"""
configure.py: write every configuration file from config_master.json, and check that
configurations and outputs are up to date.

  python configure.py            # rewrite config_paths.json, pipeline/configs/*.json, configs/*.json
                                 # and pipeline/config_default.json from config_master.json
  python configure.py --check    # change nothing; list config files that differ from the master and
                                 # outputs made by an older version of the pipeline script
                                 # (exit code 1 if anything is out of date)

For each run: built-in defaults < "common" < the run's own "settings". "{NAME}" is replaced by the
path NAME from "paths". Each written file is validated with the pipeline's own config checks.
reconcile.py and crosswalk.py read config_master.json directly.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from dataclasses import asdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "pipeline"))
import gistemp_to_gaul as g  # noqa: E402

MASTER = HERE / "config_master.json"
GENERATED_NOTE = "written by configure.py from config_master.json; edit the master, not this file"


def load_master(path: Path = MASTER) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _resolve(value, paths: dict):
    """Replace {NAME} by paths[NAME] in strings (recursively in lists)."""
    if isinstance(value, str):
        def sub(m):
            if m.group(1) not in paths:
                raise KeyError(f"unknown path placeholder {{{m.group(1)}}}")
            return paths[m.group(1)]
        return re.sub(r"\{([A-Z0-9_]+)\}", sub, value)
    if isinstance(value, list):
        return [_resolve(v, paths) for v in value]
    return value


def _clean(d: dict) -> dict:
    return {k: v for k, v in d.items() if not k.startswith("_")}


def run_settings(master: dict, section: str) -> dict:
    """{name: (file, settings)} for 'pipeline_runs' or 'reconciliation_runs', merged and resolved."""
    paths = master["paths"]
    common = _clean(master.get("common", {}))
    out = {}
    for name, run in _clean(master[section]).items():
        merged = dict(common)
        merged.update(_clean(run["settings"]))
        merged = {k: _resolve(v, paths) for k, v in merged.items()}
        out[name] = (run["file"], merged)
    return out


def crosswalk_settings(master: dict) -> dict:
    return _clean(master.get("crosswalk", {}))


def expected_files(master: dict) -> dict:
    """{relative path: content dict} of every file configure.py writes."""
    files = {"config_paths.json": dict(master["paths"])}
    for section in ("pipeline_runs", "reconciliation_runs"):
        for name, (fname, settings) in run_settings(master, section).items():
            g.load_config(None, settings)                  # validates; raises on a bad setting
            files[fname] = {"_generated": GENERATED_NOTE, **settings}
    d = asdict(g.Config())
    d["crosswalk_csv"] = "crosswalk/crosswalk_gaul2024_units.csv"
    d["crosswalk_key"] = "gaul2024_gaul0_code"
    files["pipeline/config_default.json"] = {"_generated": "every setting with its built-in default "
                                             "(reference only; written by configure.py)", **d}
    return files


def _dump(d: dict) -> str:
    return json.dumps(d, indent=2) + "\n"


def stale_outputs() -> list[str]:
    """Outputs whose provenance.json was written by a different version of the pipeline script."""
    script = HERE / "pipeline" / "gistemp_to_gaul.py"
    sha = hashlib.sha256(script.read_bytes()).hexdigest()
    bad = []
    # deliverable outputs: the reconciliation runs and the pipeline runs
    for prov in sorted(list((HERE / "outputs" / "reconcile").glob("*/provenance.json")) +
                       list((HERE / "pipeline" / "outputs").glob("*/provenance.json"))):
        if prov.name.startswith("._"):
            continue
        p = json.loads(prov.read_text())
        if p.get("script_sha256") != sha:
            bad.append(f"{prov.parent.relative_to(HERE)} (version {p.get('script_version')}, "
                       f"run {p.get('run_utc')})")
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--master", default=str(MASTER))
    ap.add_argument("--check", action="store_true",
                    help="change nothing; report out-of-date config files and outputs")
    a = ap.parse_args(argv)
    master = load_master(Path(a.master))
    files = expected_files(master)
    if a.check:
        differ = [f for f, d in files.items()
                  if not (HERE / f).exists() or json.loads((HERE / f).read_text()) != d]
        old = stale_outputs()
        print(f"Pipeline script version {g.__version__}")
        print("Config files differing from the master: " + (", ".join(differ) if differ else "none"))
        print("Outputs made by another script version: " + ("none" if not old else ""))
        for o in old:
            print(f"  {o}")
        if differ:
            print("Run `python configure.py` to rewrite the config files.")
        if old:
            print("Re-run those configurations (e.g. python reconcile.py --force) before sharing outputs.")
        return 1 if (differ or old) else 0
    for f, d in files.items():
        path = HERE / f
        path.parent.mkdir(parents=True, exist_ok=True)
        new = _dump(d)
        changed = not path.exists() or path.read_text() != new
        path.write_text(new)
        print(f"{'wrote   ' if changed else 'same    '} {f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
