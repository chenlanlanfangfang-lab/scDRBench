"""Capture exact package inventories from a known-working workstation."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any, Optional, Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _run(command: Sequence[str], timeout: int = 120) -> dict[str, Any]:
    try:
        proc = subprocess.run(
            list(command),
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=timeout,
            check=False,
        )
        return {"command": list(command), "returncode": proc.returncode, "output": proc.stdout or ""}
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {"command": list(command), "returncode": None, "output": str(exc)}


def _load_config(explicit: Optional[str]) -> tuple[dict[str, Any], Optional[Path]]:
    candidates = []
    if explicit and not Path(os.path.expandvars(explicit)).expanduser().is_file():
        raise FileNotFoundError(explicit)
    if explicit:
        candidates.append(Path(os.path.expandvars(explicit)).expanduser())
    env_path = os.environ.get("SCDRBENCH_EXTERNAL_CONFIG")
    if env_path:
        candidates.append(Path(os.path.expandvars(env_path)).expanduser())
    candidates.extend(
        [
            PROJECT_ROOT / "external_tools.local.json",
            PROJECT_ROOT / "external_tools.json",
        ]
    )
    for path in candidates:
        if path.is_file():
            return json.loads(path.read_text(encoding="utf-8-sig")), path
    return {}, None


def _python_from_config(config: dict[str, Any], method: str) -> Optional[str]:
    section = config.get(method, {})
    value = section.get("python") if isinstance(section, dict) else None
    if value:
        return os.path.expanduser(os.path.expandvars(str(value)))
    return None


def _capture_python(label: str, executable: str, output_dir: Path) -> dict[str, Any]:
    executable_path = shutil.which(executable) or executable
    info = _run(
        [
            executable_path,
            "-c",
            "import json,platform,sys; print(json.dumps({'executable':sys.executable,'version':sys.version,'platform':platform.platform()}))",
        ]
    )
    freeze = _run([executable_path, "-m", "pip", "freeze", "--all"])
    freeze_path = output_dir / f"{label}-pip-freeze.txt"
    freeze_path.write_text(freeze["output"], encoding="utf-8", newline="\n")

    conda_result = None
    conda = shutil.which("conda")
    if conda and info["returncode"] == 0:
        try:
            payload = json.loads(info["output"].strip().splitlines()[-1])
            binary = Path(payload["executable"]).absolute()
            prefix = str(binary.parent.parent if binary.parent.name in ("bin", "Scripts") else binary.parent)
            conda_result = _run([conda, "list", "--explicit", "--prefix", prefix])
            (output_dir / f"{label}-conda-explicit.txt").write_text(
                conda_result["output"], encoding="utf-8", newline="\n"
            )
        except (KeyError, json.JSONDecodeError, OSError):
            conda_result = None

    return {
        "label": label,
        "requested_executable": executable,
        "python_info": info,
        "pip_freeze": {"returncode": freeze["returncode"], "path": str(freeze_path)},
        "conda_explicit": None
        if conda_result is None
        else {
            "returncode": conda_result["returncode"],
            "path": str(output_dir / f"{label}-conda-explicit.txt"),
        },
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Export exact package inventories from the current and configured external environments."
    )
    parser.add_argument("--external-config", default=None)
    parser.add_argument("--output", default=str(PROJECT_ROOT / "results" / ("environment_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ"))))
    args = parser.parse_args(argv)

    output_dir = Path(args.output).expanduser().resolve()
    protected = (PROJECT_ROOT / "environment-locks").resolve()
    if output_dir == protected or protected in output_dir.parents:
        parser.error("The historical environment-locks directory is read-only for capture.")
    if output_dir.is_dir() and any(output_dir.iterdir()):
        parser.error("Choose a new or empty directory to preserve existing captures.")
    output_dir.mkdir(parents=True, exist_ok=True)
    config, config_path = _load_config(args.external_config)

    interpreters = {"main": sys.executable}
    for method in ("scvi", "ldvae", "cellvgae", "scgnn"):
        executable = _python_from_config(config, method)
        if executable:
            interpreters[method] = executable

    reports = []
    captured_targets = {}
    for label, executable in interpreters.items():
        normalized = str(Path(executable).absolute())
        if normalized in captured_targets:
            reports.append({"label": label, "same_environment_as": captured_targets[normalized]})
            continue
        captured_targets[normalized] = label
        reports.append(_capture_python(label, executable, output_dir))

    manifest = {
        "captured_at_utc": datetime.now(timezone.utc).isoformat(),
        "project_root": str(PROJECT_ROOT),
        "external_config": str(config_path) if config_path else None,
        "environments": reports,
    }
    manifest_path = output_dir / "manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(f"Environment inventory written to: {output_dir}")
    print(f"Manifest: {manifest_path}")
    failed = [
        item
        for item in reports
        if any(item.get(field) is not None and item[field]["returncode"] != 0
               for field in ("python_info", "pip_freeze", "conda_explicit"))
    ]
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
