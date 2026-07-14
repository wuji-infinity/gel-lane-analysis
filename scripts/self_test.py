#!/usr/bin/env python3
"""Self-contained package and analyzer smoke tests."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

try:
    import numpy as np
    from PIL import Image
except ModuleNotFoundError as exc:
    requirements = Path(__file__).with_name("requirements.txt")
    raise SystemExit(
        f"Missing Python dependency: {exc.name}. Install from {requirements}."
    ) from exc


ROOT = Path(__file__).resolve().parent.parent
ANALYZER = ROOT / "scripts" / "analyze_image.py"


def check_package() -> None:
    required = [
        ROOT / "SKILL.md",
        ROOT / "agents" / "openai.yaml",
        ROOT / "references" / "algorithms.md",
        ROOT / "references" / "analysis-contract.md",
        ROOT / "references" / "domain-map.md",
        ROOT / "references" / "validation.md",
        ROOT / "scripts" / "analyze_image.py",
        ROOT / "scripts" / "generate_tier_a.py",
        ROOT / "scripts" / "requirements.txt",
    ]
    missing = [str(path.relative_to(ROOT)) for path in required if not path.is_file()]
    if missing:
        raise AssertionError(f"Missing package files: {missing}")

    skill = (ROOT / "SKILL.md").read_text(encoding="utf-8")
    if not skill.startswith("---\n"):
        raise AssertionError("SKILL.md is missing YAML frontmatter")
    frontmatter = skill.split("---\n", 2)[1]
    fields = [line.split(":", 1)[0] for line in frontmatter.splitlines() if ":" in line]
    if fields != ["name", "description"]:
        raise AssertionError(f"Unexpected frontmatter fields: {fields}")
    if len(skill.splitlines()) >= 500:
        raise AssertionError("SKILL.md must remain below 500 lines")


def create_pair(directory: Path) -> tuple[Path, Path, Path]:
    height, width = 180, 250
    yy, xx = np.mgrid[:height, :width]
    signal = np.full((height, width), 5535.0, dtype=np.float64)
    centers = [45, 95, 145, 195]
    for lane_index, center in enumerate(centers):
        tracks = [
            (55 - 2 * lane_index, 25000.0),
            (102 - 2 * lane_index, 45000.0),
        ]
        if lane_index == 3:
            tracks.append((142, 18000.0))
        for peak_y, amplitude in tracks:
            signal += amplitude * np.exp(
                -0.5 * ((xx - center) / 8.0) ** 2
                -0.5 * ((yy - peak_y) / 3.0) ** 2
            )
    signal = np.clip(np.rint(signal), 0, 65535).astype(np.uint16)
    dark = (65535 - signal).astype(np.uint16)
    bright = signal
    dark_path = directory / "dark-on-light.tif"
    bright_path = directory / "bright-on-dark.tif"
    dark8_path = directory / "dark-on-light-8bit.tif"
    Image.fromarray(dark).save(dark_path)
    Image.fromarray(bright).save(bright_path)
    Image.fromarray(np.uint8(np.rint(dark.astype(np.float64) / 257.0))).save(dark8_path)
    return dark_path, bright_path, dark8_path


def run_analyzer(image: Path, output: Path, workflow: str) -> dict:
    command = [
        sys.executable,
        str(ANALYZER),
        "--input", str(image),
        "--output", str(output),
        "--expected-lanes", "4",
        "--workflow-mode", workflow,
        "--assay-kind", "western-blot",
        "--polarity", "auto",
        "--min-lane-distance", "30",
    ]
    if workflow == "target-track":
        command.extend(["--min-track-relative-volume", "0.0"])
    completed = subprocess.run(command, check=True, capture_output=True, text=True)
    if not completed.stdout.strip():
        raise AssertionError("Analyzer produced no summary output")
    return json.loads((output / "result.json").read_text(encoding="utf-8"))


def mask_hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    check_package()
    subprocess.run(
        [sys.executable, str(ANALYZER), "--help"],
        check=True,
        capture_output=True,
        text=True,
    )
    with tempfile.TemporaryDirectory(prefix="gel-lane-self-test-") as temp:
        temp_path = Path(temp)
        dark, bright, dark8 = create_pair(temp_path)
        dark_target = run_analyzer(dark, temp_path / "dark-target", "target-track")
        bright_target = run_analyzer(bright, temp_path / "bright-target", "target-track")
        dark8_target = run_analyzer(dark8, temp_path / "dark8-target", "target-track")
        dark_discovery = run_analyzer(dark, temp_path / "dark-discovery", "discovery")

        for result in (dark_target, bright_target, dark8_target, dark_discovery):
            if result["recognition"]["detected_lane_count"] != 4:
                raise AssertionError("Expected exactly four lanes")
            if len(result["provenance"]["algorithm_config_sha256"]) != 64:
                raise AssertionError("Missing deterministic algorithm config hash")
            if not result["artifacts"].get("lane_band_overlay"):
                raise AssertionError("Missing artifact manifest")
            if any("status" not in band["recognition"] for band in result["bands"]):
                raise AssertionError("Band recognition status is incomplete")
        if dark_target["recognition"]["polarity"] != "dark-on-light":
            raise AssertionError("Dark-on-light auto polarity failed")
        if bright_target["recognition"]["polarity"] != "bright-on-dark":
            raise AssertionError("Bright-on-dark auto polarity failed")

        dark_primary = [band for band in dark_target["bands"] if band["is_primary"]]
        bright_primary = [band for band in bright_target["bands"] if band["is_primary"]]
        if len(dark_primary) != 4 or len(bright_primary) != 4:
            raise AssertionError("Expected one primary band per lane")
        if dark8_target["input"]["dtype"] != "uint8":
            raise AssertionError("8-bit input dtype was not preserved")
        if len([band for band in dark8_target["bands"] if band["is_primary"]]) != 4:
            raise AssertionError("8-bit analysis did not find four primary bands")
        if [band["corrected_volume"] for band in dark_primary] != [
            band["corrected_volume"] for band in bright_primary
        ]:
            raise AssertionError("Polarity pair corrected volumes differ")
        if mask_hash(temp_path / "dark-target" / "primary_mask.png") != mask_hash(
            temp_path / "bright-target" / "primary_mask.png"
        ):
            raise AssertionError("Polarity pair primary masks differ")

        accepted_untracked = [
            band
            for band in dark_discovery["bands"]
            if band["accepted"] and band["track_id"] is None
        ]
        if not accepted_untracked:
            raise AssertionError("Discovery mode incorrectly removed a lane-specific band")

        missing_floor = subprocess.run(
            [
                sys.executable,
                str(ANALYZER),
                "--input", str(dark),
                "--output", str(temp_path / "invalid-target"),
                "--expected-lanes", "4",
                "--workflow-mode", "target-track",
            ],
            capture_output=True,
            text=True,
        )
        if missing_floor.returncode == 0 or "requires --min-track-relative-volume" not in missing_floor.stderr:
            raise AssertionError("Target-track mode accepted a missing signal floor")

        print(
            json.dumps(
                {
                    "status": "PASS",
                    "package_files": "complete",
                    "polarity_pair_primary_bands": len(dark_primary),
                    "uint8_primary_bands": 4,
                    "discovery_untracked_bands_preserved": len(accepted_untracked),
                    "missing_target_floor_rejected": True,
                },
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
