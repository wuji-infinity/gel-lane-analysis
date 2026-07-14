#!/usr/bin/env python3
"""Generate deterministic Tier A fixtures for gel lane analysis validation."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image


SCHEMA_VERSION = "gel-lane-analysis/0.1"
UINT16_MAX = int(np.iinfo(np.uint16).max)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("validation-data"),
        help="Dataset root (default: validation-data)",
    )
    return parser.parse_args()


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def save_tiff(path: Path, array: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if array.dtype not in (np.uint8, np.uint16):
        raise ValueError(f"Unsupported TIFF dtype: {array.dtype}")
    Image.fromarray(array).save(path, format="TIFF", compression="raw")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def signal_from_image(image: np.ndarray, polarity: str) -> np.ndarray:
    values = image.astype(np.int64)
    if polarity == "dark-bands-on-light-background":
        return UINT16_MAX - values
    if polarity == "bright-bands-on-dark-background":
        return values
    raise ValueError(f"Unsupported polarity: {polarity}")


def bbox_from_mask(mask: np.ndarray) -> dict[str, int]:
    ys, xs = np.nonzero(mask)
    if len(xs) == 0:
        raise ValueError("Cannot calculate a bounding box for an empty mask")
    x0, x1 = int(xs.min()), int(xs.max()) + 1
    y0, y1 = int(ys.min()), int(ys.max()) + 1
    return {"x": x0, "y": y0, "width": x1 - x0, "height": y1 - y0}


def band_truth(
    band_id: str,
    lane_id: str,
    label: int,
    instance_mask: np.ndarray,
    signal: np.ndarray,
    background_signal: np.ndarray,
    migration_start: int,
    migration_end: int,
    *,
    size: dict[str, Any] | None = None,
    expected_qc: list[str] | None = None,
) -> dict[str, Any]:
    region = instance_mask == label
    if not np.any(region):
        raise ValueError(f"Band {band_id} has an empty mask")

    signal64 = signal.astype(np.float64)
    background64 = background_signal.astype(np.float64)
    corrected = np.maximum(0.0, signal64 - background64)
    bbox = bbox_from_mask(region)
    ys, xs = np.nonzero(region)
    centroid_y = float(ys.mean())
    profile_start = bbox["y"] - migration_start
    profile_end = bbox["y"] + bbox["height"] - migration_start
    profile_peak = (profile_start + profile_end - 1) // 2
    migration_length = migration_end - migration_start
    rf = (
        (centroid_y - migration_start) / (migration_length - 1)
        if migration_length > 1
        else None
    )

    return {
        "band_id": band_id,
        "lane_id": lane_id,
        "mask_label": label,
        "geometry": {
            "bbox": bbox,
            "centroid": [float(xs.mean()), centroid_y],
            "profile_start": profile_start,
            "profile_peak": profile_peak,
            "profile_end": profile_end,
        },
        "measurement": {
            "pixel_count": int(region.sum()),
            "raw_volume": float(signal64[region].sum()),
            "background_volume": float(background64[region].sum()),
            "corrected_volume": float(corrected[region].sum()),
            "max_corrected_intensity": float(corrected[region].max()),
            "mean_corrected_intensity": float(corrected[region].mean()),
        },
        "migration": {
            "distance_px": centroid_y - migration_start,
            "rf": rf,
        },
        "size": size,
        "expected_qc": expected_qc or [],
    }


class DatasetWriter:
    def __init__(self, output_root: Path) -> None:
        self.output_root = output_root.resolve()
        self.tier_root = self.output_root / "tier-a-synthetic"
        self.images_dir = self.tier_root / "images"
        self.truth_dir = self.tier_root / "ground-truth"
        self.mask_dir = self.tier_root / "masks"
        self.background_dir = self.tier_root / "background"
        self.registry: list[dict[str, Any]] = []

    def add_case(
        self,
        *,
        case_id: str,
        image: np.ndarray,
        polarity: str,
        features: list[str],
        ground_truth: dict[str, Any],
        lane_mask: np.ndarray | None,
        band_mask: np.ndarray | None,
        background_signal: np.ndarray | None,
        expected_status: str = "completed",
        assay_kind: str = "protein-gel",
    ) -> None:
        if image.dtype != np.uint16:
            raise ValueError(f"{case_id}: expected uint16 image")

        image_path = self.images_dir / f"{case_id}.tif"
        truth_path = self.truth_dir / f"{case_id}.json"
        save_tiff(image_path, image)

        artifact_refs: dict[str, str] = {}
        if lane_mask is not None:
            lane_path = self.mask_dir / f"{case_id}-lanes.tif"
            save_tiff(lane_path, lane_mask.astype(np.uint16))
            artifact_refs["lane_instance_mask_ref"] = lane_path.relative_to(
                self.output_root
            ).as_posix()
        if band_mask is not None:
            band_path = self.mask_dir / f"{case_id}-bands.tif"
            save_tiff(band_path, band_mask.astype(np.uint16))
            artifact_refs["band_instance_mask_ref"] = band_path.relative_to(
                self.output_root
            ).as_posix()
        if background_signal is not None:
            background_path = self.background_dir / f"{case_id}-signal.tif"
            save_tiff(background_path, background_signal.astype(np.uint16))
            artifact_refs["background_signal_ref"] = background_path.relative_to(
                self.output_root
            ).as_posix()

        full_truth = {
            "schema_version": SCHEMA_VERSION,
            "case_id": case_id,
            "image": {
                "source_ref": image_path.relative_to(self.output_root).as_posix(),
                "source_sha256": sha256_file(image_path),
                "width": int(image.shape[1]),
                "height": int(image.shape[0]),
                "dtype": "uint16",
                "bit_depth": 16,
            },
            "assay": {
                "kind": assay_kind,
                "signal_polarity": polarity,
                "migration_axis": "top-to-bottom",
            },
            "expected_status": expected_status,
            "artifacts": artifact_refs,
            **ground_truth,
        }
        write_json(truth_path, full_truth)

        self.registry.append(
            {
                "case_id": case_id,
                "tier": "A",
                "image_ref": image_path.relative_to(self.output_root).as_posix(),
                "image_sha256": full_truth["image"]["source_sha256"],
                "assay_kind": assay_kind,
                "bit_depth": 16,
                "signal_polarity": polarity,
                "features": features,
                "ground_truth_ref": truth_path.relative_to(
                    self.output_root
                ).as_posix(),
                "expected_status": expected_status,
                "license": "project-generated",
                "split": "test",
            }
        )

    def finish(self) -> None:
        registry_path = self.output_root / "registry.jsonl"
        registry_path.parent.mkdir(parents=True, exist_ok=True)
        lines = [json.dumps(item, ensure_ascii=False, sort_keys=True) for item in self.registry]
        registry_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def make_empty_case(writer: DatasetWriter) -> None:
    image = np.full((192, 256), UINT16_MAX, dtype=np.uint16)
    zeros = np.zeros_like(image, dtype=np.uint16)
    writer.add_case(
        case_id="A-EMPTY-001",
        image=image,
        polarity="dark-bands-on-light-background",
        features=["blank", "no-lanes", "known-background"],
        ground_truth={
            "analysis_region": {"roi": {"x": 0, "y": 0, "width": 256, "height": 192}},
            "lanes": [],
            "bands": [],
            "expected_qc": ["NO_LANES_FOUND"],
        },
        lane_mask=zeros,
        band_mask=zeros,
        background_signal=zeros,
        expected_status="completed-with-warnings",
    )


def straight_fixture() -> tuple[
    np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[str, Any]
]:
    height, width = 384, 512
    background_raw = 60000
    image = np.full((height, width), background_raw, dtype=np.uint16)
    background_signal = np.full(
        (height, width), UINT16_MAX - background_raw, dtype=np.uint16
    )
    lane_mask = np.zeros((height, width), dtype=np.uint16)
    band_mask = np.zeros((height, width), dtype=np.uint16)
    migration_start, migration_end = 40, 350
    centers = [72, 192, 312, 432]
    lane_width = 32
    lane_defs: list[dict[str, Any]] = []
    label = 1

    for lane_index, center_x in enumerate(centers, start=1):
        lane_id = f"lane-{lane_index:03d}"
        x0, x1 = center_x - lane_width // 2, center_x + lane_width // 2
        lane_mask[migration_start:migration_end, x0:x1] = lane_index
        lane_bands: list[dict[str, Any]] = []
        for band_index, (y0, band_height, raw_value) in enumerate(
            [(92, 8, 10000), (178, 10, 18000), (268, 12, 26000)],
            start=1,
        ):
            y_shift = (lane_index - 1) * 2
            by0 = y0 + y_shift
            by1 = by0 + band_height
            image[by0:by1, x0:x1] = raw_value + (lane_index - 1) * 1000
            band_mask[by0:by1, x0:x1] = label
            lane_bands.append(
                {
                    "band_id": f"band-{lane_index:03d}-{band_index:03d}",
                    "label": label,
                }
            )
            label += 1
        lane_defs.append(
            {
                "lane_id": lane_id,
                "order": lane_index - 1,
                "geometry": {
                    "centerline": [
                        [float(center_x), float(migration_start)],
                        [float(center_x), float(migration_end - 1)],
                    ],
                    "width_px": float(lane_width),
                    "migration_start": migration_start,
                    "migration_end": migration_end,
                },
                "band_refs": lane_bands,
            }
        )

    signal = signal_from_image(image, "dark-bands-on-light-background")
    bands = []
    for lane in lane_defs:
        for band_ref in lane["band_refs"]:
            bands.append(
                band_truth(
                    band_ref["band_id"],
                    lane["lane_id"],
                    band_ref["label"],
                    band_mask,
                    signal,
                    background_signal,
                    migration_start,
                    migration_end,
                )
            )
    for lane in lane_defs:
        lane.pop("band_refs")

    truth = {
        "analysis_region": {
            "roi": {"x": 32, "y": migration_start, "width": 448, "height": 310},
            "migration_start": migration_start,
            "migration_end": migration_end,
        },
        "lanes": lane_defs,
        "bands": bands,
        "background": {"kind": "constant", "signal_value": UINT16_MAX - background_raw},
        "expected_qc": [],
    }
    return image, lane_mask, band_mask, background_signal, truth


def make_straight_and_polarity_cases(writer: DatasetWriter) -> None:
    image, lane_mask, band_mask, background_signal, truth = straight_fixture()
    writer.add_case(
        case_id="A-STRAIGHT-001",
        image=image,
        polarity="dark-bands-on-light-background",
        features=["straight-lanes", "discrete-bands", "known-volume", "known-background"],
        ground_truth=truth,
        lane_mask=lane_mask,
        band_mask=band_mask,
        background_signal=background_signal,
    )

    inverted = (UINT16_MAX - image.astype(np.int64)).astype(np.uint16)
    writer.add_case(
        case_id="A-POLARITY-PAIR-001B",
        image=inverted,
        polarity="bright-bands-on-dark-background",
        features=["polarity-pair", "straight-lanes", "known-volume"],
        ground_truth={**truth, "paired_case_id": "A-STRAIGHT-001"},
        lane_mask=lane_mask,
        band_mask=band_mask,
        background_signal=background_signal,
    )


def make_curved_case(writer: DatasetWriter) -> None:
    height, width = 320, 384
    background_raw = 62000
    image = np.full((height, width), background_raw, dtype=np.uint16)
    background_signal = np.full(
        (height, width), UINT16_MAX - background_raw, dtype=np.uint16
    )
    lane_mask = np.zeros((height, width), dtype=np.uint16)
    band_mask = np.zeros((height, width), dtype=np.uint16)
    migration_start, migration_end = 30, 290
    lane_width = 24
    bases = [82, 192, 302]
    lane_defs: list[dict[str, Any]] = []
    label = 1

    for lane_index, base_x in enumerate(bases, start=1):
        lane_id = f"lane-{lane_index:03d}"
        centers: list[tuple[int, int]] = []
        for y in range(migration_start, migration_end):
            phase = 2.0 * math.pi * (y - migration_start) / (migration_end - migration_start)
            center_x = int(round(base_x + 12.0 * math.sin(phase)))
            centers.append((center_x, y))
            x0, x1 = center_x - lane_width // 2, center_x + lane_width // 2
            lane_mask[y, x0:x1] = lane_index

        lane_bands: list[dict[str, Any]] = []
        for band_index, (y0, band_height, raw_value) in enumerate(
            [(88, 8, 9000), (164, 11, 17000), (242, 14, 25000)],
            start=1,
        ):
            for y in range(y0, y0 + band_height):
                center_x = centers[y - migration_start][0]
                x0, x1 = center_x - lane_width // 2, center_x + lane_width // 2
                image[y, x0:x1] = raw_value + (lane_index - 1) * 800
                band_mask[y, x0:x1] = label
            lane_bands.append(
                {
                    "band_id": f"band-{lane_index:03d}-{band_index:03d}",
                    "label": label,
                }
            )
            label += 1

        centerline = [
            [float(centers[index][0]), float(centers[index][1])]
            for index in range(0, len(centers), 10)
        ]
        centerline.append([float(centers[-1][0]), float(centers[-1][1])])
        lane_defs.append(
            {
                "lane_id": lane_id,
                "order": lane_index - 1,
                "geometry": {
                    "centerline": centerline,
                    "width_px": float(lane_width),
                    "migration_start": migration_start,
                    "migration_end": migration_end,
                },
                "band_refs": lane_bands,
            }
        )

    signal = signal_from_image(image, "dark-bands-on-light-background")
    bands = []
    for lane in lane_defs:
        for band_ref in lane["band_refs"]:
            bands.append(
                band_truth(
                    band_ref["band_id"],
                    lane["lane_id"],
                    band_ref["label"],
                    band_mask,
                    signal,
                    background_signal,
                    migration_start,
                    migration_end,
                )
            )
        lane.pop("band_refs")

    writer.add_case(
        case_id="A-CURVED-001",
        image=image,
        polarity="dark-bands-on-light-background",
        features=["curved-lanes", "instance-masks", "known-volume", "known-background"],
        ground_truth={
            "analysis_region": {
                "roi": {"x": 48, "y": migration_start, "width": 288, "height": 260},
                "migration_start": migration_start,
                "migration_end": migration_end,
            },
            "lanes": lane_defs,
            "bands": bands,
            "background": {"kind": "constant", "signal_value": UINT16_MAX - background_raw},
            "expected_qc": [],
        },
        lane_mask=lane_mask,
        band_mask=band_mask,
        background_signal=background_signal,
    )


def make_linear_background_case(writer: DatasetWriter) -> None:
    height, width = 300, 400
    y = np.arange(height, dtype=np.int64)[:, None]
    background_raw = np.broadcast_to(50000 + 40 * y, (height, width)).copy()
    image = background_raw.astype(np.uint16)
    background_signal = (UINT16_MAX - background_raw).astype(np.uint16)
    lane_mask = np.zeros((height, width), dtype=np.uint16)
    band_mask = np.zeros((height, width), dtype=np.uint16)
    migration_start, migration_end = 20, 280
    lane_width = 36
    lanes: list[dict[str, Any]] = []
    bands: list[dict[str, Any]] = []
    label = 1

    for lane_index, center_x in enumerate([130, 270], start=1):
        lane_id = f"lane-{lane_index:03d}"
        x0, x1 = center_x - lane_width // 2, center_x + lane_width // 2
        lane_mask[migration_start:migration_end, x0:x1] = lane_index
        lanes.append(
            {
                "lane_id": lane_id,
                "order": lane_index - 1,
                "geometry": {
                    "centerline": [
                        [float(center_x), float(migration_start)],
                        [float(center_x), float(migration_end - 1)],
                    ],
                    "width_px": float(lane_width),
                    "migration_start": migration_start,
                    "migration_end": migration_end,
                },
            }
        )
        for band_index, (y0, band_height, delta) in enumerate(
            [(82, 9, 25000), (184, 13, 18000)], start=1
        ):
            region_background = background_raw[y0 : y0 + band_height, x0:x1]
            image[y0 : y0 + band_height, x0:x1] = np.maximum(
                0, region_background - delta - 500 * (lane_index - 1)
            ).astype(np.uint16)
            band_mask[y0 : y0 + band_height, x0:x1] = label
            label += 1

    signal = signal_from_image(image, "dark-bands-on-light-background")
    for label_value in range(1, label):
        lane_index = (label_value - 1) // 2 + 1
        band_index = (label_value - 1) % 2 + 1
        bands.append(
            band_truth(
                f"band-{lane_index:03d}-{band_index:03d}",
                f"lane-{lane_index:03d}",
                label_value,
                band_mask,
                signal,
                background_signal,
                migration_start,
                migration_end,
            )
        )

    writer.add_case(
        case_id="A-LINEAR-BG-001",
        image=image,
        polarity="dark-bands-on-light-background",
        features=["straight-lanes", "linear-background", "known-background", "known-volume"],
        ground_truth={
            "analysis_region": {
                "roi": {"x": 80, "y": migration_start, "width": 240, "height": 260},
                "migration_start": migration_start,
                "migration_end": migration_end,
            },
            "lanes": lanes,
            "bands": bands,
            "background": {"kind": "linear-y", "raw_start": 50000, "raw_step_per_y": 40},
            "expected_qc": [],
        },
        lane_mask=lane_mask,
        band_mask=band_mask,
        background_signal=background_signal,
    )


def make_odd_width_case(writer: DatasetWriter) -> None:
    height, width = 160, 160
    background_raw = 60000
    image = np.full((height, width), background_raw, dtype=np.uint16)
    background_signal = np.full(
        (height, width), UINT16_MAX - background_raw, dtype=np.uint16
    )
    lane_mask = np.zeros_like(image, dtype=np.uint16)
    band_mask = np.zeros_like(image, dtype=np.uint16)
    migration_start, migration_end = 10, 150
    center_x, lane_width = 80, 5
    x0 = center_x - lane_width // 2
    x1 = x0 + lane_width
    lane_mask[migration_start:migration_end, x0:x1] = 1
    image[70:80, x0:x1] = 10000
    band_mask[70:80, x0:x1] = 1
    signal = signal_from_image(image, "dark-bands-on-light-background")
    band = band_truth(
        "band-001-001",
        "lane-001",
        1,
        band_mask,
        signal,
        background_signal,
        migration_start,
        migration_end,
    )
    if band["measurement"]["pixel_count"] != lane_width * 10:
        raise AssertionError("Odd-width fixture did not sample exactly W columns")

    writer.add_case(
        case_id="A-ODD-WIDTH-001",
        image=image,
        polarity="dark-bands-on-light-background",
        features=["odd-lane-width", "known-volume", "sample-count"],
        ground_truth={
            "analysis_region": {
                "roi": {
                    "x": x0,
                    "y": migration_start,
                    "width": lane_width,
                    "height": migration_end - migration_start,
                },
                "migration_start": migration_start,
                "migration_end": migration_end,
            },
            "lanes": [
                {
                    "lane_id": "lane-001",
                    "order": 0,
                    "geometry": {
                        "centerline": [
                            [float(center_x), float(migration_start)],
                            [float(center_x), float(migration_end - 1)],
                        ],
                        "width_px": float(lane_width),
                        "migration_start": migration_start,
                        "migration_end": migration_end,
                    },
                }
            ],
            "bands": [band],
            "background": {
                "kind": "constant",
                "signal_value": UINT16_MAX - background_raw,
            },
            "expected_sample_columns": lane_width,
            "expected_qc": [],
        },
        lane_mask=lane_mask,
        band_mask=band_mask,
        background_signal=background_signal,
    )


def make_saturation_case(writer: DatasetWriter) -> None:
    height, width = 240, 256
    image = np.zeros((height, width), dtype=np.uint16)
    background_signal = np.zeros_like(image, dtype=np.uint16)
    lane_mask = np.zeros_like(image, dtype=np.uint16)
    band_mask = np.zeros_like(image, dtype=np.uint16)
    migration_start, migration_end = 20, 220
    center_x, lane_width = 128, 40
    x0, x1 = center_x - lane_width // 2, center_x + lane_width // 2
    lane_mask[migration_start:migration_end, x0:x1] = 1
    band_mask[100:116, x0:x1] = 1
    image[100:116, x0:x1] = UINT16_MAX
    signal = signal_from_image(image, "bright-bands-on-dark-background")
    band = band_truth(
        "band-001-001",
        "lane-001",
        1,
        band_mask,
        signal,
        background_signal,
        migration_start,
        migration_end,
        expected_qc=["SATURATED_BAND"],
    )

    writer.add_case(
        case_id="A-SATURATION-001",
        image=image,
        polarity="bright-bands-on-dark-background",
        features=["saturated-band", "known-volume", "qc"],
        ground_truth={
            "analysis_region": {
                "roi": {"x": x0, "y": migration_start, "width": lane_width, "height": 200},
                "migration_start": migration_start,
                "migration_end": migration_end,
            },
            "lanes": [
                {
                    "lane_id": "lane-001",
                    "order": 0,
                    "geometry": {
                        "centerline": [
                            [float(center_x), float(migration_start)],
                            [float(center_x), float(migration_end - 1)],
                        ],
                        "width_px": float(lane_width),
                        "migration_start": migration_start,
                        "migration_end": migration_end,
                    },
                }
            ],
            "bands": [band],
            "background": {"kind": "constant", "signal_value": 0},
            "expected_qc": ["SATURATED_BAND"],
        },
        lane_mask=lane_mask,
        band_mask=band_mask,
        background_signal=background_signal,
        expected_status="completed-with-warnings",
    )


def make_mw_fit_case(writer: DatasetWriter) -> None:
    height, width = 320, 256
    background_raw = 60000
    image = np.full((height, width), background_raw, dtype=np.uint16)
    background_signal = np.full(
        (height, width), UINT16_MAX - background_raw, dtype=np.uint16
    )
    lane_mask = np.zeros_like(image, dtype=np.uint16)
    band_mask = np.zeros_like(image, dtype=np.uint16)
    migration_start, migration_end = 20, 300
    center_x, lane_width = 128, 40
    x0, x1 = center_x - lane_width // 2, center_x + lane_width // 2
    lane_mask[migration_start:migration_end, x0:x1] = 1
    marker_sizes = [250.0, 150.0, 100.0, 75.0, 50.0, 37.0]
    target_slope, target_intercept = -1.2, 2.6
    bands: list[dict[str, Any]] = []

    for label, marker_size in enumerate(marker_sizes, start=1):
        target_rf = (math.log10(marker_size) - target_intercept) / target_slope
        center_y = int(round(migration_start + target_rf * (migration_end - migration_start - 1)))
        y0, y1 = center_y - 3, center_y + 4
        image[y0:y1, x0:x1] = 10000 + label * 500
        band_mask[y0:y1, x0:x1] = label

    signal = signal_from_image(image, "dark-bands-on-light-background")
    for label, marker_size in enumerate(marker_sizes, start=1):
        bands.append(
            band_truth(
                f"band-001-{label:03d}",
                "lane-001",
                label,
                band_mask,
                signal,
                background_signal,
                migration_start,
                migration_end,
                size={"value": marker_size, "unit": "kDa", "role": "marker"},
            )
        )

    rf_values = np.array([band["migration"]["rf"] for band in bands], dtype=np.float64)
    log_sizes = np.log10(np.array(marker_sizes, dtype=np.float64))
    matrix = np.column_stack([rf_values, np.ones_like(rf_values)])
    fitted_slope, fitted_intercept = np.linalg.lstsq(matrix, log_sizes, rcond=None)[0]
    residuals = log_sizes - (fitted_slope * rf_values + fitted_intercept)
    rmse = float(np.sqrt(np.mean(residuals**2)))

    writer.add_case(
        case_id="A-MW-FIT-001",
        image=image,
        polarity="dark-bands-on-light-background",
        features=["protein-ladder", "linear-log10", "known-calibration"],
        ground_truth={
            "analysis_region": {
                "roi": {"x": x0, "y": migration_start, "width": lane_width, "height": 280},
                "migration_start": migration_start,
                "migration_end": migration_end,
            },
            "lanes": [
                {
                    "lane_id": "lane-001",
                    "order": 0,
                    "sample_id": "marker",
                    "role": "ladder",
                    "geometry": {
                        "centerline": [
                            [float(center_x), float(migration_start)],
                            [float(center_x), float(migration_end - 1)],
                        ],
                        "width_px": float(lane_width),
                        "migration_start": migration_start,
                        "migration_end": migration_end,
                    },
                }
            ],
            "bands": bands,
            "background": {"kind": "constant", "signal_value": UINT16_MAX - background_raw},
            "calibration": {
                "kind": "protein-mw",
                "unit": "kDa",
                "model": "linear-log10",
                "marker_band_ids": [band["band_id"] for band in bands],
                "expected_parameters": {
                    "slope": float(fitted_slope),
                    "intercept": float(fitted_intercept),
                    "rmse_log10": rmse,
                },
            },
            "expected_qc": [],
        },
        lane_mask=lane_mask,
        band_mask=band_mask,
        background_signal=background_signal,
    )


def validate_generated_dataset(output_root: Path) -> dict[str, Any]:
    registry_path = output_root / "registry.jsonl"
    entries = [json.loads(line) for line in registry_path.read_text(encoding="utf-8").splitlines() if line]
    if len(entries) != 8:
        raise AssertionError(f"Expected 8 cases, found {len(entries)}")

    case_ids = [entry["case_id"] for entry in entries]
    if len(case_ids) != len(set(case_ids)):
        raise AssertionError("Duplicate case IDs in registry")

    total_bands = 0
    for entry in entries:
        image_path = output_root / entry["image_ref"]
        truth_path = output_root / entry["ground_truth_ref"]
        if sha256_file(image_path) != entry["image_sha256"]:
            raise AssertionError(f"Hash mismatch for {entry['case_id']}")
        truth = json.loads(truth_path.read_text(encoding="utf-8"))
        if truth["schema_version"] != SCHEMA_VERSION:
            raise AssertionError(f"Schema mismatch for {entry['case_id']}")
        with Image.open(image_path) as loaded:
            loaded_array = np.array(loaded)
        if loaded_array.dtype != np.uint16:
            raise AssertionError(f"Bit depth lost for {entry['case_id']}: {loaded_array.dtype}")
        total_bands += len(truth.get("bands", []))
        for band in truth.get("bands", []):
            measurement = band["measurement"]
            if measurement["corrected_volume"] < 0:
                raise AssertionError(f"Negative corrected volume in {entry['case_id']}")
            expected = measurement["raw_volume"] - measurement["background_volume"]
            if not math.isclose(measurement["corrected_volume"], expected, rel_tol=0, abs_tol=1e-6):
                raise AssertionError(f"Unexpected volume identity in {entry['case_id']}")

    straight_truth = json.loads(
        (output_root / "tier-a-synthetic/ground-truth/A-STRAIGHT-001.json").read_text(
            encoding="utf-8"
        )
    )
    inverted_truth = json.loads(
        (output_root / "tier-a-synthetic/ground-truth/A-POLARITY-PAIR-001B.json").read_text(
            encoding="utf-8"
        )
    )
    straight_volumes = [band["measurement"]["corrected_volume"] for band in straight_truth["bands"]]
    inverted_volumes = [band["measurement"]["corrected_volume"] for band in inverted_truth["bands"]]
    if straight_volumes != inverted_volumes:
        raise AssertionError("Polarity pair does not preserve corrected volumes")

    return {"case_count": len(entries), "band_count": total_bands, "case_ids": case_ids}


def main() -> None:
    args = parse_args()
    writer = DatasetWriter(args.output)
    make_empty_case(writer)
    make_straight_and_polarity_cases(writer)
    make_curved_case(writer)
    make_linear_background_case(writer)
    make_odd_width_case(writer)
    make_saturation_case(writer)
    make_mw_fit_case(writer)
    writer.finish()
    summary = validate_generated_dataset(writer.output_root)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
