#!/usr/bin/env python3
"""Portable deterministic analyzer for straight grayscale gel/blot lanes."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

try:
    import numpy as np
    from PIL import Image, ImageDraw
except ModuleNotFoundError as exc:
    requirements = Path(__file__).with_name("requirements.txt")
    raise SystemExit(
        f"Missing Python dependency: {exc.name}. Install from {requirements}."
    ) from exc


def moving_average(values: np.ndarray, width: int) -> np.ndarray:
    if width <= 1:
        return values.astype(np.float64, copy=True)
    kernel = np.ones(width, dtype=np.float64) / width
    return np.convolve(values, kernel, mode="same")


def median_mad(values: np.ndarray) -> tuple[float, float]:
    values = np.asarray(values, dtype=np.float64)
    median = float(np.median(values))
    mad = float(np.median(np.abs(values - median)))
    return median, mad


def exact_window(center: float, width: int, limit: int) -> tuple[int, int]:
    width = min(width, limit)
    x0 = int(round(center)) - width // 2
    x0 = min(max(x0, 0), limit - width)
    return x0, x0 + width


def midpoint_lane_bounds(centers: list[int], limit: int) -> list[tuple[int, int]]:
    """Partition the lane region at adjacent center midpoints without gaps."""
    if len(centers) < 2:
        raise ValueError("At least two lane centers are required for midpoint bounds")
    boundaries = [int(round(centers[0] - (centers[1] - centers[0]) / 2.0))]
    boundaries.extend(int(round((left + right) / 2.0)) for left, right in zip(centers, centers[1:]))
    boundaries.append(int(round(centers[-1] + (centers[-1] - centers[-2]) / 2.0)))
    boundaries = [min(max(value, 0), limit) for value in boundaries]
    if any(right <= left for left, right in zip(boundaries, boundaries[1:])):
        raise RuntimeError(f"Invalid midpoint lane boundaries: {boundaries}")
    return list(zip(boundaries[:-1], boundaries[1:]))


def shift_mask(mask: np.ndarray, dy: int, dx: int) -> np.ndarray:
    shifted = np.zeros_like(mask, dtype=bool)
    src_y0, src_y1 = max(0, -dy), min(mask.shape[0], mask.shape[0] - dy)
    src_x0, src_x1 = max(0, -dx), min(mask.shape[1], mask.shape[1] - dx)
    dst_y0, dst_y1 = src_y0 + dy, src_y1 + dy
    dst_x0, dst_x1 = src_x0 + dx, src_x1 + dx
    shifted[dst_y0:dst_y1, dst_x0:dst_x1] = mask[src_y0:src_y1, src_x0:src_x1]
    return shifted


def binary_dilate(mask: np.ndarray, radius: int) -> np.ndarray:
    result = mask.astype(bool, copy=True)
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            result |= shift_mask(mask, dy, dx)
    return result


def mask_contour(mask: np.ndarray) -> np.ndarray:
    eroded = mask.astype(bool, copy=True)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            eroded &= shift_mask(mask, dy, dx)
    return mask & ~eroded


def local_maxima(values: np.ndarray, start: int, stop: int) -> list[int]:
    return [
        i
        for i in range(max(1, start), min(len(values) - 1, stop))
        if values[i] >= values[i - 1] and values[i] >= values[i + 1]
    ]


def select_spaced_peaks(
    values: np.ndarray,
    candidates: list[int],
    count: int,
    minimum_distance: int,
) -> list[int]:
    selected: list[int] = []
    for index in sorted(candidates, key=lambda i: (-values[i], i)):
        if all(abs(index - other) >= minimum_distance for other in selected):
            selected.append(index)
        if len(selected) == count:
            break
    return sorted(selected)


def component_near_peak(mask: np.ndarray, peak_row: int) -> np.ndarray:
    """Keep threshold components touching the central three rows."""
    height, width = mask.shape
    visited = np.zeros_like(mask, dtype=bool)
    kept = np.zeros_like(mask, dtype=bool)
    for y in range(height):
        for x in range(width):
            if not mask[y, x] or visited[y, x]:
                continue
            stack = [(y, x)]
            visited[y, x] = True
            pixels: list[tuple[int, int]] = []
            touches_peak = False
            while stack:
                cy, cx = stack.pop()
                pixels.append((cy, cx))
                touches_peak = touches_peak or abs(cy - peak_row) <= 2
                for dy in (-1, 0, 1):
                    for dx in (-1, 0, 1):
                        if not (dx or dy):
                            continue
                        ny, nx = cy + dy, cx + dx
                        if (
                            0 <= ny < height
                            and 0 <= nx < width
                            and mask[ny, nx]
                            and not visited[ny, nx]
                        ):
                            visited[ny, nx] = True
                            stack.append((ny, nx))
            if touches_peak and len(pixels) >= 3:
                for py, px in pixels:
                    kept[py, px] = True
    return kept


def detect_lane_centers(
    signal: np.ndarray,
    y0: int,
    y1: int,
    expected_lanes: int,
    minimum_distance: int,
) -> tuple[list[int], np.ndarray]:
    cap = float(np.percentile(signal, 99.7))
    column_profile = np.minimum(signal[y0:y1], cap).sum(axis=0, dtype=np.float64)
    column_profile = moving_average(column_profile, 5)
    candidates = local_maxima(column_profile, 3, signal.shape[1] - 3)

    # A spacing floor prevents two shoulders of one broad band becoming two lanes.
    rough_centers = select_spaced_peaks(
        column_profile, candidates, expected_lanes, minimum_distance
    )
    if len(rough_centers) != expected_lanes:
        raise RuntimeError(
            f"Expected {expected_lanes} lane centers but detected {len(rough_centers)}"
        )

    # Broad or saturated bands can place a projection maximum on one shoulder.
    # Fit the lane sequence first, then use a local center of mass around each
    # expected position. This retains image evidence while regularizing spacing.
    lane_index = np.arange(expected_lanes, dtype=np.float64)
    slope, intercept = np.polyfit(lane_index, np.asarray(rough_centers), 1)
    predicted = intercept + slope * lane_index
    half_window = max(5, int(round(abs(slope) * 0.38)))
    refined: list[int] = []
    for center in predicted:
        lo = max(0, int(round(center)) - half_window)
        hi = min(len(column_profile), int(round(center)) + half_window + 1)
        local = column_profile[lo:hi].astype(np.float64)
        weights = np.maximum(0.0, local - float(np.percentile(local, 10)))
        if float(weights.sum()) > 0:
            coordinate = float(np.sum((np.arange(lo, hi) * weights)) / weights.sum())
        else:
            coordinate = center
        refined.append(int(round(coordinate)))
    return refined, column_profile


def detect_band_peaks(
    profile: np.ndarray,
    y0: int,
    y1: int,
    maximum_bands: int = 6,
    height_sigma: float = 6.0,
    height_fraction: float = 0.018,
    prominence_sigma: float = 3.0,
    prominence_fraction: float = 0.01,
    minimum_distance: int = 8,
) -> list[int]:
    smoothed = moving_average(profile, 5)
    outside = np.concatenate((smoothed[: max(1, y0 - 5)], smoothed[min(len(smoothed), y1 + 5) :]))
    baseline, noise_mad = median_mad(outside if outside.size else smoothed)
    peak_value = float(np.max(smoothed[y0:y1]))
    amplitude = max(1.0, peak_value - baseline)
    minimum_height = baseline + max(
        height_sigma * 1.4826 * noise_mad, height_fraction * amplitude
    )

    candidates = []
    for y in local_maxima(smoothed, y0, y1):
        left = float(np.min(smoothed[max(y0, y - 10) : y + 1]))
        right = float(np.min(smoothed[y : min(y1, y + 11)]))
        prominence = float(smoothed[y]) - max(left, right)
        if smoothed[y] >= minimum_height and prominence >= max(
            prominence_sigma * noise_mad, prominence_fraction * amplitude
        ):
            candidates.append(y)

    selected = select_spaced_peaks(
        smoothed, candidates, maximum_bands, minimum_distance
    )
    return sorted(selected)


def band_y_bounds(profile: np.ndarray, peak: int, y0: int, y1: int) -> tuple[int, int]:
    smoothed = moving_average(profile, 3)
    local_floor = float(np.percentile(smoothed[max(y0, peak - 14) : min(y1, peak + 15)], 15))
    cutoff = local_floor + 0.18 * max(1.0, float(smoothed[peak]) - local_floor)
    top = peak
    while top > max(y0, peak - 10) and smoothed[top] > cutoff:
        top -= 1
    bottom = peak
    while bottom < min(y1 - 1, peak + 10) and smoothed[bottom] > cutoff:
        bottom += 1
    top = min(top, peak - 3)
    bottom = max(bottom + 1, peak + 4)
    return max(y0, top), min(y1, bottom)


def quantify_band(
    image: np.ndarray,
    signal: np.ndarray,
    lane_id: int,
    band_id: int,
    center_x: int,
    peak_y: int,
    x0: int,
    x1: int,
    y0: int,
    y1: int,
    mask_sigma: float,
    threshold_floor: float,
    saturated_pixel_value: int,
) -> tuple[dict, np.ndarray]:
    height, width = image.shape
    rx0, rx1 = max(0, x0 - 2), min(width, x1 + 2)
    ry0, ry1 = max(0, y0 - 4), min(height, y1 + 4)
    ring_values = signal[ry0:ry1, rx0:rx1].copy()
    ring_mask = np.ones(ring_values.shape, dtype=bool)
    ring_mask[y0 - ry0 : y1 - ry0, x0 - rx0 : x1 - rx0] = False
    ring = ring_values[ring_mask]
    background, background_mad = median_mad(ring)

    region = signal[y0:y1, x0:x1]
    dynamic = max(1.0, float(np.max(region)) - background)
    sigma = 1.4826 * background_mad
    threshold_delta = max(mask_sigma * sigma, 0.025 * dynamic, threshold_floor)
    threshold = background + threshold_delta
    initial_mask = region > threshold
    mask = component_near_peak(initial_mask, peak_y - y0)
    if not np.any(mask):
        mask = initial_mask

    values = region[mask].astype(np.float64)
    original_values = image[y0:y1, x0:x1][mask].astype(np.float64)
    corrected = np.maximum(0.0, values - background)
    rectangle_corrected = np.maximum(0.0, region.astype(np.float64) - background)
    area = int(mask.sum())
    corrected_volume = float(corrected.sum(dtype=np.float64))
    raw_volume = float(values.sum(dtype=np.float64))
    background_volume = float(background * area)
    saturation_fraction = (
        float(np.mean(original_values == saturated_pixel_value)) if area else 0.0
    )
    snr = float(np.mean(corrected) / max(sigma, 1.0)) if area else 0.0

    def volume_at_scale(scale: float) -> float:
        variant = component_near_peak(region > background + threshold_delta * scale, peak_y - y0)
        vals = region[variant].astype(np.float64)
        return float(np.maximum(0.0, vals - background).sum(dtype=np.float64))

    low_volume = volume_at_scale(0.9)
    high_volume = volume_at_scale(1.1)
    sensitivity = (
        max(abs(low_volume - corrected_volume), abs(high_volume - corrected_volume))
        / corrected_volume
        if corrected_volume > 0
        else 0.0
    )
    flags: list[str] = []
    if saturation_fraction >= 0.01:
        flags.append("saturated_core")
    if sensitivity > 0.10:
        flags.append("threshold_sensitive")
    if area < 8:
        flags.append("small_mask")

    result = {
        "lane_id": lane_id,
        "band_id": band_id,
        "center_x": center_x,
        "peak_y": peak_y,
        "bbox": {"x0": x0, "y0": y0, "x1": x1, "y1": y1},
        "mask_area_px": area,
        "background_signal": background,
        "background_mad": background_mad,
        "background_method": "preliminary_rectangular_ring_median",
        "mask_threshold_signal": threshold,
        "raw_volume": raw_volume,
        "background_volume": background_volume,
        "corrected_volume": corrected_volume,
        "rectangle_corrected_volume": float(rectangle_corrected.sum(dtype=np.float64)),
        "mean_original_intensity": float(np.mean(original_values)) if area else None,
        "saturation_fraction": saturation_fraction,
        "snr": snr,
        "threshold_sensitivity_fraction": sensitivity,
        "qc_flags": flags,
        "accepted": area >= 8 and corrected_volume > 0,
    }
    full_mask = np.zeros_like(image, dtype=bool)
    full_mask[y0:y1, x0:x1] = mask
    return result, full_mask


def group_band_tracks(
    bands: list[dict],
    lane_count: int,
    minimum_support: int,
    residual_limit: float = 3.5,
) -> tuple[list[dict], int | None]:
    """Group per-lane peaks into coherent cross-lane tracks."""
    eligible = [band for band in bands if band["accepted"]]
    strongest = []
    for lane_id in range(1, lane_count + 1):
        lane_bands = [band for band in eligible if band["lane_id"] == lane_id]
        if lane_bands:
            strongest.append(max(lane_bands, key=lambda band: band["corrected_volume"]))
    if len(strongest) < 2:
        return [], None

    lane_index = np.asarray([band["lane_id"] - 1 for band in strongest], dtype=np.float64)
    peak_rows = np.asarray([band["peak_y"] for band in strongest], dtype=np.float64)
    common_slope, _ = np.polyfit(lane_index, peak_rows, 1)

    adjusted = sorted(
        ((band["peak_y"] - common_slope * (band["lane_id"] - 1), band) for band in eligible),
        key=lambda item: item[0],
    )
    raw_clusters: list[list[tuple[float, dict]]] = []
    for coordinate, band in adjusted:
        if not raw_clusters:
            raw_clusters.append([(coordinate, band)])
            continue
        center = float(np.median([value for value, _ in raw_clusters[-1]]))
        if coordinate - center <= residual_limit:
            raw_clusters[-1].append((coordinate, band))
        else:
            raw_clusters.append([(coordinate, band)])

    accepted_tracks = []
    for cluster in raw_clusters:
        cluster_center = float(np.median([value for value, _ in cluster]))
        by_lane: dict[int, dict] = {}
        for coordinate, band in cluster:
            current = by_lane.get(band["lane_id"])
            if current is None:
                by_lane[band["lane_id"]] = band
                continue
            current_coordinate = current["peak_y"] - common_slope * (current["lane_id"] - 1)
            if abs(coordinate - cluster_center) < abs(current_coordinate - cluster_center):
                by_lane[band["lane_id"]] = band
        members = sorted(by_lane.values(), key=lambda band: band["lane_id"])
        if len(members) < minimum_support:
            continue
        x = np.asarray([band["lane_id"] - 1 for band in members], dtype=np.float64)
        y = np.asarray([band["peak_y"] for band in members], dtype=np.float64)
        slope, intercept = np.polyfit(x, y, 1)
        residuals = y - (slope * x + intercept)
        if float(np.max(np.abs(residuals))) > residual_limit:
            continue
        ss_total = float(np.sum((y - float(np.mean(y))) ** 2))
        r_squared = 1.0 if ss_total == 0 else 1.0 - float(np.sum(residuals**2)) / ss_total
        accepted_tracks.append(
            {
                "members": members,
                "support": len(members),
                "slope_px_per_lane": float(slope),
                "intercept_y": float(intercept),
                "max_abs_residual_px": float(np.max(np.abs(residuals))),
                "r_squared": r_squared,
                "median_corrected_volume": float(np.median([band["corrected_volume"] for band in members])),
            }
        )

    accepted_tracks.sort(key=lambda track: track["intercept_y"])
    for track_id, track in enumerate(accepted_tracks, start=1):
        track["track_id"] = track_id
        track["member_band_ids"] = [band["band_id"] for band in track.pop("members")]

    complete_tracks = [track for track in accepted_tracks if track["support"] == lane_count]
    primary = max(
        complete_tracks or accepted_tracks,
        key=lambda track: (track["support"], track["median_corrected_volume"]),
        default=None,
    )
    primary_track_id = primary["track_id"] if primary else None
    return accepted_tracks, primary_track_id


def finalize_track_membership(
    bands: list[dict],
    tracks: list[dict],
    primary_track_id: int | None,
    require_track_membership: bool,
) -> None:
    membership = {
        band_id: track["track_id"]
        for track in tracks
        for band_id in track["member_band_ids"]
    }
    for band in bands:
        band["candidate_accepted"] = band["accepted"]
        band["track_id"] = membership.get(band["band_id"])
        band["accepted"] = band["candidate_accepted"] and (
            band["track_id"] is not None or not require_track_membership
        )
        band["is_primary"] = band["accepted"] and band["track_id"] == primary_track_id
        if (
            require_track_membership
            and band["candidate_accepted"]
            and band["track_id"] is None
        ):
            band["qc_flags"].append("orphan_peak")


def refine_backgrounds(
    signal: np.ndarray,
    bands: list[dict],
    masks: list[np.ndarray],
    lanes: list[dict],
    inner_radius: int,
    outer_radius: int,
) -> None:
    """Recompute accepted-band background from a mask-shaped ring."""
    if outer_radius <= inner_radius:
        raise ValueError("outer background radius must be greater than inner radius")
    lane_by_id = {lane["lane_id"]: lane for lane in lanes}
    union_by_lane = {
        lane["lane_id"]: np.zeros(signal.shape, dtype=bool)
        for lane in lanes
    }
    for band, mask in zip(bands, masks):
        if band["candidate_accepted"]:
            union_by_lane[band["lane_id"]] |= mask

    for band, mask in zip(bands, masks):
        if not band["accepted"] or not np.any(mask):
            continue
        outer = binary_dilate(mask, outer_radius)
        inner = binary_dilate(mask, inner_radius)
        ring = outer & ~inner
        lane = lane_by_id[band["lane_id"]]
        lane_region = np.zeros(signal.shape, dtype=bool)
        lane_region[:, lane["x0"] : lane["x1"]] = True
        other_signal = union_by_lane[band["lane_id"]] & ~mask
        ring &= lane_region & ~binary_dilate(other_signal, 1)
        ring_values = signal[ring]
        minimum_pixels = max(20, int(round(0.20 * band["mask_area_px"])))
        if ring_values.size < minimum_pixels:
            band["qc_flags"].append("insufficient_background_ring")
            continue
        background, background_mad = median_mad(ring_values)
        values = signal[mask].astype(np.float64)
        corrected = np.maximum(0.0, values - background)
        band["background_signal"] = background
        band["background_mad"] = background_mad
        band["background_volume"] = float(background * band["mask_area_px"])
        band["corrected_volume"] = float(corrected.sum(dtype=np.float64))
        band["snr"] = float(np.mean(corrected) / max(1.4826 * background_mad, 1.0))
        band["background_method"] = "mask_outer_ring_median"
        band["background_ring_pixels"] = int(ring_values.size)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def render_track_overlay(
    preview_image: Image.Image,
    lanes: list[dict],
    bands: list[dict],
    masks: list[np.ndarray],
    y0: int,
    y1: int,
    output_path: Path,
    primary_only: bool,
) -> None:
    overlay = preview_image.copy()
    draw = ImageDraw.Draw(overlay)
    boundary_color = (0, 165, 220)
    center_color = (70, 135, 205)
    boundaries = [lane["x0"] for lane in lanes] + [lanes[-1]["x1"]]
    for boundary in boundaries:
        draw.line((boundary, y0, boundary, y1 - 1), fill=boundary_color, width=1)
    for lane in lanes:
        draw.line((lane["center_x"], y0, lane["center_x"], y1 - 1), fill=center_color, width=1)
        draw.text((lane["center_x"] - 5, max(0, y0 - 13)), f"L{lane['lane_id']}", fill=(0, 90, 205))

    pixels = np.asarray(overlay).copy()
    track_palette = [
        (255, 145, 0), (220, 80, 190), (245, 190, 0),
        (60, 150, 235), (220, 60, 60), (35, 175, 165),
    ]
    shown_tracks: set[int] = set()
    labels: list[tuple[int, int, str, tuple[int, int, int]]] = []
    for band, mask in zip(bands, masks):
        if not band["accepted"] or (primary_only and not band["is_primary"]):
            continue
        if band["is_primary"]:
            color = (0, 185, 65)
            if not primary_only:
                label = f"P{band['lane_id']}"
                labels.append((band["center_x"] - 8, band["peak_y"] - 12, label, color))
        else:
            if band["track_id"] is None:
                color = (150, 110, 35)
            else:
                color = track_palette[(band["track_id"] - 1) % len(track_palette)]
                if band["track_id"] not in shown_tracks:
                    labels.append((band["bbox"]["x0"], band["peak_y"] - 12, f"T{band['track_id']}", color))
                    shown_tracks.add(band["track_id"])
        contour = mask_contour(mask)
        pixels[contour] = color

    overlay = Image.fromarray(pixels)
    draw = ImageDraw.Draw(overlay)
    for x, y, label, color in labels:
        draw.text((x, y), label, fill=color)
    overlay.save(output_path)

    crop_box = (
        max(0, lanes[0]["x0"] - 20),
        max(0, y0 - 20),
        min(overlay.width, lanes[-1]["x1"] + 20),
        min(overlay.height, y1 + 20),
    )
    zoom = overlay.crop(crop_box)
    zoom = zoom.resize((zoom.width * 3, zoom.height * 3), Image.Resampling.NEAREST)
    zoom.save(output_path.with_name(output_path.stem + "_zoom.png"))


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Analyze straight, approximately vertical lanes in an 8/16-bit grayscale "
            "gel or Western blot image. Recognition uses deterministic profiles; "
            "quantification always uses original pixels."
        )
    )
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--expected-lanes", required=True, type=int)
    parser.add_argument(
        "--workflow-mode",
        choices=("discovery", "target-track"),
        default="discovery",
        help="Use target-track only when homologous target/reference bands are expected.",
    )
    parser.add_argument(
        "--assay-kind",
        choices=("unknown", "protein-gel", "western-blot", "dna-gel", "rna-gel"),
        default="unknown",
    )
    parser.add_argument(
        "--polarity",
        choices=("auto", "dark-on-light", "bright-on-dark"),
        default="auto",
    )
    parser.add_argument("--recognition-source", default="classical-profiles")
    parser.add_argument("--mask-sigma", type=float, default=2.5)
    parser.add_argument("--min-lane-distance", type=int, default=18)
    parser.add_argument("--max-bands-per-lane", type=int, default=8)
    parser.add_argument("--min-band-distance", type=int, default=8)
    parser.add_argument("--lane-row-radius", type=int, default=95)
    parser.add_argument("--band-row-radius", type=int, default=130)
    parser.add_argument(
        "--min-track-support",
        type=int,
        default=0,
        help="0 selects ceil(60%% of lanes) for target-track and 2 for discovery.",
    )
    parser.add_argument(
        "--min-track-relative-volume",
        type=float,
        default=None,
        help="Required in target-track mode; ignored in discovery mode.",
    )
    parser.add_argument("--max-track-residual", type=float, default=3.5)
    parser.add_argument("--peak-height-sigma", type=float, default=3.0)
    parser.add_argument("--peak-height-fraction", type=float, default=0.005)
    parser.add_argument("--peak-prominence-sigma", type=float, default=1.5)
    parser.add_argument("--peak-prominence-fraction", type=float, default=0.0025)
    parser.add_argument("--background-ring-inner", type=int, default=2)
    parser.add_argument("--background-ring-outer", type=int, default=6)
    parser.add_argument(
        "--lane-boundary-method", choices=("midpoint", "fixed"), default="midpoint"
    )
    parser.add_argument("--fixed-lane-width", type=int, default=21)
    args = parser.parse_args()
    if args.expected_lanes < 2:
        parser.error("--expected-lanes must be at least 2")
    if args.workflow_mode == "target-track" and args.min_track_relative_volume is None:
        parser.error("target-track mode requires --min-track-relative-volume")
    if args.min_track_relative_volume is not None and not (
        0.0 <= args.min_track_relative_volume < 1.0
    ):
        parser.error("--min-track-relative-volume must be in [0,1)")
    if args.background_ring_outer <= args.background_ring_inner:
        parser.error("--background-ring-outer must exceed --background-ring-inner")
    if args.fixed_lane_width <= 0:
        parser.error("--fixed-lane-width must be positive")
    if min(
        args.min_lane_distance,
        args.max_bands_per_lane,
        args.min_band_distance,
        args.lane_row_radius,
        args.band_row_radius,
    ) <= 0:
        parser.error("distance, count, and row-radius parameters must be positive")
    if args.min_track_support < 0 or args.min_track_support > args.expected_lanes:
        parser.error("--min-track-support must be 0..expected-lanes")
    track_support = args.min_track_support or (
        max(2, int(np.ceil(0.60 * args.expected_lanes)))
        if args.workflow_mode == "target-track"
        else 2
    )
    args.output.mkdir(parents=True, exist_ok=True)

    pil_image = Image.open(args.input)
    image = np.asarray(pil_image)
    if (
        image.ndim != 2
        or not np.issubdtype(image.dtype, np.unsignedinteger)
        or image.dtype.itemsize not in (1, 2)
    ):
        raise ValueError(
            f"Expected a 2D uint8/uint16 grayscale image, got {image.shape} {image.dtype}"
        )
    height, width = image.shape
    dtype_max = int(np.iinfo(image.dtype).max)

    median_intensity = float(np.median(image))
    distance_to_dark = median_intensity
    distance_to_bright = dtype_max - median_intensity
    inferred_polarity = (
        "dark-on-light" if distance_to_bright < distance_to_dark else "bright-on-dark"
    )
    polarity = inferred_polarity if args.polarity == "auto" else args.polarity
    if polarity == "dark-on-light":
        signal = dtype_max - image.astype(np.float64)
        saturated_pixel_value = 0
        signal_definition = f"{dtype_max} - original_intensity"
    else:
        signal = image.astype(np.float64)
        saturated_pixel_value = dtype_max
        signal_definition = "original_intensity"
    threshold_floor = max(1.0, dtype_max * (20.0 / 65535.0))

    cap = float(np.percentile(signal, 99.7))
    row_profile = np.minimum(signal, cap).sum(axis=1, dtype=np.float64)
    row_profile = moving_average(row_profile, 7)
    row_base, _ = median_mad(row_profile)
    row_cutoff = row_base + 0.025 * (float(np.max(row_profile)) - row_base)
    dominant_y = int(np.argmax(row_profile))
    active_rows = np.flatnonzero(row_profile > row_cutoff)
    active_rows = active_rows[
        np.abs(active_rows - dominant_y) <= args.lane_row_radius
    ]
    if active_rows.size == 0:
        raise RuntimeError("No lane-supported rows found; review polarity and image quality")
    y0 = max(0, int(active_rows.min()) - 7)
    y1 = min(height, int(active_rows.max()) + 8)

    centers, column_profile = detect_lane_centers(
        signal, y0, y1, args.expected_lanes, args.min_lane_distance
    )
    spacings = np.diff(centers).astype(np.float64)
    median_spacing = float(np.median(spacings))
    if args.lane_boundary_method == "midpoint":
        lane_bounds = midpoint_lane_bounds(centers, width)
    else:
        if args.fixed_lane_width > width:
            raise ValueError("Fixed lane width exceeds image width")
        lane_bounds = [exact_window(center, args.fixed_lane_width, width) for center in centers]

    # Re-estimate the band-search AOI using only the detected lane region.
    lane_region_profile = np.minimum(
        signal[:, lane_bounds[0][0] : lane_bounds[-1][1]], cap
    ).sum(axis=1, dtype=np.float64)
    lane_region_profile = moving_average(lane_region_profile, 7)
    lane_row_base, _ = median_mad(lane_region_profile)
    lane_row_cutoff = lane_row_base + 0.006 * (
        float(np.max(lane_region_profile)) - lane_row_base
    )
    band_rows = np.flatnonzero(lane_region_profile > lane_row_cutoff)
    band_rows = band_rows[
        np.abs(band_rows - dominant_y) <= args.band_row_radius
    ]
    if band_rows.size == 0:
        raise RuntimeError("No band-supported rows found in the lane region")
    band_y0 = max(0, min(y0, int(band_rows.min()) - 7))
    band_y1 = min(height, max(y1, int(band_rows.max()) + 8))

    lanes = []
    bands = []
    masks: list[np.ndarray] = []
    band_id = 1
    for lane_id, (center, (x0, x1)) in enumerate(zip(centers, lane_bounds), start=1):
        profile = signal[:, x0:x1].sum(axis=1, dtype=np.float64)
        peaks = detect_band_peaks(
            profile,
            band_y0,
            band_y1,
            maximum_bands=args.max_bands_per_lane,
            height_sigma=args.peak_height_sigma,
            height_fraction=args.peak_height_fraction,
            prominence_sigma=args.peak_prominence_sigma,
            prominence_fraction=args.peak_prominence_fraction,
            minimum_distance=args.min_band_distance,
        )
        lane_bands = []
        for peak in peaks:
            by0, by1 = band_y_bounds(profile, peak, band_y0, band_y1)
            band, mask = quantify_band(
                image, signal, lane_id, band_id, center, peak, x0, x1, by0, by1,
                args.mask_sigma, threshold_floor, saturated_pixel_value,
            )
            bands.append(band)
            masks.append(mask)
            lane_bands.append(band_id)
            band_id += 1
        lanes.append(
            {
                "lane_id": lane_id,
                "center_x": center,
                "x0": x0,
                "x1": x1,
                "width": x1 - x0,
                "band_ids": lane_bands,
            }
        )

    tracks, primary_track_id = group_band_tracks(
        bands, len(lanes), track_support, args.max_track_residual
    )
    finalize_track_membership(
        bands,
        tracks,
        primary_track_id,
        require_track_membership=args.workflow_mode == "target-track",
    )
    refine_backgrounds(
        signal,
        bands,
        masks,
        lanes,
        args.background_ring_inner,
        args.background_ring_outer,
    )
    for track in tracks:
        members = [band for band in bands if band["track_id"] == track["track_id"]]
        track["median_corrected_volume"] = float(
            np.median([band["corrected_volume"] for band in members])
        )
    primary_track = next(
        (track for track in tracks if track["track_id"] == primary_track_id), None
    )
    primary_median = primary_track["median_corrected_volume"] if primary_track else 0.0
    for track in tracks:
        flags = []
        relative_volume = (
            track["median_corrected_volume"] / primary_median
            if primary_median > 0
            else 0.0
        )
        track["relative_to_primary"] = relative_volume
        if track["support"] < len(lanes):
            flags.append("partial_lane_support")
        if track["r_squared"] < 0.90:
            flags.append("low_track_linearity")
        if (
            args.workflow_mode == "target-track"
            and primary_median > 0
            and relative_volume < float(args.min_track_relative_volume)
        ):
            flags.append("low_signal_track")
        track["qc_flags"] = flags
        track["accepted"] = args.workflow_mode == "discovery" or (
            track["track_id"] == primary_track_id
            or relative_volume >= float(args.min_track_relative_volume)
        )
        track["confidence"] = (
            "high" if not flags
            else "low" if "low_signal_track" in flags or "low_track_linearity" in flags
            else "medium"
        )
        track["status"] = "accepted" if track["accepted"] else "rejected"
        track["support_lane_fraction"] = track["support"] / len(lanes)
        member_lanes = {
            band["lane_id"]
            for band in bands
            if band["track_id"] == track["track_id"]
        }
        track["missing_lane_ids"] = [
            lane["lane_id"] for lane in lanes if lane["lane_id"] not in member_lanes
        ]
        if not track["accepted"]:
            for band in bands:
                if band["track_id"] == track["track_id"]:
                    band["accepted"] = False
                    band["is_primary"] = False
                    band["qc_flags"].append("rejected_low_signal_track")

    for lane in lanes:
        lane_bands = [band for band in bands if band["lane_id"] == lane["lane_id"]]
        lane["accepted_band_ids"] = [band["band_id"] for band in lane_bands if band["accepted"]]
        primary = next((band for band in lane_bands if band["is_primary"]), None)
        lane["primary_band_id"] = primary["band_id"] if primary else None

    for band in bands:
        band["recognition"] = {
            "status": "accepted" if band["accepted"] else "rejected",
            "rejection_codes": band["qc_flags"] if not band["accepted"] else [],
        }

    all_flags = sorted(
        {flag for band in bands for flag in band["qc_flags"]}
        | {flag for track in tracks for flag in track["qc_flags"]}
    )
    saturated_primary = [
        band["lane_id"]
        for band in bands
        if band.get("is_primary") and "saturated_core" in band["qc_flags"]
    ]
    config_values = {
        key: value
        for key, value in vars(args).items()
        if key not in {"input", "output"}
    }
    config_values["effective_min_track_support"] = track_support
    algorithm_config_sha256 = hashlib.sha256(
        json.dumps(config_values, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    result = {
        "schema_version": "gel-lane-analysis/portable-1.0",
        "status": "completed-with-warnings" if all_flags else "completed",
        "provenance": {
            "software_version": "portable-1.0",
            "script_sha256": sha256(Path(__file__)),
            "algorithm_config_sha256": algorithm_config_sha256,
            "algorithm_config": config_values,
            "runtime": "cpu",
            "manual_edit_revision": 0,
        },
        "analysis": {
            "assay_kind": args.assay_kind,
            "workflow_mode": args.workflow_mode,
            "migration_axis": "top-to-bottom",
        },
        "input": {
            "path": str(args.input.resolve()),
            "sha256": sha256(args.input),
            "format": pil_image.format,
            "mode": pil_image.mode,
            "width": width,
            "height": height,
            "dtype": str(image.dtype),
            "min": int(image.min()),
            "max": int(image.max()),
            "median": median_intensity,
            "zero_fraction": float(np.mean(image == 0)),
            "dtype_max_fraction": float(np.mean(image == dtype_max)),
        },
        "recognition": {
            "source": args.recognition_source,
            "expected_lane_count": args.expected_lanes,
            "detected_lane_count": len(lanes),
            "polarity": polarity,
            "polarity_evidence": {
                "requested": args.polarity,
                "auto_suggestion": inferred_polarity,
                "median_distance_to_zero": distance_to_dark,
                "median_distance_to_dtype_max": distance_to_bright,
            },
            "lane_search_aoi": {"x0": min(lane["x0"] for lane in lanes), "y0": y0, "x1": max(lane["x1"] for lane in lanes), "y1": y1},
            "band_search_aoi": {"x0": min(lane["x0"] for lane in lanes), "y0": band_y0, "x1": max(lane["x1"] for lane in lanes), "y1": band_y1},
            "lane_boundary_method": args.lane_boundary_method,
            "fixed_lane_width": args.fixed_lane_width if args.lane_boundary_method == "fixed" else None,
            "lane_widths": [lane["width"] for lane in lanes],
            "median_lane_spacing": median_spacing,
            "lane_spacing_cv": float(np.std(spacings) / np.mean(spacings)),
            "lane_detection": {
                "minimum_center_distance_px": args.min_lane_distance,
                "row_search_radius_px": args.lane_row_radius,
                "band_row_search_radius_px": args.band_row_radius,
            },
            "track_grouping": {
                "common_slope_from_strongest_bands": True,
                "minimum_lane_support": track_support,
                "maximum_residual_px": args.max_track_residual,
                "minimum_relative_volume_to_primary": (
                    args.min_track_relative_volume
                    if args.workflow_mode == "target-track"
                    else None
                ),
                "primary_track_id": primary_track_id,
            },
            "peak_detection": {
                "height_sigma": args.peak_height_sigma,
                "height_fraction": args.peak_height_fraction,
                "prominence_sigma": args.peak_prominence_sigma,
                "prominence_fraction": args.peak_prominence_fraction,
                "maximum_bands_per_lane": args.max_bands_per_lane,
                "minimum_distance_px": args.min_band_distance,
            },
        },
        "quantification": {
            "pixels": f"original_{image.dtype}",
            "signal_definition": signal_definition,
            "saturated_pixel_value": saturated_pixel_value,
            "background": "per-band mask-shaped outer ring median",
            "background_ring_inner_px": args.background_ring_inner,
            "background_ring_outer_px": args.background_ring_outer,
            "corrected_signal": "max(0, signal - local_background)",
            "accumulator": "float64",
            "mask": "thresholded connected component touching peak row",
            "mask_sigma": args.mask_sigma,
        },
        "lanes": lanes,
        "tracks": tracks,
        "bands": bands,
        "qc": {
            "flags_present": all_flags,
            "saturated_primary_lanes": saturated_primary,
            "ground_truth_available": False,
            "accuracy_claim": "internal_consistency_only",
            "mw_status": "not_computed_no_marker_values",
            "normalization_status": "not_computed_no_sample_map_or_target_image",
            "rejected_band_ids": [band["band_id"] for band in bands if not band["accepted"]],
            "rejected_track_ids": [track["track_id"] for track in tracks if not track["accepted"]],
        },
        "artifacts": {
            "bands_csv": "bands.csv",
            "band_masks": "band_masks.png",
            "primary_mask": "primary_mask.png",
            "lane_band_overlay": "lane_band_overlay.png",
            "lane_band_overlay_zoom": "lane_band_overlay_zoom.png",
            "primary_band_overlay": "primary_band_overlay.png",
            "primary_band_overlay_zoom": "primary_band_overlay_zoom.png"
        },
        "errors": [],
    }

    with (args.output / "result.json").open("w", encoding="utf-8") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, sort_keys=True)
        stream.write("\n")

    with (args.output / "bands.csv").open("w", encoding="utf-8", newline="") as stream:
        fieldnames = [
            "lane_id", "band_id", "candidate_accepted", "accepted", "track_id", "is_primary",
            "center_x", "peak_y", "mask_area_px", "background_method", "background_ring_pixels",
            "corrected_volume", "rectangle_corrected_volume", "saturation_fraction",
            "snr", "threshold_sensitivity_fraction", "qc_flags",
        ]
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        for band in bands:
            row = {key: band.get(key) for key in fieldnames}
            row["qc_flags"] = ";".join(band["qc_flags"])
            writer.writerow(row)

    normal_lo, normal_hi = np.percentile(image, [1, 99.5])
    preview = np.clip((image.astype(np.float64) - normal_lo) / max(1.0, normal_hi - normal_lo), 0, 1)
    preview_image = Image.fromarray(np.uint8(np.rint(preview * 255))).convert("RGB")
    render_track_overlay(
        preview_image, lanes, bands, masks, band_y0, band_y1,
        args.output / "lane_band_overlay.png", primary_only=False,
    )
    render_track_overlay(
        preview_image, lanes, bands, masks, band_y0, band_y1,
        args.output / "primary_band_overlay.png", primary_only=True,
    )

    color_mask = np.zeros((height, width, 3), dtype=np.uint8)
    primary_mask = np.zeros((height, width), dtype=np.uint8)
    for band, mask in zip(bands, masks):
        if not band["accepted"]:
            continue
        color = (0, 220, 70) if band["is_primary"] else (255, 150, 0)
        color_mask[mask] = color
        if band["is_primary"]:
            primary_mask[mask] = 255
    Image.fromarray(color_mask).save(args.output / "band_masks.png")
    Image.fromarray(primary_mask).save(args.output / "primary_mask.png")

    print(json.dumps({
        "detected_lanes": len(lanes),
        "lane_centers": centers,
        "lane_widths": [lane["width"] for lane in lanes],
        "lane_search_aoi_y": [y0, y1],
        "band_search_aoi_y": [band_y0, band_y1],
        "band_candidates": len(bands),
        "accepted_bands": sum(1 for band in bands if band["accepted"]),
        "accepted_tracks": sum(1 for track in tracks if track["accepted"]),
        "rejected_track_ids": [track["track_id"] for track in tracks if not track["accepted"]],
        "tracks": tracks,
        "primary_track_id": primary_track_id,
        "rejected_band_ids": [band["band_id"] for band in bands if not band["accepted"]],
        "primary_band_ids": [lane["primary_band_id"] for lane in lanes],
        "qc_flags": all_flags,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
