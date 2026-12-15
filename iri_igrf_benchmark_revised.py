#!/usr/bin/env python3
   

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


C_M_S = 299_792_458.0
REFERENCE_FREQUENCY_MHZ = 150.0
REFERENCE_MODAL_RADIUS_M = 5_000.0

FREQUENCIES_MHZ = (50.0, 80.0, 100.0, 150.0, 200.0, 300.0, 350.0)
MODAL_RADII_M = (100.0, 300.0, 1_000.0, 5_000.0)
GRADIENT_INTEGRAL_MULTIPLIERS = (1.0, 10.0, 100.0, 1_000.0)


def exact_delta_n(
    x_parameter: np.ndarray,
    y_parameter: np.ndarray,
    cos_theta: np.ndarray,
) -> np.ndarray:
                                                                         
    sin2_theta = 1.0 - cos_theta**2
    discriminant = np.sqrt(
        y_parameter**4 * sin2_theta**2
        + 4.0
        * y_parameter**2
        * (1.0 - x_parameter) ** 2
        * cos_theta**2
    )

    base = 2.0 * (1.0 - x_parameter) - y_parameter**2 * sin2_theta
    denominator_plus = base + discriminant
    denominator_minus = base - discriminant

    n2_plus = (
        1.0
        - 2.0
        * x_parameter
        * (1.0 - x_parameter)
        / denominator_plus
    )
    n2_minus = (
        1.0
        - 2.0
        * x_parameter
        * (1.0 - x_parameter)
        / denominator_minus
    )

    if np.any(n2_plus <= 0.0) or np.any(n2_minus <= 0.0):
        raise ValueError(
            "The selected frequency enters a regime with non-propagating "
            "or invalid cold-plasma branches."
        )

    return 0.5 * (np.sqrt(n2_plus) - np.sqrt(n2_minus))


def load_profile(path: Path) -> pd.DataFrame:
                                                           
    if not path.exists():
        raise FileNotFoundError(f"Missing input profile: {path}")

    profile = pd.read_csv(path)
    required = {
        "slant_distance_km",
        "X",
        "Y",
        "cos_theta_kB",
        "grad_delta_n_per_m",
    }
    missing = required.difference(profile.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    numeric = profile[list(required)].apply(pd.to_numeric, errors="raise")
    if not np.all(np.isfinite(numeric.to_numpy())):
        raise ValueError("The required profile columns contain non-finite values.")

    slant_m = profile["slant_distance_km"].to_numpy(float) * 1_000.0
    if np.any(np.diff(slant_m) <= 0.0):
        raise ValueError("slant_distance_km must increase strictly.")

    if np.any(profile["grad_delta_n_per_m"].to_numpy(float) < 0.0):
        raise ValueError(
            "grad_delta_n_per_m must contain gradient magnitudes."
        )

    x_parameter = profile["X"].to_numpy(float)
    if np.any((x_parameter < 0.0) | (x_parameter >= 1.0)):
        raise ValueError("Reference X values must satisfy 0 <= X < 1.")

    return profile


def reference_bound(profile: pd.DataFrame) -> tuple[float, float, float]:
                                                                           
    slant_m = profile["slant_distance_km"].to_numpy(float) * 1_000.0
    gradient = profile["grad_delta_n_per_m"].to_numpy(float)
    x_parameter = profile["X"].to_numpy(float)

    nbar = np.sqrt(1.0 - x_parameter)
    k0 = (
        2.0
        * math.pi
        * REFERENCE_FREQUENCY_MHZ
        * 1.0e6
        / C_M_S
    )

    path_gradient_integral = float(
        np.trapezoid(gradient / nbar, slant_m)
    )
    amplitude_bound = (
        path_gradient_integral
        / (
            math.sqrt(2.0)
            * k0
            * REFERENCE_MODAL_RADIUS_M
        )
    )
    weight_bound = amplitude_bound**2
    return path_gradient_integral, amplitude_bound, weight_bound


def exact_index_diagnostics(profile: pd.DataFrame) -> list[dict[str, float]]:
                                                          
    x_ref = profile["X"].to_numpy(float)
    y_ref = profile["Y"].to_numpy(float)
    cos_theta = profile["cos_theta_kB"].to_numpy(float)

    diagnostics: list[dict[str, float]] = []
    for frequency_mhz in FREQUENCIES_MHZ:
        ratio = REFERENCE_FREQUENCY_MHZ / frequency_mhz
        x_parameter = x_ref * ratio**2
        y_parameter = y_ref * ratio

        approximate = (
            0.5
            * x_parameter
            * y_parameter
            * cos_theta
        )
        exact = exact_delta_n(
            x_parameter,
            y_parameter,
            cos_theta,
        )

        relative_difference = (
            np.abs(np.abs(exact) - np.abs(approximate))
            / np.abs(approximate)
        )

        diagnostics.append({
            "frequency_MHz": frequency_mhz,
            "median_relative_difference": float(
                np.median(relative_difference)
            ),
            "maximum_relative_difference": float(
                np.max(relative_difference)
            ),
        })

    return diagnostics


def sensitivity_table(reference_weight: float) -> pd.DataFrame:
                                                           
    rows: list[dict[str, float | str]] = []

    for frequency_mhz in FREQUENCIES_MHZ:
        frequency_factor = (
            REFERENCE_FREQUENCY_MHZ / frequency_mhz
        ) ** 8

        for modal_radius_m in MODAL_RADII_M:
            modal_factor = (
                REFERENCE_MODAL_RADIUS_M / modal_radius_m
            ) ** 2

            for gradient_multiplier in GRADIENT_INTEGRAL_MULTIPLIERS:
                weight = (
                    reference_weight
                    * frequency_factor
                    * modal_factor
                    * gradient_multiplier**2
                )

                rows.append({
                    "frequency_MHz": frequency_mhz,
                    "modal_radius_m": modal_radius_m,
                    "path_integrated_gradient_multiplier_G":
                        gradient_multiplier,
                    "phase_coherence_factor_eta": 1.0,
                    "W_constructive_upper_bound": weight,
                    "interpretation":
                        "Parametric upper bound; not an event-specific prediction",
                })

    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input-profile",
        type=Path,
        default=Path("iri_igrf_lofar_profile.csv"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("."),
    )
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    profile = load_profile(args.input_profile)
    gradient_integral, amplitude_bound, weight_bound = reference_bound(profile)
    diagnostics = exact_index_diagnostics(profile)
    sensitivity = sensitivity_table(weight_bound)

    sensitivity_path = (
        args.output_dir
        / "iri_igrf_benchmark_revised_sensitivity.csv"
    )
    summary_path = (
        args.output_dir
        / "iri_igrf_benchmark_revised_summary.json"
    )

    sensitivity.to_csv(sensitivity_path, index=False)

    summary = {
        "reference_result": {
            "frequency_MHz": REFERENCE_FREQUENCY_MHZ,
            "modal_radius_m": REFERENCE_MODAL_RADIUS_M,
            "nbar_convention": "sqrt(1-X) evaluated along the ray",
            "path_integral_grad_delta_n_over_nbar":
                gradient_integral,
            "amplitude_constructive_upper_bound":
                amplitude_bound,
            "weight_constructive_upper_bound":
                weight_bound,
            "rounded_manuscript_value":
                "9.2e-20 (approximately 1e-19)",
        },
        "audit_conclusion": {
            "for_the_selected_smooth_profile":
                "The result is not pessimistic: it is already the "
                "no-cancellation upper bound for the explicit delta-n channel.",
            "for_the_complete_terrestrial_problem":
                "The model is restrictive because it uses a smooth "
                "climatological profile, one explicit coupling channel, "
                "a 5 km modal radius, and no event-specific irregularity field.",
        },
        "sensitivity_law": {
            "formula":
                "W_bound = W0*(150 MHz/f)^8*(5 km/w)^2*G^2",
            "G_definition":
                "Ratio of the event-specific to smooth path-integrated "
                "magnitude of the transverse delta-n gradient.",
            "phase_resolved_formula":
                "W_phase = eta_phi^2*W_bound, with 0 <= eta_phi <= 1",
            "scope":
                "Parametric scaling only; event-specific G and eta_phi "
                "must come from measured or modeled irregularity profiles.",
        },
        "exact_appleton_hartree_diagnostic": diagnostics,
        "interpretation":
            "Keep the smooth 9.2e-20 result as the quiet-reference "
            "benchmark. Add the sensitivity law rather than replacing "
            "the benchmark by an unsupported enhanced number.",
    }

    summary_path.write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )

    print(f"Reference amplitude bound: {amplitude_bound:.12e}")
    print(f"Reference weight bound:    {weight_bound:.12e}")
    print(f"Saved {sensitivity_path}")
    print(f"Saved {summary_path}")


if __name__ == "__main__":
    main()
