"""Write windpowerlib's results for the cases in RenewableCF.jl's wind parity tests.

Usage, from this folder (the environment pins windpowerlib and pvlib):

    uv run python -I write_wind_reference.py <turbine curve CSV> <output folder>

The turbine curve is data/turbines/2020ATB_NREL_Reference_5.5MW_175.csv, whose last point is a zero at the cut-out
speed, so windpowerlib's extension of the curve with zeros matches RenewableCF's zero beyond the last point.

Writes, in the output folder:
- wind_profiles.csv: hellman and logarithmic_profile on synthetic wind speeds;
- wind_smoothing.csv: smooth_power_curve (Staffell_Pfenninger, block_width 0.5, wind_speed_range 15) of the curve,
  normalized to rated power.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from windpowerlib import power_curves, wind_speed


def main(curve_csv: str, out_dir: str) -> None:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(20261212)
    n = 500
    u = rng.uniform(0.0, 25.0, n)
    z_ref = rng.choice([10.0, 30.0, 80.0], n)
    z_hub = rng.choice([80.0, 120.0, 150.0], n)
    alpha = rng.choice([1 / 7, 0.25, 0.4], n)
    z0 = rng.choice([0.0002, 0.03, 0.1, 0.5], n)
    profiles = pd.DataFrame(
        {
            "u": u,
            "z_ref": z_ref,
            "z_hub": z_hub,
            "alpha": alpha,
            "z0": z0,
            "hellman": wind_speed.hellman(u, z_ref, z_hub, hellman_exponent=alpha),
            # logarithmic_profile takes one reference height, so it is called row by row
            "log": [wind_speed.logarithmic_profile(u[i], z_ref[i], z_hub[i], z0[i]) for i in range(n)],
        }
    )
    profiles.to_csv(out / "wind_profiles.csv", index=False, float_format="%.17g")

    curve = pd.read_csv(curve_csv)
    ws = curve.iloc[:, 0].astype(float)
    p = curve.iloc[:, 1].astype(float)
    p = p / p.max()
    smoothed = power_curves.smooth_power_curve(
        ws.reset_index(drop=True),
        p.reset_index(drop=True),
        block_width=0.5,
        wind_speed_range=15.0,
        standard_deviation_method="Staffell_Pfenninger",
    )
    smoothed.to_csv(out / "wind_smoothing.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
