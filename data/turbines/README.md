# Turbine power curves

The power curves and the values in `specs.csv` are copied from NREL's turbine-models repository, now at
https://github.com/NatLabRockies/turbine-models (commit e9e4ccc6a87f50c0c65d236154a2897e752c47c9, files
`turbine_models/data/<group>/<name>.csv` and `turbine_models/specs/<group>/<name>.yaml`), under its BSD 3-Clause
license (`licenses/turbine-models-BSD-3-Clause.txt`). Cite it as: Duffy, P. (2020). turbine-models [Computer
software]. doi:10.11578/dc.20210112.1.

- `2020ATB_NREL_Reference_*`: the reference turbines of NREL's 2020 Annual Technology Baseline, land-based (4, 5.5
  and 7 MW) and offshore (12, 15 and 18 MW). Their power is in kW.
- `IEC_Class*_Normalized_Industry_Composite`: one industry-composite curve for each IEC wind class, I to III, by the
  file names and the YAML files' `iec_class` field (the repository doesn't describe them further), normalized to
  rated power, with no hub height. Sites that use them need a `hub_height`.

The power curve files are unchanged copies; `specs.csv` gathers the rated power, hub height, rotor diameter and
cut-out speed from the YAML files (empty where the YAML gives none).
