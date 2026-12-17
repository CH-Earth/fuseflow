"""Default dictionaries for FuseFlow."""

# Canonical, user-facing forcing keys accepted by FUSEWorkflow.
default_forcing_keys = (
    "precipitation",
    "temperature",
)

# Canonical FUSE2 forcing units used as the internal conversion target.
default_forcing_units = {
    "precipitation": "millimeter / day",
    "temperature": "celsius",
}

default_forcing_vars = {
    "temperature": "temp",
    "precipitation": "pr",
}

default_output_variables = [
    "q_instnt",
    "q_routed",
    "q_obs",
]

default_models = [
    2, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 30, 32, 34, 36,
    38, 40, 42, 44, 46, 48, 50, 54, 56, 58, 60, 62, 64, 66, 68, 70,
    72, 78, 84, 90, 96, 102, 108, 114, 120, 126, 132, 138, 144, 146,
    150, 152, 154, 156, 158, 160, 162, 164, 166, 168, 170, 174, 176,
    178, 180, 182, 184, 186, 188, 190, 192, 194, 198, 200, 202, 204,
    206, 208, 210, 212, 214, 216,
]
