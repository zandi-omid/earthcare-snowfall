# Configurations

- `earthcare_atms_config.json`: default collocation settings, two workers.
- `earthcare_atms_temperature_config.json`: the existing review configuration,
  24 workers, with the same matching and fixed-height rules. The filename does
  not imply a separate temperature retrieval; native temperature is retained
  with the source product and plotted using `--temperature`.

Data paths resolve against the **working directory**, not this folder. Run from
the project root or replace data paths with absolute paths. CLI options override
the collocation configuration, including `--workers`. JSON files must contain
no credentials. Use local private authentication files for remote acquisition.
