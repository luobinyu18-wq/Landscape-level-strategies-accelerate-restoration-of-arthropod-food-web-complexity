# Software environment

- `R_package_versions.csv`: installed versions of R packages referenced by the scripts.
- `R_sessionInfo.txt`: R version and platform.
- `Python_package_versions.csv` and `Python_environment.json`: the inspected Python environment.
- `requirements.txt`: Python helper dependencies.

A `not installed` entry indicates that the corresponding dependency must be installed for that workflow.

Use the module READMEs to identify relevant dependencies. R/Stan fitting also requires a compatible C++ toolchain. Scripts use the existing environment; install dependencies before running them.
