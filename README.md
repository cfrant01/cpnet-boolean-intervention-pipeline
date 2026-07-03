# CP-net to Boolean Network Intervention Pipeline

This repository contains an experimental pipeline for generating acyclic CP-nets,
converting them into Boolean networks, and analyzing how interventions affect
their attractors.

## Workflow

1. Generate random acyclic CP-nets with GenCPnet.
2. Convert GenCPnet XML files to the intermediate `.cpnet` format.
3. Convert `.cpnet` files to Boolean networks in `.bnet` format.
4. Run attractor and intervention analysis with BoolNet in R.
5. Produce CSV result files and PDF plots for each network.

## Requirements

- Python 3
- R
- R packages: `BoolNet`, `ggplot2`

Install the required R packages with:

```powershell
Rscript requirements.R
```

On Windows, if `Rscript` is not on `PATH`, use the full path, for example:

```powershell
& "C:\Program Files\R\R-4.3.2\bin\Rscript.exe" requirements.R
```

## Main Script

Run the full pipeline with:

```powershell
python batch_cpnet_pipeline.py
```

By default, this processes XML files from:

```text
xmlToCpFormat/reference_cpnets/
```

and writes outputs to:

```text
pipeline_outputs/
```

Default experiment settings:

```text
method: random attractor search
start states: 500
intervention variables: 10
timeout: 300 seconds per network
plot format: PDF
```

For a quick test on the first three CP-nets:

```powershell
python batch_cpnet_pipeline.py --limit 3
```

For a faster approximate run:

```powershell
python batch_cpnet_pipeline.py --start-states 100 --max-intervention-vars 3
```

## Output Structure

```text
pipeline_outputs/
  cpnets/    converted CP-net files
  bnets/     converted Boolean networks
  results/   intervention result CSV files
  plots/     intervention plots
```

## Notes

For the included binary-domain examples, each CP-net variable is represented by:

```text
1 data bit + 1 control bit
```

Therefore, a CP-net with `n` variables produces a Boolean network with `2n`
Boolean variables.

The current analysis uses BoolNet from R. Future extensions may include
BoolFoRCe/BoolFoRGE for interventions and bioLQM for fixpoint analysis on
larger networks.

## Reference

Thomas E. Allen, *GenCPnet: A Uniform Random CP-net Generator*, Proceedings of
FLAIRS-28, 2015.

GenCPnet repository:

```text
https://github.com/nmattei/GenCPnet/blob/master/README.md
```
