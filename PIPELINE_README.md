# CP-net Batch Pipeline

Use `batch_cpnet_pipeline.py` to process many GenCPnet XML files in one command.

The pipeline is:

1. XML CP-net files
2. `.cpnet` text files
3. `.bnet` Boolean networks
4. intervention result CSV files
5. intervention plot PDF files

## Recommended Folder Layout

Put input XML files in:

```text
xmlToCpFormat/reference_cpnets/
```

Generated files are written to:

```text
pipeline_outputs/
  cpnets/    converted .cpnet files
  bnets/     converted .bnet files
  results/   intervention CSV files
  plots/     intervention PDF plots
  logs/      R output and error logs
  _tools/    generated helper R script
```

The pipeline does not move or overwrite your original XML files.

## Run

Run the whole experiment with the default fast settings:

```powershell
python batch_cpnet_pipeline.py
```

Or use the PowerShell shortcut:

```powershell
.\run_experiment.ps1
```

The default settings are:

- all XML files from `xmlToCpFormat/reference_cpnets/`
- random attractor search
- 500 random start states
- 10 CP-net variables intervened per network
- 300 seconds maximum per network
- PDF plots in `pipeline_outputs/plots/`

On Windows, the script tries to auto-detect `Rscript.exe` from installed versions under
`C:\Program Files\R`. If needed, pass the path explicitly:

```powershell
python batch_cpnet_pipeline.py --rscript "C:\Program Files\R\R-4.3.2\bin\Rscript.exe"
```

For a faster rough run, use fewer start states:

```powershell
python batch_cpnet_pipeline.py --start-states 100
```

For an even faster run, use fewer intervention variables:

```powershell
python batch_cpnet_pipeline.py --max-intervention-vars 1
```

The default plot format is PDF, matching `Rplots.pdf`. To make PNG files instead:

```powershell
python batch_cpnet_pipeline.py --plot-format png
```

Test only the smallest XML file:

```powershell
python batch_cpnet_pipeline.py --limit 1 --method random --start-states 20 --max-intervention-vars 3
```

## Notes

The intervention limit counts CP-net variables, such as `x1`, `x2`, and `x3`.
The generated Boolean network also has control nodes like `x1_c`; these are not intervened on by default.
