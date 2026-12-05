# R Models Analysis

A research workspace containing R, R Markdown, and Python scripts for
statistical modelling, data visualisation, epidemiology, public-health surveys,
and antimicrobial resistance (AMR) surveillance.

> [!NOTE]
> This repository is a collection of working analyses, not a single installable
> R or Python package. Individual scripts may depend on local datasets,
> package versions, and paths. Review and run the script for the analysis you
> need from the repository root.

## Included analyses

- **AMR surveillance:** resistance summaries, pathogen distribution, AWaRe
  categories, culture results, antibiotic use, and environmental river studies.
- **Epidemiology and forecasting:** disease trends, case forecasts, mortality,
  case-fatality rates, and geographic burden.
- **Statistical methods:** ANOVA, chi-square tests, correlation analysis,
  regression, classification, and survival modelling.
- **Survey research:** adherence, depression, healthcare knowledge, HIV,
  RVF/KAP, hepatitis B, and related questionnaire analyses.
- **Spatial analysis:** Kenya county and subcounty maps using shapefiles and
  GeoJSON data.
- **Teaching examples:** regression modelling, cholera forecasting, and the
  tips dataset pipeline.

## Repository structure

| Path | Description |
|---|---|
| `R Scripts/` | R scripts, R Markdown reports, and Python scripts |
| `DOCX/` | Word documents |
| `Images/` | Charts and other image outputs |
| `tables/` | CSV datasets and exported tables |
| `AMR Visuals/` | AMR charts and surveillance visualisation scripts |
| `Chorela_Modelling/` | Cholera cleaning and modelling example |
| `Datasets/` | Survey datasets and supporting input files |
| `Hepatitis B Report/` | Hepatitis B report documents and datasets |
| `shapefiles/`, `Africa Shape/` | Spatial boundary files |
| `amr_outputs/`, `01amr_outputs/`, `amr_outputs1/`, `amr_outputs2/` | AMR analysis outputs |
| `outputs/` | Exported report figures and other analysis outputs |
| `tests/` | Focused automated tests for the Python pipeline |

## Python environment

The Python components cover the tips dataset cleaning, visualisation, and
linear-regression example. Run commands from the repository root.

### Create the environment

Windows PowerShell:

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

### Run the example pipeline

```powershell
python "R Scripts/01_clean.py"
python "R Scripts/02_visualize.py"
python "R Scripts/03_model.py"
```

The pipeline reads `tables/tips.csv` and creates:

- `tables/tips_clean.csv` — cleaned records and the `tip_pct` field
- `Images/tip_drivers_barchart.png` — standardised regression coefficients
- `outputs/model_results.txt` — test-set metrics and baseline comparison

These generated files are ignored by Git.

## R setup

Open `r-modeling-benchpress.Rproj` in RStudio, or set the repository directory
as the R working directory.

Install package dependencies required by a specific script before running it.
For example:

```r
install.packages(c("tidyverse", "rmarkdown"))
```

Render an R Markdown report with:

```r
rmarkdown::render(file.path("R Scripts", "NotebookName.Rmd"))
```

Paths and package requirements vary between scripts. Check the top of a script
before execution and keep the working directory at the repository root.

## Data and generated files

- Treat files in `Datasets/` and other source folders as inputs.
- Keep raw and sensitive data outside version control.
- Review generated charts, tables, and `.html` reports before publication.
- Do not upload confidential, identifiable, or participant-level records.
- Where possible, preserve an audit trail between source data, script, output,
  and report.

## Testing and validation

Run the automated Python test:

```powershell
python -m unittest discover -s tests -p "test_*.py"
```

Run the complete tip-analysis example:

```powershell
python "R Scripts/01_clean.py"
python "R Scripts/02_visualize.py"
python "R Scripts/03_model.py"
```

GitHub Actions also validates the Python pipeline and parses R scripts for
syntax errors.

## Reproducibility guidelines

- Pin or document package versions for a reproducible environment.
- Set a seed for stochastic analyses.
- Use relative paths when a script is intended to run from the repository root.
- Separate source data from cleaned data and generated outputs.
- Include units, denominators, missing-data treatment, and model assumptions.
- Export sufficient summary information to make reports auditable.
- Add focused tests for reusable data-processing or modelling functions.

## Contributing

1. Prefer descriptive, snake-case names for new scripts and outputs.
2. Do not commit credentials or sensitive personal data.
3. Keep raw data separate from generated artefacts.
4. Document the purpose, inputs, and outputs of each new analysis.
5. Add a focused test when reusable Python logic is changed.