<p align="center">
  <a href="https://rich-iannone.github.io/trialforge/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/hero.dark.svg">
      <img src="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/hero.light.svg" width="100%" alt="The trialforge wordmark over a swimmer plot of a generated oncology study: one lane per subject, drawn in as the study's calendar runs from the first randomization to the data cutoff, with visits, progressions and deaths along them. Below it: 'Synthetic CDISC clinical trials, from the protocol to define.xml', then 13 study archetypes, SDTM and ADaM, verified against admiral and PKNCA, identical in Python and R, and pip install &quot;trialforge[pl]&quot;.">
    </picture>
  </a>
</p>

<p align="center">
<a href="https://pypi.org/project/trialforge/"><img src="https://img.shields.io/pypi/v/trialforge?logo=python&logoColor=white&color=orange" alt="PyPI"></a>
<a href="https://pypi.org/project/trialforge/"><img src="https://img.shields.io/pypi/pyversions/trialforge.svg" alt="Python versions"></a>
<a href="https://pypistats.org/packages/trialforge"><img src="https://img.shields.io/pypi/dm/trialforge" alt="Downloads"></a>
<a href="https://choosealicense.com/licenses/mit/"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="MIT License"></a>
<a href="https://github.com/rich-iannone/trialforge/actions/workflows/ci.yml"><img src="https://github.com/rich-iannone/trialforge/actions/workflows/ci.yml/badge.svg?branch=main" alt="CI"></a>
</p>

<p align="center">
  <a href="https://rich-iannone.github.io/trialforge/"><strong>Documentation</strong></a> ·
  <a href="https://rich-iannone.github.io/trialforge/user-guide/get-started.html">User Guide</a> ·
  <a href="https://rich-iannone.github.io/trialforge/reference/">Python Reference</a> ·
  <a href="https://rich-iannone.github.io/trialforge/r/">R Reference</a> ·
  <a href="https://rich-iannone.github.io/trialforge/changelog.html">Changelog</a>
</p>

**trialforge** generates synthetic CDISC clinical-trial data: a complete mock study, from the trial design datasets through SDTM and ADaM to a Define-XML 2.1 `define.xml`, in **one call**. You pick a kind of study and set its controls in clinical terms (a hazard ratio, a median, a response rate); trialforge builds a study that hits them, checks it, and tells you what it realized.

It's for anyone who needs realistic clinical data without the patients: testing a validation pipeline or a TLF program, teaching CDISC, demonstrating a tool, or developing an analysis before database lock. The core is in Rust, with Python and R packages that give identical data for the same seed.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/pipeline.dark.svg">
    <img src="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/pipeline.light.svg" width="100%" alt="One call, tf.study(&quot;parallel_continuous&quot;, n=300, seed=1, indication=&quot;hypertension&quot;, weeks=12), building a whole study: the trial design datasets (TA, TE, TV, TI, TS), the subjects' visits and adverse events as the study runs, eleven SDTM datasets from DM's 300 rows to LB's 29,380, four ADaM datasets and a define.xml for each standard, then the L0 to L2 checks with 0 findings, and the truth manifest: a target difference in systolic blood pressure change of −8.0 mmHg, and a realized one of −7.23.">
  </picture>
</p>

> [!NOTE]
> trialforge is in **alpha**: the API may change between releases.

## Installation

```bash
pip install "trialforge[pl]"
```

trialforge needs Python 3.10 or later. The `pl` extra installs Polars, the default output backend; use `pd` for pandas or `pa` for PyArrow instead, and add `verify` for Pointblank's conformance rules. Wheels cover Linux (x86_64, aarch64), macOS (Intel and Apple silicon) and Windows (x86_64); elsewhere pip builds from source, which needs a Rust toolchain (1.88 or later, from [rustup](https://rustup.rs)).

The R package (R 4.2 or later) isn't on CRAN yet. It installs from GitHub and compiles the Rust core, so it needs the same toolchain, and the first build takes a few minutes:

```r
# install.packages("remotes")
remotes::install_github("rich-iannone/trialforge", subdir = "r", build = FALSE)
```

(`build = FALSE` matters: the package compiles engine crates from elsewhere in the repository, which a source tarball would leave behind.) The command-line tool builds with Cargo:

```bash
cargo install --locked --git https://github.com/rich-iannone/trialforge trialforge-cli
```

[Installation →](https://rich-iannone.github.io/trialforge/user-guide/installation.html)

## Quick Start

```python
import trialforge as tf

trial = tf.study("parallel_continuous", n=300, seed=1, indication="hypertension", weeks=12)
trial
```

```text
<trialforge.Study SIMPAR01 (parallel_continuous), seed=1, cutoff=2025-05-09: TA, TE, TV, TI, TS, DM, SE, SV, EX, CM, AE, DS, MH, LB, VS, SUPPAE, ADSL, ADAE, ADLB, ADVS>
```

That's a 12-week, placebo-controlled hypertension study of 300 subjects: twenty datasets, every one of them checked before `tf.study()` returned. The datasets come back as Polars DataFrames (or pandas, or PyArrow, with `output=`):

```python
trial.sdtm["DM"].select("USUBJID", "AGE", "SEX", "RACE", "ARM", "RFSTDTC").head(5)
```

```text
shape: (5, 6)
┌─────────────────┬─────┬─────┬───────┬──────────────┬────────────┐
│ USUBJID         ┆ AGE ┆ SEX ┆ RACE  ┆ ARM          ┆ RFSTDTC    │
│ ---             ┆ --- ┆ --- ┆ ---   ┆ ---          ┆ ---        │
│ str             ┆ i64 ┆ str ┆ str   ┆ str          ┆ str        │
╞═════════════════╪═════╪═════╪═══════╪══════════════╪════════════╡
│ SIMPAR01-201001 ┆ 63  ┆ F   ┆ WHITE ┆ Drug A 10 mg ┆ 2024-03-01 │
│ SIMPAR01-201002 ┆ 56  ┆ M   ┆ WHITE ┆ Drug A 10 mg ┆ 2024-03-13 │
│ SIMPAR01-201003 ┆ 65  ┆ F   ┆ WHITE ┆ Placebo      ┆ 2024-03-20 │
│ SIMPAR01-201004 ┆ 48  ┆ F   ┆ WHITE ┆ Drug A 10 mg ┆ 2024-03-21 │
│ SIMPAR01-201005 ┆ 64  ┆ M   ┆ WHITE ┆ Placebo      ┆ 2024-03-31 │
└─────────────────┴─────┴─────┴───────┴──────────────┴────────────┘
```

The study was built to show a treatment difference, and its truth manifest says what it realized:

```python
e = trial.truth["endpoint"]
{k: e[k] for k in ("target_difference", "realized_difference")}
```

```text
{'target_difference': -8.0, 'realized_difference': -7.2283}
```

From here, write it out as a submission would have it:

```python
trial.write_submission("out/")                # sdtm/ and adam/: XPT files and a define.xml for each
trial.write("out/", formats=["parquet"])      # or as CSV, Dataset-JSON 1.1 or Parquet
tf.controls("parallel_continuous")            # every control, with its default and description
```

[Get started with trialforge →](https://rich-iannone.github.io/trialforge/user-guide/get-started.html)

## Thirteen kinds of study

Each archetype is a study design with its own processes, datasets and controls, from a two-arm parallel study to event-driven outcomes trials, dose escalation and vaccines.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/archetypes.dark.svg">
    <img src="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/archetypes.light.svg" width="100%" alt="A gallery of the thirteen archetypes, each tile drawn from a generated study with the value it realized and its target: systolic blood pressure change by week, an Emax dose-response for HbA1c, cumulative incidence of first MACE, ADAS-Cog change, overall survival, Lugano best response, PK concentrations by dose, test and reference PK curves, BOIN dose-escalation cohorts with DLTs, children's height by age, exacerbation counts, antibody titers and visual acuity change. The last tile shows tf.archetypes() and tf.controls().">
  </picture>
</p>

| Archetype | What it simulates |
| --- | --- |
| `parallel_continuous` | A randomized, double-blind study with a continuous endpoint: HbA1c in type 2 diabetes, systolic blood pressure in hypertension, or weight in obesity; placebo-controlled, or active-controlled with a non-inferiority margin |
| `dose_ranging_ph2` | A phase 2 dose-ranging study with a sigmoid Emax dose-response, refitted in the truth manifest |
| `cv_outcomes` | An event-driven cardiovascular outcomes trial: recurrent MI and stroke, CV and non-CV death (CE), time to first MACE, ending at a target number of events |
| `cns_alzheimers` | Mild to moderate Alzheimer's disease: ADAS-Cog (11) item responses (FT) from an IRT model of cognitive decline, with LOCF analysis |
| `oncology_solid_tumor` | A randomized solid-tumor study: RECIST 1.1 tumor assessments (TU, TR, RS), confirmed response, progression and death (ADRS, ADTTE, ADTR) |
| `heme_lymphoma` | Relapsed or refractory DLBCL: Lugano 2014 lesions, CT and PET-CT responses with Deauville scores, PFS and OS |
| `phase1_sad_mad` | First in human, single or multiple ascending doses: population-PK concentrations (PC), NCA (PP), dose proportionality |
| `crossover_be` | A 2x2 or replicate crossover bioequivalence or food-effect study: periods, washouts and the BE analysis of AUC and Cmax |
| `dose_escalation` | Phase 1 dose escalation with a 3+3, BOIN or mTPI-2 design: cohorts chosen from DLTs, the DLT-evaluable population and the MTD |
| `pediatric_growth` | Once-weekly vs. daily growth hormone in children: height and weight on the CDC 2000 charts, z-scores and height velocity |
| `respiratory_exacerbation` | A COPD study: negative binomial exacerbations (CE), FEV1 (RE), ADEXAC and time to first exacerbation |
| `vaccine` | A one- or two-dose vaccine study: neutralizing antibody titers (IS), 7-day reactogenicity diaries (FACE, CE) |
| `ophthalmology` | Intravitreal Drug A in neovascular AMD: visual acuity and retinal thickness in each eye (OE), ADBCVA |

Every study has the core SDTM domains (DM, SE, SV, EX, CM, AE with SUPPAE, DS, MH, LB, VS) and ADaM datasets (ADSL, ADAE, ADLB, ADVS), and each archetype adds its own. Adverse events and medications are coded with open dictionaries: MedDRA System Organ Class and Preferred Term names (no MedDRA codes), and RxNorm ingredients with ATC classes.

[Archetypes →](https://rich-iannone.github.io/trialforge/user-guide/archetypes.html)

## Built to a target

Many controls are clinical targets: a median survival, a hazard ratio, a response rate, a number of events. trialforge calibrates the latent model behind the study so that it hits them, and the truth manifest reports each target next to what the study realized.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/truth.dark.svg">
    <img src="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/truth.light.svg" width="100%" alt="The truth manifest of an oncology study: Kaplan-Meier curves of overall and progression-free survival by arm with their medians, and a waterfall plot of each subject's best change in tumor size. Beside them, each target next to what the study realized: an overall survival hazard ratio of 0.70 (realized 0.62, 95% CI 0.47 to 0.83), a control median of 15.0 months (15.3), a progression-free survival hazard ratio of 0.65 (0.58) and control median of 4.5 months (5.5), and confirmed response rates of 40% and 20% (46% and 18%).">
  </picture>
</p>

```python
trial = tf.study("oncology_solid_tumor", n=400, seed=1, os_hr=0.7, orr=[0.4, 0.2])
trial.truth["overall_survival"]["stratified_cox_hr"]
```

```text
{'ci95': [0.4684, 0.8295], 'comparison': 'Drug A vs Control', 'hr': 0.6233}
```

The realized values differ from the targets as a real trial's would: the targets are what the study was designed under, and 400 subjects are a sample. The oncology archetypes also take a crossover-on-progression modifier (control subjects who progress may switch to Drug A), and the event-driven ones can be cut early for an interim analysis of the same subjects.

[The truth manifest →](https://rich-iannone.github.io/trialforge/user-guide/truth.html) · [Analyzing a study →](https://rich-iannone.github.io/trialforge/user-guide/analysis.html)

## Verified, every time

Every study passes three levels of checks before it's returned, and `trial.verify()` runs them again after you change the data:

- **L0, structure:** required variables, types and lengths, ISO 8601 dates, controlled terminology, unique keys and `--SEQ`
- **L1, consistency:** every record's subject in DM, dates in order, study days counted correctly, visits, epochs, deaths and dispositions that agree across domains
- **L2, derivations:** the ADaM recomputed from the SDTM, by code that's independent of the code that derived it

```python
trial.verify()
```

```text
Report(passed=True, findings=[], waived=[])
```

`trial.verify(level=3)` adds Pointblank's SDTMIG conformance rules. Beyond that, the reference implementations agree: admiral and its extensions (admiralonco, admiralophtha, admiralpeds, admiralvaccine) re-derive trialforge's ADaM from its SDTM with no differences, and R's PKNCA recomputes its PK parameters from its concentrations.

[Verification →](https://rich-iannone.github.io/trialforge/user-guide/verification.html)

## Seeded defects, to test a validator

A clean study is a poor test of a validation pipeline: there's nothing to find. With `defects=`, trialforge generates and verifies the clean study, then corrupts copies of its datasets and records every change in a manifest: where it is, what it was, and which findings a validator should report.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/defects.dark.svg">
    <img src="https://raw.githubusercontent.com/rich-iannone/trialforge/main/assets/readme/defects.light.svg" width="100%" alt="Seeded defects in a hypertension study generated with defects=&quot;realistic&quot;: one example of each of the eight defect types injected, such as an AE end date moved before its start, a duplicated CMSEQ, BLOOD changed to Blood in LBSPEC, an orphan USUBJID, a study day counted as if there were a day 0, a wrong CHG, a cleared baseline flag and a flipped TRTEMFL, each with the check rule that found it. Then the score: recall 100% (36 of 36 defects) and precision 100% (53 of 53 findings).">
  </picture>
</p>

```python
dirty = tf.study("parallel_continuous", n=300, seed=1, defects="realistic")
score = dirty.score(dirty.verify())
score.recall, score.precision
```

```text
(1.0, 1.0)
```

`dirty.defects` is the manifest, one row per defect, and `score()` matches any validator's findings against it, overall and per defect type. Ask for a profile (`"light"`, `"realistic"` or `"adversarial"`, the last with each defect in its subtlest form, such as a date one day off or a case-only CT difference), or for counts and rates per type: `defects={"out_of_ct": 5, "ae_end_before_start": 0.02}`.

[Seeded defects →](https://rich-iannone.github.io/trialforge/user-guide/defects.html)

## Python, R and the command line

The R package has the same functions, and the same seed and controls give the same subjects, down to the bytes of the XPT files:

```r
library(trialforge)
library(dplyr)

trial <- study("parallel_continuous", n = 300, seed = 1, indication = "hypertension", weeks = 12)

as_tibble(trial$adam$ADVS) |>
  filter(PARAMCD == "SYSBP", AVISIT == "WEEK 12", ANL01FL == "Y") |>
  summarise(n = n(), mean_chg = round(mean(CHG), 1), .by = TRTP)
```

```text
# A tibble: 2 × 3
  TRTP             n mean_chg
  <chr>        <int>    <dbl>
1 Drug A 10 mg   147    -13
2 Placebo        145     -5.7
```

A study can also be a spec file, in YAML or JSON, which any of the three can generate:

```yaml
spec_version: 0
study:
  archetype: parallel_continuous
  studyid: HTN001
  seed: 20261013
population:
  n: 240
controls:
  indication: hypertension
  weeks: 12
  change: [-4, -11]
  dropout_rate: 0.12
```

```bash
trialforge generate examples/hypertension.yaml -o out/
```

In Python that's `tf.study_from_spec("examples/hypertension.yaml")`, and in R `study_from_spec("examples/hypertension.yaml")`.

[Study specs →](https://rich-iannone.github.io/trialforge/user-guide/study-specs.html) · [Reproducibility →](https://rich-iannone.github.io/trialforge/user-guide/reproducibility.html)

## And more

| | |
| --- | --- |
| **File formats** | SAS XPT v5, CSV, CDISC Dataset-JSON 1.1 and Parquet, with `write_submission()` laying out `sdtm/` and `adam/` as a submission would |
| **define.xml** | A Define-XML 2.1 document for each standard, with origins, methods and codelists from trialforge's own metadata bundle |
| **Interim analyses** | `interim_months` (oncology) and `interim_events` (`cv_outcomes`) cut the same study early, with the same subjects |
| **Crossover on progression** | Control subjects who progress may switch to Drug A, and their survival follows its hazard from then on |
| **Determinism** | Every draw comes from a seeded, addressed stream, so a study is the same on every platform, and adding an AE term doesn't shift the rest |
| **A JSON Schema** | Study specs are validated against [`spec/study-spec.schema.json`](spec/study-spec.schema.json), and golden cases in `spec/conformance/` keep the bindings in step |
| **Any data frame** | Polars, pandas or PyArrow in Python; data frames with variable labels in R |

The [User Guide](https://rich-iannone.github.io/trialforge/user-guide/get-started.html) covers all of this, with executed examples.

## Development

The repository is a Rust workspace (`crates/`), with the Python package in `python/` (pyo3 and maturin) and the R package in `r/` (extendr). Development needs Rust 1.88 or later, [uv](https://docs.astral.sh/uv/), and R 4.2 or later with devtools and rextendr.

```bash
make py-install   # build the extension into .venv (again after any Rust change)
make r-install    # build and install the R package from the source tree
make check        # rustfmt, clippy, ruff, pyright, and every test suite
make help         # all targets
```

## License

MIT © Richard Iannone
