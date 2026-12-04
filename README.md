# serumsource

**Find out which EV proteins come from serum — a core algorithm R package**

`serumsource` analyses SILAC Heavy/Light labelled extracellular-vesicle (EV)
proteomics data and answers one question per protein: **is this protein
really carried by serum, or is it just background / residual EV material?**

## How it works in one minute

1. Your input is a MaxQuant annotation table (xlsx). Each sample has a
   **Light** and a **Heavy** intensity channel.
2. For every protein and replicate we compute the **Light fraction** =
   Light / (Light + Heavy). Serum proteins are enriched in the Light
   channel, so a high Light fraction points towards serum.
3. We measure how much the Light fraction **wobbles in the control group
   (UCEV)** — that wobble is the background noise floor.
4. A target group is called **serum-derived** only when its Light fraction
   clearly exceeds that noise floor, with enough replicate support.
5. Finally, a **p0-based source correction** converts the excess into an
   estimated **serum fraction** (0-1) per protein.

> **Design principle**: this package does the **math only** — no plots, no
> file output. Plotting, CSV/XLSX export, the Markdown report and the HTML
> notebook live in a separate downstream script:
> [`downstream/downstream_analysis.R`](downstream/downstream_analysis.R).

> **Control rule-case assignment.** The rule case (integer 1-4) that drives
> the classification branches is **provided by you** as an input column
> (`Rule_case`, default name; renamable via `annotation_cols$rule_case`).
> How the cases are derived from the control Light/Heavy channels is
> entirely up to the analyst — the package consumes only the case number.

---

## 1. Workflow Overview

```
MaxQuant annotated table (xlsx)
        |
        v
+---------------------------------------------+
| read_input_data()      read + NA handling   |
| prepare_long_data()    long table + rep     |
|   validity flags                           |
|   +-- Paired_LH_Valid_Rep  both > 0         |
|   +-- Lpos_Hany_Valid_Rep  L > 0, H present |
|   +-- Target_L_Dominant_Rep L/(L+H) >= 0.70 |
+---------------------------------------------+
        |
        v
+---------------------------------------------+
| compute_ucev_background()                   |
|   per-protein robust SD of Light fraction   |
|   (MAD-based)                               |
|   -> global SD floor (max(0.02, median))    |
+---------------------------------------------+
        |
        v
+---------------------------------------------+
| analyze_one_group()   for each target group |
|   pre-assigned Rule_case (input column) ->  |
|   four rule cases:                          |
|   Case 1/2: no usable control Light         |
|     baseline -> Acquired-only L1/L2         |
|     (case 1: target Heavy > 0 in at most    |
|     1 replicate; case 2: loose dominance    |
|     L/(L+H) >= 0.10; else                   |
|     Control_absent_other)                   |
|   Case 4: labeling failure / conflict       |
|     (remaining patterns) -> Unclassified    |
|   Case 3: >= 2 both-channel replicates      |
|     -> Source-corrected high/medium         |
|       confidence, single-peptide candidates,|
|       Likely_residual, Ambiguous            |
| calibrate_serum_light()                     |
|     -> Serum_L_Calibrated_<sample> columns  |
+---------------------------------------------+
        |
        v
   run_core_analysis()  ->  list of results (no I/O)
        |
        v  (hand off to the downstream script)
+---------------------------------------------+
| downstream/downstream_analysis.R            |
|   +--> CSV / XLSX result tables             |
|   +--> 7 key figures (PNG)                  |
|   +--> Analysis_Report.md                   |
|   +--> Analysis_Notebook.nb.html            |
+---------------------------------------------+
```

## 2. Input File Format

One annotated MaxQuant workbook (`.xlsx`), one protein per row. The sheet
holds three groups of columns:

**A. Annotation columns** (renamable via `annotation_cols`):

| Column (default name) | Required | Used for |
|---|---|---|
| `Protein IDs` | ✅ | Protein key |
| `Protein names` | ✅ | Output annotation |
| `Gene names` | ✅ | Output annotation |
| `Representative ID` | optional | Output row label (NA placeholder if absent) |
| `In_house_db` | optional | Database-evidence annotation |
| `Plasma_Altas_db` | optional | Database-evidence annotation |
| `Rule_case` | ✅ (renamable) | Pre-classified control rule case, integer 1-4; proteins without a valid value become `Rule_case_uncovered` |

**B. Per-sample intensity/peptide columns** — three columns per biological
sample; names are free but must match `sample_info` (default prefixes
shown):

| Column | Content |
|---|---|
| `Intensity L <sample>` | Light-channel (serum-derived) intensity |
| `Intensity H <sample>` | Heavy-channel (EV-endogenous) intensity |
| `Unique peptides <sample>` | Unique peptide count |

**C. Sample-to-group mapping** — supplied via `sample_info`
(`build_sample_info()`): `sample_id`, `group`, and the three column names
above per sample. The input workbook **must carry a `Rule_case` column**
(integer 1-4, one value per protein; see the annotation table above) that
you classified beforehand from the control group's Light/Heavy channels —
the run stops if the column is absent.

Notes:

- `reference_group` is a parameter (default `"UCEV"`, matching the NP_1
  defaults of `build_sample_info()`). Any group in `sample_info` can be
  the control.
- Target groups are all remaining groups by default (`target_groups =
  NULL` auto-detect) — one or more target groups both work, each
  analysed against the control.
- Replicate count is free (>= 2 recommended); the default 3 replicates
  per group only reflects the NP_1 design and can be changed by passing
  your own `sample_info`.
- Column names are free as long as they match `sample_info`; missing
  values are empty cells or `NA`/`NaN` (custom codes via the `na`
  argument).

## 3. Installation

```r
# Core dependencies
install.packages(c("readxl", "dplyr", "magrittr", "purrr", "tibble"))

# Option A: install from GitHub
# install.packages("remotes")
remotes::install_github("xuelixu90/SILAC-SAPC")

# Option B: install from local source (point pkg_dir to the folder
# containing DESCRIPTION)
pkg_dir <- "path/to/serumsource"
install.packages(pkg_dir, repos = NULL, type = "source")
```

> Downstream dependencies (only needed for the script, **not** the package):
> `ggplot2`, `writexl`, `stringr`, `tidyr`, `rmarkdown`, `knitr`.

## 4. Quick Start

### 4.1 Core computation (package)

```r
library(serumsource)

# Only input_file is required -- every other argument has a default matching
# the NP_1 dataset. Shown here with explicit arguments for clarity:
core <- run_core_analysis(
  input_file      = "path/to/MaxQuant_annotated_with_total.xlsx",  # required
  sample_info     = build_sample_info(),    # group/column mapping (NP_1 defaults);
                                            # replicate count = rows you declare per group
  reference_group = "UCEV",                  # control group name
  target_groups   = NULL,                    # NULL = auto: all groups except reference
  params          = serum_source_params()    # thresholds; see Section 7 to customise
)

# Where is the replicate count? It is NOT a separate argument:
#   * how many replicates each group has  -> sample_info (declare 1 row per
#     replicate; any count works, the NP_1 default is 3 per group)
#   * how many valid replicates a protein needs -> params$min_valid_reps
#     (default 2); params$n_replicates (default 3) records the expected
#     design. Both are set via serum_source_params(min_valid_reps = ...,
#     n_replicates = ...).
#
# Complete example: 4 replicates per group, a protein needs >= 2 valid
# replicates (the input workbook must also carry the Rule_case column):
#   si <- build_sample_info(
#     sample_names = c("CTRL_1", "CTRL_2", "CTRL_3", "CTRL_4",
#                      "KO_1", "KO_2", "KO_3", "KO_4"),
#     groups       = rep(c("CTRL", "KO"), each = 4))
#   p  <- serum_source_params(min_valid_reps = 2, n_replicates = 4)
#   core <- run_core_analysis(input_file, sample_info = si, params = p,
#                             reference_group = "CTRL", target_groups = "KO")

# New dataset with different groups or column names? Two easy ways:
#
# (a) Standard MaxQuant naming ("<prefix> <sample>"): just list your samples
#     and groups - column names are built automatically:
#   my_mapping <- build_sample_info(
#     sample_names = c("WT_rep1", "WT_rep2", "WT_rep3",
#                      "KO_rep1", "KO_rep2", "KO_rep3"),
#     groups       = rep(c("WT", "KO"), each = 3))
#
# (b) Completely different column names: build the mapping tibble by hand:
#   my_mapping <- tibble::tibble(
#     sample_id      = c("s1", "s2", "s3"),
#     group          = c("CTRL", "TGT", "TGT"),
#     light_column   = c("L_s1", "L_s2", "L_s3"),
#     heavy_column   = c("H_s1", "H_s2", "H_s3"),
#     peptide_column = c("P_s1", "P_s2", "P_s3"))
#
#   then: run_core_analysis(input_file, sample_info = my_mapping,
#                           reference_group = "CTRL", target_groups = "TGT")

# core$results        : per-protein classification (all comparisons)
# core$all_merged     : results with calibrated Serum_L columns
# core$primary_serum  : primary serum-derived proteins
# core$case_summary   : classification counts per group
print(core$case_summary, n = 100)
```

**All arguments of `run_core_analysis()` at a glance:**

| Argument | Default | When to change it |
|---|---|---|
| `input_file` | (required) | - |
| `sheet_name` | `1` | Your data is not on the first sheet |
| `sample_info` | `build_sample_info()` | Different samples/groups/**replicate count** than NP_1 (see example above) |
| `reference_group` | `"UCEV"` | A different control group name |
| `target_groups` | `NULL` (auto) | Analyse only a subset of groups |
| `params` | `serum_source_params()` | Loosen/tighten thresholds (Section 8) |
| `annotation_cols` | NP_1 column names | Your workbook uses different column names |
| `na` | MaxQuant NA strings | Other missing-value codes in your table |

`annotation_cols` is the one to watch for new datasets - it maps logical
keys to the actual column names in **your** workbook. `protein_ids`,
`protein_names`, `gene_names` and `rule_case` are required;
`representative_id`, `in_house_db` and `plasma_atlas_db` are optional
(they only enrich the output annotation and are skipped when the columns
are missing):

```r
run_core_analysis(input_file, annotation_cols = c(
  protein_ids       = "Protein IDs",
  representative_id = "Representative ID",
  protein_names     = "Protein names",
  gene_names        = "Gene names",
  in_house_db       = "In_house_db",
  plasma_atlas_db   = "Plasma_Altas_db",
  rule_case         = "Rule_case"
))
```

### 4.2 Full analysis (core + downstream script)

```r
library(serumsource)

# 1. Core computation (all parameters have NP_1 defaults -- see 3.1)
core <- run_core_analysis(
  input_file = "path/to/MaxQuant_annotated_with_total.xlsx"
)

# 2. Downstream: plots, CSV/XLSX, report, notebook
source("downstream/downstream_analysis.R")

# Only core_result / input_file / output_dir are required.
# sample_info / params / group names MUST match the values used in step 1.
run_downstream_analysis(
  core_result     = core,                   # result list from run_core_analysis()
  input_file      = "path/to/MaxQuant_annotated_with_total.xlsx",
  output_dir      = "path/to/output",       # created if it does not exist
  sample_info     = build_sample_info(),    # group mapping (must match step 1)
  reference_group = "UCEV",                 # control group name
  target_groups   = NULL,                   # NULL = auto: all groups except
                                            # reference_group; or set explicitly,
                                            # e.g. c("DGEV_PC_1-3", "UCEVPC")
  params          = serum_source_params(),  # thresholds (must match step 1)
  annotation_cols = c(                      # column mapping (must match step 1)
    protein_ids = "Protein IDs", protein_names = "Protein names",
    gene_names = "Gene names"               # pass exactly what you used above
  ),
  make_plots      = TRUE,                   # generate & save the 7 figures
  save_outputs    = TRUE,                   # write CSV / XLSX tables
  write_report    = TRUE,                   # build Analysis_Report.md
  render_notebook = TRUE                    # render Analysis_Notebook.nb.html
)
```

After completion, `output_dir` contains:

| File | Content |
|---|---|
| `Analysis_Report.md` | **Start here** — Markdown report with all figures |
| `Analysis_Notebook.nb.html` | Interactive HTML notebook — full execution log |
| `Analysis_Notebook.html` / `.md` | Print-friendly HTML and plain Markdown |
| `plots/*.png` | 7 key visualizations |
| `00_All_Comparisons_Merged_Results.csv` | Per-protein results for all comparisons |
| `00_All_Comparisons_Primary_Serum_Derived_Merged.csv` | Merged primary serum-derived proteins |
| `00_Classification_Summary_by_Group.csv` | Classification summary |
| `00_Database_Annotation_Summary_All_Groups.csv` | Database evidence summary |
| `<group>_vs_UCEV/` subdirectories | Full result tables by category for each group |
| `Serum_Source_Analysis_All_Groups_Summary.xlsx` | Key-table summary workbook |

## 5. How the classification works

### 5.1 Per-replicate flags (long table `lh_long`)

For every protein x replicate we first decide whether the numbers can be
trusted:

| Flag | Plain-language meaning |
|---|---|
| `Paired_LH_Valid_Rep` | Both Light and Heavy intensities are present and positive |
| `Lpos_Hany_Valid_Rep` | Light detected and the Heavy channel is present in the data (Heavy may be 0) — qualifies replicates for Source-corrected calls (rule case 3) |
| `Target_L_Dominant_Rep` | Light is clearly dominant (Light > 0 and L/(L+H) >= 0.70, or Heavy is absent) |
| `High_Pep_Matched_Rep` | Valid pair measured with >= 2 unique peptides |
| `Single_Pep_Matched_Rep` | Valid pair measured with >= 1 unique peptide |

Light fraction: `Light_fraction = Light / (Light + Heavy)`.

### 5.2 The background noise floor (UCEV)

The control group UCEV should contain **no** serum-derived signal, so its
Light-fraction variation is pure background. For each protein we compute a
robust SD (MAD x 1.4826) across UCEV replicates; a global floor
`global_fraction_sd_floor = max(0.02, median(per-protein SD))` keeps
thresholds stable for very quiet proteins.

### 5.3 Classification rules

**Step 1 — control rule case (input column).** Each protein arrives with a
pre-classified `Rule_case` (integer 1-4) that you derived from the control
replicates' raw channels (`0` not detected, `H` Heavy only, `L` Light only,
`B` both). The mapping used in the NP_1 analysis:

| Case | Control pattern | Branch |
|---|---|---|
| 1 | Almost no signal — at most 1 of the control replicates is detected | Acquired-only |
| 2 | Heavy-channel dominant — the Heavy-only channel is clearly the main signal | Acquired-only |
| 3 | Both channels reliably detected | Source-corrected |
| 4 | Labeling failure or conflict — all remaining patterns | Unclassified |

> The case must be supplied in the input data; the downstream computation
> only consumes the case number. Proteins without a valid 1-4 value become
> `Rule_case_uncovered`.

**Step 2 — Acquired-only (cases 1/2).** Case 1 applies a Heavy-channel
guard: the target may have Heavy > 0 in at most one replicate. Case 2 has
no Heavy constraint. Qualifying proteins need >= 2 Light-dominant target
replicates — case 1 uses the strict dominance set `L/(L+H) >= 0.70`,
case 2 the loose set `L/(L+H) >= 0.10` (`case2_min_light_ratio`). A call
is `Acquired-only (Level 1)` when enough of the dominant replicates carry
>= 2 unique peptides, `Acquired-only (Level 2)` when enough carry
>= 1 unique peptide; proteins that miss either bar become
`Control_absent_other`.

**Step 3 — Source-corrected (case 3).** Qualification (>= 2 valid
replicates) and peptide support are counted on Light-positive replicates
whose Heavy channel is present (may be 0). By default the statistics
(excess, medians, SD, CV, per-replicate excess support) are computed on
the same qualifying set (`case6_stats_use_qualifying_set = TRUE`), i.e.
a Light-only replicate contributes its Light fraction of 1.0; set the
parameter to `FALSE` to restrict statistics to paired Heavy > 0
replicates. A call needs Light-fraction **excess** over
the control baseline passing `threshold = max(0.05, k x sigma)`
(k = 3 high confidence, k = 2 medium; sigma = max(control robust SD,
0.02)) with enough supporting replicates (>= 3 valid replicates need
>= 2 supporting, exactly 2 valid need 2); high confidence additionally
requires serum-fraction CV <= 0.50:

| Classification | In plain words |
|---|---|
| Source-corrected, high confidence | >= 2-peptide evidence, strong excess, replicates agree, low CV |
| Source-corrected, medium confidence | >= 2-peptide evidence, clear excess, replicates agree |
| Source-corrected, single-peptide (strong) candidate | Same rules but only >= 1-peptide evidence |
| Likely_residual | Excess <= 0 — looks like background |
| Ambiguous | Everything else |

Case-4 proteins remain `Unclassified`; when the control case is known but
the target lacks usable data the protein is `Target_group_missing`.
Proteins whose input `Rule_case` is missing or outside 1-4 become
`Rule_case_uncovered`.

### 4.4 Peptide-evidence columns in the outputs

To make the Level 1 / Level 2 evidence explicit, each result row carries
per-replicate evidence counters and a plain label:

| Column | Meaning |
|---|---|
| `Control_Rule_Case` / `Control_n_detect_reps` / `Control_n_H_only_reps` / `Control_n_L_only_reps` / `Control_n_Both_reps` | The assigned control rule case (1-4) and the per-replicate channel-pattern counts behind it |
| `Target_LposHany_Valid_Reps` | Light-positive target replicates whose Heavy channel is present (may be 0) — the qualification/support count for Source-corrected calls |
| `Target_High_Pep_Paired_Reps` / `Target_Single_Pep_Paired_Reps` | Replicates with a valid Light/Heavy pair measured with >= 2 / >= 1 unique peptides — the evidence behind Source-corrected calls |
| `Target_High_Pep_L_Dom_Reps` / `Target_Single_Pep_L_Dom_Reps` | Same peptide rule applied to Light-dominant replicates — the evidence behind Acquired-only calls |
| `Peptide_Evidence_Level` | `Level 1 (>=2 unique peptides)` or `Level 2 (>=1 unique peptide)`, matching the peptide-evidence rows in the classification criteria; blank for proteins that received no serum-source category |

Note: the L-dominant counters are diagnostic only for Source-corrected rows
(those are called from paired Light-fraction excess, not from Light
dominance), so zeros there are expected and do not weaken the call.

`Primary serum categories` = the 4 strong-evidence labels above
(Acquired L1/L2 + corrected high/medium confidence).

### 5.4 p0 source correction: from "excess" to "serum fraction"

`p0` = median of Heavy/(Heavy+Light) in UCEV — the fraction of EV material
that stayed on the Heavy channel. For each target replicate:

```
A = Heavy / p0                     # total EV estimate
expected_residual_L = A * (1 - p0) # Light we would expect from residual EVs
serum_L = max(Light - expected_residual_L, 0)   # Light above that = serum
serum_fraction = serum_L / (A + serum_L)
```

`calibrate_serum_light()` does the same conversion in intensity units,
producing `Serum_L_Calibrated_<sample>` columns (raw Light intensity is used
directly when the control is absent).

## 6. Step-by-Step Usage (flexible API)

Prefer to run the pipeline piece by piece? Each exported function is
independent:

```r
raw  <- read_input_data("path/to/MaxQuant_annotated_with_total.xlsx")  # 1. read
si   <- build_sample_info()                # 2. sample->group mapping (en dash names)
prep <- prepare_long_data(raw, si)         # 3. long table + annotation
bg   <- compute_ucev_background(prep$lh_long)  # 4. background noise floor

r1 <- analyze_one_group(prep$lh_long, prep$annotation,   # 5. classify one group
                        "UCEV", "UCEVPC",
                        global_fraction_sd_floor = bg$global_fraction_sd_floor)
# the rule cases come from the input `Rule_case` column of your workbook
```

## 7. Exported Core Functions

| Function | What it does |
|---|---|
| `read_input_data()` | Read the annotated MaxQuant Excel workbook |
| `build_sample_info()` | Default sample-to-column mapping for the NP_1 dataset |
| `prepare_long_data()` | Build the long-format Heavy/Light table + annotation |
| `compute_ucev_background()` | Estimate the background noise floor from UCEV |
| `analyze_one_group()` | Classify one target group against one control |
| `calibrate_serum_light()` | Convert excess into calibrated serum Light intensity |
| `run_core_analysis()` | Run the whole computation in one call (no I/O) |
| `serum_source_params()` | All threshold parameters in one object |
| `primary_serum_categories()` | The four strong-evidence category labels |

## 8. Custom Parameters

All thresholds live in one object. The ones you are most likely to touch:

```r
p <- serum_source_params(
  min_absolute_light_excess = 0.05,     # smallest excess that counts as "real"
  background_multiplier_high = 3,       # sigma multiplier for high confidence
  background_multiplier_medium = 2,     # sigma multiplier for medium confidence
  min_light_dominance_ratio = 0.70,     # L/(L+H) cutoff for Light dominance
                                        # (case 1 strict set)
  case2_min_light_ratio = 0.10,         # L/(L+H) loose set for case 2
  min_valid_reps = 2,                   # minimum valid replicates required
  n_replicates = 3                      # expected replicates per group
)
core <- run_core_analysis(..., params = p)
```

<details>
<summary>All parameters (defaults shown)</summary>

| Parameter | Default | Meaning |
|---|---|---|
| `min_valid_reps` | 2 | Minimum valid replicates per protein (entry gate) |
| `n_replicates` | 3 | Expected biological replicates; sets the support-rule tier boundary |
| `min_absolute_light_excess` | 0.05 | Smallest excess that counts as "real" |
| `background_multiplier_high` | 3 | Sigma multiplier for high confidence |
| `background_multiplier_medium` | 2 | Sigma multiplier for medium confidence |
| `min_support_reps_when_three_valid` | 2 | Supporting reps required when >= 3 valid reps exist |
| `min_support_reps_when_two_valid` | 2 | Supporting reps required when 2 valid reps exist |
| `max_serum_fraction_cv_high_confidence` | 0.50 | Max CV for high-confidence calls |
| `minimum_fraction_sd_floor` | 0.02 | Lower floor on the Light-fraction SD |
| `min_light_dominance_ratio` | 0.70 | L/(L+H) cutoff for case-1 Light dominance |
| `case1_h_constraint` | `"standard"` | Case-1 target Heavy guard (`"none"` disables it) |
| `case2_min_light_ratio` | 0.1 | L/(L+H) cutoff for case-2 loose dominance |
| `case2_hhb_min_heavy_fraction` | 0 | Optional HHB gate on the control B replicate (0 = no limit) |
| `case6_stats_use_qualifying_set` | `TRUE` | Source-corrected statistics on the L>0/H>=0 set (`FALSE` = paired only) |
| `eps` | 1e-12 | Numerical tolerance |

</details>

Adding new experimental groups: simply extend the mapping table returned by
`build_sample_info()` (keep en dash column names), and pass the group names
to `target_groups`.

## 9. Full Analysis Report

A complete HTML analysis report (TOC, code, tables and all figures) generated
with the NP_1 dataset is available in `docs/index.html`.

> **View it online**: <https://xuelixu90.github.io/SILAC-SAPC/>

> **New to coding?** Read the
> [plain-language usage guide](https://xuelixu90.github.io/SILAC-SAPC/usage.html)
> — copy-paste code, change two paths, done.

The report reproduces the full Heavy/Light serum-source workflow across
4 target groups vs the UCEV control.

> **Note**: `docs/index.html` was generated under an earlier rule version.
> Re-render `docs/report_source/SerumSourceAnalysis.Rmd` with the current
> package before citing numbers.

## 10. Testing

```r
testthat::test_local("path/to/serumsource")
```
