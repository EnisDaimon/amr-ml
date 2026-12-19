# 06_report — figures and the versioned report

| | |
|---|---|
| **Inputs** | the outputs of stages 01 and 03–05 |
| **Outputs** | `results/<utc-timestamp>_<antibiotic>/` containing `report.md`, `metrics.json`, `figures/*.png` and copies of the tables |

Every run gets its own directory and `results/latest` is repointed at it, so a
result can always be traced to the commit and configuration that produced it
instead of being quietly overwritten. The report stamps the git revision, the
Python and library versions, and the full configuration.

## Charting conventions

- Model identity is carried by colour **and** line style, so the figures survive
  colour-vision deficiency and greyscale printing.
- The CV scheme is a separate panel, not a separate colour: the comparison the
  reader must make is within a panel.
- Every figure has a table counterpart in `report.md`. No number exists only as
  a pixel.
- Precision-recall curves are shown next to ROC because ROC flatters a model
  when resistance is rare.
