# Moving-Window Analysis of Vertical Facies Successions

MATLAB code for quantitatively analysing order, disorder, alternations, and cyclicity in vertical facies successions using a moving-window approach.

**Repository:** [Xi-haiwei/Moving-window-facies-analysis](https://github.com/Xi-haiwei/Moving-window-facies-analysis)

## Associated publication

Xi, H., Burgess, P. M., & Jerrett, R. M. (2026).  
**Order, disorder, alternations, and cycles: Robust analysis of patterns in vertical facies successions using a moving-window method.**  
*Journal of Sedimentary Research*, 96(2), 172–189.  
[https://doi.org/10.2110/jsr.2025.115](https://doi.org/10.2110/jsr.2025.115)

The full text is available from the [University of Liverpool Repository](https://livrepository.liverpool.ac.uk/3197660/).

## Overview

This repository contains MATLAB code for applying moving-window analysis to vertical facies successions. The method evaluates stratigraphic order at different window sizes and positions along a section.

For each section, the script can generate:

- A vertical section plot showing the facies succession.
- A p-triangle summarising the moving-window results.

It also calculates section-level summary metrics, including the number of facies units, mean facies-unit thickness, **Pc**, and **Pa**.

The method and its geological applications are described in the associated Journal of Sedimentary Research article.

## Repository contents

```text
Moving-window-facies-analysis/
├── multipleSectionMovingWindowAnalysis.m
└── sectionData/
    └── Synthetic/
        ├── [section data files].txt
        └── [facies colour-map file].txt
```

The MATLAB script currently reads `.txt` files from `sectionData/Synthetic/`. Keep this folder structure unchanged unless you also update the input path in the script.

## Input data

### Section files

Each vertical section should be provided as a separate plain-text `.txt` file. The section data file contains two numeric columns, with no header row:

| Column | Description |
|---|---|
| 1 | Facies-unit thickness |
| 2 | Corresponding facies code |

The first row represents the **base** of the section, and the last row represents the **top**. Each row represents one facies unit. Thickness values should use a consistent unit within and across the sections being compared.

### Facies colour map

A separate colour-map text file is used to define the display colours for the facies codes. The script identifies this file by the text `ColourMap` in its filename and does not treat it as a section to be analysed.

Use the format of the example colour-map file provided in `sectionData/Synthetic/` as a template. Make sure that every facies code used in the section files has a corresponding colour-map entry.

## Running the analysis

1. Download or clone this repository.
2. Open MATLAB and set the current working directory to the repository folder.
3. Check that the section files and the colour-map file are in `sectionData/Synthetic/`.
4. Open and run `multipleSectionMovingWindowAnalysis.m`.
5. Review the vertical-section plots, p-triangles, and the summary matrix in the MATLAB workspace.

**Note:** The input folder is currently specified directly in the script as `sectionData/Synthetic/`. If you want to analyse data in a different folder, update the `sectionFpath` and file-list path in the script accordingly.

## Summary metrics

The script creates a summary matrix named `summaryMetricsAllSections`, with one row for each analysed section and four columns:

| Column | Metric | Description |
|---|---|---|
| 1 | Section length | Number of facies units in the section |
| 2 | Mean unit thickness | Mean thickness of the facies units (in the input thickness unit; the code labels this as metres) |
| 3 | Pc | Proportion of evaluable windows that show strong evidence for facies order |
| 4 | Pa | Proportion of possible windows that can be meaningfully evaluated |

In the current script, a window is counted as showing strong evidence for order when its p-value is `<= 0.01` and its DCI is `>= 0.1`. Windows are evaluated from a minimum size of four facies units; windows with fewer than four distinct facies are not evaluated.

The summary matrix is created in the MATLAB workspace. The save command in the current script is commented out, so save or export the matrix manually if you want to retain the results after the MATLAB session ends.

## Results
<img width="2856" height="5192" alt="Figure4-v6" src="https://github.com/user-attachments/assets/9f4f6a11-8cd7-43e9-a594-23bb5193603f" />

## Citation

If you use this code in your research, please cite the associated publication:

> Xi, H., Burgess, P. M., & Jerrett, R. M. (2026). Order, disorder, alternations, and cycles: Robust analysis of patterns in vertical facies successions using a moving-window method. *Journal of Sedimentary Research*, 96(2), 172–189. https://doi.org/10.2110/jsr.2025.115

## Code development

The original code was initiated by **Peter Burgess** (University of Liverpool) and subsequently updated and developed by **Haiwei Xi** (China National Offshore Oil Corporation, Shanghai, China).

For questions about the code, please contact:

**Haiwei Xi**  
Email: [haiwei-geo@outlook.com](mailto:haiwei-geo@outlook.com)  
GitHub: [https://github.com/Xi-haiwei](https://github.com/Xi-haiwei)

## License

No open-source license is currently specified for this repository. Please contact the code authors before redistributing or reusing the code beyond what is permitted by applicable law and the associated publication.
