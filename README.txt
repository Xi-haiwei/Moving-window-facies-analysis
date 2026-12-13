MOVING-WINDOW ANALYSIS OF VERTICAL FACIES SUCCESSIONS
======================================================

Author
------
Dr. Haiwei Xi [1] and Prof. Peter Burgess [2]
Affiliation [1]: China National Offshore Oil Corporate, Shanghai, China.
Affiliation [2]: University of Liverpool, U.K.
Email: haiwei-geo@outlook.com
GitHub: [https://github.com/Xi-haiwei]

Overview
--------
This MATLAB code performs moving-window analysis of vertical facies successions. 
It reads section data from individual text files and generates a vertical section plot and a p-triangle for each section. 
The analysis also calculates section length, mean facies unit thickness, Pc, and Pa, and stores the results in a summary
matrix that can be exported for further analysis.

Published on Journal of Sedimentary Research, 2026 
Title: Order, disorder, alternations, and cycles: robust analysis of patterns in vertical facies successions using a moving-window method
DOI: https://doi.org/10.2110/jsr.2025.115
Full text available at: https://livrepository.liverpool.ac.uk/3197660/

Folder Structure
----------------
Keep the MATLAB script and the "section data" folder in the same directory:

project/
|-- moving_window_analysis.m
|-- section data/
    |-- section_01.txt
    |-- section_02.txt
    |-- section_03.txt
    |-- ...
    |-- faciesColourMap

Input Data
----------
Each section is stored in a separate .txt file inside the "section data"
folder. Each file contains two columns:

1. Facies unit thickness
2. Corresponding facies code

The first row represents the base of the section, and the last row represents
the top. Make sure the thickness and facies code are provided for every
facies unit, with no header row unless the MATLAB script is configured to
skip one.

Facies Colours
--------------
A custom colormap can be defined in the MATLAB code. Assign a colour to each
facies code so that the same facies code is displayed consistently across
all sections and plots. Update the colormap whenever new facies codes are
added.

Outputs
-------
For each input section, the script generates:

- A vertical section plot showing the facies succession.
- A p-triangle representing the facies succession.

The analysis also calculates the following values for each section:

- Section length / total facies units
- Mean facies unit thickness / (m)
- Pc / overall degree of cyclicity, between 0 and 1, 1 is perfectly cyclic and 0 is non-cyclic
- Pa / degree of lithofacies alternations, between 0 and 1, lower value indicates higher degree of facies alternation

The results are collected in a summary matrix, with one row per section.
This matrix can be displayed in MATLAB and exported for use in other
software or for further statistical analysis.

How to Run
----------
1. Place the MATLAB script and the "section data" folder in the same
   directory.
2. Add each section as a separate .txt file in the "section data" folder.
3. Check that the two columns in every file follow the input format described
   above.
4. Edit the custom colormap to match the facies codes in your dataset.
5. Run the MATLAB script.

Notes
-----
- The first row is always interpreted as the section base.
- The last row is always interpreted as the section top.
- All thickness values should use the same unit.
- Facies codes should be consistent across all input files.
- The output summary matrix follows the order in which sections are read
  by the script.
