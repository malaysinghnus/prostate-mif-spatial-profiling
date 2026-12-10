# Prostate mIF Spatial Profiling Pipeline

[![Publication DOI](https://img.shields.io/badge/Publication-10.1002%2Fcam4.72514-blue)](https://doi.org/10.1002/cam4.72514)
[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20371827.svg)](https://doi.org/10.5281/zenodo.20371827)

Companion source code for the published article:

**Structure Based Immune Profiling Using Multiplex Immunofluorescence Images for Prostate Cancer**

## Status

This repository provides companion code for the article published in *Cancer Medicine* (2026).

**Paper link:** [https://doi.org/10.1002/cam4.72514](https://doi.org/10.1002/cam4.72514)

---

## Overview

This repository contains the source code and analysis files used for automated multiplex immunofluorescence (mIF) image processing, tissue-aware immune phenotyping, statistical analysis, and figure generation for the associated manuscript.

The pipeline integrates:

- multiplex immunofluorescence whole-slide image processing
- cell segmentation and phenotype detection
- tissue-aware immune profiling using H&E-based tissue classification
- statistical analysis and plotting
- classification analysis using Orange workflows

---

## Repository structure

### `mIF_pipeline_code`
MATLAB (R2022a) and QuPath (v0.2.0-m2) code used to implement the main image-processing pipeline.

- MATLAB version notes are provided in:
  - `mIF_pipeline_code/MATLAB_specifications.txt`

### `Orange_files`
Orange (v3.35) project files and related outputs used for classification analysis.

### `python_plot_code`
Python (v3.8.19) code used for statistical analysis and figure generation.

- Recommended environment:
  - `torch190`
- Requirements file:
  - `python_plot_code/torch190/requirements.txt`

These folders also include code used to generate plots and figures included in the manuscript.

---

## Requirements

The main software used in this study includes:

- MATLAB R2022a
- QuPath v0.2.0-m2
- Python 3.8.19
- Orange 3.35

Additional Python dependencies are listed in:

- `python_plot_code/torch190/requirements.txt`

---

## How to run

### 1. Whole-slide image processing
Run the MATLAB and QuPath scripts in `mIF_pipeline_code` to:

- detect tissue regions
- segment cells in mIF images
- extract fluorescence intensities
- perform phenotype detection
- register H&E and mIF images
- generate phenotype tables

### 2. Statistical analysis and plotting
Run the Python scripts in `python_plot_code` to:

- perform downstream statistical analysis
- generate manuscript figures
- create phenotype trend plots

### 3. Classification analysis
Use the Orange workflows in `Orange_files` to reproduce the classification analyses reported in the manuscript.

---

## Published article title

**Structure Based Immune Profiling Using Multiplex Immunofluorescence Images for Prostate Cancer**

---

## Authors

Malay Singh<sup>1,2*</sup>, Kok Haur Ong<sup>1,3</sup>, Longjie Li<sup>1,3</sup>, David Matthew Young<sup>1,4,5</sup>, Laurent Gole<sup>1</sup>, Yuri Belotti<sup>6</sup>, Xinmi Huo<sup>1,3</sup>, Hao Han<sup>1,3</sup>, Kah Weng Lau<sup>7,8</sup>, Char Loo Tan<sup>7</sup>, Li Mei Gan<sup>7</sup>, Shoa Nian Choo<sup>7</sup>, Xiaohui Sui<sup>7,9</sup>, Chao Teng Law<sup>7</sup>, Jinmiao Chen<sup>6,10</sup>, Ramanuj DasGupta<sup>11</sup>, Hwee Kuan Lee<sup>2,12,13,14,15</sup>, Susan Swee Shan Hue<sup>7</sup>, Weimiao Yu<sup>1,3,16*</sup>, Soo Yong Tan<sup>7</sup>

<sup>*</sup> Corresponding authors

---

## Author affiliations

<sup>1</sup> Computational & Molecular Pathology Lab, Institute of Molecular and Cell Biology (IMCB), Agency for Science, Technology and Research (A*STAR), 61 Biopolis Drive, Proteos, Singapore 138673, Republic of Singapore

<sup>2</sup> Computer Vision and Pattern Discovery Group, Bioinformatics Institute (BII), Agency for Science, Technology and Research (A*STAR), 30 Biopolis Street, #07-01 Matrix, Singapore 138671, Republic of Singapore

<sup>3</sup> Intelligent Digital and Molecular Pathology Lab, Bioinformatics Institute (BII), Agency for Science, Technology and Research (A*STAR), 30 Biopolis Street, #07-01 Matrix, Singapore 138671, Republic of Singapore

<sup>4</sup> Department of Psychiatry and Behavioral Sciences, UCSF Weill Institute for Neurosciences, University of California, San Francisco, San Francisco, CA 94158

<sup>5</sup> Department of Pediatrics, Loma Linda University, Loma Linda, California, USA

<sup>6</sup> Bioinformatics Institute (BII), Agency for Science, Technology and Research (A*STAR), 30 Biopolis Street, #07-01 Matrix, Singapore 138671, Republic of Singapore

<sup>7</sup> Department of Pathology, National University Singapore, Singapore

<sup>8</sup> Institute of Molecular and Cell Biology (IMCB), Agency for Science, Technology and Research (A*STAR), 61 Biopolis Dr, Proteos, Singapore 138673. 

<sup>9</sup> Cancer Science Institute, A/P Polly Chen’s Lab, National University of Singapore, Singapore

<sup>10</sup> Immunology Translational Research Program, Department of Microbiology and Immunology, Yong Loo Lin School of Medicine, National University of Singapore (NUS), 5 Science Drive 2, Blk MD4, Level 3, Singapore 117545.

<sup>11</sup> Laboratory of Precision Medicine and Cancer Evolution, Genome Institute of Singapore (GIS), Agency for Science, Technology and Research (A*STAR), 60 Biopolis Street, Genome, #02-01, Singapore 138672, Republic of Singapore

<sup>12</sup> School of Computing, National University of Singapore, Singapore

<sup>13</sup> School of Biological Sciences, Nanyang Technological University, Singapore 639798, Singapore

<sup>14</sup> International Research Laboratory on Artificial Intelligence, Singapore

<sup>15</sup> Centre for Frontier AI Research, Agency for Science, Technology and Research (A*STAR), Singapore

<sup>16</sup> Institute for AI in Medicine, School of Artificial Intelligence, Nanjing University of Information Science and Technology (NUIST), Nanjing, Jiangsu Province, China

---

## Correspondence

### Dr. Weimiao Yu
Intelligent Digital and Molecular Pathology Lab  
Bioinformatics Institute (BII), A*STAR  
30 Biopolis Street, #07-01 Matrix  
Singapore 138671  
Email: `yu_weimiao@a-star.edu.sg`

### Dr. Malay Singh
Computer Vision and Pattern Discovery Group  
Bioinformatics Institute (BII), A*STAR  
30 Biopolis Street, #07-01 Matrix  
Singapore 138671  
Email: `malay_singh@a-star.edu.sg`

---

## Funding

This work was supported by:

- EPTL GAP funding: **“Multiplexed Immunofluorescence profiling for prostate cancer prognosis”**  
  Grant No. ACCL180198
- Agency for Science, Technology and Research (A*STAR), Biomedical Research Council
- Applied and Translational Research (ATR) Grant
- National University Hospital (NUH), Singapore
- HHP Industry Alignment Funding – Pre-Positioning Programme (IAF-PP)  
  Grant ID: H25J6a0011

---

## Author contributions

See the CRediT author contribution statement in the [published article](https://doi.org/10.1002/cam4.72514) for the individual author contributions.

---

## Code and data availability

The source code for the mIF image-processing pipeline, statistical analysis, and figure-generation scripts is publicly available on GitHub and archived in Zenodo.

- GitHub repository: [prostate-mif-spatial-profiling](https://github.com/malaysinghnus/prostate-mif-spatial-profiling)
- Original archived version (v1.0, 25 May 2026), cited in the publication: [10.5281/zenodo.20371828](https://doi.org/10.5281/zenodo.20371828)
- Release v1.0.0 (4 December 2026): [GitHub release](https://github.com/malaysinghnus/prostate-mif-spatial-profiling/tree/v1.0.0) | [10.5281/zenodo.24818846](https://doi.org/10.5281/zenodo.24818846)
- All versions (concept DOI): [10.5281/zenodo.20371827](https://doi.org/10.5281/zenodo.20371827)

For reproducibility of the published study, refer to the original archived version cited in the article. For subsequent releases, cite the version actually used. The concept DOI resolves to the latest archived version.

Due to institutional and ethical restrictions, raw images and associated numerical data are available for research use upon reasonable request to Dr. Weimiao Yu (yu_weimiao@a-star.edu.sg).

---

## License

The Zenodo record for v1.0.0 lists the [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/) licence. Refer to the applicable repository and archived-release licence terms before reuse. The published article and restricted patient data are subject to their own terms.

---

## Citation

If you use this repository, please cite the associated publication:

Malay Singh\*, Kok Haur Ong, Longjie Li, David Matthew Young, Laurent Gole, Yuri Belotti, Xinmi Huo, Hao Han, Kah Weng Lau, Char Loo Tan, Li Mei Gan, Shoa Nian Choo, Xiaohui Sui, Chao Teng Law, Jinmiao Chen, Ramanuj DasGupta, Hwee Kuan Lee, Susan Swee Shan Hue, Weimiao Yu\*, Soo Yong Tan. **Structure Based Immune Profiling Using Multiplex Immunofluorescence Images for Prostate Cancer.** *Cancer Medicine* 15, no. 12 (2026): e72514. [https://doi.org/10.1002/cam4.72514](https://doi.org/10.1002/cam4.72514).

### BibTeX

```bibtex
@article{singh2026prostate,
  author = {Singh, Malay and Ong, Kok Haur and Li, Longjie and Young, David Matthew and Gole, Laurent and Belotti, Yuri and Huo, Xinmi and Han, Hao and Lau, Kah Weng and Tan, Char Loo and Gan, Li Mei and Choo, Shoa Nian and Sui, Xiaohui and Law, Chao Teng and Chen, Jinmiao and DasGupta, Ramanuj and Lee, Hwee Kuan and Hue, Susan Swee Shan and Yu, Weimiao and Tan, Soo Yong},
  title = {Structure Based Immune Profiling Using Multiplex Immunofluorescence Images for Prostate Cancer},
  journal = {Cancer Medicine},
  year = {2026},
  volume = {15},
  number = {12},
  pages = {e72514},
  doi = {10.1002/cam4.72514},
  url = {https://doi.org/10.1002/cam4.72514}
}
```

### Software citation

In addition to citing the article, cite the Zenodo record corresponding to the software version used:

- v1.0 (publication-associated version): [10.5281/zenodo.20371828](https://doi.org/10.5281/zenodo.20371828)
- v1.0.0: [10.5281/zenodo.24818846](https://doi.org/10.5281/zenodo.24818846)
- All versions: [10.5281/zenodo.20371827](https://doi.org/10.5281/zenodo.20371827)

---

## Notes

- This repository accompanies the published article and may be updated as needed.
- This repository accompanies the published article and may be updated as needed.
- Some file paths, environment settings, or dependencies may require adjustment depending on the local system configuration.
- This repository includes analysis scripts used for manuscript figures and downstream statistical outputs.
