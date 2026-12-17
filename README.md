# HPLC Peak Approximation and Calibration-Based Assay Evaluation Against Target Amount (B)

**Course:** INF112 / MBG624 – Python (Fall 2026)  
**Institution:** Gebze Technical University – Department of Bioengineering  
**Course Coordinator:** Assoc. Prof. Dr. Pınar Pir  
**Group:** Group 12  

## Project Overview & Objectives

High-Performance Liquid Chromatography (HPLC) is a widely used analytical technique for quantifying active pharmaceutical ingredients. In practice, raw chromatographic detector signals contain baseline offsets and random noise, making direct peak integration inaccurate without mathematical modeling.

This project implements a reproducible Python computational pipeline to:
1. Read, clean, and organize multi-sample HPLC chromatogram data (`data.csv`).
2. Approximate each sample's chromatographic peak using a baseline-adjusted Gaussian model via nonlinear least-squares regression.
3. Quantify peak area both analytically and numerically, cross-validating the two methods.
4. Estimate active ingredient concentration and amount through a linear calibration equation.
5. Evaluate each sample against a target specification (`B ± tolerance`) and classify batches as `PASS`, `LOW`, or `HIGH` (`OUT OF RANGE`).

## Mathematical Formulation & Algorithm

### 1. Baseline-Adjusted Gaussian Peak Model
Each sample's detector response `y(t)` over retention time `t` (min) is approximated using a 4-parameter Gaussian function:


y(t) = y₀ + A · exp( -(t - t_R)² / (2σ²) )


where:
- **y₀**: baseline offset,
- **A**: peak amplitude (height above baseline),
- **t_R (μ)**: peak retention center (min),
- **σ**: peak standard deviation / width parameter (min).

Model parameters are estimated per sample via bounded nonlinear least-squares optimization (`scipy.optimize.curve_fit`) with data-driven initial guesses (`p0`) and physical lower/upper bounds (`A ≥ 0`, `t_min ≤ t_R ≤ t_max`, `σ > 0`). Goodness of fit is evaluated using the coefficient of determination (`R²`):


R² = 1 - [ Σ (yᵢ - ŷᵢ)² / Σ (yᵢ - ȳ)² ]


### 2. Peak Area Integration
After subtracting the fitted baseline `y₀`, the peak area is computed analytically and verified numerically over the observed retention window `[t_min, t_max]` using `scipy.integrate.quad`:


Area_analytical = A · σ · √(2π)
Area_quad       = ∫[t_min to t_max] A · exp( -(t - t_R)² / (2σ²) ) dt


### 3. Calibration-Based Quantification & Target Evaluation
Using the linear calibration parameters (`m = 1.25`, `b = 0.10`) and unit sample volume (`V_sample = 1`):


C      = (Area - b) / m
Amount = C · V_sample


Each sample is then compared against the target specification `B = 15.00` with an acceptance tolerance of `± 1.50` (acceptance interval `[13.50, 16.50]`):


Recovery (%) = (Amount / B) × 100
% Diff       = ((Amount - B) / B) × 100


- **PASS:** `13.50 ≤ Amount ≤ 16.50`
- **LOW (OUT OF RANGE):** `Amount < 13.50`
- **HIGH (OUT OF RANGE):** `Amount > 16.50`

## Dataset Description & Source

- **File:** `data.csv`
- **Source & Nature:** Synthetic HPLC test chromatogram dataset generated specifically for algorithm development and verification (due to restricted access to raw laboratory HPLC instrument files).
- **Structure:** 180 total observations across 3 independent batches (`Sample_01`, `Sample_02`, `Sample_03`), with 60 evenly spaced retention-time points per sample over `1.0` to `5.0` minutes (`sample_id`, `time_min`, `signal`). Each chromatogram simulates a single Gaussian peak with baseline offset and additive detector noise (clipped at zero).
- **Configuration Constants:** Calibration slope `m = 1.25`, intercept `b = 0.10`, target concentration `B = 15.0`, acceptance range `[13.5, 16.5]`.

## Dependencies & Course Relevance

All Python libraries used in this project are either explicitly covered in the INF112 course materials or directly related to core scientific computing concepts taught in the course:

- **`numpy`**: Numerical arrays, vectorized Gaussian evaluation, and mathematical constants.
- **`pandas`**: Loading, cleaning (`dropna`), sorting, and exporting tabular chromatogram and summary data (`data.csv`, `per_sample_results.csv`).
- **`matplotlib` (`matplotlib.pyplot`)**: Generating multi-panel chromatogram plots, shaded area visualizations, and summary annotations (`output_plots.JPG`).
- **`scipy` (`scipy.optimize.curve_fit`, `scipy.integrate.quad`)**: `curve_fit` is used as a bounded nonlinear least-squares extension closely related to `scipy.optimize.leastsq` (covered in course materials) to enforce physically meaningful peak parameters; `quad` provides numerical quadrature to independently verify the analytical Gaussian area formula.

Install dependencies via:


`pip install numpy pandas matplotlib scipy`


*(or `pip install -r requirements.txt` if using the requirements file).*

## Repository Structure


HPLC-Gaussian-Analysis/
├── HPLC_Gaussian_Analysis.py # Main Python analysis script (Gaussian fitting, integration, plotting)
├── data.csv                  # Input synthetic HPLC chromatogram dataset (3 samples, 180 rows)
├── output_plots.JPG          # Generated multi-sample Gaussian fitting & inference figure
├── per_sample_results.csv    # Exported numerical summary table generated by the script
├── requirements.txt          # Python package dependencies
└── README.md                 # Project documentation


## How to Run

1. Clone or download the repository:
   git clone https://github.com/dilwyu/HPLC-Gaussian-Analysis.git
   cd HPLC-Gaussian-Analysis
   
2. Install the required packages:
   pip install numpy pandas matplotlib scipy
   
3. Ensure `data.csv` is in the same directory as the script, then run:
   python HPLC_Gaussian_Analysis.py
   
4. The script prints the per-sample analysis table to the console, saves numerical results to `per_sample_results.csv`, and displays the fitted chromatogram plots.

## Results Summary

| Sample ID | Amplitude (A) | Retention Time (t_R, min) | Width (σ, min) | R² | Peak Area (Analytical = `quad`) | Estimated Amount | Recovery (%) | % Diff | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Sample_01** | 30.1475 | 2.8014 | 0.2493 | 0.9986 | 18.8414 | 14.9932 | 99.95% | -0.05% | **PASS** |
| **Sample_02** | 23.1668 | 2.8212 | 0.2367 | 0.9979 | 13.7478 | 10.9182 | 72.79% | -27.21% | **LOW (OUT OF RANGE)** |
| **Sample_03** | 35.8112 | 2.7798 | 0.2605 | 0.9982 | 23.3859 | 18.6288 | 124.19% | +24.19% | **HIGH (OUT OF RANGE)** |



## Group 12 Members

- Dilay Uzun
- Efe Uygun
- Zeynep Esna Türedi
- Aybike Azra Yaşar
- Bilal Fatih Yavuz
