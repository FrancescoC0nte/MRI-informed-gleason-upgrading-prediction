# Analysis of Mp-MRI to anticipate Gleason Upgrading in Active Surveillance for Prostate Cancer

Project for the Applied Statistics course in collaboration with Fondazione IRCCS Istituto Nazionale dei Tumori di Milano — Politecnico di Milano, A.Y. 2025-2026

## What this is about

Prostate cancer (PCa) is one of the most widespread malignancies in men. When diagnosed as **low-risk PCa**, patients can enter an **Active Surveillance (AS)** protocol—consisting of periodic clinical exams, biopsies, and multiparametric MRI (Mp-MRI) scans—to monitor disease progression and delay invasive treatments. However, because PCa is highly heterogeneous and multifocal, small aggressive tumor areas can be missed by standard biopsy cores, leading to an underestimation of disease severity.

The goal of this project is to predict tumor progression (Gleason upgrading) using data collected during the first two years of AS. Specifically, we integrated **17 clinical and anagraphic variables** with **160 radiomic features** per scan (extracted via a pre-trained neural network across over 500,000 3D MRI slices covering T1WI, T2WI, and ADC sequences). Beyond pure prediction, our objective was to assess whether quantitative MRI features—capturing microstructural details invisible to the human eye—add real diagnostic value over standard clinical records alone.

Since no full written report was produced for this project, this README serves as a detailed technical overview complementing the initial presentation ([`Introductory_Presentation.pdf`](Introductory_Presentation.pdf)) and the conference poster ([`Project_Final_Poster.png`](Project_Final_Poster.png)). Note that clinical and radiomic datasets are not included in this repository due to data privacy constraints on medical records.

## Repository structure

```
.
├── Code/
│   ├── 1-Project_data_cleaning.R        # Merges clinical records, parses dates/lesion vectors, computes AS duration & pos_ratio
│   ├── 2.0-Project_PCA.R                # Removes zero-variance columns and performs SVD-based PCA across all 6 MRI datasets
│   ├── 2.1-Varimax.R                    # Applies Varimax rotation on PCA loadings (90% variance threshold) for clinical interpretability
│   ├── 3-Project_Analysis_of_PCA.R      # Variance contribution analysis and component selection across sequences/timepoints
│   ├── FInal_merged_models.R            # Defines the 3-class 'aggressiveness' target, runs 50 random splits, and evaluates SVM+RF ensembles
│   └── Utility/
│       ├── Random_forest_function.R     # Standard and Cost-Sensitive Random Forest implementations
│       └── SVM_function.R               # Linear-kernel SVM with inverse-frequency class weights
├── Introductory_Presentation.pdf        # Preliminary exploratory analysis and clinical framing
├── Project_Final_Poster.png             # Final methodology, results, and clinical discussion
└── README.md
```

## Methodology & Technical Challenges

### 1. High Dimensionality ($p \\gg n$) vs. Clinical Interpretability
The dataset includes only **154 patients** (varying between 107 and 147 complete observations per sequence/timepoint) against **160 radiomic features** per MRI sequence plus clinical variables. 
- **Numerical stability:** Standard covariance matrix inversion fails when $p > n$. We relied on Singular Value Decomposition (`prcomp()`) to extract components explaining 90% of total variance (reducing each sequence to 7–12 components).
- **Varimax rotation:** Standard PCA orders components by decreasing variance while enforcing orthogonality, which spreads feature weights across multiple axes and destroys clinical meaning. To preserve interpretability—essential in medical applications—we applied **Varimax rotation** to the selected PCA loadings. By relaxing the variance-ordering constraint and maximizing the variance of the squared loadings, Varimax pushes loadings toward extreme values (near $\\pm 1$ or $0$). This isolates distinct radiomic families (e.g., morphological vs. textural features) into clean, interpretable latent factors while maintaining orthogonality.

### 2. Target Engineering: The Novel `aggressiveness` Variable
Exploratory analysis revealed a statistically significant difference in mean AS duration between upgraded and non-upgraded patients (t-test $p = 0.00434$ after Box-Cox log transformation), with 75% of upgraded patients dropping out before 2.78 years (~1015 days). 

To incorporate tumor growth velocity rather than relying on a simple binary outcome, we engineered a 3-class target variable called **`aggressiveness`**:
- `0`: No upgrading (`upgrading == 0`).
- `1`: Slow-growing tumor (`upgrading == 1` and `duration >= 1003.5` days).
- `2`: Rapid-growth tumor (`upgrading == 1` and `duration < 1003.5` days).

To define the cutoff in a statistically sound way, we fit a pruned classification tree (`upgrading ~ duration`). While the primary split occurred at `1798` days, we selected the secondary split at **`1003.5` days** to adopt a more restrictive definition of rapid tumor progression—a threshold that independently matched our preliminary heuristic estimate based on the 75th percentile of AS duration.

### 3. Class Imbalance, Cost-Sensitivity & Ensemble Modeling
Because the dataset is unbalanced across classes and the task is inherently noisy, we combined two complementary classifiers via a **custom hard-voting ensemble**:
- **Support Vector Machine (SVM):** Linear kernel with tuned cost parameter and class weights set to the reciprocal of empirical class frequencies.
- **Cost-Sensitive Random Forest:** Modified bootstrapping scheme penalizing misclassification errors asymmetrically (`high_cost = 2.5`, `medium_cost = 1.5`, `low_cost = 1.0`).

In oncology screening, **sensitivity outweighs raw accuracy**: misclassifying an aggressive tumor as low-risk (false negative) delays life-saving intervention, whereas flagging a non-aggressive case (false positive) simply triggers closer monitoring. Optimizing the ensemble with Cost-Sensitive RF boosted sensitivity by **+10 percentage points** over the standard formulation.

## Key results

Averaged over 50 random splits (70% train / 30% validation) on second-year ADC sequences (`tempo2_ADC`):

| Model Configuration | Overall Accuracy | Sensitivity (Upgrading / Aggressive) |
| :--- | :---: | :---: |
| **Standard RF + Linear SVM Ensemble** | **66%** | 61% |
| **Cost-Sensitive RF + Linear SVM Ensemble** | 59% | **71%** |

- **Feature Importance:** Across both RF and SVM, clinical biomarkers remained the strongest predictors. However, the second most influential predictor was a Varimax radiomic component (`X6`) tied to **prostate morphology**, indicating that more compact prostates are associated with a lower risk of aggressive upgrading.
- Given the real-world clinical setting and small sample size, achieving **66% accuracy** (standard) and **71% sensitivity** (cost-sensitive) represents a solid baseline for multi-class progression risk.

## Clinical Discussion & Limitations

* **Limited added value of whole-gland radiomics:** Integrating Mp-MRI radiomic features did not substantially outperform standard clinical markers in overall accuracy. This aligns with PCa biology: tumors are frequently multifocal with small-volume lesions, making whole-gland MRI signal extraction noisy.
* **Sample size constraints:** The modest sample size ($n \\le 147$ per sequence) limits the generalization power of high-dimensional models; larger patient groups are needed to fully unlock the predictive signal of radiomic features.
* **Impact of velocity-based framing:** Introducing the `aggressiveness` target and pairing it with cost-sensitive ensemble learning proved to be the most effective strategy for maximizing sensitivity and catching fast-progressing patients early.

