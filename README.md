# Iterative Interference Exclusion (IIE) Precursor Filtering Scripts

Scripts supporting the manuscript **"An Iterative Interference Exclusion Analysis Method Enables High-Coverage Lipidomics Analysis in One Injection"**.

## Overview

This workflow processes `.mzML` data-dependent acquisition (DDA) files to:
1. Extract MS1 peaks, align precursor $m/z$ values within a given ppm tolerance, and count MS2 events along with retention times (`step1_extract_precursors.py`).
2. Compare extracted precursor $m/z$ values against a lipid reference table (`ObsMz` column, derived from LipidMaps) within a specified ppm tolerance to flag non-lipid interferences (`step2_filter_interferences.py`).
3. Summarize non-library precursor ions by MS2 frequency and retention times to assist in building precursor exclusion lists (`step3_summarize_results.py`).

## Environment Setup

Tested with **Python 3.13.5**. Install dependencies via:

```bash
pip install -r requirements.txt