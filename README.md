# CLINICAL_SIGNFICANCE

A Streamlit application for clinical-significance calculations and daily PubMed monitoring.

## Features

- **Clinical Trial Effect Size Analyzer**: calculates t-value, p-value, Cohen's d, percent change from baseline, and projected effect size from group summary statistics.
- **Daily PubMed Supplement Clinical Study Monitor**: checks PubMed for clinical studies published on a selected date about dietary ingredients or supplement formulations, then filters out likely drug/pharmaceutical publications.

## Run locally

```bash
pip install -r requirements.txt
streamlit run app.py
```

## PubMed supplement monitor workflow

1. Open the **PubMed supplement monitor** tab.
2. Keep the publication date as today, or choose another date to audit.
3. Enter dietary ingredients or formulations to watch, such as `curcumin`, `omega-3`, `probiotic`, or a proprietary formulation name.
4. Adjust supplement inclusion keywords and drug exclusion keywords if needed.
5. Click **Check PubMed for same-day supplement studies**.
6. Review the screened results in the app or download them as Excel.

The PubMed monitor uses NCBI E-utilities, searches by PubMed publication date, and applies a transparent local text screen requiring supplement terminology and clinical-study indicators while excluding configured drug/pharmaceutical terms.
