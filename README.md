# Depressive symptoms in levothyroxine-treated adults with normal TSH (NHANES 2007–2012)

**Status: preliminary analysis.** Not peer reviewed. See *Limitations* before citing.

Author: Alae-Eddine Abbassi, clinical research associate and epidemiologist (DU Méthodes Statistiques en Santé, ISPED Bordeaux)

## Question

Many patients treated for hypothyroidism report persistent symptoms (fatigue, low mood, poor concentration) even when their TSH is within the reference range. This analysis asks whether, in a US population sample, adults on levothyroxine (LT4) with a normal TSH report more depressive symptoms on the PHQ-9 than untreated adults with a normal TSH, overall and item by item.

## Data

Public data from the US National Health and Nutrition Examination Survey (NHANES), cycles 2007–2008 (E), 2009–2010 (F) and 2011–2012 (G). These are the only recent cycles with a thyroid profile (TSH, free and total T4/T3, antibodies).

The data are not redistributed here. Download these files from the CDC into a `data/` folder:

| Component | 2007–2008 | 2009–2010 | 2011–2012 |
|---|---|---|---|
| Demographics | DEMO_E | DEMO_F | DEMO_G |
| Thyroid profile | THYROD_E | THYROD_F | THYROD_G |
| Prescription medications | RXQ_RX_E | RXQ_RX_F | RXQ_RX_G |
| Depression screener (PHQ-9) | DPQ_E | DPQ_F | DPQ_G |
| Medical conditions | MCQ_E | MCQ_F | MCQ_G |

URL pattern: `https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/<start year>/DataFiles/<FILE>.xpt`
(for example `https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/THYROD_G.xpt`).

## Methods

- **Exposure.** LT4 use = levothyroxine reported in the prescription medication file (use in the past 30 days). Participants taking other thyroid hormones without LT4 (liothyronine, desiccated thyroid) were excluded.
- **Groups.** Adults aged 20 or older with TSH between 0.34 and 5.6 mIU/L (NHANES laboratory reference range): LT4-treated vs untreated controls.
- **Outcomes.** PHQ-9 total score, probable depression (PHQ-9 ≥ 10), and each of the 9 items dichotomised at "several days" and at "more than half the days".
- **Weights.** MEC weights for 2007–2008 (thyroid profile measured on the full examined sample), subsample weights (WTSA2YR) for 2009–2012, each divided by 3 to combine cycles.
- **Models.** Weighted logistic and linear regression adjusted for age, age², sex and cycle, with cluster-robust standard errors by stratum × PSU. Item-level p-values corrected with Benjamini–Hochberg FDR (18 tests).
- **Sensitivity analysis.** Controls who self-report a thyroid problem (MCQ160M) excluded.

## Main results

- 559 adults on LT4 (6.7 % weighted); 422 of them (77.2 %) have a TSH within 0.34–5.6. 95 % of LT4 users self-report a thyroid problem.
- Probable depression (PHQ-9 ≥ 10): 8.3 % in LT4-treated adults with normal TSH vs 7.7 % in controls; adjusted OR 1.00 (95 % CI 0.61–1.64). Sensitivity analysis: OR 1.09 (0.67–1.76).
- Item level: no item differs after FDR correction. Fatigue/low energy (several days): 52.6 % vs 49.1 %, OR 1.19 (0.85–1.67).

Full tables are in `results/`.

## Limitations

- Cross-sectional design; no information on dose, duration of treatment or cause of hypothyroidism.
- Cluster-robust SEs approximate, but do not fully reproduce, the NHANES complex survey design (Taylor linearisation with strata and PSUs, e.g. R `survey` package).
- Antidepressant use is not yet adjusted for. LT4 users are more often on antidepressants (Peterson, McAninch & Bianco, *J Clin Endocrinol Metab* 2016, [doi:10.1210/jc.2016-2660](https://doi.org/10.1210/jc.2016-2660)), which may mask a difference in PHQ-9 scores.
- The PHQ-9 is a depression screener; it does not measure the fatigue, cognitive complaints or quality of life reported by patients in detail.
- With about 385 LT4-treated participants, only fairly large effects can be detected.

## Reproduce

```bash
pip install -r requirements.txt
python analysis.py
```

## Licence

Code: MIT. NHANES data are public domain (US CDC / NCHS).
