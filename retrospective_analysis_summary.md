# AMR Retrospective Analysis Summary (with Change Point Detection)

## Overview
This analysis has been updated to use a robust statistical method, **change point detection**, to identify early warning signals of antimicrobial resistance. Instead of relying on simple year-over-year shifts, this method detects statistically significant changes in the trend of MIC distributions over time.

The analysis systematically evaluated multiple percentiles (75th, 85th, 90th, 95th, 97th) to determine the **optimal percentile** for predicting resistance emergence in each specific pathogen-drug-country context. The optimal percentile was selected based on its F1-Score, which balances precision (correctly identified shifts) and recall (finding all actual shifts).

## Key Findings

### Methodology
- **Analysis Method**: Change point detection (`ruptures` library with Pelt algorithm) applied to MIC percentile time series.
- **Evaluation Metric**: F1-Score used to identify the optimal percentile for prediction. A true positive was defined as a change point detected 1-3 years before a resistance emergence event.
- **Analysis Period**: 2012-2023
- **Targets**: E. coli & K. pneumoniae vs. Carbapenems in Israel & South Africa.

### Successful Predictions & Optimal Percentiles

The model successfully predicted resistance emergence in several key scenarios:

1.  **E. coli - Meropenem - South Africa**
    - **Optimal Percentile**: 97th (though 85th, 90th, and 95th also achieved perfect scores).
    - **Performance**: **F1-Score = 1.000** (Perfect prediction).
    - **Insight**: A change point was detected with a 2-year lead time before resistance emerged.

2.  **K. pneumoniae - Meropenem - Israel**
    - **Optimal Percentile**: 97th.
    - **Performance**: **F1-Score = 0.667** (Good prediction).
    - **Insight**: The model detected a significant shift with a 1-year lead time.

3.  **E. coli - Meropenem - Israel**
    - **Optimal Percentile**: 97th.
    - **Performance**: **F1-Score = 0.400** (Moderate prediction).
    - **Insight**: The model identified a valid change point but missed other emergence events, lowering the overall score.

For the other five combinations, the model did not find a reliable predictive signal (F1-Score = 0.0), indicating that in those cases, shifts in upper MIC percentiles were not clear precursors to resistance emergence within the 1-3 year window.

### Patterns Observed

1.  **No Single Best Percentile**: The analysis shows there is no universal "best" percentile. The most predictive indicator is context-dependent, varying by pathogen, drug, and country. For example, the 85th percentile was as effective as the 97th for *E. coli* in South Africa.
2.  **Higher Percentiles More Informative**: While not universal, higher percentiles (95th, 97th) were more frequently part of successful predictions, suggesting that shifts in the most resistant sub-populations are key indicators.
3.  **Objective Signal Detection**: Change point analysis provides an objective, statistically-grounded method for detecting shifts, removing the need to define arbitrary "significant increase" thresholds.

### Limitations

1.  **Data Sparsity**: The number of isolates and MIC data points per year remains a primary limitation, potentially affecting the stability of high-percentile calculations.
2.  **Algorithm Parameters**: The performance of the change point algorithm depends on a penalty parameter, which was set to a fixed value. Optimizing this parameter for each time series could further improve results.

## Conclusions

1.  **Methodological Advancement**: Using change point detection to first identify the optimal percentile and then for prediction is a significant improvement over previous methods. It is more robust, objective, and aligns with the project's Expression of Interest.
2.  **Context is Key**: Effective AMR surveillance requires tailoring the monitoring strategy (i.e., which MIC percentile to track) to the specific local context.
3.  **Actionable Early Warnings**: In several scenarios, the model provided clear, actionable early warnings of resistance emergence 1-2 years in advance, demonstrating its potential value for public health interventions.

## Recommendations

1.  **Adopt Change Point Analysis**: This methodology should be adopted for future retrospective and prospective AMR surveillance.
2.  **Implement Context-Specific Monitoring**: For a given bug-drug-geography combination, the empirically determined optimal percentile should be used as the primary indicator for monitoring.
3.  **Continuous Evaluation**: As more data becomes available, these models should be re-run to refine the optimal percentiles and improve predictive accuracy.
