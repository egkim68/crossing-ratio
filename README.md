# crossing-ratio

Code for the paper "Do the Answer Patterns Cross? An Alternative Method for Comparing Group Means on Likert Items."

The crossing ratio shows how much a difference in mean Likert scores between two groups depends on the assumption of equal intervals between answer categories. It is infinite when the answer patterns of the two groups do not cross.

## Files

- `crossing_ratio.R`: the function `crossing_ratio(y, group)` for one item and two groups
- `sim2_crossing.R`: the simulation (2,160 conditions, plus summed scales)
- `analysis2_crossing.R`: rates by condition and hypothesis tests
- `audit2_survey.R`: analysis of the General Social Survey and the psychTools bfi and spi data
- `scale_example.R`: crossing ratios for the five Big Five scale scores in the bfi data
- `sampdist.R`: sampling distribution of the estimated crossing ratio (Table A2), from the simulation output
- `PROTOCOL.md`: study protocol and hypotheses. The protocol and the hypothesis results (`hypotheses2.csv`) number the hypotheses H7 to H13, following the six hypotheses of an earlier pilot run. The paper numbers the same hypotheses H1 to H7 in the same order (H13a and H13b are H7a and H7b).
- `results/`: the results reported in the paper: rates for every condition (single items and summed scales), hypothesis results (`hypotheses2.csv`), reading-rule outcomes, threshold sensitivity, survey results, scale-score results, and the sampling distribution. Rerunning the scripts writes the same files to a folder `out2/`, which they create.

## Use

Copy a script into the R console. Output folders are created automatically.

```r
source("crossing_ratio.R")
y <- c(rep(3, 2), rep(4, 8), 1, rep(2, 5), 3, rep(5, 13))
group <- c(rep("men", 10), rep("women", 20))
crossing_ratio(y, group, seed = 1)
```

If a category inside the answer range may have no responses (for example, a summed scale), give the full set of possible answers, as in `crossing_ratio(y, group, categories = 5:30)`.

The function returns the crossing ratio, an approximate one-sided 95% bootstrap lower bound, and a provisional reading:

- lower bound of at least 2: the direction holds for interval ratios below 2
- lower bound and crossing ratio both below 2 with at least 300 respondents per group: potentially sensitive to unequal intervals
- otherwise: undecided

Required packages: `ordinal`, `psychTools`, and `gssr` (for the General Social Survey data).

## License

MIT
