# cholera-vaccine-serosurvey
 

This repository contains the code presented in the manuscript "Expanding cholera serosurveillance to vaccinated populations."

## A note on the scale of the `RAU` column

**The relative antibody units used here are expressed as an equivalent *prepared*
dilution of the standard, not as an equivalent dilution in the well. They are
ten-fold smaller than the in-well equivalent.**

The standard curve is fitted on the dilution parsed from the well label
(`get_dilution` in `code/R/utils.R`), and those labels record the dilution at
which the standard was prepared, so the series runs 1:10 to 1:163,840. The
standard is diluted a further ten-fold at the beads, so its most concentrated
point is 1:100 in the well.

This is internally consistent — samples and standards carry the same convention —
so every within-study result here is unaffected and no published finding depends
on the distinction.

**It matters if you are comparing these RAU with another laboratory's.** A
laboratory that labels its standard series by final in-well dilution, for example
a series recorded as 1:100 to 1:1,638,400, produces RAU **ten times larger than
these for the same material**. Divide those by ten before comparing, or before
passing features from such a laboratory to a classifier trained on these.

Note also that `RAU` is truncated to `[100, 100000]` by `min_dil` and `max_dil`
in `code/R/utils.R`, with `RAUcens` flagging values at those bounds. These are
reliable-range truncations for the analysis, not endpoints of the dilution series
(which runs 10 to 163,840), and should not be read as limits of the assay.

This pipeline is shared with
[`HopkinsIDD/vc-sero-multiplex`](https://github.com/HopkinsIDD/vc-sero-multiplex),
where the same note applies.
