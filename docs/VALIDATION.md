# Validating the node on your data

What the repository can reproduce without Compound Discoverer, and the checks we recommend for any new dataset.

## 1. Software tests (no CD needed)
`Rscript tests/run_tests.R` builds synthetic Compound Discoverer tables from exact masses and checks the node end-to-end:

| Standard | Formula | M (Da) | +1 ME | +2 ME | +1 NAC | +2 NAC |
|---|---|---|---|---|---|---|
| Deoxynivalenol (DON) | C15H20O6 | 296.1260 | 374.1399 | – | 415.1665 | – |
| HEMA | C6H10O3 | 130.0630 | 208.0769 | – | 249.1035 | – |
| TEGDMA | C14H22O6 | 286.1416 | 364.1556 | 442.1695 | 405.1821 | 524.2226 |
| UDMA | C23H38N2O8 | 470.2628 | 548.2768 | 626.2907 | 589.3033 | 708.3438 |
| BisGMA | C29H36O8 | 512.2410 | 590.2550 | 668.2689 | 631.2815 | 750.3220 |

ME = 2-mercaptoethanol (C2H6OS, +78.0139), NAC = N-acetylcysteamine (C4H9NOS, +119.0405). HEMA is mono-functional; the other methacrylates have two reactive groups (1x and 2x adducts). The tests include negative controls: the wrong reagent shift and a mismatched control must give zero products and zero pairs.

## 2. Negative controls on real data
Run the same workflow again with
- **a different reagent mass** (for example the NAC shift on a mercaptoethanol experiment), and
- **a control from a different sample or matrix**,

and report the number of flagged products and pairs. A sound setup returns (almost) none.

## 3. False-pair estimate (target-decoy)
Enable **Estimate False Pairs**. The search is repeated with decoy shifts (real shift ±5…±10 Da, integer offsets that keep the mass-defect distribution but match no real reaction, and stay clear of isotope spacings). `false_pair_estimate.csv` and the node log report, per reaction, the real product count, the mean and maximum decoy count, and `est_false_fraction = mean decoys / real products` (capped at 1).

Limits: it estimates chance matches in mass, given your feature density and tolerance. It is not a statistical FDR and does not cover chemically plausible but wrong assignments (isobaric products, in-source adducts, side reactions). Report it together with the tolerance (Da or ppm) used.

## 4. Experimental validation still needed
Derivatize authentic standards (for the methacrylate example: HEMA, TEGDMA, UDMA, BisGMA, and DON) in a simple matrix and in a complex one, and confirm the flagged products against the expected masses above and by MS/MS.
