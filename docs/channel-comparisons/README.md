# When do nearly identical channel models behave differently?

Two versions of `na3n.mod` share **99.93% source similarity**. Their only differing line sets a voltage offset to either 8 or 0 mV. At the same −30 mV test voltage, the 8 mV version produced a **63% smaller** peak inward sodium current following a −80 mV hold and a **79% larger** peak after an 8 ms conditioning pulse. These results come from compiling both published mechanisms and applying the same voltage commands. [Compare the two files in ICG Explorer](https://icg-explorer.org/compare?left=32992_na3n-ID-1&right=55035_na3n-ID-1) · [8 mV source](https://github.com/ModelDBRepository/32992/blob/307c1b6764081e64215f72f4095e11598ab51ec5/na3n.mod#L14) · [0 mV source](https://github.com/ModelDBRepository/55035/blob/fb574438999c8a05157716dcdf876131921dc7f0/na3n.mod#L14)

## From a source match to a functional difference

We compared distinct ModelDB accessions whose graph representatives matched Omnimodel reports exactly. Within an ion class we required matching gate exponents, gate condition and tabulated voltages. Pairs were flagged when a steady-state gate probability differed by at least 0.20 at three consecutive voltage samples. [Catalogue counts, exclusions and independent-accession selections](catalogue.json) · [Method and pair-level reproduction](compare_curves.py)

| Graph similarity | Comparable pairs | Flagged pairs | Flagged after each accession is used once |
|---|---:|---:|---:|
| At least 95% | 1,053 of 6,879 graph edges | 596 | 10 of 54 |
| 80% to below 90% | 954 | 570 | 20 of 45 |

Families with many related files contribute repeatedly to the full counts. The last column takes the highest-similarity pairs first. Both columns describe selected comparisons. Estimating prevalence across the catalogue would require a sampling design that accounts for family structure and missing curves.

The sodium pair had the highest source similarity among the flagged pairs. At −46 mV the stored inactivation gate probabilities were **0.73106 and 0.268942**. The two source equations reproduced all 112 stored values within 0.00000167. Applying the same 8 mV offset to both models instead produced a maximum error of 0.46212. [Equation inputs and discrepancies](source-defaults.json) · [32992 tabulation](../../public/data/omnimodel-reports/na/32992-na3n-mod.json) · [55035 tabulation](../../public/data/omnimodel-reports/na/55035-na3n-mod.json)

## Which gate changes the peak?

The offset changes both activation and fast inactivation. In a single compartment at 37 °C we held the membrane at −80 mV for 20 ms, then stepped to −30 mV. With the original defaults, the peak inward current was 0.08444 mA/cm² in the 8 mV model and 0.22860 mA/cm² in the zero-shift model. Assigning the two mechanisms the same offset gave identical currents. We then changed activation and inactivation separately in a copy of the first mechanism. Shifting activation alone reduced the peak by 71.9%. Shifting inactivation alone raised it by 26.4%. In the activation-shifted channel, adding the inactivation shift raised the peak from 0.06423 to 0.08444 mA/cm². [All original and modified clamp conditions, gate edits, and protocol hashes](voltage-clamp.json)

| Activation shift | Inactivation shift | Peak inward current (mA/cm²) |
|---:|---:|---:|
| 0 mV | 0 mV | 0.22860 |
| 0 mV | 8 mV | 0.28898 |
| 8 mV | 0 mV | 0.06423 |
| 8 mV | 8 mV | 0.08444 |

A finite prepulse tested whether the channel ordering could reverse. Both original mechanisms began at −80 mV, spent a specified time at −40 mV and were tested at −30 mV. After **4 ms**, the 8 mV mechanism still had a 3.56% smaller peak. After **8 ms**, it retained 0.05420 mA/cm² versus 0.03028 mA/cm² for the zero-shift model. Both currents fell during conditioning, but the zero-shift current fell faster. A 4 ms sham at −80 mV left the peaks unchanged. Closed-form gate solutions agreed with every prepulse peak within 0.00077%. The outcome concerns these two model defaults under voltage clamp. Other mechanisms and experimental recordings require their own comparisons.

![Effects of shifting activation and inactivation separately, and the change in peak ordering with prepulse duration](sodium-prepulse.png)

## What do two flanking voltages tell us about the midpoint?

For a sigmoid whose log odds are linear in voltage, the midpoint probability is at least 0.5 exactly when the two flanking probabilities sum to at least one. We tested this classification rule on stored inactivation curves from sodium, potassium and calcium reports at 37 °C. For each of −68, −60 and −52 mV, the reader saw only readings 4 mV either side. Each observed value could differ from the stored value by up to 0.04, with an honest interval around the observation. The rule used a conclusive single reading under monotonicity first, then the sums of the two lower bounds and of the two upper bounds, abstaining if those sums straddled one. Calcium used its explicitly tagged `h_5e-05_37` curves. [Selected reports, reading order and per-panel evidence](voltage-interpolation.json)

There were **1,889 model–voltage combinations across 364 distinct ModelDB accessions**. A check of all admissible measurement errors gave **1,520 combinations with a correct answer under every allowed error**, and 369 where the rule could abstain. No allowed error produced a wrong midpoint decision on these tabulations. By comparison, monotonicity alone guaranteed an answer on 1,158 combinations and direct target measurement on 1,532. Across eight sampled errors per combination, the midpoint rule answered 14,001 of 15,112 correctly. Measurements, repeated voltages and models from the same accessions are correlated. The exhaustive result applies to the selected curves and imposed error bounds. [Recompute the midpoint check from the local Omnimodel files](check_interpolation.py)

## Reproduction

Run these commands from the repository root. The first requires Python and NumPy, the second uses the Python standard library, and the last uses NEURON 9.0.2 and a C++ toolchain. The catalogue command emits every eligible pair and its three-voltage comparison. The clamp command verifies both published source hashes, compiles each mechanism in isolation and checks all 76 saved peaks and peak times. Use `--sources DIRECTORY` to supply local `32992/na3n.mod` and `55035/na3n.mod` files.

```sh
python docs/channel-comparisons/compare_curves.py > /tmp/icg-curve-pairs.json
python docs/channel-comparisons/check_interpolation.py
uv run --no-project --python 3.12 --with neuron==9.0.2 -- python docs/channel-comparisons/replay_clamps.py
```
