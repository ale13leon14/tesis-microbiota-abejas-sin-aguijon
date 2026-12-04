# 5 · Evolution (host-genus level)

| Script | Does |
|---|---|
| `01_phylosymbiosis_and_signal.R` | Partial Mantel (Sørensen of host-genus mean profiles vs nodal host distance vs Haversine distance between host-genus centroids); Blomberg's K and Pagel's λ of the core genera (9999 randomizations); ancestral-state maps |
| `02_gains_losses.R` | Presence per host genus (≥ 50 % of samples > 0.1 %) and maximum-parsimony gains/losses (MPR; ties = absent) |

Every result is saved for two host-genus sets: `all` (20) and `min_n2` (without Oxytrigona, n = 1; the primary set).
*Lepidotrigona* and *Austroplebeia* have no usable coordinates (D3), so they are not in the geographic Mantel tests.
