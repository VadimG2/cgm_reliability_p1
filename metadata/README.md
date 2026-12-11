# metadata — where the data come from

| Item | Value |
|---|---|
| Dataset | CGMacros: a scientific dataset for personalized nutrition and diet monitoring, v1.0.0 |
| Publisher | PhysioNet, https://physionet.org/content/cgmacros/1.0.0/ |
| Dataset citation | Gutierrez-Osuna R, Kerr D, Mortazavi B, Das A (2025). CGMacros (v1.0.0). PhysioNet. https://doi.org/10.13026/3z8q-x658 |
| Paper | Das A, Kerr D, Glantz N, Bevier W, Santiago R, Gutierrez-Osuna R, Mortazavi B. CGMacros: a pilot scientific dataset for personalized nutrition and diet monitoring. Scientific Data (2025). https://www.nature.com/articles/s41597-025-05851-7 |
| Licence | Creative Commons Attribution-NonCommercial-ShareAlike 4.0 (CC BY-NC-SA 4.0). We keep the provider's licence; the data are not relicensed. |
| Archive | `CGMacros_dateshifted365.zip`, 657,187,340 bytes, SHA-256 `05c8b0e6f1a2757050aced55ce4bf6ab2ac9b30f2fd8ca193056812d9c621d4d` (from PhysioNet `SHA256SUMS.txt`) |
| Files used | the 48 CSV files under `CGMacros/` (no food photos) |
| Checksums | `raw-files.sha256` — SHA-256 of each CSV; verified on every run |
| Reduced copy | `cgmacros.zip` submitted with the project contains exactly these 48 CSV files (byte-identical to the official archive) |

Variables used: `Timestamp`, `Dexcom GL` (Dexcom G6 Pro, mg/dL), `Meal Type`; from `bio.csv`: `subject`, `Age`, `Gender`, `BMI`, `A1c PDL (Lab)` (HbA1c, **%** — the data dictionary says mmol/mol, but values 4.6–8.5 are percentages).

Known properties of the stored data (see `docs/decisions.md`): CGM columns are stored on a 1-minute grid by linear interpolation of the native readings; calendar dates are shifted for de-identification (clock time is preserved, day of week is not).
