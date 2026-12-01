# Change log

## Prepared documentation update (proposed v1.0.1; 1 December 2026)

- Corrected the time origin to **first successful endovascular recanalization** in the root guide, frozen-prediction guide, fixed-refit guide, and `model_specification.json` descriptive metadata, as confirmed by the study author.
- Clarified that the original v1.0.0 package is already publicly released and distinguished historical validation records from the present documentation checks.
- Restored the three `.gitignore` files already listed in the original package manifest but missing from the public upload.
- Updated the model-asset and repository checksum manifests.
- Preserved all R code, input dictionaries, numeric model settings, fitted tree assets, ensemble weights, calibration parameters, and historical validation records. No patient data were used, no model was refitted, and no new clinical validation was performed for this update.

This is a documentation/metadata correction. The known input-unit and study-validation limitations remain applicable. It does not certify the model for clinical use or resolve the outstanding source-data and feature-provenance questions.

## v1.0.0 (30 November 2026)

Initial public release of the frozen prediction package, fixed-specification refitting entry point, and English development-source adaptation. Preserve this tag as the historical release.
