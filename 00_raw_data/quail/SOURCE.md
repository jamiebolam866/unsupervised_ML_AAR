# Quail ODBA snapshot

`odba_native.rds` is copied from the stubble_quail project, so this project
stays self-contained. It is not edited here.

- From: `stubble_quail/01_tidy_data/01_tracks/odba_native.rds`, made by
  `stubble_quail/02_r_scripts/04_activity_env.R` (section 3).
- File written: 2026-11-09 15:36 AEDT (2026-11-09 04:36 UTC), 5,019,474 bytes.
- stubble_quail code at the time of copying: commit `8414ac1` (2026-11-10).
- Copied: 2026-11-16.
- Contents: 129,069 ODBA records, birds 1209, 1346, 13bc, 1554, 1556, deployment
  windows only. Columns: id, uuid, time (UTC), time_local, odba (Druid units),
  source_file, model, epoch_min, lon, lat, solar_hour, sun_alt, moon_alt,
  moon_phase, moon_lux, is_night, night_of.

To update: copy the newer file over this one, update this note, and rerun
`02_r_scripts/03_import_quail.R` onwards.
