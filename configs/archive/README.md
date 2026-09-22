# Superseded pipeline configs

Kept for provenance -- they record what was actually run and when -- but moved
out of the top level because several of them are hazards where they sat:

* `*_adto_mab_ownmab.yml` (no `_v2`) declare the **same `run_id`** as the
  current `*_ownmab_v2.yml` configs while pointing at the **v1 mAb panel**
  (`SNU08_HC_total_1.xlsx`, 1,024 antibodies). Running one overwrites the
  current results with the old panel, in place, with no warning.
* `*_latest.yml`, `*_merged.yml`, `*_adto_mab.yml`, `snu08_adto.yml` are
  earlier bases (pooled mAb panel, or IMGT 202518-3) whose runs have been
  superseded. Most no longer have an output directory.

The current configs are at the top level: `pipeline_config_adto_base.yml`
holds the shared basis and each subject's file `extends:` it with only its
`run_id` and `samplesheet`.

Do not run anything in here without first changing its `run_id`.
