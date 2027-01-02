# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project generally adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `quacc.recipes.vasp.umof.umof_static_job` for uMOF-compatible r2SCAN static calculations. It runs `matpes_static_job` at the r2SCAN level with the PAW potentials for Ba, Dy, Er, Ho, Nd, Pm, Pr, Sm, Tb, Tm, Xe, and Yb from before [materialsproject/pymatgen#3916](https://github.com/materialsproject/pymatgen/pull/3916)
- A `write_large_files` option for `matpes_static_job`, `mof_off_static_job`, `mp_aloe_static_job`, and `umof_static_job`. Set it to `False` to skip writing the AECCAR*, CHG, CHGCAR, ELFCAR, LOCPOT, TAUCAR, and WAVECAR files. In `matpes_static_flow` and `mof_off_static_flow`, pass it with `job_params={"all": {"write_large_files": False}}`. The PBE step of those flows still writes the WAVECAR that the r2SCAN step restarts from
- A `use_odac25_kpts` option for `odac_static_job`, which switches to the ceil(40/a) x ceil(40/b) x ceil(40/c) ODAC25 k-point grid
- A `use_mp_potcars` option for `mp_relax_set_job`. Set it to `False` to use the original PBE POTCARs (`potpaw_PBE.original`) instead of `PBE_MP`, for data compatible with the WBM, sAlex, and MatterSim datasets
- A `subset` option for `aqcat25_static_job`. `subset="bulk"` uses the AQCat25 bulk settings and `subset="oc20"` uses the settings of its OC20-matched subset. The default, `"slab"`, is unchanged
- An `additional_fields` option for `matpes_static_job` and `umof_static_job`. Passing it to `umof_static_job` previously raised a `TypeError`

### Changed

- Renamed `odac23_static_job` to `odac_static_job`. The results are now named "ODAC Static"
- `umof_static_job` results are now named "uMOF Static" instead of "MatPES r2SCAN Static"
- `quacc[fairchem]` no longer installs `fairchem-core` and its PyTorch stack, only the `fairchem-data-*` packages that the OMat24, OC20, OC25, and OMol25 recipes need. Install `quacc[mlip]` to run FAIRChem MLIPs
- `umof_static_job` now enables the D4 dispersion correction (`ivdw=13`) by default, since uMOF is an r2SCAN-D4 dataset. Pass `ivdw=None` to turn it off
- `omat_static_job` no longer runs VASP through Custodian by default, matching the other fairchem recipes. OMat24 was not generated with Custodian, whose error handlers can change settings such as ALGO mid-run. Pass `use_custodian=True` to restore the old behavior
- The legacy Materials Project GGA(+U) jobs (`mp_gga_relax_job`, `mp_gga_static_job`, and `mp_relax_set_job`) now use the `PBE_MP` POTCAR functional, the POTCARs of the Materials Project GGA(+U) data, whatever the `pymatgen-core` version. They look for the POTCARs in `potpaw_PBE.MP` within your `VASP_PP_PATH` instead of `potpaw_PBE.original`. For WBM, sAlex, and MatterSim, run `mp_relax_set_job` with `use_mp_potcars=False`. The legacy r2SCAN jobs still use `PBE_54`
- `mof_off_static_job` results are now named "MOF-OFF PBE Static" or "MOF-OFF r2SCAN Static" instead of "MatPES PBE Static" or "MatPES r2SCAN Static". It also takes an `additional_fields` option

### Removed

- Removed the `write_extra_files` keyword argument from `matpes_static_job`. Pass `lelf=True, nedos=3001` instead. `mof_off_static_job` still sets both by default
- Removed `odac25_static_job`. Use `odac_static_job(atoms, use_odac25_kpts=True)` instead

## [1.16.0]

### Changed

- VASP looks up bare preset and setup names among the bundled YAML files first, with or without a `.yaml` or `.yml` suffix. To select your own file when the names match, give its full path, such as `"/path/to/my/set.yaml"`

### Removed

- Removed the `VASP_PRESET_DIR` setting. If you used a custom preset directory, remove this key from your quacc configuration and pass the path to your YAML file as `preset` or `setups`

### Fixed

- Setting a `pmg_kpts` scheme to `null` in a VASP preset now turns it off instead of raising a `TypeError`. Use this when a preset switches away from the scheme in its `parent`, e.g. `kppvol: null` with `kppa: 1000` on top of `DefaultSetGGA`. Otherwise both schemes are inherited and the denser grid is used
- YAML presets with a `parent` now inherit nested settings at any depth rather than only one level, can override scalar values without raising an `AttributeError`, and resolve relative parent paths from their own directory rather than the working directory

## [1.15.0]

### Added

- `quacc.wflow_tools.customizers.build_jobs`, which names, sets defaults for, and customizes the jobs of a flow in one call

### Changed

- The common EOS and elastic tensor flows now relax the bulk cell during `pre_relax` by default. Use `job_params={"relax_job": {"relax_cell": False}}` to keep the bulk cell fixed. Both common flows support `job_params` and `job_decorators`, and the EMT and MLIP elastic wrappers delegate customization to the common flow. Strained structures remain fixed-cell relaxations.
- `mof_off_static_job` now raises a `KeyError` for an unrecognized `dispersion` value instead of silently running without a dispersion correction
- The minimum `fairchem-core` version is now 2.27.0
- MLIP recipes using `fairchem` now default to `inference_settings="single_point"`, as `fairchem-core` 2.27.0 removed its default inference mode. For faster fixed-system MD, pass e.g. `inference_settings="md"`
- The TorchSim recipes now require `torch-sim-atomistic>=0.8.0`. Custom entries in `quacc.schemas.torchsim.PROPERTY_FN_REGISTRY` must be wrapped with `per_atom` or `per_system` from `torch_sim.recording`, each property can only be listed under one frequency in `prop_calculators`, and `TSModelType.ORB` now needs `orb-models` to be installed separately
- `mof_off_static_job` now raises a `KeyError` for an unrecognized `dispersion` value instead of silently running without a dispersion correction
- The minimum `fairchem-core` version is now 2.27.0
- MLIP recipes using `fairchem` now default to `inference_settings="single_point"`, as `fairchem-core` 2.27.0 removed its default inference mode. For faster fixed-system MD, pass e.g. `inference_settings="md"`
- The TorchSim recipes now require `torch-sim-atomistic>=0.8.0`. Custom entries in `quacc.schemas.torchsim.PROPERTY_FN_REGISTRY` must be wrapped with `per_atom` or `per_system` from `torch_sim.recording`, each property can only be listed under one frequency in `prop_calculators`, and `TSModelType.ORB` now needs `orb-models` to be installed separately

### Removed

- Functions that nothing in quacc called: `flip_atoms` (use `flip_structure`), `get_surface_energy`, `check_logfile`, `find_recent_logfile`, `prepare_copy_files`, `read_geom_mrccinp`, and the `quacc.wflow_tools.job_patterns` module (`partition`, `unpartition`, `map_partition`, `map_partitioned_lists`, `kwarg_map`)
- The unused `MRCCParamsInfo`, `NebSchema`, `NebTsSchema`, and `QchemQuasiIRCSchema` types
- `quacc.wflow_tools.customizers.customize_jobs`. Use `build_jobs`, passing recipe defaults as a `functools.partial`
- The `decorator` argument of `quacc.wflow_tools.customizers.update_parameters`

### Fixed

- MLIP recipes now accept list and nested dictionary calculator arguments, such as `overrides`, instead of raising `TypeError: unhashable type`
- A failed `PhonopyRunner.run_phonopy` now moves its files to a `failed-` directory, like the other runners
- `Runner.run_md` no longer adds `logfile` to the `dynamics_kwargs` dictionary passed in
- `Summarize.opt` no longer crashes when no trajectory file was written (e.g. `opt_params={"write_files": False}`). In that case only the final structure is stored and `input_atoms` is left empty, including for the MLIP `relax_job`, which previously recorded the final structure as the input
- Under Jobflow, a job's `settings_swap` is now kept when the job is serialized, so it applies on remote workers
- `quacc set` now accepts lists and dictionaries and stores numbers as numbers. CLI errors are short messages without tracebacks, and `quacc --help` and `quacc info` are easier to read
- An invalid configuration file, or a `WORKFLOW_ENGINE` that is not installed, no longer prevents `quacc unset` from repairing it. `quacc set` now warns about an engine that is not installed and suggests the closest name for a mistyped setting
- Parsl jobs and subflows now keep the name, module, docstring, and signature of the decorated function. Previously, same-named jobs from different modules could share a cache entry and return each other's results. Since the module is part of Parsl's cache key, existing Parsl checkpoints will not be reused
- Under Dask and Ray, setting job parameters no longer discards a custom decorator's options or re-decorates a job whose decorator was set to `None`
- `grid_phonon_flow` no longer raises a `KeyError` without `job_params["ph_job"]`, and its grid jobs keep the recipe's default input data
- The `pp_version` parameter of the `Vasp` calculator is no longer converted to lowercase, so `pp_version="MP"` finds `potpaw_PBE.MP` on case-sensitive file systems. The legacy PBE(+U) Materials Project recipes need this for versions of `pymatgen-core` where `MPRelaxSet` uses the `PBE_MP` functional
- `qmof_relax_job` no longer ignores `copy_files`; the files are copied into the first step of the workflow
- Flipping a slab (`flip_atoms`, `flip_structure`, and `make_slabs_from_bulk(flip_asymmetric=True)`) now rotates the cell together with the atoms. Previously only the positions were rotated, which distorted the structure for many non-orthogonal cells, including some default slabs of cubic crystals such as GaAs
- `elastic_tensor_flow` with `run_static=True` now fits the elastic tensor to the stresses of the deformed statics rather than those of the deformed relaxations
- A failed `Runner.run_neb` now moves its files to a `failed-` directory, like the other runs, instead of leaving them in a `tmp-` directory
- With `CREATE_UNIQUE_DIR=False`, subfolders written by a calculation are now merged into existing ones in the results directory instead of being nested inside them
- `change_settings` now restores the earlier settings when one of the new values fails validation
- The `"npt"` MD preset now sets `pfactor` to `(75 fs)**2 * 100 GPa`, as ASE documents. It was `75**2 * fs`, about 16 times larger, which made the barostat much slower than intended. Pass `md_params={"dynamics_kwargs": {"pfactor": 75.0**2 * ase.units.fs}}` to reproduce old runs
- Running NBO through Q-Chem without `QCHEM_NBO_EXE` set now raises Custodian's error about the missing executable, instead of looking for an executable named `None`
- A failed `GenericRunner.run_cmd` now moves its files to a `failed-` directory, like the other runners
- The `Vasp` calculator no longer removes `ibrion` and `potim` when `nsw` is 0 or unset and `ibrion` is 5-8 (finite differences or DFPT)
- `~` and environment variables are now expanded in `AIMS_BIN`, `AIMS_SPECIES_DEFAULTS`, `ESPRESSO_BIN_DIR`, `LOG_FILENAME`, `ONETEP_PP_PATH`, and `QCHEM_NBO_EXE`, as they already were for the other path settings
- `quacc.utils.files.find_recent_logfile` no longer raises `FileNotFoundError` when given a relative directory
- `quacc.calculators.espresso.utils.prepare_copy_files` now finds `plot_num` in the `inputpp` namelist, so the wavefunctions are listed for the `pp.x` plot types that need them
- With `NESTED_RESULTS=True`, the `failed-` directory of a job is no longer deleted when the surrounding flow catches the failure and finishes
- `double_relax_flow` no longer fails with a `TypeError` under the Jobflow and Dask workflow engines
- `fastpes_static_job` and `mof_off_static_job` now run under Dask instead of returning an unexecuted `Delayed` object, and `fastpes_static_job` no longer raises a `TypeError` when you override one of its settings, such as `encut`
- With `NESTED_RESULTS=True`, calculations no longer share one folder: later calculations in the same job get their own `-2`, `-3`, ... folder, and jobs run by a workflow engine (which are not nested) get unique folders as usual

## [1.14.0]

### Fixed

- `quacc.schemas.prep.set_magmoms` and `quacc.schemas.prep.prep_next_run` no longer treat a calculator that is attached to the `Atoms` but has not been run (e.g. after `Vasp(atoms, ...)` or `atoms.calc = calc`) as a prior job. Previously, its empty `results` dict counted as a finished job with no magnetic moments, so the user's initial magnetic moments were overwritten with zeros. The initial magnetic moments, or the preset ones if none are set, are now used instead

## [1.13.0]

### Changed

- `quacc.recipes.vasp.mof_off.mof_off_static_flow` now takes `use_dispersion: bool` (default `True`) in place of `dispersion` (`"D3BJ"`, `"D4"`, or `None`). When `True`, the PBE step uses D3(BJ) and the r2SCAN step uses D4. Dispersion corrections are now applied by default; previously, the flow applied none unless `dispersion` was set. Pass `use_dispersion=False` for the previous default. To use a different correction for one step, pass `dispersion` for that job via `job_params`

## [1.12.0]

### Added

- The VASP INCAR copilot now recommends a Gamma-centered k-point mesh (`gamma=True`, or `KGAMMA = .TRUE.` with `KSPACING`) for the tetrahedron methods (`ISMEAR = -4, -5, -14, -15`) when the mesh would otherwise be Monkhorst-Pack with an even subdivision, following the [VASP Wiki](https://vasp.at/wiki/ISMEAR)

### Changed

- The VASP INCAR copilot no longer sets HSE06-D4 damping parameters for hybrid calculations with `IVDW = 13`. VASP passes the functional name to DFT-D4, which [selects the parameters itself](https://vasp.at/wiki/DFT-D4)
- The VASP INCAR copilot no longer resets `NCORE`/`NPAR` to 1 for hybrid functionals, `LRPA`, `LEPSILON`, or `IBRION = 5-8`, since the VASP Wiki does not list these as incompatible. A user-set `NCORE`/`NPAR` is now kept for these jobs, which also get the default `NCORE`
- The VASP INCAR copilot no longer switches `ISMEAR = -5` to `0` whenever `KSPACING > 0.5`. That check was redundant with the "too few k-points for tetrahedron smearing" check, which counts the KSPACING mesh, and it replaced a user-set `ISMEAR = -5` even when the mesh was dense

- The VASP INCAR copilot now recommends `ALGO = All` (with `ISEARCH = 1`) for DFT+U calculations, in addition to meta-GGA calculations, following the [VASP Wiki recommendation](https://vasp.at/wiki/ALGO). `ALGO = Conjugate`, which is equivalent to `ALGO = All`, is now also accepted and no longer replaced
- `quacc.recipes.vasp.md.md_job` now sets `ALGO = Fast` by default, regardless of the preset. Previously, the ALGO value came from the preset (e.g. `All` for `DefaultSetMetaGGA`). The default `DefaultSetGGA` preset already used `ALGO = Fast`, so its behavior is unchanged. Pass `algo=...` to override
- Renamed the `RosenSetGGAOct2026`, `RosenSetMetaGGAOct2026`, and `RosenSetHybridOct2026` VASP presets to `RosenSetGGANov2026`, `RosenSetMetaGGANov2026`, and `RosenSetHybridNov2026`. Update any references to the old names
- The `RosenSetGGANov2026`, `RosenSetMetaGGANov2026`, and `RosenSetHybridNov2026` VASP presets now use `KSPACING = 0.25` instead of `pmg_kpts={"kppvol": 100}` and no longer set `gamma=True`. The default mesh is still Gamma-centered because VASP's `KGAMMA` defaults to `.TRUE.`, but user-provided `kpts` or `pmg_kpts` are no longer forced to be Gamma-centered unless `gamma=True` is also passed
- The `RosenSetGGANov2026` VASP preset now uses `ALGO = Normal` instead of `ALGO = Fast`, following the VASP wiki's recommendation of blocked Davidson as the most robust default. `RosenSetGGANov2026`, `RosenSetMetaGGANov2026`, and `RosenSetHybridNov2026` now use `NELMIN = 4` instead of `NELMIN = 3`, as the VASP wiki recommends 4–8 for ionic relaxations

### Fixed

- The VASP INCAR copilot only replaces `ALGO = Fast` and `VeryFast` with `Normal` for hybrid calculations. Previously, any `ALGO` other than `All`, `Conjugate`, `Damped`, or `Normal` was replaced as a critical swap, so post-processing and many-body runs with `LHFCALC = .TRUE.` (e.g. `ALGO = None`, `Eigenval`, `Exact`, or the GW algorithms) became full hybrid SCF runs
- When the VASP INCAR copilot switches `ISMEAR = -5` to `0` because there are too few k-points, it now also caps `SIGMA` at 0.05. Previously, an unset `SIGMA` fell back to VASP's default of 0.2 eV
- The VASP INCAR copilot now counts the k-points in an explicit k-point list (e.g. line mode) correctly. Previously, it multiplied the k-point coordinates together, which typically gave 0 and reset any user-set `KPAR` to 1 for band structure calculations
- The VASP INCAR copilot no longer replaces `ISYM = 0` or `-1` with `ISYM = 3` for hybrid calculations, which re-enabled symmetry for hybrid MD (e.g. `quacc.recipes.vasp.md.md_job`, which sets `ISYM = 0`). Only `ISYM = 1` or `2` is replaced
- The VASP INCAR copilot now removes `ISEARCH = 1` in the standard and aggressive modes if the final `ALGO` is not `All` (or its synonym `Conjugate`), since [ISEARCH](https://vasp.at/wiki/ISEARCH) only affects that algorithm. Previously, `ISEARCH = 1` could be written alongside a different `ALGO`, e.g. when the copilot recommended `ALGO = All` but a user-set `ALGO` was kept, or when a critical swap changed `ALGO = All` to `Normal` for `ISMEAR = -5`
- The VASP INCAR copilot no longer warns that `gamma` should be unset when `kspacing` is also set, since `gamma` is removed in that case anyway
- The VASP INCAR copilot now applies its "too few k-points for tetrahedron smearing" (ISMEAR = -5 → 0) and "too few k-points to parallelize over k-points" (KPAR → 1) checks when `kspacing` is set. Both checks were previously skipped for `kspacing`, so a large cell whose KSPACING mesh is 1×1×1 could still be run with ISMEAR = -5 or KPAR > 1. The number of k-points is now computed from KSPACING the same way it is for choosing the gamma-only VASP executable

## [1.11.0]

### Added

- Added a `setups_vasp_recommended_oct2026.yaml` VASP setups preset with the current [VASP-recommended PBE potentials](https://vasp.at/wiki/Recommended_pseudopotentials#Current_recommendation) (potpaw.64, valid since October 2026). The previous recommendations are available as `setups_vasp_recommended_preoct2026.yaml`
- Added `RosenSetGGAOct2026`, `RosenSetMetaGGAOct2026`, and `RosenSetHybridOct2026` VASP presets. They match `DefaultSetGGA`, `DefaultSetMetaGGA`, and `DefaultSetHybrid` except for using `setups_vasp_recommended_oct2026`, ENCUT = 650 eV, EDIFF = 1e-6, Gamma-centered k-points, and D4 dispersion
- Added a `kpts_length_densities` keyword argument to `quacc.recipes.vasp.slabs.static_job` and `relax_job` to set the k-point density along each lattice vector

### Changed

- Renamed the `setups_vasp_recommended.yaml` VASP setups preset to `setups_vasp_recommended_preoct2026.yaml` to distinguish it from the October 2026 recommendations. Update any direct references to the old name
- No longer runs Bader or Chargemol analyses by default for VASP runs. This is now opt-in via a global setting.

### Removed

- Removed the `SlabSetPBE` VASP preset. The slab recipes in `quacc.recipes.vasp.slabs` now use `preset="DefaultSetGGA"` and a new `kpts_length_densities` keyword argument (default `(50, 50, 1)`; set to `None` to use the preset's k-points), alongside the existing `auto_dipole=True` default, so their default calculator parameters are unchanged. If you used `preset="SlabSetPBE"` directly, use `preset="DefaultSetGGA", auto_dipole=True, pmg_kpts={"length_densities": [50, 50, 1]}` instead

## [1.10.0]

### Added

- Added a `use_dipole_correction` argument to `quacc.recipes.vasp.fairchem.oc22_static_job` (default `True`). Set it to `False` for clean slabs, which OC22 ran without a dipole correction
- Added an `additional_fields` argument to `quacc.recipes.vasp.core.freq_job`, matching the other VASP jobs
- Added `PropertyFn.POTENTIAL_ENERGY` to `quacc.schemas.torchsim`. `PropertyFn.ENERGY` is kept as an alias
- MD task documents now include the trajectory `loginterval` in `parameters_md`

### Changed

- BREAKING: `oc22_static_job` now takes `use_dipole_correction` as its second argument, so `copy_files` must be passed by keyword
- BREAKING: `quacc.utils.dicts.recursive_dict_merge` now raises a `ValueError` if given fewer than two dictionaries, instead of returning `{}` for one dictionary or raising an `IndexError` for none
- `quacc.recipes.vasp.core.double_relax_flow` now writes a WAVECAR in the first relaxation (`lwave=True`) so that it can be reused by the second relaxation, as documented. Pass `relax1_kwargs={"lwave": False}` to disable this
- `merge_list_params`, which builds the ORCA and GULP inputs, now preserves the case of each entry. Duplicates and `#`-removals are still matched case-insensitively. As a result, the OMol25 ORCA input now uses fairchem's original keyword capitalization
- `oc22_static_job` now initializes Co at 5 μB and keeps `LASPH = False`, matching the larger (82%) batch of the released OC22 trajectories. The docstring describes how to reproduce the later batch
- Documented that the cached MLIP calculators from `quacc.recipes.mlip._base.pick_calculator` are shared by all jobs in the same Python process, so MLIP jobs must not run concurrently in multiple threads of one process
- Simplified the Materials Project section of the database recipes documentation

### Removed

- BREAKING: Removed the unused `profile` argument from `run_and_summarize`, `run_and_summarize_opt`, and `prepare_calc` in `quacc.recipes.espresso._base`. It was silently ignored by the `Espresso` calculator and leaked into the task document's `parameters`

### Fixed

- `job_params={"all": ...}` now overrides a recipe's job-specific defaults, as documented. Previously, any job-specific default (e.g. the `kspacing` and `input_data` of the Espresso DOS and phonon flows, or `dispersion` in `mof_off_static_flow`) silently took priority over the `"all"` swaps. Nested dictionaries in `"all"` and job-specific parameters are now merged rather than replaced
- Fixed the Q-Chem calculator replacing the user's `vdw_mode`, `cdft`, and `almo_coupling` with the `QChemDictSet` values whenever `qchem_dict_set_params` was used. For example, `vdw_mode="sequential"` was written as `atomic`, which applied custom van der Waals radii to the wrong atoms
- Fixed ideal-gas thermochemistry ignoring the computed magnetic moment when auto-detecting the spin multiplicity, which affected the `freq_job` recipes with `thermo_method="ideal_gas"`
- Fixed the MD `trajectory_log` times when `loginterval` is not 1. The times were previously too small by a factor of `loginterval`
- Fixed frequency and thermochemistry task documents storing `dir_name: "."` instead of the job's results directory
- Fixed the POTCAR setups parsing for preset YAMLs and `MPtoASEConverter`, which turned GW setups such as `W_sv_GW` into the plain `W` POTCAR. String setups (e.g. `setups: materialsproject`) and setups keyed by atom index in preset YAMLs no longer crash
- Fixed the `Vasp` calculator lowercasing file paths and folder names, such as a custom `setups` YAML path or a `pp` folder like `potpaw_PBE.64`
- Fixed ORCA blocks and GULP options containing file paths or quoted names being lowercased, e.g. `%moinp "/Data/Prev.gbw"`
- Fixed the VASP Chargemol analysis storing the unserializable `ChargemolAnalysis` object in the task document instead of its summary dictionary
- Fixed `mp_relax_set_job` using Monkhorst-Pack k-point grids for some structures. It is now Gamma-centered, like the Materials Project relaxations that MPtrj was drawn from
- Fixed the `QMOFSet` initial magnetic moments to match the QMOF Database workflow: unlisted elements (e.g. H, C, N, O, Zn) now start at 0 μB instead of 0.5 μB, Cd, Hg, and Cn at 0 μB, and Ac at 7 μB
- Fixed `quacc.recipes.orca.fairchem.omol_static_job` running open-shell singlets (`Vertical.Oss`) as restricted closed-shell calculations. They now use UKS with OMol25's spin-symmetry-breaking rotation
- Fixed the FHI-aims recipes writing quacc's `kspacing` to `control.in` when `k_grid` or `k_grid_density` is also set. `kspacing` is not an FHI-aims keyword
- Fixed the Espresso `static_job`, `relax_job`, and `ase_relax_job` modifying the module-level base settings, which could mix up the `calculation` of jobs running concurrently in threads
- Fixed `make_adsorbate_structures` crashing on slabs built with ASE (which tag each layer) combined with untagged adsorbates
- Fixed `make_adsorbate_structures` modifying the caller's `find_ads_sites_kwargs` and adsorbate, which made reusing the same kwargs for another slab raise a `ValueError`
- Fixed `Summarize.neb` taking the transition state from the first returned iteration instead of the final one when `n_iter_return` is set
- Fixed `Runner.run_neb` ignoring `run_kwargs`
- Fixed `PropertyFn.ENERGY` in the TorchSim recipes, which raised a `KeyError` because its value (`"energy"`) was not in the property registry
- Fixed the documented pressure units for `VibSummarize.vib_and_thermo` (bar, not atm)

## [1.9.0]

### Added

- Added legacy Materials Project r2SCAN recipes (`mp_prerelax_job`, `mp_metagga_relax_job`, `mp_metagga_static_job`, and `mp_metagga_relax_flow`) to `quacc.recipes.vasp.mp_legacy`. They use the `MPScanRelaxSet`/`MPScanStaticSet` settings and PBE.54 pseudopotentials, which are compatible with the r2SCAN data currently in the Materials Project database
- Added a `custodian_handlers` argument to the `Vasp` calculator to override the Custodian handlers for a single calculation
- Added a calculator-agnostic equation of state workflow, `quacc.recipes.common.eos.eos_flow` and `eos_subflow`, which runs fixed-cell relaxations (and optionally static calculations) on isotropically strained structures and fits the energy–volume data with the Murnaghan, Birch, Birch–Murnaghan, and Vinet models. The strained structures come from the new `quacc.atoms.deformation.make_volume_strains_from_bulk` function

### Changed

- BREAKING: `quacc.recipes.vasp.mp24.mp_metagga_relax_flow` now runs a single r2SCAN relaxation (PBEsol pre-relax, r2SCAN relax, r2SCAN static) to match atomate2's `MP24DoubleRelaxStaticMaker`. The output keys are now `prerelax`, `relax`, and `static` (previously `prerelax`, `relax1`, `relax2`, and `static`)
- The Materials Project r2SCAN recipes now add Custodian's `KspacingMetalHandler`, matching atomate2's MP workflows
- The MP24 and MP-ALOE recipes no longer try to apply the `MaterialsProject2020Compatibility` corrections, which only apply to GGA/GGA+U calculations and previously only logged a warning for r2SCAN and PBEsol calculations
- Expanded the documentation on the Materials Project recipes, including the pseudopotential and parameter differences between the legacy r2SCAN and MP24 workflows
- `quacc.recipes.espresso.phonons.phonon_dos_flow` now applies the acoustic sum rule by default (`zasr = "crystal"` for q2r.x and `asr = "crystal"` for matdyn.x), so the acoustic frequencies at Γ vanish. The defaults can be overridden through `job_params`
- `phonon_dos_flow` now only copies the files that each step reads (the `matdyn*` dynamical matrices to q2r.x and the `q2r.fc*` force constants to matdyn.x) instead of every file from the previous step

### Fixed

- Fixed `MPtoASEConverter` assigning `MAGMOM` values to the wrong atoms when atoms of the same element were not contiguous in the `Atoms` object. This affected all recipes built on `MPtoASEConverter`, including the Materials Project, MatPES, and MP-ALOE recipes
- Fixed the k-paths in `quacc.recipes.espresso.bands.bands_pw_job` and `bands_flow`. The path was built for a standardized cell rather than the cell used by pw.x, which caused pw.x to fail when the atom count differed and silently computed bands along the wrong directions for cells not in a standard setting. The path is now built on the input `atoms`, which must be the structure used in the SCF calculation
- Fixed the parsing of Quantum ESPRESSO `projwfc.x` DOS output in the `Espresso` calculator. The first energy point is no longer dropped, and collinear spin-polarized output is now parsed correctly: `dos` and `pdos` are summed over spin channels, and the individual channels are returned as `dos_up`, `dos_down`, `pdos_up`, and `pdos_down`

## [1.8.2]

### Added

- Added support for KPOINTS_OPT/KSPACING_OPT jobs in VASP

## [1.8.1]

### Added

- Added D4 parameters for HSE06 in VASP recipe
- Added MAD (FHI-Aims) r2SCAN recipe

## [1.8.0]

### Changed

- Recipes calling relax/static jobs now return a dict

### Fixed

- Overhauled and fixed type annotations

## [1.7.0]

### Fixed

- Fixed support of dynamic workflows with jobflow

## [1.6.1]

### Fixed

- Updated minimum version of fairchem in pyproject.toml

## [1.6.0]

### Added

- Added `odac23_static_job` and `odac25_static_job`, which use the 1x1x1 and ceil(40/a) x ceil(40/b) x ceil(40/c) k-point grids of the respective datasets.
- Added an `additional_fields` keyword argument to `mp_aloe_static_job`.
- Added an `nprocs` keyword argument to `omol_static_job`, defaulting to the number of physical cores (previously hardcoded to 12 by fairchem).

### Removed

- Removed `odac_static_job` in favor of `odac23_static_job` and `odac25_static_job`.

### Fixed

- `oc20_static_job` now runs a static calculation (`NSW = 0`) instead of inheriting the 2000-step relaxation settings from fairchem.
- `orcasimpleinput`/`orcablocks` in `omol_static_job` are now merged with the OMol defaults as swaps (like the core ORCA recipes) rather than replacing them.
- Corrected the extra dependency listed for `omc_static_job` (`quacc[atomate2]`, not `quacc[fairchem]`).
- `oc20_static_job` and `oc25_static_job` no longer inherit the hardware-specific `NCORE = 4` from fairchem.
- `quacc.recipes.orca.fairchem` can now be imported without fairchem installed, so `omol_static_job` raises its intended missing-dependency error.
- Fixed the OC20 and OC25 paper links in the MLIP recipe docs (the unversioned OC25 arXiv ID now resolves to a different paper, so it is pinned to v1).

## [1.5.13]

### Added

- Added an OC22-compatible VASP static recipe.
- Added an OC25-compatible VASP static recipe.

## [1.5.12]

### Changed

- Does not use ISMEAR = -5 for static jobs by default, since this can negatively impact forces/stresses for metallic systems.


## [1.5.11]

### Added

- Added AQCat25-compatible recipe

### Fixed

- Fixed K-point handling for oc20_static_job

## [1.5.10]

### Added

- Added feature to stop an MD simulation before a certain length of time has been hit

### Changed

- Changed the `mp` extra dependency list name to `atomate2`

## [1.5.9]

### Changed

- Overhauled quacc's logging utilities to be more user friendly

## [1.5.8]

### Changed

- Rename VASP_CUSTODIAN_VASP_ERROR_EXCLUDE to VASP_CUSTODIAN_ERROR_EXCLUDE

## [1.5.7]

### Added

- MD recipes for MLIPs

## [1.5.6]

### Added

- Added feature to ignore specific VASP custodian handlers via the quacc settings

## [1.5.5]

### Added

- `omol_static_job` recipe

### Fixed

- Fixed bug where elastic workflows would always relax the cell

## [1.5.4]

### Added

- Added FastPES static job

## [1.5.3]

### Changed

- Replaced the workflow-engine-specific `Copy` object and legacy `copy_files`
  forms with plain `{"source": ..., "filenames": ...}` transfer specifications.

### Fixed

- Fixed hover-over function signatures in VS Code

### Removed

- Removed the deprecated `quacc.recipes.mlp` compatibility module. Use
  `quacc.recipes.mlip` instead.

## [1.5.2]

### Changed

- Internal refactoring of decorator handling for various engines

### Fixed

- Fixed passing of `Job` objects in jobflow workflows to avoid calling `.output`

## [1.5.1]

### Changed

- Restored `RosenSetGGA.yaml` for internal use

## [1.5.0]

### Added

- Added recipes for MatterSim, MatPES, MP-ALOE

### Changed

- Changed default number of steps to 20k from 2k in VASP MD job

### Removed

- Removed NewtonNet recipes due to lack of maintenance in upstream packages

## [1.4.1]

### Fixed

- Added the missing `sdftd3` parameter to set BJ damping when ivdw=15

## [1.4.0]

### Added

- AIMD workflows for VASP

### Changed

- Changed default fmax in MLIP relaxations to 0.01 eV/A instead of 0.05 eV/A
- Changed default functional in ORCA jobs to wb97m-d4rev

## [1.3.2]

### Added

- More comprehensive logging with regards to VASP input parameter swaps and recommendations

### Changed

- The VASP INCAR co-pilot will no longer automatically set ISMEAR = -5 for all static calculations
- A subset of critical VASP INCAR swaps will override user inputs by default

## [1.3.1]

### Documentation

- Slight cleanup

## [1.3.0]

### Added

- Added support for rootstock-based MLIPs

### Changed

- Overhauled the MLIP recipes to provide access to fairchem, matcalc, and rootstock libraries. This ensures broader MLIP coverage than what can be hard-coded in to quacc
- Moved MLIPs from `quacc.recipes.mlp` to `quacc.recipes.mlip`
- Disabled Custodian by default for VASP recipes that are meant to mimic MLIP databases where Custodian was not used

## [1.2.12]

### Added

- Added `oc20_static_job`

## [1.2.11]

### Fixed

- Fixed bug with fairchem Ray serve feature

## [1.2.10]

### Added

- Added fairchem Ray serve features

## [1.2.9]

### Fixed

- MatPES workflows do not set `auto_ispin` by default to be consistent with original workflow

## [1.2.8]

### Added

- Added support for the Ray workflow engine

## [1.2.7]

### Changed

- Clearer logging when VASP parameters should be changed

## [1.2.6]

### Fixed

- Fixed `odac_static_job` from being a geometry optimization when it should be a static job

## [1.2.5]

### Added

- Allow for CHGCAR to be copied between MP runs

## [1.2.4]

### Fixed

- Fixed bug where D4 parameters were not set automatically when IVDW = 13 was set for some recipes

## [1.2.3]

### Fixed

- Added dispersion correct kwarg to `mof_off_static_job`

## [1.2.2]

### Added

- Added `odac_static_job`

### Change

- Update docs to zensical

## [1.2.1]

### Added

- The folders generated by quacc recipes now follows a hierarchical folder structure if the setting `AUTODISCOVER_DIR`
  is set to `true`

## [1.2.0]

### Fixed

- Jobflow is now fully supported!

## [1.1.6]

### Changed

- Some minor updates to the TochSim schemas and supported properties

## [1.1.5]

### Added

- Improved TorchSim recipes and added tutorials

### Fixed

- Fixed `copy_files` so it ignores Custodian error folders

## [1.1.4]

### Changed

- Disables the use of the VASP INCAR copilot for recipes that mimic databaset settings (e.g. MatPES, OMat) to ensure full consistency.
- Changed the default keyword arguments in `matpes_static_job` to `use_improvements=False` and `write_extra_files=False` instead of `True` for both to ensure full consistency with MatPES settings by default.

## [1.1.3]

### Fixed

- Fixed file I/O when Jobflow is used with `run_locally(create_folders=True)`

## [1.1.2]

### Fixed

- Wrapped adsorbate positions so it appears within the unit cell when using `make_adsorbate_structures`

## [1.1.1]

### Added

- Added logging to the `Vasp` calculator to report which pseudopotentials are used as well as the VASP command

## [1.1.0]

### Changed

- Using `.original` as the `potpaw_PBE` suffix for the original pseudopotential set provided by VASP

## [1.0.9]

### Changed

- Made ASE 3.27.0 the minimum allowed version
- Explicitly set `pp_version="64"` for the default VASP presets as well as `pp_version="54"` for the `QMOFSet` and the OMC/OMat recipes. When going from Atomate2 to ASE input sets, the `pp_version` is now set

## [1.0.8]

### Added

- TorchSim recipes

### Changed

- Minimum version of Custodian changes to 2025.12.14

### Removed

- Dropped support for Covalent

## [1.0.7]

### Added

- Added OMC static recipe
- Added OMat static recipe

### Fixed

- Various dependency updates

## [1.0.6]

### Changed

- Changed the default `SYMPREC` in the VASP `relax_job` to 1e-6 instead of 1e-8

## [1.0.5]

### Fixed

- Fixed bug when trying to use Custodian to run a single-point VASP calculation on an Atoms object with constraints
- Fixed various type hints

## [1.0.4]

### Added

- A MatPES-compatible job

### Changed

- Set ALGO = Normal for DefaultSetHybrid instead of ALGO = All
- When ALGO = All in VASP, ISEARCH is set to 1 per the VASP manual.

### Fixed

- Fixed various type hints

### Removed

- Removed the deprecated Rosen sets

## [1.0.3]

### Added

- The "old" MP recipes are back, now under the `quacc.recipes.vasp.mp_legacy` module

### Changed

- The "new" MP recipes are moved from `quacc.recipes.vasp.mp` to `quacc.recipes.vasp.mp24`
- The MP recipes, both new and old, no longer copy CHGCARs between runs because this never did anything in the first place

### Fixed

- Fixed a bug that would lead to a crash when setting `Atoms=None` in the `MPtoASEConverter`

## [1.0.2]

### Added

- Added `DefaultSetMetaGGA` and `DefaultSetHybrid`

### Changed

- Renamed `DefaultSetPBE` to `DefaultSetGGA`

## [1.0.1]

### Changed

- Increased the minimum version of Custodian to address some I/O issues
- Removed `maggma` as a core dependency since it is only for optional features

## [1.0.0]

### Added

- A `GenericRunner` to run arbitrary commands
- D3(BJ) parameters for HSE06 in the `Vasp` calculator

### Changed

- The default `BulkSet.yaml` will be removed and replaced with `DefaultSetPBE.yaml`. The two are extremely similar. Updates include: ALGO = Fast --> ALGO = Normal, GGA_COMPAT = False, and changing the default Yb and Eu pseudopotentials from \_2 to \_3.
- The `SlabSet.yaml` will be removed and replaced with `SlabSetPBE.yaml` to ensure internal consistency with the base `DefaultSetPBE.yaml`.
- The `VASP_PRESET_MAG_DEFAULT` setting has been changed from a default of 1.0 to 0.5 to prevent accidental convergence to erroneous radical states, particularly in molecular systems.
- The Materials Project recipes were updated to match the newer MP24 settings

## [0.17.1]

### Changed

- Makes ASE 3.26.0 the minimum supporte version

## [0.17.0]

### Added

- Added `RosenFastSetPBE.yaml`, `RosenFastSetR2SCAN.yaml`, and `setups_rosen.yaml`
- The user will now be warned if they are likely to have Pulay stresses due to the use of `Li_sv` and `ENCUT` < 650

### Changed

- Renamed `magmoms_base.yaml` to `magmoms_high.yaml`
- Merged the identical `setups_54.yaml` and `setups_64.yaml` files into a single `setups_recommended.yaml`
- The RosenSets will now use `Eu_3` and `Yb_3` instead of `Eu_2` and `Yb_2`

## [0.16.0]

### Added

- Added support for TensorNet

### Changed

- Default MLP calculators have been updated across the board: M3GNET and CHGNet now default to the MatPES PBE models, CHGNet relies on matgl, and mace-mp-0 has been renamed mace-mp to get the default model.

## [0.15.5]

### Changed

- Simplified FAIRChem MLP usage

## [0.15.4]

### Changed

- `RosenPBESet.yaml` now uses ALGO = "All" instead of "Fast"

## [0.15.3]

### Added

- Updated FAIRChem models to support UMA and redesigned FAIRChem repo

## [0.15.2]

### Fixed

- Allow for `kpts=None` with VASP auto-swaps

## [0.15.1]

### Added

- Added `RosenSetPBE.yaml` and `RosenSetR2CAN.yaml` for recommended VASP parameters that Rosen likes to use.

### Changed

- No longer automatically sets `NPAR = 1` when `LELF = True` due to convergence issues that can arise.

## [0.15.0]

### Fixed

- Various dependency fixes

## [0.14.0]

### Fixed

- Force `relax_cell=False` for elastic calculations

### Removed

- There is no more `quacc_results.json.gz` file written out to disk. This turned out to be way more trouble than it was worth, over-complicating recipes by requiring the use of schemas with knowledge of the current working directory at all times.
- There is no more `STORE` quacc setting. Storing in databases will require calling the `results_to_db` function or using a workflow engine (e.g. Jobflow, FireWorks, Prefect, Covalent).

## [0.13.0]

### Added

- New elastic workflows for MLIPs and EMT

### Changed

- The existing elastic workflow has been completely overhauled so that it is more practical t ouse
- The results dictionary returned at the end of the run has been modified, such that the structure metadata is now put under the `structure_metadata` key rather than the root level of the dictionary. Should this breaking change prove undesirable by the community, it can be reverted.

### Fixed

- Fixed various type hints

## [0.12.3]

### Added

- Added support for `fairchem-core` calculators

## [0.12.2]

### Added

- Added a new keyword argument, `filter_kwargs`, to the `Runner.run_opt()` class to modify the ASE filter

## [0.12.1]

### Changed

- Clarifies handling of ASE environment variables by defining them at import time rather than calculator instantiation time. Can help with debugging rare edge cases.

## [0.11.19]

### Fixed

- Fixed automatic setting of D4 parameters for r2SCAN

## [0.11.18]

### Changed

- Decrease the verbosity of the bader and chargemol analyses when they don't run.

## [0.11.17]

### Added

- Added automatic r2SCAN D4 parameter settings for Vasp calculator

## [0.11.16]

### Changed

- VASP: Automatic setting of `NCORE` to sqrt(# of cores) unless otherwise specified

## [0.11.15]

### Fixed

- Sets NPAR = 1 for LELF = True

## [0.11.14]

### Fixed

- Fixed incompatability with PyMongo

## [0.11.13]

### Fixed

- No changes. Fixed PyPI release

## [0.11.12]

### Added

- MRCC calculator and basic recipes

## [0.11.11]

### Added

- NEB runner
- NEB-based TS job for NewtonNet

## [0.11.10]

### Fixed

- Fixed compatability with Prefect 3.1.11

## [0.11.9]

### Changed

- ASE>=3.24.0 is required due to upstream breaking changes

### Fixed

- Fixed a bug where DFT+U parameters might not be set appropriately if the `Atoms` object is sorted when using MP input sets

## [0.11.8]

### Added

- Support for SevenNet and Orb models as MLPs

## [0.11.7]

### Added

- New phonopy routines to handle fixed atoms

## [0.11.6]

### Fixed

- Fixed handling of async prefect tasks

## [0.11.5]

### Added

- Added support for atomate2>=0.0.15

### Changed

- Overhauled handling of Prefect futures/states. Refer to the documentation for more details.
- The minimum supported Python version is now 3.10 in alignment with Pymatgen

## [0.11.4]

### Changed

- Put a `<=` version pin on Atomate2 to resolve upstream breaking change

## [0.11.3]

### Added

- Added support for `preset: Path` type in the `Espresso` calculator
- Raise a custom `JobFailure` error when a calculation fails, which stores the directory where the files remain as well as the parent error

### Fixed

- Fixed Parsl MPI support for Espresso recipes
- Fixed miscellaneous inconsistencies with `preset` handling

## [0.11.2]

### Added

- Added support for `preset: Path` type in the `Vasp` calculator

## [0.11.1]

### Added

- Added an `additional_fields` keyword argument to all recipes

### Changed

- Gaussian and ORCA schemas have been updated to reflect the removal of cclib

### Fixed

- Fixed support for Prefect 3
- Fixed support for ORCA 6.0.0

### Removed

- Removed cclib-based schemas due to fragility and replaced them with the standard ASE schemas

## [0.11.0]

### Added

- Added support for HarmonicThermo as a thermochemistry method
- Added a VASP frequency recipe

### Changed

- Overhauled schemas throughout quacc to improve maintainability. They are now classes (mostly) instead of functions.
- Changed the thermo runner to a schema
- Renamed the Q-Chem perturb IRC job to `quasi_irc_job` for internal consistency
- Removed the preliminary relaxation steps from all phonon workflows for greater composability

### Fixed

- Fixed a crash when Espresso checked kpts and kspacing usage

### Removed

- Removed the Q-Chem quasi-IRC job since it was redundant with the perturb IRC job

## [0.10.1]

### Changed

- Overhauled type hinting system
- Added kspacing default to Espresso non_scf_job

### Fixed

- Fixed breaking change from monty 07.12.2024
- Fixed a variety of incompatible type hints

## [0.10.0]

### Added

- Added a function `from quacc import get_settings` to fetch the current settings on a thread
- Added a mechanism to update the settings on-the-fly via a special `settings_swap` keyword argument that can be passed to the decorators when a workflow engine is used.
- Support for MD workflows

### Fixed

- Fixed an edge-case that can occur in multithreading environments where in-memory changes to the `QuaccSettings` could carry over to a concurrent thread
- Made the detection of intermediate step directories more robust

### Removed

- The global `SETTINGS` variable is gone! Modifying a global variable can cause havoc in multithreaded environments and was never compatible with workflow engines. Refer to the [Modifying Settings](https://quantum-accelerators.github.io/quacc/user/settings/settings.html) page for the recommended approach. For most users without an active workflow engine, this will be the `with change_settings()` context manager.

## [0.9.5]

### Changed

- Pinned numpy version to < 2.0 (for now...)

## [0.9.4]

### Added

- VASP: Added a new logging statement to specifically highlight which parameters were swapped, not just which recommendations were made

### Changed

- VASP: Removed EFERMI="midgap" co-pilot swap since it does not influence the results and prevents VASP 5.x compatability

### Fixed

- Fixed MD5-based `Atoms` hashing to work on FIPS-encrypted OSs

## [0.9.3]

### Changed

- Update the default `shear_strain` value in `quacc.atoms.defects.make_deformations_from_bulk` to match that of Pymatgen
- Internal refactoring of the runners to be class-based

### Fixed

- Fixed an issue where the `Atoms` object in the output schema could get a stray calculator attached to it when passed between `@job`s

## [0.9.2]

### Added

- Added support for controlling which properties to calculate with MLP static jobs

### Changed

- Bumped minimum version of pymatgen

## [0.9.1]

### Changed

- No longer need to install `master` branch of ASE
- Modified Espresso and ONETEP settings to support new ASE profile features
- Removed `nsteps` from the `OptSchema`

## [0.9.0]

### Added

- The `RESULTS_DIR` and `SCRATCH_DIR` settings can now be relative paths, if desired

### Changed

- Failed calculations are now stored in a `failed-quacc-12345-` directory to distinguish these tasks from the running tasks in `tmp-quacc-12345-`
- The output schema is now written to a serialized JSON file instead of pickle for security and ease-of-use reasons. It can be rehydrated via `loadfn("quacc_results.json.gz")` where `loadfn` is from `monty.serialization import loadfn`
- The `fmax` attribute was moved from the base level to the `parameters_opt` section since it is an input parameter

### Fixed

- File shuttling after a completed calculation is now faster since we simply rename the directory instead of moving each individual file

## [0.8.0]

### Added

- Added a context handler, `quacc.settings.change_settings`, that can be used to modify global settings temporarily
- Added `quacc.calculators.vasp.params.MPtoASEConverter` to convert between Pymatgen- and Atomate2-style input parameters to ASE-compatabile parameters

### Fixed

- Fixed copying of WAVECAR between steps of the QMOF recipes

### Changed

- Overhauled the MP recipes to ensure better compatability with atomate2 workflows
- The workflow engine must be directly specified with `WORKFLOW_ENGINE`, as noted in the docs
- Changed `VASP_MAG_CUTOFF` from 0.05 to 0.02
- Removed the `preset` keyword argument from the QMOF recipes

### Removed

- Removed the `pmg_input_set` keyword argument from the `Vasp` calculator

## [0.7.8]

### Added

- Added support for Parsl "special" keyword arguments (e.g. `timeout`, `parsl_resource_specification`)

### Fixed

- Fixed bug where the common phonon subflow would generate a `Phonopy` object based on the unrelaxed, rather than relaxed, structure
- Sped up the common phonon subflow by removing duplicate `get_phonopy()` calls

## [0.7.7]

### Added

- Added quasi IRC recipes to ORCA and Q-Chem
- Added frequency recipe to ORCA

### Fixed

- Fixed various type hints
- Improved performance for the common phonon flow
- Improved performance for ideal gas thermo calculations

## [0.7.6]

### Fixed

- Fixed file extension for the optimizer trajectories, which should have been `.json` instead of `.pckl`

## [0.7.5]

### Changed

- Removed the `atoms_info` field from the `AtomsSchema` since this is already available in the database via Pymatgen's `MSONAtoms` serialization

## [0.7.4]

### Changed

- Only call `jsanitize` once before uploading to the `Store`

## [0.7.3]

### Added

- Added new Espresso recipes to perform electron-phonon calculations and Fourier interpolation of the phonon potential

### Fixed

- Fixed potential issues with I/O settings and Espresso
- Fixed passing of custom decorators in the Espresso `grid_phonon_flow`

## [0.7.2]

### Changed

- Calculator executable commands are now `str` type instead of `Path`
- Removed `slowconv` from the default parameters of the ORCA recipes
- The Q-Chem calculator now uses the TaskDoc from emmet in its `results` attribute

### Fixed

- Fixed user setting of LOGGER level
- Fixed a glob-based issue with `copy_decompress_files`

## [0.7.1]

### Added

- Added an optional MP compatability checker for MP recipes
- Summaries for intermediate ASE optimization steps are now stored in the output schema for VASP and cclib-based recipes when `store_intermediate_results=True`
- Added a `WRITE_PICKLE` setting, which by default, will write out a `.pkl` file containing the result schema to the directory

### Changed

- Updated `ruff` settings
- The Gaussian and ORCA `static_job` routines do a force calculation by default now

### Fixed

- Fixed input file formatting for `orcablocks` in ORCA recipes

### Removed

- Removed the `CHDIR` setting

## [0.7.0]

### Added

- Added a `non_scf_job` for VASP

### Changed

- There are no more `os.chdir` calls to ensure thread safety
- Use `pymatgen.io.ase.MSONAtoms` to make MSONable `Atoms`
- Changed default NEDOS value from 5001 to 3001 for VASP static jobs (10x the default)

### Fixed

- Fixed multithreaded `@task` distribution with VASP and Q-Chem
- Fixed a bug where, with Prefect, the `State` would raise an indexing error when passing around deferred `dict` entries
- Fixed a bug when `job_parameters` and `job_decorators` are both passed to `customize_funcs()`
- Raise a `ValueError` when the user provides `SCRATCH_DIR` or `RESULTS_DIR` as a relative path

## [0.6.10]

### Fixed

- Fixed pickle-ability of the schemas
- Fixed multithreaded `@task` distribution with GULP, Espresso, and common phonon flow recipes
- Fixed concurrency issues with VASP/Q-Chem due to refactoring

### Removed

- Removed the `quacc.schemas.atoms._quacc_sanitize` function

## [0.6.9]

### Added

- Added MP compatability corrections in VASP MP recipes
- Added various phonon recipes for Espresso
- Added various DOS recipes for Espresso

### Fixed

- Fixed a rare edge case where final magmoms would not be moved to initial magmoms of next run in MP VASP recipes

## [0.6.8]

### Added

- Added an option to prevent `os.chdir` calls for multithread safety
- Added a common elastic calculation

### Changed

- Switched to `ruff` for formatting, replacing the need for `black` and `isort`
- Changed VASP double relaxes to be flows and not jobs
- Changed the behavior of `quacc.utils.files.copy_decompress_files`

### Fixed

- Fixed `copy_files` handling with workflow engines
- Fixed MP VASP double relaxes, where the same relaxation was done twice by mistake
- Fixed use of `**calc_kwargs` in MP flow recipes

## [0.6.7]

### Added

- Added a `store_intermediate_results` keyword option to `quacc.runners.ase.run_opt()` to allow for storing of the logfiles in intermediate geometry optimization steps.
- Added support for Pymatgen-based input sets in VASP jobs
- Added an MP meta-GGA VASP static job
- Added MP GGA relax job, MP GGA static job, and MP GGA relax flow
- Added a validity checker on CLI parameters

### Changed

- Changed the default ASE optimizer from `FIRE` to `BFGS` for most recipes
- Changed the VASP `DoubleRelaxSchema` to be consistent between flows
- Refactored VASP and Q-Chem execution commands in custom calculators

### Fixed

- Fixed `dir_name` in VASP output schema
- Fixed auto-detection of the Prefect workflow engine in settings
- Fixed compatability of MP meta-GGA workflow with that in atomate2

## [0.6.6]

### Fixed

- Using environment variables to set a setting to `None` now works as expected
- Overall, more intuitive and robust handling of settings across the various input methods

## [0.6.5]

### Added

- PDOS jobs and flows for Espresso

### Changed

- Modified the Espresso results schema to be DB-compatible
- The `PRIMARY_STORE` setting has changed to `STORE` and is now formatted more intuitively
- Uses 2024 stable release of `black`

### Fixed

- Fixed usage of `MontyStore` as the data store option

### Removed

- Removed the deprecated "q-chem legacy" recipes

## [0.6.4]

### Added

- Added a `supercell_matrix` keyword argument to the phonon recipes.
- More data is now generated, parsed, and stored in phonon workflows, including total DOS and the automatically generated band structure

### Changed

- The `seekpath` dependency is now required for phonon workflows, as reflected in the `quacc[phonons]` optional dependencies
- Changed the `min_length: float | None` keyword argument in phonon flows to `min_lengths: float | tuple[float, float, float] | None` for greater flexibility. The default value is now set to 20.0 instead of 15.0 as well.

### Fixed

- Fixed occasional edge cases where the charge/spin multiplicity checker would raise a `ValueError` in generating the `RunSchema`
- Fixed phonon flow with MACE-MP-0 when `dispersion=True`

## [0.6.3]

### Added

- Added phonon job for MLPs
- Added an ASE relax job recipe for ONETEP
- Added a non-SCF job for Quantum Espresso
- Added a DOS job for Quantum Espresso
- Added a DOS flow for Quantum Espresso

### Changed

- Redesigned the `common_phonon_flow` to accept new keyword arguments that enable symmetry reduction. A pre-relaxation step is now also carried out by default.

### Fixed

- Ensures the "restart" keyword argument is not set when a SciPy optimizer is used
- Fixed the `ONETEP_CMD` setting to be `str` instead of `Path` when used to instantiate the calculator
- Quantum Espresso restarts are now disabled between steps in ASE relaxations
- Various bug fixes for the Espresso `grid_phonon_flow`
- Fixed redundant `Structure` info in the `RunSchema`

## [0.6.2]

### Changed

- The `CREATE_UNIQUE_DIR` setting is now set to `True` by default.
- The temporary directory name and its symlink have been slightly updated to have "tmp-" and "symlink-" at the front of the name instead of the end for easier file navigation.
- Updated the "trajectory" entry in the `OptSchema` to be `list[Atoms]` instead of `list[AtomsSchema]`

### Fixed

- Fixed an occasional race condition that occurs when running concurrent calculations in multi-threaded mode
- The temporary directory made when a `@job` runs now has a name consistent with the folder where the results will ultimately be stored.
- Significant speedup in generating the `OptSchema`

## [0.6.1]

### Added

- Support for ONETEP recipes (@nekkrad)
- New Espresso recipe for ASE external relaxations (@tomdemeyere)

### Fixed

- Fixed bug where autoamtic k-point schemes in VASP would return `kpts` as `list[float]` instead of `list[int]`
- VASP runs now respect the `CHECK_CONVERGENCE` global setting when set to `False`
- Fixed bug where the gamma-point only version of VASP was being called if `kpts` was `None` but `kspacing` was not `None`

### Removed

- Removed the broken TRICs support with Sella
- Removed the `covalent_to_db` function

## [0.6.0]

### Added

- A new `grid_phonon` recipe in Espresso (@tomdemeyere)
- Preliminary support for the Prefect workflow engine, again, but this time without it breaking everything

### Changed

- Raised the default LOGGER level from `WARNING` to `INFO`

### Fixed

- Codes calling Custodian can be used in Jupyter Notebooks
- Fixed an error in the Espresso `phonon_flow` when using the `master` branch of ASE
- Fixed a few erroneous type hints
- Fixed the `typer` depenendecy in `pyproject.toml` to be `typer[all]` like it was supposed to be
- Fixed a bug when passing decorator keyword arguments when using Dask

## [0.5.2]

### Changed

- ORCA and GULP recipes now use a more intuitive and concise `list[str]` input argument format instead of a `dict` format when overriding defaults

### Fixed

- Fixed concurrency issues with Dask subflows

## [0.5.1]

### Added

- Adds a new `ase_relax_job` for ORCA
- Adds a new `relax_job` and `post_processing_job` for Quantum Espresso
- `quacc.wflow_tools.customizers.strip_decorator` and `quacc.wflow_tools.customizers.redecorate` are imported in the base `__init__.py` for easy user access
- The CLI now has _color_

### Changed

- The test suite's SCRATCH_DIR and RESULTS_DIR are now fixed to a given location
- The default Espresso preset has been changed to "sssp_1.3.0_pbe_efficiency"
- To remove calculator defaults entirely, `quacc.Remove` is recommended in place of `None`
- The `quacc.wflow_tools.customizers.strip_decorator` function is recommended instead of calling `.__wrapped__`

### Fixed

- Fixed Dask subflows that were calling `.compute()`
- Fixed various bugs in the Espresso calculator and recipes

## [0.5.0]

### Added

- Created a `quacc.wflow_tools.customizers` module to aid in customizing pre-made recipes.

### Changed

- Overhauled how sub-jobs in recipes can be dynamically modified by the user to increase flexibility.
- Changed default `fmax` for `quacc.recipes.mlp.core.relax_job` to 0.05.
- Renamed the `quacc.utils.dicts.merge_dicts` function to `._recursive_dict_pair_merge` to better reflect its functionality.
- Renamed the `quacc.utils.dicts.merge_several_dicts` function to `.recursive_dict_merge` to better reflect its functionality.

### Fixed

- Increased support of `~/` throughout quacc file handling mechanisms
- Fixed an infinite recursion error when `copy_decompress_files_from_dir` was run in the current working directory.

## [0.4.6]

### Added

- The `WORKFLOW_ENGINE` quacc setting now accepts `None`.
- A `DEBUG` quacc setting as been added.

### Changed

- The way to run complex, dynamic flows has been modified to rely on `functools.partial()` instead of kwargs. See the updated documentation.
- Refactored test suite

## [0.4.5]

### Added

- Added ML interatomic potential recipes

### Changed

- ASE optimization log files and pickle files are written to disk by default
- Deprecated the old Q-Chem recipes and replaced them with the updated versions

### Removed

- Officially drop support of the Prefect workflow engine

## [0.4.4]

### Added

- Added core Quantum ESPRESSO recipes and custom calculator. (@tomdemeyere)
- Added a new function, `quacc.utils.files.copy_decompress_files_from_dir`

### Changed

- The `copy_files` kwarg in most recipes can now include a directory
- Renamed `quacc.utils.files.copy_decompress` to `quacc.utils.files.copy_decompress_files`

### Fixed

- Quacc settings that are paths now have `~/` expanded in most cases

## [0.4.3]

### Added

- Added preliminary support for the `Dask` workflow engine via Dask Delayed and Dask Distributed.

### Changed

- Renamed `CREATE_UNIQUE_WORKDIR` to `CREATE_UNIQUE_DIR` to better reflect its utility.
- The default for the `SCRATCH_DIR` setting is now `None` instead of `~/.quacc_scratch`. In other words, the default is to not use a scratch directory. This should help with onboarding, and the ability to set it as `None` may be broadly of interest. Setting the `SCRATCH_DIR` to a given `Path` will still work as expected.
- Files are no longer recursively _copied_ from `SCRATCH_DIR` to `RESULTS_DIR`. Instead, they are recursively moved. This should speed up I/O operations.

### Fixed

- Fixed a missing `phonopy_kwargs` keyword argument in `quacc.recipes.common.phonons`

## [0.4.2]

### Added

- Added a Jenkins-based test suite that runs tests on HPC resources without mocking for Gaussian, GULP, ORCA, and VASP (minimal)
- Added a TBLite phonon recipe

### Changed

- Changed the `auto_kpts` kwarg in the `Vasp` calculator to `pmg_kpts`
- Internal refactoring of recipes to have a separate `_base.py` module when appropriate
- Removed the unnecessary `Atoms` arg from the `calc_setup` function

### Fixed

- Fixed slow initial import (3 s --> 1 s)
- Fixed a few broken type hints
- Fixed functional and basis set strings in Gaussian recipes
- Uses number of physical cores instead of logical cores as default for molecular DFT recipes

## [0.4.1]

### Changed

- Switched to using the PyPI release of NewtonNet (1.1).
- NewtonNet recipes don't run a Hessian calculation by default unless needed

### Fixed

- Fixed circular import issue when running Q-Chem calculations.

### Removed

- Removed unsupported `qchem_internal_relax_job`

## [0.4.0]

### Added

- Added `quacc.recipes.common`, including `quacc.recipes.common.slabs`, `quacc.recipes.common.defects`, and `quacc.recipes.common.phonons`
- Added phonopy schema in `quacc.schemas.phonons`
- Added EMT phonon workflow

### Changed

- The method for specifying swaps to the default calculator arguments in recipes has been overhauled. In place of the previous `calc_swaps: dict` approach, additional parameters can be specified via the `**kwargs`. In practice, this means in recipes you can do `scf = "diis", max_steps=100` instead of `calc_swaps={"scf":"diis", "max_steps":100}`, for instance.
- Moved `quacc.runners.calc` to `quacc.runners.ase`
- Moved `quacc.runners.prep` to `quacc.schemas.prep`
- Reduced code duplication across complex flows

## [0.3.13]

### Fixed

- Fixed support for the most recent version of ASE as of 11/2/2023

## [0.3.12]

### Added

- Added more type hints for input keyword arguments
- Added the `quacc info` command-line argument for error reporting

### Changed

- Consolidated VASP INCAR co-pilot settings
- Internal refactoring of the Q-Chem and VASP calculators

### Fixed

- All `Path`-based settings have `.expanduser()` applied

## [0.3.11]

### Changed

- Improved error handling

## [0.3.10]

### Changed

- DFTB+ `MaxSccIterations` set to 200 by default
- SCC errors in DFTB+ relaxations will be reported with higher priority than a relaxation error

## [0.3.9]

### Changed

- Changed prefix of scratch directories to have the datetime in it for easier debugging

### Fixed

- DFTB+ recipes now won't crash when `kpts=None` for structures with PBCs

## [0.3.8]

### Changed

- Changed minimum version of Parsl

## [0.3.7]

### Added

- Added type-hinting for schemas

### Changed

- Recipes now take `Atoms` instead of `Atoms | dict` as input
- Recipes no longer require the use of `fetch_atoms`
- Standardized schema fields

### Removed

- Removed the `fetch_atoms` function

## [0.3.6]

### Fixed

- Fixed VASP recipes to always respect `calc_swaps`.
- Fixed setting multiple cores in Custodian for Q-Chem runs.

## [0.3.5]

### Added

- Added a new `VibThermoSchema` that merges the `VibSchema` and `ThermoSchema` as a convenience

### Changed

- The output of recies no longer automatically removes blank lists/dicts/sets to maintain a consistent schema.
- The tblite `freq_job` and lj `freq_job` now use `VibThermoSchema` as the output
- Changed default `SCRATCH_DIR` from `Path.cwd() / ".scratch"` to `Path("~/.scratch")`

## [0.3.4]

### Added

- Added a new documentation section for worked examples on HPC.

### Changed

- Updated the minimum required versions for Pymatgen and emmet-core to reflect Pydantic 2 update.
- Added `symprec=1e-8` to the default parameters of VASP relaxation jobs.
- VASP bulk recipes now use "BulkSet" as the default preset instead of `None`.
- VASP slab recipes now use "SlabSet" as the default preset instead of `None`.

## [0.3.3]

### Fixed

- Fixed pip version conflict when installing Covalent dependencies.

## [0.3.2]

### Changed

- Migration to Pydantic 2 is complete, along with the corresponding dependencies.

## [0.3.1]

### Changed

- Pydantic field type validation has been improved.
- Moved `quacc.utils.atoms`/`.slabs`/`.defects` into `quacc.atoms.core`/`.slabs`/`.defects`
- Moved `quacc.custodian` to `quacc.calculators.custodian`
- Moved `quacc.utils.thermo.ideal_gas` to `quacc.builders.thermo.run_ideal_gas`
- Renamed `quacc.schemas.ase.summarize_thermo` to `quacc.schemas.ase.summarize_ideal_gas_thermo`

## [0.3.0]

### Changed

- Changed default `SCRATCH_DIR` from `/tmp` to `Path.cwd() / .scratch`
- Refactored decorator handling to be more concise
- Renamed `[optimizers]` extras to `[sella]`
- Moved `quacc.utils.wflows` into `quacc.wflow_tools.decorators` and `quacc.wflow_tools.prefect`
- Moved `quacc.utils.db` into `quacc.wflow_tools.db`
- Moved `quacc.utils.calc` to `quacc.runners.ase`
- Moved `quacc.presets` to `quacc.calculators.presets`

### Fixed

- Fixed parsing of `RESULTS_DIR` and `SCRATCH_DIR` paths when they contain `~`
- Symlinks are no longer created if `RESULTS_DIR == SCRATCH_DIR` since this is redundant
- If `RESULTS_DIR` or `SCRATCH_DIR` are not present, they will be automatically made

## [0.2.8]

### Changed

- Decorators are now applied at import time rather than at function-call time.

### Fixed

- Fixed compatibility with FireWorks.
- Fixed I/O issue on Windows and NFS file systems where Sella optimizations would crash.

## [0.2.7]

### Added

- Added a `freq_job` recipe in Q-Chem (@samblau)
- Added support for TRICs in Sella calculations (@samblau)

### Changed

- Refactored all recipes to prevent code duplication
- Set `LREAL = False` in VASP `BulkSet.yaml`

## [0.2.6]

### Added

- Add support for `Path` objects everywhere possible.

### Changed

- Charge and spin multiplicity are now required arguments in molecular DFT calculators.
- Slab recipes now use `make_slabs_from_bulk` instead of `make_max_slabs_from_bulk`
- Use the `logging` module when warnings do not need to be immediately addressed.
- Functions are no longer used as kwargs in recipes to help with (de)serialization in certain workflow engines.

### Removed

- Removed `make_max_slabs_from_bulk` function.

## [0.2.5]

### Added

- Added support for the Redun workflow engine.
- Added a simple CLI for (un)setting YAML config parameters.

### Changed

- Internal refactoring of the `Vasp` calculator.

### Removed

- Removed the demonstration Jobflow EMT slab recipe.

## [0.2.4]

### Changed

- Updated VASP co-pilot rules and `BulkSet.yaml` in accordance with recent MP benchmarking (#849).
- Moved `fetch_atoms` to `quacc.schemas`.

### Fixed

- VASP: Fixed a scenario where SIGMA was set to 0.05 if the user provided SIGMA > 0.05. This was supposed to happen when ISMEAR = 0 but was previously done when ISMEAR = -5, which is not influenced by SIGMA.
- Fixed `mp_metagga_relax_flow` to use a `#!Python @flow` decorator instead of `#!Python @job`
- Fixed the Q-Chem Quasi-IRC job to run as one `#!Python @job` instead of two.

## [0.2.3]

### Added

- Added new defect EMT workflows (@rwexler)
- Added new defect utilities (@rwexler)
- Added a custom Q-Chem calculator based on Pymatgen and Custodian. (@samblau)
- Added Q-chem core recipes. (@samblau)
- Added the ability to pass option `run_kwargs` to the `.run()` method of the ASE optimizers.

### Changed

- Removed the need to call `ct.dispatch` when launching Covalent workflows.
- Renamed `quacc.util` to `quacc.utils`
- Refactored and standardized the NewtonNet recipes to match the other recipes

### Fixed

- The `WORKFLOW_ENGINE` setting can now be set dynamically, as expected.

## [0.2.2]

### Changed

- Changed package handling in `pyproject.toml` to better handle pip installs.

## [0.2.1]

### Added

- Added NewtonNet recipes and better sella support (@kumaranu)

### Changed

- Standardized `relax_cell` to be `False` by default for all recipes.
- Update the default `SIGMA` and `ISMEAR` in `MPScanSet` to match the new values to be used in Atomate2.

### Fixed

- Fixed a bug on Windows where the trajectory file would not be closed after a relaxation, causing permission errors.

### Removed

- Removed atomate2 as a dependency.
- Removed experimental Prefect support.

## [0.2.0]

### Added

- Added a quacc global setting, `WORKFLOW_ENGINE`, to set the workflow manager.
- Added support for the new `covalent-hpc-plugin` in `pyproject.toml`.

### Changed

- Quacc recipes are now decorated with generic `#!Python @job`, `#!Python @subflow`, or `#!Python @flow` decorators to be workflow engine-agnostic.
- Covalent is now an optional dependency to allow the base `quacc` package to be dependency-light.
- Default VASP pseudopotentials changed to `setups_pbe54.yaml`.
- Changed `quacc.recipes.emt.jobflow` and `quacc.recipes.emt.prefect` to `quacc.recipes.emt._jobflow` and `quacc.recipes.emt._prefect`

### Fixed

- Set `LMAXMIX` based on the `Z` value, not the s/p/d/f-block type.
- Do not set automatically `LMAXTAU` to 8 for f-containing elements in `Vasp` calculator.

### Removed

- Removed `quacc.recipes.emt.parsl` since it is now obsolete.
- Removed `quacc config` command-line option.

## [0.1.3]

### Added

- Added a `PRIMARY_STORE` quacc setting that, when specified, will automatically store all results in the specified Maggma store.

### Changed

- The trajectory is now stored in `quacc.schemas.cclib.summarize_run`.
- By default, results are now stored in a fixed `RESULTS_DIR`, which defaults to the current working directory.

### Fixed

- Fix path-related issues when running in local multi-threaded mode.
- Psi4 recipes now use `uks` for unrestricted calculations instead of `uhf`.

## [0.1.2]

### Added

- Added support for Prefect.
- Added `quacc.wflow_tools` module.

### Changed

- Made slab-related kwargs more consistent, such as by changing `slab_relax_electron`/`slab_relax_app` to just `slab_relax` regardless of workflow manager.

## [0.1.1]

### Added

- Added this `CHANGELOG.md` file.
- Added the `quacc.recipes.emt.parsl` module.
- Added a CLI for `quacc` along with a `quacc config` option to configure Covalent appropriately upon install.
- Added generic type hints for schemas.
- Added a `CREATE_UNIQUE_DIR` global setting to have quacc automatically make a unique working directory for each calculation.
- Added `CHECK_CONVERGENCE` to global settings.

### Changed

- The `quacc` directory is now found in a `src` basefolder.
- All recipes now support the `Atoms` object being passed in as an `AtomsSchema`.
- The `slab_relax_job` kwarg in `recipes.emt.slabs` and `recipes.vasp.slabs` workflows can no longer be set to `None`, as there are few situations where this would be desired.
- Class-based recipes have been converted to functions since they don't save state or have inheritance.

### Docs

- Switched the docs from Furo to Material for MkDocs.
- Expanded upon Parsl documentation.
- Modified tutorials and added example configs for Slurm.

### Fixed

- Temporary directories are cleaned up after the run is completed.

### Removed

- Removed `quacc.recipes.vasp.jobflow` module to prioritize Covalent and Parsl.

## [0.1.0]

See https://github.com/quantum-accelerators/quacc/releases/tag/v0.1.0 for more details.

## [0.0.6]

See https://github.com/quantum-accelerators/quacc/releases/tag/v0.0.6 for more details.

## [0.0.5]

See https://github.com/quantum-accelerators/quacc/releases/tag/v0.0.5 for more details.

## [0.0.4]

See https://github.com/quantum-accelerators/quacc/releases/tag/v0.0.4 for more details.

## [0.0.3]

See https://github.com/quantum-accelerators/quacc/releases/tag/v0.0.3 for more details.

## [0.0.2]

See https://github.com/quantum-accelerators/quacc/releases/tag/v0.0.2 for more details.

## [0.0.1]

See https://github.com/quantum-accelerators/quacc/releases/tag/v0.0.1 for more details.
