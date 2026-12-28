# Calculator Setup

!!! Tip "Start Simple"

    Just getting started? Try using the EMT or LJ recipes before worrying about setting up one of the calculators below.

Here, we outline how to ensure that quacc can run the quantum chemistry package of your choosing. You only need to follow the instructions for the code(s) you intend to use.

## DFTB+

If you plan to use DFTB+ with quacc, you will need to install the code as follows:

```bash
conda install -c conda-forge dftbplus
```

## EMT

No setup needed!

## FHI-aims

To use quacc with FHI-aims, you will first need to obtain and compile FHI-aims, as described on the [official website](https://fhi-aims.org/get-the-code). Then you will need to define several settings, as described in the section on ["Modifying Quacc Settings"](../user/settings/settings.md), such as by defining the following environment variables in your `~/.bashrc`:

```bash
export QUACC_AIMS_BIN="/path/to/aims.x"
export QUACC_AIMS_PARALLEL_CMD="mpirun -np 4"
export QUACC_AIMS_SPECIES_DEFAULTS="/path/to/FHIaims/species_defaults/defaults_2020"
```

The `AIMS_BIN` setting is the path to the FHI-aims executable (or the name of the executable if it is already in your `PATH`). The default is `aims.x`.

The `AIMS_PARALLEL_CMD` setting tells quacc how to parallelize FHI-aims. Note that it does not include the executable. If left unset, FHI-aims will be run in serial.

The `AIMS_SPECIES_DEFAULTS` setting should point to a specific set of species defaults that ships with FHI-aims (e.g. `defaults_2020`), which itself contains the `light`, `intermediate`, `tight`, and `really_tight` subdirectories. The quacc recipes select the appropriate subdirectory via the `species_defaults` keyword argument, so you should not include it in this path.

## Gaussian

To use quacc with Gaussian, you will need to define the `GAUSSIAN_CMD` setting to be the path of the Gaussian executable (or the name of the executable if it is already in your `PATH`). This can be done as described in the section on ["Modifying Quacc Settings"](../user/settings/settings.md), such as by defining the following environment variable:

```bash
export QUACC_GAUSSIAN_CMD="/path/to/g16"
```

## GULP

To use quacc with GULP, you will need to download and compile GULP 6.2+ [per the official manual](https://gulp.curtin.edu.au/download.html). Then you will define the `GULP_CMD` setting to be the path of the GULP executable and the `GULP_LIB` setting to be the path to the GULP force field library. This can be done as described in the section on ["Modifying Quacc Settings"](../user/settings/settings.md), such as by defining the following environment variables in your `~/.bashrc`:

```bash
export QUACC_GULP_CMD="/path/to/gulp"
export QUACC_GULP_LIB="/path/to/gulp-#.#.#/Libraries"
```

??? Tip "Receive a Compilation Error?"

    If you receive an error upon compilation, you likely are using an old version of gfortran. Try `./mkgulp_old_gfortran` instead of `./mkgulp` in the `Src` directory.

## Lennard Jones

No setup needed!

## Foundation MLIPs

Several pre-trained "foundation" machine-learned interatomic potentials (MLIPs) are natively supported in quacc. Quacc supports all MLIPs provided by [rootstock](https://github.com/Garden-AI/rootstock), [matcalc](https://github.com/materialyzeai/matcalc/tree/main#supported-foundation-potentials), and [FAIR-Chem](https://github.com/FAIR-Chem/fairchem).

To use these potentials, you will need to install the corresponding packages:

```bash
pip install quacc[mlip]
```

The growing string method recipe, [quacc.recipes.mlip.gsm.gsm_job][], additionally requires [pyGSM](https://github.com/ZimmermanGroup/pyGSM). pyGSM is not on PyPI (the `pygsm` package on PyPI is unrelated), and its package metadata requires `xtb`, which quacc does not use and which often fails to build. Install pyGSM from GitHub without its dependencies, and then install the ones it imports:

```bash
pip install --no-deps "pyGSM @ git+https://github.com/SynLab-OCSA/pyGSM.git@1b5a9b452ef6699bd09645d69253b9fc3039e186"
pip install networkx six
```

pyGSM's `master` branch does not yet run with NumPy 2.3 or later, so until [pyGSM#72](https://github.com/ZimmermanGroup/pyGSM/pull/72), which adds NumPy 2 support, is merged, the recipe needs the commit from that pull request shown above.

## ONETEP

If you plan on using ONETEP with quacc, you will need to obtain and install ONETEP. This can be done as described in the [How to Get Onetep](https://onetep.org/code/) section of the software documentation.

At minimum, you will need to define and set `ONETEP_CMD` to be the full path to your ONETEP binary. You can also specify the `ONETEP_PP_PATH` to be the path to the pseudopotentials. This can be done as described in the section on ["Modifying Quacc Settings"](../user/settings/settings.md).

An example is provided below on how to define the commands in your `~/.bashrc`:

```bash
export ONETEP_CMD="/path/to/onetep/binary"
export ONETEP_PP_PATH="/path/to/my/pseudos"
```

## ORCA

To use quacc with ORCA, you will need to define the `ORCA_CMD` setting to be the full, absolute path to your ORCA executable. This can be done as described in the section on ["Modifying Quacc Settings"](../user/settings/settings.md), such as by defining the following environment variable in your `~/.bashrc`:

```bash
export QUACC_ORCA_CMD="/path/to/orca/orca"
```

## Psi4

If you plan to use Psi4 with quacc, you will need to install it prior to use. This can be done as follows:

```bash
conda install -n base conda-libmamba-solver
conda install psi4 -c conda-forge --solver libmamba
```

## Q-Chem

If you plan to use Q-Chem with Quacc, you will need to install `openbabel`. This can be done as follows:

```bash
conda install -c conda-forge openbabel
```

## Quantum ESPRESSO

To use quacc with Quantum ESPRESSO, you will first need to download and install [Quantum ESPRESSO](https://www.quantum-espresso.org/). This can be most easily down as follows:

```bash
conda install -c conda-forge qe
```

You will also need to download the relevant [pseudopotentials](https://www.materialscloud.org/discover/sssp/table/efficiency).

Finally, you will need to define multiple environment variables. This can be done as described in the section on ["Modifying Quacc Settings"](../user/settings/settings.md).

At minimum, you should define the `ESPRESSO_PSEUDO` setting:

```bash
export QUACC_ESPRESSO_PSEUDO="/path/to/pseudopotentials"
```

The various ESPRESSO binaries should be present in your `PATH`, or you should modify the `ESPRESSO_BIN_PATHS` quacc setting accordingly.

## TBLite

If you plan to use TBLite with quacc, you will need to install the tblite interface with ASE support.

=== "Conda"

    ```bash
    conda install -c conda-forge tblite-python
    ```

=== "Pip"

    ```bash
    pip install quacc[tblite] # only on Linux
    ```

Refer to the [TBLite documentation](https://tblite.readthedocs.io/en/latest/tutorial/parallel.html) for details on how to parallelize calculations and adjust the memory limits.

## VASP

To use quacc with VASP, you will need to define several environment variables, as described in the section on ["Modifying Quacc Settings"](../user/settings/settings.md). The most important are listed below:

```bash
export QUACC_VASP_PARALLEL_CMD="srun -N 2 --ntasks-per-node 24"
export QUACC_VASP_PP_PATH="/path/to/POTCARs"
export QUACC_VASP_PP_VERSION="64"
```

The `VASP_PARALLEL_CMD` setting tells Custodian and/or ASE how to parallelize VASP. Note that it does not include the executable.

The `VASP_PP_PATH` setting should be defined as described in the [ASE documentation](https://wiki.fysik.dtu.dk/ase/ase/calculators/vasp.html#pseudopotentials) such that it is a directory containing each VASP pseudopotential folder. Similarly, the `VASP_PP_VERSION` setting defines the default version of the pseudopotentials to use if none is specified in a chosen recipe.

Additional settings can be specified as well, such as the name of the VASP executables if they differ from the default values (i.e. `vasp_std`, `vasp_gam`).
