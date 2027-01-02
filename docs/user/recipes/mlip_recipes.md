# MLIP-Compatible Recipes

Several popular datasets used to train machine-learned interatomic potentials (MLIPs) were built from large collections of DFT calculations run with a specific, fixed set of computational settings. To let users generate additional data that is consistent with one of these datasets (e.g. to extend a dataset or build an internally-consistent benchmark without introducing methodological drift), quacc ships a set of recipes that reproduce those settings.

!!! Note

    While these recipes aim to reproduce the settings of each dataset, you should still manually confirm that the resulting calculator settings are consistent with the source dataset for good measure.

## Supported Datasets

| Dataset | Recipe | Extra Dependencies |
|---|---|---|
| [OC20](https://doi.org/10.1021/acscatal.0c04525) | [quacc.recipes.vasp.fairchem.oc20_static_job][] | `quacc[fairchem]` |
| [OC22](https://doi.org/10.1021/acscatal.2c05426) | [quacc.recipes.vasp.fairchem.oc22_static_job][] | none |
| [OC25](https://arxiv.org/abs/2509.17862v1) | [quacc.recipes.vasp.fairchem.oc25_static_job][] | `quacc[fairchem]` |
| [OMat24](https://www.nature.com/articles/s43588-026-00996-w) | [quacc.recipes.vasp.fairchem.omat_static_job][] | `quacc[fairchem]` |
| [OMC25](https://www.nature.com/articles/s41597-026-06628-2) | [quacc.recipes.vasp.fairchem.omc_static_job][] | `quacc[atomate2]` |
| [OMol25](https://arxiv.org/abs/2505.08762) | [quacc.recipes.orca.fairchem.omol_static_job][] | `quacc[fairchem]` |
| [ODAC23](https://doi.org/10.1021/acscentsci.3c01629) | [quacc.recipes.vasp.fairchem.odac_static_job][] | none |
| [ODAC25](https://doi.org/10.1038/s44286-026-00445-5) | [quacc.recipes.vasp.fairchem.odac_static_job][] with `use_odac25_kpts=True` | none |
| [AQCat25](https://www.nature.com/articles/s41524-026-02099-6) | [quacc.recipes.vasp.aqcat.aqcat25_static_job][] | none |
| [MPtrj](https://www.nature.com/articles/s42256-023-00716-3) | [quacc.recipes.vasp.mp_legacy.mp_relax_set_job][] | none |
| [WBM](https://www.nature.com/articles/s41524-020-00481-6) / [sAlex](https://matbench-discovery.materialsproject.org/data/salex) / [MatterSim](https://arxiv.org/abs/2405.04967) | [quacc.recipes.vasp.mp_legacy.mp_relax_set_job][] with `use_mp_potcars=False` | none |
| [MatPES](https://arxiv.org/abs/2503.04070) | [quacc.recipes.vasp.matpes.matpes_static_job][] | `quacc[atomate2]` |
| [MP-ALOE](https://www.nature.com/articles/s41524-025-01834-9) | [quacc.recipes.vasp.mp_aloe.mp_aloe_static_job][] | none |
| [uMOF](https://arxiv.org/abs/2608.28100) | [quacc.recipes.vasp.umof.umof_static_job][] | `quacc[atomate2]` |
| [MAD-2](https://arxiv.org/abs/2603.02089v5) | [quacc.recipes.aims.mad.static_job][] | none |

## A Representative Example

```python
from ase.build import bulk
from quacc.recipes.vasp.fairchem import omat_static_job

# Make an Atoms object of a bulk Cu structure
atoms = bulk("Cu")

# Run a static calculation with OMat24-compatible VASP settings
result = omat_static_job(atoms)
print(result)
```

For the VASP and FHI-aims recipes, you can override any of the default calculator settings by passing additional keyword arguments:

```python
result = omat_static_job(atoms, encut=600)
```

The ORCA calculator does not take individual settings as keyword arguments, so [quacc.recipes.orca.fairchem.omol_static_job][] instead accepts `orcasimpleinput` and `orcablocks` lists, which are merged into the OMol25 defaults. Put a `#` in front of an entry to remove it from the defaults:

```python
from ase.build import molecule
from quacc.recipes.orca.fairchem import omol_static_job

result = omol_static_job(
    molecule("H2O"), orcasimpleinput=["VeryTightSCF", "#NormalConv"]
)
```
