# Transferring Files

## Local File Transfers

### Transfers from a Known File Location

Sometimes, you may want to transfer files between jobs. Many recipes within quacc take an optional keyword argument, `copy_files` for this purpose.

The `copy_files` keyword argument takes a list of file-transfer specifications. Each specification contains a `source` directory and the `filenames` to copy and decompress into the runtime directory:

```python
from ase.build import bulk
from quacc.recipes.vasp.core import relax_job

relax_job(atoms, copy_files=[{"source": "/my/folder", "filenames": "*"}])
```

For instance, if you have the files `CHGCAR.gz` and `WAVECAR.gz` stored in `/my/folder`, you can select them as follows:

```python
from ase.build import bulk
from quacc.recipes.vasp.core import relax_job

atoms = bulk("Cu")
relax_job(
    atoms,
    copy_files=[{"source": "/my/folder", "filenames": ["CHGCAR.gz", "WAVECAR.gz"]}],
)
```

You can also copy a specific file from a directory while retaining the directory structure. This example copies `/my/folder/CHGCAR.gz` and decompresses it to `folder/CHGCAR` in the calculation's working directory.

```python
relax_job(atoms, copy_files=[{"source": "/my", "filenames": ["folder/CHGCAR.gz"]}])
```

!!! Tip "Glob Patterns"

    The `copy_files` keyword argument supports [glob patterns](https://docs.python.org/3/library/pathlib.html#pathlib.Path.glob) for the filenames, such as `WAVECAR*` to copy all files that start with `WAVECAR` from the source.

### Transfers Between Jobs

A job's working directory may only be known at runtime. In this example, `lcharg=True` tells the relaxation to write the charge density. The static job uses the relaxation's `dir_name` to copy and decompress `CHGCAR.gz`.

```python
from ase.build import bulk
from quacc.recipes.vasp.core import relax_job, static_job

atoms = bulk("Cu")
results1 = relax_job(atoms, lcharg=True)
static_job(
    results1["atoms"],
    copy_files=[{"source": results1["dir_name"], "filenames": ["CHGCAR.gz"]}],
)
```

## Non-Local File Transfers

If using quacc across distributed computing environments, there may not be a guarantee that the file you wish to transfer is even on the same machine as your current job. In this scenario, the best approach is to create a dedicated file staging area on your machine of choice where you can store files you wish to transfer.

For instance, if using a job scheduler like Slurm, you could have a step in your job script that copies files (e.g. via `scp`) from a remote location to a local staging area. Then, you can use the `copy_files` keyword argument to copy the files from the staging area to the calculation's working directory.

Alternatively, several of the supported workflow managers have built-in options to enable file staging.
