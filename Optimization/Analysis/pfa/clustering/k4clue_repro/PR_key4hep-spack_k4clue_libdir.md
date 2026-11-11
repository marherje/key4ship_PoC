**Repository:** key4hep/key4hep-spack, branch `k4clue-install-libdir`
(patch: `0001-k4clue-install-the-libraries-in-lib.patch`, one line in `packages/k4clue/package.py`)

**Title:** k4clue: install the libraries in lib, like the other Key4hep packages

BEGINRELEASENOTES
- k4clue: install the libraries in `lib` (`CMAKE_INSTALL_LIBDIR=lib`), so that `ClueGaudiAlgorithmWrapper*` are found by `k4run` again.
ENDRELEASENOTES

### Problem

Since #648 the k4clue recipe only puts `<prefix>/lib` on `LD_LIBRARY_PATH`. #515 had added
`<prefix>/lib64` too, for key4hep/k4Clue#46. k4Clue includes `GNUInstallDirs`, so on EL9 it
installs `libClueGaudiAlgorithmWrapper.so`, `k4CLUE.components` and `k4CLUE.confdb` in
`<prefix>/lib64`, and `lib` holds only `cmake/`:

```
k4clue/01-00-09-nf265e/lib64/   (release 2026-02-01)
k4clue/01-01-00-ovdmzt/lib64/   (release 2026-04-08)
```

After `source /cvmfs/sw.hsf.org/key4hep/setup.sh -r 2026-04-08`:

- `from Configurables import ClueGaudiAlgorithmWrapper3D` fails with `cannot import name ...`, because the confdb in `lib64` is not scanned;
- importing it from `k4clue.ClueGaudiAlgorithmWrapperConf` gets further, but the job stops with
  `Algorithm of type ClueGaudiAlgorithmWrapper3D is unknown (No factory available)`.

### Fix

Set `CMAKE_INSTALL_LIBDIR=lib` in `cmake_args`, as k4reccalorimeter, k4gaudipandora, k4reco,
k4rectracker, k4marlinwrapper and others already do. Gaudi's `gaudi_add_module` installs the
module, its `.components` and its `.confdb` under `CMAKE_INSTALL_LIBDIR`
(`GAUDI_INSTALL_PLUGINDIR` defaults to it), so everything lands in `<prefix>/lib`, which
`setup_run_environment` already prepends. The alternative would be to add `prefix.lib64` back to
`setup_run_environment`; this keeps k4clue in line with the other recipes instead.

### How it was found

The 3D-clustering studies of the SHiP SND (key4ship), which run k4CLUE's `ClueGaudiAlgorithmWrapper3D`
on the 2026-02-01 release. The workaround used meanwhile is to prepend
`<k4clue prefix>/lib64` to `LD_LIBRARY_PATH`.
