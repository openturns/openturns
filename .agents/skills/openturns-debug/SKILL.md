---
name: openturns-debug
description: 'Debugging guidelines.'
---

# Debugging OpenTURNS

## When to use
- A test crashes without exploitable exception message, like: `563 - pyinstallcheck_Study_std (Subprocess aborted)`
- A C++ test segfaults or a Python script aborts inside the C++/SWIG layer.

## Build flags
- Reproduce with symbols: configure with the `linux-debug` preset (`CMAKE_BUILD_TYPE=RelWithDebInfo`, see `CMakePresets.json`) before running gdb or valgrind.

## Python
When a Python test crashes one can run gdb on the Python interpreter to retrieve the stack:
```sh
PYTHONPATH=$PWD/build/install/lib/python3.*/site-packages gdb -q -batch -ex run -ex bt --args /usr/bin/python3 ./python/test/t_Axial_std.py
```

### Import succeeds, the first C++ call segfaults
An exit code 139 at the first Python-to-C++ call, with plain `import openturns`
succeeding, is an interpreter/ABI mismatch, not a bug in the class. The
extensions built for one minor version carry no ABI tag, so another version
imports them and crashes later. Check both before debugging anything else:

```sh
python3 --version
python3 -c "import openturns; print(openturns.__file__)"
```

The `python3.X` directory of the printed path must match `python3 --version`,
and `/usr/bin/python3` must be the interpreter that owns the install. A conda
environment, a virtualenv or a newer system Python silently satisfies the
import. `python3 -X faulthandler` turns the silent abort into a Python-level
stack, which locates the first C++ object if the versions still match.

## C++
C++ test binaries live under `build/lib/test/` after `cmake --build build --target tests`:
```sh
gdb -q -batch -ex run -ex bt --args ./build/lib/test/t_ResourceMap_std
```

## Memory errors
- For out-of-bounds access or uninitialized values, run the same gdb command under valgrind from a CI-equivalent container (see the `openturns-ci-repro` skill).

## SWIG parse errors
`Syntax error in input(1)` on `class OT_API MyClass` or on `CLASSNAME` does not
mean the header is wrong: it means the class `.i` was preprocessed alone.
`CLASSNAME` is defined in `Object.hxx`, which the family module `.i` parses
through `%import base_module.i` before the class. Run SWIG on the module `.i`
(see `openturns-new-class`), with the install's include paths and
`-DSWIG_TYPE_TABLE=pyproba`. `Unrecognized option` for `-include`,
`-preinclude`, `-OT_API=` or similar means the option does not exist; do not
work around it by redefining the macros.
