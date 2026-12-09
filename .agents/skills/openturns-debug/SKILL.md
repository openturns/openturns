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
module=$(sed -n 's/^OPENTURNS_PYTHON_MODULE_PATH:STRING=//p' build/CMakeCache.txt)
site="$PWD/build/install/$module"
py=$(sed -n 's/^_Python_EXECUTABLE:INTERNAL=//p' build/CMakeCache.txt)
PYTHONPATH="$site" gdb -q -batch -ex run -ex bt --args "$py" ./python/test/t_Axial_std.py
```

Read both values from the configure step instead of guessing them: the module
path is the one CMake installs into (it follows `CMAKE_INSTALL_LIBDIR`, so it
can be `lib64/`, `lib/`, `Lib/` or a custom value), and `Python_EXECUTABLE` is
the interpreter CMake found, possibly a virtualenv. A glob such as
`build/install/lib*/python3.*/site-packages` joins several matches into one
invalid `PYTHONPATH` entry and matches nothing on a non-standard layout.

### Import succeeds, the first C++ call segfaults
An exit code 139 at the first Python-to-C++ call, with plain `import openturns`
succeeding, is an interpreter/ABI mismatch, not a bug in the class. The
extensions built for one minor version carry no ABI tag, so another version
imports them and crashes later. Check both before debugging anything else:

```sh
site="$PWD/build/install/$(sed -n 's/^OPENTURNS_PYTHON_MODULE_PATH:STRING=//p' build/CMakeCache.txt)"
py=$(sed -n 's/^_Python_EXECUTABLE:INTERNAL=//p' build/CMakeCache.txt)
PYTHONPATH="$site" "$py" -c "import openturns, sys; print(sys.version.split()[0], openturns.__file__)"
```

Use the same interpreter and the same `PYTHONPATH` as the failing command. The
printed version must be the `pythonX.Y` of the install path, and the
`ot.__file__` line must start with the `$site` that was just set; otherwise the
import came from another OpenTURNS — a conda environment, a virtualenv or a
system package silently satisfies `import openturns`.
`python3 -X faulthandler` turns the silent abort into a Python-level stack,
which locates the first C++ object if the versions still match.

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
