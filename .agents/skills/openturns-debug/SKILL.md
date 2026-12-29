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
When a Python test crashes, run gdb on the configured interpreter and installed module:
```sh
prefix=$(sed -n 's/^CMAKE_INSTALL_PREFIX:PATH=//p' build/CMakeCache.txt)
module=$(sed -n 's/^OPENTURNS_PYTHON_MODULE_PATH:STRING=//p' build/CMakeCache.txt)
libdir=$(sed -n 's/^OPENTURNS_LIBRARY_PATH:[A-Z]*=//p' build/CMakeCache.txt)
destdir=$(sed -n 's/^INSTALL_DESTDIR:[A-Z]*=//p' build/CMakeCache.txt)
py=$(sed -n 's/^_Python_EXECUTABLE:INTERNAL=//p' build/CMakeCache.txt)
case "$module" in /*|[A-Za-z]:[\\/]*) site="$destdir$module" ;; *) site="$destdir$prefix/$module" ;; esac
case "$libdir" in /*|[A-Za-z]:[\\/]*) libdir="$destdir$libdir" ;; *) libdir="$destdir$prefix/$libdir" ;; esac
test -f "$site/openturns/__init__.py" || { echo "No openturns package under $site" >&2; exit 1; }
PYTHONPATH="$site${PYTHONPATH:+:$PYTHONPATH}" \
  LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  gdb -q -batch -ex run -ex bt --args "$py" ./python/test/t_Axial_std.py
```
Do not use `lib*/python3.*` globs or `/usr/bin/python3`; check that `openturns`
resolves under `$site/openturns` instead of another installation.

### Import succeeds, the first C++ call segfaults
Exit code 139 at the first call after a successful import suggests an
interpreter/ABI mismatch: extensions built for another Python minor version
import and crash later. Compare `sys.version_info[:2]` and the resolved
`openturns.__file__` under the failing environment with the configured
interpreter; `-X faulthandler` gives a Python-level stack.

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
