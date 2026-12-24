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
prefix=$(sed -n 's/^CMAKE_INSTALL_PREFIX:PATH=//p' build/CMakeCache.txt)
case "$module" in
  /*|[A-Za-z]:[\\/]*) site="$module" ;;
  *)                  site="$prefix/$module" ;;
esac
# A packaged build is staged: ctest prepends INSTALL_DESTDIR to the module path.
# The entry is UNINITIALIZED when -DINSTALL_DESTDIR=... is given without a type.
destdir=$(sed -n 's/^INSTALL_DESTDIR:[A-Z]*=//p' build/CMakeCache.txt)
site="$destdir$site"
# The distro builds skip the RPATH: point the staged extension at the staged libOT.
libdir=$(sed -n 's/^OPENTURNS_LIBRARY_PATH:[A-Z]*=//p' build/CMakeCache.txt)
case "$libdir" in
  /*|[A-Za-z]:[\\/]*) ;;
  *)                  libdir="$prefix/$libdir" ;;
esac
libdir="$destdir$libdir"
py=$(sed -n 's/^_Python_EXECUTABLE:INTERNAL=//p' build/CMakeCache.txt)
if PYTHONPATH="$site" \
   LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
   "$py" - "$site" <<'PY'
import importlib.util
import os
import sys
site = os.path.realpath(sys.argv[1])
package = os.path.join(site, "openturns")
spec = importlib.util.find_spec("openturns")
if spec is None or spec.origin is None:
    sys.exit("openturns not found, expected " + package)
module = os.path.realpath(spec.origin)
try:
    inside = os.path.commonpath([module, package]) == package
except ValueError:  # different drives on Windows
    inside = False
if not inside:
    sys.exit("openturns resolved from " + module + ", not from " + package)
PY
then
  PYTHONPATH="$site" \
  LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  gdb -q -batch -ex run -ex bt --args "$py" ./python/test/t_Axial_std.py
fi
```

Read these five values from the configure step instead of guessing them: the
module path is the one CMake installs into (it follows `CMAKE_INSTALL_LIBDIR`,
so it can be `lib64/`, `lib/`, `Lib/` or a custom value), it is relative to
`CMAKE_INSTALL_PREFIX` unless it is already absolute (a Windows drive path is
absolute for CMake, with either separator), `INSTALL_DESTDIR` is set only by the
packaged builds and prefixes the installed tree (`distro/debian/rules`,
`distro/rpm/openturns.spec`), `OPENTURNS_LIBRARY_PATH` locates the native libraries
those builds ship without an RPATH, and `Python_EXECUTABLE` is the interpreter
CMake found, possibly a virtualenv. A glob such as
`build/install/lib*/python3.*/site-packages` joins several matches into one
invalid `PYTHONPATH` entry and matches nothing on a non-standard layout. The
location check resolves `openturns` with `importlib.util.find_spec` without
importing it, so an import-time crash still reaches gdb; it skips gdb when
`openturns` would come from another tree, instead of debugging the wrong
installation.

### Import succeeds, the first C++ call segfaults
An exit code 139 at the first Python-to-C++ call, with plain `import openturns`
succeeding, is a possible interpreter/ABI mismatch; it does not rule out a
defect in the class. The extensions built for one minor version carry no ABI
tag, so another version imports them and crashes later. Check both before
debugging anything else:

```sh
module=$(sed -n 's/^OPENTURNS_PYTHON_MODULE_PATH:STRING=//p' build/CMakeCache.txt)
prefix=$(sed -n 's/^CMAKE_INSTALL_PREFIX:PATH=//p' build/CMakeCache.txt)
case "$module" in
  /*|[A-Za-z]:[\\/]*) site="$module" ;;
  *)                  site="$prefix/$module" ;;
esac
# A packaged build is staged: ctest prepends INSTALL_DESTDIR to the module path.
# The entry is UNINITIALIZED when -DINSTALL_DESTDIR=... is given without a type.
destdir=$(sed -n 's/^INSTALL_DESTDIR:[A-Z]*=//p' build/CMakeCache.txt)
site="$destdir$site"
libdir=$(sed -n 's/^OPENTURNS_LIBRARY_PATH:[A-Z]*=//p' build/CMakeCache.txt)
case "$libdir" in
  /*|[A-Za-z]:[\\/]*) ;;
  *)                  libdir="$prefix/$libdir" ;;
esac
libdir="$destdir$libdir"
py=$(sed -n 's/^_Python_EXECUTABLE:INTERNAL=//p' build/CMakeCache.txt)
PYTHONPATH="$site" \
LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
"$py" -c "import os, sys, openturns; print(sys.version_info[:2], os.path.realpath(openturns.__file__))"
```

Run this with the interpreter and the `PYTHONPATH` that the failing command
actually used, not only with `$py` and `$site`: when the crash came from
`ctest`, another virtualenv or another shell, reproduce its environment first,
then compare it with the configure-derived one. Compare the first two components
of `sys.version_info` of the interpreter that ran the failing command with those
of `$py`: the extensions built for one minor version load under another and
crash at the first call. Do not read the version from the path name: a custom
module path such as `lib/ot-site` has no `pythonX.Y` component. The printed
module path is resolved, so compare it with the resolved package directory
(`cd "$site/openturns" && pwd -P`), not with the raw string, which can contain
`..` or a symlink; the guard in the gdb recipe above performs exactly that
comparison. A module outside `$site/openturns` means another OpenTURNS — a conda
environment, a virtualenv or a system package — silently satisfied
`import openturns`.
`PYTHONPATH="$site" LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" "$py" -X faulthandler` turns the silent abort into a
Python-level stack, which locates the first C++ object if the versions still
match. Use `$py`, never `python3` from `PATH`, which may be another interpreter.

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
