---
name: openturns-test
description: 'OpenTURNS testing guidelines: ctest syntax, expout files. Read before writing or editing tests in lib/test or python/test, or running tests.'
---

# OpenTURNS testing guidelines

## When to use
- Before editing C++ tests code under `lib/test/`
- Before editing Python code under `python/test/`
- Before launching C++ or Python tests

## General
- C++ tests in `lib/test/`, Python tests in `python/test/`
- Each test is enabled from the macro entry `ot_*_test(...)` in the corresponding CMakeLists.txt
- If a test has a corresponding `.expout` file and is not marked IGNOREOUT in CMakeLists; then this test output is tested against the content of the `.expout` file
- New tests should use IGNOREOUT and no .expout files (cmake errors if `IGNOREOUT` is missing and the `.expout` file does not exist)
- New testcases must be added in the Python folder
- No new C++ tests (except if the API to test is not exposed in Python) but existing ones must keep passing
- Python coverage must be typically above 90%
- Keep tests short, typically <10s
- When the implementation is mathematically correct, adapt the tests (expected values, formulas), never weaken the code to match stale expectations.
- Most tests use `<ClassName>_<suffix>` naming format, and the suffix is `std` by default

## How to run
- Run tests through ctest utility from the build folder
- Always use `-j` parallelism option when launching several tests: `ctest -j $(( $(nproc) / 2 ))`
- The `-R` option can be used with a regex to filter tests to run: `ctest -R "pyinstallcheck_(Axial|Box)_std"`
- The `-E` option can be used with a regex to filter out tests: `ctest -E cppcheck`
- Use `--output-on-failure --timeout 100 --schedule-random` options as done on CI

## Before delivering a testcase
- **Execute it** against the install, with the interpreter and the module
  directory the configure step recorded, or run
  `ctest -R pyinstallcheck_MyClass_std` from the build directory:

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
libdir=$(sed -n 's/^CMAKE_INSTALL_LIBDIR:PATH=//p' build/CMakeCache.txt)
case "$libdir" in
  /*|[A-Za-z]:[\\/]*) ;;
  *)                  libdir="$destdir$prefix/$libdir" ;;
esac
py=$(sed -n 's/^_Python_EXECUTABLE:INTERNAL=//p' build/CMakeCache.txt)
if PYTHONPATH="$site" \
   LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
   "$py" - "$site" <<'PY'
import os
import sys
import openturns
site = os.path.realpath(sys.argv[1])
module = os.path.realpath(openturns.__file__)
package = os.path.join(site, "openturns")
try:
    inside = os.path.commonpath([module, package]) == package
except ValueError:  # different drives on Windows
    inside = False
if not inside:
    sys.exit("openturns imported from " + module + ", not from " + package)
PY
then
  PYTHONPATH="$site" \
  LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  "$py" python/test/t_MyClass_std.py
fi
```

  The five values come from the configure step
  (`OPENTURNS_PYTHON_MODULE_PATH`, `CMAKE_INSTALL_PREFIX`, `INSTALL_DESTDIR`,
  `CMAKE_INSTALL_LIBDIR` and `Python_EXECUTABLE` in `build/CMakeCache.txt`);
  the module path is relative to the install prefix unless it is already
  absolute (a Windows drive path is absolute for CMake, with either
  separator), `INSTALL_DESTDIR` is set by the Debian and RPM builds and
  prefixes the installed tree, exactly as the registered CTest command does in
  `python/test/CMakeLists.txt`, and that command uses the same interpreter.
  Those builds also set `CMAKE_SKIP_INSTALL_RPATH`, so the staged extension
  needs the staged library directory in `LD_LIBRARY_PATH`; without it the
  import can fail or load a system `libOT` with the same SONAME, which the
  package-path check cannot see. The import check skips the testcase when
  `openturns` comes from another tree, so it never runs against another Python
  installation. Hard-coding `/usr/bin/python3` or globbing `lib*/python3.*` can
  run the file with the wrong interpreter or against another installed
  OpenTURNS.

  `python3 -m py_compile` and `ast.parse` only check the syntax and hide every
  behavioural defect.
- **Run it against the real extension.** Never replace the class under test by
  a mock: a mock written from the header reproduces the C++ API, including the
  members SWIG hides (`clone()`), so the test passes and the delivered class
  fails on first use. Mock a collaborator, never the class under test.
- **Every method called must exist in Python**: `hasattr(instance, "name")`.
  The Python surface is a subset of the header (see `openturns-conventions`
  and `openturns-new-class`).
- **Copy**: `copy.copy(obj)`, `copy.deepcopy(obj)` or `MyClass(obj)`. `.clone()`
  is not exposed and raises `AttributeError`. `copy.deepcopy` needs
  `%copyctor` in the class `.i`.
- **Invalid arguments**: the binding maps `InvalidArgumentException` to
  `TypeError`, `InvalidDimensionException` to `ValueError`,
  `OutOfBoundException` to `IndexError` and `AssertionException` to
  `AssertionError` (`python/src/OTexceptions.i`). Use the mapped type in
  `ott.assert_raises`; do not guess between `TypeError` and `ValueError`.
- Distribution and copula checks use `ott.DistributionValidation(dist).run()`:
  the constructor only builds the validator, `.run()` performs the checks;
  numeric checks use `ott.assert_almost_equal(actual, expected, rtol, atol)`.

## C++ tests
- C++ tests are executables linking against the main library
- Build a specific C++ test: `cmake --build build --target t_Axial_std --parallel $(( $(nproc) / 2 ))`
- Run a specific C++ test: `ctest -R cppcheck_Axial_std --output-on-failure -V`
- C++ tests are not built by default, but if you need to run all first build them all with `cmake --build build --target tests --parallel $(( $(nproc) / 2 ))`
- Make sure to rebuild C++ test targets prior to running the corresponding tests
- If you ever need to rebuild all C++ tests: `cmake --build build --target tests --parallel $(( $(nproc) / 2 ))`

## Python tests
- Python tests need the SWIG bindings to be fully built: `cmake --build build --target install --parallel $(( $(nproc) / 2 ))`
- Run a specific Python test: `ctest -R pyinstallcheck_Axial_std --output-on-failure -V`
- Built-in random generator seed is initialized in a deterministic manner by default
- Python tests use `ott.assert_almost_equal` for floating-point numeric assertions
- Python tests use `with ott.assert_raises(<ExceptionType>)` exception contexts for exception checks, but note that Exception mapping does not follow C++ exceptions
- Distribution tests should use `ott.DistributionValidation(dist).run()`
- Run the whole Python testsuite: `OPENTURNS_NUM_THREADS=1 OMP_NUM_THREADS=1 ctest -R pyinstallcheck -j $(( $(nproc) / 2 )) --output-on-failure`
