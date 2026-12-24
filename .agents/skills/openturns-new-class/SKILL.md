---
name: openturns-new-class
description: 'Adding a Python-exposed OpenTURNS class end to end: C++ header and implementation, CMake and aggregate-header registration, SWIG interface and docstring, experimental module, Sphinx manual entry, Python testcase. Read before implementing a class from a paper or a specification.'
---

# Adding a new class, end to end

## When to use
- A task that delivers a new class (distribution, copula, algorithm, implementation
  class) from a paper, a PDF or a written specification.
- A class that must be callable from Python and listed in the manual.

## Read the closest existing class first

Five files per class, one directory pair. Read them before writing anything;
copy their structure, not their content.

| role | example (distribution) | what to take from it |
|---|---|---|
| C++ interface | `lib/src/Uncertainty/Distribution/openturns/ClaytonCopula.hxx` | licence header, guard, `CLASSNAME`, `OT_API`, namespaces, `clone()` declaration, `using <DirectBase>::method;` before an override |
| C++ implementation | `lib/src/Uncertainty/Distribution/ClaytonCopula.cxx` | constructor delegation, `checkParameter`, `clone()`, `equals`, `__str__` |
| SWIG class | `python/src/ClaytonCopula.i`, `python/src/ClaytonCopula_doc.i` | `%{ #include %}` block, `%copyctor`, docstring block |
| Python test | `python/test/t_ClaytonCopula_std.py` | constructor, parameters, numerical checks, exception checks |
| manual entry | `python/doc/user_manual/probabilistic_modeling.rst` (section "Copulas") | `autosummary` block and template name |

For the generator chain (generator, its first two derivatives, inverse,
parameter checks), `ClaytonCopula.cxx` and `GumbelCopula.cxx` are the
exemplars; no shipped Archimedean copula has two parameters, so a second one
has to be threaded by hand through the same four methods. `JoeCopula` is *not*
an Archimedean example: it derives from `ExtremeValueCopula` and evaluates a
Pickands function. For an experimental class, `python/src/SparseExpansion*` and
`python/src/experimental_module.i` are the reference instead.

Nothing in the task tells you the paths: they are conventions, and a model that
guesses them burns tool calls. Use this map.

| what | where |
|---|---|
| sources | `lib/src/<Area>/MyClass.cxx` |
| header | `lib/src/<Area>/openturns/MyClass.hxx` |
| source list | `lib/src/<Area>/CMakeLists.txt` (`ot_add_source_file`, `ot_install_header_file`) |
| aggregate header | `lib/src/<Area>/openturns/OT<Area>.hxx` |
| SWIG | `python/src/MyClass.i`, `python/src/MyClass_doc.i` |
| SWIG source list | `python/src/CMakeLists.txt` |
| module inclusion | `python/src/experimental_module.i` (new class) or its family module |
| test | `python/test/t_MyClass_std.py` |
| test registration | `python/test/CMakeLists.txt` (`ot_pyinstallcheck_test`) |
| manual entry | `python/doc/user_manual/<chapter>.rst` (`autosummary` block) |
| release note | `ChangeLog`, `New classes` section |

## 1. C++

- `MyClass.cxx` in the sources directory, `MyClass.hxx` in its `openturns/`
  subdirectory (e.g. `lib/src/Uncertainty/Distribution/` and
  `.../openturns/`). Same base class as the exemplar, `CLASSNAME` inside the
  class, `OT_API` on it, `BEGIN_NAMESPACE_OPENTURNS` / `END_NAMESPACE_OPENTURNS`.
- Three registrations, all in the same directory, all mandatory:
  - `CMakeLists.txt`: `ot_add_source_file (MyClass.cxx)` and
    `ot_install_header_file (MyClass.hxx)`;
  - `openturns/OT<Area>.hxx` (e.g. `OTDistribution.hxx`): add
    `#include "openturns/MyClass.hxx"` in alphabetical order. A class missing
    from the aggregate header does not build where users include `OT<Area>.hxx`;
  - the test, see section 3.

### Copy semantics (the most common silent bug)

`clone()` is pure virtual in `PersistentObject`; every concrete class implements
it, covariantly:

```cpp
// header
MyClass * clone() const override;
// cxx
MyClass * MyClass::clone() const
{
  return new MyClass(*this);
}
```

- Never `return this` (two owners, double free), never
  `return new Base(*this)` (slicing: the copy silently loses the derived
  behaviour).
- The copy constructor copies every member; a `std::shared_ptr` member is
  shared after the copy, say so in the header comment.
- When the class has state, pair `operator ==` with the protected `equals()`
  and declare `using <DirectBase>::operator ==;` where `<DirectBase>` is the
  class this one derives from (`using ArchimedeanCopula::operator ==;` for a
  copula). There is no `Base` alias in the library.

## 2. SWIG binding

- `python/src/MyClass.i` holds three things: the `%{ #include "openturns/MyClass.hxx" %}`
  block, the `%feature("docstring")` blocks (the class and each non-trivial
  method, or `%include MyClass_doc.i` when the text is long), and
  `%include openturns/MyClass.hxx`.
- `%copyctor OT::MyClass;` exposes `MyClass(other)`; `copy.deepcopy` relies on
  it (`Object.__deepcopy__ = type(self)(self)` in `python/src/Object.i`).
  Without it, `copy.deepcopy` raises `TypeError`.
- Register the pair in the SWIG source list of `python/src/CMakeLists.txt`
  (`MyClass.i MyClass_doc.i`), then `%include MyClass.i`:
  - new class: in `python/src/experimental_module.i`;
  - extension of an existing module: next to its siblings, e.g.
    `%include MyClass.i` right after `%include ClaytonCopula.i` in
    `model_copula2_module.i`.
- Do not create a new SWIG module for one class. The `%module` directive names
  the generated Python module, not the `.i` file, and a stray module changes
  where Python looks for the class.

### What Python sees, and what it does not

`python/src/OTtypes.i` applies library-wide `%ignore` rules before any class is
parsed. Do not fight them, and do not write tests against them:

| C++ member | Python |
|---|---|
| `clone() const` | **not exposed** (`%ignore *::clone() const;`); use `copy.copy(obj)`, `copy.deepcopy(obj)` or `MyClass(obj)` |
| `save`/`load(Advocate&)` | not exposed; use `pickle` |
| public methods of the class `.i` | exposed; check with `hasattr(MyClass(), "name")` |
| protected methods | not exposed, even if declared |
| `getImplementation()` on typed interfaces | returns an owned copy of the implementation |

To hide one method or one overload, `%ignore OT::MyClass::method;` in the class
`.i`, before `%include openturns/MyClass.hxx`; to rename it, `%rename`. Never
`%include` a header twice.

### A class `.i` is never preprocessed on its own

`swig -c++ -python MyClass.i` fails with `Syntax error in input(1)` on
`class OT_API MyClass` or on `CLASSNAME`: the SWIG preprocessor has not parsed
`Object.hxx` (where `CLASSNAME` is defined) nor the module prelude when it
starts on the class alone. The class `.i` only has meaning inside its family
module, which parses `typemaps.i`, `OTtypes.i`, `OTexceptions.i`,
`%import base_module.i`, then the class `.i` files.

To syntax-check an interface, process the module `.i` as CMake does (exit 0
means the interface parses, not that the C++ compiles):

```sh
swig -c++ -python -Ipython/src -Ilib/include -Ilib/src/<Area> \
     -Ibuild/install/include -Ibuild/install/include/openturns \
     -DSWIG_TYPE_TABLE=pyproba -DSWIG_PYTHON_SILENT_MEMLEAK \
     -o "$scratch/wrap.cxx" -outdir "$scratch" \
     python/src/<family>_module.i
```

`-Ilib/include` holds `openturns/OTtypes.hxx`, which `OTtypes.i` includes, and
`-Ilib/src/<Area>` is the directory that contains the `openturns/` folder of
the area, for example `-Ilib/src/Uncertainty/Distribution` for a copula. Before
the class is installed, its header exists only there, and the class `.i`
includes `openturns/MyClass.hxx`; without this `-I`, SWIG reports a missing
include. The module also imports headers from other areas. The authoritative
list is the one `ot_add_python_module` passes to SWIG,
`${INTERNAL_INCLUDE_DIRS}` plus `${CMAKE_CURRENT_SOURCE_DIR}`
(`python/src/CMakeLists.txt`); the `OT_*_INCLUDE_DIRS` are only its components.
Once the tree is configured, `build/install/include` contains the flattened
headers of every area and the command above is complete; on a bare tree, add
the parent of each `openturns/` directory the family imports. Keep these options
for every family module that includes the class.

`-I` takes the directory with no space (`-Ipath`, not `-I path`); a space makes
SWIG read the directory as the input file and fail with `Unrecognized option`.

Do not guess SWIG command-line options. `-OT_API=`, `-OT_STATIC=`,
`-preinclude`, `-include` are not SWIG options, and the macros must not be
redefined anyway: the module's `%{ #include "openturns/OTconfig.hxx" %}` block
and the parsed headers already define them.

### The generated wrapper is not a module of its own

A wrapper compiled outside CMake must be compiled with
`-DSWIG_TYPE_TABLE=pyproba -DSWIG_PYTHON_SILENT_MEMLEAK` (see
`OPENTURNS_SWIG_DEFINITIONS` in `CMakeLists.txt`). Without the type table, a
method inherited from another module rejects the object with
`TypeError: in method '...', argument 1 of type 'OT::... const *'`.

To exercise the real binding before a full build, either rebuild with
`cmake --build build --target install` (the reference, slow) or compile the
generated wrapper and the class against the same install prefix, overlay the
resulting `_<family>.so` and `<family>.py` on a copy of the installed
package, and run the testcase with **the install's own interpreter** (see
`openturns-debug` for the ABI trap). Run the testcase itself, not a copy.

## 3. Python testcase

- `python/test/t_MyClass_std.py`, registered once:
  `ot_pyinstallcheck_test (MyClass_std IGNOREOUT)` in `python/test/CMakeLists.txt`
  (always `IGNOREOUT`: new tests assert instead of shipping an `.expout`).
- Cover: the default constructor, every parameters constructor, each accessor
  round trip, the parameter domain (`with ott.assert_raises(...)`), the copy,
  and the numerical contract with `ott.assert_almost_equal`. A distribution or
  a copula also gets `ott.DistributionValidation(copula).run()`.
- The copy is tested through Python, not through `clone()`:

```python
import copy
clone = copy.copy(copula)
assert clone is not copula and clone == copula
assert clone.getClassName() == copula.getClassName()
clone.setTauU(0.75)
ott.assert_almost_equal(copula.getTauU(), 0.6, 0.0, 0.0)  # independence
```

- **Run the file before delivering it**, from the install. Take the interpreter
  and the module directory from the configure step, check that the import is
  the install, then run the file:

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
else
  exit 1
fi
```

  The five values come from the configure step: the module path is the
  directory CMake installs into (it follows `CMAKE_INSTALL_LIBDIR`, so it can
  be `lib64/`, `lib/`, `Lib/` or a custom value), it is relative to
  `CMAKE_INSTALL_PREFIX` unless it is already absolute (a Windows drive path is
  absolute for CMake, with either separator), `INSTALL_DESTDIR` is set by the
  Debian and RPM builds and prefixes the installed tree, exactly as ctest does
  in `python/test/CMakeLists.txt`, `OPENTURNS_LIBRARY_PATH` locates the native
  libraries those builds ship without an RPATH and therefore need in
  `LD_LIBRARY_PATH`, and `Python_EXECUTABLE` is the interpreter it found. The
  import check skips the testcase when `openturns` comes from another tree, so
  it never runs against another Python installation; it cannot see a system
  `libOT` with the same SONAME, hence the library path. Hard-coding
  `/usr/bin/python3` or globbing `lib*/python3.*` can select another interpreter,
  join two directories into one invalid `PYTHONPATH` entry, or match nothing.

  A testcase that has never run is a conjecture; it is also the only place
  where a method that exists in C++ but not in Python shows up.
- A syntax check (`python3 -m py_compile`, `ast.parse`) proves nothing about
  behaviour and hides exactly the defects this skill is about.
- **Never validate the testcase against a mock of the class.** A mock written
  from the header reproduces the C++ surface, so it exposes `clone()`,
  `save()` and friends that SWIG hides: the testcase passes against the mock
  and fails against the real extension. Mock the collaborators (a distribution
  you do not own), never the class under test.
- Invalid arguments raise the Python type fixed by
  `python/src/OTexceptions.i`: `InvalidArgumentException` becomes
  `TypeError`, `InvalidDimensionException` becomes `ValueError`,
  `OutOfBoundException` becomes `IndexError`, `AssertionException` becomes
  `AssertionError`. Check the exemplar test; do not guess between `TypeError`
  and `ValueError`.

## 4. Documentation

- Docstring: `python/src/MyClass_doc.i`, numpydoc sections, `R"RAW(...)RAW"`
  delimiters, math macros from `python/doc/math_notations.sty`; experimental
  classes start with the warning block of `python/src/SparseExpansion_doc.i`.
  Read `.agents/skills/openturns-doc/SKILL.md` before writing it.
- Manual entry: an `autosummary` block in the chapter that owns the family,
  with the right template (`class.rst_t`, `Copula.rst_t`,
  `Distribution.rst_t`, ...); `experimental.MyClass` for an experimental class.
- A standalone page (one `.rst`, built alone) only has what its `conf.py`
  loads: no `plot`, no `minigallery`, no `autoclass` unless the OpenTURNS
  extensions are configured. Failures of that kind come from copying a manual
  page: `.. math::`, `.. code-block:: python` and `:class:` references are
  always safe.

## 5. ChangeLog

One line, in `New classes`, alphabetical, `(openturns.experimental)` when the
class lands in the experimental module. No prose.

## Checklist

1. Read the exemplar's five files.
2. C++ pair + `CMakeLists.txt` + aggregate `OT<Area>.hxx`.
3. `clone()` covariant, copy constructor complete.
4. `.i` (+ `_doc.i`), `%copyctor`, `python/src/CMakeLists.txt`, module `%include`.
5. Testcase written, registered, **executed against the real extension**.
6. Manual entry with the right template.
7. ChangeLog line.
8. `hasattr` check for every Python call the test makes.
9. No mock of the class under test; no `.clone()` in Python.
