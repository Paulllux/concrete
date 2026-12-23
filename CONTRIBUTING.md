# Contributing to Concrete

Thanks for looking. Issues, test cases and pull requests are all welcome. A failing case is a contribution
too: a small recipe or script that the kernel refuses or gets wrong is worth a lot.

## Build and test

```
cmake -S kern -B build -DCMAKE_BUILD_TYPE=Release -DKERNEL_NAME=Concrete -DKERNEL_BINARY=brep-bench-concrete
cmake --build build -j
```

Every case must keep its result bit for bit:

```
python kern/tools/platform_test.py build/brep-bench-concrete --cases kern/tests/cases --compare kern/tests/outcomes.json --jobs 4
```

The same comparison runs on Linux for every push and pull request, with the sanitizers and clang-tidy. If a change is
meant to change a result, write the outcomes again (`--write`) and say why. The grades come from the
[brep-bench repository](https://github.com/bmander/brep-bench) (`harness/run.py --kernel Concrete`).

## The rules that keep the kernel exact and deterministic

1. **No tolerant modeling.** Don't make an epsilon larger to let a case through, and don't treat "almost
   equal" as equal. Decide touching and coinciding exactly (filtered predicates, then exact arithmetic),
   or refuse with a reason.
2. **No silent wrong answers.** If an operation can't be done correctly, throw `concrete::Error` with the
   reason.
3. **Same bits on every platform:**
   - no `std::sin`, `std::exp` and friends: use the kernel's own functions in `dmath::`;
   - no FMA contraction or fast-math;
   - `std::stable_sort` instead of `std::sort`;
   - no iteration over unordered containers where the order decides anything.
4. **General operations only.** No code that recognizes one particular test shape and builds its answer.
5. **Small commits**, each with a test that failed before and passes after.

## Code

The source, the comments and the recipe keywords are in English; `kern/src/route/recipe.cpp` lists the keywords.
