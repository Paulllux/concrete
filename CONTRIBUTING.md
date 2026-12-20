# Contributing to Concrete

Thanks for looking. Issues, test cases and pull requests are all welcome. A failing case is a contribution
too: a small recipe or script that the kernel refuses or gets wrong is worth a lot.

## Build and test

```
cmake -S kern -B build -DCMAKE_BUILD_TYPE=Release -DKERN_NAAM=Concrete -DKERN_BINAIR=brep-bench-concrete
cmake --build build -j
```

The brep-bench recipes live in the [brep-bench repository](https://github.com/bmander/brep-bench) under
`kernels/concrete/cases`. A change should keep every case that passes now passing, with the same result
bit for bit. Run its harness (`harness/run.py --kernel Concrete`) before and after your change.

## The rules that keep the kernel exact and deterministic

1. **No tolerant modeling.** Don't make an epsilon larger to let a case through, and don't treat "almost
   equal" as equal. Decide touching and coinciding exactly (filtered predicates, then exact arithmetic),
   or refuse with a reason.
2. **No silent wrong answers.** If an operation can't be done correctly, throw `concrete::Fout` with the
   reason.
3. **Same bits on every platform:**
   - no `std::sin`, `std::exp` and friends: use the kernel's own functions in `wis::`;
   - no FMA contraction or fast-math;
   - `std::stable_sort` instead of `std::sort`;
   - no iteration over unordered containers where the order decides anything.
4. **General operations only.** No code that recognizes one particular test shape and builds its answer.
5. **Small commits**, each with a test that failed before and passes after.

## Code

The source and comments are in Dutch. Write new code in the same style; English comments in a pull request
are fine. A few words that help:

| Dutch | English |
|---|---|
| lichaam | body, solid |
| vlak | face, plane |
| ribbe | edge |
| hoekpunt | vertex |
| drager | carrier surface |
| snijden, snijlijn | intersect, intersection curve |
| afronden, afschuinen | fillet, chamfer |
| vegen | sweep |
| weigeren | refuse |
| meting | measurement (mass properties) |
