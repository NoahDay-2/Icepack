# Soft welding gate regression

Build Icepack with 12 FSD bins, then compile and run this test against the
columnphysics object files and module files produced by the build, for example:

```sh
gfortran -I/path/to/compile tests/test_weld_soft_gate.F90 \
  /path/to/compile/icepack_*.o -o /tmp/test_weld_soft_gate
/tmp/test_weld_soft_gate
```

Use the same compiler and flags as the Icepack build. The test checks that the
new parameter can be set and queried; a fully open gate reproduces the legacy
welding call, a closed gate prevents welding, and a half-open gate halves the
initial tendency. It also checks the no-wave and strong-wave broken fractions.

For the fixed-pivot branch, build and run `tests/test_weld_fixed_pivot.F90`
in the same way. It checks area conservation, the monodisperse constant-kernel
number solution, timestep sensitivity, the smallest and largest bins, the
wave size cap, zero welding and its `puny` cleanup, and the substep count at a
strong rate.

`tests/benchmark_weld_fixed_pivot.F90` is an optional single-category local
benchmark. Compile and link it in the same way. It reports substep counts and
wall time for selected initial distributions and rates; it is not an MCW
benchmark.
