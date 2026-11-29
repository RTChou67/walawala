# Enzyme vs handwritten periodic Gaussian integral derivatives

Standalone FP64 Fortran benchmark. No CP2K, Libint, BLAS, MPI, OpenMP, or external numerical libraries. An LLVM IR shim only declares the Enzyme reverse-mode entry point; it contains no numerical kernels.

## Scope

The scalar objective is a finite, explicitly retained lattice-image sum of unnormalized Cartesian primitive four-center Coulomb integrals, with fixed Gaussian exponents and deterministic, separable bra/ket Cartesian pair weights. Each of the four centers has the same angular momentum l=0,1,2,3. For l>0 the objective includes every Cartesian angular component in each pair. This is a synthetic projection, not a general exchange-density tensor, not a convergent infinite periodic Coulomb energy, and not the CP2K truncated-Coulomb operator. There is one primitive per center. It isolates the differentiation of Gaussian pair expansions, image-summed Hermite polynomial moments and their final scalar projection.

The active vector is 21 doubles: four Cartesian centers (12 entries), followed by nine column-major Cartesian strain entries. Strain acts affinely on both the centers and the image translations. The handwritten derivative is evaluated at zero strain, with the exact same image list, exponents, weights and quadrature as the primal. Forces are minus the first 12 derivatives; the last nine are the unnormalized strain derivative (no volume division or stress sign convention). Boys functions use the same fixed 32-point Gauss–Legendre quadrature in both implementations; the benchmark checks differentiation of that discretized objective, not the quadrature error against exact Boys functions.

`kernels.f90`:
- `energy`: scalar primal, with an explicit ssss path and otherwise a polynomial-moment Hermite lattice sum.
- `hand`: analytic gradient; ssss uses F0/F1 and symmetric second moments. Higher angular momentum uses differentiated Gaussian pair expansions, shifted radial auxiliaries, and grouping by total Hermite index.
- `enzyme_bridge.ll`: calls Enzyme on **energy**, never on hand. The shadow vector is zeroed on every call; exponents, quadrature, translations and dimensions are constant.

`bench.F90`: 20 cases (l=0..3, images=1,8,64,256,615). For each case checks all 21 components against centered differences, and checks the AD result against the analytic gradient if built with Enzyme. Reports median of five adaptive batches per method, in microseconds/call. Input changes slightly between calls to prevent invariant-call elimination. No timing of compilation, setup, finite differences or validation. Negative columns mean not measured. `enzyme_over_hand` >1 means the hand implementation is faster.

## Run

```sh
bash run.sh hand               # gfortran standalone validation
bash run.sh hand 2 615         # one case
FC=flang bash run.sh hand 0 64 # optional Flang-only validation
```

For Enzyme use matching LLVM versions for Flang, opt, llvm-link and LLVMEnzyme. Example (adapt names to your environment):

```sh
export FLANG=flang
export OPT=opt
export LLVM_LINK=llvm-link
export ENZYME_LIB=/absolute/path/to/LLVMEnzyme-XX.so
bash run.sh enzyme 0 1
bash run.sh enzyme 2 64
mkdir -p build
bash run.sh enzyme > results-enzyme.csv 2> build/enzyme.log
```

The Enzyme script prints compiler versions to stderr; CSV is written to stdout. Both the analytic and AD routines are compiled from the same linked module after Enzyme and LLVM O3. No custom derivative or fast-math flag is supplied. The script fails if the AD intrinsic is not lowered, and the driver fails if a gradient is nonfinite or outside tolerance. Keep the IR files in build/ if compilation fails. This build path uses opaque pointers and the Enzyme metadata activity convention; it is intentionally small and may need adaptation to a particular Enzyme/Flang version. Do not silently replace AD with the handwritten derivative.

## Codex task

Use the installed Flang and Enzyme environment. Find the actual compiler and plugin paths. Run the hand-only smoke test and then the Enzyme smoke tests. If needed, repair LLVM/Enzyme integration without changing the numerical objective, AD activity, test tolerances or substituting the analytic gradient. If Flang lowering introduces an unsupported runtime call, simplify the Fortran code in both paths, and explain the change. Run all 20 cases with both implementations compiled by the same Flang version at O3, single core; optionally repeat pinned to one available logical CPU. Record CPU, compiler/plugin versions, commands, errors and the raw timing output. Commit results and an explanation to the repository. If feasible, compare Enzyme IR before and after optimization to identify memory/tape overhead and redundant work. Report failed cases explicitly. Avoid tuning to particular shell/mirror counts.

The initial local test (`baseline-gfortran.csv`) is GNU Fortran 14.2.0, -O3, on AMD EPYC 9V74. All 20 cases passed; maximum scaled finite-difference error 6.80e-10. A bounds-checked ffff single-image smoke test also passed. LLVM IR shim parsing was checked with Clang 17, but **Flang and Enzyme are not installed in the authoring environment, so the AD build and AD timings are not yet verified**. The GNU Fortran results are validation only, not the final comparison.
