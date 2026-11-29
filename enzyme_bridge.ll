; Only an ABI shim. The primal and handwritten derivatives are Fortran.
declare double @energy(ptr, ptr, ptr, ptr, i32, i32)
declare void @__enzyme_autodiff(...)
declare void @llvm.memset.p0.i64(ptr, i8, i64, i1 immarg)

define void @autodiff(ptr %x, ptr %ex, ptr %images, ptr %quad, i32 %n, i32 %l, ptr %g) {
entry:
  call void @llvm.memset.p0.i64(ptr %g, i8 0, i64 168, i1 false)
  call void (...) @__enzyme_autodiff(ptr @energy, metadata !"enzyme_dup", ptr %x, ptr %g, metadata !"enzyme_const", ptr %ex, metadata !"enzyme_const", ptr %images, metadata !"enzyme_const", ptr %quad, metadata !"enzyme_const", i32 %n, metadata !"enzyme_const", i32 %l)
  ret void
}
