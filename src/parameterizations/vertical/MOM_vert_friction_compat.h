#ifndef MOM_VERT_FRICTION_COMPAT_H_
#define MOM_VERT_FRICTION_COMPAT_H_

! Used after a leading ! to emit a directive only for legacy remnant rounding.
#if defined(MOM6_LEGACY_REMNANT_ROUNDING) && defined(__INTEL_COMPILER) && !defined(__INTEL_LLVM_COMPILER)
#define LEGACY_IFORT(directive) directive
#else
#define LEGACY_IFORT(directive)
#endif

#endif
