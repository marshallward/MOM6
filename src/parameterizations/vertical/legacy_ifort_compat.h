#ifndef LEGACY_IFORT_COMPAT_H_
#define LEGACY_IFORT_COMPAT_H_

! Enable legacy ifort remnant rounding workarounds via the build configuration.
! Also used after a leading ! to emit compiler directives.
#ifdef MOM6_LEGACY_REMNANT_ROUNDING
#define LEGACY_IFORT(statement) statement
#else
#define LEGACY_IFORT(statement)
#endif

#endif
