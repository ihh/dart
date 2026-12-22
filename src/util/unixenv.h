#ifndef DART_UNIX_ENVIRONMENT_INCLUDED
#define DART_UNIX_ENVIRONMENT_INCLUDED

#include <stdlib.h>

// The root directory of the xrate distribution is taken from the XRATEDIR
// environment variable if set, otherwise from XRATEDIR_DEFAULT, which the
// Makefile sets to the source tree at build time.
//
// DARTDIR is the old name of the variable, from when xrate was distributed as
// part of DART. It is still read, so that an existing setup keeps working, but
// XRATEDIR wins if both are set, and using it prints a warning.
#define XRATEDIR_ENV_VAR "XRATEDIR"
#define XRATEDIR_OLD_ENV_VAR "DARTDIR"
#ifndef XRATEDIR_DEFAULT
#define XRATEDIR_DEFAULT "."
#endif

struct Dart_Unix
{
  // true if the directory came from the old variable, so a caller that has
  // somewhere to print can say so
  static bool using_old_env_var()
  {
    return !getenv(XRATEDIR_ENV_VAR) && getenv(XRATEDIR_OLD_ENV_VAR);
  }

  static const char* get_XRATEDIR()
  {
    if (const char* dir = getenv(XRATEDIR_ENV_VAR))
      return dir;
    if (const char* old_dir = getenv(XRATEDIR_OLD_ENV_VAR))
      return old_dir;
    return XRATEDIR_DEFAULT;
  }
};

#endif /* DART_UNIX_ENVIRONMENT_INCLUDED */
