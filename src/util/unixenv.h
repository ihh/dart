#ifndef DART_UNIX_ENVIRONMENT_INCLUDED
#define DART_UNIX_ENVIRONMENT_INCLUDED

#include <stdlib.h>

// The root directory of the xrate distribution is taken from the DARTDIR
// environment variable if set, otherwise from DARTDIR_DEFAULT, which the
// Makefile sets to the source tree at build time.
#define DARTDIR_ENV_VAR "DARTDIR"
#ifndef DARTDIR_DEFAULT
#define DARTDIR_DEFAULT "."
#endif

struct Dart_Unix
{
  static const char* get_DARTDIR()
  {
    const char* dartdir_env = getenv(DARTDIR_ENV_VAR);
    return dartdir_env ? dartdir_env : DARTDIR_DEFAULT;
  }
};

#endif /* DART_UNIX_ENVIRONMENT_INCLUDED */
