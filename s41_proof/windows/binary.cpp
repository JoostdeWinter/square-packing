// Linked into the Windows programs: files and standard streams are read and written byte for byte (no change of line ends).
#include <fcntl.h>
#include <io.h>
#include <stdlib.h>
static struct Binary { Binary() { _set_fmode(_O_BINARY); for (int i = 0; i < 3; i++) _setmode(i, _O_BINARY); } } binary __attribute__((init_priority(101)));
