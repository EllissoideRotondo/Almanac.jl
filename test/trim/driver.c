/* Load the library that juliac builds from test/trim, call every entry point of
 * AlmanacTrimProbe in the order of its ENTRIES, and print "name value" per line.
 * Usage: driver LIBRARY DATADIR TMPDIR */
#include <dlfcn.h>
#include <stdio.h>

static const char *ENTRIES[] = {
    "pool", "bodies", "states", "frames", "dynframes", "times", "sclk", "ck", "dsk", "ek",
    "spkwrite", "tables", "memkernels", "geometry", "finder", "errorkind", "kernels",
};

int main(int argc, char **argv) {
    if (argc != 4) {
        fprintf(stderr, "usage: %s LIBRARY DATADIR TMPDIR\n", argv[0]);
        return 2;
    }
    void *lib = dlopen(argv[1], RTLD_NOW | RTLD_GLOBAL);
    if (!lib) {
        fprintf(stderr, "dlopen: %s\n", dlerror());
        return 2;
    }
    double (*init)(const char *, const char *) = dlsym(lib, "probe_init");
    if (!init) {
        fprintf(stderr, "no symbol probe_init\n");
        return 2;
    }
    printf("init %.17g\n", init(argv[2], argv[3]));
    for (size_t i = 0; i < sizeof ENTRIES / sizeof ENTRIES[0]; i++) {
        char name[64];
        snprintf(name, sizeof name, "probe_%s", ENTRIES[i]);
        double (*f)(void) = dlsym(lib, name);
        if (!f) {
            fprintf(stderr, "no symbol %s\n", name);
            return 2;
        }
        printf("%s %.17g\n", ENTRIES[i], f());
    }
    return 0;
}
