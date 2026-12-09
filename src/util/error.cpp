#include "util/error.h"

#include <execinfo.h>

#include <cstdarg>
#include <cstdlib>

static void printTrace(FILE* f) {
    void* frames[64];
    const int size = backtrace(frames, 64);
    char** symbols = backtrace_symbols(frames, size);
    fprintf(f, "Stack trace (%d frames):\n", size);
    for (int i = 0; i < size; i++) fprintf(f, "%s\n", symbols[i]);
    free(symbols);
}

[[noreturn]] void die(const char* msg, ...) {
    fflush(stdout);
    fflush(stderr);
    fprintf(stderr, "=====================================\nFatal error!\n");
    if (msg) {
        va_list args;
        va_start(args, msg);
        vfprintf(stderr, msg, args);
        va_end(args);
    }
    fprintf(stderr, "\n");
    printTrace(stderr);
    fflush(stderr);
    exit(-1);
}

size_t safe_fread(void* ptr, size_t size, size_t nmemb, FILE* stream) {
    const size_t ret = fread(ptr, size, nmemb, stream);
    check(!ferror(stream));
    return ret;
}

char* safe_fgets(char* s, int size, FILE* stream) {
    char* ret = fgets(s, size, stream);
    check(!ferror(stream));
    return ret;
}

FILE* safe_fopen(const char* path, const char* mode) {
    FILE* ret = fopen(path, mode);
    if (!ret) DIE("Opening file '%s'", path);
    return ret;
}
