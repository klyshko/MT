// error.h - fatal-error helpers and checked stdio wrappers.
#pragma once

#include <cstddef>
#include <cstdio>

// Print a message (printf-style) plus a stack trace, then exit(-1).
[[noreturn]] void die(const char* msg = nullptr, ...);

// die() with file:line [function] prefix.
#define DIE(format, ...) die("%s:%d [%s]: " format, __FILE__, __LINE__, __func__, ##__VA_ARGS__)

template <typename T>
inline void check(T x, const char* msg = nullptr) {
    if (!x) die(msg);
}

size_t safe_fread(void* ptr, size_t size, size_t nmemb, FILE* stream);
char* safe_fgets(char* s, int size, FILE* stream);
FILE* safe_fopen(const char* path, const char* mode);
