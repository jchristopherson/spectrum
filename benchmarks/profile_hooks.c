/* MIT License
 *
 * Copyright (c) 2023-2026 Jason Christopherson
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

/*
 * GCC -finstrument-functions hooks for single-threaded Windows benchmarks.
 * SPECTRUM_PROFILE_OUTPUT names the CSV written at exit. Durations are
 * QueryPerformanceCounter ticks and include instrumentation overhead; RVA is
 * relative to the executable's loaded image base. This is not a sampling
 * profiler and must not be used for multithreaded programs.
 */
#include <windows.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define TABLE_SIZE 16384
#define STACK_SIZE 512

struct entry {
    uintptr_t address;
    uint64_t calls;
    uint64_t inclusive;
    uint64_t self;
};

struct frame {
    struct entry *entry;
    uint64_t start;
    uint64_t children;
};

static struct entry table[TABLE_SIZE];
static struct frame stack[STACK_SIZE];
static size_t depth;
static DWORD thread_id;
static uintptr_t image_base;
static const char *output_path;

static void fail(const char *message)
{
    fprintf(stderr, "profile hooks: %s\n", message);
    fflush(stderr);
    _Exit(EXIT_FAILURE);
}

static uint64_t ticks(void)
{
    LARGE_INTEGER count;
    if (!QueryPerformanceCounter(&count)) fail("counter unavailable");
    return (uint64_t)count.QuadPart;
}

static void write_results(void)
{
    FILE *output = fopen(output_path, "w");
    size_t i;
    if (!output) fail("cannot open output file");
    fprintf(output, "rva,calls,inclusive_ticks,self_ticks\n");
    for (i = 0; i < TABLE_SIZE; ++i) {
        if (table[i].calls) {
            fprintf(output, "%llx,%llu,%llu,%llu\n",
                (unsigned long long)(table[i].address - image_base),
                (unsigned long long)table[i].calls,
                (unsigned long long)table[i].inclusive,
                (unsigned long long)table[i].self);
        }
    }
    if (fclose(output) != 0) fail("cannot write output file");
}

void __cyg_profile_func_enter(void *function, void *caller)
{
    uintptr_t address = (uintptr_t)function;
    size_t slot = (address >> 4) % TABLE_SIZE;
    size_t start = slot;
    uint64_t now;
    (void)caller;
    if (!thread_id) {
        thread_id = GetCurrentThreadId();
        image_base = (uintptr_t)GetModuleHandleW(NULL);
        output_path = getenv("SPECTRUM_PROFILE_OUTPUT");
        if (!output_path || !*output_path) fail("output path is not set");
        if (!image_base || atexit(write_results) != 0) fail("setup failed");
    }
    if (thread_id != GetCurrentThreadId()) fail("multiple threads detected");
    if (depth == STACK_SIZE) fail("call stack limit exceeded");
    while (table[slot].address && table[slot].address != address) {
        slot = (slot + 1) % TABLE_SIZE;
        if (slot == start) fail("function table limit exceeded");
    }
    table[slot].address = address;
    now = ticks();
    stack[depth].entry = &table[slot];
    stack[depth].start = now;
    stack[depth].children = 0;
    ++depth;
}

void __cyg_profile_func_exit(void *function, void *caller)
{
    uint64_t elapsed = ticks() - stack[depth - 1].start;
    struct frame *frame = &stack[--depth];
    (void)caller;
    if (frame->entry->address != (uintptr_t)function)
        fail("call stack mismatch");
    ++frame->entry->calls;
    frame->entry->inclusive += elapsed;
    frame->entry->self += elapsed - frame->children;
    if (depth) stack[depth - 1].children += elapsed;
}
