/* SPDX-License-Identifier: Apache-2.0 */
#include <stdlib.h>
#include <string.h>

/* Unread malloc bytes differ between the two builds. Return zeros instead. */
void *__real_malloc(size_t size);

void *__wrap_malloc(size_t size) {
    void *memory = __real_malloc(size);

    if (memory && size) {
        memset(memory, 0, size);
    }
    return memory;
}
