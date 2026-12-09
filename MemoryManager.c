//
// Created by Алексей on 03.12.2026.
//

#include "MemoryManager.h"
#include "Matrixs.h"

#include <stdlib.h>

typedef struct Node {
    void* ptr;
    struct Node* next;
} Node;

static Node* matrixStack = NULL;
static Node* polynomStack = NULL;

static int push(Node** stack, void* ptr) {
    if (ptr == NULL) return 0;

    Node* node = malloc(sizeof(Node));
    if (node == NULL) return 0;

    node->ptr = ptr;
    node->next = *stack;

    *stack = node;

    return 1;
}

static void removePointer(Node** stack, void* ptr) {
    Node** current = stack;

    while (*current != NULL) {
        if ((*current)->ptr == ptr) {
            Node* removed = *current;
            *current = removed->next;
            free(removed);
            return;
        }

        current = &(*current)->next;
    }
}

int trackMatrix(void* ptr) {
    return push(&matrixStack, ptr);
}

void untrackMatrix(void* ptr) {
    removePointer(&matrixStack, ptr);
}

int trackPolynom(void* ptr) {
    return push(&polynomStack, ptr);
}

void untrackPolynom(void* ptr) {
    removePointer(&polynomStack, ptr);
}

static void* pop(Node** stack) {
    if (*stack == NULL) return NULL;

    Node* node = *stack;
    void* ptr = node->ptr;

    *stack = node->next;

    free(node);

    return ptr;
}

void cleanupMemory(void) {
    void* ptr;
    //
    // while ((ptr = pop(&polynomStack)) != NULL) {
    //     freePolynom((Polynom*)ptr);
    // }

    while ((ptr = pop(&matrixStack)) != NULL) {
        freeMatrix((Matrix*)ptr);
    }
}