//
// Created by Алексей on 03.12.2026.
//

#ifndef CHARACTERISTIC_POLYNOM_MEMORYMANAGER_H
#define CHARACTERISTIC_POLYNOM_MEMORYMANAGER_H

int trackMatrix(void* ptr);
void untrackMatrix(void* ptr);

int trackPolynom(void* ptr);
void untrackPolynom(void* ptr);

void cleanupMemory(void);

#endif //CHARACTERISTIC_POLYNOM_MEMORYMANAGER_H
