/*
 * spinlock-pthread.h - Spinlock using pthread mutex
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#ifndef _SPINLOCK_PTHREAD_H
#define _SPINLOCK_PTHREAD_H

/* This header is the only one that needs pthread_mutex_t: it used to rely on whichever translation
   unit included <pthread.h> (or <thread>) before it, which stops holding once an unused include is
   removed from the includer. */
#include <pthread.h>

#define SPINLOCK_ATTR static __inline __attribute__((always_inline, no_instrument_function))

#define spinlock pthread_mutex_t

SPINLOCK_ATTR void spin_lock(spinlock *lock)
{
    pthread_mutex_lock(lock);
}

SPINLOCK_ATTR void spin_unlock(spinlock *lock)
{
    pthread_mutex_unlock(lock);
}

#define SPINLOCK_INITIALIZER { 0 }

#endif /* _SPINLOCK_H */
