/*
 * timer.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once
#include <cstdint>
#include <chrono>

class Timer {
public:
    /**
     * @brief Construct a new Timer object
     * @param autostart If true, timer starts upon construction
     */
    explicit Timer(bool autostart = false) {
        if (autostart) {
            reset();
        }
    }

    /**
     * @brief Reset the timer to current time
     */
    void reset() {
        _start = std::chrono::high_resolution_clock::now();
    }

    /**
     * @brief Get elapsed milliseconds since reset
     * @return uint32_t Elapsed time in milliseconds
     */
    uint32_t elapsed() const {
        auto now = std::chrono::high_resolution_clock::now();
        return static_cast<uint32_t>(
            std::chrono::duration_cast<std::chrono::milliseconds>(now - _start).count()
        );
    }

    double elapsedMicros() const {
        auto now = std::chrono::high_resolution_clock::now();
        return static_cast<double>(
            std::chrono::duration_cast<std::chrono::microseconds>(now - _start).count()
        );
    }

    double elapsedSeconds() const {
        return elapsedMicros() / 1000000.0;
    }

private:
    std::chrono::time_point<std::chrono::high_resolution_clock> _start;
};
