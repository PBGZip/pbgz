/*
 * portable_file_io_testcase.cpp - Tests for the streaming file I/O backend
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "gtest/gtest.h"
#include "portable_file_io.h"

namespace {

const char* kPortableIoFile = "ut_portable_io.bin";

std::string readWholeFile(BufferedFileReader& reader) {
    std::string out;
    char buf[64];
    size_t n = 0;
    while ((n = reader.readIO(buf, sizeof(buf))) > 0) {
        out.append(buf, n);
    }
    return out;
}

}  // namespace

TEST(PortableFileIoTest, ReadWriteRoundTrip) {
    std::remove(kPortableIoFile);
    const std::string payload = "portable streaming io payload";

    BufferedFileWriter writer(kPortableIoFile);
    ASSERT_EQ(writer.openIO(), 0);
    EXPECT_EQ(writer.writeIO(payload.data(), payload.size()), payload.size());
    writer.closeIO();
    EXPECT_EQ(writer.getWriteError(), 0);

    BufferedFileReader reader(kPortableIoFile);
    ASSERT_EQ(reader.openIO(), 0);
    EXPECT_EQ(reader.getFileSize(), payload.size());
    EXPECT_EQ(readWholeFile(reader), payload);
    reader.closeIO();

    std::remove(kPortableIoFile);
}

TEST(PortableFileIoTest, SeekAndReadLine) {
    std::remove(kPortableIoFile);
    const std::string text = "alpha\r\nbeta\n\ngamma";

    BufferedFileWriter writer(kPortableIoFile);
    ASSERT_EQ(writer.openIO(), 0);
    ASSERT_EQ(writer.writeIO(text.data(), text.size()), text.size());
    writer.closeIO();

    BufferedFileReader reader(kPortableIoFile);
    ASSERT_EQ(reader.openIO(), 0);

    std::string line;
    EXPECT_EQ(reader.readLine(line), 5u);
    EXPECT_EQ(line, "alpha");
    EXPECT_EQ(reader.readLine(line), 4u);
    EXPECT_EQ(line, "beta");
    EXPECT_EQ(reader.readLine(line), 0u);
    EXPECT_EQ(line, "");
    EXPECT_EQ(reader.readLine(line), 5u);
    EXPECT_EQ(line, "gamma");
    EXPECT_TRUE(reader.isEOF());

    EXPECT_EQ(reader.seekIO(0), 0);
    EXPECT_EQ(reader.getCurrentPos(), 0u);
    EXPECT_FALSE(reader.isEOF());
    EXPECT_EQ(reader.readIO(nullptr, 0), 0u);

    reader.closeIO();
    std::remove(kPortableIoFile);
}

TEST(PortableFileIoTest, WriteAtThenAppend) {
    std::remove(kPortableIoFile);
    const std::string tail = " 0123456789";

    BufferedFileWriter writer(kPortableIoFile);
    ASSERT_EQ(writer.openIO(), 0);
    ASSERT_EQ(writer.writeIO(tail.data(), tail.size()), tail.size());

    const uint64_t patch = 0x1122334455667788ull;
    EXPECT_GT(writer.writeIOAt(1, &patch, sizeof(patch)), 0);
    ASSERT_EQ(writer.seekToEnd(), 0);
    ASSERT_EQ(writer.writeIO("END", 3), 3u);
    writer.closeIO();
    EXPECT_EQ(writer.getWriteError(), 0);

    BufferedFileReader reader(kPortableIoFile);
    ASSERT_EQ(reader.openIO(), 0);
    std::string content = readWholeFile(reader);
    reader.closeIO();

    ASSERT_GE(content.size(), sizeof(patch) + 1 + 3);
    EXPECT_EQ(content[0], ' ');
    EXPECT_EQ(memcmp(content.data() + 1, &patch, sizeof(patch)), 0);
    EXPECT_EQ(content.substr(content.size() - 3), "END");
    EXPECT_EQ(reader.getFileSize(), content.size());

    std::remove(kPortableIoFile);
}

TEST(PortableFileIoTest, LargeSequentialIo) {
    std::remove(kPortableIoFile);
    const size_t total = 8u << 20;
    std::vector<uint8_t> payload(total);
    for (size_t i = 0; i < total; ++i) {
        payload[i] = (uint8_t)(i * 131u + 17u);
    }

    BufferedFileWriter writer(kPortableIoFile);
    ASSERT_EQ(writer.openIO(), 0);
    size_t written = 0;
    while (written < total) {
        const size_t chunk = (total - written > (1u << 20)) ? (1u << 20) : (total - written);
        ASSERT_EQ(writer.writeIO(payload.data() + written, chunk), chunk);
        written += chunk;
    }
    writer.closeIO();

    BufferedFileReader reader(kPortableIoFile);
    ASSERT_EQ(reader.openIO(), 0);
    EXPECT_EQ(reader.getFileSize(), total);
    std::vector<uint8_t> got(total);
    size_t read = 0;
    while (read < total) {
        const size_t chunk = (total - read > (1u << 20)) ? (1u << 20) : (total - read);
        ASSERT_EQ(reader.readIO(got.data() + read, chunk), chunk);
        read += chunk;
    }
    reader.closeIO();
    EXPECT_EQ(memcmp(payload.data(), got.data(), total), 0);

    std::remove(kPortableIoFile);
}

TEST(PortableFileIoTest, OpenAndClosedErrors) {
    BufferedFileReader emptyReader("");
    EXPECT_NE(emptyReader.openIO(), 0);
    EXPECT_EQ(emptyReader.readIO(nullptr, 0), 0u);
    std::string line;
    EXPECT_EQ(emptyReader.readLine(line), 0u);
    EXPECT_EQ(emptyReader.seekIO(0), -1);
    EXPECT_EQ(emptyReader.getCurrentPos(), 0u);
    EXPECT_EQ(emptyReader.getFileSize(), 0u);
    emptyReader.closeIO();

    BufferedFileWriter emptyWriter("");
    EXPECT_NE(emptyWriter.openIO(), 0);
    EXPECT_NE(emptyWriter.getWriteError(), 0);
    EXPECT_EQ(emptyWriter.writeIO("x", 1), 0u);
    EXPECT_EQ(emptyWriter.seekIO(0), -1);
    EXPECT_EQ(emptyWriter.seekToEnd(), -1);
    EXPECT_EQ(emptyWriter.writeIOAt(0, "x", 1), 0);
    emptyWriter.flushIO();
    emptyWriter.closeIO();
    emptyWriter.closeIO();
}

TEST(PortableFileIoTest, SeekBoundsAndInvalidArguments) {
    std::remove(kPortableIoFile);
    BufferedFileWriter writer(kPortableIoFile);
    ASSERT_EQ(writer.openIO(), 0);
    ASSERT_EQ(writer.writeIO("0123456789", 10), 10u);

    EXPECT_EQ(writer.writeIO(nullptr, 1), 0u);
    EXPECT_EQ(writer.writeIO("x", 0), 0u);
    EXPECT_EQ(writer.writeIOAt(0, nullptr, 1), 0);
    EXPECT_EQ(writer.writeIOAt(0, "x", 0), 0);
    EXPECT_EQ(writer.seekIO(11), -1);
    EXPECT_EQ(writer.seekIO(0, IOWhence::IO_WHENCE_CUR), 0);
    EXPECT_EQ(writer.seekIO(100, IOWhence::IO_WHENCE_CUR), -1);
    EXPECT_EQ(writer.seekIO(100, IOWhence::IO_WHENCE_END), -1);
    ASSERT_EQ(writer.seekToEnd(), 0);
    writer.closeIO();

    BufferedFileReader reader(kPortableIoFile);
    ASSERT_EQ(reader.openIO(), 0);
    EXPECT_EQ(reader.seekIO(11), -1);
    EXPECT_EQ(reader.seekIO(0, IOWhence::IO_WHENCE_CUR), 0);
    EXPECT_EQ(reader.seekIO(100, IOWhence::IO_WHENCE_CUR), -1);
    EXPECT_EQ(reader.seekIO(100, IOWhence::IO_WHENCE_END), -1);
    EXPECT_EQ(reader.seekIO(5, IOWhence::IO_WHENCE_SET), 0);
    EXPECT_EQ(reader.getCurrentPos(), 5u);
    reader.closeIO();

    std::remove(kPortableIoFile);
}
