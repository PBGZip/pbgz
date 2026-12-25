/*
 * pbgz_file_wrapper_testcase.cpp - Test case for PBGZ file wrapper operations
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <gtest/gtest.h>
#include <coder.h>

#include "pbgz_file_wrapper.h"
#include "utils/memory_util.h"
#include "utils/path_util.h"
#include <unistd.h>

class PbgzFileWriteTest : public ::testing::Test {
public:
    void SetUp() override { 
        coder_ns::register_alloc_proc(MemoryUtil::safeAlloc<uint8_t>);
        coder_ns::register_realloc_proc(MemoryUtil::safeRealloc<uint8_t>);
        coder_ns::register_free_func(MemoryUtil::safeFree<void>);
    }

    void TearDown() override { 

    }
};

class PbgzFileReadTest : public ::testing::Test {
public:
    void SetUp() override { 
        coder_ns::register_alloc_proc(MemoryUtil::safeAlloc<uint8_t>);
        coder_ns::register_realloc_proc(MemoryUtil::safeRealloc<uint8_t>);
        coder_ns::register_free_func(MemoryUtil::safeFree<void>);
    }

    void TearDown() override { 

    }
};

TEST_F(PbgzFileWriteTest, WriteNewFile) {
    std::string fileName = "pbgz_write_test.pbgz";
    (void)remove(fileName.c_str());
    IOWriter* iowriter = new FileWriter(fileName);
    iowriter->openIO();
    PbgzFileWriter writer(iowriter);
    ASSERT_EQ(writer.open(), 0) << "Failed to open file for writing";
    writer.close();
    iowriter->closeIO();
    delete iowriter;
    
    // Clean up test generated files
    PathUtil::removeFile(fileName);
}

TEST_F(PbgzFileWriteTest, WriteFileMeta) {
    std::string fileName = "pbgz_write_file_meta_test.pbgz";
    (void)remove(fileName.c_str());
    IOWriter* iowriter = new FileWriter(fileName);
    iowriter->openIO();
    PbgzFileWriter writer(iowriter);
    ASSERT_EQ(writer.open(), 0) << "Failed to open file for writing";
    PbgzFileMeta fileMeta;
    std::string key = "testKey";
    Json::Value value;
    value["test"] = "value";
    value["test2"] = "value";
    value["test3"] = "value";
    fileMeta.setMetaData(key, value);
    writer.setBaseFileMeta(fileMeta);
    writer.writeBaseFileMeta();
    writer.close();
    iowriter->closeIO();
    delete iowriter;
    
    // Clean up test generated files
    PathUtil::removeFile(fileName);
}

TEST_F(PbgzFileWriteTest, WriteBlockData) {
    std::string fileName = "pbgz_write_data_block_test.pbgz";
    (void)remove(fileName.c_str());
    IOWriter* iowriter = new FileWriter(fileName);
    iowriter->openIO();
    PbgzFileWriter writer(iowriter);
    ASSERT_EQ(writer.open(), 0) << "Failed to open file for writing";
    PbgzFileMeta fileMeta;
    std::string key = "fileTestKey";
    Json::Value value;
    value["test"] = "value";
    value["test2"] = "value";
    value["test3"] = "value";
    fileMeta.setMetaData(key, value);
    writer.setBaseFileMeta(fileMeta);
    writer.writeBaseFileMeta();
    
    PbgzDataBlock blockData;
    key = "metaTestKey";
    blockData.setMetaData(key, value);
    const char* testData = "This is test data.";
    uint32_t dataLength = strlen(testData);
    EXPECT_EQ(blockData.setBlockData((uint8_t*)testData, dataLength), 0);
    writer.writeBlockData(blockData);
    writer.close();
    iowriter->closeIO();
    delete iowriter;
    
    // Clean up test generated files
    PathUtil::removeFile(fileName);
}

TEST_F(PbgzFileReadTest, ReadFileMeta) {
    std::string fileName = "pbgz_write_file_meta_test.pbgz";
    
    // First create test file
    (void)remove(fileName.c_str());
    IOWriter* iowriter = new FileWriter(fileName);
    iowriter->openIO();
    PbgzFileWriter writer(iowriter);
    ASSERT_EQ(writer.open(), 0) << "Failed to open file for writing";
    PbgzFileMeta fileMeta;
    std::string key = "testKey";
    Json::Value value;
    value["test"] = "value";
    value["test2"] = "value";
    value["test3"] = "value";
    fileMeta.setMetaData(key, value);
    writer.setBaseFileMeta(fileMeta);
    writer.writeBaseFileMeta();
    writer.close();
    iowriter->closeIO();
    delete iowriter;
    
    // Now read file
    IOReader* ioreader = new FileReader(fileName);
    ioreader->openIO();
    PbgzFileReader reader(ioreader);
    EXPECT_EQ(reader.open(), 0) << "Failed to open file for reading";
    PbgzFileHeader fileHeader = reader.getFileHeader();
    EXPECT_EQ(fileHeader.getBlockType(), FILE_HEADER) << "Invalid file magic";
    PbgzFileMeta fileMetaRead = reader.getBaseFileMeta();
    EXPECT_EQ(fileMetaRead.getBlockType(), FILE_META) << "Failed to read file metadata";
    Json::Value valueRead = fileMetaRead.getMetaData("testKey");
    ASSERT_FALSE(valueRead.isNull()) << "Metadata 'testKey' not found";
    ASSERT_EQ(valueRead["test"].asString(), "value") << "Metadata 'testKey' has incorrect value";
    reader.close();
    ioreader->closeIO();
    delete ioreader;
    
    // Clean up test generated files
    PathUtil::removeFile(fileName);
}

TEST_F(PbgzFileReadTest, ReadBlockData) {
    std::string fileName = "pbgz_write_data_block_test.pbgz";
    
    // First create test file
    (void)remove(fileName.c_str());
    IOWriter* iowriter = new FileWriter(fileName);
    iowriter->openIO();
    PbgzFileWriter writer(iowriter);
    ASSERT_EQ(writer.open(), 0) << "Failed to open file for writing";
    PbgzFileMeta fileMeta;
    std::string key = "fileTestKey";
    Json::Value value;
    value["test"] = "value";
    value["test2"] = "value";
    value["test3"] = "value";
    fileMeta.setMetaData(key, value);
    writer.setBaseFileMeta(fileMeta);
    writer.writeBaseFileMeta();
    
    PbgzDataBlock blockData;
    key = "metaTestKey";
    blockData.setMetaData(key, value);
    const char* testData = "This is test data.";
    uint32_t dataLength = strlen(testData);
    EXPECT_EQ(blockData.setBlockData((uint8_t*)testData, dataLength), 0);
    writer.writeBlockData(blockData);
    writer.close();
    iowriter->closeIO();
    delete iowriter;
    
    // Now read file
    IOReader* ioreader = new FileReader(fileName);
    ioreader->openIO();
    PbgzFileReader reader(ioreader);
    EXPECT_EQ(reader.open(), 0) << "Failed to open file for reading";
    PbgzFileHeader fileHeader = reader.getFileHeader();
    EXPECT_EQ(fileHeader.getBlockType(), FILE_HEADER) << "Invalid file magic";
    PbgzFileMeta fileMetaRead = reader.getBaseFileMeta();
    EXPECT_EQ(fileMetaRead.getBlockType(), FILE_META) << "Failed to read file metadata";
    Json::Value valueRead = fileMetaRead.getMetaData("fileTestKey");
    ASSERT_FALSE(valueRead.isNull()) << "Metadata 'fileTestKey' not found";
    ASSERT_EQ(valueRead["test"].asString(), "value") << "Metadata 'fileTestKey' has incorrect value";

    PbgzDataBlock dataBlock;
    uint8_t readerBuff[2048];
    dataBlock.setDataPtr(readerBuff);
    EXPECT_EQ(reader.readDataBlock(dataBlock), 0) << "Failed to read data block";
    EXPECT_EQ(dataBlock.getBlockType(), FILE_DATA) << "Invalid block type";
    valueRead = dataBlock.getMetaData("metaTestKey");
    ASSERT_FALSE(valueRead.isNull()) << "Metadata 'metaTestKey' not found";
    EXPECT_EQ(valueRead["test"].asString(), "value") << "Metadata 'metaTestKey' has incorrect value";
    const uint8_t* dataPtr = dataBlock.getDataPtr();
    ASSERT_NE(dataPtr, nullptr) << "Data pointer is null";
    std::string dataStr((const char*)dataPtr, dataBlock.getDataLength());
    EXPECT_EQ(dataStr, "This is test data.") << "Data content is incorrect";
    reader.close();
    ioreader->closeIO();
    delete ioreader;
    
    // Clean up test generated files
    PathUtil::removeFile(fileName);
}
TEST_F(PbgzFileWriteTest, NewFormatEndFrameAndTruncation) {
    const std::string fileName = "pbgz_stream_endframe_test.pbgz";
    (void)remove(fileName.c_str());

    {
        FileWriter iowriter(fileName);
        ASSERT_EQ(iowriter.openIO(), 0);
        PbgzFileWriter writer(&iowriter);
        ASSERT_EQ(writer.open(), 0);

        PbgzFileMeta meta;
        meta.setMetaData("block_size", (Json::Value::UInt64)(4u << 20));
        writer.setBaseFileMeta(meta);
        ASSERT_EQ(writer.writeBaseFileMeta(), 0);

        PbgzDataBlock block;
        const char payload[] = "streaming-payload";
        ASSERT_EQ(block.setBlockData((uint8_t*)payload, (uint32_t)strlen(payload)), 0);
        block.setMetaData("datalen", (Json::Value::UInt64)strlen(payload));
        block.calcChecksum();
        ASSERT_EQ(writer.writeBlockData(block), 0);
        ASSERT_EQ(writer.close(), 0);
        EXPECT_EQ(writer.close(), 0);  // idempotent
        iowriter.closeIO();
    }

    FILE* f = fopen(fileName.c_str(), "rb");
    ASSERT_NE(f, nullptr);
    ASSERT_EQ(fseek(f, -(long)PBGZ_END_FRAME_SIZE, SEEK_END), 0);
    uint8_t tail[PBGZ_END_FRAME_SIZE];
    ASSERT_EQ(fread(tail, 1, sizeof(tail), f), sizeof(tail));
    uint32_t magic = 0;
    memcpy(&magic, tail, sizeof(magic));
    EXPECT_EQ(magic, PBGZ_END_FRAME_MAGIC);
    ASSERT_EQ(fseek(f, 0, SEEK_END), 0);
    const long fullSize = ftell(f);
    fclose(f);

    {
        FileReader ioreader(fileName);
        ASSERT_EQ(ioreader.openIO(), 0);
        PbgzFileReader reader(&ioreader);
        ASSERT_EQ(reader.open(), 0);
        PbgzDataBlock rd;
        uint8_t buf[64];
        rd.setDataPtr(buf);
        ASSERT_EQ(reader.readDataBlock(rd), 0);
        EXPECT_TRUE(reader.lastReadWasDataBlock());
        PbgzDataBlock eofBlock;
        uint8_t eofBuf[8];
        eofBlock.setDataPtr(eofBuf);
        ASSERT_EQ(reader.readDataBlock(eofBlock), 0);
        EXPECT_FALSE(reader.lastReadWasDataBlock());
        reader.close();
        ioreader.closeIO();
    }

    // Removing the end frame makes a new-format stream truncated.
    ASSERT_EQ(truncate(fileName.c_str(), (off_t)(fullSize - PBGZ_END_FRAME_SIZE)), 0);
    {
        FileReader ioreader(fileName);
        ASSERT_EQ(ioreader.openIO(), 0);
        PbgzFileReader reader(&ioreader);
        ASSERT_EQ(reader.open(), 0);
        PbgzDataBlock rd;
        uint8_t buf[64];
        rd.setDataPtr(buf);
        ASSERT_EQ(reader.readDataBlock(rd), 0);
        EXPECT_TRUE(reader.lastReadWasDataBlock());
        PbgzDataBlock eofBlock;
        uint8_t eofBuf[8];
        eofBlock.setDataPtr(eofBuf);
        EXPECT_NE(reader.readDataBlock(eofBlock), 0);
        reader.close();
        ioreader.closeIO();
    }
    PathUtil::removeFile(fileName);
}

TEST_F(PbgzFileWriteTest, LegacyV21TrailingMetaIsIgnored) {
    const std::string fileName = "pbgz_legacy_v21_test.pbgz";
    (void)remove(fileName.c_str());

    {
        FileWriter iowriter(fileName);
        ASSERT_EQ(iowriter.openIO(), 0);
        PbgzFileWriter writer(&iowriter);
        /* Mark the header as legacy 2.1 (the parser must not require an end frame). */
        writer.getFileHeader().getVerion()[1] = 1;
        ASSERT_EQ(writer.open(), 0);

        PbgzFileMeta meta;
        meta.setMetaData("legacy", true);
        writer.setBaseFileMeta(meta);
        ASSERT_EQ(writer.writeBaseFileMeta(), 0);

        PbgzDataBlock block;
        const char payload[] = "legacy-fastq-payload";
        ASSERT_EQ(block.setBlockData((uint8_t*)payload, (uint32_t)strlen(payload)), 0);
        block.setMetaData("datalen", (Json::Value::UInt64)strlen(payload));
        block.calcChecksum();
        ASSERT_EQ(writer.writeBlockData(block), 0);

        /* Old 2.1 writers could append an empty dynamic-meta frame at EOF. */
        PbgzFileMeta trailing;
        trailing.setMetaData("legacy_tail", 1);
        ASSERT_EQ(writer.writeFileMeta(trailing), 0);
        iowriter.closeIO();
    }

    {
        FileReader ioreader(fileName);
        ASSERT_EQ(ioreader.openIO(), 0);
        PbgzFileReader reader(&ioreader);
        ASSERT_EQ(reader.open(), 0);
        EXPECT_EQ(reader.getFileHeader().getMinorVersion(), 1);

        PbgzDataBlock rd;
        uint8_t buf[64];
        rd.setDataPtr(buf);
        ASSERT_EQ(reader.readDataBlock(rd), 0);
        EXPECT_TRUE(reader.lastReadWasDataBlock());
        std::string got((const char*)rd.getDataPtr(), rd.getDataLength());
        EXPECT_EQ(got, "legacy-fastq-payload");

        PbgzDataBlock eofBlock;
        uint8_t eofBuf[8];
        eofBlock.setDataPtr(eofBuf);
        ASSERT_EQ(reader.readDataBlock(eofBlock), 0);
        EXPECT_FALSE(reader.lastReadWasDataBlock());
        reader.close();
        ioreader.closeIO();
    }
    PathUtil::removeFile(fileName);
}
