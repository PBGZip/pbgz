/*
 * stat_engine.h - PbgzEngine-backed compression statistics (cram-size style).
 */
#pragma once

#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <utility>

#include <json/json.h>

#include "pbgz_engine.h"

class StatEngine : public PbgzEngine {
public:
    explicit StatEngine(const PbgzParameter& para, FILE* out = stdout)
        : PbgzEngine(para), out_(out != nullptr ? out : stdout) {}
    ~StatEngine() override = default;

protected:
    BlockReader* createBlockReader() override;
    BlockWriter* createBlockWriter() override;
    Actuator* createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) override;
    void releaseBlockReader(BlockReader*& blockReader) override;
    void releaseBlockWriter(BlockWriter*& blockWriter) override;
    BlockIntake intakeBlock(BlockReader* blockReader, RoughIOBlock* blockPtr) override;
    bool offerAuxBlock(RoughIOBlock* blockPtr, int64_t packageIndex) override;
    int32_t startWriteTask() override;
    int32_t startWorkTask() override;
    int32_t startEnginePostProc() override;

private:
    struct SeriesStat {
        uint64_t usize = 0;
        uint64_t csize = 0;
        std::string samField;
        std::map<std::string, std::pair<uint64_t, uint64_t>> methods;
    };

    void printHeader(PbgzBlockReader* reader);
    void printBlock(PbgzBlockReader* reader, RoughIOBlock* blockPtr);
    void collectSeries(const Json::Value& meta);
    void collectStream(const Json::Value& value, const std::string& key,
                       const std::string& samField,
                       const std::string& inheritedMethod = std::string());
    void addSeries(const std::string& key, uint64_t usize, uint64_t csize,
                   const std::string& method, const std::string& samField);
    void printAggregate();
    void printSummary();

    FILE* out_ = stdout;
    PbgzBlockReader* activeReader_ = nullptr;
    bool headerPrinted_ = false;
    uint64_t totalSrc_ = 0;
    uint64_t totalDst_ = 0;
    uint64_t totalMeta_ = 0;
    uint64_t totalBlock_ = 0;
    uint64_t records_ = 0;
    uint64_t blocks_ = 0;
    int packages_ = 0;
    std::map<std::string, SeriesStat> series_;
};
