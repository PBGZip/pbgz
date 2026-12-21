/*
 * bam_actuator.h - column-wise BAM compression without SAM text.
 *
 * BamCodecActuator consumes the BamColumns produced by BamBlockReader (see bam_columns.h), encoding each column with the coder preprocessing selected for the matching SAM field.
 * Copyright (C) 2025 PBGZip
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

#pragma once

#include <string>

#include <json/json.h>

#include "bam_columns.h"
#include "alignment_actuator.h"
#include "reference.h"
#include "seq_consensus.h"

/* Build a SAM-text sample from one structured BAM block, for CodecSelector's
   trial pass.  Returns the sample length written, or -1 on failure. */
int32_t buildBamSamSample(const BamColumns& cols, RoughIOBlock& sample,
                          uint32_t maxRecords = 0);

/* Build a QNAME-only SAM-text sample straight from a raw BAM record stream,
   for the reader-thread QNAME layout confirmation.  Returns the sample length. */
int32_t buildBamQnameSample(const uint8_t* recordStream, size_t len,
                            RoughIOBlock& sample, uint32_t maxRecords);

/* Index raw BAM record bytes ([u32 size][record]) into the shared SamIndex. */
class PbgzEngine;
int32_t buildBamIndexFromRawRecords(const uint8_t* data, size_t len, uint32_t blockId,
                                    PbgzEngine* engine = nullptr);

class BamCodecActuator : public AlignmentCodecActuator {
public:
    BamCodecActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr,
                     Reference* pRef = nullptr);
    virtual ~BamCodecActuator() override {}

    int32_t compress() override;
    int32_t decompress() override;

    /* Parse the block's raw BAM record stream into structured columns once.  Used
       before launching an optional raw-binary trial on a helper thread. */
    int32_t prepareColumns();

    /* Number of records whose SEQ is '*' (l_seq == 0). */
    uint32_t missingSeqCount() const {
        if (cols == nullptr) {
            return 0;
        }
        uint32_t n = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            if (cols->lSeq[r] == 0) {
                ++n;
            }
        }
        return n;
    }

    uint32_t recordCount() const {
        return (cols != nullptr) ? cols->nRecords : 0;
    }

    /* True when the block holds a SEQ '*' record; the coder thread then also trials
       the generic binary coder, exactly like SamCodecActuator::usedMissingSeq. */
    bool usedMissingSeq() const {
        return missingSeqCount() > 0;
    }

private:
    friend class BamTagEncoder;

    /* Encode one serialised column with the coder picked for fieldIdx and append its meta to streamMeta.
       statFieldIdx attributes auxiliary streams (CIGAR_N, L_SEQ, TAGS_N) to their logical field. */
    int32_t encodeColumn(uint32_t fieldIdx, CoderType fallback, const uint8_t* data, size_t size,
                         Json::Value& streamMeta, const char* name, const char* mode,
                         uint32_t statFieldIdx = UINT32_MAX);

    /* Commit already-encoded BWT stream bytes/meta (same metadata/checksum/stat layout as
       encodeColumn) so a trial can be reused instead of encoding the winner twice. */
    int32_t encodeColumnFromBytes(uint32_t fieldIdx, const uint8_t* data, size_t size,
                                  const std::vector<uint8_t>& bytes, const Json::Value& coderMeta,
                                  Json::Value& streamMeta, const char* name, const char* mode,
                                  uint32_t statFieldIdx = UINT32_MAX);

    /* QNAME must be fed line by line, or the prefix/suffix-matching coder degrades to a context model. */
    int32_t encodeQnameColumn(const uint8_t* qnameStream, size_t qnameStreamSize,
                              uint32_t nRecords, Json::Value& streamMeta);
    int32_t encodeQnameChunk(const uint8_t* qnameStream, size_t qnameStreamSize,
                             uint32_t nRecords, uint32_t qbase, Json::Value& streamMeta);

    /* Whole-column coding with a plain bwt_cm block, for columns whose preselected coder has a fragile whole-block decoder. */
    int32_t encodeRawBwtColumn(uint32_t fieldIdx, const uint8_t* data, size_t size,
                               Json::Value& streamMeta, const char* name);

    /* Whole-column coding with one explicitly chosen coder (archive QNAME/QUAL paths). */
    int32_t encodeTypedColumn(uint32_t fieldIdx, CoderType type, const uint8_t* data, size_t size,
                              Json::Value& streamMeta, const char* name, const char* mode,
                              bool akNoPack = false);

    /* Aux tags: archive strips the tag sequence into a per-block table and
       codes the values typed (the SAM opt_strip_t layout); fast is raw. */
    int32_t encodeTagsColumn(Json::Value& streamMeta);

    /* One compression field per helper: QNAME/FLAG/RNAME+RNEXT/MAPQ, then the block meta. */
    int32_t encodeQnameField(Json::Value& streamMeta);
    int32_t encodeFlagColumn(Json::Value& streamMeta);
    int32_t encodeRnameNextColumns(Json::Value& streamMeta);
    int32_t encodeMapqColumn(Json::Value& streamMeta);
    int32_t finalizeBamBlockMeta(const Json::Value& streamMeta);
    int32_t buildBamIndex();

    /* Archive QNAME: coder_qname fed one name per line. */
    int32_t encodeQnameArchive(const uint8_t* qnameStream, size_t qnameStreamSize,
                               Json::Value& streamMeta, const char* name = "QNAME",
                               CoderType type = CoderType::QNAME,
                               const char* mode = nullptr);

    /* LEB128 helpers for the numeric columns. */
    static void putUvarint(std::vector<uint8_t>& out, uint64_t v);
    static void putSvarint(std::vector<uint8_t>& out, int64_t v);

    /* Columns that need per-record handling or a transform. */
    int32_t encodePosColumn(Json::Value& streamMeta);
    int32_t encodePnextColumn(Json::Value& streamMeta);
    int32_t encodeTlenColumn(Json::Value& streamMeta);
    int32_t encodeCigarColumn(Json::Value& streamMeta);

    /* Archive CIGAR: the SAM text form, one record per line (best for short reads). */
    int32_t encodeCigarText(Json::Value& streamMeta);
    int32_t encodeQualColumn(Json::Value& streamMeta);

    /* Records whose BAM QUAL was the all-0xFF missing marker. */
    int32_t encodeQualMissing(Json::Value& streamMeta);

    /* Read lengths: archive stores only records whose CIGAR does not imply them. */
    int32_t encodeLseqColumn(Json::Value& streamMeta);

    /* SEQ against a reference: per-base diff stream, or plain text SEQ when no reference is usable. */
    int32_t encodeSeqColumnRef(Json::Value& streamMeta);

    /* Write the reference-diff column, using the archive run/value split when it applies.
       xorMode marks a payload of 2-bit XOR codes (vs plain ASCII bases). ins, when
       non-empty, carries the I/S bases of reference-coded records in their own stream. */
    int32_t encodeSeqDiffColumn(const std::vector<uint8_t>& diff, Json::Value& streamMeta,
                                bool xorMode, CoderType matchCoder,
                                const std::vector<uint8_t>* ins = nullptr,
                                bool codeMapping = false);

    /* Reference-coded records and records that cannot use the reference, kept in
       separate streams so the run/value split sees the sparse half alone. */
    int32_t encodeSeqSplitDiffColumn(const std::vector<uint8_t>& match,
                                     const std::vector<uint8_t>& raw,
                                     Json::Value& streamMeta, CoderType matchCoder,
                                     const std::vector<uint8_t>* ins = nullptr,
                                     bool codeMapping = false);

    /* The I/S half of the archive split layout (RANS, like the SAM path). */
    int32_t encodeSeqInsStream(const std::vector<uint8_t>& ins, Json::Value& streamMeta);

    /* N / non-ACGT bases removed from the coded base stream: positions (varint deltas)
       and characters.  Matches the SAM path's exception lists. */
    int32_t encodeSeqExceptions(Json::Value& streamMeta);

    /* encodeSeqColumnRef helpers: finish + exceptions, reference-eligibility scan, the
       no-reference layout choice/encoder, the reference-diff builder, and record-order merge. */
    int32_t finishSeqColumn(int32_t rc, Json::Value& streamMeta);
    bool blockCanUseReference(bool noRef, int64_t refMaxBase) const;
    int32_t selectNoRefLayout(const std::vector<uint8_t>& codes, CoderType rawCoder);
    int32_t encodeSeqNoRefRaw(Json::Value& meta);
    void buildSeqReferenceDiff(bool noRef, int64_t refMaxBase, bool xorPayload, bool codeRaw,
                               bool splitIns, std::vector<uint8_t>& diff,
                               std::vector<uint8_t>& diffRaw, std::vector<uint8_t>& insBuf,
                               std::vector<uint8_t>& refRecord);
    void mergeSeqDiffInOrder(std::vector<uint8_t>& diff, std::vector<uint8_t>& diffRaw,
                             const std::vector<uint8_t>& refRecord);
    std::vector<uint32_t> seqExcPos_;
    std::vector<uint8_t> seqExcCh_;

    /* Build the block's self-consensus windows from the reads themselves. */
    bool buildBamConsensus(std::vector<SeqConsensusWindow>& windows);

    /* SEQ coded against the block consensus windows, including their squash streams. */
    int32_t encodeSeqConsensus(const std::vector<SeqConsensusWindow>& windows,
                               Json::Value& streamMeta);
    int32_t finishSeqConsensus(int32_t rc, Json::Value& streamMeta,
                               Json::ArrayIndex seqStreamStart);
    int32_t encodeConsensusWindows(const std::vector<SeqConsensusWindow>& windows,
                                   Json::Value& streamMeta);
    void countSeqConsensusBases(uint64_t& insBases, uint64_t& alignedBases) const;
    void buildSeqConsensusDiff(const std::vector<SeqConsensusWindow>& windows, bool splitIns,
                               std::vector<uint8_t>& matchDiff, std::vector<uint8_t>& rawDiff,
                               std::vector<uint8_t>& insDiff);

    BamColumns* cols;

    /* Per-column payload hashes, concatenated in stream order for the block's
       single aggregate checksum.  The individual hashes are not written to the
       file; only the final aggregate is stored in the block meta. */
    std::string columnChecksums_;

    /* Archive QNAME split layout: separator and segment count, 0 = no split. */
    std::string qnameSplitSep_;
    uint32_t qnameSplitNseg_ = 0;
};

/* Build a block-local consensus (used by the BAM encoder and its reader-side probe). */
bool bamBuildConsensus(const BamColumns& cols, uint8_t level,
                       std::vector<SeqConsensusWindow>& windows);

/* Probe the SEQ match coder once on a structured BAM block's reference-coded payload
   (called from the reader thread before any worker compresses the file). */
void bamProbeSeqMatchCoder(RoughIOBlock* block, Reference* reference, PreprocessInfo& info,
                           uint8_t level);
