/*
 * alignment_actuator.h - shared base for SAM/BAM codec actuators.
 *
 * Holds the state and decisions common to the SAM and BAM structured column
 * actuators: reference usability, field coder selection, and the file-level
 * SEQ match-stream coder probe.
 */
#pragma once

#include <cstdint>
#include <mutex>

#include "codec_actuator.h"
#include "log/logger.h"
#include "preprocess_info.h"
#include "sam_seq_payload.h"
#include "seq_coder_probe.h"

class AlignmentCodecActuator : public CodecActuator {
public:
    AlignmentCodecActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine,
                           Reference* ref, bool bamConfig = false)
        : CodecActuator(inPtr, outPtr, engine), pRefeGene(ref), useBamFieldConfig(bamConfig) {}

protected:
    void setReference(Reference* ref) { pRefeGene = ref; }

    const PreprocessInfo* preprocessInfo() const {
        return (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
    }

    PreprocessInfo* preprocessInfoMut() const {
        return (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfoMut() : nullptr;
    }

    /* The coder chosen by preprocessing for a field, or fallback when no verdict exists. */
    CoderType pickedCoderFor(uint32_t fieldIdx, CoderType fallback) const {
        const PreprocessInfo* preInfo = preprocessInfo();
        return (preInfo != nullptr) ? preInfo->coderFor(fieldIdx, fallback) : fallback;
    }

    /* The coder for the SEQ match stream, decided once per file by codec pre-selection. */
    CoderType seqMatchStreamCoder() const {
        const CoderType modeFallback =
            useBamFieldConfig
                ? CoderFactory::bamFieldCoderForMode(SAM_SEQ, compressMode(), CoderType::BWT_CM)
                : CoderFactory::fieldCoderForMode(SAM_SEQ, compressMode(), CoderType::BWT_CM);
        const PreprocessInfo* preInfo = preprocessInfo();
        if (preInfo != nullptr) {
            const int32_t pinned = preInfo->seqMatchCoder.load(std::memory_order_relaxed);
            if (pinned >= 0) {
                const CoderType pinnedType = (CoderType)pinned;
                return CoderFactory::eligibleProfile(pinnedType, compressMode())
                           ? pinnedType : modeFallback;
            }
            const FieldCodecSelection* sel = preInfo->getField(SAM_SEQ);
            if (sel != nullptr && sel->status == FieldStatus::SELECTED &&
                CoderFactory::eligibleProfile(sel->selectedCoder, compressMode())) {
                return sel->selectedCoder;
            }
        }
        return modeFallback;
    }

    /*
     * Per-file SEQ match coder probe: compares coder_fc, coder_arith_ctx and the speed
     * tier on a few sampled blocks and keeps the verdict in PreprocessInfo.
     */
    CoderType chooseSeqMatchCoder(const uint8_t* buf, uint32_t len, uint8_t level,
                                  bool fastCandidate, uint64_t blockId, bool& noPack,
                                  bool logProbe = true, uint64_t fileBytesOverride = 0) {
        PreprocessInfo* pre = preprocessInfoMut();
        if (pre == nullptr) {
            uint32_t fc = 0, ctx = 0, ak = 0;
            uint64_t fcu = 0, ctxu = 0, aku = 0;
            const bool okFc = seqTrialCoder(CoderType::FC, buf, len, level, false, fc, fcu);
            const bool okCtx = seqTrialCoder(CoderType::ARITH_CTX, buf, len, level, false, ctx, ctxu);
            const bool okAk = seqTrialCoder(CoderType::ARITH_K, buf, len, level, fastCandidate, ak, aku);
            if (!okAk) {
                noPack = fastCandidate;
                return seqMatchStreamCoder();
            }
            if (!okFc) { fc = ak; }
            if (!okCtx) { ctx = ak; }
            const CoderType c = seqDecideCoder(fc, ctx, ak, fileBytesOverride);
            noPack = fastCandidate && c == CoderType::ARITH_K;
            return c;
        }

        const uint32_t orderBlockId =
            (blockId <= (uint64_t)UINT32_MAX) ? (uint32_t)blockId : UINT32_MAX;
        if (orderBlockId != UINT32_MAX) {
            pre->waitSeqProbeOrder(orderBlockId);
        }
        CoderType result = CoderType::FC;
        {
        std::lock_guard<std::mutex> lock(pre->seqProbeMutex);
        auto chooseLocked = [&]() -> CoderType {
        int32_t chosen = pre->seqChosenCoder.load(std::memory_order_relaxed);
        const bool first = (pre->seqProbeSamples == 0);
        const bool sample = first || (!pre->seqProbeDone &&
                                      (uint32_t)blockId >= pre->seqProbeNextBlock);
        if (!sample) {
            if (chosen < 0) {
                return seqMatchStreamCoder();
            }
            noPack = fastCandidate && chosen == (int32_t)CoderType::ARITH_K;
            return (CoderType)chosen;
        }

        uint32_t fc = 0, ctx = 0, ak = 0;
        uint64_t fcu = 0, ctxu = 0, aku = 0;
        const bool okFc = seqTrialCoder(CoderType::FC, buf, len, level, false, fc, fcu);
        const bool okCtx = seqTrialCoder(CoderType::ARITH_CTX, buf, len, level, false, ctx, ctxu);
        const bool okAk = seqTrialCoder(CoderType::ARITH_K, buf, len, level, fastCandidate, ak, aku);
        if (!okAk) {
            chosen = (int32_t)seqMatchStreamCoder();
            pre->seqChosenCoder.store(chosen, std::memory_order_relaxed);
            pre->seqProbeDone = true;
            pre->seqProbeSamples = 1;
            noPack = fastCandidate && chosen == (int32_t)CoderType::ARITH_K;
            return (CoderType)chosen;
        }
        if (!okFc) { fc = ak; fcu = aku; }
        if (!okCtx) { ctx = ak; ctxu = aku; }

        pre->seqProbeFcSize += fc;
        pre->seqProbeCtxSize += ctx;
        pre->seqProbeAkSize += ak;
        pre->seqProbeFcUs += fcu;
        pre->seqProbeCtxUs += ctxu;
        pre->seqProbeAkUs += aku;
        ++pre->seqProbeSamples;

        const uint64_t decisionBytes =
            (fileBytesOverride != 0) ? fileBytesOverride : pre->inputTotalBytes;
        if (first) {
            chosen = (int32_t)seqDecideCoder(pre->seqProbeFcSize, pre->seqProbeCtxSize,
                                             pre->seqProbeAkSize, decisionBytes);
            pre->seqChosenCoder.store(chosen, std::memory_order_relaxed);
            pre->seqProbeFirstBlock = (uint32_t)blockId;
            pre->seqProbeNextBlock = (uint32_t)blockId + 8;
        } else {
            chosen = (int32_t)seqDecideCoder(pre->seqProbeFcSize, pre->seqProbeCtxSize,
                                             pre->seqProbeAkSize, decisionBytes);
            pre->seqChosenCoder.store(chosen, std::memory_order_relaxed);
            if (pre->seqProbeSamples >= 4) {
                pre->seqProbeDone = true;
            } else if (pre->seqProbeSamples == 2) {
                pre->seqProbeNextBlock = pre->seqProbeFirstBlock + 32;
            } else if (pre->seqProbeSamples == 3) {
                pre->seqProbeNextBlock = pre->seqProbeFirstBlock + 128;
            }
        }
        noPack = fastCandidate && chosen == (int32_t)CoderType::ARITH_K;
        if (logProbe) {
            LOG_INFO("SEQ coder probe: block=%llu samples=%u fc=%lld/%lluus ctx=%lld/%lluus ak=%lld/%lluus -> %s",
                     (unsigned long long)blockId, pre->seqProbeSamples,
                     (long long)pre->seqProbeFcSize, (unsigned long long)pre->seqProbeFcUs,
                     (long long)pre->seqProbeCtxSize, (unsigned long long)pre->seqProbeCtxUs,
                     (long long)pre->seqProbeAkSize, (unsigned long long)pre->seqProbeAkUs,
                     coderTypeToMagic((CoderType)chosen));
        }
        return (CoderType)chosen;
        };
        result = chooseLocked();
        }
        if (orderBlockId != UINT32_MAX) {
            pre->markSeqProbeBlockDone(orderBlockId);
        }
        return result;
    }

    /* A block can call chooseSeqMatchCoder() at most once during its SEQ column.
       Mark it resolved as soon as it takes a path that cannot call the probe, or
       immediately after the probe returns, so higher-id blocks waiting for probe
       ordering do not wait for the rest of a low-id block's SEQ encoding. */
    void markSeqProbeDoneForBlock() {
        PreprocessInfo* pre = preprocessInfoMut();
        if (pre == nullptr || inBlockPtr == nullptr) {
            return;
        }
        const int64_t bid = inBlockPtr->getBlockId();
        if (bid >= 0 && (uint64_t)bid <= (uint64_t)UINT32_MAX) {
            pre->markSeqProbeBlockDone((uint32_t)bid);
        }
    }

    /* Cached check: the loaded reference matches the header's @SQ layout. The result
       depends only on the file's reference and @SQ table, so share it through
       PreprocessInfo across all block actuators instead of rebuilding the reference
       contig maps once per block. */
    bool referenceUsableForSeq() {
        if (pRefeGene == nullptr) {
            return false;
        }
        if (refeUsableChecked) {
            return refeUsableForSeq;
        }
        PreprocessInfo* pre = preprocessInfoMut();
        if (pre != nullptr) {
            int32_t cached = pre->refUsableForSeq.load(std::memory_order_acquire);
            if (cached < 0) {
                std::lock_guard<std::mutex> lock(pre->refUsableMutex);
                cached = pre->refUsableForSeq.load(std::memory_order_relaxed);
                if (cached < 0) {
                    const bool usable = referenceLinesUpWithHeader(pRefeGene);
                    cached = usable ? 1 : 0;
                    pre->refUsableForSeq.store(cached, std::memory_order_release);
                    if (!usable) {
                        warnReferenceNotUsableForSeq();
                    }
                }
            }
            refeUsableChecked = true;
            refeUsableForSeq = (cached == 1);
            return refeUsableForSeq;
        }
        refeUsableChecked = true;
        refeUsableForSeq = referenceLinesUpWithHeader(pRefeGene);
        if (!refeUsableForSeq) {
            warnReferenceNotUsableForSeq();
        }
        return refeUsableForSeq;
    }

    Reference* pRefeGene;
    bool useBamFieldConfig = false;
    bool refeUsableChecked = false;
    bool refeUsableForSeq = false;
};
