/*
 * genomic_region_testcase.cpp - Tests for -p genomic region parsing and overlap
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

#include <gtest/gtest.h>

#include <cstdint>
#include <limits>

#include "genomic_region.h"

TEST(GenomicRegionTest, ParsesWholeChromosome)
{
    GenomicRegion r;
    ASSERT_TRUE(parseGenomicRegion("chr1", r));
    EXPECT_EQ("chr1", r.chrom);
    EXPECT_TRUE(r.wholeChrom);
    EXPECT_TRUE(r.valid);
    EXPECT_TRUE(r.overlaps(0, 0));
    EXPECT_TRUE(r.overlaps(1000, 50));
}

TEST(GenomicRegionTest, ParsesIntervalInclusive)
{
    GenomicRegion r;
    ASSERT_TRUE(parseGenomicRegion("chr1:100-200", r));
    EXPECT_EQ("chr1", r.chrom);
    EXPECT_FALSE(r.wholeChrom);
    EXPECT_EQ(100u, r.begin);
    EXPECT_EQ(200u, r.end);
    EXPECT_TRUE(r.overlaps(100, 1));
    EXPECT_TRUE(r.overlaps(200, 100));      /* starts at right edge */
    EXPECT_TRUE(r.overlaps(50, 51));        /* left-overlapping read */
    EXPECT_FALSE(r.overlaps(50, 50));       /* ends at 99 */
    EXPECT_FALSE(r.overlaps(201, 100));     /* starts after right edge */
    EXPECT_FALSE(r.overlaps(0, 10));        /* no coordinate */
}

TEST(GenomicRegionTest, ParsesSinglePositionAsOpenEnded)
{
    GenomicRegion r;
    ASSERT_TRUE(parseGenomicRegion("chr1:127545", r));
    EXPECT_EQ("chr1", r.chrom);
    EXPECT_FALSE(r.wholeChrom);
    EXPECT_EQ(127545u, r.begin);
    EXPECT_EQ(std::numeric_limits<uint32_t>::max(), r.end);
    EXPECT_TRUE(r.overlaps(127545, 150));
    EXPECT_TRUE(r.overlaps(127500, 150));   /* overlaps the start boundary */
    EXPECT_FALSE(r.overlaps(127500, 45));   /* ends before 127545 */
    EXPECT_TRUE(r.overlaps(100000000, 1));
}

TEST(GenomicRegionTest, ParsesOpenEndsAndCommas)
{
    GenomicRegion a;
    ASSERT_TRUE(parseGenomicRegion("chr1:1,000-", a));
    EXPECT_EQ(1000u, a.begin);
    EXPECT_EQ(std::numeric_limits<uint32_t>::max(), a.end);
    GenomicRegion b;
    ASSERT_TRUE(parseGenomicRegion("chr1:-2,000", b));
    EXPECT_EQ(1u, b.begin);
    EXPECT_EQ(2000u, b.end);
}

TEST(GenomicRegionTest, RejectsInvalidRegionsWithoutThrowing)
{
    GenomicRegion r;
    EXPECT_FALSE(parseGenomicRegion("", r));
    EXPECT_FALSE(parseGenomicRegion("chr1:", r));
    EXPECT_FALSE(parseGenomicRegion("chr1:abc-def", r));
    EXPECT_FALSE(parseGenomicRegion("chr1:100-50", r));
    EXPECT_FALSE(parseGenomicRegion("chr1:0-100", r));
    EXPECT_FALSE(parseGenomicRegion("chr1:1-abc", r));
    EXPECT_FALSE(parseGenomicRegion(":1-100", r));
    EXPECT_FALSE(parseGenomicRegion("chr1:1-2-3", r));
}
